/** @file check_simng_scale.cxx
    @brief Scale benchmark of the simng core on one wire plane.

    Usage: check_simng_scale [ndepos] [device: cpu|cuda] [batch size] [repeat] [chunk ticks]

    The batch size counts blocks for block convolution; the dense raster
    uses 100x that many depos per batch.

    Synthetic track-like depos (1 mm steps, random directions) fill a plane of
    1000 wires x 6000 ticks.  Times (wall, after device synchronization) are
    printed for:
      - dense: Sim::gen_raster + Sim::laced_convolve (gen DepoTransform algorithm)
      - block: Sim::raster_depos + chunksum + block_convolve (+ to_dense)
      - segments: Sim::raster_segments + chunksum + block_convolve (+ to_dense)
      - noise: 1000 x 6000 incoherent noise, recycled and fresh normals
    On CUDA the peak torch-allocated device memory of each step is printed.
    The response kernel is synthetic with realistic size (11 impact groups,
    21 wires, 200 ticks).  Uses only core code.
 */
#include "WireCellSpng/Sim/Raster.h"
#include "WireCellSpng/Sim/Segment.h"
#include "WireCellSpng/Sim/Block.h"
#include "WireCellSpng/Sim/Convolve.h"
#include "WireCellSpng/Sim/Response.h"
#include "WireCellSpng/Sim/Noise.h"

#if __has_include(<c10/cuda/CUDACachingAllocator.h>)
#include <c10/cuda/CUDACachingAllocator.h>
#define SIMNG_HAVE_CUDA_STATS 1
#endif

#include <algorithm>
#include <chrono>
#include <iostream>
#include <string>

using namespace WireCell::SPNG::Sim;
using torch::indexing::Slice;
using torch::indexing::None;

namespace {
    using clk = std::chrono::steady_clock;

    void sync(const torch::Device& dev) {
        if (dev.is_cuda()) torch::cuda::synchronize();
    }

    /// Peak CUDA memory (GB) allocated by torch since the last reset_peak().
    double peak_gb(const torch::Device& dev) {
#ifdef SIMNG_HAVE_CUDA_STATS
        if (dev.is_cuda()) {
            auto st = c10::cuda::CUDACachingAllocator::getDeviceStats(dev.index() < 0 ? 0 : dev.index());
            return st.allocated_bytes[0].peak / 1e9;
        }
#endif
        return 0;
    }
    void reset_peak(const torch::Device& dev) {
#ifdef SIMNG_HAVE_CUDA_STATS
        if (dev.is_cuda()) {
            c10::cuda::CUDACachingAllocator::resetPeakStats(dev.index() < 0 ? 0 : dev.index());
        }
#endif
    }

    template <typename F>
    double timeit(const torch::Device& dev, int repeat, F&& f) {
        sync(dev);
        reset_peak(dev);
        f();  // warm up
        sync(dev);
        auto t0 = clk::now();
        for (int i = 0; i < repeat; ++i) f();
        sync(dev);
        return std::chrono::duration<double>(clk::now() - t0).count() / repeat;
    }
}

int main(int argc, char* argv[])
{
    const int64_t ndepos = argc > 1 ? std::stoll(argv[1]) : 100000;
    const std::string devname = argc > 2 ? argv[2] : "cpu";
    const int64_t bsize = argc > 3 ? std::stoll(argv[3]) : 0;
    const int repeat = argc > 4 ? std::stoi(argv[4]) : 3;
    const int64_t chunk_ticks = argc > 5 ? std::stoll(argv[5]) : 64;
    torch::Device dev(devname == "cpu" ? torch::kCPU : torch::kCUDA);
    torch::NoGradGuard ng;
    auto f64 = torch::TensorOptions().dtype(torch::kFloat64).device(dev);
    auto f32 = torch::TensorOptions().dtype(torch::kFloat32).device(dev);
    auto gen = at::globalContext().defaultGenerator(dev).clone();
    gen.set_current_seed(1);

    PlaneGeom geom;
    geom.pmin = 0; geom.pitch = 5.0; geom.nwires = 1000; geom.nimp = 10;
    Binning1D tb{0.0, 500.0, 6000};
    const double speed = 1.6e-3;

    // Tracks of 1 mm steps.
    const int64_t nstep = 100;
    const int64_t ntrk = std::max<int64_t>(1, ndepos / nstep);
    auto start_p = torch::rand({ntrk, 1}, gen, f64) * 4800 + 100;
    auto start_t = torch::rand({ntrk, 1}, gen, f64) * 2.5e6 + 1e5;
    auto ang = torch::rand({ntrk, 1}, gen, f64) * M_PI;
    auto s = torch::arange(nstep, f64).unsqueeze(0);
    auto pitch = (start_p + s * torch::cos(ang)).reshape({-1});
    auto time = (start_t + s * torch::sin(ang) / speed * 0.3).reshape({-1});
    const int64_t N = pitch.size(0);
    auto drift = torch::rand({ntrk, 1}, gen, f64).expand({ntrk, nstep}).reshape({-1}) * 3.0e6;
    auto sigT = torch::sqrt(2 * 12e-9 * drift);
    auto sigL = torch::sqrt(2 * 7.2e-9 * drift);
    auto q = torch::full({N}, 5000.0, f64);

    // Synthetic laced kernel: Gaussian-in-time bipolar-ish response per wire offset.
    const int64_t G = 11, K = 21, KT = 200;
    auto t = torch::arange(KT, f64);
    auto d = torch::arange(K, f64) - (K - 1) / 2;
    auto g = torch::arange(G, f64);
    auto kern = torch::exp(-0.5 * ((t - 50) / 5).pow(2)).view({1, 1, KT})
        * torch::exp(-0.5 * (d.view({1, K, 1}) - (g.view({G, 1, 1}) - 5) / 10).pow(2));
    auto bkern = bin_kernel(kern);
    const std::vector<int64_t> steps{geom.nimp}, chunk{2 * geom.nimp, chunk_ticks};

    std::cout << "ndepos=" << N << " device=" << devname << " batch=" << bsize << "\n";

    // Dense raster alone (gen BinnedDiffusion), then raster + convolution.
    double traster = timeit(dev, repeat, [&]() {
        gen_raster(pitch, sigT, time, sigL / speed, q, geom, tb, 3.0, true,
                   std::nullopt, bsize > 0 ? 100 * bsize : 0);
    });
    std::cout << "raster   " << traster << " s  peak " << peak_gb(dev) << " GB\n";
    LacedConvolver conv(kern);   // float32, cached kernel spectra
    double tconv = timeit(dev, repeat, [&]() {
        auto cg = gen_raster(pitch, sigT, time, sigL / speed, q, geom, tb, 3.0, true,
                             std::nullopt, bsize > 0 ? 100 * bsize : 0);
        conv(cg.charge.unsqueeze(0));
    });
    std::cout << "dense32  " << tconv << " s  peak " << peak_gb(dev) << " GB  (LacedConvolver float32)\n";

    // Dense (gen algorithm).
    double ndense = 0;
    double tdense = timeit(dev, repeat, [&]() {
        auto cg = gen_raster(pitch, sigT, time, sigL / speed, q, geom, tb, 3.0, true,
                             std::nullopt, bsize > 0 ? 100 * bsize : 0);
        auto out = laced_convolve(cg.charge.unsqueeze(0), kern);  // float64, uncached
        ndense = out.numel();
    });
    std::cout << "dense    " << tdense << " s  peak " << peak_gb(dev) << " GB  (output " << ndense << " samples)\n";

    // Per-stage peak memory (GB) of the last block/segment run.
    double pk_raster = 0, pk_chunk = 0, pk_conv = 0;
    auto block_run = [&](const Block& qb) {
        sync(dev);
        pk_raster = peak_gb(dev);
        reset_peak(dev);
        auto chunks = chunksum(qb, chunk);
        sync(dev);
        pk_chunk = peak_gb(dev);
        reset_peak(dev);
        const int64_t bs = bsize > 0 ? bsize : std::max<int64_t>(chunks.nbatches(), 1);
        torch::Tensor dense = torch::zeros({geom.nwires, tb.nbins}, f64);
        int64_t nchunks = chunks.nbatches();
        for (const auto& part : split(chunks, bs)) {
            auto cur = block_convolve(part, bkern, steps);
            dense += to_dense(cur, {0, 0}, {geom.nwires, tb.nbins});
        }
        sync(dev);
        pk_conv = peak_gb(dev);
        return nchunks;
    };

    int64_t nchunks = 0;
    double tblock = timeit(dev, repeat, [&]() {
        sync(dev);
        reset_peak(dev);
        auto c = torch::stack({pitch, time}, 1);
        auto sg = torch::stack({sigT, sigL / speed}, 1);
        auto qb = raster_depos(c, sg, q, {geom.pmin, tb.min}, {geom.impact(), tb.size},
                               {3.0, 3.0}, true);
        nchunks = block_run(qb);
    });
    std::cout << "block    " << tblock << " s  peak " << std::max({pk_raster, pk_chunk, pk_conv}) << " GB  (" << nchunks << " chunks)\n";
    std::cout << "  stage peaks: raster " << pk_raster << " chunksum " << pk_chunk
              << " convolve " << pk_conv << " GB\n";

    // Segments: consecutive steps of each track as segments.
    auto p2 = pitch.view({ntrk, nstep});
    auto t2 = time.view({ntrk, nstep});
    auto X0 = torch::stack({p2.index({Slice(), Slice(0, -1)}).reshape({-1}),
                            t2.index({Slice(), Slice(0, -1)}).reshape({-1})}, 1);
    auto X1 = torch::stack({p2.index({Slice(), Slice(1, None)}).reshape({-1}),
                            t2.index({Slice(), Slice(1, None)}).reshape({-1})}, 1);
    auto sT2 = sigT.view({ntrk, nstep}).index({Slice(), Slice(0, -1)}).reshape({-1});
    auto sL2 = sigL.view({ntrk, nstep}).index({Slice(), Slice(0, -1)}).reshape({-1});
    auto sgs = torch::stack({sT2, sL2 / speed}, 1);
    auto qs = torch::full({X0.size(0)}, 5000.0, f64);
    double tseg = timeit(dev, repeat, [&]() {
        sync(dev);
        reset_peak(dev);
        auto qb = raster_segments(qs, X0, X1, sgs, {geom.pmin, tb.min},
                                  {geom.impact(), tb.size}, {3.0, 3.0}, {2, 2});
        nchunks = block_run(qb);
    });
    std::cout << "segments " << tseg << " s  peak " << std::max({pk_raster, pk_chunk, pk_conv}) << " GB  (" << X0.size(0) << " segments, " << nchunks << " chunks)\n";
    std::cout << "  stage peaks: raster " << pk_raster << " chunksum " << pk_chunk
              << " convolve " << pk_conv << " GB\n";

    // Noise.
    auto sigma = torch::ones({1000, 6000}, f32);
    RecycledNormals rec(12000, 0.04, f32, gen);
    FreshNormals fre(f32, gen);
    double trec = timeit(dev, repeat, [&]() { noise_waveforms(sigma, rec); });
    double tfre = timeit(dev, repeat, [&]() { noise_waveforms(sigma, fre); });
    std::cout << "noise    recycled " << trec << " s  fresh " << tfre << " s  (1000 x 6000)\n";
    return 0;
}
