/** @file doctest-simng-core.cxx
    @brief Unit tests of the simng core (spng/inc/WireCellSpng/Sim/).
 */
#include <set>
#include "WireCellSpng/Sim/Block.h"
#include "WireCellSpng/Sim/Raster.h"
#include "WireCellSpng/Sim/Response.h"
#include "WireCellSpng/Sim/Convolve.h"
#include "WireCellSpng/Sim/Drift.h"
#include "WireCellSpng/Sim/Noise.h"
#include "WireCellSpng/Sim/Digitize.h"
#include "WireCellSpng/Sim/Segment.h"
#include "WireCellSpng/Testing.h"

#include <cmath>
#include <map>
#include <tuple>

using namespace WireCell::SPNG::Sim;
using torch::indexing::Slice;
using torch::indexing::None;

namespace {
    const auto f64 = torch::TensorOptions().dtype(torch::kFloat64);
    const auto i64 = torch::TensorOptions().dtype(torch::kInt64);

    double maxabs(const torch::Tensor& t) { return t.abs().max().item<double>(); }

    Block random_block(int64_t B, std::vector<int64_t> shape, int64_t span, uint64_t seed)
    {
        auto gen = torch::make_generator<torch::CPUGeneratorImpl>(seed);
        const int64_t D = shape.size();
        auto loc = torch::randint(-span, span, {B, D}, gen, i64);
        std::vector<int64_t> dshape(shape);
        dshape.insert(dshape.begin(), B);
        auto dat = torch::rand(dshape, gen, f64);
        return Block(loc, dat);
    }
}

TEST_SUITE("spng simng block") {

    TEST_CASE("block chunksum preserves dense content and aligns") {
        for (auto shape : std::vector<std::vector<int64_t>>{{7, 13}, {5, 6, 9}}) {
            auto blk = random_block(20, shape, 30, 42);
            std::vector<int64_t> cs(shape.size(), 4);
            auto cs1 = chunksum(blk, cs);
            auto ck = chunkify(blk, cs);
            auto acc = accumulate(ck);

            auto [org, shp] = bounds(blk);
            // pad dense span to cover aligned chunks
            for (size_t d = 0; d < shp.size(); ++d) {
                org[d] -= 8; shp[d] += 16;
            }
            auto d0 = to_dense(blk, org, shp);
            auto d1 = to_dense(cs1, org, shp);
            auto d2 = to_dense(ck, org, shp);
            auto d3 = to_dense(acc, org, shp);
            CHECK(maxabs(d0 - d1) < 1e-12);
            CHECK(maxabs(d0 - d2) < 1e-12);
            CHECK(maxabs(d0 - d3) < 1e-12);
            CHECK(cs1.nbatches() == acc.nbatches());
            CHECK(ck.nbatches() >= acc.nbatches());
            auto cst = torch::tensor(cs, i64);
            CHECK(torch::remainder(cs1.location, cst).eq(0).all().item<bool>());
            // locations unique after summing
            auto [u, inv, cnt] = torch::unique_dim(cs1.location, 0);
            CHECK(u.size(0) == cs1.nbatches());
        }
    }

    TEST_CASE("block threshold drops empty chunks") {
        Block blk(torch::tensor({{0, 0}}, i64), torch::zeros({1, 4, 4}, f64));
        blk.data.index_put_({0, 0, 0}, 1.0);
        auto c = chunksum(blk, {2, 2}, 0.0);
        CHECK(c.nbatches() == 1);
        auto c2 = chunksum(blk, {2, 2});
        CHECK(c2.nbatches() == 4);
    }

    TEST_CASE("block split concat slice") {
        auto blk = random_block(10, {3, 4}, 5, 7);
        auto parts = split(blk, 3);
        CHECK(parts.size() == 4);
        CHECK(parts.back().nbatches() == 1);
        auto back = concat(parts);
        CHECK(maxabs(back.data - blk.data) == 0);
        CHECK(back.location.eq(blk.location).all().item<bool>());

        auto sl = slice(blk, {1, 2}, {2, 2});
        CHECK(sl.shape() == std::vector<int64_t>{2, 2});
        CHECK(maxabs(sl.data - blk.data.index({Slice(), Slice(1,3), Slice(2,4)})) == 0);
        CHECK(sl.location.index({0,0}).item<int64_t>() == blk.location.index({0,0}).item<int64_t>() + 1);
    }

    TEST_CASE("block to_dense crops") {
        Block blk(torch::tensor({{-1, 0}}, i64), torch::ones({1, 3, 2}, f64));
        auto d = to_dense(blk, {0, 0}, {2, 2});
        CHECK(d.sum().item<double>() == doctest::Approx(4.0));
    }
}

TEST_SUITE("spng simng raster") {

    TEST_CASE("raster_depos conserves charge and centers") {
        auto c = torch::tensor({{10.3, 50.0}, {0.0, 0.0}}, f64);
        auto s = torch::tensor({{1.0, 2.0}, {0.0, 0.5}}, f64);
        auto q = torch::tensor({1000.0, -50.0}, f64);
        auto blk = raster_depos(c, s, q, {0.0, 0.0}, {0.5, 1.0}, {5.0, 5.0});
        auto sums = blk.data.reshape({2, -1}).sum(1);
        CHECK(sums[0].item<double>() == doctest::Approx(1000.0).epsilon(1e-5));
        CHECK(sums[1].item<double>() == doctest::Approx(-50.0).epsilon(1e-5));
        // zero sigma in dim 0: all in one row
        auto rows = blk.data[1].abs().sum(1);
        CHECK(torch::count_nonzero(rows).item<int64_t>() == 1);
        // the bin holding the center is in the middle of the box
        auto shp = blk.shape();
        auto mid0 = blk.location.index({0, 0}).item<int64_t>() + (shp[0]-1)/2;
        CHECK(mid0 == (int64_t)std::floor(10.3/0.5));

        auto blk3 = raster_depos(torch::tensor({{1.0, 2.0, 3.0}}, f64),
                                 torch::tensor({{0.3, 0.3, 0.3}}, f64),
                                 torch::tensor({7.0}, f64),
                                 {0,0,0}, {0.1,0.1,0.1}, {2,2,2}, true);
        CHECK(blk3.data.sum().item<double>() == doctest::Approx(7.0));
        CHECK(blk3.vdim() == 3);
    }

    // A scalar transcription of Gen::GaussianDiffusion + get_charge_vec used
    // to check the vectorized gen_raster().
    std::map<std::tuple<int,int,int>, double>
    gen_reference(const std::vector<double>& pc, const std::vector<double>& ps,
                  const std::vector<double>& tc, const std::vector<double>& ts,
                  const std::vector<double>& q, const PlaneGeom& g,
                  const Binning1D& tb, double nsigma)
    {
        std::map<std::tuple<int,int,int>, double> out;
        const double imp = g.impact();
        const int nimptot = g.nwires * g.nimp;
        auto binint = [](double start, double step, int n, double c, double s) {
            std::vector<double> b(n, 0.0);
            if (s == 0) { b.assign(1, 1.0); return b; }
            for (int i = 0; i < n; ++i) {
                b[i] = 0.5*std::erf((start + step*(i+1) - c)/(std::sqrt(2.0)*s))
                    - 0.5*std::erf((start + step*i - c)/(std::sqrt(2.0)*s));
            }
            return b;
        };
        auto bin = [](double v, double mn, double sz) { return int((v - mn)/sz); };
        for (size_t n = 0; n < q.size(); ++n) {
            const double p = pc[n] - g.pmin;
            auto acc = [&](double c, double s, double lo, double hi) {
                double nmin = s > 0 ? (lo - c)/s : lo - c;
                double nmax = s > 0 ? (hi - c)/s : hi - c;
                double eff = s > 0 ? nsigma : 0;
                return !(nmin > eff || nmax < -eff);
            };
            if (!acc(tc[n], ts[n], tb.min, tb.max())) continue;
            if (!acc(p, ps[n], 0, nimptot*imp)) continue;
            int t0 = std::max(bin(tc[n] - nsigma*ts[n], tb.min, tb.size), 0);
            int t1 = std::min(bin(tc[n] + nsigma*ts[n], tb.min, tb.size) + 1, (int)tb.nbins);
            int p0 = std::max(bin(p - nsigma*ps[n], 0, imp), 0);
            int p1 = std::min(bin(p + nsigma*ps[n], 0, imp) + 1, nimptot);
            int nt = t1 - t0, np = p1 - p0;
            if (nt <= 0 || np <= 0) continue;
            auto tv = binint(tb.min + t0*tb.size, tb.size, nt, tc[n], ts[n]);
            auto pv = binint(p0*imp, imp, np, p, ps[n]);
            std::vector<double> wt(np);
            if (ps[n] == 0) { wt[0] = (p0*imp + imp - p)/imp; }
            else {
                for (int i = 0; i < np; ++i) {
                    double x1 = p0*imp + i*imp, x2 = x1 + imp;
                    double g1 = std::exp(-0.5*std::pow((x1-p)/ps[n],2));
                    double g2 = std::exp(-0.5*std::pow((x2-p)/ps[n],2));
                    wt[i] = -1.0*ps[n]/(x1-x2)*(g2-g1)/std::sqrt(2*M_PI)/pv[i] + (p-x2)/(x1-x2);
                }
            }
            double raw = 0;
            for (auto a : pv) for (auto b : tv) raw += a*b;
            for (int i = 0; i < np; ++i) {
                int k = p0 + i;
                if (k < 0 || k >= nimptot) continue;
                int w = k / g.nimp, r = k % g.nimp;
                for (int j = 0; j < nt; ++j) {
                    double v = pv[i]*tv[j]*q[n]/raw;
                    out[{r, w, t0+j}] += v*wt[i];
                    out[{r+1, w, t0+j}] += v*(1-wt[i]);
                }
            }
        }
        return out;
    }

    TEST_CASE("gen_raster matches scalar gen transcription") {
        PlaneGeom g;
        g.pmin = -10.0; g.pitch = 4.71; g.nwires = 20; g.nimp = 10;
        Binning1D tb{0.0, 500.0, 200};
        std::vector<double> pc{0.0, 3.3, -9.0, 100.0, 30.0, 12.0},
            ps{1.0, 0.0, 2.0, 1.5, 0.7, 3.0},
            tc{20000., 1000., 50., 30000., 99900., 40000.},
            ts{800., 300., 0.0, 500., 1000., 2000.},
            q{1000., 500., 200., 300., 50., 1e4};
        auto ref = gen_reference(pc, ps, tc, ts, q, g, tb, 3.0);
        auto cg = gen_raster(torch::tensor(pc, f64), torch::tensor(ps, f64),
                             torch::tensor(tc, f64), torch::tensor(ts, f64),
                             torch::tensor(q, f64), g, tb, 3.0, true, std::nullopt, 0,
                             torch::kFloat64);
        double refsum = 0, maxdiff = 0;
        for (auto& [k, v] : ref) {
            auto [r, w, t] = k;
            refsum += v;
            int64_t wi = w - cg.wire0, ti = t - cg.tick0;
            REQUIRE(wi >= 0); REQUIRE(ti >= 0);
            REQUIRE(wi < cg.charge.size(1)); REQUIRE(ti < cg.charge.size(2));
            maxdiff = std::max(maxdiff, std::abs(cg.charge.index({r, wi, ti}).item<double>() - v));
        }
        CHECK(maxdiff < 1e-6);
        CHECK(cg.charge.sum().item<double>() == doctest::Approx(refsum).epsilon(1e-10));
        CHECK(cg.ndepos == 5); // the pc=100 depo lies beyond the plane
        auto cg2 = gen_raster(torch::tensor(pc, f64), torch::tensor(ps, f64),
                              torch::tensor(tc, f64), torch::tensor(ts, f64),
                              torch::tensor(q, f64), g, tb, 3.0, true, std::nullopt, 2,
                              torch::kFloat64);
        CHECK(cg2.wire0 == cg.wire0);
        CHECK(cg2.tick0 == cg.tick0);
        REQUIRE(cg2.charge.sizes() == cg.charge.sizes());
        CHECK(maxabs(cg2.charge - cg.charge) < 1e-9);
        // gen's own float32 grid: the same to float rounding
        auto cg3 = gen_raster(torch::tensor(pc, f64), torch::tensor(ps, f64),
                              torch::tensor(tc, f64), torch::tensor(ts, f64),
                              torch::tensor(q, f64), g, tb, 3.0);
        CHECK((cg3.charge.scalar_type() == torch::kFloat32));
        CHECK(maxabs(cg3.charge.to(torch::kFloat64) - cg.charge) < 1e-6 * cg.charge.abs().max().item<double>());
    }

    TEST_CASE("gen_raster linear split preserves first moment") {
        PlaneGeom g;
        g.pmin = 0; g.pitch = 5.0; g.nwires = 10; g.nimp = 10;
        Binning1D tb{0, 500, 100};
        const double p = 23.37;
        auto cg = gen_raster(torch::tensor({p}, f64), torch::tensor({1.3}, f64),
                             torch::tensor({20000.}, f64), torch::tensor({1000.}, f64),
                             torch::tensor({1.0}, f64), g, tb, 3.0);
        auto byp = cg.charge.sum(2); // (G, W)
        double m = 0, tot = 0;
        for (int64_t gi = 0; gi < byp.size(0); ++gi) {
            for (int64_t w = 0; w < byp.size(1); ++w) {
                double pos = (cg.wire0 + w) * g.pitch + gi * g.impact();
                double v = byp.index({gi, w}).item<double>();
                m += v*pos; tot += v;
            }
        }
        CHECK(tot == doctest::Approx(1.0));
        CHECK(m/tot == doctest::Approx(p).epsilon(1e-4));
    }
}

TEST_SUITE("spng simng response") {

    // The dune 21-wire FR layout: region w holds paths from -p/2 to its center.
    std::vector<double> dune_pitchpos(double pitch = 4.71, int nwh = 10)
    {
        std::vector<double> pp;
        for (int w = -nwh; w <= nwh; ++w) {
            for (int i = 0; i < 6; ++i) {
                pp.push_back(w*pitch - pitch/2 + i*pitch/10);
            }
        }
        return pp;
    }

    TEST_CASE("impact table reproduces PIR mirror and closest") {
        auto pp = dune_pitchpos();
        const int64_t np = pp.size();
        auto wf = torch::arange(np, f64).unsqueeze(1).expand({np, 4}).contiguous();
        auto it = gen_impact_table(wf, pp, 4.71);
        CHECK(it.region_size.size() == 21);
        CHECK(it.nimp_per_wire == 11);
        CHECK(it.region_size[10] == 11);
        CHECK(it.pitch == doctest::Approx(4.71));
        CHECK(it.impact == doctest::Approx(0.471));
        auto mark = [&](double rel) { return impact_closest(it, rel)[0].item<double>(); };
        // wire 0 center path is index 65 (w=0 block starts at 60)
        CHECK(mark(0.0) == 65);
        CHECK(mark(-2.355+1e-6) == 60);
        CHECK(mark(+2.355-1e-6) == 60);  // mirror
        CHECK(mark(+0.471) == 64);
        CHECK(mark(-0.471) == 64);
        // far region, direct side
        CHECK(mark(-47.1) == 5);
        CHECK_THROWS(impact_closest(it, 60.0));
    }

    TEST_CASE("dense and bin kernels") {
        auto pp = dune_pitchpos();
        const int64_t np = pp.size();
        auto wf = torch::arange(np, f64).unsqueeze(1).expand({np, 3}).contiguous();
        auto it = gen_impact_table(wf, pp, 4.71);
        auto dk = gen_dense_kernel(it);
        CHECK(dk.size(0) == 11);
        CHECK(dk.size(1) == 21);
        // g=5, d=0 is the wire center path
        CHECK(dk.index({5, 10, 0}).item<double>() == 65);
        // mirror symmetry: kernel[g, d] and kernel[G-1-g, -d] use paths at
        // mirrored pitch positions.
        for (int g = 1; g < 10; ++g) {
            for (int k = 1; k < 20; ++k) {
                const int a = dk.index({g, k, 0}).item<double>();
                const int b = dk.index({10-g, 20-k, 0}).item<double>();
                CHECK(std::abs(pp[a]) == doctest::Approx(std::abs(pp[b])));
            }
        }
        auto bk = bin_kernel(dk);
        CHECK(bk.size(0) == 10);
        CHECK(bk.index({0, 10, 0}).item<double>()
              == doctest::Approx(0.5*(dk.index({0,10,0}).item<double>()
                                      + dk.index({1,10,0}).item<double>())));
    }

    TEST_CASE("gen path waveforms integrate the FR") {
        const double fr_period = 100.0, tick = 500.0;
        const int64_t nfine = 1000;
        auto t = torch::arange(nfine, f64) * fr_period;
        // a smooth unipolar current pulse
        auto cur = torch::exp(-0.5*((t - 40000.0)/3000.0).pow(2)).unsqueeze(0);
        auto wf = gen_path_waveforms(cur, fr_period, tick, {}, 200, 300);
        CHECK(wf.size(1) == 300);
        CHECK(wf.sum().item<double>() == doctest::Approx(cur.sum().item<double>()*fr_period).epsilon(1e-6));
        CHECK(maxabs(wf.index({Slice(), Slice(200, None)})) == 0);
        // a delta electronics response changes nothing
        auto delta = torch::zeros({200}, f64);
        delta.index_put_({0}, 1.0);
        auto wf2 = gen_path_waveforms(cur, fr_period, tick, {delta}, 200, 300);
        CHECK(maxabs(wf - wf2) < 1e-9);
    }

    TEST_CASE("quadrant copy and laces") {
        auto raw = torch::arange(2*2*1, f64).view({2,2,1});
        auto full = quadrant_copy(raw);
        CHECK(full.size(0) == 4);
        CHECK(full.index({2,2,0}).item<double>() == 0);
        CHECK(full.index({1,1,0}).item<double>() == 0);
        CHECK(full.index({3,3,0}).item<double>() == 3);
        CHECK(full.index({0,0,0}).item<double>() == 3);

        auto il = torch::arange(6*4*2, f64).view({6, 4, 2});
        auto k = laces_from_interlaced(il, {3, 2});
        CHECK(k.sizes().vec() == std::vector<int64_t>{6, 2, 2, 2});
        // lace (r0=1, r1=1) -> index 1*2+1=3; spatial (k0=1, k1=0): fine (1*3+1, 0*2+1)
        CHECK(k.index({3, 1, 0, 1}).item<double>() == il.index({4, 1, 1}).item<double>());

        auto nd = ndlarsim(torch::rand({10, 10, 5}, f64), 10);
        CHECK(nd.sizes().vec() == std::vector<int64_t>{20, 20, 5});
    }
}

TEST_SUITE("spng simng convolve") {

    TEST_CASE("ladder_size is a few FFT-friendly sizes") {
        CHECK(ladder_size(1) == 1);
        CHECK(ladder_size(16) == 16);
        CHECK(ladder_size(17) == 18);
        CHECK(ladder_size(31) == 32);
        CHECK(ladder_size(5011) == 5120);
        CHECK(ladder_size(6199) == 7168);
        std::set<int64_t> seen;
        for (int64_t n = 17; n <= 8192; ++n) {
            const int64_t m = ladder_size(n);
            REQUIRE(m >= n);
            CHECK(m < 1.26 * n);
            int64_t r = m;
            for (int64_t p : {2, 3, 5, 7}) while (r % p == 0) r /= p;
            CHECK(r == 1);
            seen.insert(m);
        }
        CHECK(seen.size() <= 6 * 10);  // 6 per octave
        CHECK(ladder_size(17, false) == 32);
        CHECK(ladder_size(5011, false) == 8192);
        CHECK(ladder_size(4096, false) == 4096);
    }

    TEST_CASE("laced_convolve equals direct sum of 2D convolutions") {
        auto gen = torch::make_generator<torch::CPUGeneratorImpl>(3);
        auto x = torch::rand({2, 3, 5, 7}, gen, f64);
        auto k = torch::rand({3, 3, 4}, gen, f64);
        auto y = laced_convolve(x, k);
        CHECK(y.sizes().vec() == std::vector<int64_t>{2, 7, 10});
        // direct
        auto ref = torch::zeros({2, 7, 10}, f64);
        for (int b = 0; b < 2; ++b)
            for (int g = 0; g < 3; ++g)
                for (int i = 0; i < 5; ++i)
                    for (int j = 0; j < 7; ++j)
                        ref.index({b, Slice(i, i+3), Slice(j, j+4)}) += x.index({b,g,i,j}) * k[g];
        CHECK(maxabs(y - ref) < 1e-10);
        auto y2 = laced_convolve(x, k, {16, 16});
        CHECK(maxabs(y2 - ref) < 1e-10);
        // A batch not on the ladder (17 -> 18) is padded internally.
        auto x17 = torch::rand({17, 3, 5, 7}, gen, f64);
        auto y17 = laced_convolve(x17, k);
        REQUIRE(y17.size(0) == 17);
        CHECK(maxabs(y17[16] - laced_convolve(x17.narrow(0, 16, 1), k)[0]) < 1e-10);
    }

    TEST_CASE("snap_size is 2^a or 3 2^a") {
        CHECK(snap_size(10) == 10);
        CHECK(snap_size(17) == 24);
        CHECK(snap_size(25) == 32);
        CHECK(snap_size(1100) == 1536);
        CHECK(snap_size(6200) == 8192);
        CHECK(snap_size(6144) == 6144);
        for (int64_t n = 17; n < 70000; n += 37) {
            const int64_t m = snap_size(n);
            REQUIRE(m >= n);
            CHECK(m <= 1.5 * n + 1);
        }
    }

    TEST_CASE("LacedConvolver: cache, lace batching and float32") {
        auto gen = torch::make_generator<torch::CPUGeneratorImpl>(7);
        auto x = torch::rand({3, 5, 9, 40}, gen, f64);
        auto k = torch::rand({5, 7, 30}, gen, f64);
        auto ref = laced_convolve(x, k);       // float64, one lace at a time

        LacedConvolver::Options o64;
        o64.dtype = torch::kFloat64;
        o64.lace_bytes = 1LL << 30;            // all laces in one batched DFT
        LacedConvolver c64(k, o64);
        CHECK(c64.ncached() == 0);
        auto y = c64(x);
        CHECK(c64.ncached() == 1);
        CHECK(maxabs(y - ref) < 1e-10);
        auto y2 = c64(x.narrow(0, 0, 2));      // same DFT shape: cache reused
        CHECK(c64.ncached() == 1);
        CHECK(maxabs(y2 - ref.narrow(0, 0, 2)) < 1e-10);
        c64(torch::rand({1, 5, 30, 40}, gen, f64));  // another shape
        CHECK(c64.ncached() == 2);

        LacedConvolver c32(k);                 // defaults: float32
        auto z = c32(x);
        CHECK((z.scalar_type() == torch::kFloat32));
        const double scale = ref.abs().max().item<double>();
        CHECK(maxabs(z.to(torch::kFloat64) - ref) < 1e-5 * scale);

        LacedConvolver::Options tiny;          // nothing cacheable, one lace per DFT
        tiny.cache_bytes = 0;
        tiny.lace_bytes = 0;
        LacedConvolver ct(k, tiny);
        auto w = ct(x);
        CHECK(ct.ncached() == 0);
        CHECK(maxabs(w.to(torch::kFloat64) - ref) < 1e-5 * scale);
    }

    TEST_CASE("convolve_time_spectrum equals convolve_time") {
        auto gen = torch::make_generator<torch::CPUGeneratorImpl>(9);
        auto x = torch::rand({4, 100}, gen, f64);
        auto k = torch::rand({60}, gen, f64);
        const int64_t n = 180;
        auto a = convolve_time(x, k, n);
        auto b = convolve_time_spectrum(x, torch::fft::rfft(k, n), n);
        CHECK(maxabs(a - b) < 1e-12);
    }

    TEST_CASE("block_convolve matches dense laced convolution") {
        // Fine charge (pitch bins x ticks), 4 laces per wire.
        const int64_t n = 4;
        auto gen = torch::make_generator<torch::CPUGeneratorImpl>(5);
        auto depos = random_block(6, {9, 11}, 20, 11);
        auto chunks = chunksum(depos, {2*n, 8});
        auto kern = torch::rand({n, 5, 6}, gen, f64);
        auto out = block_convolve(chunks, kern, {n});
        // dense reference from all the charge at once
        auto [org, shp] = bounds(chunks);
        auto dense = to_dense(chunks, org, shp);  // org aligned to n
        auto laces = deinterlace(dense.unsqueeze(0), {n});
        auto dref = laced_convolve(laces, kern)[0];
        std::vector<int64_t> oorg{org[0]/n - 2, org[1]};
        auto dout = to_dense(out, oorg, dref.sizes().vec());
        CHECK(maxabs(dout - dref) < 1e-10);
    }

    TEST_CASE("convolve_time truncates") {
        auto x = torch::zeros({1, 10}, f64);
        x.index_put_({0, 2}, 1.0);
        auto k = torch::tensor({1.0, 2.0, 3.0}, f64);
        auto y = convolve_time(x, k);
        CHECK(y.size(1) == 10);
        CHECK(y.index({0, 4}).item<double>() == doctest::Approx(3.0));
    }
}

TEST_SUITE("spng simng drift") {

    TEST_CASE("drift depos as gen Drifter") {
        // columns q t x y z L T
        auto d = torch::tensor({{1000., 0., 1000., 0., 0., 0., 0.},   // bulk
                                {500., 100., 5., 0., 0., 0., 0.},     // near (anti-drift)
                                {100., 0., -50., 0., 0., 0., 0.},     // outside
                                {0., 0., 500., 0., 0., 0., 0.}},      // zero charge
                               f64);
        std::vector<DriftRegion> regs{{0.0, 10.0, 3000.0}};
        DriftParams p;
        p.speed = 1.6e-3; p.DL = 7.2e-9; p.DT = 12e-9; p.lifetime = 8e6;
        auto res = drift_depos(d, regs, p);
        REQUIRE(res.tensor.size(0) == 2);
        CHECK(res.index[0].item<int64_t>() == 0);
        CHECK(res.index[1].item<int64_t>() == 1);
        const double dt = 990.0 / 1.6e-3;
        auto r0 = res.tensor[0];
        CHECK(r0[DepoCol::x].item<double>() == 10.0);
        CHECK(r0[DepoCol::t].item<double>() == doctest::Approx(dt));
        CHECK(r0[DepoCol::q].item<double>() == doctest::Approx(1000*std::exp(-dt/8e6)));
        CHECK(r0[DepoCol::L].item<double>() == doctest::Approx(std::sqrt(2*7.2e-9*dt)));
        CHECK(r0[DepoCol::T].item<double>() == doctest::Approx(std::sqrt(2*12e-9*dt)));
        auto r1 = res.tensor[1];
        CHECK(r1[DepoCol::t].item<double>() == doctest::Approx(100.0 - 5.0/1.6e-3));
        CHECK(r1[DepoCol::q].item<double>() == 500.0);
        CHECK(r1[DepoCol::L].item<double>() == 0.0);

        // fluctuation keeps integer charges and is reproducible by seed
        p.fluctuate = true;
        auto g1 = torch::make_generator<torch::CPUGeneratorImpl>(9);
        auto g2 = torch::make_generator<torch::CPUGeneratorImpl>(9);
        auto a = drift_depos(d, regs, p, g1);
        auto b = drift_depos(d, regs, p, g2);
        CHECK(maxabs(a.tensor - b.tensor) == 0);
        auto qa = a.tensor[0][DepoCol::q].item<double>();
        CHECK(qa == std::floor(qa));
    }

    TEST_CASE("drift segments") {
        // q t0 x0 y0 z0 t1 x1 y1 z1 L T
        auto s = torch::tensor({{100., 0., 100., 0., 0., 0., 200., 0., 0., 0., 0.}}, f64);
        std::vector<DriftRegion> regs{{0.0, 10.0, 3000.0}};
        DriftParams p;
        p.speed = 1.0; p.DL = 1.0; p.DT = 2.0; p.lifetime = 1e12;
        auto res = drift_segments(s, regs, p);
        auto r = res.tensor[0];
        CHECK(r[SegCol::t0].item<double>() == doctest::Approx(90.0));
        CHECK(r[SegCol::t1].item<double>() == doctest::Approx(190.0));
        CHECK(r[SegCol::x0].item<double>() == 10.0);
        CHECK(r[SegCol::L].item<double>() == doctest::Approx(std::sqrt(2*190.0)));
    }
}

TEST_SUITE("spng simng noise") {

    TEST_CASE("noise waveforms reproduce the mean amplitude spectrum") {
        const int64_t R = 4000, N = 128;
        auto freq = torch::arange(N, f64);
        auto mean = 1.0 + torch::exp(-freq / 10.0);
        mean = mean.unsqueeze(0).expand({R, N}).contiguous();
        auto gen = torch::make_generator<torch::CPUGeneratorImpl>(1);
        FreshNormals src(f64, gen);
        auto w = noise_waveforms(mode_from_mean(mean), src);
        CHECK(w.sizes().vec() == std::vector<int64_t>{R, N});
        // irfft has 1/N normalization: |fft(w)| mean ~ mean spectrum
        auto amp = torch::fft::fft(w, {}, 1).abs().mean(0);
        auto rel = (amp.index({Slice(1, N/2)}) / mean[0].index({Slice(1, N/2)}) - 1.0).abs().max();
        CHECK(rel.item<double>() < 0.05);
    }

    TEST_CASE("recycled normals") {
        auto gen = torch::make_generator<torch::CPUGeneratorImpl>(2);
        RecycledNormals rn(1000, 0.04, f64, gen);
        CHECK(rn.stride() == 23);  // nearest to 25 coprime with 1000
        auto ring0 = rn.ring().clone();
        auto v = rn.draw(500, 257);
        CHECK(v.sizes().vec() == std::vector<int64_t>{500, 257});
        CHECK(v.mean().item<double>() == doctest::Approx(0.0).epsilon(0.02));
        CHECK(v.std().item<double>() == doctest::Approx(1.0).epsilon(0.03));
        CHECK(maxabs(rn.ring() - ring0) > 0);  // ring was refreshed
        // works for odd sizes too
        auto w = noise_waveforms(torch::ones({3, 101}, f64), rn);
        CHECK(w.size(1) == 101);
        CHECK(nearest_coprime(12, 4) == 5);
    }

    TEST_CASE("coherent noise shares waveforms") {
        FreshNormals src(f64);
        auto gs = torch::ones({2, 64}, f64);
        auto w = coherent_noise(gs, torch::tensor({0, 1, 0, -1}, i64), src);
        CHECK(maxabs(w[0] - w[2]) == 0);
        CHECK(maxabs(w[0] - w[1]) > 0);
        CHECK(maxabs(w[3]) == 0);
    }
}

TEST_SUITE("spng simng digitize") {

    TEST_CASE("digitize as gen Digitizer") {
        DigitizeParams p;
        p.gain = 1.0; p.fs_lo = 0.0; p.fs_hi = 2.0; p.resolution = 12; p.round = true;
        auto v = torch::tensor({{-1.0, 0.0, 1.0, 1.9999, 3.0}}, f64);
        auto adc = digitize(v, torch::tensor(0.0, f64), p);
        CHECK(adc[0][0].item<double>() == 0);
        CHECK(adc[0][2].item<double>() == std::round(0.5*4095));
        CHECK(adc[0][3].item<double>() == 4095);
        CHECK(adc[0][4].item<double>() == 4095);
        p.round = false;
        auto adc2 = digitize(v, torch::tensor({0.5}, f64), p);
        CHECK(adc2[0][1].item<double>() == std::floor(0.25*4095));
    }
}

TEST_SUITE("spng simng segment") {

    TEST_CASE("line density equals sum of points") {
        auto Q = torch::tensor({1.0}, f64);
        auto X0 = torch::tensor({{0.0, 0.0, 0.0}}, f64);
        auto X1 = torch::tensor({{3.0, 1.0, -2.0}}, f64);
        auto sig = torch::tensor({{1.0, 0.7, 1.3}}, f64);
        auto x = torch::tensor({{{1.0, 0.2, -0.5}, {4.0, 1.0, -1.0}}}, f64);  // (1,2,3)
        auto rho = qline_density(Q, X0, X1, sig, x);
        // brute force: average of point Gaussians along the line
        const int M = 20000;
        std::vector<double> ref(2, 0);
        for (int m = 0; m < M; ++m) {
            double f = (m + 0.5) / M;
            double c[3] = {3.0*f, 1.0*f, -2.0*f};
            double s[3] = {1.0, 0.7, 1.3};
            for (int k = 0; k < 2; ++k) {
                double e = 0;
                for (int i = 0; i < 3; ++i) {
                    double xi = x.index({0, k, i}).item<double>();
                    e += std::pow((xi - c[i])/s[i], 2);
                }
                ref[k] += std::exp(-0.5*e) / (std::pow(2*M_PI, 1.5)*s[0]*s[1]*s[2]) / M;
            }
        }
        CHECK(rho.index({0,0}).item<double>() == doctest::Approx(ref[0]).epsilon(1e-6));
        CHECK(rho.index({0,1}).item<double>() == doctest::Approx(ref[1]).epsilon(1e-6));
    }

    TEST_CASE("raster_segments conserves charge in 2D and 3D") {
        auto Q = torch::tensor({1000.0, 10.0}, f64);
        auto X0 = torch::tensor({{1.0, 2.0}, {5.0, 5.0}}, f64);
        auto X1 = torch::tensor({{4.0, 2.5}, {5.0, 5.0}}, f64);  // second is a point
        auto sig = torch::tensor({{0.5, 0.4}, {0.3, 0.3}}, f64);
        auto blk = raster_segments(Q, X0, X1, sig, {0,0}, {0.25, 0.25}, {3,3}, {2,2});
        auto sums = blk.data.reshape({2, -1}).sum(1);
        CHECK(sums[0].item<double>() == doctest::Approx(1000.0).epsilon(0.01));
        CHECK(sums[1].item<double>() == doctest::Approx(10.0).epsilon(0.01));
        CHECK(blk.data.min().item<double>() > -1e-9);

        auto Q3 = torch::tensor({100.0}, f64);
        auto blk3 = raster_segments(Q3, torch::tensor({{0.,0.,0.}}, f64),
                                    torch::tensor({{1.,1.,1.}}, f64),
                                    torch::tensor({{0.3,0.3,0.3}}, f64),
                                    {0,0,0}, {0.2,0.2,0.2}, {3,3,3}, {2,2,2});
        CHECK(blk3.data.sum().item<double>() == doctest::Approx(100.0).epsilon(0.01));
        // the segment's centroid is preserved
        auto [org, shp] = bounds(blk3);
        auto d = to_dense(blk3, org, shp);
        auto idx = torch::arange(shp[0], f64);
        double cx = ((d.sum({1,2}) * (idx + org[0] + 0.5) * 0.2).sum() / d.sum()).item<double>();
        CHECK(cx == doctest::Approx(0.5).epsilon(0.01));
    }
}
