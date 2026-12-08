/** @file SimCoreNoise.cxx
    @brief simng core: noise generation.  See Sim/Noise.h.
 */
#include "WireCellSpng/Sim/Noise.h"

#include <cmath>
#include <numeric>
#include <stdexcept>

using torch::indexing::Slice;
using torch::indexing::None;

namespace WireCell::SPNG::Sim {

    FreshNormals::FreshNormals(torch::TensorOptions opts, std::optional<torch::Generator> gen)
        : m_opts(opts), m_gen(gen)
    {
    }

    torch::Tensor FreshNormals::draw(int64_t rows, int64_t n)
    {
        return torch::randn({rows, n}, m_gen, m_opts);
    }

    int64_t nearest_coprime(int64_t number, int64_t target)
    {
        if (number < 2) return 1;
        target = std::max<int64_t>(target, 1);
        for (int64_t delta = 0; delta < number; ++delta) {
            const int64_t lo = target - delta;
            if (lo >= 1 && std::gcd(lo, number) == 1) return lo;
            const int64_t hi = target + delta;
            if (std::gcd(hi, number) == 1) return hi;
        }
        return 1;
    }

    RecycledNormals::RecycledNormals(int64_t capacity, double repfrac,
                                     torch::TensorOptions opts,
                                     std::optional<torch::Generator> gen)
        : m_gen(gen)
    {
        if (capacity < 2) {
            throw std::invalid_argument("RecycledNormals: capacity must be at least 2");
        }
        if (repfrac <= 0) {
            throw std::invalid_argument("RecycledNormals: replacement fraction must be positive");
        }
        m_ring = torch::randn({capacity}, m_gen, opts);
        int64_t jump = (int64_t)(1.0 / repfrac);
        jump = std::max<int64_t>(jump, 1);
        jump = std::min<int64_t>(jump, capacity - 1);
        m_stride = nearest_coprime(capacity, jump);
    }

    torch::Tensor RecycledNormals::draw(int64_t rows, int64_t n)
    {
        const int64_t cap = m_ring.size(0);
        auto iopts = torch::TensorOptions().dtype(torch::kInt64).device(m_ring.device());
        auto start = torch::randint(cap, {rows, 1}, m_gen, iopts);
        auto idx = torch::remainder(start + torch::arange(n, iopts).unsqueeze(0), cap);
        auto vals = m_ring.index({idx}); // (rows, n), a copy
        // Freshen columns 0, stride, 2*stride, ... and write them back.
        auto fcols = torch::arange(0, n, m_stride, iopts);
        const int64_t nf = fcols.size(0);
        if (nf) {
            auto fresh = torch::randn({rows, nf}, m_gen, m_ring.options());
            vals.index_put_({Slice(), fcols}, fresh);
            auto fidx = idx.index({Slice(), fcols});
            m_ring.index_put_({fidx.reshape({-1})}, fresh.reshape({-1}));
        }
        return vals;
    }

    torch::Tensor mode_from_mean(const torch::Tensor& mean)
    {
        return mean * std::sqrt(2.0 / M_PI);
    }

    torch::Tensor noise_waveforms(const torch::Tensor& sigma, NormalSource& src)
    {
        if (sigma.dim() != 2) {
            throw std::invalid_argument("noise_waveforms: sigma must be (R, N)");
        }
        const int64_t R = sigma.size(0);
        const int64_t N = sigma.size(1);
        const int64_t nextra = (N + 1) % 2;  // even: 1, odd: 0
        const int64_t nhalf = N / 2;
        auto normals = src.draw(R, 2*(nhalf + nextra) + 1).to(sigma.dtype());
        // Bin k in [0, nhalf]: sigma_k * (n[k] + i n[k + nhalf]), as GeneratorN.
        auto re = normals.index({Slice(), Slice(0, nhalf + 1)});
        auto im = normals.index({Slice(), Slice(nhalf, 2*nhalf + 1)});
        auto s = sigma.index({Slice(), Slice(0, nhalf + 1)});
        auto spec = torch::complex(s * re, s * im);
        // DC (and Nyquist if even) must be real: take the modulus.
        auto mag = spec.abs();
        auto zeros = torch::zeros_like(mag);
        auto fix = torch::zeros({nhalf + 1}, torch::TensorOptions().dtype(torch::kBool)
                                .device(sigma.device()));
        fix.index_put_({0}, true);
        if (nextra) fix.index_put_({nhalf}, true);
        spec = torch::where(fix.unsqueeze(0), torch::complex(mag, zeros), spec);
        return torch::fft::irfft(spec, N, 1);
    }

    torch::Tensor coherent_noise(const torch::Tensor& group_sigma,
                                 const torch::Tensor& row_group,
                                 NormalSource& src)
    {
        auto gw = noise_waveforms(group_sigma, src);              // (G, N)
        auto rg = row_group.to(torch::kInt64).to(gw.device());
        auto has = rg >= 0;
        auto safe = torch::where(has, rg, torch::zeros_like(rg));
        auto out = gw.index({safe});                               // (R, N)
        return out * has.unsqueeze(1).to(out.dtype());
    }

}
