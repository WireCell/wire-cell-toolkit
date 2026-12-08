/** @file SimCoreConvolve.cxx
    @brief simng core: laced convolution.  See Sim/Convolve.h.
 */
#include "WireCellSpng/Sim/Convolve.h"

#include <algorithm>
#include <list>
#include <map>
#include <mutex>
#include <stdexcept>
#include <string>

namespace WireCell::SPNG::Sim {

    int64_t ladder_size(int64_t n, bool fine)
    {
        if (n <= 16) return n;
        static const int64_t fine_rungs[] = {16, 18, 20, 24, 28, 30};
        for (int64_t p2 = 1; ; p2 *= 2) {
            if (!fine) {
                if (16 * p2 >= n) return 16 * p2;
                continue;
            }
            for (auto r : fine_rungs) {
                if (r * p2 >= n) return r * p2;
            }
        }
    }

    int64_t snap_size(int64_t n)
    {
        if (n <= 16) return n;
        for (int64_t p2 = 16; ; p2 *= 2) {
            if (p2 >= n) return p2;
            if (3 * p2 / 2 >= n && (3 * p2) % 2 == 0) return 3 * p2 / 2;
        }
    }

    int64_t smooth_size(int64_t n)
    {
        if (n <= 1) return 1;
        for (int64_t m = n; ; ++m) {
            int64_t r = m;
            for (int64_t p : {2, 3, 5, 7}) while (r % p == 0) r /= p;
            if (r == 1) return m;
        }
    }

    torch::Tensor LacedConvolver::capped(const torch::Tensor& laces,
                                         const std::vector<int64_t>& cap) const
    {
        const int64_t nd = m_kernel.dim() - 1;
        if ((int64_t)cap.size() != nd || laces.dim() != nd + 2) {
            throw std::invalid_argument("LacedConvolver::capped: bad cap or laces rank");
        }
        std::vector<int64_t> shape(nd);
        for (int64_t d = 0; d < nd; ++d) {
            const int64_t lin = laces.size(d+2) + m_kernel.size(d+1) - 1;
            shape[d] = std::min(snap_size(lin), std::max(cap[d], lin));
        }
        return (*this)(laces, shape);
    }

    struct LacedConvolver::Cache {
        std::mutex mutex;
        // LRU of (key, spectra); most recent at front
        std::list<std::pair<std::string, torch::Tensor>> lru;
        std::map<std::string, std::list<std::pair<std::string, torch::Tensor>>::iterator> index;
        std::map<std::string, torch::Tensor> kernels;  // kernel per device
        int64_t bytes{0};
    };

    LacedConvolver::LacedConvolver(const torch::Tensor& kernel, Options opt)
        : m_kernel(kernel.to(opt.dtype).contiguous())
        , m_opt(opt)
        , m_cache(std::make_shared<Cache>())
    {
        if (opt.dtype != torch::kFloat32 && opt.dtype != torch::kFloat64) {
            throw std::invalid_argument("LacedConvolver: dtype must be float32 or float64");
        }
        if (kernel.dim() < 2) {
            throw std::invalid_argument("LacedConvolver: kernel must be (G, K..., KT)");
        }
    }

    size_t LacedConvolver::ncached() const
    {
        std::lock_guard<std::mutex> lock(m_cache->mutex);
        return m_cache->lru.size();
    }

    namespace {
        std::string cache_key(const std::vector<int64_t>& shape, const torch::Device& dev)
        {
            std::string k = dev.str();
            for (auto n : shape) k += ":" + std::to_string(n);
            return k;
        }
        int64_t rfft_numel(const std::vector<int64_t>& shape)
        {
            int64_t n = 1;
            for (size_t d = 0; d + 1 < shape.size(); ++d) n *= shape[d];
            return n * (shape.back() / 2 + 1);
        }
    }

    torch::Tensor LacedConvolver::spectra(const std::vector<int64_t>& shape,
                                          const torch::Device& dev) const
    {
        const int64_t nd = shape.size();
        std::vector<int64_t> kdims(nd);
        for (int64_t d = 0; d < nd; ++d) kdims[d] = d + 1;
        const int64_t csize = m_opt.dtype == torch::kFloat32 ? 8 : 16;
        const int64_t bytes = m_kernel.size(0) * rfft_numel(shape) * csize;
        const auto key = cache_key(shape, dev);
        torch::Tensor kdev;
        {
            std::lock_guard<std::mutex> lock(m_cache->mutex);
            auto it = m_cache->index.find(key);
            if (it != m_cache->index.end()) {
                m_cache->lru.splice(m_cache->lru.begin(), m_cache->lru, it->second);
                return it->second->second;
            }
            auto& k = m_cache->kernels[dev.str()];
            if (! k.defined()) k = m_kernel.to(dev);
            kdev = k;
        }
        if (2 * bytes > m_opt.cache_bytes) {
            return torch::Tensor();     // too big to cache: caller transforms per chunk
        }
        auto spec = torch::fft::rfftn(kdev, shape, kdims);
        std::lock_guard<std::mutex> lock(m_cache->mutex);
        if (m_cache->index.count(key)) return spec;  // raced
        m_cache->lru.emplace_front(key, spec);
        m_cache->index[key] = m_cache->lru.begin();
        m_cache->bytes += bytes;
        while (m_cache->bytes > m_opt.cache_bytes && m_cache->lru.size() > 1) {
            auto& last = m_cache->lru.back();
            m_cache->bytes -= last.second.numel() * csize;
            m_cache->index.erase(last.first);
            m_cache->lru.pop_back();
        }
        return spec;
    }

    torch::Tensor LacedConvolver::operator()(const torch::Tensor& laces,
                                             const std::vector<int64_t>& dft_shape) const
    {
        const int64_t nd = m_kernel.dim() - 1; // convolved dims (space + time)
        if (laces.dim() != nd + 2) {
            throw std::invalid_argument("laced_convolve: laces must be (B, G, ...) with "
                                        + std::to_string(nd) + " convolved dims");
        }
        const int64_t G = laces.size(1);
        if (G != m_kernel.size(0)) {
            throw std::invalid_argument("laced_convolve: lace count mismatch "
                                        + std::to_string(G) + " != "
                                        + std::to_string(m_kernel.size(0)));
        }
        std::vector<int64_t> lin(nd), shape(nd), odims(nd), kdims(nd);
        for (int64_t d = 0; d < nd; ++d) {
            lin[d] = laces.size(d+2) + m_kernel.size(d+1) - 1;
            shape[d] = snap_size(lin[d]);
            if (!dft_shape.empty()) {
                if ((int64_t)dft_shape.size() != nd || dft_shape[d] < lin[d]) {
                    throw std::invalid_argument("laced_convolve: bad dft_shape");
                }
                shape[d] = dft_shape[d];
            }
            odims[d] = d + 1;  // dims of laces[:, g] and of the output
            kdims[d] = d + 1;  // dims of kernel[g0:g1]
        }
        const auto dev = laces.device();
        auto x = laces.to(m_opt.dtype);
        const int64_t B = x.size(0);
        const int64_t BP = ladder_size(B);
        if (BP != B) {
            std::vector<int64_t> pshape(x.sizes().begin(), x.sizes().end());
            pshape[0] = BP - B;
            x = torch::cat({x, torch::zeros(pshape, x.options())}, 0);
        }
        auto K = spectra(shape, dev);
        const int64_t csize = m_opt.dtype == torch::kFloat32 ? 8 : 16;
        const int64_t per_lace = BP * rfft_numel(shape) * csize;
        const int64_t gc = std::clamp<int64_t>(m_opt.lace_bytes / std::max<int64_t>(2 * per_lace, 1), 1, G);
        std::vector<int64_t> ldims(nd);
        for (int64_t d = 0; d < nd; ++d) ldims[d] = d + 2;  // dims of laces[:, g0:g1]
        torch::Tensor S;
        for (int64_t g0 = 0; g0 < G; g0 += gc) {
            const int64_t n = std::min(gc, G - g0);
            auto Kc = K.defined() ? K.narrow(0, g0, n)
                : torch::fft::rfftn(m_kernel.narrow(0, g0, n).to(dev), shape, kdims);
            auto L = torch::fft::rfftn(x.narrow(1, g0, n), shape, ldims);
            L.mul_(Kc.unsqueeze(0));
            auto part = L.sum(1);
            if (S.defined()) S.add_(part);
            else S = part;
        }
        auto out = torch::fft::irfftn(S, shape, odims);
        if (BP != B) {
            out = out.narrow(0, 0, B);
        }
        for (int64_t d = 0; d < nd; ++d) {
            if (shape[d] != lin[d]) {
                out = out.narrow(d+1, 0, lin[d]);
            }
        }
        return out;
    }

    torch::Tensor laced_convolve(const torch::Tensor& laces,
                                 const torch::Tensor& kernel,
                                 const std::vector<int64_t>& dft_shape)
    {
        LacedConvolver::Options opt;
        opt.dtype = laces.scalar_type() == torch::kFloat32 ? torch::kFloat32 : torch::kFloat64;
        opt.cache_bytes = 0;
        // one lace at a time (the free function's historical memory bound)
        opt.lace_bytes = 0;
        return LacedConvolver(kernel, opt)(laces, dft_shape);
    }

    torch::Tensor deinterlace(const torch::Tensor& fine, const std::vector<int64_t>& steps)
    {
        const int64_t s = steps.size();
        if (fine.dim() != s + 2) {
            throw std::invalid_argument("deinterlace: need (B, spatial..., T)");
        }
        std::vector<int64_t> vshape{fine.size(0)}, perm{0}, oshape{fine.size(0)};
        int64_t G = 1;
        std::vector<int64_t> S(s);
        for (int64_t d = 0; d < s; ++d) {
            if (fine.size(d+1) % steps[d]) {
                throw std::invalid_argument("deinterlace: spatial size not a multiple of step");
            }
            S[d] = fine.size(d+1) / steps[d];
            vshape.push_back(S[d]);
            vshape.push_back(steps[d]);
            G *= steps[d];
        }
        vshape.push_back(fine.size(-1));
        for (int64_t d = 0; d < s; ++d) perm.push_back(2 + 2*d);
        for (int64_t d = 0; d < s; ++d) perm.push_back(1 + 2*d);
        perm.push_back(2*s + 1);
        oshape.push_back(G);
        for (auto x : S) oshape.push_back(x);
        oshape.push_back(fine.size(-1));
        return fine.contiguous().view(vshape).permute(perm).reshape(oshape);
    }

    Block block_convolve(const Block& signal, const torch::Tensor& kernel,
                         const std::vector<int64_t>& steps)
    {
        LacedConvolver::Options opt;
        opt.dtype = (signal.data.defined() && signal.data.scalar_type() == torch::kFloat32)
            ? torch::kFloat32 : torch::kFloat64;
        opt.cache_bytes = 0;
        opt.lace_bytes = 0;
        return block_convolve(signal, LacedConvolver(kernel, opt), steps);
    }

    Block block_convolve(const Block& signal, const LacedConvolver& conv,
                         const std::vector<int64_t>& steps)
    {
        const auto& kernel = conv.kernel();
        const int64_t D = signal.vdim();
        const int64_t s = D - 1;
        if ((int64_t)steps.size() != s || kernel.dim() != D + 1) {
            throw std::invalid_argument("block_convolve: dimension mismatch");
        }
        std::vector<int64_t> half(s);
        for (int64_t d = 0; d < s; ++d) {
            const int64_t K = kernel.size(d+1);
            if (K % 2 == 0) {
                throw std::invalid_argument("block_convolve: kernel spatial size must be odd");
            }
            half[d] = (K - 1) / 2;
        }
        if (signal.empty()) {
            std::vector<int64_t> oshape{0};
            auto shp = signal.data.defined() ? signal.shape() : std::vector<int64_t>(D, 0);
            for (int64_t d = 0; d < s; ++d) oshape.push_back(shp[d]/steps[d] + kernel.size(d+1) - 1);
            oshape.push_back(shp[s] + kernel.size(D) - 1);
            return Block(torch::zeros({0, D}, torch::kInt64),
                         torch::zeros(oshape, kernel.options()));
        }
        auto st = torch::tensor(steps, signal.location.options());
        auto sloc = signal.location.narrow(1, 0, s);
        if (torch::remainder(sloc, st.unsqueeze(0)).ne(0).any().item<bool>()) {
            throw std::invalid_argument("block_convolve: locations not aligned to steps");
        }
        auto laces = deinterlace(signal.data, steps);
        auto out = conv(laces);
        auto hf = torch::tensor(half, signal.location.options());
        auto newsloc = torch::floor_divide(sloc, st.unsqueeze(0)) - hf.unsqueeze(0);
        auto loc = torch::cat({newsloc, signal.location.narrow(1, s, 1)}, 1);
        return Block(loc, out);
    }

    torch::Tensor convolve_time(const torch::Tensor& x, const torch::Tensor& kernel, int64_t n)
    {
        const int64_t T = x.size(-1);
        if (n <= 0) {
            n = T + kernel.size(-1) - 1;
        }
        if (n < T) {
            throw std::invalid_argument("convolve_time: DFT size smaller than input");
        }
        auto X = torch::fft::rfft(x, n, -1);
        auto K = torch::fft::rfft(kernel.to(x.dtype()), n, -1);
        return torch::fft::irfft(X * K, n, -1).narrow(-1, 0, T);
    }


    torch::Tensor convolve_time_spectrum(const torch::Tensor& x, const torch::Tensor& kspec,
                                         int64_t n)
    {
        const int64_t T = x.size(-1);
        if (n < T) {
            throw std::invalid_argument("convolve_time: DFT size smaller than input");
        }
        const auto rdt = kspec.scalar_type() == torch::kComplexFloat ? torch::kFloat32 : torch::kFloat64;
        auto X = torch::fft::rfft(x.to(rdt), n, -1);
        X.mul_(kspec);
        return torch::fft::irfft(X, n, -1).narrow(-1, 0, T);
    }
}
