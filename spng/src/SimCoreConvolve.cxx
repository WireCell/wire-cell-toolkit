/** @file SimCoreConvolve.cxx
    @brief simng core: laced convolution.  See Sim/Convolve.h.
 */
#include "WireCellSpng/Sim/Convolve.h"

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

    torch::Tensor laced_convolve(const torch::Tensor& laces,
                                 const torch::Tensor& kernel,
                                 const std::vector<int64_t>& dft_shape)
    {
        const int64_t nd = kernel.dim() - 1; // convolved dims (space + time)
        if (laces.dim() != nd + 2) {
            throw std::invalid_argument("laced_convolve: laces must be (B, G, ...) with "
                                        + std::to_string(nd) + " convolved dims");
        }
        if (laces.size(1) != kernel.size(0)) {
            throw std::invalid_argument("laced_convolve: lace count mismatch "
                                        + std::to_string(laces.size(1)) + " != "
                                        + std::to_string(kernel.size(0)));
        }
        std::vector<int64_t> lin(nd), shape(nd), kdims(nd), odims(nd);
        for (int64_t d = 0; d < nd; ++d) {
            lin[d] = laces.size(d+2) + kernel.size(d+1) - 1;
            shape[d] = ladder_size(lin[d], false);
            if (!dft_shape.empty()) {
                if ((int64_t)dft_shape.size() != nd || dft_shape[d] < lin[d]) {
                    throw std::invalid_argument("laced_convolve: bad dft_shape");
                }
                shape[d] = dft_shape[d];
            }
            kdims[d] = d;     // dims of kernel[g]
            odims[d] = d + 1; // dims of laces[:, g] and of the output
        }
        // Accumulate one lace at a time: peak memory is the running sum
        // plus one lace's signal and kernel spectra, independent of the
        // number of laces G (forming all G products then summing would hold
        // ~2G spectra of the batch).
        auto rk = kernel.to(laces.dtype());
        const int64_t B = laces.size(0);
        const int64_t BP = ladder_size(B);
        auto places = laces;
        if (BP != B) {
            std::vector<int64_t> pshape(laces.sizes().begin(), laces.sizes().end());
            pshape[0] = BP - B;
            places = torch::cat({laces, torch::zeros(pshape, laces.options())}, 0);
        }
        torch::Tensor S;
        const int64_t G = laces.size(1);
        for (int64_t g = 0; g < G; ++g) {
            auto Kg = torch::fft::rfftn(rk[g], shape, kdims);
            auto Lg = torch::fft::rfftn(places.select(1, g), shape, odims);
            Lg.mul_(Kg.unsqueeze(0));
            if (g == 0) S = std::move(Lg);
            else S.add_(Lg);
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
        auto out = laced_convolve(laces, kernel);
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

}
