/** @file SimCoreResponse.cxx
    @brief simng core: detector response tensors.  See Sim/Response.h.
 */
#include "WireCellSpng/Sim/Response.h"

#include <cmath>
#include <map>
#include <stdexcept>

using torch::indexing::Slice;
using torch::indexing::None;

namespace WireCell::SPNG::Sim {

    namespace {
        /// Zero-pad or truncate the last dimension to n.
        torch::Tensor resize_last(const torch::Tensor& t, int64_t n)
        {
            const int64_t have = t.size(-1);
            if (have == n) return t;
            if (have > n) return t.narrow(-1, 0, n);
            return torch::constant_pad_nd(t, {0, n - have}, 0);
        }
    }

    torch::Tensor gen_path_waveforms(const torch::Tensor& currents_in,
                                     double fr_period, double tick,
                                     const std::vector<torch::Tensor>& short_responses,
                                     int64_t n_short, int64_t nticks)
    {
        auto currents = currents_in.to(torch::kFloat64);
        if (currents.dim() == 1) currents = currents.unsqueeze(0);
        auto opts = currents.options();
        const int64_t nfine = currents.size(1);
        const bool have_short = !short_responses.empty();

        // Sizes as in PlaneImpactResponse::build_responses().
        const int64_t fr_slow_size = (int64_t)(nfine * fr_period / tick);
        const int64_t extend_size = fr_slow_size + n_short;
        const int64_t fr_extend_size = (int64_t)(extend_size * tick / fr_period);

        // Combined short response spectrum (cyclic product at n_short).
        torch::Tensor short_spec = torch::ones({n_short/2 + 1}, opts.dtype(torch::kComplexDouble));
        for (const auto& sr : short_responses) {
            short_spec = short_spec * torch::fft::rfft(resize_last(sr.to(opts), n_short));
        }
        auto extend_wave = resize_last(torch::fft::irfft(short_spec, n_short), extend_size);
        auto extend_spec = torch::fft::rfft(extend_wave);

        // FR resampled to the tick by Fourier-domain truncation/padding.
        auto spec = torch::fft::rfft(resize_last(currents, fr_extend_size), {}, 1);
        if (fr_extend_size != extend_size) {
            // gen's spectrum_resize(): keep the common low half, scale by the
            // FR period.  Note: gen applies no scale when the sizes are equal
            // (fr_period == tick), which we reproduce.
            const int64_t oldhalf = 1 + fr_extend_size/2;
            const int64_t newhalf = 1 + extend_size/2;
            const int64_t safe = std::min(oldhalf, newhalf);
            auto nspec = torch::zeros({spec.size(0), newhalf}, spec.options());
            nspec.index_put_({Slice(), Slice(0, safe)},
                             spec.index({Slice(), Slice(0, safe)}) * fr_period);
            spec = nspec;
        }
        if (have_short) {
            spec = spec * extend_spec.unsqueeze(0);
        }
        auto wf = torch::fft::irfft(spec, extend_size, 1);
        wf = resize_last(wf, n_short);
        wf = resize_last(wf, nticks);
        return wf.contiguous();
    }

    ImpactTable gen_impact_table(const torch::Tensor& waveforms,
                                 const std::vector<double>& pitchpos,
                                 double plane_pitch, int64_t n_per)
    {
        const int64_t npaths = pitchpos.size();
        if (waveforms.size(0) != npaths) {
            throw std::invalid_argument("gen_impact_table: waveforms/pitchpos size mismatch");
        }
        if (npaths < n_per || npaths < 2) {
            throw std::invalid_argument("gen_impact_table: too few paths");
        }
        ImpactTable it;
        const int64_t n_wires = npaths / n_per;
        const int64_t nwh = n_wires / 2;
        it.impact = std::abs(pitchpos[1] - pitchpos[0]);
        it.pitch = 2.0 * std::abs(pitchpos[n_per-1] - pitchpos[0]);

        const double oopsilon = 1e-15 * plane_pitch;
        std::map<int64_t, std::vector<int64_t>> wire_to_ind;
        for (int64_t ip = 0; ip < npaths; ++ip) {
            const int64_t wirenum = (int64_t)std::ceil((pitchpos[ip] - oopsilon) / plane_pitch);
            wire_to_ind[wirenum].push_back(ip);
        }
        std::vector<std::vector<int64_t>> bywire;
        for (int64_t irel = -nwh; irel <= nwh; ++irel) {
            auto direct = wire_to_ind[irel];
            auto other = wire_to_ind[-irel];
            std::vector<int64_t> indices(direct.begin(), direct.end());
            if (!other.empty()) {
                for (auto r = other.rbegin() + 1; r != other.rend(); ++r) {
                    indices.push_back(*r);
                }
            }
            bywire.push_back(indices);
        }
        const int64_t R = bywire.size();
        int64_t I = 0;
        for (const auto& b : bywire) I = std::max<int64_t>(I, b.size());
        const int64_t nt = waveforms.size(1);
        it.table = torch::zeros({R, I, nt}, waveforms.options());
        for (int64_t r = 0; r < R; ++r) {
            it.region_size.push_back(bywire[r].size());
            for (size_t i = 0; i < bywire[r].size(); ++i) {
                it.table.index_put_({r, (int64_t)i}, waveforms[bywire[r][i]]);
            }
        }
        it.center = R / 2;
        it.nimp_per_wire = bywire[0].size();
        return it;
    }

    namespace {
        /// Return (region, impact) index or (-1,-1) if out of range.
        std::pair<int64_t,int64_t> closest_index(const ImpactTable& it, double relpitch)
        {
            const int64_t R = it.region_size.size();
            const int64_t relwire = (int64_t)std::round(relpitch / it.pitch);
            const int64_t wi = it.center + relwire;
            const double rem = relpitch - relwire * it.pitch;
            const int64_t ii = (int64_t)std::round(rem / it.impact) + it.nimp_per_wire / 2;
            if (wi < 0 || wi >= R) return {-1,-1};
            if (ii < 0 || ii >= it.region_size[wi]) return {-1,-1};
            return {wi, ii};
        }
    }

    torch::Tensor impact_closest(const ImpactTable& it, double relpitch)
    {
        auto [wi, ii] = closest_index(it, relpitch);
        if (wi < 0) {
            throw std::out_of_range("impact_closest: relative pitch outside of response");
        }
        return it.table.index({wi, ii});
    }

    torch::Tensor gen_dense_kernel(const ImpactTable& it, int64_t npad)
    {
        const int64_t R = it.region_size.size();
        if (npad < 0) {
            npad = (int64_t)std::round((R - 1) / 2.0);
        }
        const int64_t G = (int64_t)std::round(it.pitch / it.impact) + 1;
        const int64_t nt = it.table.size(2);
        const int64_t K = 2*npad + 1;
        auto kern = torch::zeros({G, K, nt}, it.table.options());
        for (int64_t g = 0; g < G; ++g) {
            const double eps = (g != G-1) ? 1e-9 : -1e-9;
            const double rel = -it.pitch / 2.0 + it.impact * g + eps;
            for (int64_t k = 0; k < K; ++k) {
                const int64_t d = k - npad;
                auto [wi, ii] = closest_index(it, rel - d * it.pitch);
                if (wi < 0) continue; // gen skips (ValueError caught)
                kern.index_put_({g, k}, it.table.index({wi, ii}));
            }
        }
        return kern;
    }

    torch::Tensor bin_kernel(const torch::Tensor& dk)
    {
        return 0.5 * (dk.index({Slice(None, -1)}) + dk.index({Slice(1, None)}));
    }

    torch::Tensor quadrant_copy(const torch::Tensor& raw)
    {
        if (raw.dim() != 3) {
            throw std::invalid_argument("quadrant_copy: 3D tensor required");
        }
        const int64_t h0 = raw.size(0), h1 = raw.size(1), nt = raw.size(2);
        auto full = torch::zeros({2*h0, 2*h1, nt}, raw.options());
        full.index_put_({Slice(h0, None), Slice(h1, None)}, raw);
        full.index_put_({Slice(None, h0), Slice(h1, None)}, raw.flip({0}));
        full.index_put_({Slice(h0, None), Slice(None, h1)}, raw.flip({1}));
        full.index_put_({Slice(None, h0), Slice(None, h1)}, raw.flip({0,1}));
        return full;
    }

    torch::Tensor ndlarsim(const torch::Tensor& raw, int64_t nimp)
    {
        if (raw.dim() != 3 || raw.size(0) != raw.size(1)) {
            throw std::invalid_argument("ndlarsim: need (h, h, nt) quadrant");
        }
        const int64_t npx = raw.size(0) * 2 / nimp;
        const int64_t nt = raw.size(2);
        auto full = quadrant_copy(raw).contiguous();
        auto r = full.view({npx, nimp, npx, nimp, nt}).flip({0, 2});
        return r.reshape({npx*nimp, npx*nimp, nt}).contiguous();
    }

    torch::Tensor laces_from_interlaced(const torch::Tensor& interlaced,
                                        const std::vector<int64_t>& steps)
    {
        const int64_t s = steps.size();
        if (interlaced.dim() != s + 1) {
            throw std::invalid_argument("laces_from_interlaced: dimension mismatch");
        }
        std::vector<int64_t> vshape, perm, oshape;
        std::vector<int64_t> K(s);
        int64_t G = 1;
        for (int64_t d = 0; d < s; ++d) {
            if (interlaced.size(d) % steps[d]) {
                throw std::invalid_argument("laces_from_interlaced: size not a multiple of step");
            }
            K[d] = interlaced.size(d) / steps[d];
            vshape.push_back(K[d]);
            vshape.push_back(steps[d]);
            G *= steps[d];
        }
        vshape.push_back(interlaced.size(-1));
        for (int64_t d = 0; d < s; ++d) perm.push_back(2*d + 1);
        for (int64_t d = 0; d < s; ++d) perm.push_back(2*d);
        perm.push_back(2*s);
        oshape.push_back(G);
        for (auto k : K) oshape.push_back(k);
        oshape.push_back(interlaced.size(-1));
        return interlaced.contiguous().view(vshape).permute(perm).reshape(oshape).contiguous();
    }

}
