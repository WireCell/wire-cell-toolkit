/** @file SimCoreSegment.cxx
    @brief simng core: line-segment rasterization.  See Sim/Segment.h.
 */
#include "WireCellSpng/Sim/Segment.h"

#include <cmath>
#include <stdexcept>

using torch::indexing::Slice;
using torch::indexing::None;

namespace WireCell::SPNG::Sim {

    std::pair<std::vector<double>, std::vector<double>> gauss_legendre(int n)
    {
        switch (n) {
        case 1: return {{0.0}, {2.0}};
        case 2: return {{-0.5773502691896258, 0.5773502691896258}, {1.0, 1.0}};
        case 3: return {{-0.7745966692414834, 0.0, 0.7745966692414834},
                        {0.5555555555555556, 0.8888888888888888, 0.5555555555555556}};
        case 4: return {{-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526},
                        {0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538}};
        case 5: return {{-0.9061798459386640, -0.5384693101056831, 0.0, 0.5384693101056831, 0.9061798459386640},
                        {0.2369268850561891, 0.4786286704993665, 0.5688888888888889, 0.4786286704993665, 0.2369268850561891}};
        case 6: return {{-0.9324695142031521, -0.6612093864662645, -0.2386191860831969,
                          0.2386191860831969, 0.6612093864662645, 0.9324695142031521},
                        {0.1713244923791704, 0.3607615730481386, 0.4679139345726910,
                         0.4679139345726910, 0.3607615730481386, 0.1713244923791704}};
        }
        throw std::invalid_argument("gauss_legendre: n must be in 1..6");
    }

    namespace {

        /// Density given per-dimension coordinates u_d = x_d - X0_d, each
        /// broadcastable to a common shape whose leading dim is N.
        torch::Tensor density(const torch::Tensor& Q, const torch::Tensor& X0,
                              const torch::Tensor& X1, const torch::Tensor& sigma,
                              const std::vector<torch::Tensor>& xs, double threshold)
        {
            const int64_t D = X0.size(1);
            const int64_t N = Q.size(0);
            const int64_t nd = xs[0].dim();
            std::vector<int64_t> vshape(nd, 1);
            vshape[0] = N;
            auto view = [&](const torch::Tensor& t) { return t.view(vshape); };

            auto d = X1 - X0;
            auto is2 = 1.0 / (sigma * sigma);
            auto a = (d * d * is2).sum(1);
            auto pointlike = (d.abs() < threshold * sigma).all(1);
            auto norm = Q / (std::pow(2.0*M_PI, D/2.0) * sigma.prod(1));

            torch::Tensor b, c, cp;
            for (int64_t i = 0; i < D; ++i) {
                auto x0 = view(X0.index({Slice(), i}));
                auto di = view(d.index({Slice(), i}));
                auto wi = view(is2.index({Slice(), i}));
                auto u = xs[i] - x0;
                auto um = u - 0.5 * di; // relative to midpoint
                auto bi = di * u * wi;
                auto ci = u * u * wi;
                auto cpi = um * um * wi;
                b = b.defined() ? b + bi : bi;
                c = c.defined() ? c + ci : ci;
                cp = cp.defined() ? cp + cpi : cpi;
            }
            auto asafe = view(torch::where(pointlike, torch::ones_like(a), a));
            auto s2a = torch::sqrt(2.0 * asafe);
            auto line = torch::exp(-0.5 * (c - b * b / asafe))
                * torch::sqrt(M_PI / (2.0 * asafe))
                * (torch::erf((asafe - b) / s2a) + torch::erf(b / s2a));
            auto point = torch::exp(-0.5 * cp);
            return view(norm) * torch::where(view(pointlike), point, line);
        }
    }

    torch::Tensor qline_density(const torch::Tensor& Q, const torch::Tensor& X0,
                                const torch::Tensor& X1, const torch::Tensor& sigma,
                                const torch::Tensor& x, double threshold)
    {
        const int64_t D = X0.size(1);
        if (x.size(-1) != D) {
            throw std::invalid_argument("qline_density: x last dim must be D");
        }
        std::vector<torch::Tensor> xs;
        for (int64_t i = 0; i < D; ++i) {
            xs.push_back(x.select(-1, i));
        }
        return density(Q, X0, X1, sigma, xs, threshold);
    }

    Block raster_segments(const torch::Tensor& Q_in, const torch::Tensor& X0_in,
                          const torch::Tensor& X1_in, const torch::Tensor& sigma_in,
                          const std::vector<double>& origin,
                          const std::vector<double>& spacing,
                          const std::vector<double>& nsigma,
                          const std::vector<int>& npoints,
                          double threshold, bool normalize)
    {
        auto opts = Q_in.options();
        auto iopts = opts.dtype(torch::kInt64);
        auto Q = Q_in;
        auto X0 = X0_in.to(opts);
        auto X1 = X1_in.to(opts);
        const int64_t N = Q.size(0);
        const int64_t D = X0.size(1);
        if (D != 2 && D != 3) {
            throw std::invalid_argument("raster_segments: D must be 2 or 3");
        }
        if ((int64_t)origin.size() != D || (int64_t)spacing.size() != D
            || (int64_t)nsigma.size() != D || (int64_t)npoints.size() != D) {
            throw std::invalid_argument("raster_segments: parameter size must equal D");
        }
        auto sp = torch::tensor(spacing, opts);
        auto org = torch::tensor(origin, opts);
        auto ns = torch::tensor(nsigma, opts);
        auto sigma = torch::maximum(sigma_in.to(opts), 1e-3 * sp.unsqueeze(0));

        if (N == 0) {
            std::vector<int64_t> s(D+1, 1);
            s[0] = 0;
            return Block(torch::zeros({0, D}, iopts), torch::zeros(s, opts));
        }

        auto lo = torch::minimum(X0, X1) - ns.unsqueeze(0) * sigma;
        auto hi = torch::maximum(X0, X1) + ns.unsqueeze(0) * sigma;
        auto ilo = torch::floor((lo - org) / sp).to(torch::kInt64);
        auto ihi = torch::floor((hi - org) / sp).to(torch::kInt64);
        auto shp_t = std::get<0>((ihi - ilo + 1).max(0)).cpu();
        std::vector<int64_t> S(D), L(D);
        for (int64_t d = 0; d < D; ++d) {
            S[d] = shp_t[d].item<int64_t>();
            L[d] = npoints[d];
        }

        // GL node coordinates: dim d is broadcast as (N, [L_d], [S_d]) with
        // L at position 1+d and S at position 1+D+d of a 1+2D tensor.
        const int64_t nd = 1 + 2*D;
        std::vector<torch::Tensor> xs;
        std::vector<std::vector<double>> roots(D), weights(D);
        for (int64_t d = 0; d < D; ++d) {
            auto [r, w] = gauss_legendre(L[d]);
            roots[d] = r;
            weights[d] = w;
            auto rt = torch::tensor(r, opts);                         // (L)
            auto ii = torch::arange(S[d], opts);                       // (S)
            auto base = ilo.index({Slice(), d}).to(opts.dtype());      // (N)
            // bin center + half*root
            auto x = origin[d] + spacing[d] * (base.view({N,1,1}) + ii.view({1,1,S[d]})
                                                + 0.5 + 0.5 * rt.view({1,L[d],1}));
            std::vector<int64_t> v(nd, 1);
            v[0] = N;
            v[1+d] = L[d];
            v[1+D+d] = S[d];
            xs.push_back(x.view(v));
        }
        auto charge = density(Q, X0, X1, sigma, xs, threshold); // (N, L.., S..)
        {
            std::vector<int64_t> full{N};
            for (auto l : L) full.push_back(l);
            for (auto s : S) full.push_back(s);
            charge = charge.expand(full).contiguous();
        }

        // Contract each L dim with weight*interpolation and spread over
        // neighbor bins.  After processing dim d the L_d axis is removed;
        // we always contract the axis at position 1 (the next L axis).
        for (int64_t d = 0; d < D; ++d) {
            std::vector<double> cm(L[d]), c0(L[d]), cpv(L[d]);
            for (int64_t l = 0; l < L[d]; ++l) {
                const double r = roots[d][l];
                const double w = weights[d][l] * spacing[d] / 2.0;
                if (r < 0) { cm[l] = -r/2 * w; c0[l] = (1 + r/2) * w; cpv[l] = 0; }
                else { cm[l] = 0; c0[l] = (1 - r/2) * w; cpv[l] = r/2 * w; }
            }
            auto contract = [&](const std::vector<double>& coef) {
                auto ct = torch::tensor(coef, opts);
                std::vector<int64_t> v(charge.dim(), 1);
                v[1] = L[d];
                return (charge * ct.view(v)).sum(1);
            };
            auto cminus = contract(cm);
            auto czero = contract(c0);
            auto cplus = contract(cpv);
            // Bin j contributes to j-1 (cminus), j (czero), j+1 (cplus).
            // Before contracting, S_d sits at 1 + (D-d) + d = 1+D; after
            // removing the L_d axis at position 1 it is at D.
            const int64_t ax = D;
            const int64_t n = S[d];
            auto out = czero.clone();
            if (n > 1) {
                out.narrow(ax, 0, n-1).add_(cminus.narrow(ax, 1, n-1));
                out.narrow(ax, 1, n-1).add_(cplus.narrow(ax, 0, n-1));
            }
            charge = out;
        }
        if (normalize) {
            auto tot = charge.reshape({N, -1}).sum(1);
            auto scale = torch::where(tot != 0, Q / tot, torch::zeros_like(tot));
            std::vector<int64_t> v(D+1, 1);
            v[0] = N;
            charge = charge * scale.view(v);
        }
        return Block(ilo, charge);
    }

}
