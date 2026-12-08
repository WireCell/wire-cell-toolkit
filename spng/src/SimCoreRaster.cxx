/** @file SimCoreRaster.cxx
    @brief simng core: Gaussian depo rasterization.  See Sim/Raster.h.
 */
#include "WireCellSpng/Sim/Raster.h"

#include <array>
#include <limits>

#include <cmath>
#include <stdexcept>

using torch::indexing::Slice;
using torch::indexing::None;

namespace WireCell::SPNG::Sim {

    torch::Tensor pitch_coordinate(const torch::Tensor& pos, const PlaneGeom& geom)
    {
        auto opts = pos.options();
        auto dir = torch::tensor({geom.pitch_dir[0], geom.pitch_dir[1], geom.pitch_dir[2]},
                                 opts);
        auto org = torch::tensor({geom.origin[0], geom.origin[1], geom.origin[2]}, opts);
        return ((pos - org) * dir).sum(-1);
    }

    torch::Tensor bin_integrals(const torch::Tensor& center, const torch::Tensor& sigma,
                                const torch::Tensor& edge0, double step, int64_t nbins)
    {
        auto opts = center.options();
        const int64_t N = center.size(0);
        if (nbins <= 0) {
            return torch::zeros({N, 0}, opts);
        }
        auto ar = torch::arange(nbins + 1, opts) * step;
        auto edges = edge0.unsqueeze(1) + ar.unsqueeze(0); // (N, nbins+1)
        auto spike = sigma <= 0;
        auto ssafe = torch::where(spike, torch::ones_like(sigma), sigma);
        auto z = (edges - center.unsqueeze(1)) / (M_SQRT2 * ssafe.unsqueeze(1));
        auto erfs = 0.5 * torch::erf(z);
        auto integ = erfs.index({Slice(), Slice(1, None)}) - erfs.index({Slice(), Slice(None, -1)});
        if (spike.any().item<bool>()) {
            // Point sources: all charge in the bin holding the center.
            auto ib = torch::floor((center - edge0) / step).to(torch::kInt64);
            auto inb = (ib >= 0) & (ib < nbins);
            auto onehot = torch::zeros({N, nbins}, opts);
            auto rows = torch::arange(N, torch::TensorOptions().dtype(torch::kInt64).device(center.device()));
            auto sel = spike & inb;
            onehot.index_put_({rows.index({sel}), ib.index({sel})}, 1.0);
            integ = torch::where(spike.unsqueeze(1), onehot, integ);
        }
        return integ;
    }

    Block raster_depos(const torch::Tensor& centers_in,
                       const torch::Tensor& sigmas_in,
                       const torch::Tensor& charges_in,
                       const std::vector<double>& origin,
                       const std::vector<double>& spacing,
                       const std::vector<double>& nsigma,
                       bool normalize)
    {
        auto centers = centers_in.dim() == 1 ? centers_in.unsqueeze(1) : centers_in;
        auto sigmas = sigmas_in.dim() == 1 ? sigmas_in.unsqueeze(1) : sigmas_in;
        const int64_t N = centers.size(0);
        const int64_t D = centers.size(1);
        if ((int64_t)origin.size() != D || (int64_t)spacing.size() != D
            || (int64_t)nsigma.size() != D) {
            throw std::invalid_argument("raster_depos: origin/spacing/nsigma size must equal D");
        }
        if (D < 1 || D > 3) {
            throw std::invalid_argument("raster_depos: only D = 1, 2, 3 supported");
        }
        if (sigmas.sizes() != centers.sizes()) {
            throw std::invalid_argument("raster_depos: sigmas must match centers");
        }
        auto opts = centers.options();
        auto iopts = opts.dtype(torch::kInt64);
        auto charges = charges_in.to(opts.dtype());

        std::vector<torch::Tensor> integs;
        std::vector<torch::Tensor> grid0s;
        for (int64_t d = 0; d < D; ++d) {
            auto c = centers.index({Slice(), d});
            auto s = sigmas.index({Slice(), d});
            int64_t nh = 1;
            if (N) {
                nh = torch::ceil(s.max() * nsigma[d] / spacing[d]).item<double>();
                nh = std::max<int64_t>(nh, 1);
            }
            auto gc = torch::floor((c - origin[d]) / spacing[d]).to(torch::kInt64);
            auto g0 = gc - nh;
            grid0s.push_back(g0);
            auto edge0 = origin[d] + g0.to(opts.dtype()) * spacing[d];
            integs.push_back(bin_integrals(c, s, edge0, spacing[d], 2*nh + 1));
        }
        torch::Tensor patch;
        if (D == 1) {
            patch = integs[0];
        }
        else if (D == 2) {
            patch = integs[0].unsqueeze(2) * integs[1].unsqueeze(1);
        }
        else {
            patch = integs[0].unsqueeze(2).unsqueeze(3)
                * integs[1].unsqueeze(1).unsqueeze(3)
                * integs[2].unsqueeze(1).unsqueeze(2);
        }
        std::vector<int64_t> bshape(D+1, 1);
        bshape[0] = N;
        if (normalize) {
            auto tot = patch.reshape({N, -1}).sum(1);
            auto scale = torch::where(tot > 0, charges / tot, torch::zeros_like(tot));
            patch = patch * scale.view(bshape);
        }
        else {
            patch = patch * charges.view(bshape);
        }
        auto loc = N ? torch::stack(grid0s, 1) : torch::zeros({0, D}, iopts);
        return Block(loc, patch);
    }

    namespace {
        /// gen's GausDesc acceptance: depo within nsigma of the binning.
        torch::Tensor accept(const torch::Tensor& c, const torch::Tensor& s,
                             double lo, double hi, double nsigma)
        {
            auto pos = s > 0;
            auto ssafe = torch::where(pos, s, torch::ones_like(s));
            auto nmin = torch::where(pos, (lo - c) / ssafe, lo - c);
            auto nmax = torch::where(pos, (hi - c) / ssafe, hi - c);
            auto eff = torch::where(pos, torch::full_like(s, nsigma), torch::zeros_like(s));
            return ~((nmin > eff) | (nmax < -eff));
        }

        /// gen's Binning::sample_bin_range over [c - ns*s, c + ns*s].
        std::pair<torch::Tensor, torch::Tensor>
        sample_bin_range(const torch::Tensor& c, const torch::Tensor& s,
                         double bmin, double bsize, int64_t nbins, double nsigma)
        {
            // Binning::bin() truncates toward zero.
            auto b0 = torch::trunc((c - nsigma*s - bmin) / bsize).to(torch::kInt64);
            auto b1 = torch::trunc((c + nsigma*s - bmin) / bsize).to(torch::kInt64) + 1;
            b0 = torch::clamp_min(b0, 0);
            b1 = torch::clamp_max(b1, nbins);
            return {b0, b1};
        }
    }

    ChargeGrid gen_raster(const torch::Tensor& pitch_in,
                          const torch::Tensor& sigma_pitch_in,
                          const torch::Tensor& time_in,
                          const torch::Tensor& sigma_time_in,
                          const torch::Tensor& charge_in,
                          const PlaneGeom& geom,
                          const Binning1D& tbins,
                          double nsigma,
                          bool linear,
                          std::optional<torch::Generator> fluctuate,
                          int64_t batch_size,
                          torch::ScalarType grid_dtype)
    {
        auto dev = charge_in.device();
        auto opts = torch::TensorOptions().dtype(torch::kFloat64).device(dev);
        auto iopts = opts.dtype(torch::kInt64);
        auto pc = pitch_in.to(opts) - geom.pmin;   // relative to impact binning min
        auto ps = sigma_pitch_in.to(opts);
        auto tc = time_in.to(opts);
        auto ts = sigma_time_in.to(opts);
        auto q = charge_in.to(opts);

        const int64_t G = geom.nimp + 1;
        const double imp = geom.impact();
        const int64_t nimptot = geom.nwires * geom.nimp;

        ChargeGrid ret;
        auto empty = [&]() {
            ret.charge = torch::zeros({G, 0, 0}, opts.dtype(grid_dtype));
            return ret;
        };
        if (geom.nimp % 2) {
            throw std::invalid_argument("gen_raster: nimp must be even");
        }

        // Acceptance as in BinnedDiffusion_transform::add().
        auto keep = accept(tc, ts, tbins.min, tbins.max(), nsigma)
            & accept(pc, ps, 0.0, nimptot * imp, nsigma);
        auto [t0, t1] = sample_bin_range(tc, ts, tbins.min, tbins.size, tbins.nbins, nsigma);
        auto [p0, p1] = sample_bin_range(pc, ps, 0.0, imp, nimptot, nsigma);
        auto ntd = t1 - t0;
        auto npd = p1 - p0;
        keep = keep & (ntd > 0) & (npd > 0);
        if (! keep.any().item<bool>()) {
            return empty();
        }
        pc = pc.index({keep}); ps = ps.index({keep});
        tc = tc.index({keep}); ts = ts.index({keep});
        q = q.index({keep});
        t0 = t0.index({keep}); ntd = ntd.index({keep});
        p0 = p0.index({keep}); npd = npd.index({keep});
        const int64_t Nall = q.size(0);

        // Grid bounds from the per-depo bin ranges (impact bins clipped to
        // the plane).  Every bin in a range receives charge.
        auto plo = torch::clamp_min(p0, 0);
        auto phi = torch::clamp_max(p0 + npd - 1, nimptot - 1);
        auto okp = phi >= plo;
        // All grid bounds and patch maxima in one device -> host transfer.
        const int64_t big = std::numeric_limits<int64_t>::max() / 4;
        auto bounds = torch::stack({
                okp.any().to(torch::kInt64),
                torch::where(okp, torch::floor_divide(plo, geom.nimp), big).min(),
                torch::where(okp, torch::floor_divide(phi, geom.nimp), -big).max(),
                torch::where(okp, t0, big).min(),
                torch::where(okp, t0 + ntd - 1, -big).max()}).cpu();
        auto bh = bounds.accessor<int64_t, 1>();
        if (! bh[0]) {
            return empty();
        }
        const int64_t wmin = bh[1], wmax = bh[2], tmin = bh[3], tmax = bh[4];
        const int64_t W = wmax - wmin + 1;
        const int64_t T = tmax - tmin + 1;
        auto gopts = opts.dtype(grid_dtype);
        auto flat = torch::zeros({G * W * T}, gopts);
        // Scatter indices fit int32 for any realistic plane.
        const auto idt = (G * W * T < (int64_t(1) << 31)) ? torch::kInt32 : torch::kInt64;

        // Order depos by patch size so that each chunk pads only to its own
        // largest patch, and cut chunks at a cell budget (bounds memory).
        {
            auto order = std::get<1>((npd * ntd).sort(std::optional<bool>(true), 0, false));
            pc = pc.index({order}); ps = ps.index({order});
            tc = tc.index({order}); ts = ts.index({order});
            q = q.index({order});
            t0 = t0.index({order}); ntd = ntd.index({order});
            p0 = p0.index({order}); npd = npd.index({order});
        }
        std::vector<std::array<int64_t, 4>> chunks;  // (begin, count, NP, NT)
        {
            auto sz = torch::stack({npd, ntd}, 1).to(torch::kCPU).contiguous();
            auto sa = sz.accessor<int64_t, 2>();
            const int64_t cell_budget = int64_t(1) << 24;
            const int64_t maxn = batch_size > 0 ? batch_size : Nall;
            int64_t beg = 0, mp = 0, mt = 0;
            for (int64_t i = 0; i < Nall; ++i) {
                const int64_t np = std::max(mp, sa[i][0]), nt = std::max(mt, sa[i][1]);
                const int64_t n = i - beg + 1;
                if (n > 1 && (n > maxn || n * np * nt > cell_budget)) {
                    chunks.push_back({beg, i - beg, mp, mt});
                    beg = i; mp = sa[i][0]; mt = sa[i][1];
                    continue;
                }
                mp = np; mt = nt;
            }
            chunks.push_back({beg, Nall - beg, mp, mt});
        }

        for (const auto& [b0, N, NP, NT] : chunks) {
            auto bpc = pc.narrow(0, b0, N), bps = ps.narrow(0, b0, N);
            auto btc = tc.narrow(0, b0, N), bts = ts.narrow(0, b0, N);
            auto bq = q.narrow(0, b0, N);
            auto bt0 = t0.narrow(0, b0, N), bntd = ntd.narrow(0, b0, N);
            auto bp0 = p0.narrow(0, b0, N), bnpd = npd.narrow(0, b0, N);

            auto tmask = torch::arange(NT, iopts).unsqueeze(0) < bntd.unsqueeze(1); // (N,NT)
            auto pmask = torch::arange(NP, iopts).unsqueeze(0) < bnpd.unsqueeze(1); // (N,NP)

            auto tedge0 = tbins.min + bt0.to(opts.dtype()) * tbins.size;
            auto pedge0 = bp0.to(opts.dtype()) * imp;
            auto tv = bin_integrals(btc, bts, tedge0, tbins.size, NT) * tmask;
            auto pv = bin_integrals(bpc, bps, pedge0, imp, NP) * pmask;

            // Normalize the truncated patch to the depo charge.  As gen: the
            // bin integrals and raw sum in double, the patch cells and the
            // scale in the grid precision (float: (float) val * (float) scale).
            auto raw_sum = pv.sum(1) * tv.sum(1);
            auto norm = torch::where(raw_sum > 0, bq / raw_sum, torch::zeros_like(raw_sum));
            torch::Tensor patch;
            if (fluctuate) {
                patch = pv.unsqueeze(2) * tv.unsqueeze(1) * norm.view({N, 1, 1});
                auto aq = bq.abs().floor();  // gen casts to int
                auto rel = patch / bq.view({N,1,1});
                auto count = aq.view({N,1,1}).expand_as(patch).contiguous();
                auto prob = torch::clamp(rel, 0.0, 1.0).contiguous();
                auto number = torch::binomial(count, prob, *fluctuate);
                number = torch::where(rel >= 1.0, count, number);
                auto sign = torch::where(bq < 0, -torch::ones_like(bq), torch::ones_like(bq));
                number = number * sign.view({N,1,1});
                auto fsum = number.sum({1,2});
                auto fnorm = torch::where(fsum != 0, bq / fsum, torch::zeros_like(fsum));
                patch = (number * fnorm.view({N,1,1})).to(grid_dtype);
            }
            else {
                patch = pv.to(grid_dtype).unsqueeze(2) * tv.to(grid_dtype).unsqueeze(1)
                    * norm.to(grid_dtype).view({N, 1, 1});
            }

            // Impact weights: fraction of each impact bin's charge going to
            // the bin's lower impact position.
            torch::Tensor wt;
            if (linear) {
                auto x1 = pedge0.unsqueeze(1) + torch::arange(NP, opts).unsqueeze(0) * imp;
                auto x2 = x1 + imp;
                auto c = bpc.unsqueeze(1);
                auto pos = (bps > 0).unsqueeze(1);
                auto s = torch::where(pos, bps.unsqueeze(1), torch::ones_like(bps.unsqueeze(1)));
                auto g1 = torch::exp(-0.5 * ((x1 - c) / s).pow(2));
                auto g2 = torch::exp(-0.5 * ((x2 - c) / s).pow(2));
                auto pvsafe = torch::where(pv != 0, pv, torch::ones_like(pv));
                auto wgaus = -1.0 * s / (x1 - x2) * (g2 - g1) / std::sqrt(2.0*M_PI) / pvsafe
                    + (c - x2) / (x1 - x2);
                auto wpoint = (pedge0.unsqueeze(1) + imp - c) / imp;
                wt = torch::where(pos, wgaus, wpoint.expand_as(wgaus));
            }
            else {
                wt = torch::full({N, NP}, 0.5, opts);
            }
            wt = wt.to(grid_dtype);

            // Absolute indices.
            auto kimp = bp0.unsqueeze(1) + torch::arange(NP, iopts).unsqueeze(0); // (N,NP)
            auto pvalid = pmask & (kimp >= 0) & (kimp < nimptot);
            auto wire = torch::floor_divide(kimp, geom.nimp);
            auto grp = kimp - wire * geom.nimp;
            auto tick = bt0.unsqueeze(1) + torch::arange(NT, iopts).unsqueeze(0); // (N,NT)

            // Scatter every padded cell: invalid cells carry zero charge and
            // clamped (in-range) indices, so no masked compaction (which
            // costs a host sync and large index tensors) is needed.
            auto valid = pvalid.unsqueeze(2) & tmask.unsqueeze(1); // (N,NP,NT)
            auto qv = patch.masked_fill_(~valid, 0);
            auto wc = (torch::clamp(wire, wmin, wmax) - wmin).to(idt);           // (N,NP)
            auto gc = torch::where(pvalid, grp, torch::zeros_like(grp)).to(idt); // (N,NP)
            auto tc = (torch::clamp(tick, tmin, tmax) - tmin).to(idt);           // (N,NT)
            auto gidx = ((gc * (W*T) + wc * T).unsqueeze(2) + tc.unsqueeze(1)).reshape({-1});
            auto wt3 = wt.unsqueeze(2);
            flat.index_add_(0, gidx, (qv * wt3).reshape({-1}));
            flat.index_add_(0, gidx + W*T, (qv * (1.0 - wt3)).reshape({-1}));
        }
        const int64_t N = Nall;

        ret.charge = flat.view({G, W, T});
        ret.wire0 = wmin;
        ret.tick0 = tmin;
        ret.ndepos = N;
        return ret;
    }


    ChargeGrid gen_splat(const torch::Tensor& pitch_in,
                         const torch::Tensor& sigma_pitch_in,
                         const torch::Tensor& time_in,
                         const torch::Tensor& sigma_time_in,
                         const torch::Tensor& charge_in,
                         const PlaneGeom& geom,
                         const Binning1D& tbins,
                         double nsigma,
                         int64_t batch_size)
    {
        const auto out_dtype = charge_in.scalar_type();
        auto dev = charge_in.device();
        auto opts = torch::TensorOptions().dtype(torch::kFloat64).device(dev);
        auto iopts = opts.dtype(torch::kInt64);
        auto pc = pitch_in.to(opts) - geom.pmin;
        auto ps = sigma_pitch_in.to(opts);
        auto tc = time_in.to(opts);
        auto ts = sigma_time_in.to(opts);
        auto q = charge_in.to(opts).abs();
        const double pw = geom.pitch;
        const int64_t nw = geom.nwires;

        ChargeGrid ret;
        auto empty = [&]() {
            ret.charge = torch::zeros({1, 0, 0}, opts.dtype(out_dtype));
            return ret;
        };
        auto keep = accept(tc, ts, tbins.min, tbins.max(), nsigma)
            & accept(pc, ps, 0.0, nw * pw, nsigma);
        auto [t0, t1] = sample_bin_range(tc, ts, tbins.min, tbins.size, tbins.nbins, nsigma);
        auto [p0, p1] = sample_bin_range(pc, ps, 0.0, pw, nw, nsigma);
        auto ntd = t1 - t0;
        auto npd = p1 - p0;
        keep = keep & (ntd > 0) & (npd > 0);
        if (! keep.any().item<bool>()) {
            return empty();
        }
        pc = pc.index({keep}); ps = ps.index({keep});
        tc = tc.index({keep}); ts = ts.index({keep});
        q = q.index({keep});
        t0 = t0.index({keep}); ntd = ntd.index({keep});
        p0 = p0.index({keep}); npd = npd.index({keep});
        const int64_t Nall = q.size(0);

        auto bounds = torch::stack({p0.min(), (p0 + npd - 1).max(),
                                    t0.min(), (t0 + ntd - 1).max()}).cpu();
        auto bh = bounds.accessor<int64_t, 1>();
        const int64_t wmin = bh[0], wmax = bh[1], tmin = bh[2], tmax = bh[3];
        const int64_t W = wmax - wmin + 1;
        const int64_t T = tmax - tmin + 1;
        auto flat = torch::zeros({W * T}, opts);

        const int64_t bs = batch_size > 0 ? batch_size : Nall;
        for (int64_t b0 = 0; b0 < Nall; b0 += bs) {
            const int64_t N = std::min(bs, Nall - b0);
            auto bpc = pc.narrow(0, b0, N), bps = ps.narrow(0, b0, N);
            auto btc = tc.narrow(0, b0, N), bts = ts.narrow(0, b0, N);
            auto bq = q.narrow(0, b0, N);
            auto bt0 = t0.narrow(0, b0, N), bntd = ntd.narrow(0, b0, N);
            auto bp0 = p0.narrow(0, b0, N), bnpd = npd.narrow(0, b0, N);
            auto nmax = torch::stack({bntd.max(), bnpd.max()}).cpu();
            const int64_t NT = nmax[0].item<int64_t>();
            const int64_t NP = nmax[1].item<int64_t>();
            auto tmask = torch::arange(NT, iopts).unsqueeze(0) < bntd.unsqueeze(1);
            auto pmask = torch::arange(NP, iopts).unsqueeze(0) < bnpd.unsqueeze(1);
            auto tv = bin_integrals(btc, bts, tbins.min + bt0.to(opts.dtype()) * tbins.size,
                                    tbins.size, NT) * tmask;
            auto pv = bin_integrals(bpc, bps, bp0.to(opts.dtype()) * pw, pw, NP) * pmask;
            auto raw_sum = pv.sum(1) * tv.sum(1);
            auto norm = torch::where(raw_sum > 0, bq / raw_sum, torch::zeros_like(raw_sum));
            auto patch = pv.unsqueeze(2) * tv.unsqueeze(1) * norm.view({N, 1, 1});
            auto wire = bp0.unsqueeze(1) + torch::arange(NP, iopts).unsqueeze(0);
            auto tick = bt0.unsqueeze(1) + torch::arange(NT, iopts).unsqueeze(0);
            auto valid = pmask.unsqueeze(2) & tmask.unsqueeze(1);
            auto qv = torch::where(valid, patch, torch::zeros_like(patch));  // see gen_raster
            auto idx = (torch::clamp(wire, wmin, wmax) - wmin).unsqueeze(2) * T
                + (torch::clamp(tick, tmin, tmax) - tmin).unsqueeze(1);
            flat.index_add_(0, idx.reshape({-1}), qv.reshape({-1}));
        }
        ret.charge = flat.view({1, W, T}).to(out_dtype);
        ret.wire0 = wmin;
        ret.tick0 = tmin;
        ret.ndepos = Nall;
        return ret;
    }
}
