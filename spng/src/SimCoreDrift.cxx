/** @file SimCoreDrift.cxx
    @brief simng core: drift.  See Sim/Drift.h.
 */
#include "WireCellSpng/Sim/Drift.h"
#include "WireCellSpng/Sim/Depos.h"

#include <stdexcept>

using torch::indexing::Slice;

namespace WireCell::SPNG::Sim {

    namespace {

        /// Open interval test in either order.
        torch::Tensor between(const torch::Tensor& x, double a, double b)
        {
            return ((a < x) & (x < b)) | ((b < x) & (x < a));
        }

        /// Assign each coordinate a response-plane coordinate and direction:
        /// -1 near (anti-drift), +1 bulk, 0 outside.
        std::pair<torch::Tensor, torch::Tensor>
        classify(const torch::Tensor& x, const std::vector<DriftRegion>& regions)
        {
            auto respx = torch::zeros_like(x);
            auto dir = torch::zeros_like(x);
            for (const auto& r : regions) {
                auto in = between(x, r.anode, r.response) & (dir == 0);
                respx = torch::where(in, torch::full_like(x, r.response), respx);
                dir = torch::where(in, torch::full_like(x, -1.0), dir);
            }
            for (const auto& r : regions) {
                auto in = between(x, r.response, r.cathode) & (dir == 0);
                respx = torch::where(in, torch::full_like(x, r.response), respx);
                dir = torch::where(in, torch::full_like(x, 1.0), dir);
            }
            return {respx, dir};
        }

        /// Absorbed charge for bulk drift time dt (zero where dt <= 0).
        torch::Tensor absorbed(const torch::Tensor& q, const torch::Tensor& dt,
                               const DriftParams& p, std::optional<torch::Generator>& gen)
        {
            auto prob = torch::where(dt > 0, 1.0 - torch::exp(-dt / p.lifetime),
                                     torch::zeros_like(dt));
            if (! p.fluctuate) {
                return q * prob;
            }
            auto count = q.abs().floor().contiguous();
            auto n = torch::binomial(count, prob.contiguous(), gen);
            return torch::where(q < 0, -n, n);
        }
    }

    DriftResult drift_depos(const torch::Tensor& depos,
                            const std::vector<DriftRegion>& regions,
                            const DriftParams& p,
                            std::optional<torch::Generator> gen)
    {
        if (depos.dim() != 2 || depos.size(1) != DepoCol::ncols) {
            throw std::invalid_argument("drift_depos: depos must be (N, 7)");
        }
        if (p.speed <= 0) {
            throw std::invalid_argument("drift_depos: drift speed must be positive");
        }
        const int64_t ax = DepoCol::x + p.axis;
        auto x = depos.index({Slice(), ax});
        auto q = depos.index({Slice(), DepoCol::q});
        auto [respx, dir] = classify(x, regions);
        auto keep = (dir != 0) & (q != 0);
        auto index = torch::nonzero(keep).squeeze(1);
        auto d = depos.index({index}).clone();
        respx = respx.index({index});
        dir = dir.index({index});
        x = d.index({Slice(), ax});
        q = d.index({Slice(), DepoCol::q});

        auto dt = torch::abs(respx - x) / p.speed;
        auto bulk_dt = torch::where(dir > 0, dt, torch::zeros_like(dt));
        auto qf = q - absorbed(q, bulk_dt, p, gen);
        auto L = d.index({Slice(), DepoCol::L});
        auto T = d.index({Slice(), DepoCol::T});
        d.index_put_({Slice(), DepoCol::L}, torch::sqrt(2.0 * p.DL * bulk_dt + L*L));
        d.index_put_({Slice(), DepoCol::T}, torch::sqrt(2.0 * p.DT * bulk_dt + T*T));
        d.index_put_({Slice(), DepoCol::t}, d.index({Slice(), DepoCol::t}) + dir * dt + p.time_offset);
        d.index_put_({Slice(), DepoCol::q}, qf * p.charge_scale);
        d.index_put_({Slice(), ax}, respx);
        return {d, index};
    }

    DriftResult drift_segments(const torch::Tensor& segs,
                               const std::vector<DriftRegion>& regions,
                               const DriftParams& p,
                               std::optional<torch::Generator> gen)
    {
        if (segs.dim() != 2 || segs.size(1) != SegCol::ncols) {
            throw std::invalid_argument("drift_segments: segments must be (N, 11)");
        }
        if (p.speed <= 0) {
            throw std::invalid_argument("drift_segments: drift speed must be positive");
        }
        const int64_t ax0 = SegCol::x0 + p.axis;
        const int64_t ax1 = SegCol::x1 + p.axis;
        auto x0 = segs.index({Slice(), ax0});
        auto x1 = segs.index({Slice(), ax1});
        auto q = segs.index({Slice(), SegCol::q});
        auto [respx, dir] = classify(0.5*(x0 + x1), regions);
        auto keep = (dir != 0) & (q != 0);
        auto index = torch::nonzero(keep).squeeze(1);
        auto s = segs.index({index}).clone();
        respx = respx.index({index});
        dir = dir.index({index});
        x0 = s.index({Slice(), ax0});
        x1 = s.index({Slice(), ax1});
        q = s.index({Slice(), SegCol::q});

        // Signed per-endpoint drift time: positive on the bulk side of the
        // response plane.  The sign of (x - respx) on the bulk side is that
        // of the segment's own region direction times the side of its midpoint.
        auto mid_side = torch::sign(0.5*(x0 + x1) - respx);
        auto bulk_side = mid_side * dir; // +1 if bulk is on the midpoint's side
        auto sdt0 = (x0 - respx) * bulk_side / p.speed;
        auto sdt1 = (x1 - respx) * bulk_side / p.speed;
        auto bulk_dt = torch::clamp_min(torch::maximum(sdt0, sdt1), 0.0);

        auto qf = q - absorbed(q, bulk_dt, p, gen);
        auto L = s.index({Slice(), SegCol::L});
        auto T = s.index({Slice(), SegCol::T});
        s.index_put_({Slice(), SegCol::L}, torch::sqrt(2.0 * p.DL * bulk_dt + L*L));
        s.index_put_({Slice(), SegCol::T}, torch::sqrt(2.0 * p.DT * bulk_dt + T*T));
        s.index_put_({Slice(), SegCol::t0}, s.index({Slice(), SegCol::t0}) + sdt0 + p.time_offset);
        s.index_put_({Slice(), SegCol::t1}, s.index({Slice(), SegCol::t1}) + sdt1 + p.time_offset);
        s.index_put_({Slice(), SegCol::q}, qf * p.charge_scale);
        s.index_put_({Slice(), ax0}, respx);
        s.index_put_({Slice(), ax1}, respx);
        return {s, index};
    }

}
