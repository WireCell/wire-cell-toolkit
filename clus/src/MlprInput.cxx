#include "WireCellClus/MlprInput.h"

#include "WireCellUtil/Exceptions.h"

#include <algorithm>
#include <cmath>
#include <limits>

using namespace WireCell;
using namespace WireCell::Clus;

double Mlpr::network_x(double x_corrected, int dirx, const Frame& frame, double extra_time)
{
    const double shift = dirx * frame.speed * frame.trigger_offset;
    const double x = through_float(x_corrected + shift) - shift;
    return extra_time == 0.0 ? x : x - dirx * frame.speed * extra_time;
}

double Mlpr::median_of(std::vector<double> v)
{
    if (v.empty()) raise<ValueError>("Mlpr::median_of: no value");
    const auto mid = v.begin() + v.size() / 2;
    std::nth_element(v.begin(), mid, v.end());
    if (v.size() % 2) return *mid;
    return (*std::max_element(v.begin(), mid) + *mid) / 2.0;
}

// The positions for the cells, counted from a fixed place of the detector near the median, and one row more: a point far outside, on a corner
// of the coarsest cells.  The network counts its cells from the lowest one, which is this one now.  It lies out of reach of all points.
static void fix_grid(Mlpr::NetworkInput& in, const std::array<std::vector<double>, 3>& pos, const Mlpr::FixedGrid& grid)
{
    const size_t n = in.size();
    const int far = 16;    // coarsest cells between it and the lowest point
    in.f.resize((n + 1) * Mlpr::n_columns, 0.0f);
    in.x.resize((n + 1) * 3);
    in.extra = 1;
    for (int a = 0; a < 3; ++a) {
        const double from = std::floor(in.median[a] / grid.coarsest) * grid.coarsest + grid.offset;
        float low = std::numeric_limits<float>::max();
        for (size_t i = 0; i < n; ++i) low = std::min(low, in.x[3 * i + a] = static_cast<float>((pos[a][i] - from) / 1000.0));
        const double corner = (std::floor(low * 1000.0 / grid.coarsest) - far) * grid.coarsest;
        in.x[3 * n + a] = static_cast<float>((corner + 0.5 * grid.cell) / 1000.0);    // the middle of the cell: no rounding can move it
    }
}

Mlpr::NetworkInput Mlpr::network_input(const InputPoints& pts, const InputSettings& cfg)
{
    const size_t n = pts.size();
    bool same = pts.y.size() == n && pts.z.size() == n && pts.dirx.size() == n && pts.no_single_blob.size() == n;
    for (const auto& q : pts.charge) same = same && q.size() == n;
    for (const auto& e : pts.error) same = same && e.size() == n;
    if (!same || !(pts.frame.empty() || pts.frame.size() == n)) raise<ValueError>("Mlpr::network_input: the arrays of the points differ in length");
    bool moving = !cfg.frames.empty();
    for (const auto& f : cfg.frames) moving = moving && f.speed > 0;
    if (!(moving && cfg.lifetime > 0 && cfg.unit > 0) || cfg.volumes.empty()) {
        raise<ValueError>("Mlpr::network_input: speed, lifetime, unit and the drift volumes must be given");
    }
    if (cfg.grid.on() && !(cfg.grid.cell > 0 && cfg.grid.coarsest >= cfg.grid.cell)) {
        raise<ValueError>("Mlpr::network_input: a fixed grid needs its cell, not larger than the coarsest one");
    }
    NetworkInput out;
    if (n == 0) return out;

    const auto frame_of = [&](size_t i) -> const Frame& { return cfg.frames.at(pts.frame.empty() ? 0 : pts.frame[i]); };

    // positions: round first, then centre
    std::array<std::vector<double>, 3> pos;
    for (auto& p : pos) p.resize(n);
    for (size_t i = 0; i < n; ++i) {
        if (pts.dirx[i] != 1 && pts.dirx[i] != -1) raise<ValueError>("Mlpr::network_input: drift direction %d of point %d", pts.dirx[i], i);
        // a cluster without a flash carries the time -1e12 (QLMatching): its corrected x is no position.  Centring could hide it.
        if (!(std::abs(pts.x[i]) < 1e5)) raise<ValueError>("Mlpr::network_input: corrected x of point %d is %f mm; does its cluster have a time?", i, pts.x[i]);
        pos[0][i] = network_x(pts.x[i], pts.dirx[i], frame_of(i), cfg.extra_time);
        pos[1][i] = through_float(pts.y[i]);
        pos[2][i] = through_float(pts.z[i]);
    }
    for (int a = 0; a < 3; ++a) out.median[a] = median_of(pos[a]);

    const double margin = 20.0, edge = 0.002;    // mm
    out.f.assign(n * n_columns, 0.0f);
    out.x.resize(n * 3);
    out.near_edge.assign(n, 0);
    for (size_t i = 0; i < n; ++i) {
        float* f = &out.f[i * n_columns];
        for (int a = 0; a < 3; ++a) f[a] = out.x[3 * i + a] = static_cast<float>((pos[a][i] - out.median[a]) / 1000.0);

        // the electron lifetime
        const double x = pos[0][i];
        double t = 0;
        bool held = false;
        for (const auto& v : cfg.volumes) {
            if (v.dirx != pts.dirx[i]) continue;
            const double lo = std::min(v.x_anode, v.x_cathode) - margin, hi = std::max(v.x_anode, v.x_cathode) + margin;
            if (std::abs(x - lo) <= edge || std::abs(x - hi) <= edge) out.near_edge[i] = 1;
            if (held || x < lo || x > hi) continue;
            held = true;
            t = v.dirx * (x - v.x_response) / frame_of(i).speed;
        }
        if (!held) ++out.in_no_volume;
        const double factor = std::exp(std::max(t, 0.0) / (1000.0 * cfg.lifetime));

        std::array<double, 4> q;
        // charges and errors as the reference's records hold them: float32
        for (int k = 0; k < 4; ++k) q[k] = through_float(pts.charge[k][i]) * factor;
        for (int k = 0; k < 4; ++k) f[3 + k] = static_cast<float>(std::log1p(std::max(q[k], 0.0) / cfg.unit));
        for (int p = 0; p < 3; ++p) {
            double e = through_float(pts.error[p][i]);
            if (!is_dead(e)) e *= factor;
            bool dead = is_dead(e);
            if (dead && pts.no_single_blob[i]) {
                ++out.cleared[p];
                dead = false;
                e = 0;
            }
            f[7 + p] = dead ? 0.0f : static_cast<float>(std::log1p(e / (std::abs(q[1 + p]) + 1.0)));
            f[10 + p] = dead ? 1.0f : 0.0f;
        }
        f[13] = static_cast<float>(pts.dirx[i]);
        f[14 + static_cast<int>(cfg.detector)] = 1.0f;
    }
    if (cfg.grid.on()) fix_grid(out, pos, cfg.grid);
    return out;
}
