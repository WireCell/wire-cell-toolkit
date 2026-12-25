// pr_ml doc 109: trunks and dense cores of showers, read from the finished external graph (EgBody.h).

#include "WireCellClus/EgBody.h"

#include "EgPrivate.h"

#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/Spdlog.h"   // for fmt

#include <Eigen/Dense>

#include <algorithm>
#include <map>

using namespace WireCell;
using namespace WireCell::Clus;
using namespace WireCell::Clus::Eg;

namespace {

    constexpr double CELL = 5, AROUND = 30, IN_BODY = 5, SLAB = 20, FIRST = 30, ON_TRUNK = 1;   // mm
    using Cell = std::array<long, 3>;
    Cell cell_of(const Vec3& p) { return {cell_number(p.x, CELL), cell_number(p.y, CELL), cell_number(p.z, CELL)}; }

    // How many cells within 30 mm of a point hold a point of the image: the mean of two grids, half a cell apart, so that it depends less on where
    // the image lies in the grid.  Twice the mean, to stay with whole numbers
    class Fullness {
      public:
        explicit Fullness(const Event& ev)
        {
            for (size_t i = 0; i < ev.X.size(); ++i) {
                if (ev.in[i]) m_x.push_back(ev.X[i]);
            }
            for (int g = 0; g < 2; ++g) {
                std::map<Cell, int> num;
                for (const auto& x : m_x) m_cell[g].push_back(num.emplace(cell_of(x + 0.5 * g * Vec3{CELL, CELL, CELL}), static_cast<int>(num.size())).first->second);
                m_seen[g].assign(num.size(), -1);
            }
            m_tree = Tree(m_x);
        }
        int twice(const Vec3& x)
        {
            ++m_call;
            int n = 0;
            for (int k : m_tree.ball_unsorted(x, AROUND)) {
                for (int g = 0; g < 2; ++g) {
                    int& last = m_seen[g][m_cell[g][k]];
                    n += last != m_call;
                    last = m_call;
                }
            }
            return n;
        }

      private:
        std::vector<Vec3> m_x;
        std::array<std::vector<int>, 2> m_cell, m_seen;
        int m_call{0};
        Tree m_tree;
    };

    // the core points in groups: cells of 5 mm with at most one empty cell between them; groups in the order of their first point
    std::vector<std::vector<int>> groups(const std::vector<int>& core, const Event& ev)
    {
        std::map<Cell, std::vector<int>> at;
        for (int i : core) at[cell_of(ev.X[i])].push_back(i);
        std::map<Cell, int> of;
        std::vector<std::vector<int>> out;
        for (int i : core) {
            const Cell c0 = cell_of(ev.X[i]);
            if (of.count(c0)) continue;
            const int g = static_cast<int>(out.size());
            out.emplace_back();
            std::vector<Cell> todo{c0};
            of[c0] = g;
            while (!todo.empty()) {
                const Cell c = todo.back();
                todo.pop_back();
                append(out[g], at[c]);
                for (long x = -2; x <= 2; ++x) {
                    for (long y = -2; y <= 2; ++y) {
                        for (long z = -2; z <= 2; ++z) {
                            const Cell d{c[0] + x, c[1] + y, c[2] + z};
                            if (at.count(d) && of.emplace(d, g).second) todo.push_back(d);
                        }
                    }
                }
            }
            std::sort(out[g].begin(), out[g].end());
        }
        return out;
    }

    // the segments that lie on the trunk, in order along it
    std::vector<int> on_trunk(const Line& trunk, const File& f)
    {
        std::vector<std::pair<double, int>> found;
        for (size_t k = 0; k < f.segments.size(); ++k) {
            const auto& s = f.segments[k];
            if (s.track || s.pts.size() < 2) continue;
            const auto P = resample(s.pts, 1.0);
            size_t near = 0;
            double lo = INF, hi = -INF, mean = 0;
            for (const auto& x : P) {
                const Foot h = foot(trunk, x);
                near += h.d <= ON_TRUNK;
                lo = std::min(lo, h.s);
                hi = std::max(hi, h.s);
                mean += h.s / P.size();
            }
            if (near >= 0.9 * P.size() && hi - lo >= 0.8 * length(s.pts)) found.emplace_back(mean, static_cast<int>(k));
        }
        std::sort(found.begin(), found.end());
        std::vector<int> out;
        for (const auto& [s, k] : found) out.push_back(k);
        return out;
    }

}  // namespace

Eg::Shape Eg::shape(const std::vector<Vec3>& X, const std::vector<double>& q, const Vec3* from)
{
    if (X.size() != q.size()) raise<ValueError>("external graph body: %d places, %d charges", X.size(), q.size());
    double Q = 0;
    Vec3 c;
    for (size_t i = 0; i < X.size(); ++i) {
        if (!(q[i] >= 0)) raise<ValueError>("external graph body: a charge below 0");
        Q += q[i];
        c = c + q[i] * X[i];
    }
    if (!(Q > 0)) raise<ValueError>("external graph body: no charge");
    c = c / Q;
    Eigen::Matrix3d M = Eigen::Matrix3d::Zero();
    for (size_t i = 0; i < X.size(); ++i) {
        const Eigen::Vector3d d(X[i].x - c.x, X[i].y - c.y, X[i].z - c.z);
        M += q[i] / Q * d * d.transpose();
    }
    const Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> e(M);
    const Eigen::Vector3d a = e.eigenvectors().col(2);
    Shape s;
    s.axis = {a[0], a[1], a[2]};
    if (from ? dot(s.axis, c - *from) < 0 : s.axis.z < 0) s.axis = -1.0 * s.axis;
    std::vector<std::pair<double, double>> along;   // place on the axis, charge
    double w2 = 0;
    for (size_t i = 0; i < X.size(); ++i) {
        const Vec3 d = X[i] - c;
        const double t = dot(d, s.axis);
        along.emplace_back(t, q[i]);
        w2 += q[i] / Q * std::max(0.0, dot(d, d) - t * t);
    }
    std::sort(along.begin(), along.end());
    double lo = along.front().first, hi = along.back().first, sum = 0;
    bool begun = false;
    for (const auto& [t, x] : along) {
        sum += x;
        if (!begun && sum >= 0.01 * Q) {
            lo = t;
            begun = true;
        }
        if (sum >= 0.99 * Q) {
            hi = t;
            break;
        }
    }
    s.start = c + lo * s.axis;
    s.length = hi - lo;
    s.width = std::sqrt(w2);
    s.profile.assign(std::max<size_t>(1, static_cast<size_t>(std::ceil(s.length / SLAB))), 0.0);
    for (const auto& [t, x] : along) {
        const double k = std::floor((t - lo) / SLAB);
        s.profile[static_cast<size_t>(std::clamp(k, 0.0, static_cast<double>(s.profile.size() - 1)))] += x;
    }
    return s;
}

Eg::Showers Eg::showers(const Made& made, const Steady& steady, const File& f, const CoreRule& rule)
{
    if (rule.cells <= 0 || rule.part < 1 || rule.least < 1) raise<ValueError>("external graph body: the numbers of the core must be above 0");
    const Tie tie(steady.tie);
    const Event& ev = made.event;
    const auto tp = point_types(made.pieces);
    std::vector<std::vector<int>> parts;
    for (auto& u : units(ev, made.pieces, tp)) {
        if (tp[u[0]] == SHOWER) parts.push_back(std::move(u));
    }

    // the trunks as the builder first made them, each with its part: the one with the most points within 8 mm
    Showers out;
    std::vector<Line> lines;
    std::map<size_t, int> trunk_of;   // part -> trunk
    std::map<int, std::vector<size_t>> of_piece;
    for (size_t u = 0; u < parts.size(); ++u) of_piece[made.pieces.of[parts[u][0]]].push_back(u);
    for (const auto& s : made.first.segs) {
        if (s.track || s.kind != SHOWER || s.P.size() < 2) continue;
        const auto it = of_piece.find(s.piece);
        if (it == of_piece.end()) continue;
        int most = 0;
        size_t at = it->second[0];
        for (size_t u : it->second) {
            if (it->second.size() == 1) {   // no choice
                most = 1;
                break;
            }
            int near = 0;
            for (double d : to_line(take(ev.X, parts[u]), s.P)) near += !above(d, R_OWN);
            if (near > most) {
                most = near;
                at = u;
            }
        }
        if (!most || trunk_of.count(at)) continue;
        Trunk t;
        t.segments = on_trunk(s.P, f);
        if (t.segments.empty()) continue;
        t.cluster = ev.cluster[parts[at][0]];
        t.points = static_cast<int>(parts[at].size());
        t.found = s.v0 >= 0;
        t.start = s.P.front();
        t.length = length(s.P);
        const auto L = arc(s.P);
        const size_t k = std::lower_bound(L.begin(), L.end(), std::min(FIRST, L.back())) - L.begin();
        const size_t j = std::min(k, s.P.size() - 1);
        const double back = j > 0 && L[j] > FIRST ? (L[j] - FIRST) / (L[j] - L[j - 1]) : 0;
        t.direction = unit((j > 0 ? s.P[j] + back * (s.P[j - 1] - s.P[j]) : s.P[j]) - s.P.front());
        trunk_of[at] = static_cast<int>(out.trunks.size());
        out.trunks.push_back(std::move(t));
        lines.push_back(s.P);
    }

    // the bodies: connected groups of the points round which the image is full
    Fullness full(ev);
    std::vector<Vec3> inside;
    std::vector<int> body;   // of every point of `inside`
    for (size_t u = 0; u < parts.size(); ++u) {
        if (static_cast<int>(parts[u].size()) < rule.part) continue;
        std::vector<int> core;
        for (int i : parts[u]) {
            if (full.twice(ev.X[i]) >= 2 * rule.cells) core.push_back(i);
        }
        for (const auto& g : groups(core, ev)) {
            if (static_cast<int>(g.size()) < rule.least) continue;
            Body b;
            b.cluster = ev.cluster[g[0]];
            const auto t = trunk_of.find(u);
            if (t != trunk_of.end()) b.trunk = t->second;
            for (int i : g) {
                inside.push_back(ev.X[i]);
                body.push_back(static_cast<int>(out.bodies.size()));
                b.points.push_back(made.was[i]);
            }
            std::sort(b.points.begin(), b.points.end());
            out.bodies.push_back(std::move(b));
        }
    }
    if (out.bodies.empty()) return out;

    const Tree near(inside);
    auto body_at = [&](const Vec3& x) {
        int at = -1;
        double d = INF;
        for (int k : near.ball(x, IN_BODY)) {   // most lines are far from every body: no search for the nearest there
            if (!below(dist(inside[k], x), d)) continue;
            d = dist(inside[k], x);
            at = body[k];
        }
        return at;
    };
    std::set<int> trunks;
    for (size_t t = 0; t < lines.size(); ++t) {
        trunks.insert(out.trunks[t].segments.begin(), out.trunks[t].segments.end());
        const auto P = resample(lines[t], 1.0);
        const auto s = arc(P);
        for (size_t i = 0; i < P.size() && out.trunks[t].clean < 0; ++i) {
            const int b = body_at(P[i]);
            if (b < 0) continue;
            out.trunks[t].clean = s[i];
            out.trunks[t].body = b;
        }
        for (size_t b = 0; b < out.bodies.size() && out.trunks[t].clean < 0; ++b) {   // it meets none: the largest of its part
            auto& m = out.trunks[t].body;
            if (out.bodies[b].trunk == static_cast<int>(t) && (m < 0 || out.bodies[b].points.size() > out.bodies[m].points.size())) m = static_cast<int>(b);
        }
    }
    for (size_t k = 0; k < f.segments.size(); ++k) {
        if (f.segments[k].track || trunks.count(static_cast<int>(k))) continue;
        const auto P = resample(f.segments[k].pts, 1.0);
        std::vector<int> n(out.bodies.size(), 0);
        size_t in = 0;
        for (const auto& x : P) {
            const int b = body_at(x);
            if (b < 0) continue;
            ++in;
            ++n[b];
        }
        if (2 * in > P.size()) out.bodies[argmax(n)].segments.push_back(static_cast<int>(k));
    }
    return out;
}

std::string Eg::to_json(const File& f, const Showers& s)
{
    auto num = [](double v) {   // four places are more than enough here
        return fmt::format("{:.4f}", v == 0 ? 0.0 : v);
    };
    auto point = [&](const Vec3& p) { return "[" + num(p.x) + ", " + num(p.y) + ", " + num(p.z) + "]"; };
    auto join = [](const auto& v, auto text) {
        std::string t;
        for (const auto& x : v) t += (t.empty() ? "" : ", ") + text(x);
        return "[" + t + "]";
    };
    auto whole = [](int i) { return std::to_string(i); };
    auto charge = [](double v) { return fmt::format("{:.0f}", v); };
    std::string b, t;
    for (size_t i = 0; i < s.bodies.size(); ++i) {
        const auto& x = s.bodies[i];
        b += fmt::format("{}{{\"id\": {}, \"cluster\": {}, \"trunk\": {}, \"n_points\": {}, \"points\": {}, \"start\": {}, \"axis\": {}, \"length\": {}, \"width\": {}, \"charge\": {}, \"charge_plane\": {}, \"profile_step\": {:.0f}, \"profile\": {}, \"segments\": {}}}",
                         i ? ", " : "", i + 1, x.cluster, x.trunk < 0 ? -1 : x.trunk + 1, x.points.size(), join(x.points, whole), point(x.shape.start), point(x.shape.axis), num(x.shape.length),
                         num(x.shape.width), join(x.charge, charge), x.plane, SLAB, join(x.shape.profile, charge), join(x.segments, whole));
    }
    for (size_t i = 0; i < s.trunks.size(); ++i) {
        const auto& x = s.trunks[i];
        t += fmt::format("{}{{\"id\": {}, \"cluster\": {}, \"body\": {}, \"n_points\": {}, \"found\": {}, \"segments\": {}, \"start\": {}, \"axis\": {}, \"length\": {}, \"to_core\": {}}}", i ? ", " : "", i + 1, x.cluster,
                         x.body < 0 ? -1 : x.body + 1, x.points, x.found ? "true" : "false", join(x.segments, whole), point(x.start), point(x.direction), num(x.length), x.clean < 0 ? "-1" : num(x.clean));
    }
    std::string g = to_json(f);
    g.pop_back();   // the closing brace
    return g + ", \"bodies\": [" + b + "], \"trunks\": [" + t + "]}";
}
