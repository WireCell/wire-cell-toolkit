// pr_ml doc 119: see WireCellClus/ExternalPath.h.
#include "WireCellClus/NeutrinoPatternBase.h"   // first: it has no include guard
#include "WireCellClus/ExternalPath.h"
#include "WireCellUtil/Units.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <map>
#include <optional>

using namespace WireCell;
using namespace WireCell::Clus;

namespace {
    using Line = std::vector<Point>;

    // the direction at an end is that of the segment's points 5 to 30 mm before it, which must span 8 mm
    const double FIT0 = 5 * units::mm, FIT1 = 30 * units::mm, SPAN = 8 * units::mm, SAMPLE = 0.5 * units::mm;
    const double SHORTEST = 30 * units::mm;    // a segment stays at least this long between its ends
    const double NEAR = 0.2 * units::mm;       // a point this little before the new end goes as well
    const double FAR = 10 * units::mm;         // the largest shift across
    constexpr double SAME_WAY = 0.9;               // cosine between the directions of the segment and of its fitted line
    const double DRAWN_ON = 40 * units::mm;    // how far the fitted line is drawn on beyond its end

    // the line in steps of at most SAMPLE, and the length at every point
    std::pair<Line, std::vector<double>> dense(const Line& pts)
    {
        Line p;
        for (size_t i = 0; i < pts.size(); ++i) {
            if (i == 0 || (pts[i] - pts[i - 1]).magnitude() > 1e-9 * units::mm) p.push_back(pts[i]);
        }
        if (p.size() < 2) return {p, std::vector<double>(p.size(), 0.0)};
        std::vector<double> g{0.0};
        for (size_t i = 1; i < p.size(); ++i) g.push_back(g.back() + (p[i] - p[i - 1]).magnitude());
        const int n = std::max(2, static_cast<int>(std::ceil(g.back() / SAMPLE)) + 1);
        Line q;
        std::vector<double> s;
        size_t j = 0;
        for (int i = 0; i < n; ++i) {
            const double x = i + 1 == n ? g.back() : i * (g.back() / (n - 1));
            while (j + 2 < g.size() && x >= g[j + 1]) ++j;
            s.push_back(x);
            q.push_back(i + 1 == n ? p.back() : p[j] + (p[j + 1] - p[j]) * ((x - g[j]) / (g[j + 1] - g[j])));
        }
        return {q, s};
    }

    struct Frame {
        Point end, on;     // the last point; a point of the straight line
        Vector out;        // its direction, outward
    };
    // at the last point of the line
    std::optional<Frame> frame(const Line& pts)
    {
        const auto [q, s] = dense(pts);
        if (q.size() < 2) return std::nullopt;
        Line m;
        double lo = 0, hi = 0;
        for (size_t i = 0; i < q.size(); ++i) {
            const double b = s.back() - s[i];
            if (b < FIT0 || b > FIT1) continue;
            if (m.empty()) lo = hi = b;
            lo = std::min(lo, b);
            hi = std::max(hi, b);
            m.push_back(q[i]);
        }
        if (m.size() < 2 || hi - lo < SPAN) return std::nullopt;
        Point c;
        for (const auto& p : m) c = c + p;
        c = c * (1.0 / m.size());
        Eigen::MatrixXd M(m.size(), 3);
        for (size_t i = 0; i < m.size(); ++i) {
            const auto d = m[i] - c;
            M.row(i) << d.x(), d.y(), d.z();
        }
        const Eigen::Vector3d a = Eigen::JacobiSVD<Eigen::MatrixXd>(M, Eigen::ComputeThinU | Eigen::ComputeThinV).matrixV().col(0);
        Vector u(a[0], a[1], a[2]);
        if (!(u.dot(m.back() - m.front()) > 0)) u = u * -1.0;
        return Frame{pts.back(), c, u};
    }

    // the line without the points beyond the new end, then the new end
    Line cut(const Line& p, const Point& end, const Vector& out, double step)
    {
        size_t n = p.size();
        double back = 0;
        while (n > 1) {
            if (n < p.size()) back += (p[n] - p[n - 1]).magnitude();
            if (!(back <= step + 3.0 * units::mm && (p[n - 1] - end).dot(out) > -NEAR)) break;
            --n;
        }
        Line q(p.begin(), p.begin() + n);
        q.push_back(end);
        return q;
    }

    Line turned(Line p)
    {
        std::reverse(p.begin(), p.end());
        return p;
    }
    Point rounded(const Point& p)
    {
        auto r = [](double v) { return std::rint(v / units::mm * 1e4) / 1e4 * units::mm; };
        return Point(r(p.x()), r(p.y()), r(p.z()));
    }

    enum class Why { ACROSS, NO_FIT, NO_LINE, TURNED, FAR_OFF };
    // the nearest point of the free fit's line to the end p with the outward direction `out`
    std::pair<Why, Point> across(const Point& p, const std::optional<Frame>& f, Line t)
    {
        if (t.size() < 2) return {Why::NO_FIT, p};
        if (!((t.back() - p).magnitude() <= (t.front() - p).magnitude())) t = turned(t);
        const auto g = frame(t);
        if (!g || !f) return {Why::NO_LINE, p};
        if (g->out.dot(f->out) < SAME_WAY) return {Why::TURNED, p};
        t.push_back(g->end + g->out * DRAWN_ON);
        const auto q = dense(t).first;
        size_t best = 0;
        for (size_t i = 1; i < q.size(); ++i) {
            if ((q[i] - p).magnitude() < (q[best] - p).magnitude()) best = i;
        }
        return {(q[best] - p).magnitude() > FAR ? Why::FAR_OFF : Why::ACROSS, q[best]};
    }
}  // namespace

PR::ExternalGraph PR::place_held_ends(const ExternalGraph& eg, double step, const FittedPoints& fitted, ExternalPathStats& stats)
{
    ExternalGraph out = eg;
    std::map<int, size_t> index;
    std::map<int, int> uses;
    for (size_t i = 0; i < out.vertices.size(); ++i) index[out.vertices[i].id] = i;
    for (const auto& s : out.segments) {
        ++uses[s.v0];
        ++uses[s.v1];
    }
    for (auto& s : out.segments) {
        ExternalGraph::Vtx* v[2] = {&out.vertices.at(index.at(s.v0)), &out.vertices.at(index.at(s.v1))};
        const bool held[2] = {v[0]->hold && uses[s.v0] == 1, v[1]->hold && uses[s.v1] == 1};
        if (!held[0] && !held[1]) continue;
        auto keep = [&](const Line& p) {
            s.pts.clear();
            for (const auto& x : p) s.pts.push_back(rounded(x));
        };

        // 1. along
        if (step > 0) {
            std::optional<Frame> f[2];
            if (held[0]) f[0] = frame(turned(s.pts));
            if (held[1]) f[1] = frame(s.pts);
            const Point a = f[0] ? s.pts.front() - f[0]->out * step : s.pts.front(), b = f[1] ? s.pts.back() - f[1]->out * step : s.pts.back();
            if ((a - b).magnitude() >= SHORTEST) {
                Line p = s.pts;
                if (f[1]) p = cut(p, b, f[1]->out, step);
                if (f[0]) p = turned(cut(turned(p), a, f[0]->out, step));
                keep(p);
                if (f[0]) v[0]->p = s.pts.front();
                if (f[1]) v[1]->p = s.pts.back();
                stats.stepped += bool(f[0]) + bool(f[1]);
            }
        }

        // 2. across
        const Line t = fitted(s.id);
        Line p = s.pts;
        for (int k : {0, 1}) {
            if (!held[k]) continue;
            const Line q = k ? p : turned(p);    // the end stands last
            const auto f = frame(q);
            const auto [why, place] = across(q.back(), f, t);
            if (why == Why::NO_FIT) ++stats.no_fit;
            else if (why == Why::NO_LINE) ++stats.no_line;
            else if (why == Why::TURNED) ++stats.turned;
            else if (why == Why::FAR_OFF) ++stats.far;
            else if ((place - q.front()).magnitude() < SHORTEST) ++stats.short_;
            else {
                ++stats.across;
                const auto c = cut(q, place, f->out, 0.0);
                p = k ? c : turned(c);
                keep(p);
                v[k]->p = k ? s.pts.back() : s.pts.front();
            }
        }
    }
    return out;
}
