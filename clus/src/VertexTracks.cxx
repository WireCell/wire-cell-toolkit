#include "WireCellClus/VertexTracks.h"
#include "WireCellClus/InterPieces.h"
#include "WireCellUtil/Exceptions.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <stdexcept>
#include <tuple>

using namespace WireCell;
using namespace WireCell::Clus;
using namespace WireCell::Clus::VertexTracks;

namespace {
    constexpr double kGap = 1.0;            // cm: a larger step between two neighbours cuts
    constexpr double kAtVertex = 0.8;       // cm: two neighbours this near to one vertex: a segment ends there, the next begins
    constexpr double kNode = 1.2;           // cm: farther from every node an end becomes a node of its own
    constexpr double kEnd = 3.0;            // cm over which direction and charge are taken at an end
    constexpr double kBend = 30.0;          // degrees
    constexpr double kNearFit = 2.0;        // cm
    constexpr double kFar = 1000.0;         // cm
    constexpr double kMip = 47500.0;        // electrons per cm
    constexpr double kLeastCharge = 500.0;  // electrons
    constexpr double kLeastStep = 0.1;      // cm
    constexpr double kSamePlace = 1e-3;     // cm
    constexpr int kPerFitPoint = kColumns - 2;

    Point3 wide(const Point3f& p) { return {p[0], p[1], p[2]}; }

    Point3 minus(const Point3& a, const Point3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }

    double dot(const Point3& a, const Point3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

    double distance(const Point3& a, const Point3& b)
    {
        const auto d = minus(a, b);
        return std::sqrt(dot(d, d));
    }

    double median(std::vector<double> v)
    {
        const size_t h = v.size() / 2;
        std::sort(v.begin(), v.end());
        return v.size() % 2 ? v[h] : (v[h - 1] + v[h]) / 2;
    }

    // Direction in which a segment leaves one of its ends: from its end point to the last of its points (in order) within kEnd of it
    Point3 way(const Segment& s, bool first, const Cloud& cloud)
    {
        const size_t n = s.rows.size();
        const auto at = [&](size_t i) { return wide(cloud.points[s.rows[first ? i : n - 1 - i]]); };
        const auto p0 = at(0);
        Point3 v{0, 0, 0};
        for (size_t i = n; i-- > 0;) {
            const auto p = at(i);
            if (distance(p, p0) <= kEnd) {
                v = minus(p, p0);
                break;
            }
        }
        const double l = std::sqrt(dot(v, v));
        if (l > 0) {
            for (double& x : v) x /= l;
        }
        return v;
    }

    // Number of segment ends at each node
    std::vector<int> ends_at(const Segments& s)
    {
        std::vector<int> n(s.nodes.size(), 0);
        for (const auto& g : s.segments) {
            for (int e : g.node) ++n[e];
        }
        return n;
    }

    using Values = std::array<double, kPerFitPoint>;    // kLogDqdxMip and the following

    void track_values(const Track& track, const Segments& s, const std::vector<int>& ends, const Cloud& cloud, std::vector<Values>& out)
    {
        std::vector<int> rows;
        for (const auto& [i, forward] : track) {
            const auto& r = s.segments[i].rows;
            if (forward) rows.insert(rows.end(), r.begin(), r.end());
            else rows.insert(rows.end(), r.rbegin(), r.rend());
        }
        const int a = s.segments[track.front().first].node[track.front().second ? 0 : 1];
        const int b = s.segments[track.back().first].node[track.back().second ? 1 : 0];

        const int n = rows.size();
        std::vector<double> step(n + 1), arc(n);    // step i: from the point before point i
        Point3 last = s.nodes[a];
        for (int i = 0; i <= n; ++i) {
            const Point3 p = i < n ? wide(cloud.points[rows[i]]) : s.nodes[b];
            step[i] = distance(p, last);
            last = p;
        }
        std::partial_sum(step.begin(), step.end() - 1, arc.begin());
        const double length = arc.back() + step.back();

        std::vector<double> raw(n), dqdx(n);
        for (int i = 0; i < n; ++i) {
            const double dq = 10.0 * (static_cast<double>(cloud.q[rows[i]]) + 1000.0);
            raw[i] = std::max(dq, kLeastCharge) / std::max((step[i] + step[i + 1]) / 2, kLeastStep);
        }
        for (int i = 0; i < n; ++i) {    // at the ends of the track the last point stands for the missing neighbours
            std::array<double, 5> five;
            for (int k = -2; k <= 2; ++k) five[k + 2] = raw[std::clamp(i + k, 0, n - 1)];
            std::sort(five.begin(), five.end());
            dqdx[i] = five[2];
        }
        const double typical = median(dqdx);

        std::array<double, 2> rise{0, 0}, others;
        for (int e = 0; e < 2; ++e) {
            double sum = 0;
            int m = 0;
            for (int i = 0; i < n; ++i) {
                if ((e == 0 ? arc[i] : length - arc[i]) > kEnd) continue;
                sum += dqdx[i];
                ++m;
            }
            if (m) rise[e] = std::clamp(std::log(sum / m / typical), -2.0, 2.0);
            others[e] = std::log1p(std::max(ends[e == 0 ? a : b] - 1, 0));
        }
        for (int i = 0; i < n; ++i) {
            const double to_a = arc[i], to_b = length - arc[i];
            const int e = to_a <= to_b ? 0 : 1;
            out[rows[i] - cloud.nvertex] = {std::clamp(std::log(dqdx[i] / kMip), -3.0, 3.0),
                                            std::clamp(std::log(dqdx[i] / typical), -2.0, 2.0),
                                            std::log1p(std::min(to_a, to_b)),
                                            std::log1p(std::max(to_a, to_b)),
                                            others[e],
                                            std::log1p(length),
                                            rise[e],
                                            rise[1 - e],
                                            others[1 - e]};
        }
    }
}  // namespace

std::vector<std::pair<int, double>> WireCell::Clus::VertexTracks::nearest(const std::vector<Point3>& from, const std::vector<Point3>& to)
{
    std::vector<std::pair<int, double>> out(from.size(), {-1, 0.0});
    if (to.empty()) return out;
    // A search outward along the longest side of `to`
    Point3 lo = to[0], hi = to[0];
    for (const auto& p : to) {
        for (int k = 0; k < 3; ++k) {
            lo[k] = std::min(lo[k], p[k]);
            hi[k] = std::max(hi[k], p[k]);
        }
    }
    int axis = 0;
    for (int k = 1; k < 3; ++k) {
        if (hi[k] - lo[k] > hi[axis] - lo[axis]) axis = k;
    }
    std::vector<int> order(to.size());
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int a, int b) { return std::make_pair(to[a][axis], a) < std::make_pair(to[b][axis], b); });
    std::vector<double> along(to.size());
    for (size_t i = 0; i < to.size(); ++i) along[i] = to[order[i]][axis];

    for (size_t f = 0; f < from.size(); ++f) {
        const auto& p = from[f];
        long right = std::lower_bound(along.begin(), along.end(), p[axis]) - along.begin(), left = right - 1;
        double best = -1;    // squared distance
        int row = -1;
        const auto look = [&](long i) {
            const auto d = minus(to[order[i]], p);
            const double d2 = dot(d, d);
            if (row < 0 || d2 < best || (d2 == best && order[i] < row)) {
                best = d2;
                row = order[i];
            }
        };
        const auto open = [&](long i) {
            if (i < 0 || i >= static_cast<long>(along.size())) return false;
            const double d = along[i] - p[axis];
            return row < 0 || d * d <= best;
        };
        while (true) {
            const bool l = open(left), r = open(right);
            if (!l && !r) break;
            if (r) look(right++);
            if (l) look(left--);
        }
        out[f] = {row, std::sqrt(best)};
    }
    return out;
}

Cloud WireCell::Clus::VertexTracks::make_cloud(const std::vector<FitRow>& rows)
{
    std::vector<Point3> vertices, inner;
    std::vector<double> qv, qi;
    std::map<Point3, int> seen;
    for (const auto& r : rows) {
        if (!r.vertex) continue;
        Point3 key;
        for (int k = 0; k < 3; ++k) key[k] = std::nearbyint(r.point[k] * 1e4) + 0.0;    // no negative zero
        if (!seen.emplace(key, vertices.size()).second) continue;
        vertices.push_back(r.point);
        qv.push_back(r.q);
    }
    Cloud out;
    if (vertices.empty()) return out;
    for (const auto& r : rows) {
        if (r.vertex) continue;
        inner.push_back(r.point);
        qi.push_back(r.q);
    }
    const auto add = [&out](const Point3& p, double q) {
        out.points.push_back({static_cast<float>(p[0]), static_cast<float>(p[1]), static_cast<float>(p[2])});
        out.q.push_back(static_cast<float>(q));
        out.exact.push_back(p);
    };
    for (size_t i = 0; i < vertices.size(); ++i) add(vertices[i], qv[i]);
    out.nvertex = vertices.size();
    const auto near = nearest(inner, vertices);
    for (size_t i = 0; i < inner.size(); ++i) {
        if (near[i].second > kSamePlace) add(inner[i], qi[i]);
    }
    return out;
}

Segments WireCell::Clus::VertexTracks::cut_segments(const Cloud& cloud)
{
    Segments out;
    const int nv = cloud.nvertex, n = cloud.points.size();
    if (cloud.q.size() != cloud.points.size() || nv > n) throw std::invalid_argument("VertexTracks: the cloud's sizes do not fit");
    for (int i = 0; i < nv; ++i) out.nodes.push_back(wide(cloud.points[i]));
    if (nv == n) return out;

    // the vertices within kAtVertex of a fit point
    const auto near = [&](int row) {
        std::vector<int> v;
        const auto p = wide(cloud.points[row]);
        for (int i = 0; i < nv; ++i) {
            if (distance(out.nodes[i], p) <= kAtVertex) v.push_back(i);
        }
        return v;
    };
    // The node at a segment's end: the nearest one, or a new one at the point itself
    const auto node = [&](int row) {
        const auto p = wide(cloud.points[row]);
        int best = -1;
        double d = 0;
        for (size_t i = 0; i < out.nodes.size(); ++i) {
            const double di = distance(out.nodes[i], p);
            if (best < 0 || di < d) {
                best = i;
                d = di;
            }
        }
        if (best >= 0 && d <= kNode) return best;
        out.nodes.push_back(p);
        return static_cast<int>(out.nodes.size()) - 1;
    };

    std::vector<std::vector<int>> pieces{{nv}};
    auto before = near(nv);
    for (int i = nv + 1; i < n; ++i) {
        auto now = near(i);
        std::vector<int> both;
        std::set_intersection(before.begin(), before.end(), now.begin(), now.end(), std::back_inserter(both));
        if (distance(wide(cloud.points[i]), wide(cloud.points[i - 1])) > kGap || !both.empty()) pieces.emplace_back();
        pieces.back().push_back(i);
        before = std::move(now);
    }
    for (auto& rows : pieces) {
        const int a = node(rows.front()), b = node(rows.back());    // in this order: the second end can stand at a node of the first
        out.segments.push_back({std::move(rows), {a, b}});
    }
    return out;
}

std::vector<Track> WireCell::Clus::VertexTracks::join_segments(const Segments& s, const Cloud& cloud)
{
    using End = std::pair<int, int>;    // segment, end (0 the first point, 1 the last)
    const int n = s.segments.size();
    std::vector<std::array<Point3, 2>> ways;
    std::vector<std::vector<End>> at(s.nodes.size());
    for (int i = 0; i < n; ++i) {
        const auto& g = s.segments[i];
        ways.push_back({way(g, true, cloud), way(g, false, cloud)});
        for (int e = 0; e < 2; ++e) at[g.node[e]].emplace_back(i, e);
    }
    const double straight = std::cos(kBend * M_PI / 180.0);
    std::vector<std::array<End, 2>> link(n, {End{-1, 0}, End{-1, 0}});
    for (const auto& ends : at) {
        // at every node the straightest pair first
        std::vector<std::tuple<double, End, End>> pairs;
        for (size_t x = 0; x < ends.size(); ++x) {
            for (size_t y = x + 1; y < ends.size(); ++y) {
                const auto &e = ends[x], &f = ends[y];
                if (e.first == f.first) continue;
                const double c = -dot(ways[e.first][e.second], ways[f.first][f.second]);
                if (c >= straight) pairs.emplace_back(c, e, f);
            }
        }
        std::sort(pairs.rbegin(), pairs.rend());
        for (const auto& [c, e, f] : pairs) {
            auto &le = link[e.first][e.second], &lf = link[f.first][f.second];
            if (le.first >= 0 || lf.first >= 0) continue;
            le = f;
            lf = e;
        }
    }

    std::vector<Track> tracks;
    std::vector<bool> done(n, false);
    const auto walk = [&](End start) {
        if (done[start.first]) return;
        Track t;
        while (start.first >= 0 && !done[start.first]) {
            done[start.first] = true;
            t.emplace_back(start.first, start.second == 0);
            start = link[start.first][1 - start.second];
        }
        tracks.push_back(std::move(t));
    };
    for (int i = 0; i < n; ++i) {
        for (int e = 0; e < 2; ++e) {
            if (link[i][e].first < 0) walk({i, e});
        }
    }
    for (int i = 0; i < n; ++i) walk({i, 0});    // what is left are closed loops
    return tracks;
}

std::vector<Row> WireCell::Clus::VertexTracks::columns(const Cloud& cloud, const std::vector<Point3f>& points)
{
    Row none{};
    none[kLogDistance] = std::log1p(kFar);
    std::vector<Row> out(points.size(), none);
    if (cloud.points.size() <= cloud.nvertex) return out;

    const auto s = cut_segments(cloud);
    const auto ends = ends_at(s);
    std::vector<Values> values(cloud.points.size() - cloud.nvertex);
    for (const auto& t : join_segments(s, cloud)) track_values(t, s, ends, cloud, values);

    std::vector<Point3> from, to;
    for (const auto& p : points) from.push_back(wide(p));
    for (size_t i = cloud.nvertex; i < cloud.points.size(); ++i) to.push_back(wide(cloud.points[i]));
    const auto near = nearest(from, to);
    for (size_t i = 0; i < points.size(); ++i) {
        const auto& [row, d] = near[i];
        out[i][kLogDistance] = std::log1p(std::min(d, kFar));
        if (!(d < kNearFit)) continue;
        out[i][kNear] = 1;
        for (int k = 0; k < kPerFitPoint; ++k) out[i][k + 2] = values[row][k];
    }
    return out;
}

std::map<int, std::vector<int>> WireCell::Clus::VertexTracks::clusters_of_groups(const std::vector<Point3>& image, const std::vector<int>& cluster, const std::vector<Point3>& points, const std::vector<int>& group)
{
    if (image.size() != cluster.size() || points.size() != group.size()) {
        raise<ValueError>("VertexTracks: %d image points, %d clusters; %d points, %d groups", image.size(), cluster.size(), points.size(), group.size());
    }
    for (const auto* v : {&image, &points}) {
        for (const auto& p : *v) {
            if (!std::isfinite(p[0]) || !std::isfinite(p[1]) || !std::isfinite(p[2])) raise<ValueError>("VertexTracks: a place that is not finite");
        }
    }
    if (image.empty()) return {};
    if (points.empty()) raise<ValueError>("VertexTracks: image points, but none with a group");
    struct Count {
        size_t all{0};
        std::map<int, size_t> in;
    };
    std::map<int, Count> count;
    const InterPieces::Tree tree(points);
    for (size_t i = 0; i < image.size(); ++i) {
        auto& c = count[cluster[i]];
        ++c.all;
        const int g = group[tree.nearest(image[i]).first];
        if (g >= 0) ++c.in[g];
    }
    std::map<int, std::vector<int>> out;
    for (const auto& [id, c] : count) {
        for (const auto& [g, n] : c.in) {
            if (2 * n > c.all) out[g].push_back(id);
        }
    }
    return out;
}
