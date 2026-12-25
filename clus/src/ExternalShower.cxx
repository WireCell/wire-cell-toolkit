// pr_ml docs 92 (O825, O829) and 109: see WireCellClus/ExternalShower.h.
#include "WireCellClus/ExternalShower.h"
#include "WireCellClus/Facade_Cluster.h"
#include "WireCellClus/PrSegmentId.h"
#include "WireCellClus/PRSegment.h"
#include "WireCellUtil/PointCloudDataset.h"
#include "WireCellUtil/Units.h"

#include <boost/range/iterator_range.hpp>

#include <algorithm>
#include <cmath>
#include <set>
#include <tuple>

using namespace WireCell;
using namespace WireCell::Clus;
using WireCell::PointCloud::Array;
using WireCell::PointCloud::Dataset;

std::vector<double> PR::trunk_dqdx(const std::vector<Point>& path, const std::vector<ChargePoint>& points, double reach, double step, int nsteps)
{
    std::vector<double> out(std::max(nsteps, 0), -1);
    if (path.size() < 2 || nsteps < 1) return out;
    std::vector<double> way(path.size(), 0);
    for (size_t i = 1; i < path.size(); ++i) way[i] = way[i - 1] + (path[i] - path[i - 1]).magnitude();
    for (int k = 0; k < nsteps; ++k) if (k * step < way.back()) out[k] = 0;

    // each place once: the order of the points must not matter, so equal places are found by their rounded coordinates
    std::set<std::tuple<long, long, long>> seen;
    for (const auto& q : points) {
        const double grid = 0.001 * units::mm;
        if (!seen.emplace(std::lround(q.p.x() / grid), std::lround(q.p.y() / grid), std::lround(q.p.z() / grid)).second) continue;
        double best = reach, at = -1;
        for (size_t i = 1; i < path.size(); ++i) {
            const auto along = path[i] - path[i - 1];
            const double len = along.magnitude();
            if (len <= 0) continue;
            const double t = std::clamp(along.dot(q.p - path[i - 1]) / (len * len), 0.0, 1.0);
            const double d = (q.p - (path[i - 1] + along * t)).magnitude();
            if (d < best) { best = d; at = way[i - 1] + t * len; }
        }
        if (at < 0) continue;
        const double half = 0.5 * std::max(q.dx, 1e-6 * units::mm);
        for (int k = 0; k < nsteps; ++k) {
            if (k * step >= way.back()) break;
            const double lo = k == 0 ? at - half : std::max(at - half, k * step), hi = std::min(at + half, (k + 1) * step);
            if (hi > lo) out[k] += q.dQ * (hi - lo) / (2 * half);
        }
    }
    for (int k = 0; k < nsteps && k * step < way.back(); ++k) out[k] /= std::min(step, way.back() - k * step);
    return out;
}

std::vector<Point> PR::join_segments(const std::vector<std::vector<Point>>& segments, const Point& start)
{
    std::vector<Point> out;
    for (const auto& s : segments) {
        if (s.empty()) continue;
        const Point from = out.empty() ? start : out.back();
        const bool turn = (s.back() - from).magnitude() < (s.front() - from).magnitude();
        if (turn) out.insert(out.end(), s.rbegin(), s.rend());
        else out.insert(out.end(), s.begin(), s.end());
    }
    return out;
}

namespace {
    /// columns that grow row by row, then one dataset
    struct Table {
        std::map<std::string, std::vector<int>> i;
        std::map<std::string, std::vector<double>> d;
        void point(const std::string& name, const Point& p, double unit) { d[name + "_x"].push_back(p.x() / unit); d[name + "_y"].push_back(p.y() / unit); d[name + "_z"].push_back(p.z() / unit); }
        void put(Facade::Cluster& c, const std::string& name) const {
            std::map<std::string, Array> a;
            for (const auto& [k, v] : i) a.emplace(k, Array(v));
            for (const auto& [k, v] : d) a.emplace(k, Array(v));
            if (!a.empty()) c.local_pcs()[name] = Dataset(a);
        }
    };
}

std::pair<int, int> PR::shower_tables(const ExternalGraph& eg, const std::map<int, SegmentPtr>& made, Graph& graph,
                                      const std::vector<Facade::Cluster*>& clusters)
{
    if (eg.bodies.empty() && eg.trunks.empty()) return {0, 0};
    std::map<int, Facade::Cluster*> by_id;
    for (auto* c : clusters) if (c) by_id[c->ident()] = c;
    std::map<int, Table> body, profile, segs, trunk;   // by the cluster's number
    int nb = 0, nt = 0;

    std::map<int, const ExternalGraph::Trunk*> trunk_of;   // segment of the file -> its trunk
    std::map<int, int> order_of;
    for (const auto& t : eg.trunks) for (size_t k = 0; k < t.segments.size(); ++k) { trunk_of[t.segments[k]] = &t; order_of[t.segments[k]] = static_cast<int>(k); }
    std::map<int, int> body_of;                            // segment of the file that is not reliable -> its body
    std::map<int, int> cluster_of;
    for (const auto& b : eg.bodies) for (int s : b.segments) { body_of[s] = b.id; cluster_of[s] = b.cluster; }
    for (const auto& t : eg.trunks) for (int s : t.segments) cluster_of[s] = t.cluster;

    for (const auto& b : eg.bodies) {
        if (!by_id.count(b.cluster)) continue;
        auto& t = body[b.cluster];
        t.i["body_id"].push_back(b.id); t.i["trunk_id"].push_back(b.trunk); t.i["n_points"].push_back(b.n_points); t.i["charge_plane"].push_back(b.charge_plane);
        t.point("start", b.start, units::cm); t.point("axis", b.axis, 1);
        t.d["length"].push_back(b.length / units::cm); t.d["width"].push_back(b.width / units::cm);
        for (int k = 0; k < 3; ++k) t.d[std::string("charge_") + "uvw"[k]].push_back(b.charge[k]);
        for (size_t k = 0; k < b.profile.size(); ++k) {
            auto& r = profile[b.cluster];
            r.i["body_id"].push_back(b.id); r.d["from"].push_back(k * b.profile_step / units::cm); r.d["step"].push_back(b.profile_step / units::cm); r.d["charge"].push_back(b.profile[k]);
        }
        ++nb;
    }

    for (const auto& [sid, cid] : cluster_of) {
        auto it = made.find(sid);
        if (it == made.end() || !it->second || !by_id.count(cid)) continue;   // the fit did not take this segment
        const auto* seg = it->second.get();
        const auto* tr = trunk_of.count(sid) ? trunk_of.at(sid) : nullptr;
        const int own = seg->cluster() ? seg->cluster()->get_cluster_id() : -1, index = static_cast<int>(seg->get_graph_index());
        auto& t = segs[cid];
        t.i["graph_segment_id"].push_back(sid); t.i["graph_index"].push_back(index);
        t.i["segment_id"].push_back(pr_segment_id(own, index, true));   // as T_segment and T_rec_charge with the writer's wide_sid, which eg_build sets
        t.i["body_id"].push_back(body_of.count(sid) ? body_of.at(sid) : -1);
        t.i["reliable"].push_back(body_of.count(sid) ? 0 : 1);
        t.i["trunk_id"].push_back(tr ? tr->id : -1); t.i["trunk_order"].push_back(tr ? order_of.at(sid) : -1);
    }

    for (const auto& t : eg.trunks) {
        if (!by_id.count(t.cluster)) continue;
        std::vector<std::vector<Point>> lines;
        std::set<const Segment*> taken;
        for (int s : t.segments) {
            auto it = made.find(s);
            if (it == made.end() || !it->second || !taken.insert(it->second.get()).second) continue;   // two segments of the file in one of the fit: once
            std::vector<Point> l;
            for (const auto& f : it->second->fits()) if (f.valid()) l.push_back(f.point);
            lines.push_back(l);
        }
        std::vector<ChargePoint> all;
        for (const auto& ed : boost::make_iterator_range(boost::edges(graph))) {
            const auto& seg = graph[ed].segment;
            if (!seg || !seg->cluster() || seg->cluster()->ident() != t.cluster) continue;
            for (const auto& f : seg->fits()) if (f.valid() && f.dx > 0) all.push_back({f.point, f.dQ, f.dx});
        }
        // the sums must not depend on the order in which the graph stores its segments
        std::sort(all.begin(), all.end(), [](const ChargePoint& a, const ChargePoint& b) {
            return std::make_tuple(a.p.x(), a.p.y(), a.p.z(), a.dx, a.dQ) < std::make_tuple(b.p.x(), b.p.y(), b.p.z(), b.dx, b.dQ); });
        const int n = 10;
        const auto q = trunk_dqdx(join_segments(lines, t.start), all, 10 * units::mm, 10 * units::mm, n);
        auto& r = trunk[t.cluster];
        r.i["trunk_id"].push_back(t.id); r.i["body_id"].push_back(t.body); r.i["n_points"].push_back(t.n_points); r.i["found"].push_back(t.found ? 1 : 0);
        r.i["n_segments"].push_back(static_cast<int>(t.segments.size()));
        r.point("start", t.start, units::cm); r.point("axis", t.axis, 1);
        r.d["length"].push_back(t.length / units::cm); r.d["to_core"].push_back(t.to_core < 0 ? -1 : t.to_core / units::cm);
        for (int k = 0; k < n; ++k) r.d["dqdx_" + std::to_string(k)].push_back(q[k] < 0 ? -1 : q[k] * units::cm);
        ++nt;
    }
    for (const auto& [c, t] : body) t.put(*by_id.at(c), "shower_body");
    for (const auto& [c, t] : profile) t.put(*by_id.at(c), "shower_body_profile");
    for (const auto& [c, t] : segs) t.put(*by_id.at(c), "segment_body");
    for (const auto& [c, t] : trunk) t.put(*by_id.at(c), "shower_trunk");
    return {nb, nt};
}
