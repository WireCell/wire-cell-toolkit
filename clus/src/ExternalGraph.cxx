// pr_ml doc 79 (P3): read a segment graph built outside the toolkit and build it as a PR::Graph for one cluster.
// See WireCellClus/ExternalGraph.h for the file format.  Called only from TaggerCheckNeutrino's pr_fit_only = "external"
// mode (default off), so no existing output changes.  Deterministic: vertices, segments and clumps in file order.

#include "WireCellClus/ExternalGraph.h"
#include "WireCellClus/NeutrinoPatternBase.h"
#include "WireCellClus/PRGraph.h"
#include "WireCellClus/PRSegment.h"
#include "WireCellClus/PRVertex.h"

#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/Persist.h"
#include "WireCellUtil/Units.h"
#include "WireCellUtil/String.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <set>

using namespace WireCell;
using namespace WireCell::Clus;

namespace {
    WireCell::Point point_of(const Json::Value& j, const std::string& what)
    {
        if (!j.isArray() || j.size() != 3) {
            raise<ValueError>("external graph: %s is not a 3-vector", what);
        }
        return WireCell::Point(j[0].asDouble() * units::mm, j[1].asDouble() * units::mm, j[2].asDouble() * units::mm);
    }

    std::vector<WireCell::Point> points_of(const Json::Value& j, const std::string& what)
    {
        std::vector<WireCell::Point> out;
        if (!j.isArray()) raise<ValueError>("external graph: %s has no point list", what);
        out.reserve(j.size());
        for (Json::ArrayIndex i = 0; i < j.size(); ++i) out.push_back(point_of(j[i], what));
        return out;
    }
}

PR::ExternalGraph PR::read_external_graph(const std::string& path)
{
    Json::Value top = Persist::load(path);
    if (top.get("version", 0).asInt() != 1) raise<ValueError>("external graph %s: version must be 1", path);
    if (top.get("units", "").asString() != "mm") raise<ValueError>("external graph %s: units must be \"mm\"", path);
    ExternalGraph eg;
    std::map<int, size_t> vidx;
    for (const auto& jv : top["vertices"]) {
        ExternalGraph::Vtx v;
        v.id = jv["id"].asInt();
        v.p = point_of(jv["p"], "vertex " + std::to_string(v.id));
        if (jv.isMember("hold")) {   // pr_ml doc 110
            if (!jv["hold"].isBool()) raise<ValueError>("external graph %s: \"hold\" of vertex %d must be true or false", path, v.id);
            v.hold = jv["hold"].asBool();
        }
        if (jv.isMember("fit")) {   // pr_ml doc 110
            if (!jv["fit"].isArray() || jv["fit"].size() < 2) raise<ValueError>("external graph %s: \"fit\" of vertex %d must be a list of two segment ids or more", path, v.id);
            for (const auto& jf : jv["fit"]) {
                if (!jf.isInt()) raise<ValueError>("external graph %s: \"fit\" of vertex %d holds something that is not a segment id", path, v.id);
                v.fit.push_back(jf.asInt());
            }
            if (v.hold) raise<ValueError>("external graph %s: vertex %d carries both \"hold\" and \"fit\"", path, v.id);
        }
        if (vidx.count(v.id)) raise<ValueError>("external graph %s: vertex id %d repeated", path, v.id);
        vidx[v.id] = eg.vertices.size();
        eg.vertices.push_back(v);
    }
    const double tol = 0.01 * units::mm;
    for (const auto& js : top["segments"]) {
        ExternalGraph::Seg s;
        s.id = js["id"].asInt();
        const std::string what = "segment " + std::to_string(s.id);
        if (!js["v"].isArray() || js["v"].size() != 2) raise<ValueError>("external graph %s: %s needs two vertices", path, what);
        s.v0 = js["v"][0].asInt(); s.v1 = js["v"][1].asInt();
        if (!vidx.count(s.v0) || !vidx.count(s.v1)) raise<ValueError>("external graph %s: %s names an unknown vertex", path, what);
        s.pts = points_of(js["pts"], what);
        if (s.pts.size() < 2) raise<ValueError>("external graph %s: %s has fewer than 2 points", path, what);
        if ((s.pts.front() - eg.vertices[vidx[s.v0]].p).magnitude() > tol ||
            (s.pts.back() - eg.vertices[vidx[s.v1]].p).magnitude() > tol) {
            raise<ValueError>("external graph %s: %s does not end on its vertices", path, what);
        }
        s.type = js.get("type", "").asString();
        eg.segments.push_back(s);
    }
    for (const auto& v : eg.vertices) {   // pr_ml doc 110: the legs of a "fit" vertex are different segments that end there
        for (size_t i = 0; i < v.fit.size(); ++i) {
            const bool ends_here = std::any_of(eg.segments.begin(), eg.segments.end(), [&](const ExternalGraph::Seg& s) {
                return s.id == v.fit[i] && (s.v0 == v.id || s.v1 == v.id); });
            if (!ends_here || std::count(v.fit.begin(), v.fit.end(), v.fit[i]) != 1) {
                raise<ValueError>("external graph %s: \"fit\" of vertex %d names segment %d, which does not end there or is named twice", path, v.id, v.fit[i]);
            }
        }
    }
    for (const auto& jc : top["clumps"]) {
        ExternalGraph::Clump c;
        c.id = jc["id"].asInt();
        c.pts = points_of(jc["pts"], "clump " + std::to_string(c.id));
        if (c.pts.empty()) raise<ValueError>("external graph %s: clump %d has no point", path, c.id);
        c.type = jc.get("type", "").asString();
        eg.clumps.push_back(c);
    }
    // pr_ml docs 92 (O825) and 109: read when they are there; a wrong segment number is an error, as for "fit" above
    std::set<int> sids;
    for (const auto& s : eg.segments) sids.insert(s.id);
    auto segments_of = [&](const Json::Value& j, const std::string& what) {
        std::vector<int> out;
        for (const auto& k : j["segments"]) {
            if (!k.isInt() || !sids.count(k.asInt())) raise<ValueError>("external graph %s: %s names a segment that is not in the file", path, what);
            out.push_back(k.asInt());
        }
        return out;
    };
    for (const auto& jb : top["bodies"]) {
        ExternalGraph::Body b;
        b.id = jb["id"].asInt();
        const std::string what = "body " + std::to_string(b.id);
        b.cluster = jb["cluster"].asInt(); b.trunk = jb.get("trunk", -1).asInt(); b.n_points = jb["n_points"].asInt(); b.charge_plane = jb["charge_plane"].asInt();
        b.start = point_of(jb["start"], what); b.axis = point_of(jb["axis"], what) * (1 / units::mm);
        b.length = jb["length"].asDouble() * units::mm; b.width = jb["width"].asDouble() * units::mm; b.profile_step = jb["profile_step"].asDouble() * units::mm;
        if (!jb["charge"].isArray() || jb["charge"].size() != 3) raise<ValueError>("external graph %s: %s needs a charge per plane", path, what);
        for (int k = 0; k < 3; ++k) b.charge[k] = jb["charge"][k].asDouble();
        for (const auto& q : jb["profile"]) b.profile.push_back(q.asDouble());
        b.segments = segments_of(jb, what);
        eg.bodies.push_back(b);
    }
    for (const auto& jt : top["trunks"]) {
        ExternalGraph::Trunk t;
        t.id = jt["id"].asInt();
        const std::string what = "trunk " + std::to_string(t.id);
        t.cluster = jt["cluster"].asInt(); t.body = jt.get("body", -1).asInt(); t.n_points = jt["n_points"].asInt(); t.found = jt["found"].asBool();
        t.start = point_of(jt["start"], what); t.axis = point_of(jt["axis"], what) * (1 / units::mm);
        t.length = jt["length"].asDouble() * units::mm;
        const double to = jt.get("to_core", -1).asDouble();
        t.to_core = to < 0 ? -1 : to * units::mm;
        t.segments = segments_of(jt, what);
        eg.trunks.push_back(t);
    }
    return eg;
}

namespace {
    double median(std::vector<double>& d)
    {
        std::sort(d.begin(), d.end());
        const size_t n = d.size();
        return n % 2 ? d[n / 2] : 0.5 * (d[n / 2 - 1] + d[n / 2]);
    }
    double median_distance(const Facade::Cluster& cluster, const std::vector<WireCell::Point>& pts)
    {
        std::vector<double> d;
        d.reserve(pts.size());
        for (const auto& p : pts) d.push_back((cluster.get_closest_wcpoint(p).second - p).magnitude());
        return median(d);
    }

    /// the box around a cluster's points
    struct Box {
        bool empty{true};
        double lo[3], hi[3];
        explicit Box(const Facade::Cluster* c)
        {
            const int n = c ? c->npoints() : 0;
            for (int i = 0; i < n; ++i) {
                const auto p = c->point3d(i);
                const double x[3] = {p.x(), p.y(), p.z()};
                for (int k = 0; k < 3; ++k) {
                    lo[k] = empty ? x[k] : std::min(lo[k], x[k]);
                    hi[k] = empty ? x[k] : std::max(hi[k], x[k]);
                }
                empty = false;
            }
        }
        double median_distance(const std::vector<WireCell::Point>& pts) const
        {
            std::vector<double> d;
            d.reserve(pts.size());
            for (const auto& p : pts) {
                const double x[3] = {p.x(), p.y(), p.z()};
                double s = 0;
                for (int k = 0; k < 3; ++k) {
                    const double out = std::max({lo[k] - x[k], x[k] - hi[k], 0.0});
                    s += out * out;
                }
                d.push_back(std::sqrt(s));
            }
            return median(d);
        }
    };
}

PR::ExternalGraphStats PR::build_external_graph(PatternAlgorithms& pa, Graph& graph, Facade::Cluster& cluster, TrackFitting& tf,
                                                IDetectorVolumes::pointer dv, const ExternalGraph& eg, double max_med_dist,
                                                const std::vector<const Facade::Cluster*>& others)
{
    // 0: used; 1: farther than max_med_dist; 2: another cluster is nearer
    auto verdict = [&](const std::vector<WireCell::Point>& pts, double& md) {
        md = median_distance(cluster, pts);
        if (md > max_med_dist) return 1;
        for (const auto* o : others) {
            if (!o || o == &cluster || o->npoints() == 0) continue;
            if (median_distance(*o, pts) < md) return 2;
        }
        return 0;
    };
    ExternalGraphStats st;
    std::map<int, const ExternalGraph::Vtx*> vin;
    for (const auto& v : eg.vertices) vin[v.id] = &v;
    std::map<int, VertexPtr> vmade;
    auto vertex = [&](int id) {
        auto it = vmade.find(id);
        if (it != vmade.end()) return it->second;
        VertexPtr v = make_vertex(graph);
        v->wcpt().point = vin.at(id)->p;
        v->cluster(&cluster);
        vmade[id] = v;
        if (vin.at(id)->hold) st.held.emplace_back(id, v);   // pr_ml doc 110: bookkeeping only
        if (!vin.at(id)->fit.empty()) st.tofit.push_back({id, v, vin.at(id)->fit});   // likewise
        return v;
    };
    for (const auto& s : eg.segments) {
        ++st.seg_read;
        double md = 0;
        const int v = verdict(s.pts, md);
        if (v == 1) { ++st.seg_skipped; continue; }
        if (v == 2) { ++st.seg_other_nearer; continue; }
        auto seg = pa.create_segment_for_cluster(cluster, dv, s.pts);
        if (!seg) { ++st.seg_refused; continue; }
        add_segment(graph, seg, vertex(s.v0), vertex(s.v1));
        tf.add_segment(seg);
        ++st.seg_used;
        st.seg_med_dist.push_back(md);
        st.used.emplace_back(s.id, seg);   // pr_ml doc 92 (O9): bookkeeping only
    }
    std::vector<std::vector<WireCell::Point>> clumps;
    for (const auto& c : eg.clumps) {
        ++st.clump_read;
        double md = 0;
        const int v = verdict(c.pts, md);
        if (v == 2) ++st.clump_other_nearer;
        if (v != 0) continue;
        clumps.push_back(c.pts);
        ++st.clump_used;
    }
    tf.set_charge_clumps(&cluster, std::move(clumps));
    return st;
}

// pr_ml doc 92 (O9 / O13): see ExternalGraph.h.
PR::ExternalAssignment PR::assign_external_graph(const ExternalGraph& eg, const std::vector<const Facade::Cluster*>& clusters,
                                                 double max_med_dist)
{
    // pr_ml O798: a cluster whose box already lies farther than another cluster's median distance is not measured.  The median of the
    // distances to the box is never above the median distance, so the nearest cluster, and a tie, come out as if all were measured.
    std::vector<Box> box;
    for (const auto* c : clusters) box.emplace_back(c);
    std::vector<double> low(clusters.size());
    auto nearest = [&](const std::vector<WireCell::Point>& pts, int& ib, double& mb) {
        ib = -1;
        mb = std::numeric_limits<double>::infinity();
        int first = -1;   // the most likely one, measured first
        for (size_t k = 0; k < clusters.size(); ++k) {
            if (box[k].empty) continue;
            low[k] = box[k].median_distance(pts);
            if (first < 0 || low[k] < low[first]) first = static_cast<int>(k);
        }
        const double cap = first < 0 ? mb : median_distance(*clusters[first], pts);
        for (size_t k = 0; k < clusters.size(); ++k) {
            const auto* c = clusters[k];
            if (!c) continue;
            if (k > 0 && box[k].empty) continue;
            if (!box[k].empty && low[k] > std::min(cap, mb) * (1 + 1e-9)) continue;   // the margin: for the rounding of the two distances
            const double md = static_cast<int>(k) == first ? cap : median_distance(*c, pts);
            if (ib < 0 || md < mb) { ib = static_cast<int>(k); mb = md; }   // strict: ties stay with the earlier cluster
        }
    };
    ExternalAssignment as;
    for (const auto& s : eg.segments) {
        int ib; double mb;
        nearest(s.pts, ib, mb);
        as.seg_nearest.push_back(ib);
        as.seg_md.push_back(mb);
        as.seg_cluster.push_back((ib >= 0 && mb <= max_med_dist) ? ib : -1);
    }
    for (const auto& c : eg.clumps) {
        int ib; double mb;
        nearest(c.pts, ib, mb);
        as.clump_nearest.push_back(ib);
        as.clump_md.push_back(mb);
        as.clump_cluster.push_back((ib >= 0 && mb <= max_med_dist) ? ib : -1);
    }
    return as;
}

PR::ExternalGraphStats PR::build_external_graph_assigned(PatternAlgorithms& pa, Graph& graph, Facade::Cluster& cluster, TrackFitting& tf,
                                                         IDetectorVolumes::pointer dv, const ExternalGraph& eg,
                                                         const ExternalAssignment& as, int index)
{
    ExternalGraphStats st;
    std::map<int, const ExternalGraph::Vtx*> vin;
    for (const auto& v : eg.vertices) vin[v.id] = &v;
    std::map<int, VertexPtr> vmade;
    auto vertex = [&](int id) {
        auto it = vmade.find(id);
        if (it != vmade.end()) return it->second;
        VertexPtr v = make_vertex(graph);
        v->wcpt().point = vin.at(id)->p;
        v->cluster(&cluster);
        vmade[id] = v;
        if (vin.at(id)->hold) st.held.emplace_back(id, v);   // pr_ml doc 110: bookkeeping only
        if (!vin.at(id)->fit.empty()) st.tofit.push_back({id, v, vin.at(id)->fit});   // likewise
        return v;
    };
    for (size_t i = 0; i < eg.segments.size(); ++i) {
        const auto& s = eg.segments[i];
        ++st.seg_read;
        if (as.seg_cluster[i] != index) {
            if (as.seg_nearest[i] == index) ++st.seg_skipped;
            else ++st.seg_other_nearer;
            continue;
        }
        auto seg = pa.create_segment_for_cluster(cluster, dv, s.pts);
        if (!seg) { ++st.seg_refused; continue; }
        add_segment(graph, seg, vertex(s.v0), vertex(s.v1));
        tf.add_segment(seg);
        ++st.seg_used;
        st.seg_med_dist.push_back(as.seg_md[i]);
        st.used.emplace_back(s.id, seg);
    }
    std::vector<std::vector<WireCell::Point>> clumps;
    for (size_t i = 0; i < eg.clumps.size(); ++i) {
        ++st.clump_read;
        if (as.clump_cluster[i] != index) {
            if (as.clump_nearest[i] != index) ++st.clump_other_nearer;
            continue;
        }
        clumps.push_back(eg.clumps[i].pts);
        ++st.clump_used;
    }
    tf.set_charge_clumps(&cluster, std::move(clumps));
    return st;
}
