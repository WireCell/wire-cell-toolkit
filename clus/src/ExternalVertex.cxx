// pr_ml doc 110: see WireCellClus/ExternalVertex.h.  New file; MyFCN, fit_vertex and TrackFitting are called, not changed.
#include "WireCellClus/NeutrinoPatternBase.h"   // first: it has no include guard
#include "WireCellClus/ExternalVertex.h"
#include "WireCellClus/MyFCN.h"
#include "WireCellClus/PRSegment.h"
#include "WireCellClus/PRTrajectoryView.h"   // sorted_out_edges
#include "WireCellClus/PRVertex.h"
#include "WireCellUtil/Units.h"

#include <algorithm>
#include <map>
#include <sstream>
#include <tuple>

using namespace WireCell;
using namespace WireCell::Clus;

bool PR::hold_vertex(VertexPtr vtx, const WireCell::Point& p, Facade::Cluster& cluster, TrackFitting& tf, IDetectorVolumes::pointer dv)
{
    if (!vtx) return false;
    const auto wpid = dv->contained_by(p);
    if (wpid.apa() == -1 || wpid.face() == -1) return false;
    const int apa = wpid.apa(), face = wpid.face();

    const auto& offsets = tf.get_wpid_offsets();
    const auto& slopes = tf.get_wpid_slopes();
    const WirePlaneId key(kAllLayers, face, apa);
    const auto io = offsets.find(key);
    const auto is = slopes.find(key);
    if (io == offsets.end() || is == slopes.end()) return false;

    // the closing block of MyFCN::UpdateInfo, duplicated (fork by duplication)
    const auto transform = tf.get_pc_transforms()->pc_transform(cluster.get_scope_transform(cluster.get_default_scope()));
    const auto raw = transform->backward(p, cluster.get_cluster_t0(), face, apa);
    auto& fit = vtx->fit();
    fit.point = p;
    fit.pu = std::get<1>(io->second) + (std::get<1>(is->second).first * raw.y() + std::get<1>(is->second).second * raw.z());
    fit.pv = std::get<2>(io->second) + (std::get<2>(is->second).first * raw.y() + std::get<2>(is->second).second * raw.z());
    fit.pw = std::get<3>(io->second) + (std::get<3>(is->second).first * raw.y() + std::get<3>(is->second).second * raw.z());
    fit.pt = std::get<0>(io->second) + std::get<0>(is->second) * raw.x();
    fit.paf = std::make_pair(apa, face);
    fit.flag_fix = true;
    return true;
}

PR::ExternalHoldStats PR::hold_external_vertices(const std::vector<std::pair<int, VertexPtr>>& held, Facade::Cluster& cluster,
                                                 TrackFitting& tf, IDetectorVolumes::pointer dv)
{
    ExternalHoldStats st;
    for (const auto& [id, vtx] : held) {
        (void) id;
        ++st.marked;
        if (!hold_vertex(vtx, vtx->wcpt().point, cluster, tf, dv)) { ++st.outside; continue; }
        vtx->set_flags(VertexFlags::kProtectedBreak);
        ++st.held;
    }
    return st;
}

std::vector<WireCell::Point> PR::join_path(const std::vector<WireCell::Point>& pts, bool front, const WireCell::Point& p, double cut)
{
    if (pts.size() < 2) return pts;
    std::vector<WireCell::Point> q(pts);
    if (!front) std::reverse(q.begin(), q.end());
    size_t i = 0;   // the first point that stays; q[0] is the old vertex and always goes
    for (i = 1; i + 1 < q.size(); ++i) {
        if ((q[i] - p).magnitude() > cut) break;
    }
    std::vector<WireCell::Point> out{p};
    out.insert(out.end(), q.begin() + i, q.end());
    if (!front) std::reverse(out.begin(), out.end());
    return out;
}

namespace {
    /// fit_vertex's charge test (NeutrinoVertexFinder.cxx, prototype NeutrinoID_improve_vertex.h:22-32), duplicated: true when the
    /// new place holds much less charge than the old one
    bool loses_charge(const PR::PatternAlgorithms& pa, Facade::Cluster& cluster, IDetectorVolumes::pointer dv,
                      const WireCell::Point& old_pos, const WireCell::Point& new_pos)
    {
        auto grouping = cluster.grouping();
        if (!grouping) return false;
        double q[2] = {0, 0};
        const WireCell::Point* p[2] = {&old_pos, &new_pos};
        for (int i = 0; i < 2; ++i) {
            const auto wpid = dv->contained_by(*p[i]);
            if (wpid.apa() != -1 && wpid.face() != -1) q[i] = grouping->get_ave_3d_charge(*p[i], wpid.apa(), wpid.face());
        }
        const double unit = pa.m_mip_dqdx_median * units::cm / 43.0;
        return (q[1] < 5.0 * unit && q[1] < 0.4 * q[0]) || (q[1] < 8.0 * unit && q[1] < 0.6 * q[0]);
    }
}

PR::ExternalFitStats PR::fit_external_vertices(PatternAlgorithms& pa, Graph& graph, Facade::Cluster& cluster, TrackFitting& tf,
                                               IDetectorVolumes::pointer dv, const std::vector<ExternalGraphStats::FitVtx>& tofit,
                                               const std::vector<std::pair<int, SegmentPtr>>& used, const ExternalFitOptions& opt)
{
    ExternalFitStats st;
    std::map<int, SegmentPtr> by_id;
    for (const auto& [id, seg] : used) by_id[id] = seg;

    struct Move { VertexPtr vtx; std::vector<SegmentPtr> legs; WireCell::Point p; double move; };
    std::vector<Move> moves;
    for (const auto& f : tofit) {   // 1: decide, on the first fit; nothing is changed
        ++st.marked;
        std::ostringstream o;
        o.setf(std::ios::fixed);
        o.precision(3);
        o << "EXTVTXFIT cluster " << cluster.get_cluster_id() << " vertex " << f.id << " legs " << f.legs.size();
        auto done = [&](int& counter, const char* why) { ++counter; o << " status " << why; st.lines.push_back(o.str()); };

        std::vector<SegmentPtr> legs;
        if (f.vtx && f.vtx->descriptor_valid()) {
            for (int id : f.legs) {
                const auto it = by_id.find(id);
                if (it == by_id.end() || !it->second || !it->second->descriptor_valid()) continue;
                const auto ends = find_vertices(graph, it->second);
                if (ends.first != f.vtx && ends.second != f.vtx) continue;
                if (std::find(legs.begin(), legs.end(), it->second) == legs.end()) legs.push_back(it->second);
            }
        }
        if (legs.size() < 2) { done(st.gone, "gone"); continue; }

        // MyFCN as PatternAlgorithms::fit_vertex sets it up; the two-leg fit is allowed because the file chose this vertex
        MyFCN fcn(f.vtx, true, 0.43 * units::cm, 1.5 * units::cm, 0.9 * units::cm, 6 * units::cm);
        for (const auto& s : legs) fcn.AddSegment(s);
        fcn.set_enforce_two_track_fit(true);
        const auto res = fcn.FitVertex();
        const WireCell::Point old_pos = f.vtx->fit().point;
        if (!res.first) { done(st.no_fit, "no_fit"); continue; }
        const double move = (res.second - old_pos).magnitude();
        o << " old_mm " << old_pos.x() / units::mm << " " << old_pos.y() / units::mm << " " << old_pos.z() / units::mm
          << " new_mm " << res.second.x() / units::mm << " " << res.second.y() / units::mm << " " << res.second.z() / units::mm
          << " move_mm " << move / units::mm;
        if (opt.max_move > 0 && move > opt.max_move) { done(st.too_far, "too_far"); continue; }
        const auto wpid = dv->contained_by(res.second);
        if (wpid.apa() == -1 || wpid.face() == -1) { done(st.outside, "outside"); continue; }
        if (loses_charge(pa, cluster, dv, old_pos, res.second)) { done(st.low_charge, "low_charge"); continue; }
        done(st.accepted, "accepted");
        moves.push_back({f.vtx, legs, res.second, move});
    }
    if (moves.empty()) return st;

    for (auto& m : moves) {   // 2: place and hold
        if (opt.mode == "refit") continue;
        if (opt.mode == "steiner") {
            if (!pa.fit_vertex(cluster, m.vtx, m.vtx, m.legs, tf, dv)) ++st.refused;
            continue;
        }
        // "keep": every segment at the vertex is joined to the new place, also one that is not a leg
        const double cut = std::max(opt.cut, 2 * m.move);
        const WireCell::Point old_end = m.vtx->wcpt().point;
        if (!hold_vertex(m.vtx, m.p, cluster, tf, dv)) { --st.accepted; ++st.outside; continue; }
        for (const auto& ed : sorted_out_edges(m.vtx->get_descriptor(), graph)) {
            SegmentPtr seg = graph[ed].segment;
            if (!seg || seg->cluster() != &cluster || seg->wcpts().size() < 2) continue;
            std::vector<WireCell::Point> pts;
            for (const auto& w : seg->wcpts()) pts.push_back(w.point);
            const bool front = (pts.front() - old_end).magnitude() < (pts.back() - old_end).magnitude();
            const auto joined = join_path(pts, front, m.p, cut);
            auto& wcpts = seg->wcpts();
            wcpts.clear();
            for (const auto& q : joined) wcpts.push_back(WCPoint{q});
            seg->clear_fit(dv);   // as MyFCN::UpdateInfo: the next do_multi_tracking starts from the new path
            ++st.segments;
        }
        m.vtx->wcpt().point = m.p;
    }
    // 3: the second fit, as improve_vertex calls it (charge loaded again, dQ/dx fitted)
    tf.do_multi_tracking(true, true, true, opt.fit_exclusion, false, &cluster);
    st.refitted = true;
    return st;
}
