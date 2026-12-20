// pr_ml doc 92 O346: see WireCellClus/ExternalCloseMerge.h.  New file; examine_vertices_2 (NeutrinoStructureExaminer.cxx)
// is called, not changed.
#include "WireCellClus/NeutrinoPatternBase.h"   // first: it has no include guard
#include "WireCellClus/ExternalCloseMerge.h"
#include "WireCellClus/PRGraph.h"
#include "WireCellUtil/Point.h"
#include "WireCellUtil/Units.h"

#include <algorithm>
#include <set>
#include <sstream>

using namespace WireCell;
using namespace WireCell::Clus;

namespace WireCell::Clus::PR {

    namespace {
        std::uintptr_t key(const void* p) { return reinterpret_cast<std::uintptr_t>(p); }
        bool touches(const CloseMergeSnap& s, std::uintptr_t v) { return s.va == v || s.vb == v; }
        std::uintptr_t other_end(const CloseMergeSnap& s, std::uintptr_t v) { return s.va == v ? s.vb : s.va; }
    }

    CloseMergeDiff close_merge_diff(const std::vector<CloseMergeSnap>& before, const std::vector<CloseMergeSnap>& after,
                                    std::uintptr_t v1, std::uintptr_t v2)
    {
        CloseMergeDiff d;
        std::set<std::uintptr_t> B, A;
        for (const auto& s : before) B.insert(s.seg);
        for (const auto& s : after) A.insert(s.seg);
        for (const auto& s : after) if (!B.count(s.seg)) d.added.push_back(s.seg);
        d.v2_gone = std::none_of(after.begin(), after.end(), [&](const CloseMergeSnap& s) { return touches(s, v2); });
        for (const auto& s : before) {
            if (A.count(s.seg)) continue;   // still in the graph
            if (touches(s, v1) && touches(s, v2) && v1 != v2) { d.dropped.push_back(s.seg); continue; }
            std::uintptr_t x = 0;
            if (touches(s, v2)) x = other_end(s, v2);
            else if (touches(s, v1)) x = other_end(s, v1);   // an x-v1 segment replaced on its own edge (alias)
            if (x == 0 || x == v1 || x == v2) { d.lost.push_back(s.seg); continue; }
            std::vector<std::uintptr_t> c;
            for (const auto& a : after) {
                if (!B.count(a.seg) && touches(a, x) && touches(a, v1)) c.push_back(a.seg);
            }
            if (c.size() == 1) d.carried[s.seg] = c[0];
            else d.lost.push_back(s.seg);
        }
        return d;
    }

    void close_merge_carry(CloseMergeIds& st, const CloseMergeDiff& d)
    {
        auto drop = [&](std::uintptr_t s, const char* why) {
            auto it = st.ids.find(s);
            if (it == st.ids.end()) return;
            for (int id : it->second) st.gone[id] = why;
            st.ids.erase(it);
        };
        for (auto s : d.dropped) drop(s, "merged");
        for (auto s : d.lost) drop(s, "lost");
        for (const auto& [o, n] : d.carried) {
            auto it = st.ids.find(o);
            if (it == st.ids.end()) continue;
            std::vector<int> ids = it->second;
            st.ids.erase(it);
            auto& dst = st.ids[n];
            dst.insert(dst.end(), ids.begin(), ids.end());
            std::sort(dst.begin(), dst.end());
        }
    }

    std::vector<std::pair<std::uintptr_t, std::uintptr_t>> close_merge_carried_ordered(const CloseMergeDiff& d,
                                                                                       const std::function<long(std::uintptr_t)>& gi_of)
    {
        std::vector<std::pair<std::uintptr_t, std::uintptr_t>> v(d.carried.begin(), d.carried.end());
        std::stable_sort(v.begin(), v.end(), [&](const auto& x, const auto& y) {
            const long ax = gi_of(x.first), ay = gi_of(y.first);
            if (ax != ay) return ax < ay;
            return gi_of(x.second) < gi_of(y.second);
        });
        return v;
    }

    CloseMergePick close_merge_pick(Graph& graph, const Facade::Cluster& cluster)
    {
        // duplicated from examine_vertices_2's selection loop (NeutrinoStructureExaminer.cxx, pin8 45fe6bc0 :1821-1866)
        for (const auto& ed : ordered_edges(graph)) {
            SegmentPtr segment = graph[ed].segment;
            if (!segment || segment->cluster() != &cluster) continue;
            auto vertices = find_vertices(graph, segment);
            VertexPtr vtx1 = vertices.first, vtx2 = vertices.second;
            if (!vtx1 || !vtx2) continue;
            if (vtx1->flags_any(VertexFlags::kProtectedBreak) || vtx2->flags_any(VertexFlags::kProtectedBreak)) continue;
            Facade::geo_point_t p1 = vtx1->fit().valid() ? vtx1->fit().point : vtx1->wcpt().point;
            Facade::geo_point_t p2 = vtx2->fit().valid() ? vtx2->fit().point : vtx2->wcpt().point;
            const double dis = ray_length(Ray{p1, p2});
            if (dis < 0.45 * units::cm) return CloseMergePick{segment, vtx1, vtx2, dis, p1, p2};
            if (dis < 1.5 * units::cm) {
                if (!vtx1->descriptor_valid() || !vtx2->descriptor_valid()) continue;
                if (boost::degree(vtx1->get_descriptor(), graph) == 2 && boost::degree(vtx2->get_descriptor(), graph) == 2) {
                    return CloseMergePick{segment, vtx1, vtx2, dis, p1, p2};
                }
            }
        }
        return CloseMergePick{};
    }

    CloseMergeStats external_close_merge(PatternAlgorithms& pa, Graph& graph, Facade::Cluster& cluster, TrackFitting& tf,
                                         IDetectorVolumes::pointer dv, std::vector<std::pair<int, SegmentPtr>>& used,
                                         std::map<int, std::string>& gone)
    {
        CloseMergeStats S;
        std::map<std::uintptr_t, SegmentPtr> seen;   // every segment met, kept alive so no key is reused
        std::vector<VertexPtr> keepv;
        auto snap = [&](std::vector<CloseMergeSnap>& out) {
            for (const auto& ed : ordered_edges(graph)) {
                SegmentPtr seg = graph[ed].segment;
                if (!seg || seg->cluster() != &cluster) continue;
                auto vv = find_vertices(graph, seg);
                seen[key(seg.get())] = seg;
                keepv.push_back(vv.first);
                keepv.push_back(vv.second);
                out.push_back(CloseMergeSnap{key(seg.get()), key(vv.first.get()), key(vv.second.get())});
            }
        };
        auto nverts = [&]() {
            size_t n = 0;   // as examine_vertices: only this cluster's vertices
            for (const auto& vd : ordered_nodes(graph)) {
                VertexPtr v = graph[vd].vertex;
                if (v && v->cluster() == &cluster) ++n;
            }
            return n;
        };
        auto gi = [](const SegmentPtr& s) { return s ? (long) s->get_graph_index() : -1L; };
        CloseMergeIds st;
        for (const auto& [id, seg] : used) {
            if (!seg) continue;
            st.ids[key(seg.get())].push_back(id);
            seen[key(seg.get())] = seg;
        }
        auto ids_of = [&](std::uintptr_t k) {
            std::ostringstream o;
            auto it = st.ids.find(k);
            if (it == st.ids.end() || it->second.empty()) return std::string("-");
            for (size_t i = 0; i < it->second.size(); ++i) o << (i ? "/" : "") << it->second[i];
            return o.str();
        };
        const size_t cap = nverts() + 1;
        for (size_t it = 0; it < cap && nverts() > 2; ++it) {
            const CloseMergePick pick = close_merge_pick(graph, cluster);
            std::vector<CloseMergeSnap> before, after;
            snap(before);
            const bool merged = pa.examine_vertices_2(graph, cluster, tf, dv, nullptr);
            if (!merged) {
                if (pick.seg) ++S.unresolved;   // predicted a merge that did not happen
                break;
            }
            snap(after);
            ++S.merges;
            const std::uintptr_t k1 = pick.v1 ? key(pick.v1.get()) : 0, k2 = pick.v2 ? key(pick.v2.get()) : 0;
            const CloseMergeDiff d = close_merge_diff(before, after, k1, k2);
            const bool consistent = pick.seg && d.v2_gone &&
                                    std::find(d.dropped.begin(), d.dropped.end(), key(pick.seg.get())) != d.dropped.end();
            if (!consistent) ++S.unresolved;
            std::ostringstream o;
            o.setf(std::ios::fixed);
            o.precision(3);
            o << "EXTMERGE cluster " << cluster.get_cluster_id() << " merge " << S.merges
              << " v1 " << (pick.v1 ? (long) pick.v1->get_graph_index() : -1L) << " " << pick.p1.x() / units::mm << " " << pick.p1.y() / units::mm << " " << pick.p1.z() / units::mm
              << " v2 " << (pick.v2 ? (long) pick.v2->get_graph_index() : -1L) << " " << pick.p2.x() / units::mm << " " << pick.p2.y() / units::mm << " " << pick.p2.z() / units::mm
              << " dist_mm " << (pick.seg ? pick.dist / units::mm : -1.0) << " consistent " << (consistent ? 1 : 0) << " dropped";
            for (auto s : d.dropped) o << " " << gi(seen[s]) << ":" << ids_of(s);
            o << " carried";
            for (const auto& [a, b] : close_merge_carried_ordered(d, [&](std::uintptr_t k) { return gi(seen[k]); })) o << " " << gi(seen[a]) << ":" << ids_of(a) << "->" << gi(seen[b]);   // pr_ml O353: graph-index order
            o << " lost";
            for (auto s : d.lost) o << " " << gi(seen[s]) << ":" << ids_of(s);
            o << " added";
            for (auto s : d.added) o << " " << gi(seen[s]);
            S.lines.push_back(o.str());
            close_merge_carry(st, d);
            S.dropped += (int) d.dropped.size();
            S.carried += (int) d.carried.size();
            S.lost += (int) d.lost.size();
            S.added += (int) d.added.size();
        }
        std::map<int, std::uintptr_t> id2seg;
        for (const auto& [k, ids] : st.ids) for (int id : ids) id2seg[id] = k;
        std::vector<std::pair<int, SegmentPtr>> now;
        for (const auto& [id, seg] : used) {
            auto f = id2seg.find(id);
            if (f != id2seg.end()) now.emplace_back(id, seen.at(f->second));
            else gone[id] = st.gone.count(id) ? st.gone.at(id) : std::string("lost");
        }
        used.swap(now);
        return S;
    }

    // ---- pr_ml doc 92 O349 (B): the pass mode (see the header).  New functions; the sequential mode above is unchanged. ----

    std::vector<size_t> close_merge_select(const std::vector<CloseMergeSnap>& picks)
    {
        std::vector<size_t> out;
        std::set<std::uintptr_t> used;
        for (size_t i = 0; i < picks.size(); ++i) {
            const auto& p = picks[i];
            if (used.count(p.va) || used.count(p.vb)) continue;
            used.insert(p.va);
            used.insert(p.vb);
            out.push_back(i);
        }
        return out;
    }

    std::vector<CloseMergePick> close_merge_candidates(Graph& graph, const Facade::Cluster& cluster)
    {
        // close_merge_pick's loop (examine_vertices_2's selection rule), every match kept
        std::vector<CloseMergePick> out;
        for (const auto& ed : ordered_edges(graph)) {
            SegmentPtr segment = graph[ed].segment;
            if (!segment || segment->cluster() != &cluster) continue;
            auto vertices = find_vertices(graph, segment);
            VertexPtr vtx1 = vertices.first, vtx2 = vertices.second;
            if (!vtx1 || !vtx2) continue;
            if (vtx1->flags_any(VertexFlags::kProtectedBreak) || vtx2->flags_any(VertexFlags::kProtectedBreak)) continue;
            Facade::geo_point_t p1 = vtx1->fit().valid() ? vtx1->fit().point : vtx1->wcpt().point;
            Facade::geo_point_t p2 = vtx2->fit().valid() ? vtx2->fit().point : vtx2->wcpt().point;
            const double dis = ray_length(Ray{p1, p2});
            if (dis < 0.45 * units::cm) {
                out.push_back(CloseMergePick{segment, vtx1, vtx2, dis, p1, p2});
                continue;
            }
            if (dis < 1.5 * units::cm) {
                if (!vtx1->descriptor_valid() || !vtx2->descriptor_valid()) continue;
                if (boost::degree(vtx1->get_descriptor(), graph) == 2 && boost::degree(vtx2->get_descriptor(), graph) == 2) {
                    out.push_back(CloseMergePick{segment, vtx1, vtx2, dis, p1, p2});
                }
            }
        }
        return out;
    }

    void close_merge_surgery(PatternAlgorithms& pa, Graph& graph, Facade::Cluster& cluster, IDetectorVolumes::pointer dv,
                             SegmentPtr sg, VertexPtr v1, VertexPtr v2)
    {
        // duplicated from examine_vertices_2 (NeutrinoStructureExaminer.cxx, pin16 :1867-1925), main_vertex null; its
        // closing track_fitter.do_multi_tracking(...) is NOT here (the pass refits once)
        remove_segment(graph, sg);
        std::vector<SegmentPtr> v2_segments;
        if (v2->descriptor_valid()) {
            auto vd2 = v2->get_descriptor();
            for (auto edesc : sorted_out_edges(vd2, graph)) {
                SegmentPtr seg2 = graph[edesc].segment;
                if (seg2) v2_segments.push_back(seg2);
            }
        }
        for (auto old_seg : v2_segments) {
            VertexPtr v3 = find_other_vertex(graph, old_seg, v2);
            if (!v3) continue;
            auto path_points = pa.do_rough_path(cluster, v3->wcpt().point, v1->wcpt().point);
            if (path_points.size() < 2) continue;
            auto new_seg = pa.create_segment_for_cluster(cluster, dv, path_points, 0);
            if (!new_seg) continue;
            add_segment(graph, new_seg, v3, v1);
            remove_segment(graph, old_seg);
        }
        remove_vertex(graph, v2);
        std::vector<VertexPtr> isolated_vertices;
        for (const auto& vd : ordered_nodes(graph)) {
            if (boost::degree(vd, graph) == 0) {
                VertexPtr vtx = graph[vd].vertex;
                if (vtx && vtx->cluster() == &cluster) isolated_vertices.push_back(vtx);
            }
        }
        for (auto vtx : isolated_vertices) remove_vertex(graph, vtx);
    }

    CloseMergePassStats external_close_merge_passes(PatternAlgorithms& pa, Graph& graph, Facade::Cluster& cluster, TrackFitting& tf,
                                                    IDetectorVolumes::pointer dv, std::vector<std::pair<int, SegmentPtr>>& used,
                                                    std::map<int, std::string>& gone, int pass_cap)
    {
        // the bookkeeping is external_close_merge's, duplicated (fork by duplication); only the loop differs
        CloseMergePassStats R;
        CloseMergeStats& S = R.s;
        std::map<std::uintptr_t, SegmentPtr> seen;   // every segment met, kept alive so no key is reused
        std::vector<VertexPtr> keepv;
        auto snap = [&](std::vector<CloseMergeSnap>& out) {
            for (const auto& ed : ordered_edges(graph)) {
                SegmentPtr seg = graph[ed].segment;
                if (!seg || seg->cluster() != &cluster) continue;
                auto vv = find_vertices(graph, seg);
                seen[key(seg.get())] = seg;
                keepv.push_back(vv.first);
                keepv.push_back(vv.second);
                out.push_back(CloseMergeSnap{key(seg.get()), key(vv.first.get()), key(vv.second.get())});
            }
        };
        auto nverts = [&]() {
            size_t n = 0;
            for (const auto& vd : ordered_nodes(graph)) {
                VertexPtr v = graph[vd].vertex;
                if (v && v->cluster() == &cluster) ++n;
            }
            return n;
        };
        auto gi = [](const SegmentPtr& s) { return s ? (long) s->get_graph_index() : -1L; };
        CloseMergeIds st;
        for (const auto& [id, seg] : used) {
            if (!seg) continue;
            st.ids[key(seg.get())].push_back(id);
            seen[key(seg.get())] = seg;
        }
        auto ids_of = [&](std::uintptr_t k) {
            std::ostringstream o;
            auto it = st.ids.find(k);
            if (it == st.ids.end() || it->second.empty()) return std::string("-");
            for (size_t i = 0; i < it->second.size(); ++i) o << (i ? "/" : "") << it->second[i];
            return o.str();
        };
        for (int pass = 1;; ++pass) {
            if (nverts() <= 2) break;
            const auto cands = close_merge_candidates(graph, cluster);
            std::vector<CloseMergeSnap> ck;
            for (const auto& c : cands) {
                ck.push_back(CloseMergeSnap{key(c.seg.get()), key(c.v1.get()), key(c.v2.get())});
                keepv.push_back(c.v1);
                keepv.push_back(c.v2);
            }
            const auto chosen = close_merge_select(ck);
            if (chosen.empty()) break;
            if (pass > pass_cap) {
                R.cap_reached = true;
                std::ostringstream o;
                o << "EXTPASS cluster " << cluster.get_cluster_id() << " pass " << pass << " candidates " << cands.size()
                  << " chosen " << chosen.size() << " merged 0 skipped 0 vertices " << nverts() << " refit 0 cap_reached 1";
                S.lines.push_back(o.str());
                break;
            }
            int merged = 0, skipped = 0;
            const int first_merge = S.merges + 1;
            for (size_t ci : chosen) {
                const CloseMergePick& pick = cands[ci];
                if (nverts() <= 2) { ++skipped; continue; }
                auto ends = find_vertices(graph, pick.seg);   // the pair must still be this segment's ends
                if (!((ends.first == pick.v1 && ends.second == pick.v2) || (ends.first == pick.v2 && ends.second == pick.v1))) {
                    ++skipped;
                    continue;
                }
                std::vector<CloseMergeSnap> before, after;
                snap(before);
                close_merge_surgery(pa, graph, cluster, dv, pick.seg, pick.v1, pick.v2);
                snap(after);
                ++S.merges;
                ++merged;
                const std::uintptr_t k1 = key(pick.v1.get()), k2 = key(pick.v2.get());
                const CloseMergeDiff d = close_merge_diff(before, after, k1, k2);
                const bool consistent = d.v2_gone && std::find(d.dropped.begin(), d.dropped.end(), key(pick.seg.get())) != d.dropped.end();
                if (!consistent) ++S.unresolved;
                std::ostringstream o;   // external_close_merge's EXTMERGE format, unchanged
                o.setf(std::ios::fixed);
                o.precision(3);
                o << "EXTMERGE cluster " << cluster.get_cluster_id() << " merge " << S.merges
                  << " v1 " << (long) pick.v1->get_graph_index() << " " << pick.p1.x() / units::mm << " " << pick.p1.y() / units::mm << " " << pick.p1.z() / units::mm
                  << " v2 " << (long) pick.v2->get_graph_index() << " " << pick.p2.x() / units::mm << " " << pick.p2.y() / units::mm << " " << pick.p2.z() / units::mm
                  << " dist_mm " << pick.dist / units::mm << " consistent " << (consistent ? 1 : 0) << " dropped";
                for (auto s : d.dropped) o << " " << gi(seen[s]) << ":" << ids_of(s);
                o << " carried";
                for (const auto& [a, b] : close_merge_carried_ordered(d, [&](std::uintptr_t k) { return gi(seen[k]); })) o << " " << gi(seen[a]) << ":" << ids_of(a) << "->" << gi(seen[b]);   // pr_ml O353: graph-index order
                o << " lost";
                for (auto s : d.lost) o << " " << gi(seen[s]) << ":" << ids_of(s);
                o << " added";
                for (auto s : d.added) o << " " << gi(seen[s]);
                S.lines.push_back(o.str());
                close_merge_carry(st, d);
                S.dropped += (int) d.dropped.size();
                S.carried += (int) d.carried.size();
                S.lost += (int) d.lost.size();
                S.added += (int) d.added.size();
            }
            if (merged) {
                tf.do_multi_tracking(true, true, false, pa.m_fit_exclusion, false, &cluster);   // examine_vertices_2's refit call
                ++R.passes;
            }
            std::ostringstream o;
            o << "EXTPASS cluster " << cluster.get_cluster_id() << " pass " << pass << " candidates " << cands.size()
              << " chosen " << chosen.size() << " merged " << merged << " skipped " << skipped << " merges ";
            if (merged) o << first_merge << "-" << S.merges;
            else o << "-";
            o << " vertices " << nverts() << " refit " << (merged ? 1 : 0) << " cap_reached 0";
            S.lines.push_back(o.str());
            if (!merged) break;
        }
        std::map<int, std::uintptr_t> id2seg;
        for (const auto& [k, ids] : st.ids) for (int id : ids) id2seg[id] = k;
        std::vector<std::pair<int, SegmentPtr>> now;
        for (const auto& [id, seg] : used) {
            auto f = id2seg.find(id);
            if (f != id2seg.end()) now.emplace_back(id, seen.at(f->second));
            else gone[id] = st.gone.count(id) ? st.gone.at(id) : std::string("lost");
        }
        used.swap(now);
        return R;
    }

}  // namespace WireCell::Clus::PR
