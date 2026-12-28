#include "WireCellUtil/Exceptions.h"
#include "SteinerGrapher.h"
#include "WireCellClus/SteinerPathFilter.h"

#include "WireCellUtil/Units.h"
#include "WireCellUtil/Point.h"
#include "WireCellClus/Graphs.h"
#include "WireCellClus/DynamicPointCloud.h"
// doc pdvd/37 R1 -- the pure-geometry thinning core.
#include "WireCellClus/SteinerThinning.h"
#include "WireCellClus/SteinerBlankPlane.h"
#include "WireCellClus/SteinerBaseWeight.h"
// doc pdvd/111 round 2 -- the per-edge 2-D support count of WCT_STEINER_GRAPH_DUMP,
// and the two graph stages it rebuilds for edge provenance.
#include "WireCellClus/SteinerEdgeSupport.h"
#include "make_graphs.h"
#include "connect_graphs.h"
#include <cstdio>
#include <iomanip>
#include <iostream>
// for Grouping::get_nticks_per_slice() -- the adjacent-slice step (doc pr/29 D12)
#include "WireCellClus/Facade_Grouping.h"
#include <algorithm>
#include <set>
#include <unordered_set>
#include <map>
#include <chrono>
#include <memory>
#include <boost/graph/copy.hpp>

using namespace WireCell;
using namespace WireCell::Clus;
using namespace WireCell::Clus::Facade;

namespace {
    // doc pdvd/31: the per-phase Steiner dump gate.  getenv is read once; in
    // production the variable is unset, every dump site returns immediately and
    // no output changes.  Shared by create_steiner_tree (per-terminal positions
    // and charges) and filter_by_path_constraints (its distance operands), so
    // one env var turns the whole probe on.
    bool steiner_phase_dump_enabled()
    {
        static const bool on = (getenv("WCT_STEINER_PHASE_DUMP") != nullptr);
        return on;
    }

    // doc pdvd/111 round 2: the whole-graph Steiner dump gate, log-only.  Same
    // pattern as the gate above: read once, unset in production.
    bool steiner_graph_dump_enabled()
    {
        static const bool on = (getenv("WCT_STEINER_GRAPH_DUMP") != nullptr);
        return on;
    }

    // doc pdvd/115: the BASE graph's full edge list, log-only, on top of the
    // graph dump (both env vars must be set: the base graph has ~13 edges per
    // point, so this is kept off the doc-114 dump arms).
    bool steiner_base_dump_enabled()
    {
        static const bool on = (getenv("WCT_STEINER_BASE_DUMP") != nullptr);
        return on;
    }

    using WireCell::Clus::Graphs::Weighted::EnhancedSteinerResult;
    using SteinerGraphType = WireCell::Clus::Graphs::Weighted::graph_type;
    using SteinerVertexSet = WireCell::Clus::Graphs::Weighted::vertex_set;

    // doc pdvd/111 round 2 (WCT_STEINER_GRAPH_DUMP).  Doc 111 found the STM
    // trajectory leaves the image where the Steiner Dijkstra seed already has,
    // and the owner asked why, given that the terminals are charge-selected.
    // This prints, to stdout, what that question needs and nothing persists:
    //   STGC <ref ident> <call> <counts...>      one header per call
    //   STGR <ref ident> <x> <y> <z> <slice> <qu> <qv> <qw> <bi> <wu> <wv> <ww> <uu> <uv> <uw>
    //        every point of the RETILED cluster (never persisted anywhere else);
    //        bi..uw appended for doc pdvd/114 (blob major index, wire index and
    //        charge uncertainty per plane)
    //   STGB <ref ident> <bi> <apa> <face> <slice> <umin umax vmin vmax wmin wmax>
    //        <max_wire_type> <min_wire_type> <max_wire_interval> <min_wire_interval>
    //        every blob of the retiled cluster (doc pdvd/114)
    //   STGV <ref ident> <i> <x> <y> <z> <old> <term> <extreme> <q> <m02> <m61>
    //        every steiner_pc vertex; i is the steiner_pc index TaggerCheckSTM's
    //        do_rough_path walks; m02 / m61 are 6-bit live/dead plane masks at
    //        the vertex (bits 0-2 live U/V/W, 3-5 dead) for test_good_point
    //        radius 0.2 cm / ch_range 0 and radius 0.6 cm / ch_range 1
    //   STGE <ref ident> <s> <t> <len cm> <weight cm> <src> <base> <base w cm>
    //        <n ok3 ok2 ok1 live1 @0.2/0> <n ok3 ok2 ok1 live1 @0.6/1>
    //        every steiner_graph edge.  src: path (a Voronoi last_edge chain),
    //        connect (the edge joining two terminal regions), sbt (added by
    //        establish_same_blob_steiner_edges_steiner_graph).  base: which
    //        stage of ctpc_ref_pid made the underlying edge -- closely_same /
    //        closely_other (connect_graph_closely_pid, same or other blob),
    //        ctpc (connect_graph_ctpc_with_reference), mst
    //        (connect_graph_with_reference), found by rebuilding the first two
    //        stages here.  The sample counts come from Steiner::edge_support
    //        for edges >= 0.5 cm and are 0 below.
    // Every value is recomputed on the side (a second voronoi, a second
    // closely/ctpc build); nothing here feeds back into the graph, and with the
    // variable unset this function is never called.
    void steiner_graph_dump(const WireCell::Clus::Facade::Cluster& cluster,
                            const WireCell::Clus::Steiner::Grapher::Config& cfg,
                            const WireCell::Clus::Facade::Cluster* reference_cluster,
                            const SteinerGraphType& base_graph,
                            const SteinerVertexSet& terminals,
                            const SteinerVertexSet& extremes,
                            const EnhancedSteinerResult& res,
                            const std::set<std::pair<size_t, size_t>>& tree_pairs,
                            const WireCell::PointCloud::Dataset& original_pc,
                            const SteinerGraphType* routing_graph = nullptr,
                            double base_weight_alpha = 0.0,
                            const std::string& base_weight_scope = "tree")
    {
        using namespace WireCell;
        using namespace WireCell::Clus;
        static int s_call = 0;
        ++s_call;
        const long ident = reference_cluster ? (long) reference_cluster->ident() : -1;

        const auto& coords = cluster.get_default_scope().coords;
        const auto xa = original_pc.get(coords.at(0));
        const auto ya = original_pc.get(coords.at(1));
        const auto za = original_pc.get(coords.at(2));
        if (!xa || !ya || !za) return;
        const auto& X = xa->elements<double>();
        const auto& Y = ya->elements<double>();
        const auto& Z = za->elements<double>();

        // Base-edge provenance: rebuild the first two stages of make_graph_ctpc_pid.
        Graphs::Weighted::Graph g_close = Graphs::make_graph_closely_pid(cluster);
        Graphs::Weighted::Graph g_ctpc = g_close;
        if (reference_cluster && cfg.dv && cfg.pcts) {
            Graphs::connect_graph_ctpc_with_reference(cluster, *reference_cluster, cfg.dv, cfg.pcts, g_ctpc);
        }
        auto ncomp = [](const Graphs::Weighted::Graph& g) -> int {
            if (boost::num_vertices(g) == 0) return 0;
            std::vector<int> comp(boost::num_vertices(g));
            return boost::connected_components(g, &comp[0]);
        };

        // Voronoi regions of the same terminal set, to split tree edges into
        // "path" (same region) and "connect" (two regions).  doc pdvd/115: on
        // the priced routing graph when the knob built one, as the tree was.
        std::vector<size_t> tvec(terminals.begin(), terminals.end());
        const auto vor = Graphs::Weighted::voronoi(routing_graph ? *routing_graph : base_graph, tvec);

        // 2-D support classifier, the NeutrinoSteinerGapGraph.cxx classify_point
        // recipe (duplicated, not shared: that one is file-local) with the per-plane
        // counts kept.
        const auto* grouping = cluster.grouping();
        const Facade::Cluster* tcl = reference_cluster ? reference_cluster : &cluster;
        IPCTransform::pointer transform = cfg.pcts
            ? cfg.pcts->pc_transform(tcl->get_scope_transform(tcl->get_default_scope())) : nullptr;
        const double t0 = tcl->get_cluster_t0();
        const bool can_classify = grouping && cfg.dv && transform;
        auto make_classify = [&](double radius, int ch_range) {
            return [&, radius, ch_range](const Point& p, int planes[6]) -> bool {
                if (!can_classify) return false;
                auto wpid = cfg.dv->contained_by(p);
                if (wpid.face() == -1 || wpid.apa() == -1) return false;
                auto p_raw = transform->backward(p, t0, wpid.face(), wpid.apa());
                int np[6];
                grouping->test_good_point(p_raw, wpid.apa(), wpid.face(), np, radius, ch_range);
                for (int k = 0; k < 6; ++k) planes[k] = np[k];
                return true;
            };
        };
        auto cls02 = make_classify(0.2 * units::cm, 0);
        auto cls61 = make_classify(0.6 * units::cm, 1);
        auto mask_of = [](auto& cls, const Point& p) -> int {
            int planes[6] = {0, 0, 0, 0, 0, 0};
            if (!cls(p, planes)) return -1;
            int m = 0;
            for (int k = 0; k < 6; ++k) if (planes[k] > 0) m |= (1 << k);
            return m;
        };

        const size_t nsv = boost::num_vertices(res.graph);
        size_t nterm = 0, next = 0;
        for (size_t i = 0; i < nsv; ++i) {
            const auto it = res.new_to_old_index.find(i);
            if (it == res.new_to_old_index.end()) continue;
            if (terminals.count(it->second)) ++nterm;
            if (extremes.count(it->second)) ++next;
        }
        std::cout << "STGC " << ident << " " << s_call
                  << " nret=" << cluster.npoints()
                  << " nbase_v=" << boost::num_vertices(base_graph)
                  << " nbase_e=" << boost::num_edges(base_graph)
                  << " ncomp_closely=" << ncomp(g_close)
                  << " ncomp_ctpc=" << ncomp(g_ctpc)
                  << " ncomp_base=" << ncomp(base_graph)
                  << " nterm=" << nterm << " nextreme=" << next
                  << " nsv=" << nsv << " nse=" << boost::num_edges(res.graph)
                  << " classify=" << (int) can_classify << std::endl;

        char buf[512];
        const int npts = cluster.npoints();
        // doc pdvd/114: seven fields appended LAST to STGR, so every doc-111/112/113
        // parser keeps matching its prefix -- the point's blob (the sv3d major
        // index, the key find_steiner_terminals groups by), its wire index per
        // plane, and its charge uncertainty per plane (1e12 = the retiler's
        // dead/forced sentinel).  Together with the STGB line below they let the
        // per-blob Phase-1 peak search be replayed offline under other scores.
        const auto& sv_r = cluster.sv3d();
        const auto& majs_r = sv_r.kd().major_indices();
        for (int i = 0; i < npts; ++i) {
            const auto* blob = cluster.blob_with_point(i);
            std::snprintf(buf, sizeof(buf), "STGR %ld %.2f %.2f %.2f %d %.0f %.0f %.0f %ld %d %d %d %.3g %.3g %.3g", ident,
                          X[i] / units::cm, Y[i] / units::cm, Z[i] / units::cm,
                          blob ? (int) blob->slice_index_min() : -1,
                          cluster.charge_value(i, 0), cluster.charge_value(i, 1), cluster.charge_value(i, 2),
                          (size_t) i < majs_r.size() ? (long) majs_r[i] : -1L,
                          cluster.wire_index(i, 0), cluster.wire_index(i, 1), cluster.wire_index(i, 2),
                          cluster.charge_uncertainty(i, 0), cluster.charge_uncertainty(i, 1),
                          cluster.charge_uncertainty(i, 2));
            std::cout << buf << "\n";
        }
        // doc pdvd/114: one STGB line per blob of the retiled cluster -- its major
        // index (joins STGR's bi), apa, face, slice, the three wire ranges
        // (half-open [min, max)), and the max/min wire type + interval that
        // connect_graph_closely_pid uses for the in-blob edges.
        {
            const auto& children = cluster.children();
            for (size_t bi = 0; bi < children.size(); ++bi) {
                const auto* b = children[bi];
                if (!b) continue;
                std::snprintf(buf, sizeof(buf), "STGB %ld %zu %d %d %d %d %d %d %d %d %d %d %d %d %d", ident, bi,
                              b->wpid().apa(), b->wpid().face(), (int) b->slice_index_min(),
                              (int) b->u_wire_index_min(), (int) b->u_wire_index_max(),
                              (int) b->v_wire_index_min(), (int) b->v_wire_index_max(),
                              (int) b->w_wire_index_min(), (int) b->w_wire_index_max(),
                              (int) b->get_max_wire_type(), (int) b->get_min_wire_type(),
                              (int) b->get_max_wire_interval(), (int) b->get_min_wire_interval());
                std::cout << buf << "\n";
            }
        }

        for (size_t i = 0; i < nsv; ++i) {
            const auto it = res.new_to_old_index.find(i);
            if (it == res.new_to_old_index.end()) continue;
            const size_t old = it->second;
            const Point p(X[old], Y[old], Z[old]);
            const auto qit = res.vertex_charges.find(old);
            // coordinates in the default ostream format, as stm_path_dump prints them
            std::cout << "STGV " << ident << " " << i << " " << X[old] / units::cm << " " << Y[old] / units::cm
                      << " " << Z[old] / units::cm << " " << old << " " << (int) terminals.count(old) << " "
                      << (int) extremes.count(old) << " "
                      << (qit != res.vertex_charges.end() ? qit->second : -1.0) << " "
                      << mask_of(cls02, p) << " " << mask_of(cls61, p) << "\n";
        }

        const auto& sv = cluster.sv3d();
        const auto& majs = sv.kd().major_indices();
        const auto base_w = boost::get(boost::edge_weight, base_graph);
        const auto res_w = boost::get(boost::edge_weight, res.graph);
        for (auto [ei, ee] = boost::edges(res.graph); ei != ee; ++ei) {
            size_t s = boost::source(*ei, res.graph), t = boost::target(*ei, res.graph);
            const auto is = res.new_to_old_index.find(s), it = res.new_to_old_index.find(t);
            if (is == res.new_to_old_index.end() || it == res.new_to_old_index.end()) continue;
            const size_t os = is->second, ot = it->second;
            const Point a(X[os], Y[os], Z[os]), b(X[ot], Y[ot], Z[ot]);
            const double len = (b - a).magnitude();
            const auto key = std::make_pair(std::min(s, t), std::max(s, t));
            const char* src = "sbt";
            if (tree_pairs.count(key)) {
                src = (vor.terminal[os] == vor.terminal[ot]) ? "path" : "connect";
            }
            const char* base = "none";
            double bw = -1;
            const auto be = boost::edge(os, ot, base_graph);
            if (be.second) {
                bw = boost::get(base_w, be.first);
                if (boost::edge(os, ot, g_close).second) {
                    const bool same = os < majs.size() && ot < majs.size() && majs[os] == majs[ot];
                    base = same ? "closely_same" : "closely_other";
                }
                else if (boost::edge(os, ot, g_ctpc).second) {
                    base = "ctpc";
                }
                else {
                    base = "mst";
                }
            }
            Steiner::EdgeSupport s02, s61;
            if (len >= 0.5 * units::cm) {
                s02 = Steiner::edge_support(a, b, 0.3 * units::cm, cls02);
                s61 = Steiner::edge_support(a, b, 0.3 * units::cm, cls61);
            }
            std::snprintf(buf, sizeof(buf),
                          "STGE %ld %zu %zu %.4f %.17g %s %s %.17g %d %d %d %d %d %d %d %d %d %d",
                          ident, s, t, len / units::cm, boost::get(res_w, *ei) / units::cm, src, base,
                          bw > 0 ? bw / units::cm : -1.0,
                          s02.n, s02.ok3, s02.ok2, s02.ok1, s02.live1,
                          s61.n, s61.ok3, s61.ok2, s61.ok1, s61.live1);
            std::cout << buf << "\n";
        }
        // doc pdvd/115: the knob's setting for this call (STGW), and under
        // WCT_STEINER_BASE_DUMP the whole BASE graph (STGA: one line per base
        // edge, point indices, geometric weight, provenance as in STGE), so
        // the Voronoi / bridge / back-walk construction can be replayed offline
        // under other pricings.  Prefixes chosen not to collide with the
        // doc-111..114 parsers' 4-character keys (STGB is the blob line).
        std::snprintf(buf, sizeof(buf), "STGW %ld %.6g %s %d", ident, base_weight_alpha, base_weight_scope.c_str(),
                      routing_graph ? 1 : 0);
        std::cout << buf << "\n";
        if (steiner_base_dump_enabled()) {
            for (auto [ei, ee] = boost::edges(base_graph); ei != ee; ++ei) {
                const size_t a = boost::source(*ei, base_graph), b = boost::target(*ei, base_graph);
                const char* base = "mst";
                if (boost::edge(a, b, g_close).second) {
                    const bool same = a < majs.size() && b < majs.size() && majs[a] == majs[b];
                    base = same ? "closely_same" : "closely_other";
                }
                else if (boost::edge(a, b, g_ctpc).second) {
                    base = "ctpc";
                }
                std::snprintf(buf, sizeof(buf), "STGA %ld %zu %zu %.17g %s", ident, a, b,
                              boost::get(base_w, *ei) / units::cm, base);
                std::cout << buf << "\n";
            }
        }
        std::cout << std::flush;
    }
}

void Steiner::Grapher::create_steiner_tree(
    const Facade::Cluster* reference_cluster, // may not be the same as m_cluster
    const std::vector<size_t>& path_point_indices, // of m_cluster
    const std::string& graph_name,
    const std::string& steiner_graph_name,
    bool disable_dead_mix_cell,
    const std::string& steiner_pc_name)
{
    // edge_charge_forward_dead_mix is echoed so a log alone identifies which
    // arm produced an edge-weight set (doc pr/29 D2).
    SPDLOG_LOGGER_TRACE(log, "create_steiner_tree: starting with reference_cluster={}, path_size={}"
               " (disable_dead_mix_cell={} forward={})",
               (reference_cluster ? "provided" : "null"), path_point_indices.size(),
               disable_dead_mix_cell, m_config.edge_charge_forward_dead_mix);

    // doc pdvd/31: env-gated per-phase terminal DUMP, log-only.  The existing
    // TRACE lines give per-phase COUNTS, which showed the phase-2/3 filters
    // remove only ~4% -- so the question became WHERE the surviving terminals
    // are, which a count cannot answer.  Default OFF: getenv is null in
    // production, the lambda returns immediately, and no output changes.
    const bool s_phase_dump = steiner_phase_dump_enabled();
    // doc pdvd/31 round 4: the three per-plane charges are appended LAST on
    // purpose -- steiner_phase_census.py matches this line with re.search on a
    // prefix pattern, so older parsers keep working.  They are the quantity
    // Phase 1's candidacy gate actually reads (calc_charge_wcp -> ncharge>1),
    // and they are NOT recoverable offline: the Steiner stage runs on a RETILED
    // cluster whose point cloud is never persisted.
    //
    // doc pdhd/steiner-wrapped-planes: ten more fields, again appended LAST so
    // every existing parser keeps matching its prefix -- the point's wire index
    // per plane (wu wv ww), its charge uncertainty per plane (uu uv uw; 1e12 is
    // the retiler's dead/forced sentinel, calc_charge_wcp's dead_threshold is
    // 1e10), its blob's slice index (ts), and the largest ctpc charge on a wire
    // within +-kNeighbourWires of the point's wire in the SAME slice, face and
    // plane, the point's own wire excluded (nu nv nw).  The ctpc 2-D clouds
    // are what the retiler built its activity from (improvecluster_1.cxx
    // get_activity_improved, Grouping::get_overlap_good_ch_charge), so "the
    // neighbour wire had charge" is read from the retiler's own source.  One
    // window query per (apa, face, plane) per call, then map lookups.  All of
    // it lives under the env gate: in production nothing here executes.
    constexpr int kNeighbourWires = 2;
    struct NeighbourMaps {
        std::map<std::pair<int, int>, std::pair<double, double>> plane[3];
    };
    std::map<std::pair<int, int>, NeighbourMaps> neighbour_maps;   // (apa, face)
    if (s_phase_dump) {
        const auto* grouping = m_cluster.grouping();
        for (const auto& wpid : m_cluster.wpids_blob_set()) {
            const auto key = std::make_pair(wpid.apa(), wpid.face());
            if (!grouping || neighbour_maps.count(key)) continue;
            const auto lo = m_cluster.get_uvwt_min(key.first, key.second);
            const auto hi = m_cluster.get_uvwt_max(key.first, key.second);
            if (std::get<3>(lo) < 0) continue;
            const int wlo[3] = {std::get<0>(lo), std::get<1>(lo), std::get<2>(lo)};
            const int whi[3] = {std::get<0>(hi), std::get<1>(hi), std::get<2>(hi)};
            auto& nm = neighbour_maps[key];
            for (int plane = 0; plane < 3; ++plane) {
                nm.plane[plane] = grouping->get_overlap_good_ch_charge(
                    std::get<3>(lo), std::get<3>(hi) + 1,
                    wlo[plane] - kNeighbourWires, whi[plane] + 1 + kNeighbourWires,
                    key.first, key.second, plane);
            }
        }
    }
    auto neighbour_max = [&](size_t idx, int plane, int wind, int ts, const std::pair<int, int>& key) {
        double best = 0.0;
        (void) idx;
        auto it = neighbour_maps.find(key);
        if (it == neighbour_maps.end()) return best;
        const auto& m = it->second.plane[plane];
        for (int dw = -kNeighbourWires; dw <= kNeighbourWires; ++dw) {
            if (dw == 0) continue;
            auto jt = m.find(std::make_pair(ts, wind + dw));
            if (jt != m.end() && jt->second.first > best) best = jt->second.first;
        }
        return best;
    };
    auto dump_point = [&](const char* phase, size_t nterm, size_t idx) {
        const auto p = m_cluster.point3d(idx);
        const auto* blob = m_cluster.blob_with_point(idx);
        const int ts = blob ? blob->slice_index_min() : -1;
        const auto key = blob ? std::make_pair(blob->wpid().apa(), blob->wpid().face())
                              : std::make_pair(-1, -1);
        const int wind[3] = {m_cluster.wire_index(idx, 0), m_cluster.wire_index(idx, 1),
                             m_cluster.wire_index(idx, 2)};
        SPDLOG_LOGGER_DEBUG(log,
            "steiner_phase_pt: npts={} nterm={} phase={} x={:.2f} y={:.2f} z={:.2f}"
            " cu={:.1f} cv={:.1f} cw={:.1f}"
            " wu={} wv={} ww={} uu={:.3g} uv={:.3g} uw={:.3g} ts={} nu={:.1f} nv={:.1f} nw={:.1f}",
            m_cluster.npoints(), nterm, phase,
            p.x() / units::cm, p.y() / units::cm, p.z() / units::cm,
            m_cluster.charge_value(idx, 0),
            m_cluster.charge_value(idx, 1),
            m_cluster.charge_value(idx, 2),
            wind[0], wind[1], wind[2],
            m_cluster.charge_uncertainty(idx, 0),
            m_cluster.charge_uncertainty(idx, 1),
            m_cluster.charge_uncertainty(idx, 2),
            ts,
            neighbour_max(idx, 0, wind[0], ts, key),
            neighbour_max(idx, 1, wind[1], ts, key),
            neighbour_max(idx, 2, wind[2], ts, key));
    };
    auto dump_terminals = [&](const char* phase, const vertex_set& terms) {
        if (!s_phase_dump) return;
        for (const auto idx : terms) {
            dump_point(phase, terms.size(), idx);
        }
    };

    // Same gate: dump the cluster's OWN points once per call, for big clusters
    // only (bounds the log).  Needed because the steiner stage runs on a
    // RETILED cluster whose point cloud is not the input pctree's, so "are
    // there points there at all" cannot be answered from the dump alone.
    if (s_phase_dump && m_cluster.npoints() > 1000) {
        const int npts = m_cluster.npoints();
        for (int i = 0; i < npts; ++i) {
            dump_point("P0_cluster", 0, i);
        }
    }

    // Phase 1: Find initial steiner terminals
    vertex_set steiner_terminals = find_steiner_terminals(graph_name, disable_dead_mix_cell);
    SPDLOG_LOGGER_TRACE(log, "create_steiner_tree: found {} initial steiner terminals", steiner_terminals.size());
    dump_terminals("P1_find", steiner_terminals);
    // pr_ml doc 36 sec 2.2: with neither set (the default) nothing below runs and the rule's path is untouched.
    terminal_dump_cluster();
    terminal_dump_phase("P1", steiner_terminals);
    if (m_terminal_inject) {
        vertex_set injected;
        for (const auto& [idx, score] : m_terminal_inject->score) {
            (void) score;
            if (idx >= (size_t) m_cluster.npoints()) {
                raise<ValueError>("create_steiner_tree: injected terminal %d of cluster %d, which has %d points",
                                  idx, m_terminal_key, m_cluster.npoints());
            }
            injected.insert(idx);
        }
        steiner_terminals.swap(injected);
        terminal_dump_phase("P1i", steiner_terminals);
    }

    // std::cout << "Test1: " << steiner_terminals.size() << std::endl;

    if (steiner_terminals.size() < 2) {
        SPDLOG_LOGGER_WARN(log, "create_steiner_tree: only {} steiner terminal(s) found (need >=2), returning empty graph",
                           steiner_terminals.size());
        return;
    }

    // Phase 2: Apply reference cluster spatial filtering
    if (reference_cluster) {
        vertex_set original_size = steiner_terminals;
        steiner_terminals = filter_by_reference_cluster(steiner_terminals, reference_cluster);
        // wire_tol / adjacent_slice are echoed so a log alone identifies which
        // arm produced a terminal count (doc pr/29 D1, D12).
        SPDLOG_LOGGER_TRACE(log, "create_steiner_tree: reference cluster filtering: {} -> {} terminals"
                   " (wire_tol={} adjacent_slice={})",
                   original_size.size(), steiner_terminals.size(),
                   m_config.terminal_wire_tol, m_config.terminal_adjacent_slice);
        dump_terminals("P2_refcluster", steiner_terminals);
        terminal_dump_phase("P2", steiner_terminals);
    }

    // std::cout << "Test2: " << steiner_terminals.size() << std::endl;


    // Phase 3: Apply path-based filtering if path is provided
    if (!path_point_indices.empty() && !m_config.path_filter_skip) {
        vertex_set pre_path_size = steiner_terminals;
        steiner_terminals = filter_by_path_constraints(steiner_terminals, path_point_indices);
        SPDLOG_LOGGER_TRACE(log, "create_steiner_tree: path filtering: {} -> {} terminals",
                   pre_path_size.size(), steiner_terminals.size());
        dump_terminals("P3_path", steiner_terminals);
    }
    terminal_dump_phase("P3", steiner_terminals);

    // std::cout << "Test3: " << steiner_terminals.size() << std::endl;


    // Phase 3b: cross-blob minimum-separation thinning (doc pdvd/37 R1).
    // OFF by default (terminal_min_separation 0) => bit-for-bit the historical
    // path, and the whole phase is skipped rather than run as a no-op.
    //
    // Placed AFTER phase 3 and BEFORE phase 4 on purpose.  After the two
    // filters, because thinning what they are about to discard would let a
    // doomed terminal suppress a surviving one.  Before phase 4, because that
    // insert of get_extreme_points_for_reference is unconditional: a cluster's
    // extreme points are what pin the ends of the tree, and they must not be
    // suppressible by anything.  Moving this below phase 4 would break that.
    if (m_config.terminal_min_separation > 0.0) {
        const size_t pre_thin = steiner_terminals.size();
        steiner_terminals = thin_terminals_by_separation(steiner_terminals, disable_dead_mix_cell);
        // DEBUG, not TRACE: TRACE is compiled out of this build, and the ON arm
        // has to be verifiable from the production log alone.
        SPDLOG_LOGGER_DEBUG(log, "steiner_thin: nterm_in={} nterm_out={} min_sep_cm={:.3f}",
                            pre_thin, steiner_terminals.size(),
                            m_config.terminal_min_separation / units::cm);
        dump_terminals("P3b_thin", steiner_terminals);
    }
    terminal_dump_phase("P3b", steiner_terminals);
    // pr_ml doc 36 sec 2.2: the count is matched last, on the set the router gets before the extreme points of Phase 4.
    if (m_terminal_inject) {
        steiner_terminals = keep_best_terminals(steiner_terminals, *m_terminal_inject);
        terminal_dump_phase("P3n", steiner_terminals);
    }

    // Phase 4: Add extreme points
    vertex_set extreme_points = get_extreme_points_for_reference(reference_cluster);
    steiner_terminals.insert(extreme_points.begin(), extreme_points.end());
    terminal_dump_phase("P4", steiner_terminals);
    SPDLOG_LOGGER_TRACE(log, "create_steiner_tree: added {} extreme points, total terminals: {}",
               extreme_points.size(), steiner_terminals.size());

    // std::cout << "Test4: " << steiner_terminals.size() << std::endl;


    if (steiner_terminals.size() < 2) {
        SPDLOG_LOGGER_WARN(log, "create_steiner_tree: only {} terminal(s) remain after filtering (need >=2), returning empty graph",
                           steiner_terminals.size());
        return;
    }

    const auto& base_graph = get_graph(graph_name);

   const auto& original_pc = get_point_cloud("default"); // default pc ...
    
    // Configure charge weighting to match prototype values
    Graphs::Weighted::ChargeWeightingConfig charge_config;
    charge_config.Q0 = 10000.0;           // From prototype
    charge_config.factor1 = 0.8;          // From prototype  
    charge_config.factor2 = 0.4;          // From prototype
    charge_config.enable_weighting = true; // Enable charge weighting
    
    // doc pr/29 D2.  The prototype weights steiner edges with charges computed
    // under the SAME disable_dead_mix_cell this function was called with; the
    // toolkit historically dropped the argument here and inherited
    // create_enhanced_steiner_graph's `= true` default.  Honouring the caller
    // is a behaviour change on every point whose dead-plane and zero-charge
    // predicates disagree, so it is opt-in and OFF reproduces the old call.
    const bool edge_dead_mix =
        m_config.edge_charge_forward_dead_mix ? disable_dead_mix_cell : true;

    // doc pdvd/115: charge-aware pricing of the base graph BEFORE the Voronoi
    // step (WireCellClus/SteinerBaseWeight.h).  alpha 0 (the default) builds
    // nothing and the historical call below is made bit for bit.  A typo in
    // the scope is refused (configure already did; this is the belt).
    Steiner::BaseWeightScope bw_scope = Steiner::BaseWeightScope::tree;
    if (!Steiner::parse_base_weight_scope(m_config.base_weight_scope, bw_scope)) {
        raise<ValueError>("create_steiner_tree: unknown base_weight_scope '%s' (tree | tree+path)",
                          m_config.base_weight_scope.c_str());
    }
    const double bw_alpha = m_config.base_weight_blank_alpha;
    std::unique_ptr<Graphs::Weighted::graph_type> routing;
    if (bw_alpha > 0) {
        const size_t nbv = boost::num_vertices(base_graph);
        const size_t npts = (size_t) m_cluster.npoints();
        std::vector<signed char> nz(nbv, 0);
        for (size_t i = 0; i < nbv && i < npts; ++i) {
            int n = 0;
            for (int p = 0; p < 3; ++p) {
                if (m_cluster.charge_value(i, p) == 0) ++n;
            }
            nz[i] = (signed char) n;
        }
        routing = std::make_unique<Graphs::Weighted::graph_type>(
            Steiner::reweight_base_graph(base_graph, [&nz](size_t v) { return (int) nz[v]; }, bw_alpha));
        SPDLOG_LOGGER_DEBUG(log, "create_steiner_tree: base graph priced with base_weight_blank_alpha={} scope={} "
                            "({} vertices, {} edges)", bw_alpha, m_config.base_weight_scope, nbv,
                            boost::num_edges(*routing));
    }

    // Use the enhanced approach with cluster reference for charge calculation
    auto steiner_result = Graphs::Weighted::create_enhanced_steiner_graph(
        base_graph, steiner_terminals, original_pc, m_cluster, charge_config,
        edge_dead_mix, routing.get(), bw_scope == Steiner::BaseWeightScope::tree_path);

    // std::cout << "Test5: " <<  " Graph vertices: " << boost::num_vertices(steiner_result.graph) << ", edges: " << boost::num_edges(steiner_result.graph) << std::endl;

    // doc pdvd/111 round 2: the tree edges before the same-blob terminal edges
    // are added, so the dump can tell them apart.  Env-gated, log-only.
    const bool s_graph_dump = steiner_graph_dump_enabled();
    std::set<std::pair<size_t, size_t>> dump_tree_pairs;
    if (s_graph_dump) {
        for (auto [ei, ee] = boost::edges(steiner_result.graph); ei != ee; ++ei) {
            size_t a = boost::source(*ei, steiner_result.graph), b = boost::target(*ei, steiner_result.graph);
            dump_tree_pairs.insert(std::make_pair(std::min(a, b), std::max(a, b)));
        }
    }

    // just run this once the steiner graph is created
    Graphs::Weighted::establish_same_blob_steiner_edges_steiner_graph(steiner_result, m_cluster);

    if (s_graph_dump) {
        steiner_graph_dump(m_cluster, m_config, reference_cluster, base_graph, steiner_terminals,
                           extreme_points, steiner_result, dump_tree_pairs, original_pc,
                           routing.get(), bw_alpha, m_config.base_weight_scope);
    }

    // std::cout << "Test5: " <<  " Graph vertices: " << boost::num_vertices(steiner_result.graph) << ", edges: " << boost::num_edges(steiner_result.graph) << std::endl;

    // Phase 6: Store results for later access
    m_flag_steiner_terminal = steiner_result.flag_steiner_terminal;
    m_old_to_new_index = steiner_result.old_to_new_index;
    m_new_to_old_index = steiner_result.new_to_old_index;
    
    // Store the subset point cloud
    if (!steiner_pc_name.empty()) {
        put_point_cloud(std::move(steiner_result.point_cloud), steiner_pc_name);
        SPDLOG_LOGGER_TRACE(log, "create_steiner_tree: created steiner subset point cloud '{}'", steiner_pc_name);
    }

    // can I do this to store the graph ???
    // the graph is moved: steiner_result.graph is empty afterwards
    [[maybe_unused]] const auto& stored = m_cluster.give_graph(steiner_graph_name, std::move(steiner_result.graph));

    
    SPDLOG_LOGGER_TRACE(log, "create_steiner_tree: created reduced steiner graph with {} vertices (was {}), {} edges",
               boost::num_vertices(stored), boost::num_vertices(base_graph),
               boost::num_edges(stored));

    // return steiner_result.graph;

}

// ========================================
// Helper Method Implementations
// ========================================

Steiner::Grapher::vertex_set Steiner::Grapher::filter_by_reference_cluster(
    const vertex_set& terminals,
    const Facade::Cluster* reference_cluster) const
{
    if (!reference_cluster) {
        return terminals;
    }

    vertex_set filtered_terminals;
    
    // Get reference cluster's time-blob mapping
    const auto& ref_time_blob_map = reference_cluster->time_blob_map(); // this one has the time blob map ...
    
    if (ref_time_blob_map.empty()) {
        SPDLOG_LOGGER_TRACE(log, "filter_by_reference_cluster: reference cluster has empty time_blob_map");
        return terminals;
    }

    // doc pr/29 D1 + D12.  Both knobs default to the historical behaviour --
    // wire_tol 0, and a slice step of 1 that (the map being tick-keyed) never
    // resolves.  Neither is derived here unless asked for, so with the default
    // Config this loop is bit-for-bit what it was.
    const int wire_tol = m_config.terminal_wire_tol;

    // Ticks-per-slice is per (apa, face), so it is resolved per terminal rather
    // than once -- but through a small memo, since the accessor returns the
    // whole map by value and this runs once per terminal.
    std::map<std::pair<int,int>, int> stride_memo;

    // Filter terminals based on spatial relationship with reference cluster
    for (auto terminal_idx : terminals) {
        //std::cout << "Test: " << terminal_idx << " " << ref_time_blob_map.size() << std::endl;
        int slice_stride = 1;
        if (m_config.terminal_adjacent_slice) {
            // The point belongs to m_cluster (retiled); the map belongs to the
            // reference cluster.  Both are blobs of the same detector, so the
            // tick span for a given (apa, face) is the same -- and the key we
            // step is one of the reference map's own keys.
            const auto* blob = m_cluster.blob_with_point(terminal_idx);
            if (blob) {
                const auto wpid = blob->wpid();
                const auto key = std::make_pair(wpid.apa(), wpid.face());
                auto memo_it = stride_memo.find(key);
                if (memo_it == stride_memo.end()) {
                    memo_it = stride_memo.emplace(
                        key, nticks_per_slice_or_1(key.first, key.second)).first;
                }
                slice_stride = memo_it->second;
            }
        }
        if (is_point_spatially_related_to_reference(terminal_idx, ref_time_blob_map,
                                                    wire_tol, slice_stride)) {
            filtered_terminals.insert(terminal_idx);
        }
    }

    return filtered_terminals;
}

int Steiner::Grapher::nticks_per_slice_or_1(int apa, int face) const
{
    const auto* grouping = m_cluster.grouping();
    if (!grouping) return 1;
    const auto nticks = grouping->get_nticks_per_slice();
    auto apa_it = nticks.find(apa);
    if (apa_it == nticks.end()) {
        SPDLOG_LOGGER_WARN(log, "nticks_per_slice_or_1: apa {} unknown to the grouping,"
                                " adjacent-slice step falls back to 1 (never matches)", apa);
        return 1;
    }
    auto face_it = apa_it->second.find(face);
    if (face_it == apa_it->second.end()) {
        SPDLOG_LOGGER_WARN(log, "nticks_per_slice_or_1: apa {} face {} unknown to the grouping,"
                                " adjacent-slice step falls back to 1 (never matches)", apa, face);
        return 1;
    }
    // A degenerate 0 or negative span would make the +-offset loop test the
    // point's own slice twice; 1 is the historical no-op.
    return face_it->second > 0 ? face_it->second : 1;
}

// pr_ml doc 36 sec 2.2: every point of the retiled cluster, which is not persisted, at full precision.
void Steiner::Grapher::terminal_dump_cluster() const
{
    if (!m_terminal_dump) return;
    auto& os = *m_terminal_dump;
    os << std::setprecision(17);
    const int npts = m_cluster.npoints();
    for (int i = 0; i < npts; ++i) {
        const auto p = m_cluster.point3d(i);
        const auto wpid = m_cluster.wire_plane_id(i);
        const auto* blob = m_cluster.blob_with_point(i);
        os << "P " << m_terminal_key << ' ' << i << ' ' << p.x() << ' ' << p.y() << ' ' << p.z() << ' '
           << wpid.apa() << ' ' << wpid.face() << ' ' << (blob ? blob->slice_index_min() : -1);
        for (int plane = 0; plane < 3; ++plane) os << ' ' << m_cluster.charge_value(i, plane);
        os << '\n';
    }
}

void Steiner::Grapher::terminal_dump_phase(const char* phase, const vertex_set& terminals) const
{
    if (!m_terminal_dump) return;
    for (const auto idx : terminals) {
        *m_terminal_dump << "T " << m_terminal_key << ' ' << phase << ' ' << idx << '\n';
    }
}

Steiner::Grapher::vertex_set Steiner::Grapher::filter_by_path_constraints(
    const vertex_set& terminals,
    const std::vector<size_t>& path_point_indices) const
{
    if (path_point_indices.empty()) {
        return terminals;
    }

    const auto wpids_set = m_cluster.wpids_blob_set();
    std::vector<WireCell::WirePlaneId> wpids(wpids_set.begin(), wpids_set.end());

    std::map<WirePlaneId , std::tuple<geo_point_t, double, double, double>> wpid_params;

    // Access the detector volumes from the config
    IDetectorVolumes::pointer dv = m_config.dv;

    
    for (const auto& wpid : wpids) {
        int apa = wpid.apa();
        int face = wpid.face();

        // Create wpids for all three planes with this APA and face
        WirePlaneId wpid_u(kUlayer, face, apa);
        WirePlaneId wpid_v(kVlayer, face, apa);
        WirePlaneId wpid_w(kWlayer, face, apa);
     
        // Get drift direction based on face orientation
        int face_dirx = dv->face_dirx(wpid_u);
        geo_point_t drift_dir(face_dirx, 0, 0);
        
        // Get wire directions for all planes
        Vector wire_dir_u = dv->wire_direction(wpid_u);
        Vector wire_dir_v = dv->wire_direction(wpid_v);
        Vector wire_dir_w = dv->wire_direction(wpid_w);

        // Calculate angles
        double angle_u = std::atan2(wire_dir_u.z(), wire_dir_u.y());
        double angle_v = std::atan2(wire_dir_v.z(), wire_dir_v.y());
        double angle_w = std::atan2(wire_dir_w.z(), wire_dir_w.y());

        wpid_params[wpid] = std::make_tuple(drift_dir, angle_u, angle_v, angle_w);
    }
    
    auto path_point_cloud = std::make_shared<DynamicPointCloud>(wpid_params);
    const double step_dis = 0.6 * units::cm;

    path_point_cloud->add_points(make_points_cluster_skeleton(&m_cluster, dv, wpid_params, path_point_indices, false, step_dis)); // check path_indices & m_cluster

    // std::cout << path_point_cloud->get_points().size() << " points in path point cloud" << std::endl;

   
    
    vertex_set filtered_terminals;
    
    // Distance thresholds from prototype
    const double distance_3d_threshold = 6.0 * units::cm;
    const double distance_2d_threshold = 1.8 * units::cm;

    for (auto terminal_idx : terminals) {
        Point point = m_cluster.point3d(terminal_idx);
        const auto wpid = path_filter_terminal_wpid(m_cluster, terminal_idx, m_config.path_filter_own_wpid);   // pr_ml doc 34 sec 8.18

        // Calculate distances similar to prototype's logic

        auto result_3d = path_point_cloud->kd3d().knn(1, point);
        double dis_3d = sqrt(result_3d[0].second);

        auto dis_2d_u =   path_point_cloud->get_closest_2d_point_info(point, 0, wpid.face(), wpid.apa());
        auto dis_2d_v =   path_point_cloud->get_closest_2d_point_info(point, 1, wpid.face(), wpid.apa());
        auto dis_2d_w =   path_point_cloud->get_closest_2d_point_info(point, 2, wpid.face(), wpid.apa());

        double dis_2d[3]={std::get<0>(dis_2d_u), std::get<0>(dis_2d_v), std::get<0>(dis_2d_w)};

        
        // Apply prototype's filtering logic:
        // Remove if close in 2D projections but far in 3D
        const bool close_in_2d = path_filter_close_in_2d(dis_2d, distance_2d_threshold, m_config.path_filter_own_wpid);
        bool should_remove = close_in_2d && (dis_3d > distance_3d_threshold);

        // std::cout << "Test1: " << point << " " << dis_3d << " " << dis_2d[0] << " " << dis_2d[1] << " " << dis_2d[2] << std::endl;

        // doc pdvd/31 round 4, same env gate as the per-phase dump.  Round 2
        // measured that this filter removes NOTHING on every call of the event;
        // a count cannot say whether that is by design or because the operands
        // are degenerate.  Note get_closest_2d_point_info returns a raw -1.0
        // when the (plane, face, apa) 2-D tree is EMPTY
        // (DynamicPointCloud.cxx:375-377) -- and -1 < 1.8 cm, so a sentinel
        // reads here as "very close" and collapses the test into a bare
        // dis_3d > 6 cm cut.  A negative value in this line is that sentinel.
        if (steiner_phase_dump_enabled()) {
            SPDLOG_LOGGER_DEBUG(log,
                "steiner_p3_dis: dis3d={:.2f} du={:.3f} dv={:.3f} dw={:.3f} close2d={} remove={} apa={} face={}",
                dis_3d / units::cm, dis_2d[0] / units::cm, dis_2d[1] / units::cm,
                dis_2d[2] / units::cm, (int) close_in_2d, (int) should_remove, wpid.apa(), wpid.face());
        }

        if (!should_remove) {
            filtered_terminals.insert(terminal_idx);
        }
    }

    return filtered_terminals;
}

Steiner::Grapher::vertex_set Steiner::Grapher::get_extreme_points_for_reference(
    const Facade::Cluster* reference_cluster) const
{
    vertex_set extreme_points;
    
    // Use cluster's existing extreme point calculation
    // If reference cluster is provided, we should get extreme points that are
    // spatially related to it. For now, use all extreme points and filter later.
    
    try {
        // Get extreme points using cluster's method
        // This maps to prototype's get_extreme_wcps() functionality
        auto extreme_point_groups = m_cluster.get_extreme_wcps(reference_cluster);
        
        // Convert extreme points to vertex indices
        for (const auto& point_group : extreme_point_groups) {
            for (const auto& point : point_group) {
                // Find the vertex index for this point
                // This requires mapping 3D point back to vertex index
                auto closest_idx = find_closest_vertex_to_point(point);
                if (closest_idx != SIZE_MAX) {
                    extreme_points.insert(closest_idx);
                }
            }
        }
    } catch (const std::exception& e) {
        SPDLOG_LOGGER_WARN(log, "get_extreme_points_for_reference: failed to get extreme points: {}", e.what());
    }

    return extreme_points;
}





bool Steiner::Grapher::is_point_spatially_related_to_reference(
    size_t point_idx,
    const Facade::Cluster::time_blob_map_t& ref_time_blob_map,
    int wire_tol,
    int slice_stride) const
{
    // Delegate to the cluster's existing method which implements the proper logic
    // for checking spatial relationships with the complex time_blob_map structure.
    //
    // This is the ONLY site that passes flag_nearby_timeslice = true;
    // get_extreme_wcps (Facade_Cluster.cxx:3106) passes false and takes the
    // defaults, so doc pr/29's D1 and D12 both begin and end here.
    return m_cluster.is_point_spatially_related_to_time_blobs(
        point_idx, ref_time_blob_map, true, wire_tol, slice_stride);
}


// These methods need cluster-specific implementation:
size_t Steiner::Grapher::find_closest_vertex_to_point(const Point& point) const
{
    // Find the vertex index closest to the given 3D point
    // check scope ???
    auto closest_idx = m_cluster.get_closest_point_index(point);
    
    return closest_idx;
}



// Overloaded version for specific blobs (equivalent to prototype's mcells parameter)
Steiner::Grapher::vertex_set Steiner::Grapher::find_peak_point_indices(
    const std::vector<const Facade::Blob*>& target_blobs, const std::string& graph_name,
    bool disable_dead_mix_cell, int nlevel)
{
    if (target_blobs.empty()) {
        return {};
    }

    // Build a reverse lookup: Blob* -> node index, so we can query the
    // node-index-keyed cell_points_map using a Blob* from the caller.
    const auto& sv = m_cluster.sv3d();
    const auto& nodes = sv.nodes();
    std::map<const Facade::Blob*, size_t> blob_to_node_idx;
    for (size_t i = 0; i < nodes.size(); ++i) {
        const auto* b = nodes[i]->value.facade<Blob>();
        if (b) blob_to_node_idx[b] = i;
    }

    auto cell_points_map = form_cell_points_map();
    vertex_set all_indices;
    for (const auto* blob : target_blobs) {
        auto rev_it = blob_to_node_idx.find(blob);
        if (rev_it == blob_to_node_idx.end()) continue;
        auto it = cell_points_map.find(rev_it->second);
        if (it != cell_points_map.end()) {
            all_indices.insert(it->second.begin(), it->second.end());
        }
    }
    return find_peak_point_indices(all_indices, graph_name, disable_dead_mix_cell, nlevel);
}

Steiner::Grapher::vertex_set Steiner::Grapher::find_peak_point_indices(
    const vertex_set& all_indices, const std::string& graph_name,
    bool disable_dead_mix_cell, int nlevel, size_t* n_candidate_points)
{
    vertex_set peak_points;

    if (all_indices.empty()) {
        return peak_points;
    }

    // Calculate charges and find candidates
    std::map<size_t, double> map_index_charge;
    std::set<std::pair<double, size_t>, std::greater<std::pair<double, size_t>>> candidates_set;
    
    const double charge_threshold = m_config.terminal_charge_threshold;   // 4000 = prototype (doc pdvd/25 M3)
    
    for (size_t point_idx : all_indices) {
        auto [charge_quality, charge] = m_cluster.calc_charge_wcp(point_idx, charge_threshold, disable_dead_mix_cell);
        
        map_index_charge[point_idx] = charge;
        
        if (charge > charge_threshold && charge_quality) {
            candidates_set.insert(std::make_pair(charge, point_idx));
        }
    }
    
    // std::cout << "Xin2: candidates_set size: " << candidates_set.size() << std::endl;

    // doc pdvd/31 round 7: the point-level selectivity of the threshold, taken
    // before any suppression.  Set here rather than at the early return above
    // so an all-below-threshold blob reports 0 and not "unset".
    if (n_candidate_points) *n_candidate_points = candidates_set.size();

    // doc pdvd/114: the blank-plane admission policy (SteinerBlankPlane.h),
    // applied to this blob's candidates before the peak search.  Under the
    // default "wcp" the parse yields the no-op branch and nothing below runs.
    {
        BlankPlaneMode bpm = BlankPlaneMode::wcp;
        if (!parse_blank_plane_mode(m_config.terminal_blank_plane_mode, bpm)) {
            raise<ValueError>("find_peak_point_indices: unknown terminal_blank_plane_mode '%s'",
                              m_config.terminal_blank_plane_mode.c_str());
        }
        if (bpm != BlankPlaneMode::wcp && !candidates_set.empty()) {
            auto nzero = [&](size_t idx) -> int {
                int nz = 0;
                for (int p = 0; p < 3; ++p) {
                    if (m_cluster.charge_value(idx, p) == 0) ++nz;
                }
                return nz;
            };
            // a three-plane candidate: no zero plane and it clears the same
            // charge test the blob's own candidates cleared (cached per point
            // across the blobs of one find_steiner_terminals call)
            auto live3 = [&](size_t j) -> bool {
                const size_t npts = m_cluster.npoints();
                if (m_live3_cache.size() != npts) m_live3_cache.assign(npts, -1);
                if (j >= npts) return false;
                if (m_live3_cache[j] < 0) {
                    bool ok = nzero(j) == 0;
                    if (ok) {
                        auto [q_ok, q] = m_cluster.calc_charge_wcp(j, charge_threshold, disable_dead_mix_cell);
                        ok = q_ok && q > charge_threshold;
                    }
                    m_live3_cache[j] = ok ? 1 : 0;
                }
                return m_live3_cache[j] > 0;
            };
            auto near3 = [&](size_t idx) -> bool {
                const double r = m_config.terminal_blank_plane_radius;
                if (r <= 0) return false;
                const auto res = m_cluster.kd_radius(r, m_cluster.point3d(idx));
                for (const auto& item : res) {
                    const size_t j = item.first;
                    if (j != idx && live3(j)) return true;
                }
                return false;
            };
            const size_t before = candidates_set.size();
            candidates_set = apply_blank_plane_policy(candidates_set, bpm, nzero, near3);
            SPDLOG_LOGGER_TRACE(log, "find_peak_point_indices: blank-plane policy {} kept {} of {} candidates",
                                m_config.terminal_blank_plane_mode, candidates_set.size(), before);
        }
    }

    if (candidates_set.empty()) {
        return peak_points;
    }
    
   // Get access to the underlying boost graph
    // NOTE: This assumes there's a way to get the graph - you'll need to implement
    // get_graph() method or similar in your Cluster interface
    const auto& graph = m_cluster.get_graph(graph_name); // You need to implement this
    
    std::set<size_t> peak_indices;
    std::set<size_t> non_peak_indices;
    
    // Core algorithm from prototype: process candidates in order of decreasing charge
    for (const auto& [current_charge, current_index] : candidates_set) {
        
        // Find all vertices within nlevel hops using graph traversal (prototype logic)
        std::set<size_t> total_vertices_found;
        total_vertices_found.insert(current_index);
        
        // Breadth-first exploration for nlevel steps
        std::set<size_t> vertices_to_be_examined;
        vertices_to_be_examined.insert(current_index);
        
        for (int level = 0; level < nlevel; ++level) {
            std::set<size_t> vertices_saved_for_next;
            
            for (size_t temp_current_index : vertices_to_be_examined) {
                // Get adjacent vertices using boost graph interface
                auto [neighbors_begin, neighbors_end] = boost::adjacent_vertices(temp_current_index, graph);
                
                for (auto neighbor_it = neighbors_begin; neighbor_it != neighbors_end; ++neighbor_it) {
                    size_t neighbor_index = *neighbor_it;
                    
                    if (total_vertices_found.find(neighbor_index) == total_vertices_found.end()) {
                        total_vertices_found.insert(neighbor_index);
                        vertices_saved_for_next.insert(neighbor_index);
                    }
                }
            }
            vertices_to_be_examined = vertices_saved_for_next;
        }
        total_vertices_found.erase(current_index);
        
        // Peak selection logic (following prototype)
        if (peak_indices.empty()) {
            // First candidate becomes a peak
            peak_indices.insert(current_index);
            
            // Mark neighbors with lower charge as non-peaks
            for (size_t neighbor_idx : total_vertices_found) {
                if (map_index_charge.find(neighbor_idx) == map_index_charge.end()) continue;
                
                if (current_charge > map_index_charge[neighbor_idx]) {
                    non_peak_indices.insert(neighbor_idx);
                }
            }
        } else {
            // Skip if already classified
            if (peak_indices.find(current_index) != peak_indices.end() ||
                non_peak_indices.find(current_index) != non_peak_indices.end()) {
                continue;
            }
            
            bool flag_insert = true;
            
            // Check against neighbors
            for (size_t neighbor_idx : total_vertices_found) {
                if (map_index_charge.find(neighbor_idx) == map_index_charge.end()) continue;
                
                if (current_charge > map_index_charge[neighbor_idx]) {
                    non_peak_indices.insert(neighbor_idx);
                } else if (current_charge < map_index_charge[neighbor_idx]) {
                    flag_insert = false;
                    break;
                }
            }
            
            if (flag_insert) {
                peak_indices.insert(current_index);
            }
        }
    }
    
    // Connected components analysis to merge nearby peaks (prototype logic)
    if (peak_indices.size() > 1) {
        std::vector<size_t> vec_peak_indices(peak_indices.begin(), peak_indices.end());
        peak_indices.clear();
        
        const size_t N = vec_peak_indices.size();
        
        // Create temporary graph for peak connectivity
        boost::adjacency_list<boost::setS, boost::vecS, boost::undirectedS,
            boost::no_property, boost::property<boost::edge_weight_t, double>>
            temp_graph(N);
        
        // Check connectivity in original graph and replicate in temp graph.
        // Use k = j+1 to visit each undirected pair once (halves boost::edge() calls).
        for (size_t j = 0; j < N; ++j) {
            for (size_t k = j + 1; k < N; ++k) {
                if (boost::edge(vec_peak_indices[j], vec_peak_indices[k], graph).second) {
                    boost::add_edge(j, k, temp_graph);
                }
            }
        }
        
        // Find connected components
        std::vector<int> component(boost::num_vertices(temp_graph));
        const int num = boost::connected_components(temp_graph, &component[0]);
        
        // For each component, find the point closest to center of mass
        std::vector<double> min_dis(num, 1e9);
        std::vector<WireCell::Point> points(num, WireCell::Point(0, 0, 0));
        std::vector<size_t> min_index(num, 0);
        std::vector<int> ncounts(num, 0);
        
        // Calculate center of mass for each component
        for (size_t i = 0; i < component.size(); ++i) {
            ncounts[component[i]]++;
            auto point = m_cluster.point3d(vec_peak_indices[i]);
            points[component[i]] = points[component[i]] + WireCell::Vector(point.x(), point.y(), point.z());
        }
        
        // Average the positions
        for (int i = 0; i < num; ++i) {
            if (ncounts[i] > 0) {
                points[i] = points[i] * (1.0 / ncounts[i]);
            }
        }
        
        // Find closest point to center for each component
        for (size_t i = 0; i < component.size(); ++i) {
            auto point = m_cluster.point3d(vec_peak_indices[i]);
            
            double dis = pow(points[component[i]].x() - point.x(), 2) +
                        pow(points[component[i]].y() - point.y(), 2) +
                        pow(points[component[i]].z() - point.z(), 2);
            
            if (dis < min_dis[component[i]]) {
                min_dis[component[i]] = dis;
                min_index[component[i]] = vec_peak_indices[i];
            }
        }
        
        // Add the representative points to the result
        for (int i = 0; i < num; ++i) {
            peak_indices.insert(min_index[i]);
        }
    }
    
    return peak_indices;
}


Steiner::Grapher::vertex_set Steiner::Grapher::find_steiner_terminals(const std::string& graph_name, bool disable_dead_mix_cell)
{
    auto cell_points_map = form_cell_points_map();
    return find_steiner_terminals(graph_name, disable_dead_mix_cell, cell_points_map);
}

Steiner::Grapher::vertex_set Steiner::Grapher::find_steiner_terminals(const std::string& graph_name, bool disable_dead_mix_cell, const blob_vertex_map& cell_points_map)
{
    vertex_set steiner_terminals;
    
    if (cell_points_map.empty()) {
        return steiner_terminals;
    }
    
    // Process each blob individually (following prototype pattern).
    // Iterating by blob node index (size_t key) gives deterministic order.
    //
    // doc pdvd/31 round 6, the owner's density question ("we have some local
    // maximum selection right?"): the suppression inside find_peak_point_indices
    // is real, but it is scoped to ONE blob -- nlevel hops are taken on the
    // graph, yet the candidate set handed in never leaves this blob.  So the
    // peak finder can thin a blob to one terminal but can never remove a blob's
    // last terminal, and the terminal count is floored at the number of
    // candidate-bearing blobs.  The counters below measure exactly that floor.
    size_t n_cand_blobs = 0, n_points = 0, n_cand_points = 0;
    for (const auto& [blob_node_idx, point_indices] : cell_points_map) {
        (void)blob_node_idx;  // key used only for ordering; value suffices here
        size_t ncp = 0;       // fresh per blob: the callee returns early on an empty blob
        auto blob_peaks = find_peak_point_indices(point_indices, graph_name, disable_dead_mix_cell, 1, &ncp);
        if (!blob_peaks.empty()) ++n_cand_blobs;
        n_points += point_indices.size();
        n_cand_points += ncp;
        steiner_terminals.insert(blob_peaks.begin(), blob_peaks.end());
    }

    // Env-gated, log-only (WCT_STEINER_PHASE_DUMP), same gate as the per-phase
    // dump above.  nterm == ncand_blob is the signature of the floor: every
    // blob that has a candidate contributed exactly one terminal, and the
    // per-blob suppression removed nothing across blob boundaries.
    //
    // doc pdvd/31 round 7 adds npt / ncand_pt.  ncand_blob/nblob alone cannot
    // be compared across detectors: PDVD blobs hold more sampled points than
    // SBND's, so the same blob fraction can hide a very different point-level
    // threshold.  npt/nblob gives the blob size and ncand_pt/npt the
    // selectivity that the charge cut actually applies.
    if (steiner_phase_dump_enabled()) {
        SPDLOG_LOGGER_DEBUG(log, "steiner_p1_blobs: nblob={} ncand_blob={} nterm={} npt={} ncand_pt={}",
                            cell_points_map.size(), n_cand_blobs, steiner_terminals.size(),
                            n_points, n_cand_points);
    }

    return steiner_terminals;
}


// doc pdvd/37 R1.  Cross-blob minimum-separation thinning.
//
// Phase 1 selects terminals one blob at a time, so its local-maximum test never
// compares a point against a better point in the neighbouring blob and can never
// remove a blob's last candidate (see find_steiner_terminals above).  The
// spacing that results is the time-slice pitch divided by the track's drift
// alignment, not a physical scale -- doc pdvd/37 sec.3.2 measures the same law
// on PDVD, SBND and uBooNE.  This pass leaves the selection untouched and
// filters its output at a real length instead.
//
// The ordering is the peak finder's own: decreasing calc_charge_wcp, evaluated
// with the same threshold and the same disable_dead_mix_cell that selected these
// points, so the survivor of a crowd is the member phase 1 ranks highest.  The
// std::set<pair<double,size_t>, greater<>> idiom is lifted verbatim from
// find_peak_point_indices; the point index in the key makes the order total, so
// equal charges cannot leave the outcome to container luck.
Steiner::Grapher::vertex_set Steiner::Grapher::thin_terminals_by_separation(
    const vertex_set& terminals, bool disable_dead_mix_cell)
{
    if (m_config.terminal_min_separation <= 0.0) return terminals;

    std::set<std::pair<double, size_t>, std::greater<std::pair<double, size_t>>> ordered_set;
    for (size_t idx : terminals) {
        auto [charge_quality, charge] =
            m_cluster.calc_charge_wcp(idx, m_config.terminal_charge_threshold, disable_dead_mix_cell);
        // Quality is not re-tested: every point here already passed phase 1's
        // (charge > threshold && charge_quality).  Extreme points, which have
        // NOT been charge-tested, are added after this pass, never before.
        (void) charge_quality;
        ordered_set.insert(std::make_pair(charge, idx));
    }

    std::vector<std::pair<geo_point_t, size_t>> ordered;
    ordered.reserve(ordered_set.size());
    for (const auto& [charge, idx] : ordered_set) {
        (void) charge;
        ordered.emplace_back(m_cluster.point3d(idx), idx);
    }

    const auto kept = thin_by_min_separation(ordered, m_config.terminal_min_separation);
    return vertex_set(kept.begin(), kept.end());
}



Steiner::Grapher::blob_vertex_map Steiner::Grapher::form_cell_points_map()
{
    blob_vertex_map cell_points;

    // Get the 3D scoped view with x,y,z coordinates
    const auto& sv = m_cluster.sv3d();
    const auto& nodes = sv.nodes();   // These are the blob nodes
    const auto& skd = sv.kd();        // K-d tree with point data

    // Check if we have valid data
    if (nodes.empty() || skd.npoints() == 0) {
        return cell_points;
    }

    // The major indices tell you which blob (node index) each point belongs to.
    // We key the map on the node index (a stable size_t from the traversal-ordered
    // nodes vector) rather than the Blob* address to guarantee deterministic
    // iteration order across runs.
    const auto& majs = skd.major_indices();

    for (size_t point_idx = 0; point_idx < skd.npoints(); ++point_idx) {
        size_t blob_node_idx = majs[point_idx];
        if (blob_node_idx >= nodes.size()) continue;

        // Verify the facade is valid (guards downstream null dereferences)
        const auto* blob = nodes[blob_node_idx]->value.facade<Blob>();
        if (!blob) continue;

        // operator[] default-constructs the vertex_set on first access;
        // no need for a separate find() guard.
        cell_points[blob_node_idx].insert(point_idx);
    }

    return cell_points;
}

void Steiner::Grapher::establish_same_blob_steiner_edges(const std::string& graph_name, 
                                                        bool disable_dead_mix_cell)
{
    using Clock = std::chrono::steady_clock;
    // using MS = std::chrono::duration<double, std::milli>;
    auto t0 = Clock::now();

    if (!m_cluster.has_graph(graph_name)) {
        SPDLOG_LOGGER_ERROR(log, "Graph '{}' does not exist in cluster", graph_name);
        return;
    }

    auto& graph = m_cluster.get_graph(graph_name);
    std::vector<edge_type> added_edges;

    // Compute blob->points map once and reuse it for both terminal finding and edge adding
    auto cell_points_map = form_cell_points_map();
    // if (m_perf) std::cout << "establish_same_blob_steiner_edges[" << graph_name << "] timing: form_cell_points_map took " << MS(Clock::now()-t0).count() << " ms  blobs=" << cell_points_map.size() << std::endl;

    if (cell_points_map.empty()) {
        SPDLOG_LOGGER_WARN(log, "No blob-to-points mapping available for Steiner edge establishment");
        return;
    }

    // Step 1: Find Steiner terminals, passing the already-computed map to avoid
    // calling form_cell_points_map() a second time inside find_steiner_terminals().
    t0 = Clock::now();
    vertex_set steiner_terminals = find_steiner_terminals(graph_name, disable_dead_mix_cell, cell_points_map);
    // if (m_perf) std::cout << "establish_same_blob_steiner_edges[" << graph_name << "] timing: find_steiner_terminals took " << MS(Clock::now()-t0).count() << " ms  terminals=" << steiner_terminals.size() << std::endl;
    
    SPDLOG_LOGGER_TRACE(log, "Found {} Steiner terminals for same-blob edge establishment", steiner_terminals.size());
    // SPDLOG_LOGGER_TRACE(log, "Processing {} blobs for same-blob edges", cell_points_map.size());

    // Build an O(1)-lookup set from the terminals (std::set lookup is O(log N)).
    std::unordered_set<vertex_type> terminal_set(steiner_terminals.begin(), steiner_terminals.end());

    // Step 2: For each blob, add edges between all pairs of points that include
    // at least one Steiner terminal.  Cache 3D coordinates per blob to avoid
    // repeated point3d() lookups inside the O(M^2) inner loop.
    t0 = Clock::now();
    // Iterate blobs in node-index order (deterministic) and add intra-blob edges.
    for (const auto& [blob_node_idx, point_indices] : cell_points_map) {
        (void)blob_node_idx;
        if (point_indices.size() < 2) continue;

        // Convert set to vector for O(1) index access
        std::vector<vertex_type> points_vec(point_indices.begin(), point_indices.end());
        const size_t M = points_vec.size();

        // --- Early-exit: skip blobs with zero terminals (avoids O(M²) loop entirely) ---
        size_t n_terminals = 0;
        size_t sole_term_k = M;  // index of the single terminal if n_terminals==1
        for (size_t k = 0; k < M; ++k) {
            if (terminal_set.count(points_vec[k])) {
                ++n_terminals;
                sole_term_k = k;
                if (n_terminals > 1) break;
            }
        }
        if (n_terminals == 0) continue;

        // Cache 3D coordinates — avoids 2 × M² point3d() calls in the loop below
        std::vector<Point> pts(M);
        for (size_t k = 0; k < M; ++k) {
            pts[k] = m_cluster.point3d(points_vec[k]);
        }

        // --- Single-terminal fast path: only M-1 pairs possible ---
        if (n_terminals == 1) {
            vertex_type term_v = points_vec[sole_term_k];
            const auto& p_term = pts[sole_term_k];
            for (size_t j = 0; j < M; ++j) {
                if (j == sole_term_k) continue;
                vertex_type other_v = points_vec[j];
                if (!boost::edge(term_v, other_v, graph).second) {
                    const auto& p_other = pts[j];
                    double dx = p_other.x()-p_term.x(), dy = p_other.y()-p_term.y(), dz = p_other.z()-p_term.z();
                    double w = 0.9 * std::sqrt(dx*dx + dy*dy + dz*dz);
                    auto [e, ok] = boost::add_edge(term_v, other_v, w, graph);
                    if (ok) added_edges.push_back(e);
                }
            }
            continue;
        }

        // --- General path: multiple terminals, O(M²) pairs ---
        for (size_t i = 0; i < M; ++i) {
            vertex_type index1 = points_vec[i];
            bool flag_index1 = (terminal_set.count(index1) > 0);

            for (size_t j = i + 1; j < M; ++j) {
                vertex_type index2 = points_vec[j];
                bool flag_index2 = (terminal_set.count(index2) > 0);

                double factor;
                if (flag_index1 && flag_index2)       factor = 0.8;
                else if (flag_index1 || flag_index2)  factor = 0.9;
                else continue;  // neither is a terminal — skip

                if (!boost::edge(index1, index2, graph).second) {
                    const auto& p1 = pts[i];
                    const auto& p2 = pts[j];
                    double dx = p2.x()-p1.x(), dy = p2.y()-p1.y(), dz = p2.z()-p1.z();
                    double w = factor * std::sqrt(dx*dx + dy*dy + dz*dz);
                    auto [e, ok] = boost::add_edge(index1, index2, w, graph);
                    if (ok) added_edges.push_back(e);
                }
            }
        }
    }
    // if (m_perf) std::cout << "establish_same_blob_steiner_edges[" << graph_name << "] timing: edge loop took " << MS(Clock::now()-t0).count() << " ms  pairs_checked=" << total_pairs_checked << "  edges_added=" << total_edges_added << std::endl;

    // Store the added edges for later removal
    t0 = Clock::now();
    store_added_edges(graph_name, added_edges);
    invalidate_graph_algorithms_cache(graph_name);
    // if (m_perf) std::cout << "establish_same_blob_steiner_edges[" << graph_name << "] timing: store+invalidate took " << MS(Clock::now()-t0).count() << " ms" << std::endl;

    // SPDLOG_LOGGER_INFO(log, "Added {} same-blob edges to graph '{}' from {} total points ({} steiner terminals)", 
    //          added_edges.size(), graph_name, 
    //          std::accumulate(cell_points_map.begin(), cell_points_map.end(), 0,
    //                        [](int sum, const auto& pair) { return sum + pair.second.size(); }),
    //          steiner_terminals.size());
}


void Steiner::Grapher::remove_same_blob_steiner_edges(const std::string& graph_name)
{
    if (!m_cluster.has_graph(graph_name)) {
        SPDLOG_LOGGER_WARN(log, "Graph '{}' does not exist, cannot remove edges", graph_name);
        return;
    }

    auto it = m_added_edges_by_graph.find(graph_name);
    if (it == m_added_edges_by_graph.end() || it->second.empty()) {
        SPDLOG_LOGGER_TRACE(log, "No edges to remove for graph '{}'", graph_name);
        return;
    }

    auto& graph = m_cluster.get_graph(graph_name);
    const auto& edges_to_remove = it->second;
    size_t removed_count = 0;

    // Remove the edges
    for (const auto& edge : edges_to_remove) {
        boost::remove_edge(edge, graph);
        ++removed_count;
    }

    // Clear the tracking for this graph
    it->second.clear();

    // Invalidate any cached GraphAlgorithms that use this graph
    invalidate_graph_algorithms_cache(graph_name);

    (void)removed_count;
    // SPDLOG_LOGGER_INFO(log, "Removed {} same-blob Steiner edges from graph '{}'", removed_count, graph_name);
}

void Steiner::Grapher::invalidate_graph_algorithms_cache(const std::string& graph_name)
{
    // Use the new public method we'll add to Cluster
    m_cluster.clear_graph_algorithms_cache(graph_name);
}

void Steiner::Grapher::store_added_edges(const std::string& graph_name, const std::vector<edge_type>& edges)
{
    auto& tracked_edges = m_added_edges_by_graph[graph_name];
    tracked_edges.insert(tracked_edges.end(), edges.begin(), edges.end());
}

bool Steiner::Grapher::same_blob(vertex_type v1, vertex_type v2) const
{
    const auto* blob1 = get_blob_for_vertex(v1);
    const auto* blob2 = get_blob_for_vertex(v2);
    return (blob1 && blob2 && blob1 == blob2);
}

double Steiner::Grapher::calculate_distance(vertex_type v1, vertex_type v2) const
{
     // Use cluster's point3d method to get 3D coordinates  
    // This is the standard way to access point coordinates in the toolkit
    auto point1 = m_cluster.point3d(v1);
    auto point2 = m_cluster.point3d(v2);
    
    // Calculate Euclidean distance
    double dx = point2.x() - point1.x();
    double dy = point2.y() - point1.y();
    double dz = point2.z() - point1.z();
    
    return std::sqrt(dx*dx + dy*dy + dz*dz);
}

const Facade::Blob* Steiner::Grapher::get_blob_for_vertex(vertex_type vertex) const
{
    const auto& sv = m_cluster.sv3d();
    const auto& nodes = sv.nodes();
    const auto& skd = sv.kd();
    
    if (vertex >= skd.npoints()) {
        return nullptr;
    }
    
    const auto& majs = skd.major_indices();
    size_t blob_idx = majs[vertex];
    
    if (blob_idx >= nodes.size()) {
        return nullptr;
    }
    
    return nodes[blob_idx]->value.facade<Blob>();
}



namespace WireCell::Clus::Graphs::Weighted{


double calculate_charge_weighted_distance(
    double geometric_distance,
    double charge_source,
    double charge_target, 
    const ChargeWeightingConfig& config)
{
    if (!config.enable_weighting) {
        return geometric_distance;
    }
    
    // Apply prototype charge weighting formula
    double weight_factor = config.factor1 + config.factor2 * 
        (0.5 * config.Q0 / (charge_source + config.Q0) + 
         0.5 * config.Q0 / (charge_target + config.Q0));
    
    return geometric_distance * weight_factor;
}

std::map<Weighted::vertex_type, double> calculate_vertex_charges(
    const vertex_set& vertices, 
    const PointCloud::Dataset& pc,
    const WireCell::Clus::Facade::Cluster& cluster,
    double charge_cut = 4000.0,
    bool disable_dead_mix_cell = true)
{
   std::map<vertex_type, double> charges;
    
    if (pc.size_major() == 0) {
        return charges;
    }
    
    // Calculate charge for each vertex using the existing cluster method
    for (auto vtx : vertices) {
        if (vtx < pc.size_major()) {
            // Use the existing calc_charge_wcp method from Facade::Cluster
            auto charge_result = cluster.calc_charge_wcp(vtx, charge_cut, disable_dead_mix_cell);
            charges[vtx] = charge_result.second;
        }
    }
    
    return charges;
}

void establish_same_blob_steiner_edges_steiner_graph(EnhancedSteinerResult& result, const WireCell::Clus::Facade::Cluster& cluster) {
    // Key by blob node index (size_t, traversal-ordered) for deterministic iteration.
    using blob_vertex_map = std::map<size_t, std::set<size_t>>;
    blob_vertex_map cell_points_map;

    const auto& sv = cluster.sv3d();
    const auto& nodes = sv.nodes();
    const auto& skd = sv.kd();
    const auto& majs = skd.major_indices();

    for (const auto& [old_index, new_index] : result.old_to_new_index) {
        // Guard the INDEX, not only the result.  Unlike form_cell_points_map,
        // which walks point_idx < npoints() and so cannot go out of range, the
        // keys here are base-graph vertex descriptors carried through
        // old_to_new_index.  They should all be points of this cluster's sv3d
        // by construction, but an out-of-range read of major_indices() would be
        // silent rather than fatal, so it is checked the same way
        // get_blob_for_vertex checks it (doc pr/29 §13.3).
        if (old_index >= majs.size()) continue;
        size_t blob_node_idx = majs[old_index];
        if (blob_node_idx >= nodes.size()) continue;
        // Null guard: skip if blob facade is invalid
        const auto* blob = nodes[blob_node_idx]->value.facade<Facade::Blob>();
        if (!blob) continue;
        cell_points_map[blob_node_idx].insert(new_index);
    }

    const auto& coords = cluster.get_default_scope().coords;
    // Null guard: an EMPTY steiner point cloud (a cluster contributing no
    // selected points) has no coordinate arrays at all -- Dataset::get()
    // returns null and the deref below segfaults (seen on SBND MC evt 11 in
    // the per-event PR job).  No points => no same-blob edges to establish.
    const auto xa = result.point_cloud.get(coords.at(0));
    const auto ya = result.point_cloud.get(coords.at(1));
    const auto za = result.point_cloud.get(coords.at(2));
    if (!xa || !ya || !za) return;
    const auto& x_arr = xa->elements<double>();
    const auto& y_arr = ya->elements<double>();
    const auto& z_arr = za->elements<double>();

    for (const auto& [blob_node_idx, point_indices] : cell_points_map) {
        (void)blob_node_idx;
        std::vector<vertex_type> points_vec(point_indices.begin(), point_indices.end());

        for (size_t i = 0; i < points_vec.size(); ++i) {
            vertex_type index1 = points_vec[i];
            Point point1(x_arr[index1], y_arr[index1], z_arr[index1]);
            for (size_t j = i + 1; j < points_vec.size(); ++j) {
                vertex_type index2 = points_vec[j];
                Point point2(x_arr[index2], y_arr[index2], z_arr[index2]);

                if (result.flag_steiner_terminal[index1] || result.flag_steiner_terminal[index2]) {
                    double distance = (point1-point2).magnitude();
                    if (!boost::edge(index1, index2, result.graph).second) {
                        boost::add_edge(index1, index2, distance, result.graph);
                    }
                }
            }
        }
    }
}


// Updated enhanced steiner graph function to use the new charge calculation
EnhancedSteinerResult create_enhanced_steiner_graph(
            const graph_type& base_graph,
            const vertex_set& terminal_vertices,
            const PointCloud::Dataset& original_pc,
            const WireCell::Clus::Facade::Cluster& cluster, // Added cluster parameter
            const ChargeWeightingConfig& charge_config,
            bool disable_dead_mix_cell,
            const graph_type* routing_graph,
            bool priced_path
        )
{
    using namespace WireCell::Clus::Graphs::Weighted;
    
    EnhancedSteinerResult result;

    // doc pdvd/115: `rg` is the graph the tree is ROUTED on.  Without the
    // knob it aliases base_graph and every line below is the historical one;
    // with it, a priced copy with the same vertex indices and edge set.
    const graph_type& rg = routing_graph ? *routing_graph : base_graph;
    
    // Step 1: Create Voronoi tessellation
    std::vector<vertex_type> terminal_vector(terminal_vertices.begin(), terminal_vertices.end());
    auto vor = voronoi(rg, terminal_vector);
    
    // Step 2: Build complete terminal distance map (matches prototype map_saved_edge)
    auto edge_weight = get(boost::edge_weight, rg);
    std::map<vertex_pair, std::pair<double, edge_type>> map_saved_edge;
    std::vector<edge_type> all_terminal_connecting_edges;
    
    // Find best edges between all terminal pairs (matches prototype logic exactly)
    auto [edge_iter, edge_end] = boost::edges(rg);
    for (auto fine_edge : boost::make_iterator_range(edge_iter, edge_end)) {
        const vertex_type fine_tail = boost::source(fine_edge, rg);
        const vertex_type fine_head = boost::target(fine_edge, rg);
        const double fine_distance = edge_weight[fine_edge];
        
        const vertex_type term_tail = vor.terminal[fine_tail];
        const vertex_type term_head = vor.terminal[fine_head];
        
        // Skip edges within same terminal region
        if (term_tail == term_head) {
            continue;
        }
        
        // Calculate total distance: path_to_terminal + edge + path_to_terminal
        const double total_distance = vor.distance[fine_tail] + fine_distance + vor.distance[fine_head];
        const vertex_pair term_vp = make_vertex_pair(term_tail, term_head);
        
        // Check if this is the best edge for this terminal pair (matches prototype logic)
        auto it = map_saved_edge.find(term_vp);
        if (it == map_saved_edge.end()) {
            // Try reverse pair
            vertex_pair reverse_vp = make_vertex_pair(term_head, term_tail);
            auto reverse_it = map_saved_edge.find(reverse_vp);
            if (reverse_it == map_saved_edge.end()) {
                // First edge for this terminal pair
                map_saved_edge[term_vp] = std::make_pair(total_distance, fine_edge);
            } else if (total_distance < reverse_it->second.first) {
                // Better than existing reverse pair
                map_saved_edge.erase(reverse_it);
                map_saved_edge[term_vp] = std::make_pair(total_distance, fine_edge);
            }
        } else if (total_distance < it->second.first) {
            // Better than existing edge for this pair
            it->second = std::make_pair(total_distance, fine_edge);
        }
    }
    
    // Step 3: Extract all selected terminal connecting edges (matches prototype terminal_edge)
    for (const auto& [term_pair, edge_info] : map_saved_edge) {
        all_terminal_connecting_edges.push_back(edge_info.second);
    }
    
    // std::cout << "Terminal connecting edges: " << total.size() << std::endl;
    
    // Step 4: Build complete edge set by including all paths (matches prototype unique_edges logic).
    // Store as (vertex_pair, edge_type) so we can deduplicate and sort by stable vertex-index
    // values rather than by edge_type (which embeds a pointer — non-deterministic across runs).
    vertex_set selected_vertices;
    std::vector<std::pair<vertex_pair, edge_type>> tree_edge_pairs;

    for (auto edge : all_terminal_connecting_edges) {
        auto vs = boost::source(edge, rg);
        auto vt = boost::target(edge, rg);
        tree_edge_pairs.push_back({make_vertex_pair(vs, vt), edge});

        for (auto endpoint : {vs, vt}) {
            vertex_type current_vtx = endpoint;
            while (vor.terminal[current_vtx] != current_vtx) {
                auto path_edge = vor.last_edge[current_vtx];
                auto ps = boost::source(path_edge, rg);
                auto pt = boost::target(path_edge, rg);
                tree_edge_pairs.push_back({make_vertex_pair(ps, pt), path_edge});
                current_vtx = ps;
            }
        }
    }

    // Step 5: Sort by vertex_pair (deterministic size_t comparison) and deduplicate.
    std::sort(tree_edge_pairs.begin(), tree_edge_pairs.end(),
        [](const auto& a, const auto& b){ return a.first < b.first; });
    tree_edge_pairs.erase(
        std::unique(tree_edge_pairs.begin(), tree_edge_pairs.end(),
            [](const auto& a, const auto& b){ return a.first == b.first; }),
        tree_edge_pairs.end());

    // Collect all vertices from the unique edges
    for (const auto& [vp, edge] : tree_edge_pairs) {
        selected_vertices.insert(vp.first);
        selected_vertices.insert(vp.second);
    }
    
    // Step 6: Create index mappings (same as before)
    std::vector<vertex_type> selected_vector(selected_vertices.begin(), selected_vertices.end());
    for (size_t i = 0; i < selected_vector.size(); ++i) {
        result.old_to_new_index[selected_vector[i]] = i;
        result.new_to_old_index[i] = selected_vector[i];
    }
    
    // Step 7: Create flag_steiner_terminal (same as before)
    result.flag_steiner_terminal.resize(selected_vector.size());
    for (size_t i = 0; i < selected_vector.size(); ++i) {
        vertex_type old_idx = selected_vector[i];
        result.flag_steiner_terminal[i] = (terminal_vertices.find(old_idx) != terminal_vertices.end());
    }
    
    // Step 8: Calculate charges for vertices (same as before)
    if (original_pc.size_major() > 0 && charge_config.enable_weighting) {
        result.vertex_charges = calculate_vertex_charges(
            selected_vertices, 
            original_pc, 
            cluster,
            4000.0,  // charge_cut from prototype 
            disable_dead_mix_cell
        );
    }
    
    // Step 9: Create subset point cloud (same as before)
    if (original_pc.size_major() > 0) {
        std::vector<size_t> subset_indices(selected_vertices.begin(), selected_vertices.end());
        result.point_cloud = original_pc.subset(subset_indices);

        // Add the flag_steiner_terminal boolean array to point cloud
        // Store as int to match all read sites that use elements<int>()
        std::vector<int> steiner_flags_int(result.flag_steiner_terminal.begin(), result.flag_steiner_terminal.end());
        PointCloud::Array steiner_flag_array(steiner_flags_int);
        result.point_cloud.add("flag_steiner_terminal", std::move(steiner_flag_array));
    }
    
    // Step 10: Create reduced graph with ALL unique edges.
    // Iterate tree_edge_pairs (sorted by vertex_pair) so edge insertion order is deterministic.
    result.graph = graph_type(selected_vector.size());

    for (const auto& [vp, edge] : tree_edge_pairs) {
        vertex_type old_source = vp.first;
        vertex_type old_target = vp.second;

        if (result.old_to_new_index.find(old_source) == result.old_to_new_index.end() ||
            result.old_to_new_index.find(old_target) == result.old_to_new_index.end()) {
            continue;
        }

        vertex_type new_source = result.old_to_new_index[old_source];
        vertex_type new_target = result.old_to_new_index[old_target];

        double geometric_distance = edge_weight[edge];
        if (routing_graph && !priced_path) {
            // doc pdvd/115 scope "tree": the reduced graph keeps the geometric
            // length (the base_graph weight of this vertex pair); only the
            // topology came from the priced routing graph.
            const auto be = boost::edge(old_source, old_target, base_graph);
            if (be.second) geometric_distance = boost::get(boost::edge_weight, base_graph, be.first);
        }

        double final_distance = geometric_distance;
        if (charge_config.enable_weighting && !result.vertex_charges.empty()) {
            double charge_source = result.vertex_charges.count(old_source) ?
                                  result.vertex_charges[old_source] : 0.0;
            double charge_target = result.vertex_charges.count(old_target) ?
                                  result.vertex_charges[old_target] : 0.0;
            // Prototype formula: dis * (factor1 + factor2 * (0.5*Q0/(Qs+Q0) + 0.5*Q0/(Qt+Q0)))
            double weight_factor = charge_config.factor1 + charge_config.factor2 *
                (0.5 * charge_config.Q0 / (charge_source + charge_config.Q0) +
                 0.5 * charge_config.Q0 / (charge_target + charge_config.Q0));
            final_distance = geometric_distance * weight_factor;
        }
        if (!boost::edge(new_source, new_target, result.graph).second) {
            boost::add_edge(new_source, new_target, final_distance, result.graph);
        }
    }
    
    // std::cout << "Final graph - vertices: " << boost::num_vertices(result.graph) 
    //           << ", edges: " << boost::num_edges(result.graph) << std::endl;
    
    result.steiner_terminal_indices = terminal_vertices;
    return result;
}

}
