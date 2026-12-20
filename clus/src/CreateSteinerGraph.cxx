#include "CreateSteinerGraph.h"
#include "SteinerGrapher.h"

#include "WireCellClus/Graphs.h"
#include <algorithm>
#include <chrono>
#include <set>
#include <unordered_set>
#include <unordered_map>
#include <array>
#include "WireCellUtil/PointTree.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellClus/ClusteringFuncs.h"
#include "WireCellClus/SteinerBlankPlane.h"
#include "WireCellClus/SteinerBaseWeight.h"
#include "WireCellUtil/Exceptions.h"


WIRECELL_FACTORY(CreateSteinerGraph, WireCell::Clus::Steiner::CreateSteinerGraph,
                 WireCell::IConfigurable, WireCell::Clus::IEnsembleVisitor)


using namespace WireCell;
using namespace WireCell::Clus;
using namespace WireCell::Clus::Facade;

// pr_ml doc 71 (graph_export).  Three local point clouds on the source cluster `src`, made from the retiled copy `rt` the Steiner
// graph is built on and from its base graph `g` (vertex i of g == point i of rt == row i of graph_pc):
//   graph_pc     x, y, z (default scope), x_raw, y_raw, z_raw (the "3d" cloud), wpid, blob (row of graph_blobs),
//                {u,v,w}wire_index, {u,v,w}charge_val, {u,v,w}charge_unc  (the names of the blobs' "3d" cloud)
//   graph_blobs  one row per retiled blob, in order of first appearance along the points: charge, npoints, wpid,
//                slice_index_min/max, {u,v,w}_wire_index_min/max
//   graph_edges  src, dst (rows of graph_pc), weight (the edge weight of g), in boost::edges order; absent when g has no edge
// Existing clouds of these names are replaced.  Returns the number of edges.  Deterministic: points and edges in index order, the
// blob table keyed by first appearance (never by pointer order).
static size_t export_graph_clouds(Cluster& src, const Cluster& rt, const Graphs::Weighted::graph_type& g)
{
    const size_t np = rt.npoints();
    if (boost::num_vertices(g) != np) {
        raise<ValueError>("CreateSteinerGraph graph_export: cluster %d: %d graph vertices but %d points",
                          src.ident(), boost::num_vertices(g), np);
    }
    std::vector<double> x(np), y(np), z(np), xr(np), yr(np), zr(np);
    std::vector<int> wpid(np), blob(np);
    std::array<std::vector<int>, 3> wi;
    std::array<std::vector<double>, 3> qv, qu;
    for (int p = 0; p < 3; ++p) { wi[p].resize(np); qv[p].resize(np); qu[p].resize(np); }
    std::unordered_map<const Blob*, int> blob_row;   // lookup only; rows are numbered by first appearance
    std::vector<const Blob*> blobs;
    for (size_t i = 0; i < np; ++i) {
        const auto p = rt.point3d(i);
        const auto r = rt.point3d_raw(i);
        x[i] = p.x(); y[i] = p.y(); z[i] = p.z();
        xr[i] = r.x(); yr[i] = r.y(); zr[i] = r.z();
        wpid[i] = rt.wire_plane_id(i).ident();
        const Blob* b = rt.blob_with_point(i);
        auto it = blob_row.find(b);
        if (it == blob_row.end()) { it = blob_row.emplace(b, (int) blobs.size()).first; blobs.push_back(b); }
        blob[i] = it->second;
        for (int pl = 0; pl < 3; ++pl) {
            wi[pl][i] = rt.wire_index(i, pl);
            qv[pl][i] = rt.charge_value(i, pl);
            qu[pl][i] = rt.charge_uncertainty(i, pl);
        }
    }
    PointCloud::Dataset pc;
    pc.add("x", PointCloud::Array(x)); pc.add("y", PointCloud::Array(y)); pc.add("z", PointCloud::Array(z));
    pc.add("x_raw", PointCloud::Array(xr)); pc.add("y_raw", PointCloud::Array(yr)); pc.add("z_raw", PointCloud::Array(zr));
    pc.add("wpid", PointCloud::Array(wpid)); pc.add("blob", PointCloud::Array(blob));
    const char* pn[3] = {"u", "v", "w"};
    for (int pl = 0; pl < 3; ++pl) {
        pc.add(std::string(pn[pl]) + "wire_index", PointCloud::Array(wi[pl]));
        pc.add(std::string(pn[pl]) + "charge_val", PointCloud::Array(qv[pl]));
        pc.add(std::string(pn[pl]) + "charge_unc", PointCloud::Array(qu[pl]));
    }

    const size_t nb = blobs.size();
    std::vector<double> bq(nb);
    std::vector<int> bn(nb), bw(nb), s0(nb), s1(nb), u0(nb), u1(nb), v0(nb), v1(nb), w0(nb), w1(nb);
    for (size_t i = 0; i < nb; ++i) {
        const Blob* b = blobs[i];
        if (!b) raise<ValueError>("CreateSteinerGraph graph_export: cluster %d: a point without a blob", src.ident());
        bq[i] = b->charge(); bn[i] = b->npoints(); bw[i] = b->wpid().ident();
        s0[i] = b->slice_index_min(); s1[i] = b->slice_index_max();
        u0[i] = b->u_wire_index_min(); u1[i] = b->u_wire_index_max();
        v0[i] = b->v_wire_index_min(); v1[i] = b->v_wire_index_max();
        w0[i] = b->w_wire_index_min(); w1[i] = b->w_wire_index_max();
    }
    PointCloud::Dataset bl;
    bl.add("charge", PointCloud::Array(bq)); bl.add("npoints", PointCloud::Array(bn)); bl.add("wpid", PointCloud::Array(bw));
    bl.add("slice_index_min", PointCloud::Array(s0)); bl.add("slice_index_max", PointCloud::Array(s1));
    bl.add("u_wire_index_min", PointCloud::Array(u0)); bl.add("u_wire_index_max", PointCloud::Array(u1));
    bl.add("v_wire_index_min", PointCloud::Array(v0)); bl.add("v_wire_index_max", PointCloud::Array(v1));
    bl.add("w_wire_index_min", PointCloud::Array(w0)); bl.add("w_wire_index_max", PointCloud::Array(w1));

    std::vector<int> es, ed;
    std::vector<double> ew;
    const auto wmap = boost::get(boost::edge_weight, g);
    auto [ei, ee] = boost::edges(g);
    for (; ei != ee; ++ei) {
        es.push_back((int) boost::source(*ei, g));
        ed.push_back((int) boost::target(*ei, g));
        ew.push_back(wmap[*ei]);
    }

    auto& lpcs = src.local_pcs();
    lpcs.erase("graph_pc"); lpcs.erase("graph_blobs"); lpcs.erase("graph_edges");
    if (np == 0) return 0;   // no zero-row local cloud (cf. the empty steiner_pc guard below)
    lpcs.emplace("graph_pc", std::move(pc));
    lpcs.emplace("graph_blobs", std::move(bl));
    if (!es.empty()) {
        PointCloud::Dataset ed_ds;
        ed_ds.add("src", PointCloud::Array(es)); ed_ds.add("dst", PointCloud::Array(ed)); ed_ds.add("weight", PointCloud::Array(ew));
        lpcs.emplace("graph_edges", std::move(ed_ds));
    }
    return es.size();
}

Steiner::CreateSteinerGraph::CreateSteinerGraph()
    : Aux::Logger("CreateSteinerGraph", "clus")
{
}
Steiner::CreateSteinerGraph::~CreateSteinerGraph()
{
}


void Steiner::CreateSteinerGraph::configure(const WireCell::Configuration& cfg)
{
    m_grouping_name = get(cfg, "grouping", m_grouping_name);
    m_graph_name = get(cfg, "graph", m_graph_name);
    m_replace = get(cfg, "replace", m_replace);

    NeedDV::configure(cfg);
    NeedPCTS::configure(cfg);

    m_perf = get(cfg, "perf", m_perf);
    m_require_beam_flash = get(cfg, "require_beam_flash", m_require_beam_flash);
    m_beam_window_only = get(cfg, "beam_window_only", m_beam_window_only);
    m_beam_window_low = get(cfg, "beam_window_low", m_beam_window_low);
    m_beam_window_high = get(cfg, "beam_window_high", m_beam_window_high);
    // doc pdvd/39.  Absent key => empty => every cluster => byte-identical.
    if (cfg.isMember("skip_flags")) {
        m_skip_flags.clear();
        for (const auto& f : cfg["skip_flags"]) {
            m_skip_flags.push_back(f.asString());
        }
    }
    if (m_beam_window_only && !(m_beam_window_low < m_beam_window_high)) {
        log->warn("configure: beam_window_only set but the window is empty "
                  "([{}, {}) us) -- gate disabled, every cluster processed",
                  m_beam_window_low/units::us, m_beam_window_high/units::us);
    }
    m_grapher_config.dv = m_dv;
    m_grapher_config.pcts = m_pcts;
    m_grapher_config.perf = m_perf; // propagate perf flag into Grapher instances
    // doc pr/29 D1 / D12 -- Steiner terminal filter fidelity.  Both default to
    // the historical toolkit behaviour, so a config without these keys compiles
    // and runs bit-for-bit as before.
    m_grapher_config.terminal_wire_tol =
        get(cfg, "terminal_wire_tol", m_grapher_config.terminal_wire_tol);
    m_grapher_config.terminal_adjacent_slice =
        get(cfg, "terminal_adjacent_slice", m_grapher_config.terminal_adjacent_slice);
    if (m_grapher_config.terminal_wire_tol < 0) {
        log->warn("configure: terminal_wire_tol {} is negative -- that SHRINKS the "
                  "reference band; clamping to 0", m_grapher_config.terminal_wire_tol);
        m_grapher_config.terminal_wire_tol = 0;
    }
    // doc pr/29 D2 -- forward create_steiner_tree's disable_dead_mix_cell to
    // the edge-weight charge path.  Default false = the historical dropped
    // argument, so an unchanged config is bit-for-bit as before.
    m_grapher_config.edge_charge_forward_dead_mix =
        get(cfg, "edge_charge_forward_dead_mix", m_grapher_config.edge_charge_forward_dead_mix);
    // doc pdvd/25 M3: Steiner-terminal per-point charge floor (C++ default 4000 =
    // the prototype constant => byte-identical when the key is absent).
    m_grapher_config.terminal_charge_threshold =
        get(cfg, "terminal_charge_threshold", m_grapher_config.terminal_charge_threshold);
    // pr_ml doc 34 sec 8.18: the path filter reads the terminal's own wire plane and
    // an empty path tree is not close.  C++ default false = the historical path.
    m_grapher_config.path_filter_own_wpid =
        get(cfg, "path_filter_own_wpid", m_grapher_config.path_filter_own_wpid);
    if (m_grapher_config.path_filter_own_wpid) log->debug("configure: path_filter_own_wpid on");
    // pr_ml doc 36 sec 2.2, all three C++ default off: absent keys => nothing is opened, read or skipped => byte-identical.
    m_grapher_config.path_filter_skip = get(cfg, "path_filter_skip", m_grapher_config.path_filter_skip);
    if (m_grapher_config.path_filter_skip) log->info("configure: path_filter_skip on");
    m_terminals_inject_file = get(cfg, "terminals_inject_file", m_terminals_inject_file);
    if (!m_terminals_inject_file.empty()) {
        std::ifstream fin(m_terminals_inject_file);
        if (!fin) raise<IOError>("CreateSteinerGraph: cannot read terminals_inject_file %s", m_terminals_inject_file);
        m_terminal_injection = parse_terminal_injection(fin);
        log->info("configure: terminals_inject_file {}: {} clusters", m_terminals_inject_file, m_terminal_injection.size());
    }
    m_terminals_dump_file = get(cfg, "terminals_dump_file", m_terminals_dump_file);
    if (!m_terminals_dump_file.empty()) {
        m_terminals_dump = std::make_shared<std::ofstream>(m_terminals_dump_file);
        if (!*m_terminals_dump) raise<IOError>("CreateSteinerGraph: cannot write terminals_dump_file %s", m_terminals_dump_file);
        log->info("configure: terminals_dump_file {}", m_terminals_dump_file);
    }
    // pr_ml doc 71: C++ default false; absent key => no cloud is built or attached => byte-identical.
    m_graph_export = get(cfg, "graph_export", m_graph_export);
    if (m_graph_export) log->info("configure: graph_export on (graph_pc, graph_blobs, graph_edges on each processed cluster)");
    // pr_ml doc 87b O180: C++ default false; absent key => nothing is read, erased or skipped => byte-identical.
    m_reuse_steiner = get(cfg, "reuse_steiner", m_reuse_steiner);
    if (m_reuse_steiner) log->info("configure: reuse_steiner on (steiner_graph from carried steiner_pc + steiner_edges; retile skipped there)");
    // doc pdvd/37 R1: cross-blob minimum-separation thinning of the terminal
    // set, in the WCT system of units.  C++ default 0 = no thinning, so a
    // config without the key runs bit-for-bit as before.
    m_grapher_config.terminal_min_separation =
        get(cfg, "terminal_min_separation", m_grapher_config.terminal_min_separation);
    if (m_grapher_config.terminal_min_separation < 0) {
        log->warn("configure: terminal_min_separation {} cm is negative -- thinning "
                  "disabled", m_grapher_config.terminal_min_separation / units::cm);
        m_grapher_config.terminal_min_separation = 0;
    }
    // doc pdvd/114: blank-plane admission policy for the Steiner terminal
    // candidates (SteinerBlankPlane.h).  C++ default "wcp" = no policy, so a
    // config without the key runs bit-for-bit as before.  A typo is refused
    // here rather than silently running the legacy path.
    m_grapher_config.terminal_blank_plane_mode =
        get<std::string>(cfg, "terminal_blank_plane_mode", m_grapher_config.terminal_blank_plane_mode);
    {
        Steiner::BlankPlaneMode bpm;
        if (!Steiner::parse_blank_plane_mode(m_grapher_config.terminal_blank_plane_mode, bpm)) {
            raise<ValueError>("CreateSteinerGraph: unknown terminal_blank_plane_mode '%s' "
                              "(wcp | prefer3 | nearby | prefer3+nearby)",
                              m_grapher_config.terminal_blank_plane_mode.c_str());
        }
    }
    m_grapher_config.terminal_blank_plane_radius =
        get(cfg, "terminal_blank_plane_radius", m_grapher_config.terminal_blank_plane_radius);
    // doc pdvd/115: charge-aware pricing of the Steiner BASE graph before the
    // Voronoi step (SteinerBaseWeight.h).  C++ default 0 = no pricing, so a
    // config without the key runs bit-for-bit as before.  A negative alpha
    // and an unknown scope are refused rather than silently mapped.
    m_grapher_config.base_weight_blank_alpha =
        get(cfg, "base_weight_blank_alpha", m_grapher_config.base_weight_blank_alpha);
    if (m_grapher_config.base_weight_blank_alpha < 0) {
        raise<ValueError>("CreateSteinerGraph: base_weight_blank_alpha %g is negative (0 = off)",
                          m_grapher_config.base_weight_blank_alpha);
    }
    m_grapher_config.base_weight_scope =
        get<std::string>(cfg, "base_weight_scope", m_grapher_config.base_weight_scope);
    {
        Steiner::BaseWeightScope bws;
        if (!Steiner::parse_base_weight_scope(m_grapher_config.base_weight_scope, bws)) {
            raise<ValueError>("CreateSteinerGraph: unknown base_weight_scope '%s' (tree | tree+path)",
                              m_grapher_config.base_weight_scope.c_str());
        }
    }
    m_ctpc_3d_support_cm = get(cfg, "ctpc_3d_support_cm", m_ctpc_3d_support_cm);   // doc pdvd/140 sec 3
    if (m_ctpc_3d_support_cm < 0) {
        raise<ValueError>("CreateSteinerGraph: ctpc_3d_support_cm %g is negative (0 = off)", m_ctpc_3d_support_cm);
    }
    m_ctpc_3d_support_scope = get<std::string>(cfg, "ctpc_3d_support_scope", m_ctpc_3d_support_scope);   // doc pdvd/141 sec 2
    if (m_ctpc_3d_support_scope != "both" && m_ctpc_3d_support_scope != "retile" && m_ctpc_3d_support_scope != "steiner") {
        raise<ValueError>("CreateSteinerGraph: unknown ctpc_3d_support_scope '%s' (both | retile | steiner)",
                          m_ctpc_3d_support_scope.c_str());
    }
    m_ref_bridge_3d_support_cm = get(cfg, "ref_bridge_3d_support_cm", m_ref_bridge_3d_support_cm);   // doc pdvd/141 sec 4
    m_ref_bridge_3d_exempt_pts = get(cfg, "ref_bridge_3d_exempt_pts", m_ref_bridge_3d_exempt_pts);
    if (m_ref_bridge_3d_support_cm < 0 || m_ref_bridge_3d_exempt_pts < 0) {
        raise<ValueError>("CreateSteinerGraph: ref_bridge_3d_support_cm %g / ref_bridge_3d_exempt_pts %d negative (0 = off / no exemption)",
                          m_ref_bridge_3d_support_cm, m_ref_bridge_3d_exempt_pts);
    }
    const std::string retiler_tn = get<std::string>(cfg, "retiler", "RetileCluster");
    m_grapher_config.retile = Factory::find_tn<IPCTreeMutate>(retiler_tn);
}

Configuration Steiner::CreateSteinerGraph::default_configuration() const
{
    Configuration cfg;
    // Build the Steiner graph for clusters in this grouping.
    cfg["grouping"] = m_grouping_name;
    // Name of the resulting graph on the cluster
    cfg["graph"] = m_graph_name;
    // If true, replace any pre-existing graph with that name, else do
    // nothing if one already exists.
    cfg["replace"] = m_replace;
    // If true, print per-step timing to stdout.
    cfg["perf"] = m_perf;
    // If true (uBooNE) only beam_flash-flagged clusters are processed; false
    // (post-QL-matching detectors without that flag) processes every
    // scope-passing cluster, mains recognized by their main_cluster flag.
    cfg["require_beam_flash"] = m_require_beam_flash;
    // If true, process only the beam-coincident bundle: clusters whose
    // matched flash time (cluster_t0) is in [beam_window_low,
    // beam_window_high) plus the companions sharing their matched_flash_gid.
    // Default false = every cluster, i.e. legacy behavior; the window is also
    // ignored when low >= high.
    cfg["beam_window_only"] = m_beam_window_only;
    cfg["beam_window_low"] = m_beam_window_low;
    cfg["beam_window_high"] = m_beam_window_high;
    // doc pdvd/39: cluster flags that skip the build entirely (e.g. ["TGM"]).
    // Empty = every cluster, i.e. legacy behavior.
    cfg["skip_flags"] = Json::arrayValue;
    for (const auto& f : m_skip_flags) cfg["skip_flags"].append(f);
    // doc pr/29 D1: wire slack, in wires, for the Steiner terminal filter ONLY
    // (the prototype uses 1 there and 0 in get_extreme_wcps).  0 = legacy.
    cfg["terminal_wire_tol"] = m_grapher_config.terminal_wire_tol;
    cfg["terminal_charge_threshold"] = m_grapher_config.terminal_charge_threshold;
    // doc pdvd/37 R1: minimum spacing enforced across blob boundaries on the
    // terminal set, before the extreme points are added.  0 = legacy (none).
    cfg["terminal_min_separation"] = m_grapher_config.terminal_min_separation;
    // pr_ml doc 34 sec 8.18: false = the historical path filter.
    cfg["path_filter_own_wpid"] = m_grapher_config.path_filter_own_wpid;
    cfg["path_filter_skip"] = m_grapher_config.path_filter_skip;
    cfg["terminals_inject_file"] = m_terminals_inject_file;
    cfg["terminals_dump_file"] = m_terminals_dump_file;
    cfg["graph_export"] = m_graph_export;   // pr_ml doc 71; false = nothing attached
    cfg["reuse_steiner"] = m_reuse_steiner;   // pr_ml doc 87b O180; false = nothing read or skipped
    // doc pr/29 D12: step the terminal filter's adjacent-slice lookup by the
    // face's ticks-per-slice instead of by 1.  The map is tick-keyed, so the
    // legacy step of 1 never matches and the fallback is dead.  false = legacy.
    cfg["terminal_adjacent_slice"] = m_grapher_config.terminal_adjacent_slice;
    // doc pr/29 D2: honour the caller's disable_dead_mix_cell when weighting
    // steiner edges (the prototype does; the toolkit dropped the argument and
    // always used true).  false = legacy.
    cfg["edge_charge_forward_dead_mix"] = m_grapher_config.edge_charge_forward_dead_mix;
    // doc pdvd/114: blank-plane admission policy for the terminal candidates
    // ("wcp" | "prefer3" | "nearby" | "prefer3+nearby") and the nearby radius.
    // "wcp" / 0 = legacy.
    cfg["terminal_blank_plane_mode"] = m_grapher_config.terminal_blank_plane_mode;
    cfg["terminal_blank_plane_radius"] = m_grapher_config.terminal_blank_plane_radius;
    // doc pdvd/115: pricing of the base graph before the Voronoi step, per
    // zero-charge plane at the edge endpoints (0 = legacy, none), and whether
    // the priced length also enters the reduced graph ("tree" | "tree+path").
    cfg["base_weight_blank_alpha"] = m_grapher_config.base_weight_blank_alpha;
    cfg["base_weight_scope"] = m_grapher_config.base_weight_scope;
    cfg["ctpc_3d_support_cm"] = m_ctpc_3d_support_cm;   // doc pdvd/140 sec 3: 0 = off
    cfg["ctpc_3d_support_scope"] = m_ctpc_3d_support_scope;   // doc pdvd/141 sec 2: both | retile | steiner
    cfg["ref_bridge_3d_support_cm"] = m_ref_bridge_3d_support_cm;   // doc pdvd/141 sec 4: 0 = off
    cfg["ref_bridge_3d_exempt_pts"] = m_ref_bridge_3d_exempt_pts;

    return cfg;
}


void Steiner::CreateSteinerGraph::visit(Ensemble& ensemble) const
{
    using Clock = std::chrono::steady_clock;
    using MS = std::chrono::duration<double, std::milli>;
    auto t_visit_start = Clock::now();
    auto t0 = Clock::now();

    auto& grouping = *ensemble.with_name(m_grouping_name).at(0);
    
    // Container to hold clusters after the initial filter
    std::vector<Cluster*> filtered_clusters;

    Cluster* main_cluster = nullptr;
    size_t n_skipped_by_flag = 0;

    for (auto* cluster : grouping.children()) {
        // check scope
        auto& default_scope = cluster->get_default_scope();
        auto& raw_scope = cluster->get_raw_scope();
        // if scope is not raw, apply filter ...
        if (default_scope.hash()!=raw_scope.hash() && (!cluster->get_scope_filter(default_scope)) ) continue;

        // doc pdvd/39: drop clusters an earlier visitor already tagged.  The
        // surviving vector stays a subsequence of the ungated one, so the
        // processing order of the kept clusters is unchanged.  Empty
        // m_skip_flags (the default) never enters the loop body.
        {
            bool skip = false;
            for (const auto& f : m_skip_flags) {
                if (cluster->get_flag(f)) { skip = true; break; }
            }
            if (skip) { ++n_skipped_by_flag; continue; }
        }

        if (m_require_beam_flash) {
            if (cluster->get_flag(Flags::beam_flash)){
                filtered_clusters.push_back(cluster);
                if (cluster->get_flag(Flags::main_cluster)) {
                    main_cluster = cluster;
                }
            }
        }
        else {
            filtered_clusters.push_back(cluster);
        }
    }

    if (!m_skip_flags.empty()) {
        std::string flags_str;
        for (const auto& f : m_skip_flags) {
            if (!flags_str.empty()) flags_str += ",";
            flags_str += f;
        }
        SPDLOG_LOGGER_INFO(log, "CreateSteinerGraph: skip_flags [{}]: skipped {} cluster(s), {} remain",
                           flags_str, n_skipped_by_flag, filtered_clusters.size());
    }

    // Beam-window gate: keep only the beam-coincident bundle(s) -- the main
    // clusters whose matched flash time (cluster_t0) lies in [low, high) plus
    // the companions sharing their matched_flash_gid (the same pairing rule
    // TaggerCheckSTM uses).  The downstream taggers carry the same gate, so
    // the clusters dropped here are exactly the ones no tagger evaluates.
    // The surviving vector is a subsequence of the ungated one, so the
    // processing order of the kept clusters is unchanged; the gid set is keyed
    // by int, never by pointer.
    if (m_beam_window_only && m_beam_window_low < m_beam_window_high) {
        auto in_window = [this](const Cluster* c) {
            const double t0 = c->get_cluster_t0();
            return t0 >= m_beam_window_low && t0 < m_beam_window_high;
        };
        std::unordered_set<int> beam_gids;
        size_t n_main_in = 0;
        for (auto* cluster : filtered_clusters) {
            if (!cluster->get_flag(Flags::main_cluster)) continue;
            if (!in_window(cluster)) continue;
            ++n_main_in;
            const int gid = cluster->get_scalar<int>("matched_flash_gid", -1);
            if (gid >= 0) beam_gids.insert(gid);
        }
        std::vector<Cluster*> beam_clusters;
        for (auto* cluster : filtered_clusters) {
            const int gid = cluster->get_scalar<int>("matched_flash_gid", -1);
            const bool companion = !cluster->get_flag(Flags::main_cluster)
                && gid >= 0 && beam_gids.count(gid) > 0;
            if (in_window(cluster) || companion) beam_clusters.push_back(cluster);
        }
        SPDLOG_LOGGER_INFO(log, "CreateSteinerGraph: beam_window_only [{:.3f}, {:.3f}) us: kept {} of {} cluster(s) ({} in-window main(s), {} flash group(s))",
                           m_beam_window_low/units::us, m_beam_window_high/units::us,
                           beam_clusters.size(), filtered_clusters.size(), n_main_in, beam_gids.size());
        filtered_clusters.swap(beam_clusters);
        // In require_beam_flash mode the single main is tracked separately; it
        // must not survive the swap if the gate dropped it.
        if (main_cluster
            && std::find(filtered_clusters.begin(), filtered_clusters.end(), main_cluster)
               == filtered_clusters.end()) {
            main_cluster = nullptr;
        }
    }

    SPDLOG_LOGGER_TRACE(log, "CreateSteinerGraph: {} clusters with beam_flash flag. main={}", filtered_clusters.size(), main_cluster ? main_cluster->ident() : -1);
    if (m_perf) SPDLOG_LOGGER_TRACE(log, "CreateSteinerGraph timing: filter clusters took {} ms", MS(Clock::now() - t0).count());

    // pr_ml doc 87b O180: counts for the reuse_steiner INFO line (printed only when the knob is on).
    size_t n_reused = 0, n_rebuilt = 0, n_refused = 0;

    // Helper that runs the full retile→graph→Steiner pipeline for one cluster.
    // `src` is the cluster to retile; `ref` is the reference cluster used for
    // find_graph, create_steiner_tree, and the final graph transfer.
    // For the main cluster src==ref; for associated clusters src==ref as well
    // (retiled copy is a fresh child, but the graph is seeded from the same
    // cluster and transferred back to it).
    // `is_main` triggers the extra kd_steiner_knn probe done only for the main
    // cluster.  Returns true if a steiner_graph was successfully produced.
    auto process_cluster_steiner = [&](Cluster* src, bool is_main) -> bool {
        // doc pdvd/140 sec 3: the 3D support radius lives on the grouping only while this cluster is processed: the
        // retile's internal ctpc_ref_pid graph, the base graph below and the env-gated dump rebuild; reset on every exit.
        // doc pdvd/141 sec 2: ctpc_3d_support_scope splits that span: r_retile is on the grouping from here to the end
        // of the retile, r_steiner from there on ("both": the two are equal and nothing changes mid-way).
        // doc pdvd/141 sec 4: the reference-bridge 3D test is set for the Steiner part only and reset with it.
        const double r_sup3d = m_ctpc_3d_support_cm * units::cm;
        const double r_retile = (m_ctpc_3d_support_scope != "steiner") ? r_sup3d : 0.0;
        const double r_steiner = (m_ctpc_3d_support_scope != "retile") ? r_sup3d : 0.0;
        const double r_refb = m_ref_bridge_3d_support_cm * units::cm;
        struct Sup3dScope {
            Grouping& g; const bool on; const bool refb;
            Sup3dScope(Grouping& gg, double r, bool any, bool rb) : g(gg), on(any), refb(rb) { if (on) g.set_ctpc_3d_support(r); }
            ~Sup3dScope() { if (on) g.set_ctpc_3d_support(0); if (refb) g.set_ref_bridge_3d_support(0, 0); }
        } sup3d_scope(grouping, r_retile, r_sup3d > 0, r_refb > 0);
        const std::string tag = is_main
            ? std::string("main ") + std::to_string(src->ident())
            : std::string("assoc ") + std::to_string(src->get_cluster_id());

        // replace=false (doc pr/23 second pass): keep an existing
        // steiner_graph untouched.  Rebuilding would give_graph()
        // (erase+emplace) the store node and dangle every GraphAlgorithms
        // handed out since it was built -- the tagger-stage STM fit caches
        // one, and the dangling reference aborts the neutrino PR
        // (garbage num_vertices, SBND evts 54095/163543).  m_replace
        // defaults true = the historical always-rebuild path, so configs
        // without the key are byte-identical.
        if (!m_replace && src->has_graph("steiner_graph")) {
            SPDLOG_LOGGER_TRACE(log, "CreateSteinerGraph: [{}] keeping existing steiner_graph (replace=false)", tag);
            return true;
        }

        // pr_ml doc 87b O180 / O192 (reuse_steiner, default off): the input tree's steiner_pc + steiner_edges, carried onto this
        // cluster by ClusteringSwitchScope's carry_steiner, stand in for the retile + Steiner build.  SDCC's tree check (O192)
        // found P1's own build equal to the stored products, byte for byte, on every PD-HD / PD-VD / SBND cluster; FD keeps
        // rebuilding (O185) by leaving both knobs off there.
        if (m_reuse_steiner) {
            auto& lpcs = src->local_pcs();
            const auto ip = lpcs.find("steiner_pc");
            const auto ie = lpcs.find("steiner_edges");
            std::string why;
            if (ip == lpcs.end() || ie == lpcs.end()) why = "no carried steiner_pc + steiner_edges";
            const size_t nrows = why.empty() ? ip->second.size_major() : 0;
            if (why.empty() && nrows == 0) why = "empty steiner_pc";
            const auto asrc = why.empty() ? ie->second.get("src") : nullptr;
            const auto adst = why.empty() ? ie->second.get("dst") : nullptr;
            const auto awgt = why.empty() ? ie->second.get("weight") : nullptr;
            if (why.empty() && (!asrc || !adst || !awgt)) why = "steiner_edges lacks src / dst / weight";
            if (why.empty() && !(asrc->is_type<int>() && adst->is_type<int>() && awgt->is_type<double>()))
                why = "steiner_edges dtypes are not int / int / double";
            if (why.empty()) {
                // SteinerTruthLabeler writes src / dst / weight in boost::edges order (SteinerTruthLabeler.cxx:221-230); for this
                // undirected vecS/vecS graph that is the m_edges insertion order, with each edge's add_edge arguments as source and
                // target.  Replaying add_edge row by row on a graph_type(nrows) therefore gives the same m_edges order, the same
                // out-edge order at every vertex, the same orientation and bit-equal float64 weights as the input build
                // (SteinerGrapher.cxx:1810-1848 and :1595-1655).  Vertex i == row i of steiner_pc; never max index + 1.
                const auto s = asrc->elements<int>();
                const auto d = adst->elements<int>();
                const auto w = awgt->elements<double>();
                if (d.size() != s.size() || w.size() != s.size()) why = "steiner_edges columns differ in length";
                bool in_range = why.empty();
                for (size_t r = 0; r < s.size() && in_range; ++r) {
                    in_range = s[r] >= 0 && d[r] >= 0 && size_t(s[r]) < nrows && size_t(d[r]) < nrows;
                }
                if (why.empty() && !in_range) why = "an edge end is outside steiner_pc's rows";
                if (why.empty()) {
                    Graphs::Weighted::graph_type g(nrows);
                    for (size_t r = 0; r < s.size(); ++r) boost::add_edge(size_t(s[r]), size_t(d[r]), w[r], g);
                    // Not written back: the tree writer serialises every local cloud (TensorDMpointtree.cxx:82-103), so carried
                    // edges / truth would become new output members.  give_graph before any GraphAlgorithms of steiner_graph
                    // exists (a GA holds a const Graph&); nothing has built one yet at this point.
                    lpcs.erase("steiner_edges");
                    lpcs.erase("steiner_truth");
                    src->give_graph("steiner_graph", std::move(g));
                    // The retile builds src's basic_pid graph (improvecluster_2.cxx:364-385), which sets src's excluded_points as a
                    // side effect (connect_graph.cxx:284); TrackFitting (:3209-3211) and clustering_points read the graph and
                    // get_two_boundary_wcps reads excluded_points.  The same make_graph_basic_pid build, at the same point in the
                    // cluster order, gives the same graph, the same excluded set and a GraphAlgorithms with empty caches.
                    (void) src->graph_algorithms("basic_pid");
                    // Skipped for a reused cluster: the terminal dump line, graph_export (graph_pc / graph_blobs / graph_edges need
                    // the retiled copy) and the main-cluster probe (all its results are void; the steiner kd is then built
                    // lazily from the same rows).
                    ++n_reused;
                    SPDLOG_LOGGER_DEBUG(log, "CreateSteinerGraph [{}]: reuse_steiner: {} rows, {} edges from the input tree", tag, nrows, s.size());
                    return true;
                }
            }
            // Fall back to the build.  Erase any carried cloud first: transfer_pc inserts by name and keeps an existing cloud
            // (std::map::insert of a node handle), which would pair the new graph with the old cloud (o180_review.md sec 3c).
            // No steiner kd exists yet (first built by the main probe below or by the fit), so no cache is stale.
            if (ip != lpcs.end() || ie != lpcs.end()) ++n_refused;
            lpcs.erase("steiner_pc");
            lpcs.erase("steiner_edges");
            lpcs.erase("steiner_truth");
            ++n_rebuilt;
            SPDLOG_LOGGER_DEBUG(log, "CreateSteinerGraph [{}]: reuse_steiner: rebuild ({})", tag, why);
        }

        t0 = Clock::now();
        auto new_node = m_grapher_config.retile->mutate(*src->node());
        auto new_cluster_1 = new_node->value.facade<Cluster>();
        auto& new_cluster = grouping.make_child();
        new_cluster.take_children(*new_cluster_1);
        new_cluster.from(*src);
        // doc pdvd/25 M3: an EMPTY retiled cluster (PDVD run 039252 evt 4)
        // cannot be path-found (get_two_boundary_wcps / closest point on zero
        // points); treat it like the no-steiner_graph case below.
        if (new_cluster.npoints() == 0) {
            SPDLOG_LOGGER_WARN(log, "CreateSteinerGraph: retiled cluster for {} has no points, skipping", tag);
            auto* empty_ptr = &new_cluster;
            grouping.destroy_child(empty_ptr, true);
            return false;
        }
        if (m_perf) SPDLOG_LOGGER_TRACE(log, "CreateSteinerGraph timing: [{}] retile->mutate took {} ms", tag, MS(Clock::now() - t0).count());

        if (r_steiner != r_retile) grouping.set_ctpc_3d_support(r_steiner);   // doc pdvd/141 sec 2 (never true for "both")
        if (r_refb > 0) grouping.set_ref_bridge_3d_support(r_refb, m_ref_bridge_3d_exempt_pts);   // doc pdvd/141 sec 4
        t0 = Clock::now();
        new_cluster.find_graph("ctpc_ref_pid", *src, m_dv, m_pcts);
        if (m_perf) SPDLOG_LOGGER_TRACE(log, "CreateSteinerGraph timing: [{}] find_graph(ctpc_ref_pid) took {} ms", tag, MS(Clock::now() - t0).count());

        t0 = Clock::now();
        Steiner::Grapher sg(new_cluster, m_grapher_config, log);
        if (m_perf) SPDLOG_LOGGER_TRACE(log, "CreateSteinerGraph timing: [{}] Grapher construction took {} ms", tag, MS(Clock::now() - t0).count());
        if (m_terminals_dump || !m_terminal_injection.empty()) {   // pr_ml doc 36 sec 2.2
            const int tkey = src->get_cluster_id();
            const auto inj = m_terminal_injection.find(tkey);
            sg.set_terminal_io(inj == m_terminal_injection.end() ? nullptr : &inj->second, m_terminals_dump.get(), tkey);
            if (m_terminals_dump) {
                *m_terminals_dump << "C " << tkey << ' ' << src->ident() << ' ' << (is_main ? 1 : 0) << ' ' << new_cluster.npoints() << '\n';
            }
        }

        auto& graph = sg.get_graph("ctpc_ref_pid");
        SPDLOG_LOGGER_TRACE(log, "CreateSteinerGraph [{}]: ctpc_ref_pid with {} vertices and {} edges.", tag, boost::num_vertices(graph), boost::num_edges(graph));

        t0 = Clock::now();
        sg.establish_same_blob_steiner_edges("ctpc_ref_pid", false);
        if (m_perf) SPDLOG_LOGGER_TRACE(log, "CreateSteinerGraph timing: [{}] establish_same_blob_steiner_edges took {} ms", tag, MS(Clock::now() - t0).count());
        SPDLOG_LOGGER_TRACE(log, "CreateSteinerGraph [{}]: ctpc_ref_pid with {} vertices and {} edges.", tag, boost::num_vertices(graph), boost::num_edges(graph));

        t0 = Clock::now();
        auto pair_points = new_cluster.get_two_boundary_wcps();
        if (m_perf) SPDLOG_LOGGER_TRACE(log, "CreateSteinerGraph timing: [{}] get_two_boundary_wcps took {} ms", tag, MS(Clock::now() - t0).count());
        SPDLOG_LOGGER_TRACE(log, "CreateSteinerGraph [{}]: {} {} {} | {} {} {}", tag,
            pair_points.first.x(), pair_points.first.y(), pair_points.first.z(),
            pair_points.second.x(), pair_points.second.y(), pair_points.second.z());

        t0 = Clock::now();
        auto first_index  = new_cluster.get_closest_point_index(pair_points.first);
        auto second_index = new_cluster.get_closest_point_index(pair_points.second);
        std::vector<size_t> path_point_indices = new_cluster.graph_algorithms("ctpc_ref_pid").shortest_path(first_index, second_index);
        if (m_perf) SPDLOG_LOGGER_TRACE(log, "CreateSteinerGraph timing: [{}] shortest_path took {} ms", tag, MS(Clock::now() - t0).count());
        SPDLOG_LOGGER_TRACE(log, "CreateSteinerGraph [{}]: {} {} # of points along path: {}", tag, first_index, second_index, path_point_indices.size());

        t0 = Clock::now();
        sg.remove_same_blob_steiner_edges("ctpc_ref_pid");
        if (m_perf) SPDLOG_LOGGER_TRACE(log, "CreateSteinerGraph timing: [{}] remove_same_blob_steiner_edges took {} ms", tag, MS(Clock::now() - t0).count());
        SPDLOG_LOGGER_TRACE(log, "CreateSteinerGraph [{}]: ctpc_ref_pid with {} vertices and {} edges.", tag, boost::num_vertices(graph), boost::num_edges(graph));

        // pr_ml doc 71: before create_steiner_tree, so a cluster whose tree comes out empty still carries its cloud and base graph.
        if (m_graph_export) {
            const auto ne = export_graph_clouds(*src, new_cluster, graph);
            log->debug("CreateSteinerGraph [{}]: graph_export {} points, {} edges", tag, new_cluster.npoints(), ne);
        }

        t0 = Clock::now();
        sg.create_steiner_tree(src, path_point_indices, "ctpc_ref_pid", "steiner_graph", false, "steiner_pc");
        if (m_perf) SPDLOG_LOGGER_TRACE(log, "CreateSteinerGraph timing: [{}] create_steiner_tree took {} ms", tag, MS(Clock::now() - t0).count());

        auto* new_cluster_ptr = &new_cluster;
        if (!new_cluster.has_graph("steiner_graph")) {
            SPDLOG_LOGGER_WARN(log, "CreateSteinerGraph: create_steiner_tree produced no steiner_graph for {}, skipping transfer", tag);
            // Fall through: for the main cluster, still process associated clusters.
            grouping.destroy_child(new_cluster_ptr, true);
            return false;
        }

        const auto& steiner_point_cloud = sg.get_point_cloud("steiner_pc");
        // A degenerate cluster can yield an EMPTY steiner point cloud (zero
        // points; SBND MC evt 11).  Transferring it would hang a
        // schema-deviant "steiner_pc" local PC on the real cluster, which the
        // pctree serializer rejects (Dataset::append: missing keys) -- treat
        // it like the no-steiner_graph case above: skip the transfer, leaving
        // the cluster without steiner products (all consumers guard on that).
        if (steiner_point_cloud.size_major() == 0) {
            SPDLOG_LOGGER_WARN(log, "CreateSteinerGraph: empty steiner_pc for {}, skipping transfer", tag);
            grouping.destroy_child(new_cluster_ptr, true);
            return false;
        }
        const auto& steiner_graph       = sg.get_graph("steiner_graph");
        auto& flag_terminals = sg.get_flag_steiner_terminal();
        size_t num_true_terminals = std::count(flag_terminals.begin(), flag_terminals.end(), true);
        SPDLOG_LOGGER_TRACE(log, "CreateSteinerGraph [{}]: steiner_graph with {} vertices and {} edges. {} {} {}", tag,
            boost::num_vertices(steiner_graph), boost::num_edges(steiner_graph),
            steiner_point_cloud.size(), flag_terminals.size(), num_true_terminals);

        t0 = Clock::now();
        Steiner::Grapher ref_sg(*src, m_grapher_config, log);
        ref_sg.transfer_pc(sg, "steiner_pc", "steiner_pc");
        ref_sg.transfer_graph(sg, "steiner_graph", "steiner_graph");
        if (m_perf) SPDLOG_LOGGER_TRACE(log, "CreateSteinerGraph timing: [{}] transfer_pc/graph took {} ms", tag, MS(Clock::now() - t0).count());

        if (is_main) {
            // Extra probe done only for the main cluster.  Non-fatal: a main
            // cluster yielding an EMPTY steiner point cloud (SBND MC evt 11)
            // has nothing to probe -- warn and continue rather than letting
            // the empty-cloud throw kill the job.
            try {
                (void)src->get_two_boundary_steiner_graph_idx("steiner_graph", "steiner_pc", false);
                auto kd_results = src->kd_steiner_knn(1, pair_points.first);
                (void)src->kd_steiner_points(kd_results);
            } catch (const std::exception& e) {
                SPDLOG_LOGGER_WARN(log, "CreateSteinerGraph [{}]: boundary probe skipped: {}", tag, e.what());
            }
        }

        // pdvd doc 130 phase 3 (ImproveCluster_2 retile_deghost): the retiler
        // tags the source cluster when its copy holds the deghosted cells; the
        // copy's blobs then REPLACE the source's (ClusteringBeamDeghost's
        // recipe: points already T0-corrected by the retiler, old blobs
        // destroyed, cells moved node-wise, caches dropped).  The graphs built
        // over the old points go with them; steiner_graph indexes steiner_pc
        // and stays.  No tag (every production retiler) = nothing here.
        if (src->get_scalar<int>("retile_deghost_writeback", 0) == 1) {
            const std::vector<Blob*> old = src->children();
            const std::vector<Blob*> cells = new_cluster.children();
            // The cells must carry the arrays the cluster's blobs carry (x_t0cor etc. come from the retiler's
            // T0 correction, which runs only when the default scope is the corrected one): a pipeline without
            // switch_scope would otherwise leave this cluster's blobs schema-deviant from the others' and the
            // point-tree serialisation refuses the mix (sim 900129/26208).  Then the cluster keeps its blobs.
            auto pc_keys = [](const Blob* b) {
                std::set<std::string> ks;
                auto it = b->node()->value.local_pcs().find("3d");
                if (it != b->node()->value.local_pcs().end()) for (const auto& k : it->second.keys()) ks.insert(k);
                return ks;
            };
            if (!old.empty() && !cells.empty() && pc_keys(old.front()) != pc_keys(cells.front())) {
                SPDLOG_LOGGER_WARN(log, "CreateSteinerGraph [{}]: retile_deghost write-back skipped: the cells' 3d arrays differ "
                                   "from the cluster's blobs' (no T0 correction in this pipeline?)", tag);
                src->set_scalar<int>("retile_deghost_writeback", 3);
            }
            else {
            const size_t n_old = old.size();
            for (Blob* b : old) src->destroy_child(b);
            src->local_pcs().erase("perblob");
            for (Blob* b : cells) {
                auto node = new_cluster.remove_child(*b);
                src->node()->insert(std::move(node));
            }
            std::vector<std::string> stale;
            for (const auto& [name, gr] : src->graph_store()) {
                if (name != "steiner_graph") stale.push_back(name);
            }
            for (const auto& name : stale) {
                (void) src->take_graph(name);
                src->remove_graph_algorithms(name);
            }
            src->invalidate_cache();
            src->set_scalar<int>("retile_deghost_writeback", 2);
            SPDLOG_LOGGER_INFO(log, "CreateSteinerGraph [{}]: retile_deghost write-back: blobs {} -> {}, points {}, graphs dropped {}",
                               tag, n_old, cells.size(), src->npoints(), stale.size());
            }
        }

        t0 = Clock::now();
        grouping.destroy_child(new_cluster_ptr, true);
        if (m_perf) SPDLOG_LOGGER_TRACE(log, "CreateSteinerGraph timing: [{}] destroy_child took {} ms", tag, MS(Clock::now() - t0).count());
        return true;
    };

    if (m_grapher_config.retile) {
        if (m_require_beam_flash) {
            if (main_cluster != nullptr) {
                process_cluster_steiner(main_cluster, /*is_main=*/true);
            }

            // Associated (non-main) beam_flash clusters.
            for (auto* cluster : filtered_clusters) {
                if (cluster == main_cluster) continue;
                process_cluster_steiner(cluster, /*is_main=*/false);
            }
        }
        else {
            // One matched main cluster per flash bundle: each gets the main
            // treatment; associated/unflagged clusters the light one.
            for (auto* cluster : filtered_clusters) {
                process_cluster_steiner(cluster, cluster->get_flag(Flags::main_cluster));
            }
        }
    }

    // pr_ml doc 87b O180: a cluster this stage did not process (scope filter, skip_flags, beam window, no retiler) may still carry
    // the input's clouds; drop them so the output gains no member.  A processed cluster that kept steiner_pc has a steiner_graph;
    // one without a graph never got steiner_pc from the build (both transfers are skipped together), so steiner_pc without
    // steiner_graph can only be a carried leftover.  grouping.children() is the tree-ordered vector, never pointer-keyed.
    if (m_reuse_steiner) {
        size_t n_dropped = 0;
        for (auto* cluster : grouping.children()) {
            auto& lpcs = cluster->local_pcs();
            n_dropped += lpcs.erase("steiner_edges") + lpcs.erase("steiner_truth");
            if (!cluster->has_graph("steiner_graph")) n_dropped += lpcs.erase("steiner_pc");
        }
        SPDLOG_LOGGER_INFO(log, "CreateSteinerGraph: reuse_steiner: reused {}, rebuilt {} (carried products refused on {}), "
                           "carried clouds dropped from unprocessed clusters {}", n_reused, n_rebuilt, n_refused, n_dropped);
    }

    if (m_terminals_dump) m_terminals_dump->flush();
    if (m_perf) SPDLOG_LOGGER_TRACE(log, "CreateSteinerGraph timing: visit() TOTAL took {} ms", MS(Clock::now() - t_visit_start).count());

}
