// Fork-by-duplication of UbooneMagnifyTrackingVisitor for the SBND
// neutrino-PR chain (see the header for the fork rationale and deltas).
// Structure and tree schema deliberately track the uBooNE original; the
// two-TPC channel scheme is copied from PdvdMagnifyTrackingVisitor.

#include "WireCellRoot/PdvdPrMagnifyTrackingVisitor.h"
#include "WireCellRoot/ParticleTrees.h"
#include "WireCellRoot/ShowerTrees.h"   // pr_ml doc 92 O825
#include "WireCellRoot/ChannelFraction.h"   // pr_ml doc 117: rec_fraction_sense
#include "WireCellClus/PrSegmentId.h"   // pr_ml O352
#include "WireCellRoot/UbooneMagnifyTrackingVisitor.h"  // WCPointTree

#include <algorithm>
#include <cmath>
#include <set>
#include <tuple>

#include "TFile.h"
#include "TTree.h"

#include "WireCellUtil/BuildConfig.h"      // WIRECELL_VERSION (pr_ml doc 92, O796)
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/String.h"
#include "WireCellUtil/Units.h"
#include "WireCellClus/TrackFitting.h"
#include "WireCellClus/Facade_Grouping.h"
#include "WireCellClus/ClusteringFuncs.h"
#include "WireCellClus/PRGraph.h"
#include "WireCellClus/PRVertex.h"
#include "WireCellClus/PRSegment.h"
#include "WireCellClus/PRShower.h"   // PR::ClusterPtrCmp / ClusterPtrSet

#include <boost/graph/graph_traits.hpp>

WIRECELL_FACTORY(PdvdPrMagnifyTrackingVisitor, WireCell::Root::PdvdPrMagnifyTrackingVisitor,
                 WireCell::IConfigurable, WireCell::Clus::IEnsembleVisitor)

using namespace WireCell;
using namespace WireCell::Clus;

// doc pr/94 Phase 4b: the per-bundle neutrino candidates, in row order, or the
// single unnamed slot when the nu_per_bundle knob is off.  Never empty: the
// legacy resolution is returned as a one-element vector (possibly holding
// nullptr, which the callers already test for), so the knob-off path is
// textually the same sequence of operations it was before.
static std::vector<std::shared_ptr<Clus::TrackFitting>>
collect_nu_fitters(Clus::Facade::Grouping& grouping)
{
    std::vector<std::shared_ptr<Clus::TrackFitting>> out;
    for (int i = 0;; ++i) {
        auto tfi = grouping.get_track_fitting("nu" + std::to_string(i));
        if (!tfi) break;
        out.push_back(tfi);
    }
    if (out.empty()) out.push_back(grouping.get_track_fitting());
    return out;
}


namespace {
    /// One file per event when the configured name carries a printf
    /// conversion.  A process that streams many events would otherwise have
    /// every event RECREATE (or UPDATE) the same path, leaving only the last.
    /// No '%' in the name => the name is returned unchanged, so a
    /// one-event-per-process job writes exactly the file it always wrote.
    /// Same idiom as QLMatching's calib dump.
    std::string event_filename(const std::string& tmpl, int ident)
    {
        if (tmpl.find('%') == std::string::npos) return tmpl;
        return WireCell::String::format(tmpl, ident);
    }
}


namespace {
    /// The (run, subrun, event) to stamp into this event's output.  A group
    /// job's MultiAlgBlobClustering publishes the resolved triplet on the
    /// ensemble; a one-event-per-process job publishes nothing and the
    /// component's own configured numbers are used, unchanged.
    struct Rse { int run, subrun, event; };
    Rse event_rse(const WireCell::Clus::Facade::Ensemble& ensemble,
                  int run, int subrun, int event)
    {
        if (ensemble.rse_valid()) {
            return {ensemble.runNo(), ensemble.subRunNo(), ensemble.eventNo()};
        }
        return {run, subrun, event};
    }
}

Root::PdvdPrMagnifyTrackingVisitor::PdvdPrMagnifyTrackingVisitor()
  : log(Log::logger("tracking"))
{
}

Root::PdvdPrMagnifyTrackingVisitor::~PdvdPrMagnifyTrackingVisitor() {}

void Root::PdvdPrMagnifyTrackingVisitor::configure(const WireCell::Configuration& cfg)
{
    m_output_filename = get<std::string>(cfg, "output_filename", "tracking-pr.root");
    m_grouping_name = get<std::string>(cfg, "grouping", "live");
    m_runNo = get<int>(cfg, "runNo", 0);
    m_subRunNo = get<int>(cfg, "subRunNo", 0);
    m_eventNo = get<int>(cfg, "eventNo", 0);
    m_dQdx_scale = get<double>(cfg, "dQdx_scale", 0.1);
    m_dQdx_offset = get<double>(cfg, "dQdx_offset", -1000);
    m_flag_skip_vertex = get<bool>(cfg, "flag_skip_vertex", false);
    m_wide_sid = get<bool>(cfg, "wide_sid", m_wide_sid);   // pr_ml O352: false = legacy cluster_id * 1000 + index
    m_proj_channel_once = get<bool>(cfg, "proj_channel_once", m_proj_channel_once);   // pr_ml doc 110: false = legacy sum over a channel's wires
    m_rec_fraction_sense = get<bool>(cfg, "rec_fraction_sense", m_rec_fraction_sense);   // pr_ml doc 117: false = legacy
    m_nticks = get<int>(cfg, "nticks", m_nticks);
    // doc 87: DEFAULT FALSE keeps tracking-pr.root byte-identical.
    m_save_in_scope = get<bool>(cfg, "save_in_scope", m_save_in_scope);
    // doc 99: DEFAULT FALSE keeps the legacy (per-input row index) resolution.
    // UNVALIDATED on PDVD -- no config wires it; see the header.
    m_flash_by_gid = get<bool>(cfg, "flash_by_gid", m_flash_by_gid);

    auto anode_tns = cfg["anodes"];
    for (auto anode_tn : anode_tns) {
        auto anode = Factory::find_tn<IAnodePlane>(anode_tn.asString());
        m_anodes.push_back(anode);
    }

    m_dv = Factory::find_tn<IDetectorVolumes>(cfg["detector_volumes"].asString());
}

WireCell::Configuration Root::PdvdPrMagnifyTrackingVisitor::default_configuration() const
{
    Configuration cfg;
    cfg["output_filename"] = "tracking-pr.root";
    cfg["grouping"] = "live";
    cfg["save_in_scope"] = m_save_in_scope;
    cfg["flash_by_gid"] = m_flash_by_gid;
    cfg["anodes"] = Json::arrayValue;
    cfg["detector_volumes"] = "";
    cfg["runNo"] = 0;
    cfg["subRunNo"] = 0;
    cfg["eventNo"] = 0;
    cfg["dQdx_scale"] = 0.1;
    cfg["dQdx_offset"] = -1000;
    cfg["flag_skip_vertex"] = false;
    cfg["wide_sid"] = m_wide_sid;   // pr_ml O352
    cfg["proj_channel_once"] = m_proj_channel_once;   // pr_ml doc 110
    cfg["rec_fraction_sense"] = m_rec_fraction_sense;   // pr_ml doc 117
    cfg["nticks"] = 10000;
    return cfg;
}

Root::PdvdPrMagnifyTrackingVisitor::ChanScheme Root::PdvdPrMagnifyTrackingVisitor::chan_scheme() const
{
    ChanScheme cs;
    std::array<std::set<int>, 3> chans;
    std::map<std::tuple<int, int, int>, std::vector<int>> wire2chan;
    for (const auto& anode : m_anodes) {
        const int apa = anode->ident();
        auto faces = anode->faces();
        for (size_t f = 0; f < faces.size(); ++f) {
            if (!faces[f]) continue;
            auto planes = faces[f]->planes();
            for (size_t p = 0; p < planes.size() && p < 3; ++p) {
                auto& v = wire2chan[std::make_tuple(apa, static_cast<int>(f), static_cast<int>(p))];
                for (const auto& wire : planes[p]->wires()) {
                    const int w = wire->index();
                    if (w < 0) continue;
                    if (w >= static_cast<int>(v.size())) v.resize(w + 1, -1);
                    v[w] = wire->channel();
                    chans[p].insert(wire->channel());
                }
            }
        }
    }
    std::array<std::map<int, int>, 3> rank;
    for (int p = 0; p < 3; ++p) {
        int r = 0;
        for (int ch : chans[p]) rank[p][ch] = r++;   // std::set -> ascending channel id
        cs.nch[p] = static_cast<int>(chans[p].size());
    }
    for (const auto& [key, chs] : wire2chan) {
        const int p = std::get<2>(key);
        auto& v = cs.wire2idx[key];
        v.reserve(chs.size());
        for (int ch : chs) v.push_back(ch < 0 ? 0 : rank[p][ch]);
        if (m_rec_fraction_sense) cs.sense[key] = channel_sense(v);   // pr_ml doc 117
    }
    cs.base[0] = 0;
    cs.base[1] = cs.nch[0];
    cs.base[2] = cs.base[1] + cs.nch[1];
    return cs;
}

void Root::PdvdPrMagnifyTrackingVisitor::visit(Clus::Facade::Ensemble& ensemble) const
{
    auto groupings = ensemble.with_name(m_grouping_name);
    if (groupings.empty()) {
        log->debug("PdvdPrMagnifyTrackingVisitor: no grouping '{}'", m_grouping_name);
        return;
    }

    auto& grouping = *groupings.at(0);

    // Set anodes and detector volumes on the grouping
    grouping.set_anodes(m_anodes);
    grouping.set_detector_volumes(m_dv);

    const auto cs = chan_scheme();
    log->debug("PdvdPrMagnifyTrackingVisitor: channel scheme nch=[{},{},{}] base=[{},{},{}]",
               cs.nch[0], cs.nch[1], cs.nch[2], cs.base[0], cs.base[1], cs.base[2]);

    // Resolve this event's RSE before anything writes it.
    {
        const auto rse = event_rse(ensemble, m_runNo, m_subRunNo, m_eventNo);
        m_evt_runNo = rse.run; m_evt_subRunNo = rse.subrun; m_evt_eventNo = rse.event;
    }

    // Open ROOT file
    const std::string outname = event_filename(m_output_filename, ensemble.ident());
    TFile* output_tf = TFile::Open(outname.c_str(), "RECREATE");
    if (!output_tf || output_tf->IsZombie()) {
        log->error("PdvdPrMagnifyTrackingVisitor: cannot open {}", outname);
        return;
    }

    write_bad_channels(output_tf, grouping, cs);
    write_trun(output_tf);
    write_proj_data(output_tf, grouping, cs);
    write_t_rec_data(output_tf, grouping, cs);
    if (m_save_in_scope) {
        write_cluster_summary(output_tf, grouping);
    }
    // doc pdvd/48: no-op unless the stm_michel PC exists (see the header).
    write_stm_michel_trees(output_tf, grouping);

    // Empty T_proj tree kept for reader compatibility.
    TTree* tree_proj = new TTree("T_proj", "T_proj");
    tree_proj->SetDirectory(output_tf);
    tree_proj->Fill();

    write_shower_trees(output_tf, grouping);   // after all trees of before; nothing without shower bodies
    write_particle_trees(output_tf, grouping);   // likewise; nothing without the particle networks (pr_ml doc 123)
    output_tf->Write();
    output_tf->Close();
    delete output_tf;

    log->debug("PdvdPrMagnifyTrackingVisitor: wrote {}", outname);
}

void Root::PdvdPrMagnifyTrackingVisitor::write_bad_channels(TFile* output_tf, Clus::Facade::Grouping& grouping,
                                                            const ChanScheme& cs) const
{
    TTree* tree = new TTree("T_bad_ch", "T_bad_ch");
    tree->SetDirectory(output_tf);

    int chid = 0;
    int plane = 0;
    int start_time = 0;
    int end_time = 0;
    int runNo = m_evt_runNo;
    int subRunNo = m_evt_subRunNo;
    int eventNo = m_evt_eventNo;

    tree->Branch("chid", &chid, "chid/I");
    tree->Branch("plane", &plane, "plane/I");
    tree->Branch("start_time", &start_time, "start_time/I");
    tree->Branch("end_time", &end_time, "end_time/I");
    tree->Branch("runNo", &runNo, "runNo/I");
    tree->Branch("subRunNo", &subRunNo, "subRunNo/I");
    tree->Branch("eventNo", &eventNo, "eventNo/I");

    auto wpids = grouping.wpids();
    std::set<std::pair<int, int>> apa_face_set;
    for (const auto& wpid : wpids) {
        apa_face_set.insert({wpid.apa(), wpid.face()});
    }

    for (const auto& [apa, face] : apa_face_set) {
        for (int pind = 0; pind < 3; ++pind) {
            try {
                auto dead_chs = grouping.get_all_dead_chs(apa, face, pind);
                plane = pind;
                for (const auto& [ch, time_range] : dead_chs) {
                    chid = cs.global(pind, apa, face, ch);
                    // get_all_dead_chs converts an x range to ticks, so a dead
                    // region with an unbounded x extent comes back as +-1e9.
                    // The channel is dead for the whole readout either way, and
                    // an unclamped range makes the Magnify projection pads
                    // unreadable.
                    start_time = std::max(0, std::min(m_nticks, time_range.first));
                    end_time = std::max(0, std::min(m_nticks, time_range.second));
                    if (end_time <= start_time) { start_time = 0; end_time = m_nticks; }
                    tree->Fill();
                }
            }
            catch (const std::exception& e) {
                log->warn("PdvdPrMagnifyTrackingVisitor: failed to get dead channels for APA={}, face={}, plane={}: {}",
                          apa, face, pind, e.what());
            }
        }
    }

    log->debug("PdvdPrMagnifyTrackingVisitor: wrote {} entries to T_bad_ch", tree->GetEntries());
}

// doc pdvd/48.  Generic "cluster PC -> flat TTree" writer: one entry per PC
// row, a cluster_id/I branch plus one branch per PC column (int -> /I,
// everything else -> /D).  The tree is created only after a first pass finds
// a cluster carrying the PC, so an absent PC leaves the file schema untouched.
void Root::PdvdPrMagnifyTrackingVisitor::write_pc_tree(TFile* output_tf, Clus::Facade::Grouping& grouping,
                                                       const std::string& pcname, const std::string& treename) const
{
    namespace PC = WireCell::PointCloud;
    // pass 1: does any cluster carry it, and with which columns?
    std::vector<std::string> cols;
    bool any = false;
    for (const auto* cluster : grouping.children()) {
        if (!cluster->has_pc(pcname)) continue;
        const auto& pc = cluster->get_pc(pcname);
        if (pc.empty()) continue;
        any = true;
        if (cols.empty()) {
            cols = pc.keys();
            std::sort(cols.begin(), cols.end());
        }
    }
    if (!any || cols.empty()) return;

    TTree* tree = new TTree(treename.c_str(), treename.c_str());
    tree->SetDirectory(output_tf);
    int cluster_id{0};
    tree->Branch("cluster_id", &cluster_id, "cluster_id/I");
    // Branch buffers: fixed addresses for the tree's lifetime.
    std::vector<int> ibuf(cols.size(), 0);
    std::vector<double> dbuf(cols.size(), 0.0);
    std::vector<int> is_int(cols.size(), 0);
    {
        // dtype from the first carrier
        const Clus::Facade::Cluster* first = nullptr;
        for (const auto* cluster : grouping.children()) {
            if (cluster->has_pc(pcname) && !cluster->get_pc(pcname).empty()) { first = cluster; break; }
        }
        const auto& pc = first->get_pc(pcname);
        for (size_t i = 0; i < cols.size(); ++i) {
            const auto arr = pc.get(cols[i]);
            is_int[i] = (arr && arr->is_type<int>()) ? 1 : 0;
            if (cols[i] == "cluster_id") { is_int[i] = -1; continue; }  // already a branch
            if (is_int[i]) tree->Branch(cols[i].c_str(), &ibuf[i], (cols[i] + "/I").c_str());
            else           tree->Branch(cols[i].c_str(), &dbuf[i], (cols[i] + "/D").c_str());
        }
    }
    for (const auto* cluster : grouping.children()) {
        if (!cluster->has_pc(pcname)) continue;
        const auto& pc = cluster->get_pc(pcname);
        if (pc.empty()) continue;
        cluster_id = cluster->get_cluster_id();
        const size_t nrows = pc.size_major();
        for (size_t r = 0; r < nrows; ++r) {
            for (size_t i = 0; i < cols.size(); ++i) {
                if (is_int[i] < 0) continue;
                const auto arr = pc.get(cols[i]);
                if (!arr || arr->size_major() <= r) { ibuf[i] = 0; dbuf[i] = 0; continue; }
                if (is_int[i]) ibuf[i] = arr->elements<int>()[r];
                else if (arr->is_type<double>()) dbuf[i] = arr->elements<double>()[r];
                else if (arr->is_type<float>()) dbuf[i] = arr->elements<float>()[r];
                else if (arr->is_type<int>()) dbuf[i] = arr->elements<int>()[r];
                else dbuf[i] = 0;
            }
            tree->Fill();
        }
    }
    log->debug("PdvdPrMagnifyTrackingVisitor: wrote {} with {} entries from PC '{}'", treename, tree->GetEntries(), pcname);
}

void Root::PdvdPrMagnifyTrackingVisitor::write_stm_michel_trees(TFile* output_tf, Clus::Facade::Grouping& grouping) const
{
    write_pc_tree(output_tf, grouping, "stm_michel", "T_stm_michel");
    write_pc_tree(output_tf, grouping, "stm_michel_pts", "T_stm_michel_pts");
    // doc pdvd/81: the Michel / STM 2-D cell table, present only when
    // CheckSTM_Michel's michel_q2d_cells is on (no carrier => no tree).
    write_pc_tree(output_tf, grouping, "stm_michel_2d", "T_stm_michel_2d");
    // doc pdvd/120: the beam-particle stage's one-row record (CheckBeamParticle),
    // present only when that stage ran and selected a bundle (no carrier => no tree).
    write_pc_tree(output_tf, grouping, "beam_particle", "T_beam_particle");
}

void Root::PdvdPrMagnifyTrackingVisitor::write_trun(TFile* output_tf) const
{
    TTree* tree = new TTree("Trun", "Trun");
    tree->SetDirectory(output_tf);

    int eventNo = m_evt_eventNo;
    int runNo = m_evt_runNo;
    int subRunNo = m_evt_subRunNo;
    double dQdx_scale = m_dQdx_scale;
    double dQdx_offset = m_dQdx_offset;

    tree->Branch("eventNo", &eventNo, "eventNo/I");
    tree->Branch("runNo", &runNo, "runNo/I");
    tree->Branch("subRunNo", &subRunNo, "subRunNo/I");
    tree->Branch("dQdx_scale", &dQdx_scale, "dQdx_scale/D");
    tree->Branch("dQdx_offset", &dQdx_offset, "dQdx_offset/D");

    // pr_ml doc 92, O796: the version of the toolkit that wrote the file, always there (no switch), as in the SBND PR writer's
    // files.  A std::string branch, after the older ones, so that readers which name their branches see no change.
    std::string wct_version = WIRECELL_VERSION;
    tree->Branch("wct_version", &wct_version);

    tree->Fill();

    log->debug("PdvdPrMagnifyTrackingVisitor: wrote Trun with dQdx_scale={}, dQdx_offset={}", dQdx_scale, dQdx_offset);
}

// doc 87: T_cluster -- one row per live cluster, carrying (a) the IN-SCOPE flag
// and (b) the per-bundle summary that nusel_extract.py otherwise reconstructs
// from mabc-pr.zip plus the pctree.  Written on EVERY event (unlike T_tagger /
// T_kine, which UbooneTaggerOutputVisitor writes only when a neutrino candidate
// is evaluated), so an arm run with the Bee zip and the pctree suppressed still
// yields a complete nusel table.
//
// in_scope is the SAME predicate the Bee clustering layer is gated on --
// Cluster::get_scope_filter(default_scope), stamped by switch_scope
// (clustering_switch_scope.cxx:125) and consulted by every tagger's
// require_in_scope.  MultiAlgBlobClustering.cxx:2906-2923 gates the Bee layer on
// literally this call, so the set recorded here is the Bee set by construction.
void Root::PdvdPrMagnifyTrackingVisitor::write_cluster_summary(TFile* output_tf,
                                                               Clus::Facade::Grouping& grouping) const
{
    namespace Facade = WireCell::Clus::Facade;

    TTree* tree = new TTree("T_cluster", "T_cluster");
    tree->SetDirectory(output_tf);

    int cluster_id = 0, in_scope = 0, is_main = 0, is_associated = 0;
    int tgm = 0, stm = 0, fc = 0, lm = 0, beam_flash = 0;
    int flash_id = -1, npoints = 0;
    double flash_time_us = 0, flash_pe = 0, length_cm = 0, cluster_t0_us = 0;

    tree->Branch("cluster_id", &cluster_id, "cluster_id/I");
    tree->Branch("in_scope", &in_scope, "in_scope/I");
    tree->Branch("is_main", &is_main, "is_main/I");
    tree->Branch("is_associated", &is_associated, "is_associated/I");
    tree->Branch("tgm", &tgm, "tgm/I");
    tree->Branch("stm", &stm, "stm/I");
    tree->Branch("fc", &fc, "fc/I");
    tree->Branch("lm", &lm, "lm/I");
    tree->Branch("beam_flash", &beam_flash, "beam_flash/I");
    tree->Branch("flash_id", &flash_id, "flash_id/I");
    tree->Branch("flash_time_us", &flash_time_us, "flash_time_us/D");
    tree->Branch("flash_pe", &flash_pe, "flash_pe/D");
    tree->Branch("npoints", &npoints, "npoints/I");
    tree->Branch("length_cm", &length_cm, "length_cm/D");
    tree->Branch("cluster_t0_us", &cluster_t0_us, "cluster_t0_us/D");

    // Determinism: children() order is not guaranteed stable, so emit by
    // ascending cluster id (CLAUDE.md -- never iterate pointer-keyed order).
    std::vector<const Facade::Cluster*> clusters;
    for (const auto* cl : grouping.children()) {
        if (cl) clusters.push_back(cl);
    }
    std::sort(clusters.begin(), clusters.end(),
              [](const Facade::Cluster* a, const Facade::Cluster* b) {
                  return a->get_cluster_id() < b->get_cluster_id();
              });

    int n_in = 0;
    for (const auto* cl : clusters) {
        cluster_id = cl->get_cluster_id();
        in_scope = cl->get_scope_filter(cl->get_default_scope()) ? 1 : 0;
        n_in += in_scope;

        is_main = cl->get_flag(Facade::Flags::main_cluster);
        is_associated = cl->get_flag(Facade::Flags::associated_cluster);
        tgm = cl->get_flag(Facade::Flags::tgm);
        stm = cl->get_flag(Facade::Flags::short_track_muon);
        fc = cl->get_flag(Facade::Flags::fully_contained);
        lm = cl->get_flag(Facade::Flags::light_mismatch);
        beam_flash = cl->get_flag(Facade::Flags::beam_flash);

        npoints = cl->npoints();
        length_cm = cl->get_length() / units::cm;
        cluster_t0_us = cl->get_cluster_t0() / units::us;

        // doc 99, and see the header: OFF is the legacy per-input row index.
        const auto flash = m_flash_by_gid ? cl->get_matched_flash() : cl->get_flash();
        if (flash) {
            flash_id = flash.ident();
            flash_time_us = flash.time() / units::us;
            flash_pe = flash.value();
        }
        else {
            flash_id = -1;
            flash_time_us = 0;
            flash_pe = 0;
        }
        tree->Fill();
    }

    log->debug("pr87 in_scope: wrote T_cluster with {} clusters, {} in scope",
               clusters.size(), n_in);
}

void Root::PdvdPrMagnifyTrackingVisitor::write_proj_data(TFile* output_tf, Clus::Facade::Grouping& grouping,
                                                         const ChanScheme& cs) const
{
    // doc pr/94 Phase 4b: accumulate over every per-bundle candidate.  T_proj_data
    // is ONE row of vector-of-vector branches keyed by cluster_id, so the merge
    // has to happen in these maps BEFORE the single Fill() -- calling this
    // function per candidate would instead leave ROOT cycles T_proj_data;1, ;2,
    // ... that uproot silently resolves to the last of.
    auto nu_fitters = collect_nu_fitters(grouping);
    if (!nu_fitters.front()) {
        log->warn("PdvdPrMagnifyTrackingVisitor: no TrackFitting in grouping");
        return;
    }
    // Empty only if EVERY candidate is empty: bailing on candidate 0 alone
    // would drop the whole tree and with it a later candidate's projection.
    // One element when the knob is off, so this is the legacy test verbatim.
    bool any_fitted = false;
    for (const auto& t : nu_fitters) {
        // doc pr/109 §8: the rows come from the per-cluster snapshots now, so
        // either store being non-empty means there is something to write.
        if (t && (!t->get_fitted_charge_2d().empty() || !t->get_cluster_fitted_charge_2d().empty())) {
            any_fitted = true;
            break;
        }
    }
    if (!any_fitted) {
        log->warn("PdvdPrMagnifyTrackingVisitor: fitted_charge_2d is empty");
        return;
    }

    // Get ticks-per-slice map for time_slice conversion
    auto nticks_map = grouping.get_nticks_per_slice();

    // Reorganize fitted charge data by cluster_id.
    // doc pr/109 §8: accumulate into an ORDERED per-cell map, not straight into
    // the vectors.  A cluster's snapshot is keyed by (wire, TICK) and
    // prepare_data's dead-region filler writes one entry per tick
    // (TrackFitting.cxx:896), so a slice of nticks_per_slice ticks yields that
    // many entries which all divide down to the same time_slice.  Emitting them
    // raw would put duplicate (channel, time_slice) keys in one row and break
    // the tree's one-row-per-2-D-cell contract (§0 structural precondition).
    // Charge adds (the filler split the blob charge across those ticks), errors
    // add in quadrature, predictions add -- all three are identities for a live
    // cell, which occurs exactly once per slice.
    // Live entries and dead-region fillers are kept apart: a slice can hold a
    // real readout at one tick and fillers at the others (prepare_data inserts
    // a filler only where no key exists, TrackFitting.cxx:904), and adding the
    // filler's spread charge onto a measured cell would inflate the measured
    // charge the tree reports.  Fillers are used only when the slice has no
    // live entry at all -- which is the case that carries the dead-blob charge.
    struct Cell {
        double live_charge{0}, live_err2{0};
        double dead_charge{0}, dead_err2{0};
        double pred{0};
        int nlive{0};
        double charge() const { return nlive ? live_charge : dead_charge; }
        double charge_err() const { return std::sqrt(nlive ? live_err2 : dead_err2); }
    };
    std::map<int, std::map<std::pair<int, int>, Cell>> cluster_cells;

    // doc pr/109 §8: emit one row per FITTED cluster, from that cluster's own
    // snapshot -- the prototype's semantics (wire-cell-prod-nue-port.cxx:3272,
    // one row straight out of each cluster's proj_data_*_map).  The old code
    // read the MERGED map (get_fitted_charge_2d(), last-writer-wins across
    // clusters) and tagged each cell by BLOB OWNERSHIP (fc.clusters), so a row
    // labelled with cluster A could carry cluster B's prediction -- and near
    // the vertex, where satellite clusters (higher ident, hence later in the
    // merge) hold the main cluster's cells in their padded bounding box and
    // predict 0 there, it usually did.  Measured on SBND 46363 before the fix:
    // main cluster ident 19 kept 44% of its own predicted charge; uBooNE
    // 5384-6528 kept 0%.
    using CellMap = std::map<std::pair<int, int>, Cell>;

    // pr_ml doc 110, proj_channel_once (default false = the legacy sum).  fill_fitted_charge_2d stores a
    // channel's measured AND predicted charge once for every wire of the channel (wrapped U/V strips: up to 3
    // wires, on both faces), all with the same values, because the fit has one row per (anode, channel, tick).
    // Adding them up gives a wrapped channel 2 or 3 times its charge.  With the knob each such row is
    // taken once per snapshot, at the first wire that carries it; the ticks of a slice are still added.  The key
    // is the row and not "one chosen wire", because proj_pad_wire can keep a row on one wire and drop it on another.
    // Copies with other values are not expected; they are counted, named in the log and in the tree.
    using Seen = std::map<std::tuple<int, int, int>, const Clus::TrackFitting::FittedCharge2D*>;   // (anode, channel coordinate, tick)
    int wire_mismatch = 0;
    auto first_wire = [&](Seen& seen, int apa, int channel, int tick, const Clus::TrackFitting::FittedCharge2D& fc) {
        const auto [it, fresh] = seen.emplace(std::make_tuple(apa, channel, tick), &fc);
        const auto& a = *it->second;
        if (!fresh && (a.charge != fc.charge || a.charge_err != fc.charge_err || a.pred_charge != fc.pred_charge || a.flag != fc.flag)) ++wire_mismatch;
        return fresh;
    };

    // Within ONE snapshot the tick entries of a slice are added up (above).
    auto accumulate = [&](CellMap& local, Seen& seen, int apa, int face, int plane_idx,
                          const Clus::TrackFitting::WireTime& wt,
                          const Clus::TrackFitting::FittedCharge2D& fc) {
        // Per-(apa,face) ticks-per-slice with a safe default (the uBooNE
        // original's .at() lookup would throw on an unmapped pair).
        int nticks_per_slice = 1;
        auto ait = nticks_map.find(apa);
        if (ait != nticks_map.end()) {
            auto fit_ = ait->second.find(face);
            if (fit_ != ait->second.end()) nticks_per_slice = fit_->second;
        }
        const int channel = cs.global(plane_idx, apa, face, wt.first);
        if (m_proj_channel_once && !first_wire(seen, apa, channel, wt.second, fc)) return;
        auto& cell = local[{channel, wt.second / nticks_per_slice}];
        if (fc.flag != 0) {
            cell.live_charge += fc.charge;
            cell.live_err2 += fc.charge_err * fc.charge_err;
            ++cell.nlive;
        }
        else {
            cell.dead_charge += fc.charge;
            cell.dead_err2 += fc.charge_err * fc.charge_err;
        }
        cell.pred += fc.pred_charge;
    };

    // ACROSS snapshots that land in the same row (two live clusters sharing an
    // ident, or two candidates), charge and charge_err are properties of the
    // READOUT and must be taken once, not summed -- only the predictions add.
    auto flush = [&](int cid, const CellMap& local) {
        auto& dst = cluster_cells[cid];
        for (const auto& [key, cell] : local) {
            auto it = dst.find(key);
            if (it == dst.end()) dst.emplace(key, cell);
            else it->second.pred += cell.pred;   // readout fields taken once
        }
    };

    for (const auto& tf : nu_fitters) {
        if (!tf) continue;
        const auto& per_cluster = tf->get_cluster_fitted_charge_2d();
        if (!per_cluster.empty()) {
            for (const auto& snap : per_cluster) {
                CellMap local;
                Seen seen;
                for (const auto& [afp, wt_map] : snap.cells)
                    for (const auto& [wt, fc] : wt_map)
                        accumulate(local, seen, std::get<0>(afp), std::get<1>(afp), std::get<2>(afp), wt, fc);
                flush(snap.ident, local);
            }
            continue;
        }
        // Fallback: a fitter that never ran with a cluster filter has no
        // snapshots (e.g. the "stm" holder fed by merge_fitted_charge_2d).
        // Emit the merged map under its blob-ownership tags rather than
        // dropping the tree.
        std::map<int, CellMap> fallback;
        std::map<int, Seen> fallback_seen;
        for (const auto& [afp, wt_map] : tf->get_fitted_charge_2d())
            for (const auto& [wt, fc] : wt_map)
                for (auto* cl : fc.clusters)
                    accumulate(fallback[cl->get_cluster_id()], fallback_seen[cl->get_cluster_id()],
                               std::get<0>(afp), std::get<1>(afp), std::get<2>(afp), wt, fc);
        for (const auto& [cid, local] : fallback) flush(cid, local);
    }  // per-candidate

    // Build vectors in cluster_id order
    std::vector<int> v_cluster_id;
    std::vector<std::vector<int>> v_channel;
    std::vector<std::vector<int>> v_time_slice;
    std::vector<std::vector<int>> v_charge;
    std::vector<std::vector<int>> v_charge_err;
    std::vector<std::vector<int>> v_charge_pred;

    for (const auto& [cid, cells] : cluster_cells) {
        v_cluster_id.push_back(cid);
        std::vector<int> ch, ts, q, qe, qp;
        ch.reserve(cells.size()); ts.reserve(cells.size()); q.reserve(cells.size());
        qe.reserve(cells.size()); qp.reserve(cells.size());
        for (const auto& [key, cell] : cells) {           // std::map -> ordered
            ch.push_back(key.first);
            ts.push_back(key.second);
            q.push_back(static_cast<int>(cell.charge()));
            qe.push_back(static_cast<int>(cell.charge_err()));
            qp.push_back(static_cast<int>(cell.pred));
        }
        v_channel.push_back(std::move(ch));
        v_time_slice.push_back(std::move(ts));
        v_charge.push_back(std::move(q));
        v_charge_err.push_back(std::move(qe));
        v_charge_pred.push_back(std::move(qp));
    }

    TTree* tree = new TTree("T_proj_data", "T_proj_data");
    tree->SetDirectory(output_tf);
    tree->Branch("cluster_id", &v_cluster_id);
    tree->Branch("channel", &v_channel);
    tree->Branch("time_slice", &v_time_slice);
    tree->Branch("charge", &v_charge);
    tree->Branch("charge_err", &v_charge_err);
    tree->Branch("charge_pred", &v_charge_pred);
    // pr_ml doc 110: how a reader knows that a channel is counted once (no such branch = the legacy sum over its wires)
    int channel_once = 1;
    if (m_proj_channel_once) {
        tree->Branch("channel_once", &channel_once, "channel_once/I");
        tree->Branch("wire_mismatch", &wire_mismatch, "wire_mismatch/I");
        if (wire_mismatch > 0) {
            log->warn("PdvdPrMagnifyTrackingVisitor: T_proj_data, {} copies of a channel's charge differ between its wires; the first wire's value is written", wire_mismatch);
        }
    }
    tree->Fill();

    log->debug("PdvdPrMagnifyTrackingVisitor: wrote T_proj_data with {} clusters from {} candidate(s)",
               v_cluster_id.size(), nu_fitters.size());
}

void Root::PdvdPrMagnifyTrackingVisitor::write_t_rec_data(TFile* output_tf, Clus::Facade::Grouping& grouping,
                                                          const ChanScheme& cs) const
{
    using namespace WireCell::Clus;

    // doc pr/94 Phase 4b: T_rec_charge covers EVERY per-bundle candidate, not
    // just the one in the unnamed slot.  The tree is already multi-row and
    // already joins back through cluster_id, so this needs no schema change --
    // the rows simply continue across candidates.  The loop is INSIDE this
    // function on purpose: calling the function per candidate would call
    // `new TTree("T_rec_charge")` per candidate and leave ROOT cycles
    // T_rec_charge;1, ;2, ... which uproot and every gate here silently
    // resolve to the last of, hiding the duplication (same hazard as
    // UbooneTaggerOutputVisitor's Write() without kOverwrite).
    auto nu_fitters = collect_nu_fitters(grouping);
    auto tf = nu_fitters.front();
    if (!tf) {
        log->warn("PdvdPrMagnifyTrackingVisitor: no TrackFitting in grouping");
        return;
    }

    auto graph = tf->get_graph();
    if (!graph) {
        log->warn("PdvdPrMagnifyTrackingVisitor: no Graph in TrackFitting");
        return;
    }

    // Per-(apa,face) ticks-per-slice with a safe default; resolved per point
    // from PR::Fit::paf below (the uBooNE original picks the single first
    // entry, correct only for one APA).
    auto nticks_map = grouping.get_nticks_per_slice();
    auto nticks_for = [&nticks_map](const std::pair<int, int>& paf) -> int {
        auto ait = nticks_map.find(paf.first);
        if (ait != nticks_map.end()) {
            auto fit_ = ait->second.find(paf.second);
            if (fit_ != ait->second.end()) return fit_->second;
        }
        return 1;
    };

    // Per-point channel/tick projection from the fit's own (apa,face); a fit
    // with no recorded paf (-1,-1) falls back to APA 0.
    // PR::Fit pu/pv/pw are FRACTIONAL wire coordinates (double) -- keep the
    // fraction, do not truncate through ChanScheme::global (int wire), or the
    // drawn track sits a systematic half-channel below the measured charge in
    // every view (evt 172230 seg 5030: median -0.5 ch, rms 0.27 = floor() of a
    // uniform fraction).  Same convention as UbooneMagnifyTrackingVisitor,
    // which writes fit.pu + kPlaneChOffset keeping the fraction.
    // The (apa,face) fallback has to be used for the TICK divisor too: an
    // unrecorded paf (-1,-1) misses nticks_map, nticks_for returns 1, and the
    // point lands at its raw tick instead of its time slice -- a factor
    // nticks_per_slice (4 on SBND) off the charge it was fitted to, while the
    // channel silently falls back to APA 0.  Counted below; 0 occurrences on
    // evt 172230/444187, so this is a guard, not a change of what is written.
    int n_paf_fallback = 0;
    WCPointTree point_tree;
    auto project_fit = [&](const PR::Fit& fit) {
        const bool have_paf = fit.paf.first >= 0;
        if (!have_paf) ++n_paf_fallback;
        const std::pair<int, int> paf = have_paf ? fit.paf : std::make_pair(0, 0);
        const int apa = paf.first;
        point_tree.reco_pu = cs.globalf(0, apa, paf.second, fit.pu);
        point_tree.reco_pv = cs.globalf(1, apa, paf.second, fit.pv);
        point_tree.reco_pw = cs.globalf(2, apa, paf.second, fit.pw);
        point_tree.reco_pt = fit.pt / nticks_for(paf);
    };

    // Create TTree with branches
    TTree* t_rec_charge = new TTree("T_rec_charge", "T_rec_charge");
    t_rec_charge->SetDirectory(output_tf);
    t_rec_charge->Branch("x", &point_tree.reco_x, "x/D");
    t_rec_charge->Branch("y", &point_tree.reco_y, "y/D");
    t_rec_charge->Branch("z", &point_tree.reco_z, "z/D");
    t_rec_charge->Branch("q", &point_tree.reco_dQ, "q/D");
    t_rec_charge->Branch("nq", &point_tree.reco_dx, "nq/D");
    t_rec_charge->Branch("chi2", &point_tree.reco_chi2, "chi2/D");
    t_rec_charge->Branch("ndf", &point_tree.reco_ndf, "ndf/D");
    t_rec_charge->Branch("pu", &point_tree.reco_pu, "pu/D");
    t_rec_charge->Branch("pv", &point_tree.reco_pv, "pv/D");
    t_rec_charge->Branch("pw", &point_tree.reco_pw, "pw/D");
    t_rec_charge->Branch("pt", &point_tree.reco_pt, "pt/D");
    t_rec_charge->Branch("reduced_chi2", &point_tree.reco_reduced_chi2, "reduced_chi2/D");
    t_rec_charge->Branch("flag_vertex", &point_tree.reco_flag_vertex, "flag_vertex/I");
    t_rec_charge->Branch("flag_shower", &point_tree.reco_flag_track_shower, "flag_shower/I");
    t_rec_charge->Branch("rr", &point_tree.reco_rr, "rr/D");
    t_rec_charge->Branch("cluster_id", &point_tree.reco_mother_cluster_id, "cluster_id/I");
    // Keep compatibility with legacy format where real/sub cluster ids
    // both carry the per-segment encoded proto id.
    t_rec_charge->Branch("real_cluster_id", &point_tree.reco_proto_cluster_id, "real_cluster_id/I");
    t_rec_charge->Branch("sub_cluster_id", &point_tree.reco_proto_cluster_id, "sub_cluster_id/I");
    t_rec_charge->Branch("particle_id", &point_tree.reco_particle_id, "particle_id/I");
    // pr_ml doc 117, rec_fraction_sense: the marker.  A reader puts pu/pv/pw right by 2 * floor(p) - p on the planes concerned
    // only where this branch is missing.
    int fraction_sense = 1;
    if (m_rec_fraction_sense) {
        t_rec_charge->Branch("fraction_sense", &fraction_sense, "fraction_sense/I");
    }

    // Use calibration parameters from configuration
    const double dQdx_scale = m_dQdx_scale;
    const double dQdx_offset = m_dQdx_offset;
    const bool flag_skip_vertex = m_flag_skip_vertex;

    // Set default values
    point_tree.reco_chi2 = 1;

    using edge_desc = typename boost::graph_traits<PR::Graph>::edge_descriptor;
    using vertex_desc = typename boost::graph_traits<PR::Graph>::vertex_descriptor;

    // Which candidate each cluster id came from, so an id claimed by two
    // candidates is reported rather than silently merged: cluster_id is the
    // join key the convert app and the GUI use, and a collision would make one
    // candidate's fit points appear inside the other's track block.  Activity
    // ids are disjoint across bundles by construction (a cluster belongs to one
    // flash bundle), so this is a guard, not an expected path.
    std::map<int, size_t> cid_owner;

    // One candidate's worth of rows.  Body is verbatim the pre-pr/94 code with
    // `graph` rebound to this candidate's own graph.
    auto fill_one = [&](const std::shared_ptr<PR::Graph>& graph, size_t cand) {
    // Build per-cluster edge/vertex maps in a single pass (O(E+V) instead of O(C*(E+V)))
    // Cluster-id ordered, NOT pointer ordered (CLAUDE.md determinism rule): these
    // maps and the set below decide the order of the T_rec_charge rows, which is
    // the order the convert app turns into track blocks and the GUI indexes as
    // "cluster index".  With std::less<Cluster*> that index moved from run to run
    // for the same cluster id (evt 172230 cluster 5 came out at block 1 in one run
    // and block 5 in the next), even under `setarch -R`.  Row CONTENT is unchanged:
    // the multiset of rows hashes the same before and after.
    std::map<Facade::Cluster*, std::vector<edge_desc>, PR::ClusterPtrCmp> cluster_edges;
    std::map<Facade::Cluster*, std::vector<vertex_desc>, PR::ClusterPtrCmp> cluster_vertices;

    auto edge_range = boost::edges(*graph);
    for (auto eit = edge_range.first; eit != edge_range.second; ++eit) {
        auto seg = (*graph)[*eit].segment;
        if (seg && seg->cluster()) {
            cluster_edges[seg->cluster()].push_back(*eit);
        }
    }

    auto vertex_range = boost::vertices(*graph);
    for (auto vit = vertex_range.first; vit != vertex_range.second; ++vit) {
        auto vtx = (*graph)[*vit].vertex;
        if (vtx && vtx->cluster()) {
            cluster_vertices[vtx->cluster()].push_back(*vit);
        }
    }

    // Order the rows of each cluster by CONTENT, not by graph descriptor.  The PR
    // graph's vertex descriptors are not reproducible run to run (evt 172230: the
    // 87 vertex rows come out in a different order every run, even under
    // `setarch -R`, while their multiset is identical), and that order is what the
    // convert app turns into blocks and the GUI shows as "cluster index".
    // Segments are keyed on their encoded proto id first so the id stays ascending.
    auto point_key = [](const PR::Fit& f) {
        return std::make_tuple(f.point.x(), f.point.y(), f.point.z());
    };
    for (auto& [cluster, vds] : cluster_vertices) {
        (void)cluster;
        std::sort(vds.begin(), vds.end(), [&](vertex_desc a, vertex_desc b) {
            auto va = (*graph)[a].vertex, vb = (*graph)[b].vertex;
            if (!va || !vb) return va < vb;   // not reached: only vertices with a cluster are collected above
            const auto ka = point_key(va->fit()), kb = point_key(vb->fit());
            if (ka != kb) return ka < kb;
            // An exact tie -- two vertices fitted to one point -- is broken on the graph index (PR::add_vertex
            // assigns it in insertion order), not left to the input order, which is the setS descriptor
            // (pointer) order and changes from run to run.  pr_ml doc 87b (2026-11-25 17:50 EST): FD-VD
            // nue_b11018_e6, two vertices joined by a 2.5 mm segment fitted to one point, swapped their
            // T_rec_charge rows between runs of one binary.
            return va->get_graph_index() < vb->get_graph_index();
        });
    }
    for (auto& [cluster, eds] : cluster_edges) {
        (void)cluster;
        std::sort(eds.begin(), eds.end(), [&](edge_desc a, edge_desc b) {
            auto sa = (*graph)[a].segment, sb = (*graph)[b].segment;
            if (!sa || !sb) return sa < sb;
            const auto ia = sa->get_graph_index(), ib = sb->get_graph_index();
            if (ia != ib) return ia < ib;
            if (sa->fits().empty() || sb->fits().empty()) return sa->fits().size() < sb->fits().size();
            return point_key(sa->fits().front()) < point_key(sb->fits().front());
        });
    }

    // Find the main cluster ID
    int mother_cluster_id = -1;
    for (const auto& [cluster, _] : cluster_edges) {
        if (cluster && cluster->get_flag(Facade::Flags::main_cluster)) {
            mother_cluster_id = cluster->get_cluster_id();
            break;
        }
    }
    if (mother_cluster_id < 0) {
        for (const auto& [cluster, _] : cluster_vertices) {
            if (cluster && cluster->get_flag(Facade::Flags::main_cluster)) {
                mother_cluster_id = cluster->get_cluster_id();
                break;
            }
        }
    }

    // Collect unique clusters
    PR::ClusterPtrSet all_clusters;
    for (const auto& [c, _] : cluster_edges) all_clusters.insert(c);
    for (const auto& [c, _] : cluster_vertices) all_clusters.insert(c);

    // Process each cluster
    for (auto* cluster : all_clusters) {
        if (!cluster) continue;

        {
            auto [it, fresh] = cid_owner.emplace(cluster->get_cluster_id(), cand);
            if (!fresh && it->second != cand) {
                log->warn("PdvdPrMagnifyTrackingVisitor: cluster {} appears in both candidate {} and {}"
                          " -- T_rec_charge rows for it are no longer separable by cluster_id",
                          cluster->get_cluster_id(), it->second, cand);
            }
        }

        point_tree.reco_mother_cluster_id = mother_cluster_id;

        // Process vertices in this cluster
        if (!flag_skip_vertex) {
            for (auto vd : cluster_vertices[cluster]) {
                auto vtx = (*graph)[vd].vertex;
                if (!vtx) continue;

                // Fill vertex information
                point_tree.reco_cluster_id = cluster->get_cluster_id();
                point_tree.reco_proto_cluster_id = -1;
                point_tree.reco_particle_id = -1;
                point_tree.reco_ndf = cluster->get_cluster_id();
                point_tree.reco_flag_vertex = 1;
                point_tree.reco_flag_track_shower = 0;

                // Position from fit
                const auto& fit_pt = vtx->fit().point;
                point_tree.reco_x = fit_pt.x() / units::cm;
                point_tree.reco_y = fit_pt.y() / units::cm;
                point_tree.reco_z = fit_pt.z() / units::cm;

                // Charge and step size from fit
                point_tree.reco_dQ = vtx->fit().dQ * dQdx_scale + dQdx_offset;
                point_tree.reco_dx = vtx->fit().dx / units::cm;

                // Projection coordinates (global channel IDs, per-point APA)
                project_fit(vtx->fit());

                point_tree.reco_reduced_chi2 = vtx->fit().reduced_chi2;
                point_tree.reco_rr = -1; // no residual range for vertices

                t_rec_charge->Fill();
            }
        }

        // Process segments in this cluster
        for (auto ed : cluster_edges[cluster]) {
            auto seg = (*graph)[ed].segment;
            if (!seg) continue;

            const auto& fits = seg->fits();
            const auto& wcpts = seg->wcpts();

            if (fits.empty() || wcpts.empty()) continue;

            point_tree.reco_cluster_id = cluster->get_cluster_id();   // cluster id ...
            point_tree.reco_ndf = cluster->get_cluster_id();
            // pr_ml O352: wide_sid (default false) = cluster_id * 100000 + graph index; off = the legacy * 1000
            point_tree.reco_proto_cluster_id = WireCell::Clus::pr_segment_id(seg->cluster()->get_cluster_id(), static_cast<int>(seg->get_graph_index()), m_wide_sid);
            point_tree.reco_flag_vertex = 0;

            // Determine track/shower flag
            bool is_shower = seg->flags_any(PR::SegmentFlags::kShowerTrajectory) ||
                           seg->flags_any(PR::SegmentFlags::kShowerTopology);
            point_tree.reco_flag_track_shower = is_shower ? 1 : 0;

            // Prefer per-segment particle hypothesis when available.
            point_tree.reco_particle_id = seg->has_particle_info() ? seg->particle_info()->pdg()
                                                                    : (is_shower ? 1 : 4);

            // Calculate residual range vector
            std::vector<double> rr_vec(fits.size(), 0);
            {
                std::vector<double> L(fits.size(), 0);
                double acc_length = 0;

                for (size_t i = 0; i + 1 < fits.size(); i++) {
                    const auto& p1 = fits[i].point;
                    const auto& p2 = fits[i+1].point;
                    double step = std::sqrt(std::pow(p2.x() - p1.x(), 2) +
                                          std::pow(p2.y() - p1.y(), 2) +
                                          std::pow(p2.z() - p1.z(), 2));
                    acc_length += step;
                    L[i+1] = acc_length;
                }

                // Direction sign determines order
                int dirsign = seg->dirsign();
                if (dirsign == 1) { // forward direction
                    for (size_t i = 0; i < fits.size(); i++) {
                        rr_vec[fits.size() - 1 - i] = L.back() - L[fits.size() - 1 - i];
                    }
                } else if (dirsign == -1) { // reverse direction
                    rr_vec = L;
                } else { // unknown direction
                    rr_vec = L;
                }

                // Find vertices connected to this segment
                auto [start_vtx, end_vtx] = PR::find_vertices(*graph, seg);

                // Check if vertices have multiple connections
                if (start_vtx) {
                    auto start_degree = boost::out_degree(start_vtx->get_descriptor(), *graph);
                    if (start_degree > 1) rr_vec.front() = -1;
                }
                if (end_vtx) {
                    auto end_degree = boost::out_degree(end_vtx->get_descriptor(), *graph);
                    if (end_degree > 1) rr_vec.back() = -1;
                }
            }

            // Fill tree for each point in the segment
            for (size_t i = 0; i < fits.size(); i++) {
                const auto& fit = fits[i];

                point_tree.reco_x = fit.point.x() / units::cm;
                point_tree.reco_y = fit.point.y() / units::cm;
                point_tree.reco_z = fit.point.z() / units::cm;
                point_tree.reco_dQ = fit.dQ * dQdx_scale + dQdx_offset;
                point_tree.reco_dx = fit.dx / units::cm;
                project_fit(fit);
                point_tree.reco_reduced_chi2 = fit.reduced_chi2;
                point_tree.reco_rr = rr_vec[i] / units::cm;

                t_rec_charge->Fill();
            }
        }
    }
    };  // fill_one

    fill_one(graph, 0);
    for (size_t ci = 1; ci < nu_fitters.size(); ++ci) {
        auto g = nu_fitters[ci] ? nu_fitters[ci]->get_graph() : nullptr;
        if (!g) {
            log->warn("PdvdPrMagnifyTrackingVisitor: candidate {} has no Graph; no T_rec_charge rows for it", ci);
            continue;
        }
        fill_one(g, ci);
    }

    log->debug("PdvdPrMagnifyTrackingVisitor: wrote {} entries to T_rec_charge from {} candidate(s)"
               " ({} with no recorded (apa,face))",
               t_rec_charge->GetEntries(), nu_fitters.size(), n_paf_fallback);
}

// Local Variables:
// mode: c++
// c-basic-offset: 4
// End:
