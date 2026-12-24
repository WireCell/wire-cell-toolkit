// ClusteringNoFlashT0 -- a cluster without a matched flash is kept, placed as at time 0, and marked (pr_ml doc 109, port stage A).
//
// Why: QLMatching writes cluster_t0 = -1e12 on every cluster that it matches to no flash.  In the T0 correction that is a shift of
// kilometres, so such a cluster would be lost to the external graph network.  Its training and its reference chain place it as at time 0
// (Xin's O712, O715), with the trigger offset taken off as for all others, and correct its charge like every other cluster's (O721).
//
// What, per cluster of the grouping:
//   - cluster_t0 at or below no_time_below, or not a number  =>  cluster_t0 = t0 (0), and the scalar "no_flash" = 1;
//   - every other cluster keeps its time and gets "no_flash" = 0 (0 on all clusters, not absent: the saved tree wants the same keys on
//     every cluster).  A cluster that already carries no_flash = 1 keeps it, so a second pass changes nothing.
//   - clear_main (default true): the main_cluster flag of a marked cluster is taken off.  The beam window gates (Steiner, TGM, STM, FC,
//     neutrino) take a MAIN cluster whose time lies in the window, and most do not ask for a flash.  The time -1e12 kept these clusters
//     out; time 0 would let them in wherever the window holds 0.
// The sign is the time and not matched_flash_gid = -1, because simulation with true times (ClusteringTruthT0) has gid -1 on every cluster.
//
// Run it after the light matching and BEFORE ClusteringSwitchScope, which makes the corrected positions, and before
// ClusteringBundleNoLight.
// Two steps take a marked cluster in by its time 0 all the same.  CreateSteinerGraph with beam_window_only (on in our jobs) keeps any cluster
// in the window, main or not: with the ProtoDUNE jobs' 10 ms it gets a graph, with SBND's 0.2 to 2.2 us it stays outside the graph (the
// network sees it in both cases).  ClusteringFlagMatchedMains with flag_unmatched (off by
// default) makes such clusters main again; do not use the two together.
//
// A NEW component: absent from every existing pipeline => no output changes unless a config names it.  Deterministic: tree order.

#include "WireCellClus/ClusteringFuncs.h"
#include "WireCellClus/Facade_Cluster.h"
#include "WireCellClus/Facade_Grouping.h"
#include "WireCellClus/IEnsembleVisitor.h"

#include "WireCellAux/Logger.h"
#include "WireCellIface/IConfigurable.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/Units.h"

#include <cmath>
#include <string>

class ClusteringNoFlashT0;
WIRECELL_FACTORY(ClusteringNoFlashT0, ClusteringNoFlashT0, WireCell::INamed, WireCell::IConfigurable, WireCell::Clus::IEnsembleVisitor)

using namespace WireCell;
using namespace WireCell::Clus;
using namespace WireCell::Clus::Facade;

class ClusteringNoFlashT0 : public Aux::Logger, public IConfigurable, public Clus::IEnsembleVisitor {
  public:
    ClusteringNoFlashT0()
      : Aux::Logger("ClusteringNoFlashT0", "clus")
    {
    }
    virtual ~ClusteringNoFlashT0() {}

    virtual Configuration default_configuration() const
    {
        Configuration cfg;
        cfg["grouping"] = m_grouping;
        cfg["t0"] = m_t0;
        cfg["no_time_below"] = m_no_time_below;
        cfg["clear_main"] = m_clear_main;
        return cfg;
    }
    virtual void configure(const Configuration& cfg)
    {
        m_grouping = get(cfg, "grouping", m_grouping);
        m_t0 = get(cfg, "t0", m_t0);                                    // the time that a cluster without a flash gets
        m_no_time_below = get(cfg, "no_time_below", m_no_time_below);    // -1e11, the limit that the toolkit's readers use for "no time"
        m_clear_main = get(cfg, "clear_main", m_clear_main);
    }

    virtual void visit(Ensemble& ensemble) const
    {
        auto vec = ensemble.with_name(m_grouping);
        if (vec.empty()) {
            log->warn("no '{}' grouping, skipping", m_grouping);
            return;
        }
        size_t nmarked = 0, nmain = 0, nodd = 0;
        const auto& clusters = vec.at(0)->children();
        for (Cluster* c : clusters) {
            const double t0 = c->get_cluster_t0();
            const bool none = !(t0 > m_no_time_below);    // also true for nan
            if (none) {
                ++nmarked;
                nodd += c->get_scalar<int>("matched_flash_gid", -1) >= 0;
                if (m_clear_main && c->get_flag(Flags::main_cluster)) {
                    ++nmain;
                    c->set_flag(Flags::main_cluster, 0);
                }
            }
            c->set_cluster_t0(none ? m_t0 : t0);
            c->set_scalar<int>("no_flash", none ? 1 : c->get_scalar<int>("no_flash", 0));
        }
        log->debug("{} of {} clusters without a flash time: placed at {} us and marked; the main flag taken off {}", nmarked, clusters.size(),
                   m_t0 / units::us, nmain);
        if (nodd) log->warn("{} cluster(s) carry the number of a matched flash but no time; marked as without a flash", nodd);
    }

  private:
    std::string m_grouping{"live"};
    double m_t0{0};
    double m_no_time_below{-1e11};
    bool m_clear_main{true};
};
