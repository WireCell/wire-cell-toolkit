// ClusteringTruthT0 -- give every MC cluster its TRUE t0 before the T0-corrected
// scope is built (pr_ml doc 87 realdata O282 test 2; DRAFT for Xin, not applied).
//
// Why: MC clustering runs without light (do_qlmatch false), so no cluster
// carries a flash-matched cluster_t0 or a "flash" scalar.  The all-TPC stage's
// ClusteringCathodeConnect with use_flash_t0 then vetoes every pair
// (assign_flash_t0_groups gives each unmatched cluster a singleton group), and
// the two halves of a cathode crosser stay two clusters (O282 test 3: PD-HD 0
// of 142 truth crossers joined, SBND 0 of 79).
//
// What: per cluster, the charge-weighted dominant Geant4 primary of its
// labelled points -- the rule of truth/python/train_targets.py step 1 (weight
// = blob charge / blob npoints per point; ties -> the smaller primary id) --
// read from the per-point "truth" cloud that TruthPointLabeler writes with
// primary_time on (keys prim_tid, prim_t).  The cluster gets
//   cluster_t0 = that primary's start time (ns), and
//   the scalar "flash" = flash_mark (>= 0),
// so assign_flash_t0_groups (ClusteringFuncs.cxx) puts clusters whose true
// times lie within the cathode-connect window in one group: the halves of one
// particle (or of one interaction) pass the gate, particles at different times
// stay vetoed -- the protection the flash gate gives on data.  With the job's
// trigger_offset = the lane's t_ref (PD-HD 249.562 us), T0Correction then puts
// x_corr = x_raw - dir v (t_G4 + t_ref) = the true x.
// A cluster with no labelled point, or whose dominant primary has no time
// (NaN: no truth_pf row), is left as it is (no t0, no flash: a singleton group),
// as train_targets leaves such a cluster's frame (frame_valid 0).
//
// pr_ml O307 (rev e, SBND): with main_flag on, every cluster given a true t0 also gets flag_main_cluster -- the
// analogue of a flash-matched bundle main on data (QLMatching apply_matched_t0s), so that ClusteringExamineBundles'
// collapse of a true-t0 group (use_flash_t0) is undone in the PR job by ClusteringUnmergeBundle (mode "real", which
// splits only clusters carrying the main flag), as the data chain does.  Unlabelled clusters stay non-main, as data's
// unmatched clusters.  Default false => no flag written => PD-HD / PD-VD (and every existing config) unchanged.
//
// pr_ml O324 (rev f; datalane secs 6.134 / 6.137 / 6.138): with t0_only on, the visitor sets cluster_t0 (no "flash", no
// main_flag) on its labelled clusters, by the same rule; the O301 / O305 homogenization below still runs, so a cluster lacking
// "flash" / "matched_flash_gid" gets them at the value its readers already read (-1).  It is the knob of a SECOND instance placed where the clusters' membership is
// final (rev f's jsonnet): the first instance's value is computed before the all-TPC merges and was found carried to clusters of
// another membership (the why-read: on all 69 clusters where the record's frame and cluster_t0 disagreed, this rule on the final
// cluster gives the record's primary).  An unlabelled cluster keeps whatever t0 it carries.  Default false => this file behaves
// as rev e's.
//
// Run it FIRST in the all-TPC stage, before ClusteringSwitchScope.  A NEW
// component: absent from every existing pipeline => no output changes unless a
// config names it.  Deterministic: tree order; std::map keyed by int.

#include "WireCellClus/IEnsembleVisitor.h"
#include "WireCellClus/ClusteringFuncs.h"
#include "WireCellClus/Facade_Grouping.h"
#include "WireCellClus/Facade_Cluster.h"
#include "WireCellClus/Facade_Blob.h"

#include "WireCellIface/IConfigurable.h"

#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/Units.h"
#include "WireCellUtil/Logging.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <string>
#include <vector>

class ClusteringTruthT0;
WIRECELL_FACTORY(ClusteringTruthT0, ClusteringTruthT0,
                 WireCell::IConfigurable, WireCell::Clus::IEnsembleVisitor)

using namespace WireCell;
using namespace WireCell::Clus;
using namespace WireCell::Clus::Facade;

static Log::logptr_t logger() {
    static Log::logptr_t l = Log::logger("clus.TruthT0");
    return l;
}

class ClusteringTruthT0 : public IConfigurable, public Clus::IEnsembleVisitor {
public:
    ClusteringTruthT0() {}
    virtual ~ClusteringTruthT0() {}

    void configure(const WireCell::Configuration& config) {
        m_grouping = get<std::string>(config, "grouping", m_grouping);
        m_truth_pc = get<std::string>(config, "truth_pc", m_truth_pc);
        m_flash_mark = get<int>(config, "flash_mark", m_flash_mark);
        m_time_offset = get<double>(config, "time_offset", m_time_offset);   // added to every t0 (internal units)
        m_main_flag = get<bool>(config, "main_flag", m_main_flag);           // pr_ml O307: flag_main_cluster on labelled clusters
        m_t0_only = get<bool>(config, "t0_only", m_t0_only);                 // pr_ml O324: cluster_t0 only (a re-staging pass)
    }

    WireCell::Configuration default_configuration() const {
        Configuration cfg;
        cfg["grouping"] = m_grouping;
        cfg["truth_pc"] = m_truth_pc;
        cfg["flash_mark"] = m_flash_mark;
        cfg["time_offset"] = m_time_offset;
        cfg["main_flag"] = m_main_flag;
        cfg["t0_only"] = m_t0_only;
        return cfg;
    }

    void visit(Ensemble& ensemble) const {
        auto vec = ensemble.with_name(m_grouping);
        if (vec.empty()) {
            logger()->warn("ClusteringTruthT0: no '{}' grouping, skipping", m_grouping);
            return;
        }
        Grouping& grouping = *vec.at(0);
        size_t nset = 0, nnolab = 0, nnotime = 0, nchanged = 0;
        for (Cluster* cluster : grouping.children()) {   // tree order
            std::map<int, double> weight;                // primary -> summed point weight
            std::map<int, double> time;                  // primary -> its start time
            for (Blob* blob : cluster->children()) {
                const auto& lpcs = blob->value().local_pcs();
                auto it = lpcs.find(m_truth_pc);
                if (it == lpcs.end()) continue;
                auto ap = it->second.get("prim_tid");
                auto at = it->second.get("prim_t");
                if (!ap || !at) continue;
                const auto prim = ap->elements<int>();
                const auto pt = at->elements<double>();
                const int np = blob->npoints();
                const double w = np > 0 ? std::max<double>(blob->charge() / np, 1e-9) : 1e-9;   // train_targets: max(q, 1e-9), q = charge / npoints
                for (size_t i = 0; i < prim.size() && i < pt.size(); ++i) {
                    if (prim[i] < 0) continue;
                    weight[prim[i]] += w;
                    time[prim[i]] = pt[i];
                }
            }
            if (weight.empty()) { ++nnolab; continue; }
            int best = weight.begin()->first;            // max weight; ties -> smaller id (map order)
            for (const auto& [p, w] : weight) if (w > weight[best]) best = p;
            const double t = time[best];
            if (!std::isfinite(t)) { ++nnotime; continue; }
            if (m_t0_only) {   // pr_ml O324: the re-staging pass touches cluster_t0 only
                if (std::fabs(cluster->get_cluster_t0() - (t + m_time_offset)) > 1.0 * units::ns) ++nchanged;
                cluster->set_cluster_t0(t + m_time_offset);
                ++nset;
                continue;
            }
            cluster->set_cluster_t0(t + m_time_offset);
            cluster->set_scalar<int>("flash", m_flash_mark);
            if (m_main_flag) cluster->set_flag(Flags::main_cluster);   // pr_ml O307 (data: QLMatching.cxx:1379 / :3869)
            ++nset;
        }
        // pr_ml O301: once any cluster carries "cluster_t0" / "flash", every cluster of the grouping does.  The saved
        // pctree appends the cluster_scalar clouds in child order and Dataset::append throws when a later cluster lacks
        // a key the first has, or silently drops it in the opposite order (doctest_cluster_t0_serialize.cxx).  A
        // cluster left untouched above gets the values it already reads (get_cluster_t0() = 0, "flash" = -1, the default
        // every "flash" reader uses), so its behaviour is unchanged.
        // pr_ml O305 (rev d): "matched_flash_gid" as well.  merge_clusters (ClusteringFuncs.cxx, the have_flash block)
        // writes it on a merged cluster as soon as one member has flash >= 0, which every labelled cluster now has; the
        // clusters no merge touched would lack it.  The value is the one every reader defaults to (-1): no pseudo gid,
        // so the gid readers (cathode_bundle_rescue, the gid pairings) stay off.
        if (nset > 0) {
            for (Cluster* cluster : grouping.children()) {
                cluster->set_cluster_t0(cluster->get_cluster_t0());
                cluster->set_scalar<int>("flash", cluster->get_scalar<int>("flash", -1));
                cluster->set_scalar<int>("matched_flash_gid", cluster->get_scalar<int>("matched_flash_gid", -1));
            }
        }
        if (m_t0_only) {   // pr_ml O324: a distinct line, so the first instance's line (read by d96_t0on_meas_b V) is unchanged
            logger()->info("ClusteringTruthT0 (t0_only): {} cluster(s): {} given a true t0 ({} changed), {} without labels, {} whose primary has no time",
                           grouping.children().size(), nset, nchanged, nnolab, nnotime);
        } else {
            logger()->info("ClusteringTruthT0: {} cluster(s): {} given a true t0, {} without labels, {} whose primary has no time",
                           grouping.children().size(), nset, nnolab, nnotime);
        }
    }

private:
    std::string m_grouping{"live"};
    std::string m_truth_pc{"truth"};
    int m_flash_mark{0};
    double m_time_offset{0.0};
    bool m_main_flag{false};
    bool m_t0_only{false};   // pr_ml O324
};

// Local Variables:
// mode: c++
// c-basic-offset: 4
// End:
