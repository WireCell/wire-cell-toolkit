#include "WireCellClus/IEnsembleVisitor.h"
#include "WireCellClus/Facade_Grouping.h"
#include "WireCellClus/Facade_Cluster.h"
#include "WireCellClus/ClusteringFuncsMixins.h"

#include "WireCellIface/IConfigurable.h"

#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/Configuration.h"
#include "WireCellUtil/Spdlog.h"
#include "WireCellUtil/Logging.h"

#include <algorithm>   // std::equal (carry_steiner's frame test)

class ClusteringSwitchScope;
WIRECELL_FACTORY(ClusteringSwitchScope, ClusteringSwitchScope,
                 WireCell::IConfigurable, WireCell::Clus::IEnsembleVisitor)

using namespace WireCell;
using namespace WireCell::Clus;
using namespace WireCell::Clus::Facade;
using namespace WireCell::PointCloud::Tree;

// A named logger so these messages flow through WCT's configured sinks
// instead of relying on the process-global default logger.
static Log::logptr_t logger() {
    static Log::logptr_t l = Log::logger("clus.SwitchScope");
    return l;
}


static void clustering_switch_scope(
        Grouping& live_grouping,
        IPCTransformSet::pointer pcts,
        const std::string& correction_name,
        bool carry_steiner
    );

class ClusteringSwitchScope : public IConfigurable, public Clus::IEnsembleVisitor, private NeedPCTS {
public:
    ClusteringSwitchScope() {}
    virtual ~ClusteringSwitchScope() {}

    void configure(const WireCell::Configuration& config) {
        NeedPCTS::configure(config);
        correction_name_ = convert<std::string>(config["correction_name"], "T0Correction");
        // pr_ml doc 87b O180: C++ default false; absent key => nothing is extracted, compared or carried => byte-identical.
        carry_steiner_ = get(config, "carry_steiner", carry_steiner_);
    }

    void visit(Ensemble& ensemble) const {
        auto live_vec = ensemble.with_name("live");
        if (live_vec.empty()) {
            logger()->warn("ClusteringSwitchScope: no 'live' grouping found, skipping");
            return;
        }
        clustering_switch_scope(*live_vec.at(0), m_pcts, correction_name_, carry_steiner_);
    }

private:
    std::string correction_name_{"T0Correction"};
    // pr_ml doc 87b O180 / O192: carry each input cluster's "steiner_pc" and "steiner_edges" (the input tree's Steiner products)
    // across separate(), onto the one part that holds all its blobs, when the T0 frame is unchanged; CreateSteinerGraph's
    // reuse_steiner then uses them.  Default false.
    bool carry_steiner_{false};
};

static void clustering_switch_scope(
    Grouping& live_grouping,
    const Clus::IPCTransformSet::pointer pcts,
    const std::string& correction_name,
    bool carry_steiner
)
{
    if (live_grouping.wpids().empty()) {
        logger()->warn("clustering_switch_scope: live grouping has no wpids, skipping");
        return;
    }

    // Snapshot the cluster list before separation modifies the grouping.
    const std::vector<Cluster*> live_clusters = live_grouping.children();

    // pr_ml doc 87b O180: the arrays the correction (re)writes on each blob's "3d" cloud (x_t0cor, plus y_cor / z_cor with a
    // transverse offset).  Only looked up when carry_steiner is on.
    std::vector<std::string> frame_names;
    if (carry_steiner) frame_names = pcts->pc_transform(correction_name)->stored_array_names();
    size_t n_with = 0, n_carried = 0, n_split = 0, n_frame = 0;

    for (Cluster* cluster : live_clusters) {
        // pr_ml doc 87b O180 (carry_steiner, default off).  separate() below builds new part clusters and destroys this one, and
        // Cluster::from() copies no node-local cloud, so the input tree's steiner_pc / steiner_edges would die here
        // (o180_review.md sec 3a).  Take them out first (a move, not a copy), and the input's corrected arrays of every blob,
        // to compare with what add_corrected_points() writes: equal bytes = the same T0 frame as the input build.  A missing
        // array counts as a different frame (fail closed: the cluster is rebuilt).
        WireCell::PointCloud::Tree::named_pointclouds_t carried;
        std::vector<std::vector<std::byte>> frame_before;
        bool frame_known = true;
        const size_t nblobs_before = cluster->nchildren();
        if (carry_steiner) {
            auto& lpcs = cluster->local_pcs();
            if (lpcs.count("steiner_pc") && lpcs.count("steiner_edges")) {
                carried.insert(lpcs.extract("steiner_pc"));
                carried.insert(lpcs.extract("steiner_edges"));
                ++n_with;
                for (Blob* blob : cluster->children()) {
                    const auto& lpc_3d = blob->local_pcs().at("3d");
                    for (const auto& name : frame_names) {
                        if (!lpc_3d.has(name)) { frame_known = false; continue; }
                        const auto by = lpc_3d.get(name)->bytes();
                        frame_before.emplace_back(by.begin(), by.end());
                    }
                }
            }
        }

        // Apply the named correction to each blob's 3d point cloud.
        // Returns a per-blob filter flag: 1 if any corrected point is inside the
        // active detector volume, 0 otherwise.
        // add_corrected_points() dispatches to the appropriate IPCTransform and
        // raises RuntimeError for unrecognised correction names.
        const std::vector<int> filter_results = cluster->add_corrected_points(pcts, correction_name);

        // pr_ml doc 87b O180: the frame test, blob by blob in child order, array by array in stored_array_names order.
        bool frame_same = false;
        if (!carried.empty() && frame_known) {
            frame_same = true;
            size_t k = 0;
            for (Blob* blob : cluster->children()) {
                const auto& lpc_3d = blob->local_pcs().at("3d");
                for (const auto& name : frame_names) {
                    const auto by = lpc_3d.get(name)->bytes();
                    if (k >= frame_before.size() || by.size() != frame_before[k].size()
                        || !std::equal(by.begin(), by.end(), frame_before[k].begin())) { frame_same = false; }
                    ++k;
                }
            }
            frame_same = frame_same && k == frame_before.size();
        }

        // Carry the flash-merge per-blob provenance across the rebuild:
        // separate() -> from() copies scalars/flags/scopes but NOT node-local
        // PCs, so the "perblob" real_cluster_id / real_cluster_main arrays
        // (persisted through the pctree tarball by the QL job's
        // save_real_cluster_id) would die here -- and they are what the Bee
        // writer's colors and TaggerCheckTGM main_component_mode="real" read.
        // Row-partition them by the same filter that partitions the blobs.
        // Absent arrays (legacy tarballs) => no-op.
        //
        // The list is one place on purpose: doc 52 defect D3 was exactly this
        // list being hardcoded to two names, so the isolated grouping's own
        // provenance ("assoc_cluster_*", doc 52 Stage 1) silently failed to
        // survive the rebuild.  Any future per-blob provenance array goes here
        // and nowhere else.  Absent arrays => no-op, hence byte-identical when
        // the writer knob is off.
        static const char* const carry_anames[] = {
            "real_cluster_id", "real_cluster_main",      // flash merge (doc 38)
            "assoc_cluster_id", "assoc_cluster_main",    // isolated grouping (doc 52)
            "real_cluster_was_main",                     // pre-merge main (doc pr/20 I)
            "nu_band_veto_role",                         // iso-band refusal (doc pr/66)
        };
        constexpr size_t n_carry = sizeof(carry_anames) / sizeof(carry_anames[0]);
        std::vector<std::vector<int>> src_carry(n_carry);
        for (size_t ic = 0; ic < n_carry; ++ic) {
            if (!cluster->has_pcarray<int>(carry_anames[ic], "perblob")) continue;
            auto sp = cluster->get_pcarray<int>(carry_anames[ic], "perblob");
            src_carry[ic].assign(sp.begin(), sp.end());
        }

        // Retrieve the correction scope registered by add_corrected_points().
        const auto correction_scope = cluster->get_scope(correction_name);

        // Set the correction scope as the cluster's default before separation so
        // that Grouping::separate() -> Cluster::from() propagates it to all children.
        cluster->set_default_scope(correction_scope);
        cluster->set_scope_transform(correction_scope, correction_name);

        // Split into two sub-clusters: id=0 (all blobs failed filter),
        // id=1 (at least one blob passed filter).
        // 'cluster' is destroyed by separate() (remove=true); do not use it after this line.
        auto separated_clusters = live_grouping.separate(cluster, filter_results, true);

        // from() (called inside separate()) already copied default_scope and
        // scope_transform to each separated cluster. Only the scope_filter is new.
        for (auto& [id, new_cluster] : separated_clusters) {
            new_cluster->set_scope_filter(correction_scope, id == 1);
            // Since doc 52 §13 (option 2) Grouping::separate() auto-carves the
            // WHOLE "perblob" dataset onto each part -- including "isolated",
            // which this visitor has always deliberately dropped (it is
            // rewritten downstream by examine_bundles).  Erase the auto-carved
            // dataset and re-attach exactly the carry list below, preserving
            // this visitor's historical output byte-for-byte.
            new_cluster->value().local_pcs().erase("perblob");
            // Re-attach the provenance rows of the blobs that went to this
            // part.  separate() keeps the blobs of each part in their source
            // order, so filtering the source array by the same group id
            // reproduces the parallel per-blob order.  Skip (fail open) on
            // any size mismatch.
            const int part_id = id;         // lambdas cannot capture a structured binding pre-C++20
            Cluster* part = new_cluster;
            auto carve = [&](const std::vector<int>& src, const char* aname) {
                if (src.empty() || src.size() != filter_results.size()) return;
                std::vector<int> sub;
                sub.reserve(src.size());
                for (size_t i = 0; i < src.size(); ++i) {
                    if (filter_results[i] == part_id) sub.push_back(src[i]);
                }
                if (sub.size() != (size_t)part->nchildren()) return;
                part->put_pcarray(sub, aname, "perblob");
            };
            for (size_t ic = 0; ic < n_carry; ++ic) {
                carve(src_carry[ic], carry_anames[ic]);
            }
        }

        // pr_ml doc 87b O180: re-attach the input's Steiner products only to a cluster that comes through whole -- one part,
        // holding every blob (separate() moves the blob nodes and keeps their order) -- in the input's T0 frame.  Otherwise they
        // are dropped here, as they always were, and CreateSteinerGraph builds the cluster.
        if (!carried.empty()) {
            if (separated_clusters.size() != 1 || separated_clusters.begin()->second->nchildren() != nblobs_before) ++n_split;
            else if (!frame_same) ++n_frame;
            else {
                auto& part_pcs = separated_clusters.begin()->second->local_pcs();
                part_pcs.insert(carried.extract("steiner_pc"));
                part_pcs.insert(carried.extract("steiner_edges"));
                ++n_carried;
            }
        }
    }
    if (carry_steiner) {
        logger()->info("clustering_switch_scope: carry_steiner: {} of {} cluster(s) carried their input steiner products; "
                       "{} had them; refused: {} not whole after the switch, {} in a different T0 frame",
                       n_carried, live_clusters.size(), n_with, n_split, n_frame);
    }
}
