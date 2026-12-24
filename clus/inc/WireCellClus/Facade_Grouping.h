/** A facade over a PC tree giving semantics to otherwise nodes.
 *
 */

#ifndef WIRECELL_CLUS_FACADEGROUPING
#define WIRECELL_CLUS_FACADEGROUPING

#include "WireCellUtil/PointCloudDataset.h"
#include "WireCellUtil/PointTree.h"
#include "WireCellUtil/Point.h"
#include "WireCellUtil/Units.h"
#include "WireCellUtil/Spdlog.h"
#include "WireCellUtil/Graph.h"
#include "WireCellIface/IAnodePlane.h"
#include "WireCellIface/IAnodeFace.h"
#include "WireCellIface/IDetectorVolumes.h"
#include "WireCellIface/IFiducial.h"

#include "WireCellClus/Facade_Mixins.h"
#include "WireCellClus/Facade_Flash.h"
#include "WireCellClus/Facade_Util.h"

// Include PRGraphType for PR::Graph (it's a type alias, not a class, so can't forward declare)
#include "WireCellClus/PRGraphType.h"


// forward declare
namespace WireCell::Clus {
    class FiducialUtils;
    using FiducialUtilsPtr = std::shared_ptr<FiducialUtils>;
    class TrackFitting;
    namespace PR { struct NuBundleCensus; }
}

namespace WireCell::Clus::Facade {
    class Cluster;
    using namespace WireCell::PointCloud;

    struct GroupingCache {

        std::unordered_map<int, std::unordered_map<int, std::unordered_map<int, double >>> proj_centers;
        std::unordered_map<int, std::unordered_map<int, std::unordered_map<int,double >>> pitch_mags;

        // what cluster_wpids the grouping has.
        std::set<WireCell::WirePlaneId> cluster_wpids;
        std::set<WireCell::WirePlaneId> dv_wpids;

        mapfp_t<Tree::Scope> ctpc_scopes;

        // #381 if you give a crap about dead_winds.  

        // detector volume
        std::map<int, std::map<int, double> > map_time_offset;
        std::map<int, std::map<int, double> > map_drift_speed;
        std::map<int, std::map<int, double> > map_tick;
        std::map<int, std::map<int, std::map<int, double> > > map_wire_angles;
        std::map<int, std::map<int, int> > map_drift_dir;
        std::map<int, std::map<int, int> > map_nticks_per_slice;
        std::map<int, std::map<int, std::map<int, IChannel::vector> > > map_plane_channels;

        // Simple wire data cache organized by APA/face
        struct WireDataCache {
            // [plane][time_slice][wire_index] -> (charge, uncertainty)
            std::array<std::unordered_map<int, std::unordered_map<int, std::pair<double, double> >>, 3> charge_data;
            
            // [plane][wire_index] -> (start_x_position, end_x_position)
            std::array<std::map<int, std::pair<double, double>>, 3> dead_wires;

            // Hand-declared "dead gap" W winds (collection plane only):
            // [W wire_index] -> (xbeg, xend).  A W wind maps to a single z over the
            // full y extent, so these define a full-vertical dead COLUMN treated as
            // dead on all three planes (see Grouping::in_dead_gap).  Default empty.
            std::map<int, std::pair<double, double>> dead_gap_w;

            // Track which planes have been cached
            std::array<bool, 3> cached = {false, false, false};
        };
        
        // [apa][face] -> WireDataCache
        mutable std::unordered_map<int, std::unordered_map<int, WireDataCache>> wire_caches;
    };

    // Give a node "Grouping" semantics.  A grouping node's children are cluster
    // nodes that are related in some way.
    class Grouping : public NaryTree::FacadeParent<Cluster, points_t>,
                     public Mixins::Cached<Grouping, GroupingCache> {

        std::map<int, IAnodePlane::pointer> m_anodes;
        IDetectorVolumes::pointer m_dv{nullptr};
        // doc pdvd/36; see set_ctpc_aniso_metric().  Default OFF = legacy.
        bool m_ctpc_aniso_metric{false};
        // doc icarus/04 sec 8; see set_dead_region().  Default null = no region.
        IFiducial::pointer m_dead_region{nullptr};
        // doc pdvd/138; see set_ref_bridge_cap().  Default 0/0 = OFF = legacy (no cap).
        double m_ref_bridge_cap_cm{0};
        int m_ref_bridge_cap_pts{0};
        // doc pdvd/140 sec 3; see set_ctpc_3d_support().  Default 0 = OFF = legacy (2D-only validation).
        double m_ctpc_3d_support{0};
        // doc pdvd/141 sec 4; see set_ref_bridge_3d_support().  Default 0/0 = OFF = legacy.
        double m_ref_bridge_3d_support{0};
        int m_ref_bridge_3d_exempt_pts{0};

        // Memoized per-(apa,face,pind) state for kd2d().  The scope string ("ctpc_a*f*p*")
        // depends only on the indices, not on event content, so it is built once per key
        // instead of via boost::format on every kd2d() call -- that format was ~40% of
        // clustering CPU (see clustering-timing-profile.md §2).  We additionally cache the
        // resolved ScopedView* and a pointer to its "indices valid" flag so that, while the
        // flag is true, kd2d() returns the view's k-d tree directly and skips the
        // scoped_view() Scope hash-lookup (~16% of clustering, §4); the flag is cleared by
        // the tree on any insert/remove, dropping us back to the safe scoped_view() path.
        // Both pointers are stable: the ctpc scoped views are never erased (one ScopedView
        // per (tree,scope), verified).  All output-identical.
        struct kd2d_cache_t {
            Tree::Scope scope;
            const Tree::ScopedView<float_t>* sv{nullptr};
            const bool* valid{nullptr};
        };
        mutable std::map<int, std::map<int, std::map<int, kd2d_cache_t>>> m_kd2d_scope_cache;

        // Memoized per-(apa,face) conversion constants.  These copy values out
        // of the GroupingCache nested maps (wire angles, pitch, projection
        // center, time offset, drift speed, tick) plus the IAnodeFace pointer,
        // all of which are fixed for the lifetime of this grouping.
        // convert_3Dpoint_time_ch() and has_closest_point() run per point per
        // plane inside the good-point tests, where the nested .at() map chains,
        // a per-call std::vector for the angles and the by-value
        // IAnodePlane::faces() vector dominated their cost.  Output-identical:
        // the memo holds exactly the values those lookups return.
        struct fastgeom_t {
            std::array<double, 3> angle, pitch, center;
            double time_offset, drift_speed, tick;
            IAnodeFace::pointer iface;
            // doc pdvd/36: the ctpc lattice constants for the anisotropic
            // metric (CtpcAnisoMetric.h).  drift_step = nticks_live_slice *
            // tick * drift_speed is the x edge of a ctpc cell; yscale[pind] =
            // min(1, drift_step / pitch[pind]) is the pitch-axis scale.  Both
            // are filled unconditionally (one multiply and three divides per
            // (apa, face), once) but only READ when m_ctpc_aniso_metric is on.
            double drift_step{0.0};
            std::array<double, 3> yscale{1.0, 1.0, 1.0};
            // doc sbnd_xin/119 round 3: the rest of what the per-point projection used to
            // re-derive on every call.  cos_angle/sin_angle are cos/sin of angle[pind]; xsign and
            // xorig are the two IAnodeFace constants drift2time() dug out of
            // anodeface->planes()[2]->wires().front()->center() per call.  Same reasoning, and
            // the same output-identity argument, as the memo above: these hold exactly the values
            // the per-call derivation returns.  On SBND nuecc evt 2925 that derivation was 4.2 %
            // of the job in drift2time and a further ~1.4 % in sin/cos under point2wind.
            std::array<double, 3> cos_angle{}, sin_angle{};
            double xsign{0.0}, xorig{0.0};
        };
        // Dense by key = apa*2+face (called per point in the good-point
        // tests; a hash lookup here was ~5% of busy clustering).  unique_ptr
        // keeps the returned references stable across growth.
        mutable std::vector<std::unique_ptr<fastgeom_t>> m_fastgeom;
        const fastgeom_t& fastgeom(const int apa, const int face) const;

        /// TODO: remove these in the future
        // IAnodePlane::pointer m_anode{nullptr};
        // TPCParams m_tp{};  // use default value by default.

       public:

        Grouping() : Mixins::Cached<Grouping, GroupingCache>(*this, "grouping_scalar") {}

        /// Incrementally set the ident number on clusters in children-order.
        ///
        /// The sort_order names a sorting algorithm.
        /// - tree :: use as-is child-order
        /// - size :: use cluster_less() order
        /// - * :: anything else leaves clusters unchanged.
        /// 
        /// Note, convention is to start counting from 1.
        void enumerate_idents(const std::string& sort_order="tree", int start=1);


        /// Separate a cluster into many according to groups.
        ///
        /// The return map represents loaned Clusters.  This Grouping retains
        /// ownership.
        /// 
        /// This overrides (and calls) the NaryTree::FacadeParent base class
        /// method.  See its documentation for reference.  This method will the
        /// idents of the separated clusters to that of the input cluster.
        ///
        /// Note, the setting of IDs are not strongly constrained.  Algorithms
        /// are cautioned to NOT assume any particular ID assignment rule.  See
        /// enumerate_idents() and the "mabc.org" document.
        virtual
        std::map<int, Cluster*> separate(Cluster*& cluster,
                                         const std::vector<int> groups,
                                         bool remove=false,
                                         bool notify_value=true);

        /// Merge, enforcing the "perblob" row-order invariant.
        ///
        /// These overloads HIDE the NaryTree::FacadeParent merge() methods on
        /// purpose (clus/docs/perblob_invariant.md): the base merge appends
        /// each part's blob children at the END of the target's child list
        /// but knows nothing of the cluster-level N-row "perblob" Dataset
        /// whose row i must describe child i.  separate() above carves that
        /// Dataset across the survivor and the splits; these merges
        /// concatenate the parts' Datasets onto the target's in the SAME
        /// order the children are adopted, so any separate/merge sequence
        /// keeps row i == child i with no caller-side realign.  When the
        /// Datasets cannot be concatenated truthfully (a stale row count, a
        /// part carrying no Dataset while others do, mismatched key sets)
        /// the target's Dataset is DROPPED with a warning -- a loud absence
        /// instead of a silent misalignment.  Clusters carrying no "perblob"
        /// Dataset pay one map lookup each and are otherwise untouched, and
        /// the returned cc array is exactly the base merge's.
        ///
        /// The map version keeps the base behavior of using the map keys as
        /// the returned cc group ids.  With keep=true the emptied part
        /// shells survive; any "perblob" entry they still hold is erased
        /// (their children are gone).
        std::vector<int> merge(std::map<int, Cluster*>& splits,
                               Cluster* target,
                               bool keep=false, int existingID=-1);
        std::vector<int> merge(std::vector<Cluster*>& parts,
                               Cluster* target=nullptr,
                               bool keep=false, int existingID=-1);
        template<typename ChildIt>
        std::vector<int> merge(ChildIt cbeg, ChildIt cend,
                               Cluster* target=nullptr,
                               bool keep=false, int existingID=-1)
        {
            std::vector<Cluster*> parts(cbeg, cend);
            return merge(parts, target, keep, existingID);
        }


        // TODO: remove this in the future
        // void set_params(const TPCParams& tp) { m_tp = tp; }
        void set_params(const WireCell::Configuration& cfg);
        // const TPCParams& get_params() const { return m_tp; }

        std::tuple<double, double, double> wire_angles(const int apa, const int face) const { return {cache().map_wire_angles.at(apa).at(face).at(0), cache().map_wire_angles.at(apa).at(face).at(1), cache().map_wire_angles.at(apa).at(face).at(2)}; }
        std::map<int, std::map<int, double> > get_tick() const { return cache().map_tick;}
        std::map<int, std::map<int, double> > get_time_offset() const { return cache().map_time_offset;}
        std::map<int, std::map<int, double> > get_drift_speed() const { return cache().map_drift_speed;}
        std::map<int, std::map<int, int> > get_drift_dir() const { return cache().map_drift_dir;}
        std::map<int, std::map<int, int> > get_nticks_per_slice() const { return cache().map_nticks_per_slice;}

        /// Build the Facade::Flash for a given row of the grouping-level "flash"
        /// PC (owns the flashlight-join walk).  Returns an invalid Flash
        /// (operator bool() == false) if there is no "flash" PC or the index is
        /// out of range.  Cluster::get_flash() delegates here.
        ::WireCell::Clus::Facade::Flash flash_at(int flash_index) const;

        /// Enumerate ALL flashes from the grouping-level optical PCs (the
        /// pre-match read path).  Empty if there is no "flash" PC.
        std::vector<::WireCell::Clus::Facade::Flash> flashes() const;

        /// Resolve a flash by its globally-unique matched-flash gid, read from
        /// the merge-safe "opflash" PC (gid/time/ch/pe, one row per
        /// (flash, channel); written by QLMatching::write_opflash_pc and
        /// concatenated across inputs by its root_pcs_to_merge).
        ///
        /// Why this exists.  The canonical "flash" PC is NOT merge-safe: the
        /// multi-APA merge keeps only the PRIMARY input's list, so the "flash"
        /// row index a cluster stores (Cluster::get_flash()) is meaningless for
        /// clusters matched on any other input.  "opflash" survives the merge
        /// intact and its gid is the same number QLMatching stamps on the
        /// cluster as "matched_flash_gid", so this path resolves every matched
        /// cluster, on every input.  See Cluster::get_matched_flash().
        ///
        /// Returns an invalid Flash (operator bool() == false) when gid < 0,
        /// when there is no "opflash" PC, or when no row carries that gid.
        ///
        /// PRECONDITION -- gid uniqueness.  QLMatching builds
        ///   gid = gid_side * 1000000 + index-into-this-input's-flash-list
        /// with gid_side = the input's anode ident (SBND production), which is
        /// unique across inputs.  A config setting `opflash_phys_gid` makes
        /// gid_side the flash's PHYSICAL drift side instead, and two inputs
        /// holding DIFFERENT flash lists can then emit the same gid.  This
        /// method detects that (a channel appearing twice under one gid) and
        /// returns an invalid Flash rather than a silently doubled PE sum.  Do
        /// not enable a gid-resolving consumer on such a config until its gid
        /// encoding has been checked.  (sbnd_xin/docs/99)
        ::WireCell::Clus::Facade::Flash flash_by_gid(int gid) const;
        IChannel::vector get_plane_channels(const int apa, const int face, const WirePlaneLayer_t layer) const{return cache().map_plane_channels.at(apa).at(face).at(layer);}
        std::shared_ptr<const WireCell::IChannel> get_plane_channel_wind(const int apa, const int face, const WirePlaneLayer_t layer, const int wind) const{ return cache().map_plane_channels.at(apa).at(face).at(layer).at(wind);}

        /// Set other's non-tree info on this.
        ///
        /// This may be appropriate when making a new grouping from an existing
        /// grouping.  It will transfer information not related to the PC tree
        /// such as the any anodes.  It specifically does not transfer any
        /// information about children clusters.
        void from(const Grouping& other);

        /// TODO: remove this in the future
        void set_anodes(const std::vector<IAnodePlane::pointer>& anodes);
        const IAnodePlane::pointer get_anode(const int ident) const;  // also apa

        void set_detector_volumes(const IDetectorVolumes::pointer dv) { m_dv = dv; }
        // const IDetectorVolumes::pointer get_detector_volumes() const { return m_dv; }

        /// doc pdvd/36: switch the two ctpc radius queries
        /// (get_closest_points / has_closest_point, and through them every
        /// good-point test and charge average on this grouping) from the
        /// legacy isotropic Euclidean metric to the lattice-normalised one of
        /// CtpcAnisoMetric.h: d^2 = dx^2 + (s*dy)^2 with s = min(1,
        /// drift_step/pitch) per (apa, face, plane).  OFF (default) is the
        /// legacy code path, statement for statement.  ON is the identity on
        /// any plane whose pitch is finer than the drift step (SBND: 3.13 mm
        /// step vs 3.00 mm pitch, s clamps to 1) and loosens only the pitch
        /// axis elsewhere (PDVD U/V s = 0.387, W 0.581; PDHD ~0.67; uBooNE
        /// 0.73 -- its 2.20 mm step is FINER than its 3.00 mm pitch, so it is
        /// not the identity there and must stay OFF).  Set once per job by
        /// MultiAlgBlobClustering::load_grouping from its "ctpc_aniso_metric"
        /// config key, and carried to derived groupings by from().  It is a
        /// grouping-wide property on purpose: every ctpc caller must see the
        /// same metric, or the good-point tests, the connectors and the
        /// charge averages disagree about what "within 0.6 cm" means.
        void set_ctpc_aniso_metric(bool on) { m_ctpc_aniso_metric = on; }
        bool ctpc_aniso_metric() const { return m_ctpc_aniso_metric; }

        /// doc pdvd/138: cap on the unconditional reference-layer bridge of
        /// connect_graph_with_reference (the closest-point MST edge between two
        /// connected components that the CTPC layer left disconnected).  When
        /// both are > 0 and a reference cluster is in use, an MST bridge longer
        /// than cap_cm whose smaller component holds fewer than cap_pts points
        /// is NOT added (the piece stays its own component; find_other_segments
        /// then has no route to it).  Set once per job by
        /// MultiAlgBlobClustering::load_grouping from its "ref_bridge_cap_cm" /
        /// "ref_bridge_cap_pts" keys and carried to derived groupings by from().
        /// Default 0/0 = OFF = legacy, byte-identical.
        void set_ref_bridge_cap(double cap_cm, int cap_pts) { m_ref_bridge_cap_cm = cap_cm; m_ref_bridge_cap_pts = cap_pts; }
        double ref_bridge_cap_cm() const { return m_ref_bridge_cap_cm; }
        int ref_bridge_cap_pts() const { return m_ref_bridge_cap_pts; }

        /// doc pdvd/140 sec 3: 3D support radius of the CTPC-layer bridge validation of
        /// connect_graph_ctpc_with_reference.  The legacy walk counts a 1 cm step of a
        /// candidate bridge as bad when the 2D wire charge does not support it
        /// (is_good_point); after deghosting the 2D charge still holds the removed
        /// ghost charge, so a bridge across space the 3D image no longer occupies
        /// keeps its support.  When > 0 a step is ALSO bad when the cluster being
        /// graphed has no point within this distance of it (same kill rule).  NOT a
        /// job-wide setting and NOT carried by from(): CreateSteinerGraph sets it while it processes a
        /// cluster (key "ctpc_3d_support_cm") and resets it.  That span INCLUDES the stage's retile, so the
        /// "ctpc_ref_pid" graph ImproveCluster_2 builds inside the retile sees the value too (doc 140 sec 3.1).
        /// Default 0 = OFF = legacy, byte-identical.
        void set_ctpc_3d_support(double r) { m_ctpc_3d_support = r; }
        double ctpc_3d_support() const { return m_ctpc_3d_support; }

        /// doc pdvd/141 sec 4: 3D support test of the reference-layer bridges of
        /// connect_graph_with_reference (the closest-point MST / direction edges between
        /// components the CTPC layer left apart; no image test in the legacy code).  When
        /// r > 0 a bridge longer than 3 cm is walked in 1 cm steps and a step is bad when
        /// the cluster being graphed has no point within r of it; the bridge is refused on
        /// the CTPC layer's kill rule (more than 7 bad steps, or more than 2 and at least
        /// 75 % of the steps).  A bridge whose smaller component holds at least exempt_pts
        /// points (all its points) is never refused; exempt_pts 0 = no exemption.  Scoped
        /// like set_ctpc_3d_support(): CreateSteinerGraph sets it for the Steiner base
        /// graph of one cluster and resets it; NOT carried by from().  Default 0 = OFF =
        /// legacy, byte-identical.
        void set_ref_bridge_3d_support(double r, int exempt_pts) { m_ref_bridge_3d_support = r; m_ref_bridge_3d_exempt_pts = exempt_pts; }
        double ref_bridge_3d_support() const { return m_ref_bridge_3d_support; }
        int ref_bridge_3d_exempt_pts() const { return m_ref_bridge_3d_exempt_pts; }

        /// doc icarus/04 sec 8: a 3-D region with no data (ICARUS: the slab
        /// |z| of a few cm where an anode's two faces meet and the Collection
        /// plane records no charge).  A point inside it counts as dead on all
        /// three planes in is_good_point / is_good_point_wc / test_good_point
        /// and get_closest_dead_chs, and the path walkers treat an off-face
        /// step inside it as dead instead of bad.  Unlike the W-wind dead gap
        /// (in_dead_gap) it is geometric, so it works for any wire angle and
        /// across the face boundary.  Set once per job by
        /// MultiAlgBlobClustering::load_grouping from its "dead_region" config
        /// key.  Null (default) = no region, every test is the legacy path.
        void set_dead_region(IFiducial::pointer fid) { m_dead_region = fid; }
        bool in_dead_region(const geo_point_t& point) const {
            return m_dead_region && m_dead_region->contained(point);
        }

        // Return a value representing the content of this grouping.
        size_t hash() const;

        std::set<WireCell::WirePlaneId> wpids() const { return cache().cluster_wpids; }
        std::set<WireCell::WirePlaneId> dv_wpids() const { return cache().dv_wpids; }

        // icarus/docs/04 (G1): the (apa, face) a tagger falls back to for an
        // uncontained vertex.  (0, 0) -- the legacy fallback -- whenever the
        // detector volumes carry that face (uBooNE, SBND, PDHD, PDVD, ICARUS
        // east), else the lowest (apa, face) they do carry (ICARUS west,
        // anodes {2,3}, where the keyed lookups wire_angles(0,0) /
        // get_drift_dir().at(0) would throw).  (0, 0) with no detector volumes.
        std::pair<int, int> fallback_apa_face() const { return fallback_apa_face(cache().dv_wpids); }
        static std::pair<int, int> fallback_apa_face(const std::set<WireCell::WirePlaneId>& ws) {
            for (const auto& w : ws) {
                if (w.apa() == 0 && w.face() == 0) return {0, 0};
            }
            if (ws.empty()) return {0, 0};
            std::pair<int, int> best{ws.begin()->apa(), ws.begin()->face()};
            for (const auto& w : ws) best = std::min(best, std::make_pair(w.apa(), w.face()));
            return best;
        }

        const std::map<int, mapfp_t<std::map<int, std::pair<double, double>>>>& all_dead_winds() const;
        std::map<int, std::pair<double, double>>& get_dead_winds(const int apa, const int face, const int pind) const;

        /// @brief Mutable W-only "dead gap" registry for (apa, face): hand-declared
        /// W winds whose full-vertical column is treated as dead on all planes.
        /// Populated by PointTreeBuilding from inject_dead_winds entries flagged gap.
        std::map<int, std::pair<double, double>>& get_dead_gap_winds(const int apa, const int face) const;
        

        using sv2d_t = Tree::ScopedView<float_t>;
        using kd2d_t = sv2d_t::nfkd_t;
        using kd_results_t = kd2d_t::results_type;

        const kd2d_t& kd2d(const int apa, const int face, const int pind) const;

        const std::unordered_map<int, std::unordered_map<int, std::unordered_map<int, double >>>& proj_centers() const {
            return cache().proj_centers;
        }
        const std::unordered_map<int, std::unordered_map<int, std::unordered_map<int, double >>>& pitch_mags() const {
            return cache().pitch_mags;
        }

        /// @param pitch_frac doc pdvd/32 round 3: per-plane floor on `radius`,
        /// expressed as a fraction of that plane's wire pitch.  The ctpc is an
        /// exact (drift-step x pitch) lattice (PointTreeBuilding.cxx:312,313),
        /// so a radius below half a pitch cannot be satisfied for a whole band
        /// of phases however much charge is present -- at PDVD's 0.765 cm U/V
        /// pitch the shipped 0.2 cm spans 0.52 of a pitch and an interior
        /// trajectory point passes only 17.5 % of the time, against 62.4 % at
        /// SBND's 0.300 cm.  Applied as max(radius, pitch_frac*pitch[plane]),
        /// so it can only ever LOOSEN a plane's test and is inert wherever the
        /// pitch is fine enough (at 0.6: SBND/uBooNE 0.180 cm < 0.200 cm =>
        /// byte-identical; PDHD 0.280 cm and PDVD 0.306/0.459 cm => loosened).
        /// 0 (the default at every call site) => r == radius => no fastgeom
        /// lookup and no behaviour change.
        bool is_good_point(const geo_point_t& point, const int apa, const int face, const double radius = 0.6 * units::cm, const int ch_range = 1,
                           const int allowed_bad = 1, const double pitch_frac = 0.0) const;
        // In Facade_Grouping.h, inside the Grouping class declaration
        bool is_good_point_wc(const geo_point_t& point, const int apa, const int face, const double radius = 0.6 * units::cm, 
                            const int ch_range = 1, const int allowed_bad = 1) const;
        // In the Grouping class declaration in Facade_Grouping.h
        std::vector<int> test_good_point(const geo_point_t& point, const int apa, const int face, 
                                double radius = 0.6 * units::cm, int ch_range = 1) const;
        /// Allocation-free form of the above: fills a caller-owned [6] instead of
        /// returning a freshly heap-allocated 6-element vector.  The per-pair 1 cm
        /// path walks in connect_graph_relaxed{,_strict} call this once per step,
        /// millions of times per busy cluster, and each of those was an
        /// allocate-fill-move-free round trip for 24 bytes.  Same computation, same
        /// values, same order; the vector form below now delegates to it, so the two
        /// cannot drift.
        void test_good_point(const geo_point_t& point, const int apa, const int face,
                             int (&num_planes)[6],
                             double radius = 0.6 * units::cm, int ch_range = 1) const;


        /// @brief All ctpc points of one plane within `radius` of `point`
        /// (the point is projected to the plane's (x, y) lattice first).
        /// Pairs of (flat index into the plane's ctpc, SQUARED isotropic
        /// distance).  With ctpc_aniso_metric() on, membership is decided by
        /// the lattice-normalised ellipse of CtpcAnisoMetric.h instead of the
        /// circle; the distances stay isotropic (physical length squared).
        /// @param point
        /// @param radius
        /// @param face
        /// @param pind plane index
        /// @return
        kd_results_t get_closest_points(const geo_point_t& point, const double radius, const int apa, const int face, int pind) const;

        /// @brief Existence-only form of get_closest_points: true iff at least one ctpc
        /// point for this plane lies within `radius` of `point`.  Uses a single
        /// nearest-neighbour (knn=1) query instead of collecting every in-radius point, for
        /// the callers (good-point tests) that only need `size() > 0`.  Matches
        /// get_closest_points(...).size() > 0 exactly (same projection; nanoflann's radius
        /// search keeps points with dist < radius^2, so the same strict comparison is used).
        /// With ctpc_aniso_metric() on it answers the same ellipse as
        /// get_closest_points, exactly (CtpcAnisoMetric.h).
        bool has_closest_point(const geo_point_t& point, const double radius, const int apa, const int face, int pind) const;

        /// @brief true if the point is within the dead region, [wind+ch_range, wind-ch_range] and [xmin, xmax]
        bool get_closest_dead_chs(const geo_point_t& point, const int ch_range, const int apa , const int face, int pind) const;

        /// @brief true if the point's W projection falls in a hand-declared dead-gap
        /// W wind (within ch_range, x in window).  A dead W wind spans the full
        /// vertical column, so this flags the whole gap (all three planes treated as
        /// dead).  Always false when the gap registry is empty (default).
        bool in_dead_gap(const geo_point_t& point, const int ch_range, const int apa, const int face) const;

        /// @brief convert_3Dpoint_time_ch
        std::tuple<int, int> convert_3Dpoint_time_ch(const geo_point_t& point, const int apa, const int face, const int pind) const;
        /// @brief doc pdvd/101: the UNROUNDED wire coordinate convert_3Dpoint_time_ch
        /// rounds (wire k's centre at k).  std::round of it is exactly that wind.
        double convert_3Dpoint_wire_cont(const geo_point_t& point, const int apa, const int face, const int pind) const;
        /// @brief the UNROUNDED tick of convert_3Dpoint_time_ch: std::round of it is exactly that tind
        double convert_3Dpoint_time_cont(const geo_point_t& point, const int apa, const int face) const;
        // In class Grouping definition
        /// @param wire  local wire index within the plane (NOT global channel number)
        std::pair<double,double> convert_time_wire_2Dpoint(const int timeslice, const int wire, const int apa, const int face, const int plane) const;

        /// @brief Get number of points for a given plane
        /// @param plane The plane index (0=U, 1=V, 2=W)
        /// @return Number of points in the specified plane
        size_t get_num_points(const int apa, const int face, const int pind) const;

        // In Facade_Grouping.h, add to public section:
        double get_ave_3d_charge(const geo_point_t& point, const int apa, const int face, const double radius = 0.3 * units::cm) const;
        double get_ave_charge(const geo_point_t& point, const int apa, const int face, const int pind,  const double radius = 0.3 * units::cm) const;

        bool is_blob_plane_bad(const Blob* blob, int plane, double cut_ratio = 0.5) const; 

        /// @brief Get ranges of dead channels that overlap with given time and channel window
        /// @param min_time Minimum time
        /// @param max_time Maximum time  
        /// @param min_ch Minimum channel
        /// @param max_ch Maximum channel
        /// @param face Face number
        /// @param pind Plane index
        /// @param flag_ignore_time If true, ignore time window check
        /// @return Vector of pairs representing ranges of dead channels
        std::vector<std::pair<int, int> > get_overlap_dead_chs(const int min_time, const int max_time, 
            const int min_ch, const int max_ch, const int apa, const int face, const int pind, 
            const bool flag_ignore_time=false) const;

        // In Facade_Grouping.h, inside the Grouping class public section:
        std::map<int, std::pair<int, int>> get_all_dead_chs(const int apa, const int face, const int pind, int expand = 0) const;
        // Get overlapping good channel charges in a time-channel window
        std::map<std::pair<int,int>, std::pair<double,double>> get_overlap_good_ch_charge(
            int min_time, int max_time, int min_ch, int max_ch, const int apa, 
            const int face, const int pind) const;

        // Get wire charge and uncertainty for specific wire/time
        std::pair<double, double> get_wire_charge(int apa, int face, int plane,
                                                int wire_index, int time_slice) const;

        // Read-only view of the cached charge row for one (apa, face, plane,
        // time_slice): wire_index -> (charge, uncertainty), or nullptr when
        // the slice has no data.  The same data get_wire_charge() consults,
        // exposed so per-blob wire loops can hoist the per-wire
        // cache()/find(time_slice) chain (doc 54 round 2).
        const std::unordered_map<int, std::pair<double, double>>*
        wire_charge_row(int apa, int face, int plane, int time_slice) const;
        
        // Check if a wire is dead at a specific time
        bool is_wire_dead(int apa, int face, int plane, 
                        int wire_index, int time_slice) const;

        // We override this from Mixins::Cached in order to inject propagation of the
        // utter garbage handling of dead_winds.  If someone fixes that, this
        // method may be removed.  #381.
        virtual void clear_cache() const;

      public:
        // The grouping is simply a bus to maybe hold this object.  See
        // MakeFiducialUtils as an ensemble visitor to construct and add a
        // FiducialUtils.
        FiducialUtilsPtr get_fiducialutils() const { return m_fiducialutils; }
        void set_fiducialutils(FiducialUtilsPtr fd) { m_fiducialutils = fd; }

        // TrackFitting storage for track fitting data
        // Visitors like TaggerCheckNeutrino can store their TrackFitting here
        // for access by other components (e.g., bee output in MABC, UbooneMagnifyTrackingSink)
        // The PRGraph is accessible via get_track_fitting()->get_graph()
        std::shared_ptr<WireCell::Clus::TrackFitting> get_track_fitting() const { return m_track_fitting; }
        void set_track_fitting(std::shared_ptr<WireCell::Clus::TrackFitting> tf) { m_track_fitting = tf; }

        // Named TrackFitting slots so several taggers can each persist their own
        // fitter without colliding with the unnamed slot the neutrino-PR chain
        // uses (e.g. TaggerCheckSTM save_stm_fit stores under "stm" for
        // SbndMagnifyTrackingVisitor).  Unknown name returns nullptr.
        std::shared_ptr<WireCell::Clus::TrackFitting> get_track_fitting(const std::string& name) const {
            auto it = m_named_track_fitting.find(name);
            return it == m_named_track_fitting.end() ? nullptr : it->second;
        }
        void set_track_fitting(const std::string& name, std::shared_ptr<WireCell::Clus::TrackFitting> tf) {
            m_named_track_fitting[name] = tf;
        }

        // Convenience accessor for PRGraph (delegates to TrackFitting)
        std::shared_ptr<WireCell::Clus::PR::Graph> get_pr_graph() const;

        // sbnd_xin/docs/109: TaggerCheckNeutrino's selection census (per-bundle
        // reasons, event counters, the flash table), carried to the ROOT
        // writers the same way the TrackFitting is.  Null unless
        // TaggerCheckNeutrino's nu_provenance knob is on.  Not a PC array, so
        // it is never serialized.
        std::shared_ptr<const WireCell::Clus::PR::NuBundleCensus> get_nu_census() const { return m_nu_census; }
        void set_nu_census(std::shared_ptr<const WireCell::Clus::PR::NuBundleCensus> c) { m_nu_census = c; }

      private:
        FiducialUtilsPtr m_fiducialutils;
        std::shared_ptr<WireCell::Clus::TrackFitting> m_track_fitting;
        std::map<std::string, std::shared_ptr<WireCell::Clus::TrackFitting>> m_named_track_fitting;
        std::shared_ptr<const WireCell::Clus::PR::NuBundleCensus> m_nu_census;

        // Build cache for a specific APA/face/plane
        void build_wire_cache(int apa, int face, int plane) const;

      protected:
        // Receive notification when this facade is created on a node. #381.
        virtual void on_construct(node_type* node);

        virtual void fill_cache(GroupingCache& cache) const;

        virtual void fill_dv_cache(GroupingCache& cache) const;


    };
    std::ostream& operator<<(std::ostream& os, const Grouping& grouping);

    // Dump the grouping to a string eg for debugging.  Level 0 dumps info about
    // just the grouping, 1 includes info about the clusters and 2 includes info
    // about the blobs.
    std::string dump(const Grouping& grouping, int level = 0);

}  // namespace WireCell::Clus::Facade

template <> struct fmt::formatter<WireCell::Clus::Facade::Grouping> : fmt::ostream_formatter {};

#endif
