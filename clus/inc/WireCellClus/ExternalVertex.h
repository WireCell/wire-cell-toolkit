/** pr_ml doc 110 (design 110_results/d110_vertex_hold_design_r1.md): vertices of an external graph that the track fit leaves where
 * they are.  Used only by TaggerCheckNeutrino's pr_fit_only = "external" path, behind two options, both off by default:
 *
 *   pr_external_vertex_hold = true      a vertex marked "hold": true stays at its file position from the start; one fit, as before
 *   pr_external_vertex_fit  = "keep"    after the cluster's fit (and close-vertex merge) the vertices that carry "fit": [legs] are
 *                                       placed by MyFCN, held there, and the cluster is fitted once more.  The path outside a
 *                                       short distance from the new vertex is kept
 *                           = "steiner" the same choice and limit, then PatternAlgorithms::fit_vertex as production calls it: it
 *                                       draws the first centimetres of every leg again over Steiner points (MyFCN::UpdateInfo)
 *                           = "refit"   the control: the same decisions, nothing placed or held, but the same second fit
 *
 * TrackFitting already respects Fit::flag_fix per vertex (its three path passes and multi_trajectory_fit skip such a vertex, and
 * do_multi_tracking does not reset it).  What a held vertex still needs is what multi_trajectory_fit, or MyFCN::UpdateInfo,
 * writes for the others: the wire and time positions and the face of its point.
 */
#ifndef WIRECELLCLUS_EXTERNALVERTEX_H
#define WIRECELLCLUS_EXTERNALVERTEX_H

// NeutrinoPatternBase.h has no include guard: PatternAlgorithms is forward-declared here (as in ExternalCloseMerge.h)
#include "WireCellClus/ExternalGraph.h"
#include "WireCellClus/PRGraph.h"
#include "WireCellClus/Facade_Cluster.h"
#include "WireCellClus/TrackFitting.h"
#include "WireCellIface/IDetectorVolumes.h"

#include <string>
#include <utility>
#include <vector>

namespace WireCell::Clus::PR {

    class PatternAlgorithms;

    /// Put one vertex at `p` and hold it there: fit point, wire and time positions, face, flag_fix.  Returns false, and changes
    /// nothing, when `p` is in no anode face or its geometry is unknown to the fitter.  The geometry is filled by the first
    /// TrackFitting::add_segment, so call this after the graph was built.
    bool hold_vertex(VertexPtr vtx, const WireCell::Point& p, Facade::Cluster& cluster, TrackFitting& tf, IDetectorVolumes::pointer dv);

    struct ExternalHoldStats { int marked{0}, held{0}, outside{0}; };

    /// hold_vertex() at its own file position (wcpt) for every vertex of `held` (ExternalGraphStats::held).  A held vertex also
    /// gets VertexFlags::kProtectedBreak, which keeps the close-vertex merge (ExternalCloseMerge) from merging it away or moving
    /// its segments; in the external path nothing else reads that flag.
    ExternalHoldStats hold_external_vertices(const std::vector<std::pair<int, VertexPtr>>& held, Facade::Cluster& cluster,
                                             TrackFitting& tf, IDetectorVolumes::pointer dv);

    /// A path whose first (front = true) or last point is replaced by `p`: the points next to that end that lie within `cut` of
    /// `p` are dropped up to the first one farther away, the rest stays, and `p` is joined straight to it.  The other end
    /// always stays.  Fewer than two points: returned as it is.  Pure function.
    std::vector<WireCell::Point> join_path(const std::vector<WireCell::Point>& pts, bool front, const WireCell::Point& p, double cut);

    struct ExternalFitOptions {
        std::string mode;          // "keep" | "steiner" | "refit"
        double max_move{0};        // a larger move is not made (<= 0: no limit)
        double cut{0};             // join_path's distance is the larger of this and twice the move ("keep")
        bool fit_exclusion{false}; // TaggerCheckNeutrino's fit_exclusion, for the second do_multi_tracking
    };
    struct ExternalFitStats {
        int marked{0};       // vertices with "fit" in this cluster
        int gone{0};         // merged away, or fewer than two legs still end there
        int no_fit{0};       // MyFCN gave no point
        int low_charge{0};   // fit_vertex's charge test keeps the old place: not held
        int too_far{0};      // above max_move: not held
        int outside{0};      // the new place is in no anode face
        int accepted{0};     // placed and held ("keep", "steiner"), or would have been ("refit")
        int refused{0};      // "steiner": accepted here, but fit_vertex made no update
        int segments{0};     // segments whose path was joined to a new vertex ("keep")
        bool refitted{false};
        std::vector<std::string> lines;   // one EXTVTXFIT line per marked vertex, in file order of first use
    };

    /// The fit options above on ONE cluster, after its do_multi_tracking (and merge).  `used` (file id, segment) says which segment
    /// carries a leg's file id now.  All new places are computed on the first fit, before anything is changed, so the result does
    /// not depend on the order of the vertices ("steiner" redraws in order, as production does).  Nothing accepted: no second fit.
    ExternalFitStats fit_external_vertices(PatternAlgorithms& pa, Graph& graph, Facade::Cluster& cluster, TrackFitting& tf,
                                           IDetectorVolumes::pointer dv, const std::vector<ExternalGraphStats::FitVtx>& tofit,
                                           const std::vector<std::pair<int, SegmentPtr>>& used, const ExternalFitOptions& opt);

}

#endif
