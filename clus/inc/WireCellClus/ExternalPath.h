/** pr_ml doc 119 (Xin's O781, O784): where a held track end stands in the fit of an external graph.
 *
 * A vertex marked "hold" in the graph file is the free end of one track segment, at the network's key point.  Its place for the fit:
 *   1. along the track the full step back (a number per detector),
 *   2. across the track the nearest point of the line that a FREE fit gave the segment, drawn on straight beyond its end.
 * The fit then keeps the end there.  Port of d119_stepfit_r1.py (move) and d119_across_r1b.py (move, "path") in
 * wcp-porting-validation, pr_ml/docs/119_results/scripts; reference: the fits of 119_results/d119_reffit_r3_page.md.
 *
 * Positions in WCT units as in ExternalGraph; they are rounded to 0.0001 mm, as in a graph file.
 */
#ifndef WIRECELLCLUS_EXTERNALPATH
#define WIRECELLCLUS_EXTERNALPATH

#include "WireCellClus/ExternalGraph.h"
#include "WireCellClus/ExternalVertex.h"

#include <functional>
#include <optional>
#include <vector>

namespace WireCell::Clus::PR {

    /// What became of the held ends; the first five add up to all of them.
    struct ExternalPathStats {
        int across{0};         // moved to the free fit's line
        int no_fit{0};         // the free fit has no such segment
        int no_line{0};        // too short for a direction
        int turned{0};         // the free fit's segment runs another way there
        int far{0};            // the shift would be above 10 mm
        int short_{0};         // the segment would be shorter than 30 mm
        int stepped{0};        // moved along the track before that
        int low{0};            // ends with little charge that took the other step (EndStep), whatever it is
        std::vector<int> not_across;    // the segments with a held end that was not moved across, once per such end
    };

    /// The fitted points of a segment of the file by its id; empty = none.
    using FittedPoints = std::function<std::vector<WireCell::Point>(int)>;

    /// A copy of the graph with its held ends in their places; vertices and segment points move together.
    ExternalGraph place_held_ends(const ExternalGraph& eg, double step, const FittedPoints& fitted, ExternalPathStats& stats);

    /// The charge per length (electrons per length unit) that a fit gave the last `length` of a line at its end nearest to p.
    /// Nothing if fewer than two points or no length stand there.
    std::optional<double> end_charge(const std::vector<Fit>& fits, const WireCell::Point& p, double length);

    /// The step of one end: `step`, or `low_step` where the free fit's charge per length at the end is known and below `low_charge`.
    /// The step was read from stopping protons, whose ends carry much charge.  low_charge = 0: every end takes `step`.  A negative
    /// step goes outward.
    struct EndStep {
        double step{0}, low_charge{0}, low_step{0};
        std::function<std::optional<double>(int id, const WireCell::Point& end)> charge{};
    };
    ExternalGraph place_held_ends(const ExternalGraph& eg, const EndStep& step, const FittedPoints& fitted, ExternalPathStats& stats);

    /// The line made to end at p: what lies beyond its point nearest to p is dropped, then p.  front: its first point is that end.
    std::vector<WireCell::Point> end_line_at(std::vector<WireCell::Point> line, bool front, const WireCell::Point& p);

    /// pr_external_path = "extra_round": place_held_ends and the holds INSIDE a fit, between two of its rounds (TrackFitting::
    /// set_extra_round).  `used` and `held` are those of the cluster's ExternalGraphStats; the lines are the segments' fitted points
    /// at that moment.  A moved segment gets its new points as original points and as "main" cloud, as if it had been built from
    /// them, and its fitted line cut at the new ends (its new points instead, where a held end was not moved across).
    ExternalHoldStats place_and_hold(const ExternalGraph& eg, double step, const std::vector<std::pair<int, SegmentPtr>>& used,
                                     const std::vector<std::pair<int, VertexPtr>>& held, Facade::Cluster& cluster, TrackFitting& tf,
                                     IDetectorVolumes::pointer dv, ExternalPathStats& stats);

}

#endif
