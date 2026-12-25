/** pr_ml docs 92 (Xin's O825, O829) and 109: the dense core of a shower ("body") and its trunk, as the graph builder writes them into the
 * graph file (keys "bodies" and "trunks", after "clumps"; ExternalGraph.h), carried to the fit file.  A file without these keys gives
 * nothing: no table, no tree.
 *
 * The tables are point clouds of the clusters; the writers of the fit file turn them into trees (root, ShowerTrees.h):
 *   shower_body          one row per body: number, points, start, axis, length, width, charge per plane (from the image), plane taken
 *   shower_body_profile  one row per step along the body's axis: charge
 *   segment_body         one row per segment of the graph file that a body or a trunk names: the segment of the fit that carries it, reliable
 *   shower_trunk         one row per trunk, with the charge per mm over its first 100 mm in steps of 10 mm: the fitted charge of all lines
 *                        within 10 mm, a junction counted once; -1 where the trunk has ended
 */
#ifndef WIRECELLCLUS_EXTERNALSHOWER
#define WIRECELLCLUS_EXTERNALSHOWER

#include "WireCellClus/ExternalGraph.h"

#include <map>
#include <utility>
#include <vector>

namespace WireCell::Clus::PR {

    /// a fitted point as the trunk's charge needs it
    struct ChargePoint { WireCell::Point p; double dQ{0}, dx{0}; };

    /// Charge per length along `path` (from its first point) in `nsteps` steps of `step`: every point within `reach` of the path gives its
    /// charge, spread evenly over its own length along the path; what lies before the start counts in the first step.  Points at the same
    /// place (a junction, once per segment that ends there) count once.  -1 for a step that begins at or behind the end of the path.
    /// Charge per WCT unit of length.
    std::vector<double> trunk_dqdx(const std::vector<WireCell::Point>& path, const std::vector<ChargePoint>& points, double reach, double step,
                                   int nsteps);

    /// Joins the fitted points of a trunk's segments, in their order, into one line from the trunk's start: each segment is turned so that it
    /// goes on where the one before ended (the first: so that it begins at `start`).
    std::vector<WireCell::Point> join_segments(const std::vector<std::vector<WireCell::Point>>& segments, const WireCell::Point& start);

    /// The tables above, on the clusters.  made: segment number of the file -> the segment of the fit that carries it (after all merges).
    /// Returns (bodies, trunks) written.
    std::pair<int, int> shower_tables(const ExternalGraph& eg, const std::map<int, SegmentPtr>& made, Graph& graph,
                                      const std::vector<Facade::Cluster*>& clusters);
}

#endif
