/** pr_ml doc 123 (Xin's O1160, O1188): how a further interaction of the beam's flash lies to the first one.
 *
 * With two neutrinos in one flash the job asks every further interaction with enough charge for a start, and marks it; an analysis chooses.  The
 * words are those of the count (d123_FURTHER_RULES_r1, d123_FURTHER2_RESULT_r1, simulated SBND events):
 *
 *   cells   of every piece the first image point in each box of 10 mm, in the frame of the graph, kept in 32 bits
 *   gap     smallest distance between a cell of the further one and a cell of the first
 *   miss    the further one's axis (first axis of its cells through their mean) passes the first one's start at this distance; of one cell: its
 *           distance to the start.  A piece cut off from the first neutrino mostly points back to its start
 *
 * There the gap told a true second neutrino from a false one best, and only just; most of those neutrinos had trained the vertex networks.  No cut
 * is made here and none is recommended.  Lengths in mm.
 */
#ifndef WIRECELLCLUS_FURTHERMARKS_H
#define WIRECELLCLUS_FURTHERMARKS_H

#include "WireCellClus/InterPieces.h"

#include <map>
#include <vector>

namespace WireCell::Clus::FurtherMarks {

    using InterPieces::Point3;

    /// By group, in the order of pieces and points.  piece, group: of every point; a point with a negative one has no cell.  ValueError if sizes do not fit.
    std::map<int, std::vector<Point3>> cells(const std::vector<Point3>& points, const std::vector<int>& piece, const std::vector<int>& group);

    /// ValueError without cells
    double gap(const std::vector<Point3>& first, const std::vector<Point3>& further);
    double miss(const std::vector<Point3>& further, const Point3& start);

}  // namespace WireCell::Clus::FurtherMarks

#endif
