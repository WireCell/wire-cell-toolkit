/** pr_ml doc 123 (Xin's O1189, "mark, do not cut"): where a muon's stop and entry lie, for the analysis to choose; d123_STOPMARKS_RULES_r2.
 *
 *   area      of one anode face, the common box of its planes' wires in y and z, as the toolkit gives it (IAnodeFace::sensitive)
 *   seam      between two ANODES of one drift volume: their areas share an extent in one of y and z, and the gap between them in the other holds no
 *             part of a third area of that volume.  The seam is the rectangle: gap times shared extent
 *   dead      a place where two or more wire planes are dead: every blob of the "dead" grouping of that volume, by its corners in y and z, whatever
 *             its time
 *
 * A small distance to a seam says where the end lies, not that the track does not end there.  The two faces of ONE ProtoDUNE-VD anode meet at a line,
 * too (y = +-1685 mm, .2 mm wide); the imaging treats them by themselves, so a track could break there as well.  It is no seam here.
 *
 * Distances in y and z, in mm; 0 inside; -1: nothing to measure to.
 */
#ifndef WIRECELLCLUS_STOPMARKS_H
#define WIRECELLCLUS_STOPMARKS_H

#include <array>
#include <vector>

namespace WireCell::Clus::StopMarks {

    using Point2 = std::array<double, 2>;    ///< y, z

    struct Box2 {
        Point2 low{}, high{};
    };
    struct Area {
        int anode{-1};
        Box2 box;
    };
    /// The seams between the areas of one drift volume, in the order of the pairs.
    std::vector<Box2> seams(const std::vector<Area>& areas);

    double distance(const Point2& p, const Box2& box);
    /// Corners in any order, of a convex area; two corners are a line, one is a point.  ValueError without any.
    double distance(const Point2& p, const std::vector<Point2>& corners);

    /// Smallest distance, -1 without any
    template <class Places>
    double nearest(const Point2& p, const Places& places)
    {
        double best = -1;
        for (const auto& x : places) {
            const double d = distance(p, x);
            if (best < 0 || d < best) best = d;
        }
        return best;
    }

    /// Of one drift volume
    struct Ground {
        std::vector<Box2> seams;
        std::vector<std::vector<Point2>> dead;
        double cathode_x{0};    ///< the cathode's surface on this side
        double drift_sign{1};   ///< +1: the cathode lies at larger x than the anode
    };

}  // namespace WireCell::Clus::StopMarks

#endif
