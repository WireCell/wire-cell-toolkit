/** Quantities of the fitted tracks for every point of the neutrino vertex network's input (pr_ml doc 121, O902, O997, O1010).
 *
 * The network with track information reads eleven numbers per point.  They were defined by a Python program (d121_fitcols_r1.py), and the
 * network was trained with that program's numbers.  This is the same calculation; its rules stay as they are also where the toolkit
 * knows more than the program did.  So the pieces of a track are found from the distances between the points, not from the PR graph.
 *
 * Input: the "cloud" of one neutrino, in cm and 32-bit numbers: first the vertices of the fit, then the fit points of its segments, segment
 * after segment, without those at a vertex.  The charge is the one of the fit file: q = 0.1 dQ - 1000.
 *
 * A track is a row of segments joined straight on (bend at most 30 degrees) at the vertices.  A point takes the values of the nearest
 * fit point (not a vertex) closer than 2 cm; otherwise it only has the distance.  The two ends of a track are told apart by the distance
 * from the point along the track, never by a guess of the direction.
 *
 * Pure functions, no toolkit configuration.  Deterministic: of equal choices the one that comes first in the input.
 */
#ifndef WIRECELLCLUS_VERTEXTRACKS_H
#define WIRECELLCLUS_VERTEXTRACKS_H

#include <array>
#include <cstddef>
#include <map>
#include <utility>
#include <vector>

namespace WireCell::Clus::VertexTracks {

    using Point3 = std::array<double, 3>;
    using Point3f = std::array<float, 3>;

    /// The eleven numbers, in this order.  "Near" and "far" end: seen from the fit point, along the track.
    enum Column {
        kNear = 0,          ///< 1 when a fit point is within 2 cm; all others but kLogDistance are 0 otherwise
        kLogDistance,       ///< log(1 + distance to the nearest fit point, cm); 1000 cm at most, and without any fit point
        kLogDqdxMip,        ///< log(charge per cm / 47,500 e), median of five neighbours, between -3 and 3
        kLogDqdxTrack,      ///< log(charge per cm / the track's median), between -2 and 2
        kLogToNearEnd,      ///< log(1 + distance along the track to the near end, cm)
        kLogToFarEnd,       ///< the same to the far end
        kLogOthersNearEnd,  ///< log(1 + number of other segments that meet at the near end)
        kLogLength,         ///< log(1 + length of the track, cm)
        kRiseNearEnd,       ///< log(mean charge per cm in the last 3 cm at the near end / the track's median), between -2 and 2
        kRiseFarEnd,        ///< the same at the far end
        kLogOthersFarEnd,   ///< log(1 + number of other segments that meet at the far end)
        kColumns
    };
    using Row = std::array<float, kColumns>;

    struct Cloud {
        std::vector<Point3f> points;    ///< cm
        std::vector<float> q;           ///< 0.1 dQ - 1000
        size_t nvertex{0};              ///< the first so many points are vertices
        std::vector<Point3> exact;      ///< make_cloud(): the points before the rounding; not used by columns()
    };

    /// One row of the track fit, as in the fit file.
    struct FitRow {
        Point3 point;    ///< cm
        double q{0};     ///< 0.1 dQ - 1000
        bool vertex{false};
    };

    /// The cloud from the rows of the fit, in their order: vertices first, each place (to 1e-4 cm) once, then the points of the segments
    /// that are not within 1e-3 cm of a vertex.  No vertex among the rows: an empty cloud.
    Cloud make_cloud(const std::vector<FitRow>& rows);

    /// The nearest of `to` for every one of `from`: row (the first of equal ones; -1 when `to` is empty) and distance.
    std::vector<std::pair<int, double>> nearest(const std::vector<Point3>& from, const std::vector<Point3>& to);

    /// A piece of a track: rows of the cloud in order, and the nodes at its two ends
    struct Segment {
        std::vector<int> rows;
        std::array<int, 2> node;
    };
    struct Segments {
        std::vector<Segment> segments;
        std::vector<Point3> nodes;    ///< the vertices, then places where a segment ends without one
    };

    /// The row of the cloud's fit points, cut where two neighbours are more than 1 cm apart or lie within 0.8 cm of the same vertex.
    Segments cut_segments(const Cloud& cloud);

    /// A track: segments, and for each whether it is passed from its first point to its last
    using Track = std::vector<std::pair<int, bool>>;

    /// Segments joined straight on.  Every segment is in one track.
    std::vector<Track> join_segments(const Segments& s, const Cloud& cloud);

    /// The eleven numbers for every one of `points` (cm).
    std::vector<Row> columns(const Cloud& cloud, const std::vector<Point3f>& points);

    /** The clusters of every group of points, as the chain test took them (pr_ml doc 123, O1139; d123_ct_calls_r1.py): a cluster belongs to
     * a group when more than half of all its image points lie nearest to points of that group.
     * image, cluster: the image points and their clusters.  points, group: points with a group (InterGroups: that of their piece), in the
     * same frame and unit; a negative group is none.  Of points at the same distance the one that scipy's search tree takes.
     * Gives the groups that have a cluster, each with its clusters in rising order.
     * Throws ValueError when sizes do not fit, a place is not finite, or there are image points but none with a group. */
    std::map<int, std::vector<int>> clusters_of_groups(const std::vector<Point3>& image, const std::vector<int>& cluster, const std::vector<Point3>& points, const std::vector<int>& group);

}  // namespace WireCell::Clus::VertexTracks

#endif
