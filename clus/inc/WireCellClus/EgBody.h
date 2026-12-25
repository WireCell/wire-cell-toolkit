/// What the lines of the external graph do not say about a shower: its trunk, and its dense core as a body (pr_ml doc 109; Xin's O825 to O829).
///
/// Where the image is much fuller than round a track, a line stands for little: with another time grid it runs elsewhere.  So the core is
/// described as a whole, beside the lines.  Nothing here changes a line, a vertex or a clump: it reads the finished graph (EgBuild.h).
/// Lengths in mm.  No charge of the track fit is used.
#ifndef WIRECELLCLUS_EGBODY_H
#define WIRECELLCLUS_EGBODY_H

#include "WireCellClus/EgBuild.h"

#include <array>
#include <string>
#include <vector>

namespace WireCell::Clus::Eg {

    struct CoreRule {
        int cells{0};      // > 0: a point is of the core if within 30 mm of it at least so many cells of a 5 mm grid hold a point (mean of two grids half a cell apart); 0 = off
        int part{1000};    // only in shower parts with at least so many points
        int least{200};    // a body has at least so many points
    };

    /// Where charge stands along the main direction of its spread
    struct Shape {
        Vec3 start, axis;               // the axis from its first 1 % of the charge on
        double length{0}, width{0};     // up to 99 % of the charge; rms distance of the charge from the axis
        std::vector<double> profile;    // charge in slabs of 20 mm from the start; the first and last hold what lies before and behind
    };
    /// `from`: the axis points away from it; null: towards larger z.  Needs a charge above 0
    Shape shape(const std::vector<Vec3>& X, const std::vector<double>& q, const Vec3* from);

    struct Body {
        int cluster{-1};
        std::vector<int> points;       // numbers in the event, rising; in the file the rows of its cluster's cloud "graph_pc"
        std::vector<int> segments;     // objects of the graph file with more than half of their length in it: not reliable; never a trunk
        int trunk{-1};                 // the trunk of its shower part, -1 = the part has none
        // from the image, by who holds it (ClusteringEgBuild): every cell of time and wire once
        std::array<double, 3> charge{{0, 0, 0}};
        int plane{-1};                 // the plane that shape and "the" charge are from; -1 = no charge
        Shape shape;
    };
    struct Trunk {
        int cluster{-1};
        int points{0};                 // of its shower part
        bool found{false};             // it begins at a start place of the network; else its first end is not known to be the start
        Vec3 start, direction;         // unit vector over the first 30 mm
        double length{0};
        double clean{-1};              // mm from the start to the first body; -1 = it meets none
        int body{-1};                  // that body; if it meets none the largest one of its part, -1 = there is none
        std::vector<int> segments;     // its segments of the graph file, in order from the start
    };
    struct Showers {
        std::vector<Trunk> trunks;
        std::vector<Body> bodies;
    };
    /// f and made: what build(ev, steady, made) gave
    Showers showers(const Made& made, const Steady& steady, const File& f, const CoreRule& rule);

    /// the text of the graph file with "bodies" and "trunks" after what to_json(f) writes; they are numbered from 1 there, segments as in the file
    std::string to_json(const File& f, const Showers& s);

}  // namespace WireCell::Clus::Eg

#endif
