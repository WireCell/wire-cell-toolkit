/** pr_ml doc 123 (Xin's O1139), step 9 of the port of Phase IV: what the track fit says about a piece.
 *
 * The network that hangs pieces on each other reads 32 numbers of the fit for every piece that is part of a line of the particle graph:
 * charge per cm, quality of the fit, distance from the line, the place in a trunk or body, and the profile of a shower trunk that
 * starts on it.
 *
 * Port of d122_fitfeat_r1.py and d122_piecefeat_r3.py in wcp-porting-validation, pr_ml/docs/122_results/graph_r1.  The networks were
 * trained with those programs, so their ways are kept.  One of them matters: a fitted segment that stands in no trunk or body does not
 * say which line of the graph it follows, and the line is found by distance (match_lines).
 *
 * All lengths in mm, charge in electrons per cm.  "Not known" is NaN, never 0.
 * These are functions without a configuration; no component calls them yet.
 */
#ifndef WIRECELLCLUS_FITVALUES_H
#define WIRECELLCLUS_FITVALUES_H

#include "WireCellClus/InterPieces.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace WireCell::Clus::FitValues {

    using InterPieces::Line;
    using InterPieces::Point3;
    using InterPieces::Trunk;

    /// One fitted segment: its points in the order of the fit, without those of the vertices.
    struct Segment {
        int64_t id{0};
        std::vector<Point3> points;
        std::vector<double> dqdx;    ///< 0 where the fit has no length
        std::vector<double> chi2;    ///< reduced; NaN: the fit gives none, and a piece with such a point has no value
    };
    /// The fitted segments of lines that stand in a trunk or a body.
    struct Member {
        int64_t segment{0};
        int line{0};    ///< Line::id
        int reliable{-1}, trunk{-1}, order{-1}, body{-1};
    };
    /// A trunk as the chain wrote it after the fit.
    struct Profile {
        int trunk{0};    ///< Trunk::id
        bool found{false};
        Point3 start{}, axis{};
        double length{0}, to_core{-1};
        std::array<double, 10> dqdx{};    ///< over the first ten cm; not above 0: none
    };

    enum How { kNoFit = 0, kTable = 1, kDistance = 2 };
    /// The fitted segment of a line: the place in the list of segments, or -1.  One entry per line, in the order of the lines.
    struct Match {
        int segment{-1};
        int how{kNoFit};
    };
    /// Lines that the table names first; each other segment goes to the line, among those still free, that it follows best: the smallest
    /// sum of the mean distances both ways, at most 120 mm; the best pair first.  Segments are taken in the order of their ids.
    std::vector<Match> match_lines(const std::vector<Segment>& segments, const std::vector<Member>& members, const std::vector<Line>& lines);

    /// A line with the fit points on it, ordered along the line.
    struct LineFit {
        int line{0};    ///< Line::id
        int how{kNoFit};
        double length{0};
        int reliable{-1}, trunk{-1}, order{-1}, body{-1};
        std::vector<double> arc, dqdx, chi2, distance;
    };
    /// One entry per line, in the order of the lines.
    std::vector<LineFit> line_fits(const std::vector<Segment>& segments, const std::vector<Member>& members, const std::vector<Line>& lines);

    /// The part of a line that a piece holds; line -1 for a clump.
    struct Part {
        int line{-1};    ///< Line::id
        std::array<double, 2> arc{};
    };

    constexpr size_t kFitValues = 32;
    const std::array<std::string, kFitValues>& names();

    struct Values {
        std::vector<std::array<float, kFitValues>> pieces;    ///< one row per piece
        std::vector<int> trunk_piece;                         ///< per trunk of the graph: the piece that holds its start, or -1
    };
    Values piece_values(const std::vector<Part>& parts, const std::vector<LineFit>& fits, const std::vector<Profile>& profiles,
                        const std::vector<Line>& lines, const std::vector<Trunk>& trunks);

}  // namespace WireCell::Clus::FitValues

#endif
