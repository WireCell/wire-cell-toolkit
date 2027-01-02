/** pr_ml doc 123 (Xin's O1154, O1166, O1167): where a cosmic muon or a beam particle enters, from the image alone.
 *
 * The particle networks for interactions with a start want one.  A neutrino's comes from the vertex finder; a ProtoDUNE has none, and its
 * interactions come from outside.  The words are those of the counts of pr_ml doc 123 (d123_PDENTRY_RULES_r2, d123_PDENTRY_RESULT_r1):
 *
 *   cells       of every piece the first image point in each box of 10 mm, in the frame of the graph, kept in 32 bits as the trained chain does
 *   looked at   the cells of the interaction's pieces with a track's line; without such a piece, all its cells
 *   a cosmic    its two looked-at cells farthest from each other are its ends; it enters at the UPPER one (equally high: the lower number)
 *   the beam    it enters at the looked-at cell nearest to the nominal beam entry (equally near: the lower number)
 *
 * The other, lower end of a cosmic is where a stopping muon stops and its electron begins.  Kept only if asked for (O1187): the clumps near it
 * are then cut finer than elsewhere, as near the start of a neutrino (d123_MICHELCUT_RULES_r1, arm C).
 *
 * Lengths in mm.
 */
#ifndef WIRECELLCLUS_ENTRYPOINTS_H
#define WIRECELLCLUS_ENTRYPOINTS_H

#include "WireCellClus/Facade_Grouping.h"
#include "WireCellClus/InterPieces.h"

#include <optional>
#include <set>
#include <string>
#include <vector>

namespace WireCell::Clus::EntryPoints {

    using InterPieces::Point3;

    struct Settings {
        int up{1};                           ///< which coordinate grows upwards: 0 x, 1 y, 2 z
        std::optional<Point3> beam_entry;    ///< needed if an interaction is the beam's
    };

    /// The image with the pieces of the interactions
    struct Image {
        std::vector<Point3> points;    ///< in the frame of the graph
        std::vector<int> piece;        ///< of every point; -1: none
        std::vector<int> kind;         ///< of every piece, InterPieces::Kind
        std::vector<int> group;        ///< of every piece: its interaction
    };

    /// By what rule
    enum By { kNothing = 0, kUpperEnd = 1, kBeamEntry = 2 };

    struct Row {
        int group{-1};
        int by{kNothing};    ///< By; kNothing: the interaction has no image point, and no start
        Point3 at{};
        double length{0};    ///< between the two ends of a cosmic; 0 for the beam
        Point3 other{};      ///< a cosmic's other end, the lower one; only for kUpperEnd
    };

    /// One row per interaction, by rising number.  beam: the interactions that are the beam's; all others are taken as cosmics.
    /// Throws ValueError if sizes do not fit, a point names a piece that does not exist, or a beam interaction is named without a nominal entry.
    std::vector<Row> find(const Image& image, const std::set<int>& beam, const Settings& settings);

    /// Leaves the rows on the grouping as the table that ClusteringVertexFinder makes for neutrinos, with more columns: finer = 0 (the networks are
    /// told the start, the pieces near it stay as they are, O1121), by, length.  cut_lower_end: also cut (1 for a cosmic), cut_x, cut_y, cut_z, the
    /// place near which ClusteringParticleTree cuts the clumps finer; without it these columns are not there.
    void store(Facade::Grouping& grouping, const std::vector<Row>& rows, const std::string& name = "ia_starts", bool cut_lower_end = false);

}  // namespace WireCell::Clus::EntryPoints

#endif
