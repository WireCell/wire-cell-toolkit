/** Finer pieces for the network that groups them into particles (pr_ml doc 123, O1121, O1139; step 8 of the port).
 *
 * InterPieces::make_pieces gives the pieces the interaction network reads.  The next networks read finer ones: every clump, also one that
 * goes with a line, is halved across its longest direction until no part is longer than `length`; near the found start of a neutrino the
 * halving goes on to `length_near`.  A line is not cut.  Parts below `least` points go back to the line, or to the largest part.
 *
 * A point within 1e-6 mm of the middle of a cut goes to the first half.
 *
 * Same calculation as d123_n25_pieces_r2.py, with `renew` of d123_variants_r5.py.  All lengths in mm.
 */
#ifndef WIRECELLCLUS_INTERCUT_H
#define WIRECELLCLUS_INTERCUT_H

#include "WireCellClus/InterPieces.h"

#include <optional>
#include <vector>

namespace WireCell::Clus::InterPieces {

    struct CutSizes {
        double length{100};         ///< a clump's part is at most this long
        double length_near{25};     ///< the same for a part with a point near the start
        double near{150};           ///< how near
        size_t least{5};            ///< a smaller part is no piece of its own
    };

    struct FinerPieces {
        Pieces pieces;              ///< first those with a line, then the clumps, each in the order of the pieces they come from
        std::vector<int> old;       ///< the piece each one comes from
    };

    /// `start`: per piece the found start of its interaction, in the frame of Image::x.  None for a piece whose interaction has no found
    /// start, and for every cosmic: only the start of a neutrino makes finer pieces.  An empty vector: no start at all.
    /// Each new piece is one unit.  Throws ValueError when sizes do not fit.
    FinerPieces cut_pieces(const Pieces& pieces, const Image& image, const std::vector<std::optional<Point3>>& start, const CutSizes& sizes = {});

    /// Pieces cut before, cut once more: a clump with a point within `near` of the place given for it is halved to `length_near`; all else stays.
    /// For the lower end of a cosmic (O1187; d123_michelcut_r1.py, arm C).  A second time and not in one go with the first, as it was tested: in one
    /// go the parts below `least` points would go back to other pieces.  `place`: per piece of `first`; `old` of the result: as in `first`.
    FinerPieces cut_again(const FinerPieces& first, const Image& image, const std::vector<std::optional<Point3>>& place, CutSizes sizes = {});

}  // namespace WireCell::Clus::InterPieces

#endif
