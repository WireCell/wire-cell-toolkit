/** pr_ml doc 123 (Xin's O1139), steps 15 and 16 of the port of Phase IV: the second pass over the particle tree.
 *
 * The first pass hangs pieces on each other (ParticleTree).  Pieces joined by "same" make a part, which is never taken apart again.
 * make_parts describes every part by 68 numbers and every possible parent of a part by a row of 47; a second network scores the rows;
 * put_back takes the best tree of parts and writes it back onto the pieces.
 *
 * Port of d123_parts2_r5.py (make, back) in wcp-porting-validation, pr_ml/docs/123_results/graph_r1.  The network was trained with the
 * numbers of that program, so its ways are kept, see clus/docs/second_pass.md.
 *
 * All lengths in mm.  These are functions without a configuration; no component calls them yet.
 */
#ifndef WIRECELLCLUS_SECONDPASS_H
#define WIRECELLCLUS_SECONDPASS_H

#include "WireCellClus/FitValues.h"
#include "WireCellClus/ParticleTree.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace WireCell::Clus::SecondPass {

    using InterPieces::Point3;
    using ParticleTree::Tree;

    /// The pieces of an event as the first pass had them.  One entry per piece, but for cells and starts.
    struct Pieces {
        std::vector<int> kind;           ///< 0 part of a line, 1 shower, 2 clump
        std::vector<int> volume;         ///< drift volume
        std::vector<int> interaction;    ///< row of starts
        std::vector<float> charge;
        std::vector<std::array<float, FitValues::kFitValues>> fit;    ///< NaN: not known
        std::vector<int> cell_piece;
        std::vector<Point3> cells;
        std::vector<Point3> starts;
    };
    /// The rows that the first network scored: a piece and a possible parent (a piece, kStart or kNone).
    struct Rows {
        std::vector<int> child, parent;
        std::vector<float> parent_score;
        std::vector<float> link_score;    ///< ParticleTree::kNumLinks per row
    };

    constexpr size_t kPartValues = 68, kRowValues = 47;
    const std::array<std::string, kPartValues>& part_names();
    const std::array<std::string, kRowValues>& row_names();

    /// Why a part may be the parent of another: a row of the first pass leads there; it is the parent of the first pass; it is one of the
    /// nearest larger ones in angle seen from the start; it holds half of the child in its cone from the start.
    enum Why { kFirstRow = 1, kFirstParent = 2, kAngle = 4, kCone = 8 };

    /// Parts are numbered by their first piece, rows sorted by child, then START, NONE, parts.
    struct Parts {
        std::vector<int> first_piece, interaction, kind;    ///< kind of the piece with the most charge
        std::vector<float> charge;
        std::vector<std::array<float, kPartValues>> values;
        std::vector<int> child, parent, why;                 ///< parent: a part, kStart or kNone
        std::vector<std::array<float, kRowValues>> numbers;    ///< rounded to 16 bits, as the network was trained
    };

    /// tree: the first pass's own tree, ParticleTree::decode of the rows.
    /// Throws ValueError if sizes do not fit together, a part has no cell, or a score, cell, start or charge is not finite.
    Parts make_parts(const Pieces& pieces, const Rows& rows, const Tree& tree);

    /// The parts as the arrays that the file of the second network takes, in the order of its arguments.  The file scales all values itself.
    struct Question {
        size_t parts{0}, rows{0};
        std::vector<float> xn;         ///< parts x kPartValues
        std::vector<int64_t> kind;     ///< parts
        std::vector<float> xe;         ///< rows x kRowValues
        std::vector<int64_t> c, p;     ///< rows: part; parent, where START and NONE of interaction a stand behind the parts, at 2 a and 2 a + 1
        std::vector<int64_t> ck;       ///< rows: 0 START, 1 NONE, 2 a part
        int64_t interactions{0};
    };
    Question question(const Parts& parts);

    /// The tree of pieces after the second pass.  A part that keeps its parent keeps the very piece it hung from; one that changes hangs
    /// from the first piece of its new parent.  row: the row of parts that was taken, at the first piece of a part, else -1.
    Tree put_back(const Parts& parts, const Tree& tree, const std::vector<float>& parent_score, const std::vector<float>& link_score);

    /// Eigenvalues, rising, and unit vectors (columns) of a symmetric 3 x 3 matrix, of which the lower half is read.
    /// The same steps as LAPACK's dsyevd in OpenBLAS 0.3.27, as numpy.linalg.eigh calls it, so that the last digit agrees.
    struct Axes {
        std::array<double, 3> value{};
        std::array<std::array<double, 3>, 3> vector{};    ///< [component][number]
    };
    Axes axes_of(const std::array<std::array<double, 3>, 3>& matrix);

}  // namespace WireCell::Clus::SecondPass

#endif
