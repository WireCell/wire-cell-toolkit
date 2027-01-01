/** pr_ml doc 123 (Xin's O1116), step 14 of the port of Phase IV: from the scores of a network to one particle tree.
 *
 * Every piece has rows.  A row names a possible parent: another piece, START (the neutrino's start) or NONE (nothing that was seen).
 * The search takes one row per piece so that no loop arises and the sum of the row scores is the largest possible: Edmonds' method
 * for the best directed tree, in Tarjan's form, with START and NONE together as the root.  Loops are contracted and opened again.
 * Equal scores: the row that stands first in the order (child, parent, row number).
 *
 * Port of d122_decode_r2.py (functions tree and decode) in wcp-porting-validation, pr_ml/docs/122_results/graph_r1.
 * These are functions without a configuration; no component calls them yet.
 */
#ifndef WIRECELLCLUS_PARTICLETREE
#define WIRECELLCLUS_PARTICLETREE

#include <vector>

namespace WireCell::Clus::ParticleTree {

    /// Parents that are not pieces.
    constexpr int kStart = -1;
    constexpr int kNone = -2;

    /// Kinds of link, in the order of the network's scores.
    enum Link { kSame, kDaughter, kDelta, kMichel, kGap, kPrimary, kPrimaryGap, kNeutron, kFar, kNumLinks };

    /// May this kind of link lead to this parent?  A piece: same, daughter, delta, Michel, gap, neutron.  START: primary, primary with a gap, neutron.  NONE: far.
    bool allowed(int parent, int link);

    /// The best tree.  child, parent and score hold one entry per row; a row may stand several times.  Returns the number of the row taken, per piece.
    /// Throws ValueError if a score is not finite, a row names a piece that does not exist or a piece as its own parent, or a piece has neither START nor NONE.
    std::vector<int> best_tree(int npieces, const std::vector<int>& child, const std::vector<int>& parent, const std::vector<double>& score);

    /// One entry per piece.
    struct Tree {
        std::vector<int> parent;    // a piece, kStart or kNone
        std::vector<int> link;      // Link
        std::vector<int> row;       // the row it came from
    };

    /// From the network's scores: parent_score has one per row, link_score kNumLinks per row.
    /// Score of a row = log of the parent's share among the rows of the piece + log of the share of its best allowed link among the allowed ones.
    Tree decode(int npieces, const std::vector<int>& child, const std::vector<int>& parent, const std::vector<float>& parent_score,
                const std::vector<float>& link_score);

}  // namespace WireCell::Clus::ParticleTree

#endif
