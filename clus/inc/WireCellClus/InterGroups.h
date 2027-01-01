/** From pieces and link scores to one group of pieces per interaction (pr_ml doc 121, doc 123, O1139).
 *
 * InterPieces makes the pieces and the numbers; a network says for each link how likely its two pieces belong to one interaction; here
 * stand the steps around that network:
 *   nearest_links   the links the trained networks were given: fewer than make_values makes
 *   make_bundles    pieces may share an interaction only if their clusters have the same time
 *   make_groups     the search: links are joined from the best score on, as long as the drift times of both groups allow it
 *
 * The calculation is that of the Python programs (d121_ql_test_r1.py, d123_ct_groups_r1.py) and of d121_decode_r1.cxx, in the same order
 * of sums and comparisons.  Lengths in mm, times in microseconds, charge in electrons.
 *
 * Pure functions, no toolkit configuration.
 */
#ifndef WIRECELLCLUS_INTERGROUPS_H
#define WIRECELLCLUS_INTERGROUPS_H

#include "WireCellClus/InterPieces.h"

#include <array>
#include <cstdint>
#include <map>
#include <vector>

namespace WireCell::Clus::InterGroups {

    using Link = std::array<int, 2>;

    struct Links {
        std::vector<Link> links;
        std::vector<char> across;    ///< its two pieces lie in two drift volumes
        std::vector<std::array<float, InterPieces::kLinkValues>> values;
    };
    /// Of each piece the `near` nearest links inside its volume and the `across` nearest over a cathode or anode; rank 0 always stays.
    Links nearest_links(const InterPieces::Values& values, int near = 12, int across = 8);

    /// What is known about the time of a cluster.
    struct Label {
        double time{0};
        double id{0};    ///< clusters with the same id are one candidate: the number of the flash, or, where only times are known, the time
    };
    struct Bundles {
        std::vector<double> time;      ///< of each piece; not a number without one
        std::vector<double> id;        ///< Label::id; not a number without one
        std::vector<int> cluster;      ///< the cluster that holds a piece without a time; else -1
        std::vector<int64_t> bundle;
    };
    constexpr double kBundleGap = 1.0;
    constexpr int64_t kAlone = 1000000;
    /** A piece takes the label that holds most of its charge.  Times that follow each other by at most `gap` are one bundle; they are
     * numbered from 0 on.  A cluster without a label is a bundle of its own with all its pieces, kAlone + its number.
     * point_cluster, charge: of each image point, in the order of Pieces::point_piece; charge not below 0.
     * A cluster that is not in `labels` has none.  Throws ValueError when sizes do not fit or a piece has no point. */
    Bundles make_bundles(const InterPieces::Pieces& pieces, const std::vector<int>& point_cluster, const std::vector<double>& charge,
                         const std::map<int, Label>& labels, double gap = kBundleGap);

    /// The time range that a piece allows, as drift lengths: values tlo and thi of the piece times the drift length of its volume.
    struct Range {
        double low{0}, high{0};
    };
    std::vector<Range> drift_ranges(const InterPieces::Pieces& pieces, const InterPieces::Values& values, const InterPieces::Geometry& geometry);

    constexpr double kTolerance = 10.0;
    /** One group number per piece, groups numbered by their first piece.
     * scores: one list per network, a number for each link; their logits are averaged.  strictness: taken off the average; it was fixed for
     * each detector (SBND 2, FD-HD 0, FD-VD 0.75).  bundle: links between two bundles are not used.
     * Throws ValueError when sizes do not fit. */
    std::vector<int> make_groups(const std::vector<double>& piece_charge, const std::vector<Link>& links, const std::vector<char>& across,
                                 const std::vector<std::vector<float>>& scores, double strictness, const std::vector<int64_t>& bundle,
                                 const std::vector<Range>& ranges, double tolerance = kTolerance);

}  // namespace WireCell::Clus::InterGroups

#endif
