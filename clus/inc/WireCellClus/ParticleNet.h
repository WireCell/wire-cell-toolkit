/** What the particle network is asked, as the arrays its file wants (pr_ml doc 123, O1139; step 12 of the port, and the way into step 13).
 *
 * The network hangs pieces on each other.  It reads the values of InterPieces::particle_input, 32 numbers of the track fit per piece, the
 * rows of InterPieces::possible_parents, and twelve values per piece that depend on the start of the interaction.  The file of a training
 * scales all values itself.  Everything here is in 32 bits, as in training.
 *
 * Python: d122_net_r1.py (graphs, collate, start_values).  Lengths in mm.
 */
#ifndef WIRECELLCLUS_PARTICLENET_H
#define WIRECELLCLUS_PARTICLENET_H

#include "WireCellClus/InterPieces.h"

#include <array>
#include <cstdint>
#include <string>
#include <vector>

namespace WireCell::Clus::ParticleNet {

    constexpr size_t kFitValues = 32, kKnownFitValues = 29, kStartValues = 12;
    using FitRow = std::array<float, kFitValues>;
    /// Names of the fit's values, in the order the network was trained with; NaN: not known.
    const std::array<std::string, kFitValues>& fit_names();

    /// The arrays of the first network, one event; the names are those of the file's arguments.
    struct FirstInput {
        size_t pieces{0}, rows{0}, interactions{0};
        std::vector<float> xn;         ///< pieces x 31
        std::vector<float> g, gk;      ///< pieces x 29: values of the fit without the trunk's start, logarithms taken, 0 where not known; and 1 or 0: known
        std::vector<int64_t> kind;     ///< pieces
        std::vector<float> s;          ///< pieces x 12
        std::vector<float> xe;         ///< rows x 46
        std::vector<int64_t> c, p;     ///< rows: piece; parent, where "start" and "none" of interaction a stand behind the pieces, at 2 a and 2 a + 1
        std::vector<int64_t> ck;       ///< rows: InterPieces::Parent::Kind
        std::vector<float> rk, ds;     ///< rows: rank, distance
    };
    /// `group`: per piece the row of its interaction in `start`; starts in the frame of the graph.  Throws ValueError when sizes do not fit.
    FirstInput first_input(const InterPieces::Pieces& pieces, const InterPieces::ParticleInput& values, const std::vector<FitRow>& fit,
                           const std::vector<InterPieces::Parent>& parents, const std::vector<int>& group, const std::vector<std::array<float, 3>>& start);

    /// The twelve values per piece that depend on the start: distance of the nearest cell and of the centre; for a line the nearer and the
    /// farther end, whether it leads away from the start there, how far its direction misses the start, 1, the end's distance less that of
    /// the nearest cell; for a trunk 1, the distance of its start, whether its axis leads away, how far the axis misses.
    std::vector<float> start_values(const InterPieces::ParticleInput& values, const std::vector<FitRow>& fit, const std::vector<int>& group,
                                    const std::vector<std::array<float, 3>>& start);

}  // namespace WireCell::Clus::ParticleNet

#endif
