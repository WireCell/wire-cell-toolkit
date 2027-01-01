/** pr_ml doc 123 (Xin's O1133), step 17 of the port: the particle tree as a table in the clusters' data.
 *
 * A row per piece of charge: what it is, which interaction it belongs to, and what it hangs from.  The ROOT writers turn the table into the
 * tree T_particle_tree (WireCellRoot/ParticleTrees.h).  Lengths in mm, charge in electrons.
 */
#ifndef WIRECELLCLUS_PARTICLETABLE_H
#define WIRECELLCLUS_PARTICLETABLE_H

#include "WireCellClus/Facade_Grouping.h"

#include <string>
#include <vector>

namespace WireCell::Clus::ParticleTable {

    struct Row {
        int piece{0};            ///< its number; rows stand by it, from 0 on
        int old{-1};             ///< the piece of step 1 it was cut from
        int group{-1};           ///< interaction
        int kind{2};             ///< 0 part of a track, 1 part of a shower's line, 2 clump
        int volume{0};           ///< drift volume
        int line{-1};            ///< number of its line in the graph; -1: none
        double arc0{0}, arc1{0}; ///< from, to along the line, from its first point
        double q{0};
        int parent{-2};          ///< the piece it hangs from; -1: from the start of the neutrino; -2: from nothing that was seen
        int link{8};             ///< ParticleTree::Link
        int parent1{-2}, link1{8};    ///< the same in the first tree
        int chain{1};            ///< 1: two passes with a found start; 0: the fallback without one
    };
    /// Puts the rows on the grouping; a table that stands is replaced.
    /// Throws ValueError if a row is not at its place, a parent does not exist, belongs to another interaction, or closes a loop.
    void store(Facade::Grouping& grouping, const std::vector<Row>& rows, const std::string& name = "pf_pieces");
    /// The rows of a stored table; empty without one.
    std::vector<Row> load(const Facade::Grouping& grouping, const std::string& name = "pf_pieces");

}  // namespace WireCell::Clus::ParticleTable

#endif
