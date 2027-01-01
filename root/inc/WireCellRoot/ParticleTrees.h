/** pr_ml doc 123 (Xin's O1133): the particle tree of the networks in the fit file.
 *
 *   T_particle_tree    a row per piece, from the grouping's table "pf_pieces"
 *   T_particle_start   a row per interaction, from the grouping's table "ia_starts"
 *   T_stopping_muons   a row per stopping muon or pair of muon and electron, from the grouping's table "stopping_muons"
 *
 * The branches are the columns of the tables as they stand, whole numbers as I, others as D; lengths in mm.  Without the tables nothing is
 * written, so the files of a job without the particle networks stay as they are. */
#ifndef WIRECELLROOT_PARTICLETREES
#define WIRECELLROOT_PARTICLETREES

#include "WireCellClus/Facade_Grouping.h"

class TFile;

namespace WireCell::Root {
    void write_particle_trees(TFile* output_tf, const Clus::Facade::Grouping& grouping);
}

#endif
