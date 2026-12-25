/** pr_ml docs 92 (O825, O829) and 109: the trees of the shower bodies and trunks, T_shower_body, T_shower_body_profile, T_segment_body and
 * T_shower_trunk, from the tables that TaggerCheckNeutrino puts on the clusters when the external graph file carries them
 * (WireCellClus/ExternalShower.h).  Without the tables nothing is written.  Lengths in cm, charge in electrons, charge per cm. */
#ifndef WIRECELLROOT_SHOWERTREES
#define WIRECELLROOT_SHOWERTREES

#include "WireCellClus/Facade_Grouping.h"

class TFile;

namespace WireCell::Root {
    void write_shower_trees(TFile* output_tf, Clus::Facade::Grouping& grouping);
}

#endif
