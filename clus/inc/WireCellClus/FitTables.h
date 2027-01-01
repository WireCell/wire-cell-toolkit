/** pr_ml doc 123 (Xin's O1139), step 17 of the port: what FitValues needs of the track fit, from the job's memory.
 *
 * The Python chain reads it from the fit file (trees T_rec_charge, T_segment_body, T_shower_trunk).  Here it comes from the finished fit and
 * from the tables that the fit puts on the clusters (ExternalShower.h): the same rows in the same order.  Lengths in mm, charge in electrons
 * per cm, as FitValues wants them.  Nothing is changed in the event.
 */
#ifndef WIRECELLCLUS_FITTABLES_H
#define WIRECELLCLUS_FITTABLES_H

#include "WireCellClus/Facade_Grouping.h"
#include "WireCellClus/FitValues.h"

#include <vector>

namespace WireCell::Clus::FitValues {

    struct Tables {
        std::vector<Segment> segments;    ///< of all fits of the grouping, by rising id (pr_segment_id, wide), points in the order of the fit
        std::vector<Member> members;
        std::vector<Profile> profiles;
    };
    /// Segments of the fits "nu0", "nu1", ... or, without them, of the grouping's one fit.  No fit: no segments.  A cluster that several fits
    /// hold is taken from the last of them, which also wrote the tables on it.
    Tables tables(Facade::Grouping& grouping);

}  // namespace WireCell::Clus::FitValues

#endif
