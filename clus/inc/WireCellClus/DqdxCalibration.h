#ifndef WIRECELLCLUS_DQDXCALIBRATION
#define WIRECELLCLUS_DQDXCALIBRATION

// Header-only helpers for turning the charge Wire-Cell stores into physical
// dQ/dx and for the corrections that are applied to dQ/dx downstream.
//
// All quantities use plain doubles in the units named below (electrons, cm,
// ms), NOT WCT internal units, because the values come from, and go to,
// T_rec_charge and calibration databases.
//
// What T_rec_charge stores (SbndPrMagnifyTrackingVisitor):
//
//     q  = dQ * dQdx_scale + dQdx_offset      (Trun: 0.1 and -1000 in SBND)
//     nq = dx / cm
//
// q is therefore NOT the charge in electrons, and q/nq is not dQ/dx.  The
// offset does not cancel in a data/MC ratio: a 12% difference in dQ/dx near
// the MIP shows up as about 17% in q/nq.

#include <cmath>
#include <limits>

namespace WireCell {
    namespace Clus {
        namespace DqdxCalibration {

            /// The stored q for a fit point with charge dQ [electrons].
            inline double trec_q(double dQ, double scale = 0.1, double offset = -1000.0)
            {
                return dQ * scale + offset;
            }

            /// dQ/dx [electrons/cm] of a fit point from its stored q and nq
            /// (nq = dx in cm).  NaN if nq <= 0 or scale == 0.
            inline double dqdx_from_trec(double q, double nq_cm, double scale = 0.1, double offset = -1000.0)
            {
                if (!(nq_cm > 0.0) || scale == 0.0) { return std::numeric_limits<double>::quiet_NaN(); }
                return (q - offset) / (scale * nq_cm);
            }

            /// Multiplicative electron lifetime correction exp(t/tau) for a
            /// drift time t [ms] and lifetime tau [ms].  1 (no correction)
            /// for an infinite or non-positive tau.
            inline double lifetime_correction(double drift_time_ms, double tau_ms)
            {
                if (!(tau_ms > 0.0) || std::isinf(tau_ms)) { return 1.0; }
                return std::exp(drift_time_ms / tau_ms);
            }

            /// Electrons per cm from a hit integral per cm [ADC*ticks/cm] and
            /// an area constant [ADC*ticks per electron] (the CalAreaConstants
            /// convention of the LArSoft calorimetry).  NaN for a constant <= 0.
            inline double dqdx_from_adc(double adc_ticks_per_cm, double area_constant)
            {
                if (!(area_constant > 0.0)) { return std::numeric_limits<double>::quiet_NaN(); }
                return adc_ticks_per_cm / area_constant;
            }

        }  // namespace DqdxCalibration
    }      // namespace Clus
}  // namespace WireCell

#endif
