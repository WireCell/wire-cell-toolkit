/** @file Drift.h
    @brief simng core: drift transport, absorption and diffusion.

    Vectorized equivalent of Gen::Drifter (and tred drift.drift) for batches
    of depos or segments.

    For each drift region, depos strictly between the anode and the response
    plane are "anti-drifted" back to the response plane (time decreases, no
    absorption or diffusion), and depos strictly between the response plane
    and the cathode are drifted to it (absorption with lifetime, optionally
    binomially fluctuated, and longitudinal/transverse Gaussian widths grown in
    quadrature: sigma' = sqrt(2*D*dt + sigma^2)).  Others are dropped, as are
    zero-charge depos.  Regions are tested in order, the "near" test first
    over all regions then the "bulk" test, as gen does.

    Unlike gen, row order is preserved (gen time-orders its output; that
    ordering carries no information downstream).  Gen's DepoTimeCompare
    self-compare bug is therefore not reproduced.

    This is simng core code: torch and the standard library only.
 */
#ifndef WIRECELL_SPNG_SIM_DRIFT
#define WIRECELL_SPNG_SIM_DRIFT

#include "WireCellSpng/Torch.h"

#include <optional>
#include <vector>

namespace WireCell::SPNG::Sim {

    /// @brief Drift-axis coordinates bounding one drift volume.
    struct DriftRegion {
        double anode{0};     ///< anode plane coordinate
        double response{0};  ///< response plane coordinate
        double cathode{0};   ///< cathode plane coordinate
    };

    /// @brief Drift physics parameters (WCT units).
    struct DriftParams {
        double speed{1.6e-3};      ///< drift speed (length/time), positive
        double DL{7.2e-9};         ///< longitudinal diffusion coefficient
        double DT{12.0e-9};        ///< transverse diffusion coefficient
        double lifetime{8e6};      ///< electron lifetime
        bool fluctuate{false};     ///< binomial absorption fluctuation
        double time_offset{0};     ///< added to every output time
        double charge_scale{1.0};  ///< multiplies every output charge
        int64_t axis{0};           ///< drift axis (0 = x)
    };

    /// @brief Result of drifting: the drifted rows and their input row index.
    struct DriftResult {
        torch::Tensor tensor; ///< drifted depos (M, 7) or segments (M, 11)
        torch::Tensor index;  ///< int64 (M,) input row of each output row
    };

    /** @brief Drift point depos (see Sim/Depos.h DepoCol layout). */
    DriftResult drift_depos(const torch::Tensor& depos,
                            const std::vector<DriftRegion>& regions,
                            const DriftParams& params,
                            std::optional<torch::Generator> gen = std::nullopt);

    /** @brief Drift segments (see Sim/Depos.h SegCol layout).

        A segment is assigned to the region holding its midpoint.  Each
        endpoint is transported with its own drift time; absorption and
        diffusion use the larger (upstream, tred "tail") bulk drift time.
    */
    DriftResult drift_segments(const torch::Tensor& segments,
                               const std::vector<DriftRegion>& regions,
                               const DriftParams& params,
                               std::optional<torch::Generator> gen = std::nullopt);

}

#endif
