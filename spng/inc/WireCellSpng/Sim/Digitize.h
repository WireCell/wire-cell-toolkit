/** @file Digitize.h
    @brief simng core: ADC digitization of dense voltage arrays.

    Equivalent to Gen::Digitizer::digitize() applied elementwise:
    v = gain * x + baseline is linearly mapped from [fs_lo, fs_hi] to
    [0, 2^resolution - 1], rounded or floored, and saturated.

    This is simng core code: torch and the standard library only.
 */
#ifndef WIRECELL_SPNG_SIM_DIGITIZE
#define WIRECELL_SPNG_SIM_DIGITIZE

#include "WireCellSpng/Torch.h"

namespace WireCell::SPNG::Sim {

    /// @brief Digitizer parameters (WCT units).
    struct DigitizeParams {
        double gain{1.0};      ///< multiplies the input voltage
        double fs_lo{0.0};     ///< full scale low voltage (ADC 0)
        double fs_hi{2000.0e-3}; ///< full scale high voltage (ADC max)
        int resolution{12};    ///< ADC bits
        bool round{true};      ///< round (true) or floor (false)
    };

    /** @brief Digitize a (R, T) voltage array.

        @param volts (R, T) input (before gain).
        @param baseline scalar or (R,) per-row baseline voltage.
        @param params gain, full scale, resolution and rounding.
        @return (R, T) ADC values as floating point.
    */
    torch::Tensor digitize(const torch::Tensor& volts, const torch::Tensor& baseline,
                           const DigitizeParams& params);

}

#endif
