/** @file SimCoreDigitize.cxx
    @brief simng core: digitization.  See Sim/Digitize.h.
 */
#include "WireCellSpng/Sim/Digitize.h"

#include <stdexcept>

namespace WireCell::SPNG::Sim {

    torch::Tensor digitize(const torch::Tensor& volts, const torch::Tensor& baseline,
                           const DigitizeParams& p)
    {
        if (p.fs_hi <= p.fs_lo) {
            throw std::invalid_argument("digitize: full scale must be increasing");
        }
        if (p.resolution < 1 || p.resolution > 30) {
            throw std::invalid_argument("digitize: unsupported resolution");
        }
        const double adcmax = (double)((1 << p.resolution) - 1);
        auto x = volts.to(torch::kFloat64);
        auto bl = baseline.to(x.options());
        if (bl.dim() == 1) {
            bl = bl.unsqueeze(1);
        }
        auto v = p.gain * x + bl;
        auto fp = (v - p.fs_lo) / (p.fs_hi - p.fs_lo) * adcmax;
        // std::round() is half away from zero; torch::round() is half to
        // even.  floor(x+0.5) agrees with std::round() after the clamp.
        fp = p.round ? torch::floor(fp + 0.5) : torch::floor(fp);
        fp = torch::clamp(fp, 0.0, adcmax);
        return fp.to(volts.scalar_type());
    }

}
