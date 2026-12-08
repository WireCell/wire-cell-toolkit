/** @file SimDigitizer.h
    @brief simng node: digitize "traces" tensors to ADC.
 */
#ifndef WIRECELL_SPNG_SIMDIGITIZER
#define WIRECELL_SPNG_SIMDIGITIZER

#include "WireCellSpng/TorchFunctionNode.h"
#include "WireCellUtil/HanaJsonCPP.h"
#include "WireCellUtil/Units.h"

namespace WireCell::SPNG {
    struct SimDigitizerConfig {
        int resolution{12};                         ///< ADC bits
        double gain{1.0};                           ///< pre-ADC gain
        std::vector<double> fullscale{0.0, 2.0 * units::volt}; ///< [lo, hi] voltage
        /// Baseline voltage per plane index (selected by the "plane"
        /// metadata of the traces); a single value applies to all.
        std::vector<double> baselines{900 * units::mV, 900 * units::mV, 200 * units::mV};
        bool round{false};                          ///< round (true) or floor (gen default)
        std::string tag{"adc"};
        std::string datapath_format{""};
    };
}
BOOST_HANA_ADAPT_STRUCT(WireCell::SPNG::SimDigitizerConfig, resolution, gain, fullscale,
                        baselines, round, tag, datapath_format);

namespace WireCell::SPNG {

    /** Digitize each "traces" tensor as Gen::Digitizer does (Sim::digitize()).
     */
    class SimDigitizer : public TorchFunctionNode {
    public:
        SimDigitizer();
        virtual ~SimDigitizer() = default;
        virtual WireCell::Configuration default_configuration() const;
        virtual void configure(const WireCell::Configuration& cfg);
        virtual TensorIndex transform_tensors(TensorIndex ti) const;
    private:
        SimDigitizerConfig m_cfg;
    };
}

#endif
