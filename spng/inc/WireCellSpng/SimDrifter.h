/** @file SimDrifter.h
    @brief simng node: drift "depos" and "segments" tensors to the response plane.
 */
#ifndef WIRECELL_SPNG_SIMDRIFTER
#define WIRECELL_SPNG_SIMDRIFTER

#include "WireCellSpng/TorchFunctionNode.h"
#include "WireCellSpng/Sim/Drift.h"
#include "WireCellUtil/HanaJsonCPP.h"
#include "WireCellUtil/Units.h"

#include <optional>

namespace WireCell::SPNG {
    struct SimDrifterConfig {
        double DL{7.2 * units::centimeter2 / units::second}; ///< longitudinal diffusion
        double DT{12.0 * units::centimeter2 / units::second};///< transverse diffusion
        double lifetime{8 * units::ms};                      ///< electron lifetime
        bool fluctuate{true};                                ///< binomial absorption
        double drift_speed{1.6 * units::mm / units::us};     ///< drift speed
        double time_offset{0};                               ///< added to times
        double charge_scale{1.0};                            ///< multiplies charge
        int axis{0};                                         ///< drift axis
        int seed{-1};          ///< generator seed, negative is nondeterministic
        std::string tag{"drifted"};       ///< output metadata tag
        std::string datapath_format{""};  ///< output datapath format ("" keeps input)
    };
}
BOOST_HANA_ADAPT_STRUCT(WireCell::SPNG::SimDrifterConfig, DL, DT, lifetime, fluctuate,
                        drift_speed, time_offset, charge_scale, axis, seed, tag,
                        datapath_format);

namespace WireCell::SPNG {

    /** Drift depos or segments as Gen::Drifter does (see Sim/Drift.h).

        Input: tensors of datatype "depos" and/or "segments" (or the one at
        input_tensors.depos).  Output: the drifted tensor (same datatype) and
        a child "index" tensor mapping output rows to input rows.

        Configuration adds to SimDrifterConfig an "xregions" array of
        {anode, response, cathode} drift-axis coordinates (numbers or {x:...})
        in the format of Gen::Drifter.
     */
    class SimDrifter : public TorchFunctionNode {
    public:
        SimDrifter();
        virtual ~SimDrifter() = default;
        virtual WireCell::Configuration default_configuration() const;
        virtual void configure(const WireCell::Configuration& cfg);
        virtual TensorIndex transform_tensors(TensorIndex ti) const;
    private:
        SimDrifterConfig m_cfg;
        std::vector<Sim::DriftRegion> m_regions;
        mutable std::optional<torch::Generator> m_gen;
    };
}

#endif
