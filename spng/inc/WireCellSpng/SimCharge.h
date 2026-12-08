/** @file SimCharge.h
    @brief simng node: bin drifted depos onto one plane's dense impact grid.
 */
#ifndef WIRECELL_SPNG_SIMCHARGE
#define WIRECELL_SPNG_SIMCHARGE

#include "WireCellSpng/TorchFunctionNode.h"
#include "WireCellSpng/Sim/Depos.h"
#include "WireCellIface/IAnodePlane.h"
#include "WireCellUtil/HanaJsonCPP.h"
#include "WireCellUtil/Units.h"

#include <optional>

namespace WireCell::SPNG {
    struct SimChargeConfig {
        std::string anode{""};   ///< IAnodePlane type:name
        int face{0};             ///< face ident (or index)
        int plane{0};            ///< plane index (WirePlaneId::index())
        double tick{0.5 * units::us};          ///< readout period
        double start_time{0.0};                ///< readout start time
        double readout_time{5.0 * units::ms};  ///< readout duration
        double drift_speed{1.6 * units::mm / units::us}; ///< converts sigma_L to time
        double nsigma{3.0};      ///< Gaussian truncation
        bool linear{true};       ///< gen "linear" impact split (else 50/50)
        bool fluctuate{false};   ///< gen binomial fluctuation of the patches
        int seed{-1};            ///< generator seed
        int batch_size{0};       ///< depos per rasterization batch, 0 for no limit
        /// Charge grid precision: "float" (gen's own) or "double".
        std::string precision{"float"};
        std::string tag{"charge"};
        std::string datapath_format{"/sim/{anode}/{face}/{plane}/charge"};
    };
}
BOOST_HANA_ADAPT_STRUCT(WireCell::SPNG::SimChargeConfig, anode, face, plane, tick, start_time,
                        readout_time, drift_speed, nsigma, linear, fluctuate, seed, batch_size, precision, tag,
                        datapath_format);

namespace WireCell::SPNG {

    /** Bin drifted depos onto the dense (impact group, wire, tick) grid of
        one plane, exactly as Gen::DepoTransform does before convolution
        (see Sim::gen_raster()).

        Input: one "depos" tensor (or input_tensors.depos).  Only depos inside
        the face's sensitive volume are used.  Output: a "charge" tensor with
        metadata anode, face, plane, wire0, tick0, nwires, nticks, tick, time.
     */
    class SimCharge : public TorchFunctionNode {
    public:
        SimCharge();
        virtual ~SimCharge() = default;
        virtual WireCell::Configuration default_configuration() const;
        virtual void configure(const WireCell::Configuration& cfg);
        virtual TensorIndex transform_tensors(TensorIndex ti) const;
    private:
        SimChargeConfig m_cfg;
        IAnodeFace::pointer m_face;
        Sim::PlaneGeom m_geom;
        Sim::Binning1D m_tbins;
        int m_anode_ident{0};
        mutable std::optional<torch::Generator> m_gen;
    };
}

#endif
