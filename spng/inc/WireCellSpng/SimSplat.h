/** @file SimSplat.h
    @brief simng node: "true signal" splat of drifted depos on one plane.
 */
#ifndef WIRECELL_SPNG_SIMSPLAT
#define WIRECELL_SPNG_SIMSPLAT

#include "WireCellSpng/TorchFunctionNode.h"
#include "WireCellSpng/Sim/Depos.h"
#include "WireCellIface/IAnodeFace.h"
#include "WireCellUtil/HanaJsonCPP.h"
#include "WireCellUtil/Units.h"

namespace WireCell::SPNG {
    struct SimSplatConfig {
        std::string anode{""};   ///< IAnodePlane type:name
        int face{0};             ///< face ident (or index)
        int plane{0};            ///< plane index
        /// IFieldResponse giving the response plane distance (origin) and
        /// drift speed, as DepoFluxSplat.  If empty, drift_speed and
        /// response_plane are used.
        std::string field_response{""};
        double drift_speed{1.6 * units::mm / units::us};
        double response_plane{10 * units::cm};
        double tick{0.5 * units::us};          ///< sample period
        double window_start{0.0};              ///< acceptance window start (nominal time)
        double window_duration{8096 * 0.5 * units::us};
        double nsigma{3.0};
        double smear_long{0.0};  ///< extra longitudinal sigma in ticks (in quadrature)
        double smear_tran{0.0};  ///< extra transverse sigma in pitches (in quadrature)
        double reference_time{0.0}; ///< subtracted from window_start for the trace time
        double time_offset{0.0};    ///< added to tbin, truncated to ticks
        int batch_size{0};
        std::string tag{"splat"};
        std::string datapath_format{"/sim/{anode}/{face}/{plane}/{tag}/traces"};
        std::string chids_datapath_format{"/sim/{anode}/{face}/{plane}/{tag}/chids"};
    };
}
BOOST_HANA_ADAPT_STRUCT(WireCell::SPNG::SimSplatConfig, anode, face, plane, field_response,
                        drift_speed, response_plane, tick, window_start, window_duration,
                        nsigma, smear_long, smear_tran, reference_time, time_offset,
                        batch_size, tag, datapath_format, chids_datapath_format);

namespace WireCell::SPNG {

    /** Bin the drifted "depos" of one face onto one plane's (channel, tick)
        grid with Gaussian extent and no detector response: the TDM analog
        of Gen::DepoFluxSplat (see Sim::gen_splat()).  Depos at the response
        plane are moved to the collection plane in time (+ origin / speed).
        Emits per-channel "traces" (positive charge, tag "splat") and
        "chids"; SimMergeFaces(tag="splat") merges faces.
     */
    class SimSplat : public TorchFunctionNode {
    public:
        SimSplat();
        virtual ~SimSplat() = default;
        virtual WireCell::Configuration default_configuration() const;
        virtual void configure(const WireCell::Configuration& cfg);
        virtual TensorIndex transform_tensors(TensorIndex ti) const;
    private:
        SimSplatConfig m_cfg;
        IAnodeFace::pointer m_face;
        int m_anode_ident{-1};
        Sim::PlaneGeom m_geom;
        Sim::Binning1D m_tbins;
        double m_speed{0}, m_origin{0};
        int m_tick_offset{0};
        torch::Tensor m_chids, m_wire2row;
    };
}

#endif
