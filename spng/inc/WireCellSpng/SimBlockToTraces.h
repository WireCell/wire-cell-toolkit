/** @file SimBlockToTraces.h
    @brief simng node: densify a wire-plane signal block to a per-channel traces tensor.
 */
#ifndef WIRECELL_SPNG_SIMBLOCKTOTRACES
#define WIRECELL_SPNG_SIMBLOCKTOTRACES

#include "WireCellSpng/TorchFunctionNode.h"
#include "WireCellUtil/HanaJsonCPP.h"
#include "WireCellUtil/Units.h"

namespace WireCell::SPNG {
    struct SimBlockToTracesConfig {
        std::string anode{""};  ///< IAnodePlane type:name (channel IDs)
        int face{0};            ///< face ident (or index)
        int plane{0};           ///< plane index
        std::vector<std::string> long_responses{};   ///< IWaveform, eg RC (as SimConvolve)
        double long_padding{1.5 * units::ms};        ///< as SimConvolve
        double tick{0.5 * units::us};                ///< sampling period of long_responses
        std::string tag{"signal"};
        std::string datapath_format{"/sim/{anode}/{face}/{plane}/{tag}/traces"};
        std::string chids_datapath_format{"/sim/{anode}/{face}/{plane}/{tag}/chids"};
        /// Keep the consumed input tensors in the output set (default: drop them).
        bool keep_input{false};
    };
}
BOOST_HANA_ADAPT_STRUCT(WireCell::SPNG::SimBlockToTracesConfig, anode, face, plane,
                        long_responses, long_padding, tick, tag,
                        datapath_format, chids_datapath_format, keep_input);

namespace WireCell::SPNG {

    /** Scatter a (wire, tick) "block" (from SimBlockConvolve, geometry
        "plane") into a dense plane, sum wire segments into channels, apply
        the long (eg RC) responses and emit "traces" + "chids" as SimConvolve
        does.
     */
    class SimBlockToTraces : public TorchFunctionNode {
    public:
        SimBlockToTraces();
        virtual ~SimBlockToTraces() = default;
        virtual WireCell::Configuration default_configuration() const;
        virtual void configure(const WireCell::Configuration& cfg);
        virtual TensorIndex transform_tensors(TensorIndex ti) const;
        /// Drops the consumed inputs unless keep_input.
        virtual TensorIndex combine_tensors(TensorIndex input, TensorIndex produced) const;
    private:
        /// The input tensors this node consumes.
        ITorchTensor::vector consumed(const TensorIndex& ti) const;
        SimBlockToTracesConfig m_cfg;
        torch::Tensor m_chids, m_wire2row;
        int64_t m_nwires{0};
        int m_anode_ident{-1}, m_face_ident{-1};
        int64_t m_long_pad{0};
        mutable torch::Tensor m_long; ///< long response, lazily sized
        mutable int64_t m_long_nticks{-1};
    };
}

#endif
