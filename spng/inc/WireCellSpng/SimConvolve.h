/** @file SimConvolve.h
    @brief simng node: convolve one plane's dense charge grid with its detector response.
 */
#ifndef WIRECELL_SPNG_SIMCONVOLVE
#define WIRECELL_SPNG_SIMCONVOLVE

#include "WireCellSpng/TorchFunctionNode.h"
#include "WireCellSpng/Sim/Convolve.h"
#include "WireCellIface/IAnodePlane.h"
#include "WireCellUtil/HanaJsonCPP.h"
#include "WireCellUtil/Units.h"

namespace WireCell::SPNG {
    struct SimConvolveConfig {
        std::string anode{""};          ///< IAnodePlane type:name (for channel IDs)
        int face{0};                    ///< face ident (or index)
        int plane{0};                   ///< plane index, also the FR plane id
        std::string field_response{"FieldResponse"}; ///< IFieldResponse type:name
        std::vector<std::string> short_responses{};  ///< IWaveform, eg electronics
        double overall_short_padding{100 * units::us}; ///< gen PIR parameter
        std::vector<std::string> long_responses{};   ///< IWaveform, eg RC
        double long_padding{1.5 * units::ms};        ///< gen PIR parameter
        double tick{0.5 * units::us};   ///< readout period
        /// DFT precision: "float" (gen's own) or "double".  Output traces
        /// have this precision.
        std::string precision{"float"};
        double cache_mb{1536};          ///< kernel spectra cache budget
        double lace_mb{1024};           ///< signal spectra per batched DFT
        std::string tag{"signal"};
        std::string datapath_format{"/sim/{anode}/{face}/{plane}/{tag}/traces"};
        std::string chids_datapath_format{"/sim/{anode}/{face}/{plane}/{tag}/chids"};
        /// Keep the consumed input tensors in the output set (default: drop them).
        bool keep_input{false};
    };
}
BOOST_HANA_ADAPT_STRUCT(WireCell::SPNG::SimConvolveConfig, anode, face, plane, field_response,
                        short_responses, overall_short_padding, long_responses, long_padding,
                        tick, precision, cache_mb, lace_mb, tag, datapath_format,
                        chids_datapath_format, keep_input);

namespace WireCell::SPNG {

    /** Convolve a "charge" grid (from SimCharge) with the plane's field x
        electronics response, as Gen::ImpactTransform does, in one batched
        laced DFT over all impact positions.

        Output: a dense "traces" tensor (nchannels, nticks) for the whole
        plane (tbin 0, time and period from the charge metadata) and a
        "chids" tensor.  Wire segments sharing a channel (wrapped wires) are
        summed; channel rows are ordered by first appearance in wire order.
     */
    class SimConvolve : public TorchFunctionNode {
    public:
        SimConvolve();
        virtual ~SimConvolve() = default;
        virtual WireCell::Configuration default_configuration() const;
        virtual void configure(const WireCell::Configuration& cfg);
        virtual TensorIndex transform_tensors(TensorIndex ti) const;
        /// Drops the consumed inputs unless keep_input.
        virtual TensorIndex combine_tensors(TensorIndex input, TensorIndex produced) const;
    private:
        /// The input tensors this node consumes.
        ITorchTensor::vector consumed(const TensorIndex& ti) const;
        SimConvolveConfig m_cfg;
        std::shared_ptr<Sim::LacedConvolver> m_conv; ///< kernel (G, K, nshort) + cached spectra
        torch::Tensor m_chids;    ///< (nchannels,) unique channel IDs
        torch::Tensor m_wire2row; ///< (nwires,) channel row of each wire
        int64_t m_npad{0};
        int m_anode_ident{-1}, m_face_ident{-1};
        int64_t m_long_pad{0};
        mutable torch::Tensor m_long; ///< rfft of the long response, lazily sized
        mutable int64_t m_long_nticks{-1};
        mutable int64_t m_long_n{0};  ///< its DFT size
    };
}

#endif
