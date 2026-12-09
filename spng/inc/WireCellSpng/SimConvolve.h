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
    /// One (anode, face) whose plane charge a SimConvolve convolves.
    struct SimConvolveMember {
        std::string anode{""};          ///< IAnodePlane type:name
        int face{0};                    ///< face ident (or index)
    };
    struct SimConvolveConfig {
        std::string anode{""};          ///< IAnodePlane type:name (for channel IDs)
        int face{0};                    ///< face ident (or index)
        int plane{0};                   ///< plane index, also the FR plane id
        /// The (anode, face) members whose plane charge this node
        /// convolves.  Empty means the single member (anode, face).  All
        /// members must share this node's response (eg the faces of an
        /// anode, or the anodes of a detector with one field response).
        std::vector<SimConvolveMember> members{};
        /// The maximum number of members convolved in one batched DFT, as
        /// TensorForward's nbatch: 0 (or 1) convolves one member at a time.
        int nbatch{0};
        /// DFT sizes: "snap" ({2^a, 3 2^a} >= the charge box + kernel,
        /// capped at the whole plane: small boxes, varying shapes) or
        /// "plane" (always the whole-plane size: one shape, so one DFT plan
        /// and one cached kernel spectrum per batch size, at the cost of
        /// transforming the whole plane for small events).
        std::string dft_shape{"snap"};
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
BOOST_HANA_ADAPT_STRUCT(WireCell::SPNG::SimConvolveMember, anode, face);
BOOST_HANA_ADAPT_STRUCT(WireCell::SPNG::SimConvolveConfig, anode, face, plane, members, nbatch, dft_shape,
                        field_response,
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

        Batching: one node may serve several (anode, face) "members" of
        the same plane that share a response.  Their charge grids are
        placed in a common (wire, tick) box and stacked along a leading
        batch dimension, up to nbatch at a time, and convolved in one
        LacedConvolver call (one set of DFTs, one cached kernel spectrum).
        Each member still gets its own unbatched "traces" and "chids", so
        downstream nodes are unaffected.  Results equal the unbatched ones
        to float rounding (the common box may give larger DFT sizes).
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
        /// Per-member channel layout.
        struct Member {
            int anode{-1}, face{-1};  ///< idents
            torch::Tensor chids;      ///< (nchannels,) unique channel IDs
            torch::Tensor wire2row;   ///< (nwires,) channel row of each wire
        };
        /// Charge input of member index.
        using Input = std::pair<size_t, ITorchTensor::pointer>;
        std::vector<Input> inputs(const TensorIndex& ti) const;
        /// Convolve a batch of inputs to their (nwires, nticks) wire traces
        /// (before long responses and channel summing).
        std::vector<torch::Tensor> convolve(const std::vector<Input>& batch) const;
        SimConvolveConfig m_cfg;
        std::shared_ptr<Sim::LacedConvolver> m_conv; ///< kernel (G, K, nshort) + cached spectra
        std::vector<Member> m_members;
        int64_t m_npad{0};
        int64_t m_long_pad{0};
        mutable torch::Tensor m_long; ///< rfft of the long response, lazily sized
        mutable int64_t m_long_nticks{-1};
        mutable int64_t m_long_n{0};  ///< its DFT size
    };
}

#endif
