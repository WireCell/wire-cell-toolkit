/** @file SimMergeFaces.h
    @brief simng node: sum per-face "traces" of each anode plane into channels.
 */
#ifndef WIRECELL_SPNG_SIMMERGEFACES
#define WIRECELL_SPNG_SIMMERGEFACES

#include "WireCellSpng/TorchFunctionNode.h"
#include "WireCellUtil/HanaJsonCPP.h"

namespace WireCell::SPNG {
    struct SimMergeFacesConfig {
        std::string tag{"signal"};  ///< tag of the per-face traces to merge (and of the output)
        std::string datapath_format{"/sim/{anode}/{plane}/{tag}/traces"};
        std::string chids_datapath_format{"/sim/{anode}/{plane}/{tag}/chids"};
    };
}
BOOST_HANA_ADAPT_STRUCT(WireCell::SPNG::SimMergeFacesConfig, tag, datapath_format,
                        chids_datapath_format);

namespace WireCell::SPNG {

    /** Merge the per-(face, plane) "traces" of an anode into one per-plane
        "traces" (+ "chids") tensor.

        A channel may have wires on both faces of an anode (wrapped
        induction wires, eg ProtoDUNE-HD/SP), so per-face traces hold the
        same channel more than once.  gen sums faces before adding noise and
        digitizing; this node does that sum so that noise and the ADC
        baseline are applied once per channel.  Channels are ordered by first
        appearance (face order, then row).  The consumed per-face traces and
        their chids are removed from the output set; all else passes through.
        Output metadata has "face" = -1.
     */
    class SimMergeFaces : public TorchFunctionNode {
    public:
        SimMergeFaces();
        virtual ~SimMergeFaces() = default;
        virtual WireCell::Configuration default_configuration() const;
        virtual void configure(const WireCell::Configuration& cfg);
        virtual TensorIndex transform_tensors(TensorIndex ti) const;
        virtual TensorIndex combine_tensors(TensorIndex input, TensorIndex produced) const;
    private:
        SimMergeFacesConfig m_cfg;
        /// Per-face "traces" this node consumes.
        ITorchTensor::vector consumed(const TensorIndex& ti) const;
    };
}

#endif
