/** @file SimFrame.h
    @brief simng node: add the TDM "frame" tensor so SPNGTdmToFrame can make an IFrame.
 */
#ifndef WIRECELL_SPNG_SIMFRAME
#define WIRECELL_SPNG_SIMFRAME

#include "WireCellSpng/TorchFunctionNode.h"
#include "WireCellUtil/HanaJsonCPP.h"

namespace WireCell::SPNG {
    struct SimFrameConfig {
        /// Frame time.  If negative, take the "time" of the first selected
        /// "traces" tensor.
        double time{-1};
        /// Sampling period.  If not positive, take the "period" of the first
        /// selected "traces" tensor.
        double period{0};
        /// Only "traces" with this tag are consulted for time/period.
        std::string tag{"adc"};
        /// Datapath of the frame tensor; "{ident}" is replaced by the set ident.
        std::string datapath{"/frames/{ident}/frame"};
    };
}
BOOST_HANA_ADAPT_STRUCT(WireCell::SPNG::SimFrameConfig, time, period, tag, datapath);

namespace WireCell::SPNG {

    /** Pass all tensors through and add one metadata-only tensor of datatype
        "frame" (keys ident, time, period) as SPNGFrameToTdm makes.  Placed at
        the end of a simng pipeline, it lets SPNGTdmToFrame convert simng
        "traces" (+ "chids") to an IFrame for OG consumers (OSP, frame files).
     */
    class SimFrame : public TorchFunctionNode {
    public:
        SimFrame();
        virtual ~SimFrame() = default;
        virtual WireCell::Configuration default_configuration() const;
        virtual void configure(const WireCell::Configuration& cfg);
        virtual TensorIndex transform_tensors(TensorIndex ti) const;
    private:
        SimFrameConfig m_cfg;
    };
}

#endif
