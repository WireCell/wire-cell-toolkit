/** @file SimDigitizer.cxx
    @brief See SimDigitizer.h.
 */
#include "WireCellSpng/SimDigitizer.h"
#include "WireCellSpng/SimTools.h"
#include "WireCellSpng/Sim/Digitize.h"
#include "WireCellSpng/SimpleTorchTensor.h"
#include "WireCellSpng/TdmTools.h"
#include "WireCellUtil/NamedFactory.h"

WIRECELL_FACTORY(SPNGSimDigitizer,
                 WireCell::SPNG::SimDigitizer,
                 WireCell::SPNG::ITorchTensorSetFilter,
                 WireCell::IConfigurable,
                 WireCell::INamed);

using namespace WireCell::HanaJsonCPP;

namespace WireCell::SPNG {

    SimDigitizer::SimDigitizer() : TorchFunctionNode("SimDigitizer")
    {
        register_input("traces", "");
    }

    WireCell::Configuration SimDigitizer::default_configuration() const
    {
        auto cfg = TorchFunctionNode::default_configuration();
        update(cfg, to_json(m_cfg));
        return cfg;
    }

    void SimDigitizer::configure(const WireCell::Configuration& cfg)
    {
        TorchFunctionNode::configure(cfg);
        from_json(m_cfg, cfg);
        if (m_cfg.fullscale.size() != 2) {
            raise<ValueError>("SimDigitizer: fullscale needs two values");
        }
        if (m_cfg.baselines.empty()) {
            raise<ValueError>("SimDigitizer: no baselines");
        }
    }

    TensorIndex SimDigitizer::transform_tensors(TensorIndex ti) const
    {
        Sim::DigitizeParams p;
        p.gain = m_cfg.gain;
        p.fs_lo = m_cfg.fullscale[0];
        p.fs_hi = m_cfg.fullscale[1];
        p.resolution = m_cfg.resolution;
        p.round = m_cfg.round;
        TensorIndex out;
        auto ins = SimTools::select_inputs(ti, input_datapath("traces"), {"traces"});
        for (const auto& in : ins) {
            const auto& imd = in->metadata();
            size_t ib = 0;
            if (m_cfg.baselines.size() > 1) {
                ib = imd["plane"].asInt();
                if (ib >= m_cfg.baselines.size()) {
                    raise<ValueError>("SimDigitizer: no baseline for plane %d", ib);
                }
            }
            // gen holds the baseline as float
            const double bl = (float)m_cfg.baselines[ib];
            auto adc = Sim::digitize(in->tensor(), torch::tensor(bl, in->tensor().options().dtype(torch::kFloat64)), p);
            Configuration md;
            md = TDM::derive_metadata(md, imd, m_cfg.datapath_format, m_cfg.tag);
            out.add(std::make_shared<SimpleTorchTensor>(adc, md));
        }
        return out;
    }
}
