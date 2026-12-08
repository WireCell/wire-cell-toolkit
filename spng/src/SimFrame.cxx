/** @file SimFrame.cxx
    @brief See SimFrame.h.
 */
#include "WireCellSpng/SimFrame.h"
#include "WireCellSpng/SimpleTorchTensor.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/Exceptions.h"

WIRECELL_FACTORY(SPNGSimFrame,
                 WireCell::SPNG::SimFrame,
                 WireCell::SPNG::ITorchTensorSetFilter,
                 WireCell::IConfigurable,
                 WireCell::INamed);

using namespace WireCell::HanaJsonCPP;

namespace WireCell::SPNG {

    SimFrame::SimFrame() : TorchFunctionNode("SimFrame")
    {
    }

    WireCell::Configuration SimFrame::default_configuration() const
    {
        auto cfg = TorchFunctionNode::default_configuration();
        update(cfg, to_json(m_cfg));
        return cfg;
    }

    void SimFrame::configure(const WireCell::Configuration& cfg)
    {
        TorchFunctionNode::configure(cfg);
        from_json(m_cfg, cfg);
    }

    TensorIndex SimFrame::transform_tensors(TensorIndex ti) const
    {
        double time = m_cfg.time, period = m_cfg.period;
        if (time < 0 || period <= 0) {
            for (const auto& ten : ti.tensors()) {
                const auto& md = ten->metadata();
                if (md["datatype"].asString() != "traces") continue;
                if (!m_cfg.tag.empty() && md["tag"].asString() != m_cfg.tag) continue;
                if (time < 0) time = md["time"].asDouble();
                if (period <= 0) period = md["period"].asDouble();
                break;
            }
        }
        if (time < 0 || period <= 0) {
            raise<ValueError>("SimFrame: no time/period configured or found in \"%s\" traces",
                              m_cfg.tag);
        }
        const int ident = ti.ident();
        std::string dp = m_cfg.datapath;
        const std::string key = "{ident}";
        if (auto pos = dp.find(key); pos != std::string::npos) {
            dp.replace(pos, key.size(), std::to_string(ident));
        }
        Configuration md;
        md["datatype"] = "frame";
        md["datapath"] = dp;
        md["ident"] = ident;
        md["time"] = time;
        md["period"] = period;
        TensorIndex out;
        out.add(std::make_shared<SimpleTorchTensor>(md));
        return out;
    }
}
