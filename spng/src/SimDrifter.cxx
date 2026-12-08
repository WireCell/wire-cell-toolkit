/** @file SimDrifter.cxx
    @brief See SimDrifter.h.
 */
#include "WireCellSpng/SimDrifter.h"
#include "WireCellSpng/SimTools.h"
#include "WireCellSpng/SimpleTorchTensor.h"
#include "WireCellSpng/TdmTools.h"
#include "WireCellUtil/NamedFactory.h"

WIRECELL_FACTORY(SPNGSimDrifter,
                 WireCell::SPNG::SimDrifter,
                 WireCell::SPNG::ITorchTensorSetFilter,
                 WireCell::IConfigurable,
                 WireCell::INamed);

using namespace WireCell::HanaJsonCPP;

namespace WireCell::SPNG {

    SimDrifter::SimDrifter() : TorchFunctionNode("SimDrifter")
    {
        register_input("depos", "");
    }

    WireCell::Configuration SimDrifter::default_configuration() const
    {
        auto cfg = TorchFunctionNode::default_configuration();
        update(cfg, to_json(m_cfg));
        cfg["xregions"] = Json::arrayValue;
        return cfg;
    }

    void SimDrifter::configure(const WireCell::Configuration& cfg)
    {
        TorchFunctionNode::configure(cfg);
        from_json(m_cfg, cfg);
        m_regions = SimTools::parse_xregions(cfg["xregions"]);
        if (m_regions.empty()) {
            raise<ValueError>("SimDrifter: no xregions given");
        }
        if (m_cfg.drift_speed <= 0) {
            raise<ValueError>("SimDrifter: drift speed must be positive");
        }
        m_gen.reset();
    }

    TensorIndex SimDrifter::transform_tensors(TensorIndex ti) const
    {
        if (!m_gen) {
            m_gen = SimTools::make_generator(device(), m_cfg.seed);
        }
        Sim::DriftParams p;
        p.speed = m_cfg.drift_speed;
        p.DL = m_cfg.DL;
        p.DT = m_cfg.DT;
        p.lifetime = m_cfg.lifetime;
        p.fluctuate = m_cfg.fluctuate;
        p.time_offset = m_cfg.time_offset;
        p.charge_scale = m_cfg.charge_scale;
        p.axis = m_cfg.axis;

        TensorIndex out;
        auto ins = SimTools::select_inputs(ti, input_datapath("depos"), {"depos", "segments"});
        for (const auto& in : ins) {
            const auto dt = in->metadata()["datatype"].asString();
            Sim::DriftResult res = (dt == "segments")
                ? Sim::drift_segments(in->tensor(), m_regions, p, m_gen)
                : Sim::drift_depos(in->tensor(), m_regions, p, m_gen);
            Configuration md;
            md["datatype"] = dt;
            md["ndropped"] = (Json::Int64)(in->tensor().size(0) - res.tensor.size(0));
            md = TDM::derive_metadata(md, in->metadata(), m_cfg.datapath_format, m_cfg.tag);
            auto ten = std::make_shared<SimpleTorchTensor>(res.tensor, md);
            out.add(ten);
            Configuration imd;
            imd["datatype"] = "index";
            imd["parent"] = md["datapath"];
            imd["datapath"] = md["datapath"].asString() + "/index";
            out.add(std::make_shared<SimpleTorchTensor>(res.index, imd));
            log->debug("call={} drifted {} of {} {}", get_count(), res.tensor.size(0),
                       in->tensor().size(0), dt);
        }
        return out;
    }
}
