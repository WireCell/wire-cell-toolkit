/** @file SimCharge.cxx
    @brief See SimCharge.h.
 */
#include "WireCellSpng/SimCharge.h"
#include "WireCellSpng/SimTools.h"
#include "WireCellSpng/Sim/Raster.h"
#include "WireCellSpng/SimpleTorchTensor.h"
#include "WireCellSpng/TdmTools.h"
#include "WireCellSpng/Util.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/Exceptions.h"

WIRECELL_FACTORY(SPNGSimCharge,
                 WireCell::SPNG::SimCharge,
                 WireCell::SPNG::ITorchTensorSetFilter,
                 WireCell::IConfigurable,
                 WireCell::INamed);

using namespace WireCell::HanaJsonCPP;
using torch::indexing::Slice;

namespace WireCell::SPNG {

    SimCharge::SimCharge() : TorchFunctionNode("SimCharge")
    {
        register_input("depos", "");
    }

    WireCell::Configuration SimCharge::default_configuration() const
    {
        auto cfg = TorchFunctionNode::default_configuration();
        update(cfg, to_json(m_cfg));
        return cfg;
    }

    void SimCharge::configure(const WireCell::Configuration& cfg)
    {
        TorchFunctionNode::configure(cfg);
        from_json(m_cfg, cfg);
        if (m_cfg.precision != "float" && m_cfg.precision != "double") {
            raise<ValueError>("SimCharge: precision must be \"float\" or \"double\"");
        }
        auto anode = Factory::find_tn<IAnodePlane>(m_cfg.anode);
        m_anode_ident = anode->ident();
        m_face = SimTools::find_face(anode, m_cfg.face);
        m_geom = SimTools::plane_geom(SimTools::find_plane(m_face, m_cfg.plane));
        // As gen's Binning(readout/tick, start, start+readout).
        m_tbins.nbins = (int64_t)(m_cfg.readout_time / m_cfg.tick);
        m_tbins.min = m_cfg.start_time;
        m_tbins.size = m_cfg.readout_time / m_tbins.nbins;
        m_gen.reset();
    }

    TensorIndex SimCharge::transform_tensors(TensorIndex ti) const
    {
        TensorIndex out;
        auto ins = SimTools::select_inputs(ti, input_datapath("depos"), {"depos"});
        if (ins.empty()) {
            log->warn("call={} no depos tensor", get_count());
            return out;
        }
        if (m_cfg.fluctuate && !m_gen) {
            m_gen = SimTools::make_generator(device(), m_cfg.seed);
        }
        auto in = ins[0];
        auto d = in->tensor().to(torch::kFloat64);
        auto pos = d.index({Slice(), Slice(Sim::DepoCol::x, Sim::DepoCol::z + 1)});
        auto keep = SimTools::sensitive_mask(pos, m_face);
        d = d.index({keep});
        pos = d.index({Slice(), Slice(Sim::DepoCol::x, Sim::DepoCol::z + 1)});

        auto pitch = Sim::pitch_coordinate(pos, m_geom);
        auto cg = Sim::gen_raster(pitch, d.index({Slice(), Sim::DepoCol::T}),
                                  d.index({Slice(), Sim::DepoCol::t}),
                                  d.index({Slice(), Sim::DepoCol::L}) / m_cfg.drift_speed,
                                  d.index({Slice(), Sim::DepoCol::q}),
                                  m_geom, m_tbins, m_cfg.nsigma, m_cfg.linear,
                                  m_cfg.fluctuate ? m_gen : std::nullopt,
                                  m_cfg.batch_size,
                                  m_cfg.precision == "double" ? torch::kFloat64 : torch::kFloat32);

        Configuration md;
        md["datatype"] = "charge";
        md["anode"] = m_anode_ident;
        md["face"] = m_face->ident();
        md["plane"] = m_cfg.plane;
        md["wire0"] = (Json::Int64)cg.wire0;
        md["tick0"] = (Json::Int64)cg.tick0;
        md["nwires"] = (Json::Int64)m_geom.nwires;
        md["nticks"] = (Json::Int64)m_tbins.nbins;
        md["tick"] = m_tbins.size;
        md["time"] = m_tbins.min;
        md["ndepos"] = (Json::Int64)cg.ndepos;
        md = SimTools::derive(md, in->metadata(), m_cfg.datapath_format, m_cfg.tag);
        out.add(std::make_shared<SimpleTorchTensor>(cg.charge, md));
        log->debug("call={} plane={} {} depos -> charge {}", get_count(), m_cfg.plane,
                   cg.ndepos, to_string(cg.charge.sizes()));
        return out;
    }
}
