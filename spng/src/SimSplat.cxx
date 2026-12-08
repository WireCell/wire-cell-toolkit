/** @file SimSplat.cxx
    @brief See SimSplat.h.
 */
#include "WireCellSpng/SimSplat.h"
#include "WireCellSpng/SimTools.h"
#include "WireCellSpng/Sim/Raster.h"
#include "WireCellSpng/SimpleTorchTensor.h"
#include "WireCellIface/IAnodePlane.h"
#include "WireCellIface/IFieldResponse.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/Exceptions.h"

#include <cmath>

WIRECELL_FACTORY(SPNGSimSplat,
                 WireCell::SPNG::SimSplat,
                 WireCell::SPNG::ITorchTensorSetFilter,
                 WireCell::IConfigurable,
                 WireCell::INamed);

using namespace WireCell::HanaJsonCPP;
using torch::indexing::Slice;

namespace WireCell::SPNG {

    SimSplat::SimSplat() : TorchFunctionNode("SimSplat")
    {
        register_input("depos", "");
    }

    WireCell::Configuration SimSplat::default_configuration() const
    {
        auto cfg = TorchFunctionNode::default_configuration();
        update(cfg, to_json(m_cfg));
        return cfg;
    }

    void SimSplat::configure(const WireCell::Configuration& cfg)
    {
        TorchFunctionNode::configure(cfg);
        from_json(m_cfg, cfg);
        auto anode = Factory::find_tn<IAnodePlane>(m_cfg.anode);
        m_anode_ident = anode->ident();
        m_face = SimTools::find_face(anode, m_cfg.face);
        auto plane = SimTools::find_plane(m_face, m_cfg.plane);
        m_geom = SimTools::plane_geom(plane);
        std::tie(m_chids, m_wire2row) = SimTools::channel_rows(SimTools::plane_chids(plane));
        m_speed = m_cfg.drift_speed;
        m_origin = m_cfg.response_plane;
        if (! m_cfg.field_response.empty()) {
            const auto& fr = Factory::find_tn<IFieldResponse>(m_cfg.field_response)->field_response();
            m_speed = fr.speed;
            m_origin = fr.origin;
        }
        // As DepoFluxSplat: whole ticks only.
        m_tbins.nbins = (int64_t)(m_cfg.window_duration / m_cfg.tick);
        m_tbins.min = m_cfg.window_start;
        m_tbins.size = m_cfg.tick;
        m_tick_offset = (int)(m_cfg.time_offset / m_cfg.tick);
    }

    TensorIndex SimSplat::transform_tensors(TensorIndex ti) const
    {
        TensorIndex out;
        auto ins = SimTools::select_inputs(ti, input_datapath("depos"), {"depos"});
        if (ins.empty()) {
            log->warn("call={} no depos tensor", get_count());
            return out;
        }
        auto in = ins[0];
        namespace DC = Sim::DepoCol;
        auto d = in->tensor().to(torch::kFloat64);
        auto pos = d.index({Slice(), Slice(DC::x, DC::z + 1)});
        d = d.index({SimTools::sensitive_mask(pos, m_face)});
        pos = d.index({Slice(), Slice(DC::x, DC::z + 1)});

        auto sigL = d.index({Slice(), DC::L});
        if (m_cfg.smear_long > 0) {
            const double extra = m_cfg.smear_long * m_cfg.tick * m_speed;
            sigL = torch::sqrt(sigL * sigL + extra * extra);
        }
        auto sigT = d.index({Slice(), DC::T});
        if (m_cfg.smear_tran > 0) {
            const double extra = m_cfg.smear_tran * m_geom.pitch;
            sigT = torch::sqrt(sigT * sigT + extra * extra);
        }
        auto cg = Sim::gen_splat(Sim::pitch_coordinate(pos, m_geom), sigT,
                                 d.index({Slice(), DC::t}) + m_origin / m_speed,
                                 sigL / m_speed, d.index({Slice(), DC::q}),
                                 m_geom, m_tbins, m_cfg.nsigma, m_cfg.batch_size);

        const int64_t nticks = m_tbins.nbins;
        auto wires = torch::zeros({m_geom.nwires, nticks}, cg.charge.options());
        if (cg.charge.numel() > 0) {
            const int64_t W = cg.charge.size(1), T = cg.charge.size(2);
            wires.index_put_({Slice(cg.wire0, cg.wire0 + W), Slice(cg.tick0, cg.tick0 + T)},
                             cg.charge[0]);
        }
        auto traces = torch::zeros({m_chids.size(0), nticks}, wires.options());
        traces.index_add_(0, m_wire2row.to(wires.device()), wires);

        Configuration from = in->metadata();
        from["anode"] = m_anode_ident;
        from["face"] = m_face->ident();
        from["plane"] = m_cfg.plane;
        Configuration md;
        md["datatype"] = "traces";
        md["tbin"] = m_tick_offset;
        md["period"] = m_tbins.size;
        md["time"] = m_tbins.min - m_cfg.reference_time;
        md["ndepos"] = (Json::Int64)cg.ndepos;
        md = SimTools::derive(md, from, m_cfg.datapath_format, m_cfg.tag);
        out.add(std::make_shared<SimpleTorchTensor>(traces, md));
        Configuration cmd;
        cmd["datatype"] = "chids";
        cmd = SimTools::derive(cmd, from, m_cfg.chids_datapath_format, m_cfg.tag);
        out.add(std::make_shared<SimpleTorchTensor>(to(m_chids), cmd));
        log->debug("call={} plane={} splat {} depos", get_count(), m_cfg.plane, cg.ndepos);
        return out;
    }
}
