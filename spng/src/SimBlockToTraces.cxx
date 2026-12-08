/** @file SimBlockToTraces.cxx
    @brief See SimBlockToTraces.h.
 */
#include "WireCellSpng/SimBlockToTraces.h"
#include "WireCellSpng/SimTools.h"
#include "WireCellSpng/SimpleTorchTensor.h"
#include "WireCellSpng/TdmTools.h"
#include "WireCellIface/IAnodePlane.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/FFTBestLength.h"
#include "WireCellSpng/Sim/Convolve.h"
#include "WireCellUtil/Fmt.h"

WIRECELL_FACTORY(SPNGSimBlockToTraces,
                 WireCell::SPNG::SimBlockToTraces,
                 WireCell::SPNG::ITorchTensorSetFilter,
                 WireCell::IConfigurable,
                 WireCell::INamed);

using namespace WireCell::HanaJsonCPP;

namespace WireCell::SPNG {

    SimBlockToTraces::SimBlockToTraces() : TorchFunctionNode("SimBlockToTraces")
    {
        register_input("block", "");
    }

    WireCell::Configuration SimBlockToTraces::default_configuration() const
    {
        auto cfg = TorchFunctionNode::default_configuration();
        update(cfg, to_json(m_cfg));
        return cfg;
    }

    void SimBlockToTraces::configure(const WireCell::Configuration& cfg)
    {
        TorchFunctionNode::configure(cfg);
        from_json(m_cfg, cfg);
        auto anode = Factory::find_tn<IAnodePlane>(m_cfg.anode);
        auto face = SimTools::find_face(anode, m_cfg.face);
        m_anode_ident = anode->ident();
        m_face_ident = face->ident();
        auto wchids = SimTools::plane_chids(SimTools::find_plane(face, m_cfg.plane));
        m_nwires = wchids.size(0);
        std::tie(m_chids, m_wire2row) = SimTools::channel_rows(wchids);
        m_long_pad = (int64_t)(m_cfg.long_padding / m_cfg.tick);
        m_long = torch::Tensor();
        m_long_nticks = -1;
    }

    TensorIndex SimBlockToTraces::transform_tensors(TensorIndex ti) const
    {
        TensorIndex out;
        auto ins = SimTools::match_plane(
            SimTools::select_inputs(ti, input_datapath("block"), {"block"}),
            m_anode_ident, m_face_ident, m_cfg.plane);
        ITorchTensor::vector sig;
        for (const auto& t : ins) {  // only blocks on the cell grid (convolved)
            if (t->metadata()["grid"].asString() == "cells") sig.push_back(t);
        }
        ins = sig;
        for (const auto& in : ins) {
            const auto& imd = in->metadata();
            auto blk = SimTools::tensors_block(ti, in);
            const int64_t nticks = imd["nticks"].asInt64();
            auto wires = Sim::to_dense(blk, {0, 0}, {m_nwires, nticks});
            auto traces = torch::zeros({m_chids.size(0), nticks}, wires.options());
            traces.index_add_(0, m_wire2row.to(wires.device()), wires);
            if (! m_cfg.long_responses.empty()) {
                if (m_long_nticks != nticks) {
                    m_long = to(SimTools::long_response(m_cfg.long_responses, nticks, m_cfg.tick));
                    m_long_nticks = nticks;
                }
                const int64_t n = fft_best_length(nticks + m_long_pad);
                traces = Sim::convolve_time(traces, m_long, n);
            }

            Configuration md;
            md["datatype"] = "traces";
            md["tbin"] = 0;
            md["period"] = imd["tick"];
            md = SimTools::derive(md, imd, m_cfg.datapath_format, m_cfg.tag);
            for (const char* k : {"axes", "origin", "spacing", "ncells", "grid"}) {
                md.removeMember(k);
            }
            out.add(std::make_shared<SimpleTorchTensor>(traces, md));

            Configuration cmd;
            cmd["datatype"] = "chids";
            cmd = SimTools::derive(cmd, imd, m_cfg.chids_datapath_format, m_cfg.tag);
            out.add(std::make_shared<SimpleTorchTensor>(to(m_chids), cmd));
        }
        return out;
    }

    ITorchTensor::vector SimBlockToTraces::consumed(const TensorIndex& ti) const
    {
        ITorchTensor::vector ret;
        for (const auto& t : SimTools::match_plane(
                 SimTools::select_inputs(ti, input_datapath("block"), {"block"}),
                 m_anode_ident, m_face_ident, m_cfg.plane)) {
            if (t->metadata()["grid"].asString() == "cells") ret.push_back(t);
        }
        return ret;
    }

    TensorIndex SimBlockToTraces::combine_tensors(TensorIndex input, TensorIndex produced) const
    {
        if (m_cfg.keep_input) {
            return TorchFunctionNode::combine_tensors(std::move(input), std::move(produced));
        }
        auto kept = SimTools::without(input, consumed(input));
        return TorchFunctionNode::combine_tensors(std::move(kept), std::move(produced));
    }
}
