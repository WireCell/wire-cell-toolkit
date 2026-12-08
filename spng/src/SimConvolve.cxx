/** @file SimConvolve.cxx
    @brief See SimConvolve.h.
 */
#include "WireCellSpng/SimConvolve.h"
#include "WireCellSpng/SimTools.h"
#include "WireCellSpng/Sim/Response.h"
#include "WireCellSpng/Sim/Convolve.h"
#include "WireCellSpng/SimpleTorchTensor.h"
#include "WireCellSpng/TdmTools.h"
#include "WireCellSpng/Util.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/FFTBestLength.h"
#include "WireCellUtil/Fmt.h"

WIRECELL_FACTORY(SPNGSimConvolve,
                 WireCell::SPNG::SimConvolve,
                 WireCell::SPNG::ITorchTensorSetFilter,
                 WireCell::IConfigurable,
                 WireCell::INamed);

using namespace WireCell::HanaJsonCPP;
using torch::indexing::Slice;

namespace WireCell::SPNG {

    SimConvolve::SimConvolve() : TorchFunctionNode("SimConvolve")
    {
        register_input("charge", "");
    }

    WireCell::Configuration SimConvolve::default_configuration() const
    {
        auto cfg = TorchFunctionNode::default_configuration();
        update(cfg, to_json(m_cfg));
        return cfg;
    }

    void SimConvolve::configure(const WireCell::Configuration& cfg)
    {
        TorchFunctionNode::configure(cfg);
        from_json(m_cfg, cfg);
        auto anode = Factory::find_tn<IAnodePlane>(m_cfg.anode);
        auto face = SimTools::find_face(anode, m_cfg.face);
        m_anode_ident = anode->ident();
        m_face_ident = face->ident();
        auto wchids = SimTools::plane_chids(SimTools::find_plane(face, m_cfg.plane));
        std::tie(m_chids, m_wire2row) = SimTools::channel_rows(wchids);
        auto it = SimTools::impact_table(m_cfg.field_response, m_cfg.plane,
                                         m_cfg.short_responses,
                                         m_cfg.overall_short_padding, m_cfg.tick);
        const int64_t R = it.region_size.size();
        m_npad = (int64_t)std::round((R - 1) / 2.0);
        m_conv = std::make_shared<Sim::LacedConvolver>(
            Sim::gen_dense_kernel(it, m_npad),
            SimTools::conv_options(m_cfg.precision, m_cfg.cache_mb, m_cfg.lace_mb));
        m_long_pad = (int64_t)(m_cfg.long_padding / m_cfg.tick);
        m_long = torch::Tensor();
        m_long_nticks = -1;
        log->debug("plane {} kernel {} npad {}", m_cfg.plane, to_string(m_conv->kernel().sizes()), m_npad);
    }

    TensorIndex SimConvolve::transform_tensors(TensorIndex ti) const
    {
        TensorIndex out;
        auto ins = SimTools::match_plane(
            SimTools::select_inputs(ti, input_datapath("charge"), {"charge"}),
            m_anode_ident, m_face_ident, m_cfg.plane);
        for (const auto& in : ins) {
            const auto& imd = in->metadata();
            const int64_t nwires = imd["nwires"].asInt64();
            const int64_t nticks = imd["nticks"].asInt64();
            const int64_t wire0 = imd["wire0"].asInt64();
            const int64_t tick0 = imd["tick0"].asInt64();
            auto charge = in->tensor();
            auto traces = torch::zeros({nwires, nticks},
                                       charge.options().dtype(m_conv->options().dtype));
            if (charge.numel() > 0) {
                // DFT sizes capped at the best length of a whole-plane grid
                const auto& kern = m_conv->kernel();
                const std::vector<int64_t> cap{
                    Sim::smooth_size(nwires + kern.size(1) - 1),
                    Sim::smooth_size(nticks + kern.size(2) - 1)};
                auto full = m_conv->capped(charge.unsqueeze(0), cap)[0];
                // full row r is wire wire0 - npad + r; col c is tick tick0 + c.
                const int64_t w0 = wire0 - m_npad;
                const int64_t a = std::max<int64_t>(0, w0);
                const int64_t b = std::min<int64_t>(nwires, w0 + full.size(0));
                const int64_t tb = std::min<int64_t>(nticks, tick0 + full.size(1));
                if (b > a && tb > tick0) {
                    traces.index_put_({Slice(a, b), Slice(tick0, tb)},
                                      full.index({Slice(a - w0, b - w0), Slice(0, tb - tick0)}));
                }
            }
            if (! m_cfg.long_responses.empty()) {
                if (m_long_nticks != nticks || m_long.device() != traces.device()) {
                    m_long_n = fft_best_length(nticks + m_long_pad);
                    auto lr = SimTools::long_response(m_cfg.long_responses, nticks, m_cfg.tick);
                    m_long = torch::fft::rfft(lr.to(traces.device()).to(traces.scalar_type()), m_long_n, -1);
                    m_long_nticks = nticks;
                }
                traces = Sim::convolve_time_spectrum(traces, m_long, m_long_n);
            }

            // Sum wire segments into channels.
            auto w2r = m_wire2row.to(traces.device());
            auto chtraces = torch::zeros({m_chids.size(0), nticks}, traces.options());
            chtraces.index_add_(0, w2r, traces);
            traces = chtraces;

            Configuration md;
            md["datatype"] = "traces";
            md["tbin"] = 0;
            md["period"] = imd["tick"];
            md["time"] = imd["time"];
            md = SimTools::derive(md, imd, m_cfg.datapath_format, m_cfg.tag);
            out.add(std::make_shared<SimpleTorchTensor>(traces, md));

            Configuration cmd;
            cmd["datatype"] = "chids";
            cmd = SimTools::derive(cmd, imd, m_cfg.chids_datapath_format, m_cfg.tag);
            out.add(std::make_shared<SimpleTorchTensor>(to(m_chids), cmd));
        }
        return out;
    }

    ITorchTensor::vector SimConvolve::consumed(const TensorIndex& ti) const
    {
        return SimTools::match_plane(
            SimTools::select_inputs(ti, input_datapath("charge"), {"charge"}),
            m_anode_ident, m_face_ident, m_cfg.plane);
    }

    TensorIndex SimConvolve::combine_tensors(TensorIndex input, TensorIndex produced) const
    {
        if (m_cfg.keep_input) {
            return TorchFunctionNode::combine_tensors(std::move(input), std::move(produced));
        }
        auto kept = SimTools::without(input, consumed(input));
        return TorchFunctionNode::combine_tensors(std::move(kept), std::move(produced));
    }
}
