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
        if (m_cfg.nbatch < 0) {
            raise<ValueError>("SimConvolve: nbatch must be >= 0");
        }
        if (m_cfg.dft_shape != "snap" && m_cfg.dft_shape != "plane") {
            raise<ValueError>("SimConvolve: dft_shape must be \"snap\" or \"plane\"");
        }
        auto members = m_cfg.members;
        if (members.empty()) {
            members.push_back({m_cfg.anode, m_cfg.face});
        }
        m_members.clear();
        for (const auto& mc : members) {
            auto anode = Factory::find_tn<IAnodePlane>(mc.anode);
            auto face = SimTools::find_face(anode, mc.face);
            Member m;
            m.anode = anode->ident();
            m.face = face->ident();
            auto wchids = SimTools::plane_chids(SimTools::find_plane(face, m_cfg.plane));
            std::tie(m.chids, m.wire2row) = SimTools::channel_rows(wchids);
            m_members.push_back(m);
        }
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
        log->debug("plane {} members {} nbatch {} kernel {} npad {}", m_cfg.plane,
                   m_members.size(), m_cfg.nbatch, to_string(m_conv->kernel().sizes()), m_npad);
    }

    std::vector<SimConvolve::Input> SimConvolve::inputs(const TensorIndex& ti) const
    {
        auto sel = SimTools::select_inputs(ti, input_datapath("charge"), {"charge"});
        std::vector<Input> ret;
        for (size_t im = 0; im < m_members.size(); ++im) {
            const auto& m = m_members[im];
            for (const auto& in : SimTools::match_plane(sel, m.anode, m.face, m_cfg.plane)) {
                ret.emplace_back(im, in);
            }
        }
        return ret;
    }

    std::vector<torch::Tensor> SimConvolve::convolve(const std::vector<Input>& batch) const
    {
        const auto dtype = m_conv->options().dtype;
        const auto& kern = m_conv->kernel();
        std::vector<torch::Tensor> traces;
        // The common box over the non-empty grids: wires [w_lo, w_hi),
        // ticks [t_lo, t_hi).  Caps: best DFT lengths of a whole plane.
        int64_t w_lo = 0, w_hi = 0, t_lo = 0, t_hi = 0, cap_w = 0, cap_t = 0;
        bool any = false;
        torch::TensorOptions opts;
        for (const auto& [im, in] : batch) {
            const auto& imd = in->metadata();
            const int64_t nwires = imd["nwires"].asInt64();
            const int64_t nticks = imd["nticks"].asInt64();
            const auto& charge = in->tensor();
            traces.push_back(torch::zeros({nwires, nticks}, charge.options().dtype(dtype)));
            cap_w = std::max(cap_w, Sim::smooth_size(nwires + kern.size(1) - 1));
            cap_t = std::max(cap_t, Sim::smooth_size(nticks + kern.size(2) - 1));
            if (charge.numel() == 0) continue;
            const int64_t w0 = imd["wire0"].asInt64(), t0 = imd["tick0"].asInt64();
            if (! any) {
                w_lo = w0; t_lo = t0;
                w_hi = w0 + charge.size(1); t_hi = t0 + charge.size(2);
                opts = charge.options();
                any = true;
            }
            w_lo = std::min(w_lo, w0);
            t_lo = std::min(t_lo, t0);
            w_hi = std::max(w_hi, w0 + charge.size(1));
            t_hi = std::max(t_hi, t0 + charge.size(2));
        }
        if (! any) return traces;

        // Stack the grids, each placed in the common box: (B, G, W, T).
        const int64_t B = batch.size();
        torch::Tensor laces;
        if (B == 1) {
            laces = batch[0].second->tensor().unsqueeze(0);
        }
        else {
            laces = torch::zeros({B, kern.size(0), w_hi - w_lo, t_hi - t_lo}, opts);
            for (int64_t b = 0; b < B; ++b) {
                const auto& in = batch[b].second;
                const auto& charge = in->tensor();
                if (charge.numel() == 0) continue;
                const int64_t w = in->metadata()["wire0"].asInt64() - w_lo;
                const int64_t t = in->metadata()["tick0"].asInt64() - t_lo;
                laces[b].index({Slice(), Slice(w, w + charge.size(1)), Slice(t, t + charge.size(2))})
                    .copy_(charge);
            }
        }
        auto full = m_cfg.dft_shape == "plane"
            ? (*m_conv)(laces, {std::max(cap_w, laces.size(2) + kern.size(1) - 1),
                                std::max(cap_t, laces.size(3) + kern.size(2) - 1)})
            : m_conv->capped(laces, {cap_w, cap_t});

        // full[b] row r is wire w_lo - npad + r; col c is tick t_lo + c.
        const int64_t w0 = w_lo - m_npad;
        for (int64_t b = 0; b < B; ++b) {
            if (batch[b].second->tensor().numel() == 0) continue;
            auto& tr = traces[b];
            const int64_t nwires = tr.size(0), nticks = tr.size(1);
            const int64_t a = std::max<int64_t>(0, w0);
            const int64_t e = std::min<int64_t>(nwires, w0 + full.size(1));
            const int64_t tb = std::min<int64_t>(nticks, t_lo + full.size(2));
            if (e > a && tb > t_lo) {
                tr.index_put_({Slice(a, e), Slice(t_lo, tb)},
                              full[b].index({Slice(a - w0, e - w0), Slice(0, tb - t_lo)}));
            }
        }
        return traces;
    }

    TensorIndex SimConvolve::transform_tensors(TensorIndex ti) const
    {
        TensorIndex out;
        const auto ins = inputs(ti);
        const size_t nb = std::max(m_cfg.nbatch, 1);
        for (size_t i0 = 0; i0 < ins.size(); i0 += nb) {
            std::vector<Input> batch(ins.begin() + i0, ins.begin() + std::min(ins.size(), i0 + nb));
            auto traces = convolve(batch);

            if (! m_cfg.long_responses.empty()) {
                // Batch the long response too when the shapes agree.
                bool same = true;
                for (const auto& t : traces) same = same && t.sizes() == traces[0].sizes();
                const int64_t nticks = traces[0].size(1);
                const auto dev = traces[0].device();
                if (m_long_nticks != nticks || m_long.device() != dev) {
                    m_long_n = fft_best_length(nticks + m_long_pad);
                    auto lr = SimTools::long_response(m_cfg.long_responses, nticks, m_cfg.tick);
                    m_long = torch::fft::rfft(lr.to(dev).to(traces[0].scalar_type()), m_long_n, -1);
                    m_long_nticks = nticks;
                }
                if (same && traces.size() > 1) {
                    auto all = Sim::convolve_time_spectrum(torch::stack(traces, 0), m_long, m_long_n);
                    for (size_t b = 0; b < traces.size(); ++b) traces[b] = all[b];
                }
                else {
                    for (auto& t : traces) {
                        if (t.size(1) != m_long_nticks) {
                            raise<ValueError>("SimConvolve: members differ in number of ticks");
                        }
                        t = Sim::convolve_time_spectrum(t, m_long, m_long_n);
                    }
                }
            }

            for (size_t b = 0; b < batch.size(); ++b) {
                const auto& [im, in] = batch[b];
                const auto& mem = m_members[im];
                const auto& imd = in->metadata();
                const int64_t nticks = imd["nticks"].asInt64();

                // Sum wire segments into channels.
                auto w2r = mem.wire2row.to(traces[b].device());
                auto chtraces = torch::zeros({mem.chids.size(0), nticks}, traces[b].options());
                chtraces.index_add_(0, w2r, traces[b]);

                Configuration md;
                md["datatype"] = "traces";
                md["tbin"] = 0;
                md["period"] = imd["tick"];
                md["time"] = imd["time"];
                md = SimTools::derive(md, imd, m_cfg.datapath_format, m_cfg.tag);
                out.add(std::make_shared<SimpleTorchTensor>(chtraces, md));

                Configuration cmd;
                cmd["datatype"] = "chids";
                cmd = SimTools::derive(cmd, imd, m_cfg.chids_datapath_format, m_cfg.tag);
                out.add(std::make_shared<SimpleTorchTensor>(to(mem.chids), cmd));
            }
        }
        return out;
    }

    ITorchTensor::vector SimConvolve::consumed(const TensorIndex& ti) const
    {
        ITorchTensor::vector ret;
        for (const auto& in : inputs(ti)) ret.push_back(in.second);
        return ret;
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
