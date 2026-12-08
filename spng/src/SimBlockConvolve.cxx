/** @file SimBlockConvolve.cxx
    @brief See SimBlockConvolve.h.
 */
#include "WireCellSpng/SimBlockConvolve.h"
#include "WireCellSpng/SimTools.h"
#include "WireCellSpng/Sim/Convolve.h"
#include "WireCellSpng/Sim/Response.h"
#include "WireCellSpng/TdmTools.h"
#include "WireCellSpng/Util.h"
#include "WireCellUtil/NamedFactory.h"

WIRECELL_FACTORY(SPNGSimBlockConvolve,
                 WireCell::SPNG::SimBlockConvolve,
                 WireCell::SPNG::ITorchTensorSetFilter,
                 WireCell::IConfigurable,
                 WireCell::INamed);

using namespace WireCell::HanaJsonCPP;

namespace WireCell::SPNG {

    SimBlockConvolve::SimBlockConvolve() : TorchFunctionNode("SimBlockConvolve")
    {
        register_input("block", "");
    }

    WireCell::Configuration SimBlockConvolve::default_configuration() const
    {
        auto cfg = TorchFunctionNode::default_configuration();
        update(cfg, to_json(m_cfg));
        return cfg;
    }

    void SimBlockConvolve::configure(const WireCell::Configuration& cfg)
    {
        TorchFunctionNode::configure(cfg);
        from_json(m_cfg, cfg);
        if (m_cfg.geometry == "plane") {
            auto it = SimTools::impact_table(m_cfg.field_response, m_cfg.plane,
                                             m_cfg.short_responses,
                                             m_cfg.overall_short_padding, m_cfg.tick);
            m_kernel = Sim::bin_kernel(Sim::gen_dense_kernel(it));
            m_steps = {m_kernel.size(0)};
        }
        else if (m_cfg.geometry == "pixel") {
            auto raw = SimTools::load_npy(m_cfg.response_file);
            auto il = Sim::ndlarsim(raw, m_cfg.nimp);
            m_steps = {m_cfg.nimp, m_cfg.nimp};
            m_kernel = Sim::laces_from_interlaced(il, m_steps);
        }
        else {
            raise<ValueError>("SimBlockConvolve: unknown geometry \"%s\"", m_cfg.geometry);
        }
        m_conv = std::make_shared<Sim::LacedConvolver>(
            m_kernel, SimTools::conv_options(m_cfg.precision, m_cfg.cache_mb, m_cfg.lace_mb));
        log->debug("kernel {} steps {}", to_string(m_kernel.sizes()), m_steps.size());
    }

    TensorIndex SimBlockConvolve::transform_tensors(TensorIndex ti) const
    {
        TensorIndex out;
        auto cands = SimTools::match_plane(
            SimTools::select_inputs(ti, input_datapath("block"), {"block"}),
            m_cfg.anode, m_cfg.face, m_cfg.geometry == "plane" ? m_cfg.plane : -1);
        for (const auto& in : cands) {
            if (in->metadata()["grid"].asString() == "cells") {
                continue;  // already convolved
            }
            const auto& imd = in->metadata();
            for (size_t d = 0; d < m_steps.size(); ++d) {
                if (imd["steps"][(int)d].asInt64() != m_steps[d]) {
                    raise<ValueError>("SimBlockConvolve: block steps do not match kernel lacing");
                }
            }
            auto qb = SimTools::tensors_block(ti, in);
            Sim::Block ib;
            if (qb.empty()) {
                ib = Sim::block_convolve(qb, *m_conv, m_steps);
            }
            else {
                const int64_t bs = m_cfg.batch_size > 0 ? m_cfg.batch_size : qb.nbatches();
                std::vector<Sim::Block> parts;
                for (const auto& part : Sim::split(qb, bs)) {
                    parts.push_back(Sim::block_convolve(part, *m_conv, m_steps));
                }
                ib = parts.size() == 1 ? parts[0] : Sim::concat(parts);
                if (m_cfg.threshold >= 0) {
                    ib = Sim::accumulate(ib, m_cfg.threshold);
                }
            }
            Configuration md;
            md["grid"] = "cells";
            md["datatype"] = "block";
            md = SimTools::derive(md, imd, m_cfg.datapath_format, m_cfg.tag);
            md.removeMember("steps");
            for (auto& t : SimTools::block_tensors(ib, md)) {
                out.add(t);
            }
        }
        return out;
    }

    ITorchTensor::vector SimBlockConvolve::consumed(const TensorIndex& ti) const
    {
        ITorchTensor::vector ret;
        for (const auto& t : SimTools::match_plane(
                 SimTools::select_inputs(ti, input_datapath("block"), {"block"}),
                 m_cfg.anode, m_cfg.face, m_cfg.geometry == "plane" ? m_cfg.plane : -1)) {
            if (t->metadata()["grid"].asString() != "cells") ret.push_back(t);
        }
        return ret;
    }

    TensorIndex SimBlockConvolve::combine_tensors(TensorIndex input, TensorIndex produced) const
    {
        if (m_cfg.keep_input) {
            return TorchFunctionNode::combine_tensors(std::move(input), std::move(produced));
        }
        auto kept = SimTools::without(input, consumed(input));
        return TorchFunctionNode::combine_tensors(std::move(kept), std::move(produced));
    }
}
