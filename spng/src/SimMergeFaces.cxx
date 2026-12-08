/** @file SimMergeFaces.cxx
    @brief See SimMergeFaces.h.
 */
#include "WireCellSpng/SimMergeFaces.h"
#include "WireCellSpng/SimTools.h"
#include "WireCellSpng/SimpleTorchTensor.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/Exceptions.h"

#include <map>
#include <set>

WIRECELL_FACTORY(SPNGSimMergeFaces,
                 WireCell::SPNG::SimMergeFaces,
                 WireCell::SPNG::ITorchTensorSetFilter,
                 WireCell::IConfigurable,
                 WireCell::INamed);

using namespace WireCell::HanaJsonCPP;

namespace WireCell::SPNG {

    SimMergeFaces::SimMergeFaces() : TorchFunctionNode("SimMergeFaces")
    {
    }

    WireCell::Configuration SimMergeFaces::default_configuration() const
    {
        auto cfg = TorchFunctionNode::default_configuration();
        update(cfg, to_json(m_cfg));
        return cfg;
    }

    void SimMergeFaces::configure(const WireCell::Configuration& cfg)
    {
        TorchFunctionNode::configure(cfg);
        from_json(m_cfg, cfg);
    }

    ITorchTensor::vector SimMergeFaces::consumed(const TensorIndex& ti) const
    {
        ITorchTensor::vector ret;
        for (const auto& ten : ti.tensors()) {
            const auto& md = ten->metadata();
            if (md["datatype"].asString() != "traces") continue;
            if (md["tag"].asString() != m_cfg.tag) continue;
            if (!md.isMember("face") || md["face"].asInt() < 0) continue;
            ret.push_back(ten);
        }
        return ret;
    }

    TensorIndex SimMergeFaces::transform_tensors(TensorIndex ti) const
    {
        // Group per-face traces by (anode, plane), faces in input order.
        std::map<std::pair<int, int>, ITorchTensor::vector> groups;
        for (const auto& ten : consumed(ti)) {
            const auto& md = ten->metadata();
            groups[{md["anode"].asInt(), md["plane"].asInt()}].push_back(ten);
        }
        TensorIndex out;
        for (const auto& [key, tens] : groups) {
            // Union of channels in order of first appearance.
            std::map<int64_t, int64_t> row;
            std::vector<int> uniq;
            std::vector<torch::Tensor> rows;
            for (const auto& ten : tens) {
                auto ch = SimTools::find_chids(ti, ten);
                if (!ch) {
                    raise<ValueError>("SimMergeFaces: no chids for %s",
                                      ten->metadata()["datapath"].asString());
                }
                auto chv = ch->tensor().to(torch::kCPU).to(torch::kInt64).contiguous();
                std::vector<int64_t> r(chv.size(0));
                for (int64_t i = 0; i < chv.size(0); ++i) {
                    const int64_t c = chv.data_ptr<int64_t>()[i];
                    auto it = row.find(c);
                    if (it == row.end()) {
                        it = row.emplace(c, (int64_t)uniq.size()).first;
                        uniq.push_back(c);
                    }
                    r[i] = it->second;
                }
                rows.push_back(torch::tensor(r, torch::kInt64));
            }
            const auto& t0 = tens[0]->tensor();
            auto merged = torch::zeros({(int64_t)uniq.size(), t0.size(1)}, t0.options());
            for (size_t i = 0; i < tens.size(); ++i) {
                const auto& t = tens[i]->tensor();
                if (t.size(1) != t0.size(1)) {
                    raise<ValueError>("SimMergeFaces: faces differ in number of ticks");
                }
                merged.index_add_(0, rows[i].to(t.device()), t);
            }
            Configuration from = tens[0]->metadata();
            from["face"] = -1;
            Configuration md;
            md["datatype"] = "traces";
            md["tbin"] = from["tbin"];
            md["period"] = from["period"];
            md["time"] = from["time"];
            md = SimTools::derive(md, from, m_cfg.datapath_format, m_cfg.tag);
            md["face"] = -1;
            out.add(std::make_shared<SimpleTorchTensor>(merged, md));
            Configuration cmd;
            cmd["datatype"] = "chids";
            cmd = SimTools::derive(cmd, from, m_cfg.chids_datapath_format, m_cfg.tag);
            cmd["face"] = -1;
            out.add(std::make_shared<SimpleTorchTensor>(
                        torch::tensor(uniq, torch::kInt32).to(t0.device()), cmd));
        }
        return out;
    }

    TensorIndex SimMergeFaces::combine_tensors(TensorIndex input, TensorIndex produced) const
    {
        std::set<ITorchTensor::pointer> drop;
        for (const auto& ten : consumed(input)) {
            drop.insert(ten);
            if (auto ch = SimTools::find_chids(input, ten)) drop.insert(ch);
        }
        ITorchTensor::vector keep;
        for (const auto& ten : input.tensors()) {
            if (!drop.count(ten)) keep.push_back(ten);
        }
        for (const auto& ten : produced.tensors()) keep.push_back(ten);
        return TensorIndex(input.ident(), input.metadata(), keep);
    }
}
