/** @file DepoSetToTdm.cxx
    @brief See DepoSetToTdm.h.
 */
#include "WireCellSpng/DepoSetToTdm.h"
#include "WireCellSpng/SimTools.h"
#include "WireCellSpng/SimpleTorchTensor.h"
#include "WireCellSpng/SimpleTorchTensorSet.h"
#include "WireCellSpng/HanaConfigurable.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/Fmt.h"

WIRECELL_FACTORY(SPNGDepoSetToTdm,
                 WireCell::SPNG::DepoSetToTdm,
                 WireCell::SPNG::IDepoSetToTorchSet,
                 WireCell::IConfigurable,
                 WireCell::INamed);

using namespace WireCell::HanaJsonCPP;

namespace WireCell::SPNG {

    DepoSetToTdm::DepoSetToTdm() : Logger("DepoSetToTdm", "spng") {}

    WireCell::Configuration DepoSetToTdm::default_configuration() const
    {
        auto cfg = WireCell::default_configuration_bases<DepoSetToTdm, ContextBase, Logger>(this);
        update(cfg, to_json(m_cfg));
        return cfg;
    }

    void DepoSetToTdm::configure(const WireCell::Configuration& cfg)
    {
        WireCell::configure_bases<DepoSetToTdm, ContextBase, Logger>(this, cfg);
        from_json(m_cfg, cfg);
        if (m_cfg.dtype != "float64" && m_cfg.dtype != "float32") {
            raise<ValueError>("unsupported dtype \"%s\"", m_cfg.dtype);
        }
    }

    bool DepoSetToTdm::operator()(const input_pointer& in, output_pointer& out)
    {
        out = nullptr;
        if (!in) {
            logit("EOS");
            next_count();
            return true;
        }
        auto ten = SimTools::depos_tensor(*in->depos());
        if (m_cfg.dtype == "float32") {
            ten = ten.to(torch::kFloat32);
        }
        ten = to(ten);
        Configuration md;
        md["datatype"] = "depos";
        md["ident"] = in->ident();
        md["datapath"] = Fmt::format(m_cfg.datapath, md);
        ITorchTensor::vector tens{std::make_shared<SimpleTorchTensor>(ten, md)};
        Configuration smd;
        out = std::make_shared<SimpleTorchTensorSet>(in->ident(), smd,
                                                     std::make_shared<ITorchTensor::vector>(tens));
        logit(out, "output");
        next_count();
        return true;
    }
}
