/** @file SimNoise.cxx
    @brief See SimNoise.h.
 */
#include "WireCellSpng/SimNoise.h"
#include "WireCellSpng/SimTools.h"
#include "WireCellSpng/SimpleTorchTensor.h"
#include "WireCellSpng/TdmTools.h"
#include "WireCellSpng/Util.h"
#include "WireCellUtil/NamedFactory.h"

WIRECELL_FACTORY(SPNGSimNoise,
                 WireCell::SPNG::SimNoise,
                 WireCell::SPNG::ITorchTensorSetFilter,
                 WireCell::IConfigurable,
                 WireCell::INamed);

using namespace WireCell::HanaJsonCPP;

namespace WireCell::SPNG {

    SimNoise::SimNoise() : TorchFunctionNode("SimNoise")
    {
        register_input("traces", "");
    }

    WireCell::Configuration SimNoise::default_configuration() const
    {
        auto cfg = TorchFunctionNode::default_configuration();
        update(cfg, to_json(m_cfg));
        return cfg;
    }

    void SimNoise::configure(const WireCell::Configuration& cfg)
    {
        TorchFunctionNode::configure(cfg);
        from_json(m_cfg, cfg);
        m_chanspec.clear();
        m_grpspec.clear();
        if (m_cfg.mode == "incoherent") {
            for (const auto& tn : m_cfg.models) {
                m_chanspec.push_back(Factory::find_tn<IChannelSpectrum>(tn));
            }
        }
        else if (m_cfg.mode == "coherent") {
            for (const auto& tn : m_cfg.models) {
                m_grpspec.push_back(Factory::find_tn<IGroupSpectrum>(tn));
            }
        }
        else {
            raise<ValueError>("SimNoise: unknown mode \"%s\"", m_cfg.mode);
        }
        if (m_cfg.models.empty()) {
            raise<ValueError>("SimNoise: no models");
        }
        m_cache.clear();
        m_src.reset();
    }

    const SimNoise::Cached& SimNoise::spectra(const std::vector<int>& chids) const
    {
        auto it = m_cache.find(chids);
        if (it != m_cache.end()) {
            return it->second;
        }
        const int64_t R = chids.size();
        auto opts = torch::TensorOptions().dtype(torch::kFloat32);

        // A model's spectra define the waveform size (as in gen, which
        // generates at the spectrum size and truncates/pads to the trace).
        // Spectra of differing size within one model are zero padded.
        auto make_sigma = [&](const std::vector<const std::vector<float>*>& specs) {
            int64_t N = 0;
            for (const auto* sp : specs) N = std::max<int64_t>(N, sp->size());
            if (N != m_cfg.nsamples) {
                log->debug("model spectra have {} samples, configured nsamples is {}",
                           N, m_cfg.nsamples);
            }
            const int64_t G = specs.size();
            std::vector<float> buf(std::max<int64_t>(G, 1) * std::max<int64_t>(N, 1), 0.0f);
            for (int64_t g = 0; g < G; ++g) {
                std::copy(specs[g]->begin(), specs[g]->end(), buf.begin() + g * N);
            }
            auto mean = torch::from_blob(buf.data(), {G, N}, opts).clone();
            return to(Sim::mode_from_mean(mean));
        };

        Cached c;
        for (const auto& m : m_chanspec) {
            std::vector<const std::vector<float>*> specs;
            for (int64_t r = 0; r < R; ++r) {
                specs.push_back(&m->channel_spectrum(chids[r]));
            }
            c.sigma.push_back(make_sigma(specs));
        }
        for (const auto& m : m_grpspec) {
            std::map<int, int64_t> grow;
            std::vector<int64_t> rowgroup(R, -1);
            std::vector<const std::vector<float>*> specs;
            for (int64_t r = 0; r < R; ++r) {
                const int g = m->groupid(chids[r]);
                const auto& sp = m->group_spectrum(g);
                if (sp.empty()) continue;
                auto [git, isnew] = grow.emplace(g, (int64_t)specs.size());
                if (isnew) specs.push_back(&sp);
                rowgroup[r] = git->second;
            }
            c.sigma.push_back(make_sigma(specs));
            c.rowgroup.push_back(to(torch::tensor(rowgroup, torch::kInt64)));
        }
        return m_cache.emplace(chids, std::move(c)).first->second;
    }

    TensorIndex SimNoise::transform_tensors(TensorIndex ti) const
    {
        if (!m_src) {
            auto gen = SimTools::make_generator(device(), m_cfg.seed);
            auto opts = torch::TensorOptions().dtype(torch::kFloat32).device(device());
            if (m_cfg.recycle) {
                m_src = std::make_unique<Sim::RecycledNormals>(
                    2 * m_cfg.nsamples, 2 * m_cfg.replacement_percentage, opts, gen);
            }
            else {
                m_src = std::make_unique<Sim::FreshNormals>(opts, gen);
            }
        }
        TensorIndex out;
        auto ins = SimTools::match_plane(
            SimTools::select_inputs(ti, input_datapath("traces"), {"traces"}),
            m_cfg.anode, -1, -1);
        for (const auto& in : ins) {
            auto chten = SimTools::find_chids(ti, in);
            if (!chten) {
                raise<ValueError>("SimNoise: no chids for traces %s",
                                  in->metadata()["datapath"].asString());
            }
            auto chv = to_vector<int>(chten->tensor());
            const auto& c = spectra(chv);
            auto traces = in->tensor();
            const int64_t T = traces.size(1);
            auto noise = torch::zeros_like(traces);
            for (size_t im = 0; im < c.sigma.size(); ++im) {
                torch::Tensor w;
                if (m_cfg.mode == "incoherent") {
                    w = Sim::noise_waveforms(c.sigma[im], *m_src);
                }
                else {
                    w = Sim::coherent_noise(c.sigma[im], c.rowgroup[im], *m_src);
                }
                const int64_t n = std::min<int64_t>(T, w.size(1));
                noise.narrow(1, 0, n).add_(w.narrow(1, 0, n).to(traces.dtype()));
            }
            Configuration md;
            md = SimTools::derive(md, in->metadata(), m_cfg.datapath_format, m_cfg.tag);
            out.add(std::make_shared<SimpleTorchTensor>(traces + noise, md));
        }
        return out;
    }
}
