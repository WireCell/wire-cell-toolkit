/** @file SimNoise.h
    @brief simng node: add sampled-spectrum noise to "traces" tensors.
 */
#ifndef WIRECELL_SPNG_SIMNOISE
#define WIRECELL_SPNG_SIMNOISE

#include "WireCellSpng/TorchFunctionNode.h"
#include "WireCellSpng/Sim/Noise.h"
#include "WireCellIface/IChannelSpectrum.h"
#include "WireCellIface/IGroupSpectrum.h"
#include "WireCellUtil/HanaJsonCPP.h"

#include <map>
#include <memory>
#include <mutex>

namespace WireCell::SPNG {
    struct SimNoiseConfig {
        /// "incoherent" (models are IChannelSpectrum, eg EmpiricalNoiseModel)
        /// or "coherent" (models are IGroupSpectrum, eg GroupNoiseModel).
        std::string mode{"incoherent"};
        /// Type:names of the spectrum models.  Their noise is summed.
        std::vector<std::string> models{};
        /// Expected spectrum size (as gen's AddNoise "nsamples").  Waveforms
        /// are generated at the size of the model's spectra (which may
        /// differ, eg EmpiricalNoiseModel rounds up to a fast FFT size) and
        /// then truncated or padded to the traces; this sizes the ring of
        /// recycled normals (2*nsamples, as gen).
        int nsamples{9600};
        /// Use recycled normals (gen behavior) or fully fresh ones.
        bool recycle{true};
        /// As gen: the ring is freshened at twice this fraction.
        double replacement_percentage{0.02};
        int seed{-1};          ///< generator seed
        /// Only traces whose metadata "anode" is this ident get noise (and
        /// are replaced); -1: all traces.  With several anodes in one tensor
        /// set, use one SimNoise per anode, each with that anode's models.
        int anode{-1};
        std::string tag{"noisy"};
        std::string datapath_format{""};  ///< "" replaces the input traces
    };
}
BOOST_HANA_ADAPT_STRUCT(WireCell::SPNG::SimNoiseConfig, mode, models, nsamples, recycle,
                        replacement_percentage, seed, anode, tag, datapath_format);

namespace WireCell::SPNG {

    /** Add noise to each "traces" tensor (or input_tensors.traces).

        Rows are associated to channels through the sibling "chids" tensor
        (same datapath with the last element "traces" replaced by "chids",
        else the only "chids" tensor).  Per-row spectra are taken from the
        configured models once per distinct channel list and cached.  As in
        gen, the waveform size is the model's spectrum size.  The
        Rayleigh mode sqrt(2/pi)*mean is used as in gen's AddNoise.  A
        waveform of the spectrum size is generated per row (or per group for
        coherent noise) and truncated or zero-padded to the traces length.
     */
    class SimNoise : public TorchFunctionNode {
    public:
        SimNoise();
        virtual ~SimNoise() = default;
        virtual WireCell::Configuration default_configuration() const;
        virtual void configure(const WireCell::Configuration& cfg);
        virtual TensorIndex transform_tensors(TensorIndex ti) const;
    private:
        SimNoiseConfig m_cfg;
        std::vector<IChannelSpectrum::pointer> m_chanspec;
        std::vector<IGroupSpectrum::pointer> m_grpspec;

        /// Per-channel-list cached spectra: incoherent (R, N) sigma per model,
        /// coherent (G, N) sigma and (R,) group row index per model.
        struct Cached {
            std::vector<torch::Tensor> sigma;
            std::vector<torch::Tensor> rowgroup;
        };
        mutable std::map<std::vector<int>, Cached> m_cache;
        mutable std::unique_ptr<Sim::NormalSource> m_src;
        const Cached& spectra(const std::vector<int>& chids) const;
    };
}

#endif
