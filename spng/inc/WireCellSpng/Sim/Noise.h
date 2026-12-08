/** @file Noise.h
    @brief simng core: sampled-spectrum noise generation.

    Implements the WCT noise model (gen/docs/noise.org) on batches of rows:
    each frequency bin k of a row is drawn as sigma_k * (n_a + i n_b) with
    n ~ N(0,1), the DC (and Nyquist, for even sizes) bins are made real by
    taking the modulus, and the Hermitian spectrum is inverse transformed.
    The sigma is the Rayleigh *mode*, sigma = sqrt(2/pi) * mean amplitude; see
    mode_from_mean().  The construction (including which normal feeds which
    bin) is that of Aux::NoiseTools::GeneratorN.

    Normal variates come from a NormalSource: FreshNormals draws every value
    anew; RecycledNormals is a tensor form of Aux::RandTools::Recycling.

    This is simng core code: torch and the standard library only.
 */
#ifndef WIRECELL_SPNG_SIM_NOISE
#define WIRECELL_SPNG_SIM_NOISE

#include "WireCellSpng/Torch.h"

#include <optional>
#include <cstdint>

namespace WireCell::SPNG::Sim {

    /// @brief A source of standard normal variates in (rows, n) blocks.
    class NormalSource {
    public:
        virtual ~NormalSource() = default;
        /// Return a (rows, n) tensor of N(0,1) variates.
        virtual torch::Tensor draw(int64_t rows, int64_t n) = 0;
    };

    /// @brief Fully fresh normals: torch::randn with an optional generator.
    class FreshNormals : public NormalSource {
    public:
        FreshNormals(torch::TensorOptions opts = torch::TensorOptions(),
                     std::optional<torch::Generator> gen = std::nullopt);
        torch::Tensor draw(int64_t rows, int64_t n) override;
    private:
        torch::TensorOptions m_opts;
        std::optional<torch::Generator> m_gen;
    };

    /** @brief Recycled normals, a tensor form of Aux::RandTools::Recycling.

        A ring of `capacity` normals is kept.  Each drawn row reads n
        consecutive ring values (cyclically) from an independent uniformly
        random start.  Within a row the first value and every `stride`-th
        one after it are replaced by fresh normals, and those fresh values
        are written back into the ring, so the ring is slowly refreshed.
        stride is the integer nearest 1/replacement_fraction that is coprime
        with capacity (as in gen).  This trades a small correlation between
        rows for far fewer random draws.
    */
    class RecycledNormals : public NormalSource {
    public:
        RecycledNormals(int64_t capacity, double replacement_fraction = 0.04,
                        torch::TensorOptions opts = torch::TensorOptions(),
                        std::optional<torch::Generator> gen = std::nullopt);
        torch::Tensor draw(int64_t rows, int64_t n) override;
        /// The ring size.
        int64_t capacity() const { return m_ring.size(0); }
        /// The freshening stride.
        int64_t stride() const { return m_stride; }
        /// Access to the ring (for testing).
        const torch::Tensor& ring() const { return m_ring; }
    private:
        torch::Tensor m_ring;
        int64_t m_stride{1};
        std::optional<torch::Generator> m_gen;
    };

    /// @brief The integer nearest target that is coprime with number.
    int64_t nearest_coprime(int64_t number, int64_t target);

    /// @brief Convert a mean amplitude spectrum to the Rayleigh mode: sqrt(2/pi)*mean.
    torch::Tensor mode_from_mean(const torch::Tensor& mean);

    /** @brief Generate noise waveforms.

        @param sigma (R, N) Rayleigh-mode spectral amplitude per row over the
               full N-bin spectrum (only bins [0, N/2] are used).
        @param src the normal source.
        @return (R, N) real waveforms.
    */
    torch::Tensor noise_waveforms(const torch::Tensor& sigma, NormalSource& src);

    /** @brief Generate coherent noise: one waveform per group, shared by its rows.

        @param group_sigma (G, N) Rayleigh-mode spectra per group.
        @param row_group (R,) int64 group of each output row, or -1 for none.
        @param src the normal source.
        @return (R, N) waveforms; rows with no group are zero.
    */
    torch::Tensor coherent_noise(const torch::Tensor& group_sigma,
                                 const torch::Tensor& row_group,
                                 NormalSource& src);

}

#endif
