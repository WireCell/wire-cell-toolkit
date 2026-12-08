/** @file Convolve.h
    @brief simng core: laced (impact-interlaced) charge x response convolution.

    One engine serves both strategies.  The charge is split into G "laces"
    (impact groups for the dense gen layout, impact bins for block-sparse,
    2D impact cells for pixels), each convolved with its own kernel and the
    results summed.  All laces are transformed in one batched DFT and summed
    in Fourier space, so a single inverse DFT is done per output.

    This replaces gen's ImpactTransform loop over impact positions and is the
    tensor form of tred convo.interlaced (without its mirror-pair trick).

    This is simng core code: torch and the standard library only.
 */
#ifndef WIRECELL_SPNG_SIM_CONVOLVE
#define WIRECELL_SPNG_SIM_CONVOLVE

#include "WireCellSpng/Sim/Block.h"

#include <memory>

namespace WireCell::SPNG::Sim {

    /** @brief Smallest "ladder" size >= n (sizes up to 16 are returned as is).

        With fine=true the ladder is 2^k times one of 16, 18, 20, 24, 28, 30
        (6 per octave, at most 25% padding), else powers of two.  Ladder sizes
        are FFT friendly (7-smooth) and few, so DFT plans are reused across
        events whose data sizes vary: creating a cuFFT plan for a new shape
        costs ~0.1 s, far more than executing it for a typical plane.
    */
    int64_t ladder_size(int64_t n, bool fine = true);

    /** @brief Smallest of {2^a, 3 * 2^a} >= n (sizes up to 16 as is).

        The DFT size ladder: at most 1.5x padding per dimension and two
        sizes per octave, so DFT plans and cached kernel spectra are reused
        across events.
    */
    int64_t snap_size(int64_t n);

    /// Smallest 2^a 3^b 5^c 7^d >= n (an FFT-friendly size with little padding).
    int64_t smooth_size(int64_t n);

    /** @brief Laced convolution with cached kernel spectra.

        Holds one lace kernel (G, K_1..K_s, KT) and computes the sum over
        laces of linear convolutions (see laced_convolve()).  Compared with
        the free function it

        - computes in a chosen precision (float32 by default: gen's own
          DepoTransform convolves in complex<float>),
        - caches the kernel spectra per DFT shape and device (LRU, bounded
          by cache_bytes; an entry larger than half of it is not cached),
        - transforms as many laces per batched DFT as fit in lace_bytes
          (memory stays bounded; one lace at a time at worst).

        Not copyable; operator() is safe to call from several threads.
    */
    class LacedConvolver {
    public:
        struct Options {
            torch::ScalarType dtype{torch::kFloat32}; ///< kFloat32 or kFloat64
            int64_t cache_bytes{1536LL << 20};        ///< kernel spectra cache
            int64_t lace_bytes{1024LL << 20};         ///< signal spectra per batched DFT
        };
        LacedConvolver(const torch::Tensor& kernel, Options opt);
        explicit LacedConvolver(const torch::Tensor& kernel) : LacedConvolver(kernel, Options{}) {}
        LacedConvolver(const LacedConvolver&) = delete;
        LacedConvolver& operator=(const LacedConvolver&) = delete;

        /// As laced_convolve(laces, kernel, dft_shape); the result has the
        /// compute dtype.  An empty dft_shape means snap_size(S+K-1).
        torch::Tensor operator()(const torch::Tensor& laces,
                                 const std::vector<int64_t>& dft_shape = {}) const;

        /// As operator() with each DFT size min(snap_size(S+K-1), cap[d]),
        /// cap[d] >= S+K-1.  With caps set to smooth_size() of the largest
        /// possible input (eg the whole plane), large inputs share one fixed,
        /// little-padded shape (one DFT plan, one cached kernel spectrum).
        torch::Tensor capped(const torch::Tensor& laces, const std::vector<int64_t>& cap) const;

        const torch::Tensor& kernel() const { return m_kernel; }
        const Options& options() const { return m_opt; }
        /// Number of cached spectra entries (for tests).
        size_t ncached() const;

    private:
        torch::Tensor m_kernel;   // compute dtype, CPU or any device
        Options m_opt;
        struct Cache;
        std::shared_ptr<Cache> m_cache;
        torch::Tensor spectra(const std::vector<int64_t>& shape, const torch::Device& dev) const;
    };

    /** @brief Sum over laces of linear convolutions.

        @param laces (B, G, S_1..S_s, T) charge per batch, lace, space, time.
        @param kernel (G, K_1..K_s, KT) response per lace.
        @param dft_shape optional DFT sizes for the s+1 convolved dimensions;
               each must be at least S+K-1.  Empty means the power of two
               ladder_size(S+K-1, false), bounding the number of distinct
               shapes (DFT plans) to a few per dimension.  The batch is
               zero-padded to ladder_size(B) for the transforms so that
               plans are reused; the result has B rows.
        @return (B, S_1+K_1-1, ..., T+KT-1) the full linear convolution
                summed over laces.  Output spatial index o corresponds to
                input index o - (K-1)/2 for a centered kernel.
    */
    torch::Tensor laced_convolve(const torch::Tensor& laces,
                                 const torch::Tensor& kernel,
                                 const std::vector<int64_t>& dft_shape = {});

    /** @brief Convolve a fine-grid block with a lace kernel.

        @param signal Block of D dims; the first D-1 are fine spatial grids
               (lace steps per super-grid cell), the last is time.  Box
               locations and shapes along spatial dims must be multiples of
               steps (use chunksum() with such a chunk shape).
        @param kernel (prod(steps), K_1..K_{D-1}, KT); K must be odd.
        @param steps lace steps per spatial dimension.
        @return Block on the super grid (wires/pixels) x time.  Spatial
                locations are signal.location/steps - (K-1)/2; time location
                is unchanged.  Box shape is (S/steps + K - 1, ..., T + KT - 1).
    */
    Block block_convolve(const Block& signal, const torch::Tensor& kernel,
                         const std::vector<int64_t>& steps);

    /// block_convolve() with a LacedConvolver (cached spectra, its precision).
    Block block_convolve(const Block& signal, const LacedConvolver& conv,
                         const std::vector<int64_t>& steps);

    /** @brief Reorganize fine-grid boxes into laces.

        (B, S_1*n_1, ..., S_s*n_s, T) -> (B, prod(n), S_1..S_s, T), with lace
        index row-major over the steps and fine index p = S*n + r.
    */
    torch::Tensor deinterlace(const torch::Tensor& fine, const std::vector<int64_t>& steps);

    /** @brief Linear 1D convolution along the last dimension, truncated.

        Each row of x (..., T) is convolved with kernel (KT,) or (..., KT)
        and the first T samples are returned.  Used for "long" responses
        (eg RC) applied per channel.  If n > 0 the DFT size is n (cyclic if
        n < T+KT-1, as gen's ImpactTransform does with fft_best_length()).
    */
    torch::Tensor convolve_time(const torch::Tensor& x, const torch::Tensor& kernel,
                                int64_t n = -1);

    /// convolve_time() with the kernel given as its rfft of size n (so it can
    /// be cached); x is transformed in the spectrum's precision.
    torch::Tensor convolve_time_spectrum(const torch::Tensor& x, const torch::Tensor& kspec,
                                         int64_t n);

}

#endif
