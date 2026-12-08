/** @file Response.h
    @brief simng core: detector response tensors.

    The 2D (wire) response is built from plain field-response data (path
    currents and their pitch positions) and electronics response samples,
    reproducing Gen::PlaneImpactResponse exactly so the dense convolution can
    match Gen::DepoTransform.  From the resulting "impact table" two kernel
    layouts are derived:

    - the dense gen kernel (G = nimp+1 impact positions, bounding a wire's
      impact bins) used with the gen_raster() charge grid, and

    - the bin kernel (nimp impact bins) used with block-sparse charge.

    A kernel tensor has the layout (G, K_1..K_s, KT): lace index, then the
    relative spatial index k = d + (K-1)/2 for spatial offset d (in wires or
    pixels) of the sensing electrode from the electrode whose region holds the
    charge, then time.

    The 3D (pixel) response follows tred: a quadrant of a pixel response is
    mirrored (quadrant_copy) and re-indexed (ndlarsim) into the tred
    interlaced layout, which laces_from_interlaced() turns into a kernel.

    This is simng core code: torch and the standard library only.
 */
#ifndef WIRECELL_SPNG_SIM_RESPONSE
#define WIRECELL_SPNG_SIM_RESPONSE

#include "WireCellSpng/Torch.h"

#include <vector>
#include <cstdint>

namespace WireCell::SPNG::Sim {

    /** @brief Per-path response waveforms as made by Gen::PlaneImpactResponse.

        @param currents (npaths, nfine) field response path currents
               (current per electron) sampled at fr_period.
        @param fr_period FR sample period (gen rounds it to an integer ns).
        @param tick the readout sample period.
        @param short_responses electronics ("short") response waveforms
               sampled at tick, each zero padded or truncated to n_short and
               combined by cyclic convolution.  May be empty.
        @param n_short gen's fft_best_length(overall_short_padding/tick).
        @param nticks length of the returned waveforms (gen "nticks").
        @return (npaths, nticks) float64 waveforms (voltage per electron if
                an electronics response is given, else charge per electron
                per tick).  Samples at and beyond n_short are zero.
    */
    torch::Tensor gen_path_waveforms(const torch::Tensor& currents,
                                     double fr_period, double tick,
                                     const std::vector<torch::Tensor>& short_responses,
                                     int64_t n_short, int64_t nticks);

    /// @brief Waveforms organized by (region, impact) as gen's PIR does.
    struct ImpactTable {
        /// (R, I, nt): waveform for a charge whose relative pitch from the
        /// sensing wire falls in region r and impact position i.  Missing
        /// entries (short edge regions) are zero.
        torch::Tensor table;
        std::vector<int64_t> region_size; ///< valid impacts per region
        double pitch{0};   ///< wire pitch (from the paths)
        double impact{0};  ///< impact spacing (from the paths)
        int64_t center{0}; ///< region index of the sensing wire itself
        int64_t nimp_per_wire{0}; ///< size of region 0 (gen nimp_per_wire())
    };

    /** @brief Arrange path waveforms as gen's PlaneImpactResponse::m_bywire.

        @param waveforms (npaths, nt) from gen_path_waveforms().
        @param pitchpos path pitch positions, same order as the waveforms.
        @param plane_pitch the FR plane's "pitch" attribute.
        @param n_per paths per wire region (gen hard-codes 6).
    */
    ImpactTable gen_impact_table(const torch::Tensor& waveforms,
                                 const std::vector<double>& pitchpos,
                                 double plane_pitch, int64_t n_per = 6);

    /** @brief Response waveform gen's PIR::closest(relpitch) would return. */
    torch::Tensor impact_closest(const ImpactTable& it, double relpitch);

    /** @brief The dense kernel used by Gen::ImpactTransform.

        Returns (G, 2*npad+1, nt) where G = round(pitch/impact)+1 and
        kernel[g, d+npad] is PIR::closest(-pitch/2 + g*impact - d*pitch).
        If npad < 0, gen's round((R-1)/2) is used.
    */
    torch::Tensor gen_dense_kernel(const ImpactTable& it, int64_t npad = -1);

    /** @brief Kernel for charge binned in impact bins (block-sparse 2D).

        Given the dense kernel over G = n+1 impact positions, return (n, K, nt)
        whose bin r is the mean of positions r and r+1 (the response to a
        charge uniformly split between the two bounding positions).
    */
    torch::Tensor bin_kernel(const torch::Tensor& dense_kernel);

    /** @brief Mirror a positive-quadrant 3D response to the full plane.

        tred response.quadrant_copy (even case): raw is (h0, h1, nt) with the
        time axis last; the result is (2*h0, 2*h1, nt).
    */
    torch::Tensor quadrant_copy(const torch::Tensor& raw);

    /** @brief tred response.ndlarsim: ND-LAr pixel quadrant to interlaced layout.

        @param raw (h, h, nt) quadrant aligned to the pixel center.
        @param nimp impact positions per pixel per axis.
        @return (npx*nimp, npx*nimp, nt) tred interlaced response.
    */
    torch::Tensor ndlarsim(const torch::Tensor& raw, int64_t nimp = 10);

    /** @brief Turn a tred interlaced response into a kernel.

        @param interlaced (P_1..P_s, nt) with P_d = K_d * steps[d]; fine index
               k*steps + r is spatial offset index k for lace r.
        @param steps lace steps per spatial dimension.
        @return (prod(steps), K_1..K_s, nt) kernel, lace index row-major over
                the steps.
    */
    torch::Tensor laces_from_interlaced(const torch::Tensor& interlaced,
                                        const std::vector<int64_t>& steps);

}

#endif
