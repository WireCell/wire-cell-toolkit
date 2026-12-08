/** @file Raster.h
    @brief simng core: rasterize Gaussian point depos onto grids.

    Two flavors are provided:

    - raster_depos() :: tred's raster.depos.binned generalized to D=1,2,3.
      Each depo becomes one box of a Block (common box shape) holding the
      Gaussian integrated over each grid bin (outer product of 1D erf
      differences).

    - gen_raster() :: reproduces Gen::BinnedDiffusion_transform +
      Gen::GaussianDiffusion (the "linear" impact charge split) for one wire
      plane, vectorized over depos, producing the dense (impact group, wire,
      tick) charge grid consumed by the dense response convolution.

    Bin convention: grid index i along an axis covers
    [origin + i*spacing, origin + (i+1)*spacing).

    This is simng core code: torch and the standard library only.
 */
#ifndef WIRECELL_SPNG_SIM_RASTER
#define WIRECELL_SPNG_SIM_RASTER

#include "WireCellSpng/Sim/Block.h"
#include "WireCellSpng/Sim/Depos.h"

#include <optional>

namespace WireCell::SPNG::Sim {

    /** @brief Integrate Gaussian depos over the bins of a D-dimensional grid.

        @param centers (N, D) Gaussian centers (physical units).
        @param sigmas (N, D) Gaussian sigmas (may be zero: point source).
        @param charges (N,) total charge of each depo.
        @param origin D-vector, physical coordinate of grid index 0's low edge.
        @param spacing D-vector of grid spacing.
        @param nsigma D-vector, half width of each box in units of sigma.
        @param normalize If true, rescale each box to sum to its charge
               (compensates the truncated tails, as gen does).
        @return Block of N boxes of a common shape (2*h_d + 1 per dimension
                where h_d is the maximum over depos of ceil(nsigma*sigma/spacing)).

        The boxes are centered on the bin holding each center.  A zero sigma
        puts all charge in that bin.
    */
    Block raster_depos(const torch::Tensor& centers,
                       const torch::Tensor& sigmas,
                       const torch::Tensor& charges,
                       const std::vector<double>& origin,
                       const std::vector<double>& spacing,
                       const std::vector<double>& nsigma,
                       bool normalize = false);

    /// @brief Result of gen_raster(): a dense charge grid and its location.
    struct ChargeGrid {
        /// (G, W, T) charge per impact group, wire and tick.  G = nimp + 1:
        /// group g is the impact position -pitch/2 + g*impact relative to the
        /// wire center.
        torch::Tensor charge;
        int64_t wire0{0};   ///< plane wire index of charge[:, 0, :]
        int64_t tick0{0};   ///< tick index of charge[:, :, 0]
        int64_t ndepos{0};  ///< number of depos that contributed
    };

    /** @brief Bin depos onto the gen dense (impact group, wire, tick) grid.

        @param pitch (N,) depo pitch coordinate (see pitch_coordinate()).
        @param sigma_pitch (N,) transverse sigma (length).
        @param time (N,) depo time.
        @param sigma_time (N,) longitudinal sigma in time units.
        @param charge (N,) depo charge.
        @param geom the plane geometry (impact binning).
        @param tbins the readout tick binning.
        @param nsigma Gaussian truncation in units of sigma.
        @param linear If true, split impact-bin charge between the two
               bounding impact positions by the first-moment preserving
               weight ("linear" strategy, the gen default).  Else split 50/50.
        @param fluctuate If given, apply gen's binomial charge fluctuation
               using this generator.
        @param batch_size Process at most this many depos at once; 0 for no
               limit.  Depos are processed in order of patch size, in chunks
               of at most 2^24 padded cells, so memory is bounded anyway.
        @param grid_dtype dtype of the patch cells and the accumulated grid:
               kFloat32 is gen's own precision ((float) cell, complex<float>
               array); kFloat64 for exact cross-checks.

        Exactly reproduces the binning, truncation, normalization and impact
        weights of Gen::BinnedDiffusion_transform::get_charge_vec().  The grid
        spans only the wires and ticks that receive charge.
    */
    ChargeGrid gen_raster(const torch::Tensor& pitch,
                          const torch::Tensor& sigma_pitch,
                          const torch::Tensor& time,
                          const torch::Tensor& sigma_time,
                          const torch::Tensor& charge,
                          const PlaneGeom& geom,
                          const Binning1D& tbins,
                          double nsigma = 3.0,
                          bool linear = true,
                          std::optional<torch::Generator> fluctuate = std::nullopt,
                          int64_t batch_size = 0,
                          torch::ScalarType grid_dtype = torch::kFloat32);

    /** @brief Bin depos onto a (wire region, tick) grid with no response:
        the "true signal" of Gen::DepoFluxSplat.

        @param pitch (N,) depo pitch coordinate.
        @param sigma_pitch (N,) transverse sigma (length).
        @param time (N,) depo time at the measurement plane.
        @param sigma_time (N,) longitudinal sigma in time units.
        @param charge (N,) depo charge; the output is |charge|.
        @param geom plane geometry; only pmin, pitch and nwires are used
               (one bin per wire region).
        @param tbins the time binning.
        @param nsigma Gaussian truncation in units of sigma.
        @param batch_size depos per batch, 0 for all.
        @return ChargeGrid with charge (1, W, T) spanning the wires and
                ticks that receive charge.

        Each depo is integrated over the wire-region and tick bins within
        nsigma (clipped to the plane and window) and normalized to its
        charge, exactly as the GaussianDiffusion patch DepoFluxSplat uses.
        Unlike DepoFluxSplat, overlapping depos always add (its dense
        accumulator drops a patch lying inside a channel's existing range)
        and a depo outside one plane does not skip the remaining planes.
    */
    ChargeGrid gen_splat(const torch::Tensor& pitch,
                         const torch::Tensor& sigma_pitch,
                         const torch::Tensor& time,
                         const torch::Tensor& sigma_time,
                         const torch::Tensor& charge,
                         const PlaneGeom& geom,
                         const Binning1D& tbins,
                         double nsigma = 3.0,
                         int64_t batch_size = 0);

    /** @brief Integrate Gaussians over bins of one axis.

        Returns (N, nbins) where row n holds the integral of the unit
        Gaussian (center[n], sigma[n]) over bins [edge0[n] + i*step,
        edge0[n] + (i+1)*step), i in [0, nbins).  Zero sigma puts 1 in the bin
        holding the center (if any).
    */
    torch::Tensor bin_integrals(const torch::Tensor& center, const torch::Tensor& sigma,
                                const torch::Tensor& edge0, double step, int64_t nbins);

}

#endif
