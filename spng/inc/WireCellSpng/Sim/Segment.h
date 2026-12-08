/** @file Segment.h
    @brief simng core: line-segment ionization rasterized by Gauss-Legendre quadrature.

    Port of tred raster/steps.py (qline_diff3D, qpoint_diff3D, too_short,
    create_wu_block, eval_qeff, compute_qeff) generalized to D = 2 or 3
    dimensions, so the same code serves the 2D wire (pitch, time) and the 3D
    pixel (x, y, time) cases.

    The charge density of a uniformly charged segment X0->X1 smeared by a
    diagonal Gaussian is, with d = X1 - X0, u = x - X0 and per-axis sigma s_i,
      a = sum d_i^2/s_i^2,  b = sum d_i u_i/s_i^2,  c = sum u_i^2/s_i^2,
      rho(x) = Q / ((2 pi)^(D/2) prod s_i) * exp(-(c - b^2/a)/2)
               * sqrt(pi/(2a)) * [erf((a - b)/sqrt(2a)) + erf(b/sqrt(2a))].
    For D = 3 this equals tred's qline_diff3D.  Segments shorter than
    threshold*sigma on every axis use the point Gaussian at their midpoint.

    The density is evaluated at Gauss-Legendre nodes inside each grid bin,
    weighted, and shared between the bin and its neighbors by linear
    interpolation (tred's "wu block"), giving the effective charge per bin.

    Bin convention as in Raster.h: bin i covers [origin + i*spacing,
    origin + (i+1)*spacing).

    This is simng core code: torch and the standard library only.
 */
#ifndef WIRECELL_SPNG_SIM_SEGMENT
#define WIRECELL_SPNG_SIM_SEGMENT

#include "WireCellSpng/Sim/Block.h"

#include <vector>

namespace WireCell::SPNG::Sim {

    /** @brief Charge density of Gaussian-smeared line segments.

        @param Q (N,) charge.
        @param X0 (N, D), X1 (N, D) endpoints.
        @param sigma (N, D) Gaussian sigmas (must be positive).
        @param x tensor of shape (N, ..., D): evaluation points per segment.
        @param threshold point-like threshold in units of sigma.
        @return (N, ...) density.
    */
    torch::Tensor qline_density(const torch::Tensor& Q, const torch::Tensor& X0,
                                const torch::Tensor& X1, const torch::Tensor& sigma,
                                const torch::Tensor& x, double threshold = 0.1);

    /** @brief Gauss-Legendre roots and weights on [-1, 1] for n = 1..6. */
    std::pair<std::vector<double>, std::vector<double>> gauss_legendre(int n);

    /** @brief Rasterize segments to a Block of effective bin charge.

        @param Q (N,) charge.
        @param X0, X1 (N, D) endpoints (physical units of the grid axes).
        @param sigma (N, D) sigmas (zero is clamped to 1e-3 of the spacing).
        @param origin, spacing D-vectors of the grid.
        @param nsigma D-vector box half margin beyond the endpoints, in sigma.
        @param npoints D-vector of Gauss-Legendre points per bin (1..6).
        @param threshold point-like threshold in units of sigma.
        @param normalize rescale each box to sum to its charge.
        @return Block of N boxes of a common shape.
    */
    Block raster_segments(const torch::Tensor& Q, const torch::Tensor& X0,
                          const torch::Tensor& X1, const torch::Tensor& sigma,
                          const std::vector<double>& origin,
                          const std::vector<double>& spacing,
                          const std::vector<double>& nsigma,
                          const std::vector<int>& npoints,
                          double threshold = 0.1,
                          bool normalize = false);

}

#endif
