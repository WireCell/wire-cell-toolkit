/** @file Depos.h
    @brief simng core: column layouts of the "depos" and "segments" tensors and
    the compact per-plane geometry.

    This is simng *core* code: it depends only on torch and the standard
    library.  See spng/docs/simng.org.
 */
#ifndef WIRECELL_SPNG_SIM_DEPOS
#define WIRECELL_SPNG_SIM_DEPOS

#include "WireCellSpng/Torch.h"

#include <array>
#include <cstdint>

namespace WireCell::SPNG::Sim {

    /// @brief Columns of a point "depos" tensor of shape (N, kDepoCols).
    namespace DepoCol {
        constexpr int64_t q = 0;  ///< charge (electrons, WCT sign convention)
        constexpr int64_t t = 1;  ///< time
        constexpr int64_t x = 2;  ///< position x (nominal drift axis)
        constexpr int64_t y = 3;  ///< position y
        constexpr int64_t z = 4;  ///< position z
        constexpr int64_t L = 5;  ///< longitudinal sigma (length)
        constexpr int64_t T = 6;  ///< transverse sigma (length)
        constexpr int64_t ncols = 7; ///< number of columns
    }

    /// @brief Columns of a "segments" tensor of shape (N, SegCol::ncols).
    ///
    /// A segment is a uniformly charged line between two endpoints, each with
    /// its own time.
    namespace SegCol {
        constexpr int64_t q = 0;   ///< charge
        constexpr int64_t t0 = 1;  ///< time of endpoint 0
        constexpr int64_t x0 = 2;  ///< endpoint 0 x (y0 = 3, z0 = 4)
        constexpr int64_t t1 = 5;  ///< time of endpoint 1
        constexpr int64_t x1 = 6;  ///< endpoint 1 x (y1 = 7, z1 = 8)
        constexpr int64_t L = 9;   ///< longitudinal sigma (length)
        constexpr int64_t T = 10;  ///< transverse sigma (length)
        constexpr int64_t ncols = 11; ///< number of columns
    }

    /** @brief Compact description of one wire plane, made at the boundary.

        The pitch coordinate of a point r is p = pitch_dir . (r - origin).
        Wire w's region is [pmin + w*pitch, pmin + (w+1)*pitch).  Each region
        is split into nimp impact bins of size pitch/nimp.
    */
    struct PlaneGeom {
        std::array<double,3> pitch_dir{0,0,1}; ///< unit pitch direction
        std::array<double,3> origin{0,0,0};    ///< pitch origin
        double pmin{0};                        ///< low edge of wire 0 region
        double pitch{1};                       ///< wire region size
        int64_t nwires{0};                     ///< number of wires
        int64_t nimp{10};                      ///< impact bins per wire

        /// Size of one impact bin.
        double impact() const { return pitch / nimp; }
    };

    /** @brief Uniform binning of an axis: bin i is [min + i*size, min + (i+1)*size). */
    struct Binning1D {
        double min{0};   ///< low edge of bin 0
        double size{1};  ///< bin size
        int64_t nbins{0};///< number of bins
        double max() const { return min + size*nbins; }
    };

    /** @brief Return the pitch coordinates (N,) of positions (N,3). */
    torch::Tensor pitch_coordinate(const torch::Tensor& pos, const PlaneGeom& geom);

}

#endif
