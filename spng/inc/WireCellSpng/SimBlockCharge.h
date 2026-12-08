/** @file SimBlockCharge.h
    @brief simng node: rasterize depos or segments to a chunked block-sparse charge.
 */
#ifndef WIRECELL_SPNG_SIMBLOCKCHARGE
#define WIRECELL_SPNG_SIMBLOCKCHARGE

#include "WireCellSpng/TorchFunctionNode.h"
#include "WireCellSpng/Sim/Depos.h"
#include "WireCellIface/IAnodePlane.h"
#include "WireCellUtil/HanaJsonCPP.h"
#include "WireCellUtil/Units.h"

namespace WireCell::SPNG {
    struct SimBlockChargeConfig {
        /// "plane": 2D (pitch, time) of one wire plane.  "pixel": 3D (y, z,
        /// time) of a pixel grid (drift along x).
        std::string geometry{"plane"};
        std::string anode{""};    ///< plane: IAnodePlane type:name
        int face{0};              ///< plane: face ident (or index)
        int plane{0};             ///< plane: plane index
        std::vector<double> pixel_origin{0.0, 0.0}; ///< pixel: (y, z) low edge of pixel 0
        std::vector<double> pixel_pitch{4.434 * units::mm, 4.434 * units::mm}; ///< pixel: pitch
        std::vector<int> npixels{0, 0};  ///< pixel: grid size (for metadata)
        /// Impact bins per wire/pixel.  For "plane", 0 means from the Pimpos.
        int nimp{0};
        double tick{0.5 * units::us};
        double start_time{0.0};
        double readout_time{5.0 * units::ms};
        double drift_speed{1.6 * units::mm / units::us};
        double nsigma{3.0};
        std::vector<int> npoints{2, 2, 2}; ///< Gauss-Legendre points (segments)
        /// Chunk shape in super-grid cells (wires or pixels) and ticks.
        std::vector<int> chunk{2, 256};
        int batch_size{0};       ///< depos per rasterization batch, 0 for all
        /// Charge block precision after rasterization (which is float64):
        /// "float" (default) or "double".
        std::string precision{"float"};
        double threshold{-1.0};  ///< drop chunks not above this |value|
        bool normalize{true};    ///< rescale each box to its charge
        std::string tag{"qblock"};
        std::string datapath_format{"/sim/{anode}/{face}/{plane}/{tag}"};
    };
}
BOOST_HANA_ADAPT_STRUCT(WireCell::SPNG::SimBlockChargeConfig, geometry, anode, face, plane,
                        pixel_origin, pixel_pitch, npixels, nimp, tick, start_time,
                        readout_time, drift_speed, nsigma, npoints, chunk, batch_size,
                        threshold, normalize, tag, datapath_format, precision);

namespace WireCell::SPNG {

    /** Rasterize "depos" (Gaussian points) or "segments" (Gaussian line
        segments, Gauss-Legendre quadrature) into a block-sparse charge on the
        fine impact grid, re-tiled into grid-aligned chunks with overlaps
        summed (tred Raster + ChunkSum).

        The grid is (pitch impact bins, ticks) for "plane" and (y impact bins,
        z impact bins, ticks) for "pixel".  Depos are processed in batches of
        batch_size and the per-batch chunks are summed.

        Output: "block" tensor (with "location" child) and metadata spacing,
        origin, steps (impact bins per cell), axes, nticks, tick, time,
        ncells, anode, face, plane.
     */
    class SimBlockCharge : public TorchFunctionNode {
    public:
        SimBlockCharge();
        virtual ~SimBlockCharge() = default;
        virtual WireCell::Configuration default_configuration() const;
        virtual void configure(const WireCell::Configuration& cfg);
        virtual TensorIndex transform_tensors(TensorIndex ti) const;
    private:
        SimBlockChargeConfig m_cfg;
        IAnodeFace::pointer m_face;
        Sim::PlaneGeom m_geom;
        int m_anode_ident{0};
        int64_t m_nticks{0};
        double m_tick{0};
        int64_t m_nimp{10};
    };
}

#endif
