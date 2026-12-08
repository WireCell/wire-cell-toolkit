/** @file SimTools.h
    @brief simng node-side helpers: convert WCT geometry and response objects
    into the plain parameters and tensors of the simng core.

    This is the "geometry at the boundary" seam (spng/docs/simng.org).  It
    depends on WCT interfaces and so is not core code.
 */
#ifndef WIRECELL_SPNG_SIMTOOLS
#define WIRECELL_SPNG_SIMTOOLS

#include "WireCellSpng/Sim/Depos.h"
#include "WireCellSpng/Sim/Drift.h"
#include "WireCellSpng/Sim/Response.h"
#include "WireCellSpng/Sim/Block.h"
#include "WireCellIface/IAnodePlane.h"
#include "WireCellIface/IAnodeFace.h"
#include "WireCellIface/IWirePlane.h"
#include "WireCellIface/IDepo.h"
#include "WireCellUtil/Configuration.h"
#include "WireCellSpng/TensorIndex.h"
#include "WireCellSpng/Sim/Convolve.h"

#include <string>
#include <vector>

namespace WireCell::SPNG::SimTools {

    /// A torch generator on the device, independent of the global one.  A
    /// negative seed draws a nondeterministic seed.
    torch::Generator make_generator(torch::Device device, int64_t seed);

    /** @brief Select input tensors from an index.

        If datapath is non-empty the tensor at that path is returned (or an
        empty vector if absent).  Otherwise all tensors whose datatype is in
        datatypes are returned, in index order.
    */
    ITorchTensor::vector select_inputs(const TensorIndex& ti, const std::string& datapath,
                                       const std::vector<std::string>& datatypes);

    /** @brief LacedConvolver options from node configuration.

        precision: "float" (default, gen's precision) or "double"; cache and
        lace budgets in MB.
    */
    Sim::LacedConvolver::Options conv_options(const std::string& precision,
                                              double cache_mb, double lace_mb);

    /** @brief The index without the given tensors and their descendants.

        Descendants are found through the "parent" metadata.  The result
        keeps the ident and metadata of ti.  Nodes that consume their inputs
        use this so intermediate tensors (eg each plane's charge) do not
        accumulate along a pass-through pipeline.
    */
    TensorIndex without(const TensorIndex& ti, const ITorchTensor::vector& drop);

    /// The "chids" tensor associated with a "traces" tensor: same datapath
    /// with the last element replaced by "chids", else the only "chids" in
    /// the index, else nullptr.
    ITorchTensor::pointer find_chids(const TensorIndex& ti, const ITorchTensor::pointer& traces);

    /** @brief TDM::derive_metadata() tolerating non-scalar metadata.

        The datapath format is applied to the scalar attributes only (Fmt
        rejects arrays and objects).  An empty format keeps the input
        datapath.
    */
    Configuration derive(Configuration md, const Configuration& from,
                         const std::string& datapath_format, const std::string& tag);

    /// Load a .npy file (float32 or float64) as a float64 tensor.  The file
    /// is resolved on WIRECELL_PATH.
    torch::Tensor load_npy(const std::string& filename);

    /** @brief Pack a Block as TDM tensors: a "block" tensor and its child
        "location" tensor.  md must hold datapath; datatype is set. */
    ITorchTensor::vector block_tensors(const Sim::Block& block, Configuration md);

    /** @brief Unpack a "block" tensor and its "location" child from an index. */
    Sim::Block tensors_block(const TensorIndex& ti, const ITorchTensor::pointer& block);

    /// Keep only tensors whose metadata anode/face/plane equal the given
    /// values (a negative value matches anything; a missing key matches).
    ITorchTensor::vector match_plane(const ITorchTensor::vector& tens,
                                     int anode, int face, int plane);

    /// Find the face with the given ident (or index if no ident matches).
    IAnodeFace::pointer find_face(const IAnodePlane::pointer& anode, int face);

    /// Find the plane of the face with the given plane index (WirePlaneId::index()).
    IWirePlane::pointer find_plane(const IAnodeFace::pointer& face, int plane_index);

    /// Compact geometry of one wire plane.
    Sim::PlaneGeom plane_geom(const IWirePlane::pointer& plane);

    /// Channel IDs of a plane's wires in wire order, as an int32 tensor.
    torch::Tensor plane_chids(const IWirePlane::pointer& plane);

    /// Given per-wire channel IDs, return (unique chids in order of first
    /// appearance, int64 row of each wire in that list).
    std::pair<torch::Tensor, torch::Tensor> channel_rows(const torch::Tensor& wire_chids);

    /// A (N,) bool mask of positions (N,3) inside the face's sensitive box
    /// (Aux::sensitive() semantics).
    torch::Tensor sensitive_mask(const torch::Tensor& pos, const IAnodeFace::pointer& face);

    /// Convert IDepo vector to a "depos" (N,7) float64 tensor.
    torch::Tensor depos_tensor(const IDepo::vector& depos);

    /// Parse gen Drifter-style "xregions" (numbers or {x:...} objects).
    std::vector<Sim::DriftRegion> parse_xregions(const Configuration& jxregions);

    /** @brief Build the gen impact table from named components.

        @param field_response IFieldResponse type:name.
        @param plane_ident FR plane id (0,1,2 = U,V,W).
        @param short_responses IWaveform type:names sampled at tick.
        @param overall_short_padding gen PIR parameter (time).
        @param tick readout period.
    */
    Sim::ImpactTable impact_table(const std::string& field_response, int plane_ident,
                                  const std::vector<std::string>& short_responses,
                                  double overall_short_padding, double tick);

    /// Combined "long" response waveform (product of spectra at
    /// fft_best_length(nticks)), or an undefined tensor if none.
    torch::Tensor long_response(const std::vector<std::string>& long_responses,
                                int nticks, double tick);

}

#endif
