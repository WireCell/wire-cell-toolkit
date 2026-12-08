/** @file SimBlockConvolve.h
    @brief simng node: convolve block-sparse charge with the laced detector response.
 */
#ifndef WIRECELL_SPNG_SIMBLOCKCONVOLVE
#define WIRECELL_SPNG_SIMBLOCKCONVOLVE

#include "WireCellSpng/TorchFunctionNode.h"
#include "WireCellSpng/Sim/Convolve.h"
#include "WireCellUtil/HanaJsonCPP.h"
#include "WireCellUtil/Units.h"

namespace WireCell::SPNG {
    struct SimBlockConvolveConfig {
        /// "plane": 2D wire response from a field response.  "pixel": 3D
        /// pixel response from a tred/ND-LAr quadrant .npy file.
        std::string geometry{"plane"};
        std::string field_response{"FieldResponse"}; ///< plane: IFieldResponse
        int plane{0};                                ///< plane: FR plane id
        int anode{-1};   ///< only blocks of this anode ident (-1: any)
        int face{-1};    ///< only blocks of this face ident (-1: any)
        std::vector<std::string> short_responses{};  ///< plane: IWaveform at tick
        double overall_short_padding{100 * units::us};
        double tick{0.5 * units::us};
        std::string response_file{""};  ///< pixel: (h, h, nt) quadrant .npy
        int nimp{10};                   ///< pixel: impact positions per pixel per axis
        int batch_size{0};              ///< blocks per DFT batch, 0 for all
        std::string precision{"float"}; ///< DFT precision: "float" or "double"
        double cache_mb{256};           ///< kernel spectra cache budget
        double lace_mb{1024};           ///< signal spectra per batched DFT
        double threshold{-1.0};         ///< drop output chunks not above this |value|
        std::string tag{"signal"};
        std::string datapath_format{"/sim/{anode}/{face}/{plane}/{tag}"};
        /// Keep the consumed input tensors in the output set (default: drop them).
        bool keep_input{false};
    };
}
BOOST_HANA_ADAPT_STRUCT(WireCell::SPNG::SimBlockConvolveConfig, geometry, field_response,
                        plane, anode, face, short_responses, overall_short_padding, tick, response_file,
                        nimp, batch_size, precision, cache_mb, lace_mb, threshold, tag,
                        datapath_format, keep_input);

namespace WireCell::SPNG {

    /** Convolve each "block" of fine-grid charge (from SimBlockCharge) with
        the laced response (Sim::block_convolve), in batches of blocks.  The
        output block lives on the super grid (wires or pixels) x ticks: its
        locations are cell and tick indices.

        For "plane" the kernel is the gen impact table averaged over each
        impact bin (Sim::bin_kernel); for "pixel" it is tred's ndlarsim
        layout of the quadrant response.
     */
    class SimBlockConvolve : public TorchFunctionNode {
    public:
        SimBlockConvolve();
        virtual ~SimBlockConvolve() = default;
        virtual WireCell::Configuration default_configuration() const;
        virtual void configure(const WireCell::Configuration& cfg);
        virtual TensorIndex transform_tensors(TensorIndex ti) const;
        /// Drops the consumed inputs unless keep_input.
        virtual TensorIndex combine_tensors(TensorIndex input, TensorIndex produced) const;
    private:
        /// The input tensors this node consumes.
        ITorchTensor::vector consumed(const TensorIndex& ti) const;
        SimBlockConvolveConfig m_cfg;
        torch::Tensor m_kernel;
        std::shared_ptr<Sim::LacedConvolver> m_conv;
        std::vector<int64_t> m_steps;
    };
}

#endif
