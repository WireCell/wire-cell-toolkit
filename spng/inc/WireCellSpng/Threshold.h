#pragma once

#include "WireCellSpng/TensorFilter.h"

#include "WireCellIface/IConfigurable.h"

#include "WireCellUtil/HanaJsonCPP.h"

namespace WireCell::SPNG {

    struct ThresholdConfig {
        /// Nominal absolute threshold.
        ///
        /// This is in addition to an RMS-based threshold.
        ///
        /// Warning, this quantity is compared directly to the waveforms and so
        /// must be expressed in commensurate units.  WARNING: OSP sets this to
        /// 1.0 (no units).
        double nominal = 0.0;

        /// A multiple of the calcualted RMS to add to the nominal_threshold to
        /// form applied threshold.  If zero (default) RMS does not contribute
        /// to the threshold.  OSP defaults chooses 5.0 for collection and 3.0
        /// for induction.
        double rms_nsigma = 0.0;

        /// The dimension over which to calculate RMS.  Negative axis counts
        /// from end.  Default -1 will use RMS over time
        int rms_axis = -1;

        /// If RMS contributes to the threshold, a non-zero max value will
        /// exclude any larger samples.
        double rms_max_value = 0;

        /// If binary is true (default) the output tensor is of type bool and is
        /// value gives Boolean true for above threshold, false if at or below
        /// threshold.  If binary is false, values at or below threshold are set
        /// to zero and remaining values are left unchanged from input.
        bool binary = true;

        /// Widen each above-threshold region by this many samples on each
        /// side along pad_axis (a 1D dilation of the mask, clipped at the
        /// array ends).  Default 0: the mask is exactly the samples above
        /// threshold.  ROIs whose ends sit on the signal lose charge in a
        /// following SPNGRebaseliner (it subtracts the line through the ROI
        /// end samples); OSP pads its ROIs for this reason (troi_pad, r_pad).
        /// In non-binary mode padded samples keep their input values.
        int pad = 0;

        /// The dimension along which to pad (negative counts from the end).
        int pad_axis = -1;


        /// How the RMS is estimated along rms_axis:
        ///
        /// - "std" (default) :: torch::std() of all samples (after
        ///   rms_max_value exclusion).  A strong signal inflates it, so on
        ///   busy channels the threshold rises and ROIs shrink.
        /// - "percentile" :: as OSP ROI_formation::cal_RMS(): sigma0 from
        ///   the 16/50/84 percentile spread, then the RMS of samples with
        ///   |x| < 5 sigma0.
        /// - "mad" :: as OSP with roi_mad_rms: sigma0 = 1.4826 MAD, then the
        ///   same truncated RMS.  Robust up to ~50% signal occupancy.
        std::string rms_method = "std";

    };

}

BOOST_HANA_ADAPT_STRUCT(WireCell::SPNG::ThresholdConfig, nominal, rms_nsigma, rms_axis, rms_max_value, binary, pad, pad_axis, rms_method);

namespace WireCell::SPNG {

    struct Threshold : public TensorFilter,
                       virtual public IConfigurable {
        Threshold();
        Threshold(const ThresholdConfig& cfg);
        virtual ~Threshold() = default;

        /// TensorFilter
        virtual ITorchTensor::pointer filter_tensor(const ITorchTensor::pointer& in);

        // IConfigurable - see ThresholdConfig for configuration documentation.
        virtual void configure(const WireCell::Configuration& config);
        virtual WireCell::Configuration default_configuration() const;

        // Non-API methods
        // Apply nominal and rms based threshold
        torch::Tensor rms_threshold(torch::Tensor tensor);
        // Apply just nominal.
        torch::Tensor nominal_threshold(torch::Tensor tensor);
        /// Boolean mask of samples above the configured threshold.
        torch::Tensor above(const torch::Tensor& tensor) const;
        /// RMS along rms_axis (keepdim) by rms_method.
        torch::Tensor rms(const torch::Tensor& tensor) const;
        /// Dilate a Boolean mask by pad samples along pad_axis.
        torch::Tensor dilate(const torch::Tensor& mask) const;


    private:
        ThresholdConfig m_config;
    };

}

