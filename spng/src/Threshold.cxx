#include "WireCellSpng/Threshold.h"

#include "WireCellSpng/Threshold.h"
#include "WireCellSpng/Convo.h"
#include "WireCellSpng/SimpleTorchTensor.h"
#include "WireCellSpng/TdmTools.h"
#include "WireCellSpng/HanaConfigurable.h"

#include "WireCellUtil/HanaJsonCPP.h"
#include "WireCellUtil/String.h"

#include "WireCellUtil/NamedFactory.h"

#include "boost/container_hash/hash.hpp"


WIRECELL_FACTORY(SPNGThreshold,
                 WireCell::SPNG::Threshold,
                 WireCell::ITorchTensorFilter,
                 WireCell::IConfigurable)

using namespace WireCell::HanaJsonCPP;                         

namespace WireCell::SPNG {

    Threshold::Threshold()
        : TensorFilter("Threshold", "spng")
    {}

    Threshold::Threshold(const ThresholdConfig& cfg)
        : TensorFilter("Threshold", "spng")
        , m_config(cfg)
    {
    }

    WireCell::Configuration Threshold::default_configuration() const
    {
        auto cfg = this->TensorFilter::default_configuration();
        auto cfg2 = to_json(m_config);
        update(cfg, cfg2);
        return cfg;
    }

    void Threshold::configure(const WireCell::Configuration& config)
    {
        this->TensorFilter::configure(config);
        from_json(m_config, config);

        if (m_config.rms_method != "std" && m_config.rms_method != "percentile"
            && m_config.rms_method != "mad") {
            raise<ValueError>("Threshold: rms_method must be std, percentile or mad");
        }
        if (m_config.pad < 0) {
            raise<ValueError>("Threshold: pad must be >= 0");
        }
        log->debug("nominal={}, RMS: nsigma={} max={} axis={} binary={} pad={} pad_axis={} rms_method={}",
                   m_config.nominal,
                   m_config.rms_nsigma,
                   m_config.rms_max_value,
                   m_config.rms_axis,
                   m_config.binary,
                   m_config.pad, m_config.pad_axis, m_config.rms_method);
    }

    torch::Tensor Threshold::rms(const torch::Tensor& x) const
    {
        const int64_t axis = m_config.rms_axis;
        if (m_config.rms_method == "std") {
            // keepdims, unbiased
            return torch::std(x, axis, true, true);
        }
        auto xf = x.to(torch::kFloat32);
        torch::Tensor sigma0;
        if (m_config.rms_method == "percentile") {
            auto q = torch::tensor({0.5 - 0.34, 0.5, 0.5 + 0.34}, xf.options());
            auto p = torch::quantile(xf, q, axis, true);  // (3, ..., 1, ...)
            sigma0 = torch::sqrt(((p[2] - p[1]).pow(2) + (p[1] - p[0]).pow(2)) / 2.0);
        }
        else {                  // "mad"
            auto med = std::get<0>(torch::median(xf, axis, true));
            sigma0 = 1.4826 * std::get<0>(torch::median((xf - med).abs(), axis, true));
        }
        auto keep = (xf.abs() < 5.0 * sigma0).to(torch::kFloat32);
        auto n = keep.sum(axis, true);
        return torch::sqrt((xf.pow(2) * keep).sum(axis, true) / n.clamp_min(1.0));
    }

    torch::Tensor Threshold::above(const torch::Tensor& tensor) const
    {
        if (m_config.rms_nsigma == 0.0) {
            return tensor > m_config.nominal;
        }
        auto clamped = tensor.clone();
        // rms_nsigma, rms_axis, rms_max_value
        if (m_config.rms_max_value > 0) {
            auto big = torch::abs(tensor) > m_config.rms_max_value;
            clamped.masked_fill_(big, 0);
        }
        auto thresh = m_config.rms_nsigma*rms(clamped) + m_config.nominal;
        log->debug("threshold: rms of rms:{} thresh={}",
                   torch::std(thresh).item<float>(), to_string(thresh));
        return tensor > thresh;
    }

    torch::Tensor Threshold::dilate(const torch::Tensor& mask) const
    {
        const int64_t pad = m_config.pad;
        if (pad <= 0 || mask.numel() == 0) {
            return mask;
        }
        const int64_t axis = m_config.pad_axis < 0 ? mask.dim() + m_config.pad_axis : m_config.pad_axis;
        // (rows, 1, n) for a stride-1 max pool along the axis.
        auto moved = mask.movedim(axis, -1);
        const auto shape = moved.sizes().vec();
        auto x = moved.reshape({-1, 1, shape.back()}).to(torch::kFloat32);
        x = torch::max_pool1d(x, {2*pad + 1}, {1}, {pad});
        return (x.reshape(shape) > 0.5).movedim(-1, axis).contiguous();
    }

    torch::Tensor Threshold::rms_threshold(torch::Tensor tensor)
    {
        auto keep = dilate(above(tensor));
        if (m_config.binary) {
            return keep;
        }
        return tensor.masked_fill(keep.logical_not(), 0);
    }

    torch::Tensor Threshold::nominal_threshold(torch::Tensor tensor)
    {
        return rms_threshold(tensor);
    }

    ITorchTensor::pointer Threshold::filter_tensor(const ITorchTensor::pointer& in)
    {
        auto tensor = rms_threshold(in->tensor());
        return std::make_shared<SimpleTorchTensor>(tensor, in->metadata());
    }

}

