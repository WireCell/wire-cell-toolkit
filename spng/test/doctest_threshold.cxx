/** @file doctest_threshold.cxx
    @brief SPNGThreshold, in particular ROI padding ("pad").

    A threshold mask that is exactly the above-threshold samples makes ROIs
    whose ends sit on the signal; SPNGRebaseliner then subtracts the line
    through those ends and removes real charge.  "pad" widens each ROI along
    the time axis, as OSP pads its ROIs.
 */
#include "WireCellSpng/Threshold.h"
#include "WireCellSpng/SimpleTorchTensor.h"
#include "WireCellUtil/doctest.h"

using namespace WireCell;
using namespace WireCell::SPNG;

namespace {
    ITorchTensor::pointer make(const torch::Tensor& t)
    {
        Configuration md;
        md["datatype"] = "traces";
        md["datapath"] = "/test/traces";
        return std::make_shared<SimpleTorchTensor>(t, md);
    }
    torch::Tensor run(ThresholdConfig cfg, const torch::Tensor& t)
    {
        Threshold th(cfg);
        return th.filter_tensor(make(t))->tensor();
    }
}

TEST_CASE("spng threshold without pad is per sample") {
    auto t = torch::zeros({2, 20});
    t.index_put_({0, 10}, 5.0);
    ThresholdConfig cfg;
    cfg.nominal = 1.0;
    auto m = run(cfg, t);
    CHECK((m.scalar_type() == torch::kBool));
    CHECK(m.sum().item<int64_t>() == 1);
    CHECK(m.index({0, 10}).item<bool>());
}

TEST_CASE("spng threshold pad widens ROIs along time") {
    auto t = torch::zeros({2, 20});
    t.index_put_({0, 10}, 5.0);   // one ROI sample mid-row
    t.index_put_({1, 1}, 5.0);    // near the start: padding clips at 0
    ThresholdConfig cfg;
    cfg.nominal = 1.0;
    cfg.pad = 3;
    auto m = run(cfg, t);
    REQUIRE((m.scalar_type() == torch::kBool));
    REQUIRE((m.sizes() == t.sizes()));
    for (int64_t k = 0; k < 20; ++k) {
        CAPTURE(k);
        CHECK(m.index({0, k}).item<bool>() == (k >= 7 && k <= 13));
        CHECK(m.index({1, k}).item<bool>() == (k <= 4));
    }
}

TEST_CASE("spng threshold pad in non-binary mode keeps input values") {
    auto t = torch::arange(20, torch::kFloat32).reshape({1, 20}) * 0.05;  // all below 1
    t.index_put_({0, 10}, 5.0);
    auto orig = t.clone();
    ThresholdConfig cfg;
    cfg.nominal = 1.0;
    cfg.pad = 2;
    cfg.binary = false;
    auto out = run(cfg, t);
    for (int64_t k = 0; k < 20; ++k) {
        CAPTURE(k);
        const float want = (k >= 8 && k <= 12) ? orig.index({0, k}).item<float>() : 0.0f;
        CHECK(out.index({0, k}).item<float>() == doctest::Approx(want));
    }
    // the input tensor is not modified
    CHECK(torch::equal(t, orig));
}

TEST_CASE("spng threshold pad with rms threshold on a batch") {
    auto t = torch::zeros({3, 2, 50});
    t.index_put_({1, 0, 25}, 100.0);
    ThresholdConfig cfg;
    cfg.rms_nsigma = 3.0;
    cfg.pad = 4;
    auto m = run(cfg, t);
    CHECK(m.sum().item<int64_t>() == 9);
    CHECK(m.index({1, 0, 21}).item<bool>());
    CHECK(m.index({1, 0, 29}).item<bool>());
    CHECK_FALSE(m.index({1, 0, 30}).item<bool>());
}

TEST_CASE("spng threshold robust rms ignores the signal") {
    // Noise of +-1 with a 10% block of large signal and two "shoulder"
    // samples of moderate signal.  torch::std is inflated by the block and
    // a 3 sigma cut misses the shoulders; the OSP-style robust estimates see
    // the noise only.
    const int64_t n = 200;
    auto t = torch::ones({1, n});
    for (int64_t k = 0; k < n; k += 2) t.index_put_({0, k}, -1.0);
    t.index_put_({0, torch::indexing::Slice(100, 120)}, 100.0);
    t.index_put_({0, 99}, 50.0);
    t.index_put_({0, 120}, 50.0);
    ThresholdConfig cfg;
    cfg.rms_nsigma = 3.0;
    for (const std::string method : {"std", "percentile", "mad"}) {
        CAPTURE(method);
        cfg.rms_method = method;
        auto m = run(cfg, t);
        CHECK(m.index({0, 110}).item<bool>());
        const bool shoulders = m.index({0, 99}).item<bool>() && m.index({0, 120}).item<bool>();
        CHECK(shoulders == (method != "std"));
        CHECK_FALSE(m.index({0, 10}).item<bool>());   // noise stays out
    }
}
