/** @file doctest-simng-frame.cxx
    @brief SPNGSimMergeFaces, and SPNGSimFrame + SPNGTdmToFrame turning
    simng traces into an IFrame.
 */
#include "WireCellSpng/SimFrame.h"
#include "WireCellSpng/SimMergeFaces.h"
#include "WireCellSpng/SimTools.h"
#include "WireCellSpng/TensorIndex.h"
#include "WireCellSpng/TdmToFrame.h"
#include "WireCellSpng/SimpleTorchTensor.h"
#include "WireCellSpng/SimpleTorchTensorSet.h"
#include "WireCellSpng/Testing.h"
#include "WireCellAux/FrameTools.h"
#include "WireCellUtil/Units.h"

using namespace WireCell;
using namespace WireCell::SPNG;

TEST_CASE("spng simng frame to iframe") {
    const double tick = 0.5 * units::us, t0 = 10 * units::us;
    ITorchTensor::vector tens;
    for (int plane = 0; plane < 2; ++plane) {
        Configuration md;
        md["datatype"] = "traces";
        md["datapath"] = "/sim/p" + std::to_string(plane) + "/adc/traces";
        md["tag"] = "adc";
        md["anode"] = 3;
        md["plane"] = plane;
        md["tbin"] = 0;
        md["time"] = t0;
        md["period"] = tick;
        tens.push_back(std::make_shared<SimpleTorchTensor>(
                           torch::full({2, 5}, 100.0 + plane, torch::kFloat64), md));
        Configuration cmd;
        cmd["datatype"] = "chids";
        cmd["datapath"] = "/sim/p" + std::to_string(plane) + "/signal/chids";
        cmd["anode"] = 3;
        cmd["plane"] = plane;
        tens.push_back(std::make_shared<SimpleTorchTensor>(
                           torch::tensor({10 * plane, 10 * plane + 1}, torch::kInt64), cmd));
    }
    auto in = std::make_shared<SimpleTorchTensorSet>(5, Configuration(), tens);

    SimFrame sf;
    sf.configure(sf.default_configuration());
    ITorchTensorSet::pointer mid;
    REQUIRE(sf(in, mid));
    REQUIRE(mid);
    CHECK(mid->ident() == 5);
    CHECK(mid->tensors()->size() == 5);

    TdmToFrame t2f;
    auto cfg = t2f.default_configuration();
    cfg["frame"]["datatype"] = "frame";
    Configuration tt;
    tt["tag"] = "";
    tt["traces"]["datatype"] = "traces";
    tt["traces"]["tag"] = "adc";
    tt["traces"]["anode"] = 3;
    tt["chids"]["datatype"] = "chids";
    tt["chids"]["anode"] = 3;
    cfg["tagged_traces"][0] = tt;
    t2f.configure(cfg);
    IFrame::pointer frame;
    REQUIRE(t2f(mid, frame));
    REQUIRE(frame);
    CHECK(frame->ident() == 5);
    CHECK(frame->time() == doctest::Approx(t0));
    CHECK(frame->tick() == doctest::Approx(tick));
    auto traces = frame->traces();
    REQUIRE(traces->size() == 4);
    CHECK(traces->at(0)->channel() == 0);
    CHECK(traces->at(3)->channel() == 11);
    CHECK(traces->at(3)->charge().size() == 5);
    CHECK(traces->at(3)->charge()[0] == doctest::Approx(101.0));
}

TEST_CASE("spng simng merge faces sums shared channels") {
    // Face 0 has channels {1,2,3}, face 1 has {3,4}: channel 3 is shared.
    ITorchTensor::vector tens;
    auto add = [&](int face, std::vector<int> chans, double val) {
        const std::string base = "/sim/3/" + std::to_string(face) + "/0/signal/";
        Configuration md;
        md["datatype"] = "traces"; md["datapath"] = base + "traces";
        md["tag"] = "signal"; md["anode"] = 3; md["face"] = face; md["plane"] = 0;
        md["tbin"] = 0; md["time"] = 0.0; md["period"] = 500.0;
        tens.push_back(std::make_shared<SimpleTorchTensor>(
                           torch::full({(int64_t)chans.size(), 4}, val, torch::kFloat64), md));
        Configuration cmd;
        cmd["datatype"] = "chids"; cmd["datapath"] = base + "chids";
        cmd["tag"] = "signal"; cmd["anode"] = 3; cmd["face"] = face; cmd["plane"] = 0;
        tens.push_back(std::make_shared<SimpleTorchTensor>(torch::tensor(chans, torch::kInt32), cmd));
    };
    add(0, {1, 2, 3}, 1.0);
    add(1, {3, 4}, 10.0);
    Configuration other;
    other["datatype"] = "depos"; other["datapath"] = "/depos/0";
    tens.push_back(std::make_shared<SimpleTorchTensor>(torch::zeros({1, 7}), other));
    auto in = std::make_shared<SimpleTorchTensorSet>(2, Configuration(), tens);

    SimMergeFaces node;
    node.configure(node.default_configuration());
    ITorchTensorSet::pointer out;
    REQUIRE(node(in, out));
    REQUIRE(out);
    CHECK(out->ident() == 2);
    torch::Tensor traces, chids;
    bool have_depos = false;
    for (const auto& t : *out->tensors()) {
        const auto& md = t->metadata();
        const auto dt = md["datatype"].asString();
        if (dt == "traces") { CHECK(!traces.defined()); traces = t->tensor(); CHECK(md["face"].asInt() == -1); }
        if (dt == "chids") { CHECK(!chids.defined()); chids = t->tensor(); }
        if (dt == "depos") have_depos = true;
    }
    CHECK(have_depos);  // untouched tensors pass through
    REQUIRE(traces.defined());
    REQUIRE(chids.defined());
    CHECK(torch::equal(chids.to(torch::kInt64), torch::tensor({1, 2, 3, 4}, torch::kInt64)));
    REQUIRE(traces.size(0) == 4);
    CHECK(traces[0][0].item<double>() == doctest::Approx(1.0));
    CHECK(traces[2][0].item<double>() == doctest::Approx(11.0));
    CHECK(traces[3][0].item<double>() == doctest::Approx(10.0));
}

TEST_CASE("spng simng without drops tensors and their descendants") {
    auto mk = [](const std::string& dp, const std::string& parent) {
        Configuration md;
        md["datatype"] = "test"; md["datapath"] = dp;
        if (!parent.empty()) md["parent"] = parent;
        return std::make_shared<SimpleTorchTensor>(torch::zeros({1}), md);
    };
    auto a = mk("/a", ""), a1 = mk("/a/1", "/a"), a11 = mk("/a/1/1", "/a/1"), b = mk("/b", "");
    Configuration smd; smd["k"] = 1;
    TensorIndex ti(4, smd, ITorchTensor::vector{a, a1, a11, b});
    auto kept = SimTools::without(ti, {a});
    CHECK(kept.ident() == 4);
    CHECK(kept.metadata()["k"].asInt() == 1);
    REQUIRE(kept.tensors().size() == 1);
    CHECK(kept.tensors()[0] == b);
}
