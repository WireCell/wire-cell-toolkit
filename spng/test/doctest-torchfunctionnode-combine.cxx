// TorchFunctionNode must honor FunctionNode's combine_policy.
#include "WireCellSpng/TorchFunctionNode.h"
#include "WireCellSpng/SimpleTorchTensor.h"
#include "WireCellSpng/SimpleTorchTensorSet.h"
#include "WireCellSpng/Testing.h"

using namespace WireCell;
using namespace WireCell::SPNG;

namespace {
    // Produce one new tensor "/out" from nothing.
    struct Producer : public TorchFunctionNode {
        Producer() : TorchFunctionNode("TestProducer") {}
        virtual TensorIndex transform_tensors(TensorIndex ti) const {
            TensorIndex out;
            Configuration md;
            md["datatype"] = "test";
            md["datapath"] = "/out";
            out.add(std::make_shared<SimpleTorchTensor>(torch::ones({2}), md));
            return out;
        }
    };

    size_t run(const std::string& policy, bool& have_in, bool& have_out)
    {
        Producer node;
        auto cfg = node.default_configuration();
        cfg["combine_policy"] = policy;
        node.configure(cfg);
        Configuration md;
        md["datatype"] = "test";
        md["datapath"] = "/in";
        ITorchTensor::vector tens{std::make_shared<SimpleTorchTensor>(torch::zeros({2}), md)};
        auto in = std::make_shared<SimpleTorchTensorSet>(0, Configuration(), tens);
        ITorchTensorSet::pointer out;
        node(in, out);
        have_in = have_out = false;
        for (const auto& t : *out->tensors()) {
            const auto dp = t->metadata()["datapath"].asString();
            if (dp == "/in") have_in = true;
            if (dp == "/out") have_out = true;
        }
        return out->tensors()->size();
    }
}

TEST_CASE("spng torchfunctionnode combine policy") {
    bool have_in, have_out;
    CHECK(run("union_replace", have_in, have_out) == 2);
    CHECK(have_in);
    CHECK(have_out);
    CHECK(run("produced_only", have_in, have_out) == 1);
    CHECK(have_out);
    CHECK(run("input_only", have_in, have_out) == 1);
    CHECK(have_in);
}

namespace {
    // Record the ident and set metadata that transform_tensors() sees.
    struct Spy : public TorchFunctionNode {
        mutable int seen_ident{-999};
        mutable Configuration seen_md;
        Spy() : TorchFunctionNode("TestSpy") {}
        virtual TensorIndex transform_tensors(TensorIndex ti) const {
            seen_ident = ti.ident();
            seen_md = ti.metadata();
            return TensorIndex();
        }
    };
}

TEST_CASE("spng torchfunctionnode transform sees set ident and metadata") {
    Spy node;
    node.configure(node.default_configuration());
    Configuration tmd;
    tmd["datatype"] = "test";
    tmd["datapath"] = "/in";
    ITorchTensor::vector tens{std::make_shared<SimpleTorchTensor>(torch::zeros({2}), tmd)};
    Configuration smd;
    smd["run"] = 42;
    auto in = std::make_shared<SimpleTorchTensorSet>(7, smd, tens);
    ITorchTensorSet::pointer out;
    node(in, out);
    CHECK(node.seen_ident == 7);
    CHECK(node.seen_md["run"].asInt() == 42);
    CHECK(out->ident() == 7);
}

namespace {
    struct Registered : public TorchFunctionNode {
        Registered() : TorchFunctionNode("TestRegistered") {
            register_input("traces", "/in/traces");
            register_output("signal", "/out/signal");
        }
        std::string in_dp() const { return input_datapath("traces"); }
        std::string out_dp() const { return output_datapath("signal"); }
    };
}

TEST_CASE("spng functionnode default configuration round trips datapaths") {
    Registered node;
    auto cfg = node.default_configuration();
    // The keys default_configuration() writes are the ones configure() reads.
    REQUIRE(cfg["input_tensors"]["traces"].asString() == "/in/traces");
    REQUIRE(cfg["output_tensors"]["signal"].asString() == "/out/signal");
    cfg["input_tensors"]["traces"] = "/other/traces";
    cfg["output_tensors"]["signal"] = "/other/signal";
    node.configure(cfg);
    CHECK(node.in_dp() == "/other/traces");
    CHECK(node.out_dp() == "/other/signal");
}
