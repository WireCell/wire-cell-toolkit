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
