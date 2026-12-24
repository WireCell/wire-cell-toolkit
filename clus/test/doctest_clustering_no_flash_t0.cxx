// ClusteringNoFlashT0 (pr_ml doc 109): a cluster that QLMatching left without a flash (cluster_t0 = -1e12) is placed as at time 0 and marked.
#include "WireCellClus/ClusteringFuncs.h"
#include "WireCellClus/Facade.h"
#include "WireCellClus/IEnsembleVisitor.h"
#include "WireCellIface/IConfigurable.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/PluginManager.h"
#include "WireCellUtil/PointTree.h"
#include "WireCellUtil/Units.h"
#include "WireCellUtil/doctest.h"

#include <limits>
#include <string>

using namespace WireCell;
using namespace WireCell::PointCloud::Tree;
using namespace WireCell::Clus;
using namespace WireCell::Clus::Facade;

namespace {
    IEnsembleVisitor::pointer visitor(const std::string& name, Configuration over = Configuration())
    {
        PluginManager::instance().add("WireCellClus");
        auto icfg = Factory::lookup<IConfigurable>("ClusteringNoFlashT0", name);
        auto cfg = icfg->default_configuration();
        for (const auto& key : over.getMemberNames()) cfg[key] = over[key];
        icfg->configure(cfg);
        return Factory::find_tn<IEnsembleVisitor>("ClusteringNoFlashT0:" + name);
    }
    // as QLMatching leaves a cluster
    Cluster& add(Grouping& g, double t0, int gid, bool main)
    {
        Cluster& c = g.make_child();
        c.set_cluster_t0(t0);
        c.set_scalar<int>("matched_flash_gid", gid);
        c.set_flag(Flags::main_cluster, main);
        return c;
    }
}  // namespace

TEST_CASE("no flash t0: only the clusters without a time move to 0, marked, and are no mains any more")
{
    Points::node_t root;
    auto& ensemble = *root.value.facade<Ensemble>();
    auto& g = ensemble.make_grouping("live");
    add(g, -1e12, -1, true);                                             // a main without a flash
    add(g, 12.5 * units::us, 3, true);                                   // matched
    add(g, -700 * units::us, -1, false);                                 // simulation with a true time: gid -1, but a time
    add(g, std::numeric_limits<double>::quiet_NaN(), -1, false);
    g.make_child();                                                       // no scalar at all: the readers' default, time 0

    const auto check = [&]() {
        const auto& c = g.children();
        REQUIRE(c.size() == 5);
        const double t0[] = {0, 12.5 * units::us, -700 * units::us, 0, 0};
        const int marked[] = {1, 0, 0, 1, 0};
        for (int i = 0; i < 5; ++i) {
            CHECK(c[i]->get_cluster_t0() == t0[i]);
            CHECK(c[i]->get_scalar<int>("no_flash", -7) == marked[i]);    // written on every cluster
        }
        CHECK(c[0]->get_flag(Flags::main_cluster) == 0);
        CHECK(c[1]->get_flag(Flags::main_cluster) == 1);
        CHECK(c[1]->get_scalar<int>("matched_flash_gid", -1) == 3);
    };
    visitor("nft_a")->visit(ensemble);
    check();
    visitor("nft_a")->visit(ensemble);    // a second pass changes nothing
    check();
}

TEST_CASE("no flash t0: settings, and a missing grouping is skipped")
{
    PluginManager::instance().add("WireCellClus");
    const auto def = Factory::lookup<IConfigurable>("ClusteringNoFlashT0", "nft_def")->default_configuration();
    CHECK(def["t0"].asDouble() == 0);
    CHECK(def["clear_main"].asBool());

    Points::node_t root;
    auto& ensemble = *root.value.facade<Ensemble>();
    visitor("nft_b")->visit(ensemble);
    auto& g = ensemble.make_grouping("live");
    add(g, -1e12, -1, true);
    Configuration over;
    over["clear_main"] = false;
    over["t0"] = 5 * units::us;
    visitor("nft_b", over)->visit(ensemble);
    CHECK(g.children()[0]->get_cluster_t0() == 5 * units::us);
    CHECK(g.children()[0]->get_flag(Flags::main_cluster) == 1);
}
