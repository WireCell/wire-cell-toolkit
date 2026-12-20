// pr_ml doc 92 O350 (datalane sec 6.184): ClusteringBundleNoLight keep_existing_t0 (default false).  On: a cluster
// with a finite cluster_t0 keeps it, one without gets the configured t0; flags, gid and the main are as with the knob
// off.  Off: every cluster_t0 is overwritten, as before.  The helpers below are duplicated from
// doctest_clustering_bundle_no_light.cxx (fork by duplication).
//
// Fails without the patch: the round-trip case reads keep_existing_t0 back as false, and the keep case finds every
// cluster_t0 overwritten.
#include "WireCellClus/Facade.h"
#include "WireCellClus/ClusteringFuncs.h"
#include "WireCellClus/IEnsembleVisitor.h"
#include "WireCellIface/IConfigurable.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/PluginManager.h"
#include "WireCellUtil/PointTree.h"
#include "WireCellUtil/Units.h"
#include "WireCellUtil/doctest.h"

#include <cmath>
#include <limits>
#include <string>
#include <vector>

using namespace WireCell;
using namespace WireCell::PointCloud;
using namespace WireCell::PointCloud::Tree;
using namespace WireCell::Clus;
using namespace WireCell::Clus::Facade;
using fa_float_t = WireCell::Clus::Facade::float_t;
using fa_int_t = WireCell::Clus::Facade::int_t;

namespace {
    // A cluster with one blob of npts points.  The blob's "scalar" PC is complete
    // with EMPTY wire/slice ranges, so get_length() is 0 without any detector
    // geometry (doctest_nu_band_veto.cxx add_geom_blob); "3d" gives npoints().
    Cluster& add_cluster(Grouping& g, int ident, int npts)
    {
        Cluster& cl = g.make_child();
        cl.set_ident(ident);
        Blob& b = cl.make_child();
        std::vector<fa_int_t> zero{0};
        Dataset scalar({
            {"charge", Array(std::vector<fa_float_t>{0})},
            {"center_x", Array(std::vector<fa_float_t>{0})},
            {"center_y", Array(std::vector<fa_float_t>{0})},
            {"center_z", Array(std::vector<fa_float_t>{0})},
            {"wpid", Array(zero)}, {"npoints", Array(std::vector<fa_int_t>{npts})},
            {"slice_index_min", Array(zero)}, {"slice_index_max", Array(zero)},
            {"u_wire_index_min", Array(zero)}, {"u_wire_index_max", Array(zero)},
            {"v_wire_index_min", Array(zero)}, {"v_wire_index_max", Array(zero)},
            {"w_wire_index_min", Array(zero)}, {"w_wire_index_max", Array(zero)},
            {"max_wire_interval", Array(zero)}, {"min_wire_interval", Array(zero)},
            {"max_wire_type", Array(zero)}, {"min_wire_type", Array(zero)},
        });
        b.value().local_pcs()["scalar"] = scalar;
        std::vector<double> xs(npts), ys(npts), zs(npts);
        for (int i = 0; i < npts; ++i) { xs[i] = i; ys[i] = 0; zs[i] = 0; }
        b.value().local_pcs()["3d"] = Dataset({{"x", Array(xs)}, {"y", Array(ys)}, {"z", Array(zs)}});
        return cl;
    }

    // the per-point "truth" cloud of TruthPointLabeler, interaction rows only
    void add_truth(Cluster& cl, const std::vector<int>& iids)
    {
        cl.children().at(0)->value().local_pcs()["truth"] = Dataset({{"iid", Array(iids)}});
    }

    IEnsembleVisitor::pointer make_visitor(const std::string& name, Configuration over = Configuration())
    {
        PluginManager::instance().add("WireCellClus");
        auto icfg = Factory::lookup<IConfigurable>("ClusteringBundleNoLight", name);
        auto cfg = icfg->default_configuration();
        for (const auto& key : over.getMemberNames()) cfg[key] = over[key];
        icfg->configure(cfg);
        return Factory::find_tn<IEnsembleVisitor>("ClusteringBundleNoLight:" + name);
    }
}


namespace {
    struct Four {
        Points::node_t root;
        Cluster *a, *b, *c, *d;
        Four()
        {
            auto& ens = *root.value.facade<Ensemble>();
            auto& live = ens.make_grouping("live");
            a = &add_cluster(live, 1, 3);
            b = &add_cluster(live, 2, 6);
            c = &add_cluster(live, 3, 4);
            d = &add_cluster(live, 4, 5);
            a->set_cluster_t0(-2292.651 * units::us);   // a true-t0 tree's values
            b->set_cluster_t0(100.0 * units::us);
            c->set_cluster_t0(std::numeric_limits<double>::quiet_NaN());   // not a t0: treated as absent
            // d: no cluster_t0 scalar at all
        }
        Ensemble& ens() { return *root.value.facade<Ensemble>(); }
    };
}

TEST_CASE("o350 bundle no light keep_existing_t0: default off, round trip")
{
    PluginManager::instance().add("WireCellClus");
    auto icfg = Factory::lookup<IConfigurable>("ClusteringBundleNoLight", "o350_defaults");
    auto cfg = icfg->default_configuration();
    CHECK(cfg["keep_existing_t0"].isBool());
    CHECK(cfg["keep_existing_t0"].asBool() == false);
    cfg["keep_existing_t0"] = true;
    icfg->configure(cfg);
    CHECK(icfg->default_configuration()["keep_existing_t0"].asBool() == true);
}

TEST_CASE("o350 bundle no light keep_existing_t0: on keeps finite t0s, sets the rest; flags and gid as off")
{
    Configuration on, off;
    on["keep_existing_t0"] = true;
    on["cluster_t0"] = 5.0 * units::us;
    on["bundle_gid"] = 7;
    off["cluster_t0"] = 5.0 * units::us;
    off["bundle_gid"] = 7;
    Four A, B;
    make_visitor("o350_on", on)->visit(A.ens());
    make_visitor("o350_off", off)->visit(B.ens());

    CHECK(A.a->get_cluster_t0() == -2292.651 * units::us);
    CHECK(A.b->get_cluster_t0() == 100.0 * units::us);
    CHECK(A.c->get_cluster_t0() == 5.0 * units::us);   // NaN was not a t0
    CHECK(A.d->get_cluster_t0() == 5.0 * units::us);   // had none
    for (Cluster* cl : {B.a, B.b, B.c, B.d}) CHECK(cl->get_cluster_t0() == 5.0 * units::us);   // off: legacy overwrite

    Cluster* As[] = {A.a, A.b, A.c, A.d};
    Cluster* Bs[] = {B.a, B.b, B.c, B.d};
    for (int i = 0; i < 4; ++i) {
        CHECK(As[i]->get_flag(Flags::main_cluster) == Bs[i]->get_flag(Flags::main_cluster));
        CHECK(As[i]->get_flag(Flags::associated_cluster) == Bs[i]->get_flag(Flags::associated_cluster));
        CHECK(As[i]->get_scalar<int>("matched_flash_gid", -99) == 7);
        CHECK(Bs[i]->get_scalar<int>("matched_flash_gid", -99) == 7);
    }
    CHECK(A.b->get_flag(Flags::main_cluster) == 1);   // the most points
}

TEST_CASE("o350 bundle no light keep_existing_t0: truth_iids' unbundled clusters keep theirs too")
{
    Configuration on;
    on["keep_existing_t0"] = true;
    on["truth_iids"] = Json::arrayValue;
    on["truth_iids"].append(1);
    Four A;
    add_truth(*A.a, {1, 1, 1});
    add_truth(*A.b, {0, 0, 0, 0, 0, 0});
    make_visitor("o350_truth", on)->visit(A.ens());
    CHECK(A.a->get_flag(Flags::main_cluster) == 1);
    CHECK(A.b->get_scalar<int>("matched_flash_gid", -99) == -1);
    CHECK(A.a->get_cluster_t0() == -2292.651 * units::us);
    CHECK(A.b->get_cluster_t0() == 100.0 * units::us);
}
