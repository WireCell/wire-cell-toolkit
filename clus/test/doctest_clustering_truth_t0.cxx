// ClusteringTruthT0 (pr_ml doc 87 realdata O282 test 2; DRAFT, not applied):
//  * the charge-weighted dominant primary sets cluster_t0 and "flash" = flash_mark;
//  * equal weights -> the smaller primary id (train_targets' max over sorted ids);
//  * a cluster with no truth cloud, no prim keys or only unlabelled points is untouched;
//  * a dominant primary with no time (NaN) leaves the cluster untouched;
//  * with the existing assign_flash_t0_groups: two clusters of one true time share a
//    group, clusters 5 us apart do not (window 1 us); an untouched cluster is a singleton;
//  * time_offset is added; the default configuration round-trips;
//  * pr_ml O301: once one cluster is set, every cluster carries cluster_t0 and flash (with the values it already
//    read), so the saved pctree's cluster_scalar appends without a missing key;
//  * pr_ml O305 (rev d): and matched_flash_gid (-1), so a merge_clusters of a labelled and an unlabelled cluster (which
//    writes matched_flash_gid on the merged cluster only) still appends with a cluster no merge touched, in both orders.
//  * pr_ml O307 (rev e): main_flag (default off) sets flag_main_cluster on the labelled clusters only.
//  * pr_ml O324 (rev f): t0_only (default off) re-computes cluster_t0 on a cluster whose membership changed after the first
//    pass and sets no "flash" / main flag; an unlabelled cluster keeps its carried t0; a cluster lacking the "flash" /
//    "matched_flash_gid" keys gets them at the value its readers already read (-1, the homogenization of O301 / O305).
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
    const double NaN = std::numeric_limits<double>::quiet_NaN();

    // one blob of npts points with the given charge; truth cloud with per-point prim_tid / prim_t (empty = none)
    Blob& add_blob(Cluster& cl, int npts, double charge, const std::vector<int>& prim = {}, const std::vector<double>& pt = {})
    {
        Blob& b = cl.make_child();
        std::vector<fa_int_t> zero{0};
        Dataset scalar({
            {"charge", Array(std::vector<fa_float_t>{(fa_float_t)charge})},
            {"center_x", Array(std::vector<fa_float_t>{0})}, {"center_y", Array(std::vector<fa_float_t>{0})},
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
        std::vector<double> xs(npts), ys(npts, 0), zs(npts, 0);
        for (int i = 0; i < npts; ++i) xs[i] = i;
        b.value().local_pcs()["3d"] = Dataset({{"x", Array(xs)}, {"y", Array(ys)}, {"z", Array(zs)}});
        if (!prim.empty()) b.value().local_pcs()["truth"] = Dataset({{"prim_tid", Array(prim)}, {"prim_t", Array(pt)}});
        return b;
    }

    Cluster& add_cluster(Grouping& g, int ident)
    {
        Cluster& cl = g.make_child();
        cl.set_ident(ident);
        return cl;
    }

    IEnsembleVisitor::pointer make_visitor(const std::string& name, Configuration over = Configuration())
    {
        PluginManager::instance().add("WireCellClus");
        auto icfg = Factory::lookup<IConfigurable>("ClusteringTruthT0", name);
        auto cfg = icfg->default_configuration();
        for (const auto& key : over.getMemberNames()) cfg[key] = over[key];
        icfg->configure(cfg);
        return Factory::find_tn<IEnsembleVisitor>("ClusteringTruthT0:" + name);
    }
}

TEST_CASE("clustering truth t0: dominant primary by charge weight")
{
    Points::node_t root;
    auto& ens = *root.value.facade<Ensemble>();
    Grouping& g = ens.make_grouping("live");
    Cluster& c = add_cluster(g, 1);
    add_blob(c, 4, 400.0, {7, 7, 7, 7}, {10e3, 10e3, 10e3, 10e3});     // primary 7: 4 points x 100
    add_blob(c, 2, 1000.0, {9, 9}, {-50e3, -50e3});                     // primary 9: 2 points x 500 -> dominant
    make_visitor("dom")->visit(ens);
    CHECK(c.get_cluster_t0() == doctest::Approx(-50e3 * units::ns));
    CHECK(c.get_scalar<int>("flash", -1) == 0);
}

TEST_CASE("clustering truth t0: equal weights -> the smaller primary id")
{
    Points::node_t root;
    auto& ens = *root.value.facade<Ensemble>();
    Grouping& g = ens.make_grouping("live");
    Cluster& c = add_cluster(g, 1);
    add_blob(c, 2, 200.0, {12, 12}, {3e3, 3e3});
    add_blob(c, 2, 200.0, {5, 5}, {8e3, 8e3});
    make_visitor("tie")->visit(ens);
    CHECK(c.get_cluster_t0() == doctest::Approx(8e3 * units::ns));
}

TEST_CASE("clustering truth t0: untouched without labels or without a time")
{
    Points::node_t root;
    auto& ens = *root.value.facade<Ensemble>();
    Grouping& g = ens.make_grouping("live");
    Cluster& nolab = add_cluster(g, 1); add_blob(nolab, 3, 300.0);                                  // no truth cloud
    Cluster& ghost = add_cluster(g, 2); add_blob(ghost, 2, 200.0, {-1, -1}, {0.0, 0.0});            // only unlabelled points
    Cluster& notime = add_cluster(g, 3); add_blob(notime, 2, 200.0, {4, 4}, {NaN, NaN});            // primary without a row
    make_visitor("none")->visit(ens);
    for (Cluster* c : {&nolab, &ghost, &notime}) {
        CHECK(c->get_scalar<int>("flash", -1) == -1);
        CHECK(c->get_cluster_t0() == 0);
    }
}

TEST_CASE("clustering truth t0: the existing flash-t0 groups follow the true times")
{
    Points::node_t root;
    auto& ens = *root.value.facade<Ensemble>();
    Grouping& g = ens.make_grouping("live");
    Cluster& a = add_cluster(g, 1); add_blob(a, 2, 200.0, {3, 3}, {100.0, 100.0});        // one particle, two halves
    Cluster& b = add_cluster(g, 2); add_blob(b, 2, 200.0, {3, 3}, {100.0, 100.0});
    Cluster& c = add_cluster(g, 3); add_blob(c, 2, 200.0, {8, 8}, {5100.0, 5100.0});      // another particle, 5 us later
    Cluster& d = add_cluster(g, 4); add_blob(d, 2, 200.0);                                // no truth
    make_visitor("groups")->visit(ens);
    std::vector<Cluster*> cl{&a, &b, &c, &d};
    auto grp = assign_flash_t0_groups(cl, 1 * units::us);
    CHECK(grp.at(&a) == grp.at(&b));
    CHECK(grp.at(&a) != grp.at(&c));
    CHECK(grp.at(&d) != grp.at(&a));
    CHECK(grp.at(&d) != grp.at(&c));
}

TEST_CASE("clustering truth t0: time_offset and the default configuration")
{
    Points::node_t root;
    auto& ens = *root.value.facade<Ensemble>();
    Grouping& g = ens.make_grouping("live");
    Cluster& c = add_cluster(g, 1); add_blob(c, 2, 200.0, {3, 3}, {100.0, 100.0});
    Configuration over; over["time_offset"] = 2.0 * units::us; over["flash_mark"] = 5;
    make_visitor("off", over)->visit(ens);
    CHECK(c.get_cluster_t0() == doctest::Approx(100.0 + 2.0 * units::us));
    CHECK(c.get_scalar<int>("flash", -1) == 5);
    PluginManager::instance().add("WireCellClus");
    auto cfg = Factory::lookup<IConfigurable>("ClusteringTruthT0", "dflt")->default_configuration();
    CHECK(cfg["grouping"].asString() == "live");
    CHECK(cfg["truth_pc"].asString() == "truth");
    CHECK(cfg["flash_mark"].asInt() == 0);
    CHECK(cfg["time_offset"].asDouble() == 0.0);
}

TEST_CASE("clustering truth t0: every cluster carries the keys once one is set (pctree append)")
{
    Points::node_t root;
    auto& ens = *root.value.facade<Ensemble>();
    Grouping& g = ens.make_grouping("live");
    Cluster& lab = add_cluster(g, 1); add_blob(lab, 2, 200.0, {3, 3}, {100.0, 100.0});
    Cluster& nolab = add_cluster(g, 2); add_blob(nolab, 3, 300.0);                                 // no truth cloud
    make_visitor("keys")->visit(ens);
    for (Cluster* c : {&lab, &nolab}) {
        const auto& cs = c->local_pcs().at("cluster_scalar");
        CHECK(cs.has("cluster_t0"));
        CHECK(cs.has("flash"));
        CHECK(cs.has("matched_flash_gid"));
    }
    CHECK(nolab.get_cluster_t0() == 0);                       // the values it read before
    CHECK(nolab.get_scalar<int>("flash", -1) == -1);
    CHECK(lab.get_cluster_t0() == doctest::Approx(100.0));
    Dataset all = lab.local_pcs().at("cluster_scalar");       // as_tensors' append, in child order
    CHECK_NOTHROW(all.append(nolab.local_pcs().at("cluster_scalar")));
}

TEST_CASE("clustering truth t0: a merge after the visitor still appends with an untouched cluster (O305)")
{
    Points::node_t root;
    auto& ens = *root.value.facade<Ensemble>();
    Grouping& g = ens.make_grouping("live");
    Cluster& lab = add_cluster(g, 1); add_blob(lab, 2, 200.0, {3, 3}, {100.0, 100.0});
    Cluster& half = add_cluster(g, 2); add_blob(half, 3, 300.0);                                  // unlabelled
    Cluster& other = add_cluster(g, 3); add_blob(other, 4, 400.0);                                // unlabelled, not merged
    make_visitor("merge")->visit(ens);
    // merge lab + half (as cathode_connect would); `other` is no member of any edge
    cluster_connectivity_graph_t graph;
    auto live = g.children();
    for (size_t i = 0; i < live.size(); ++i) boost::add_vertex((int) i, graph);
    int il = -1, ih = -1;
    for (size_t i = 0; i < live.size(); ++i) { if (live[i] == &lab) il = (int) i; if (live[i] == &half) ih = (int) i; }
    REQUIRE(il >= 0); REQUIRE(ih >= 0);
    boost::add_edge(il, ih, graph);
    auto fresh = merge_clusters(graph, g);
    REQUIRE(fresh.size() == 1);
    Cluster* merged = fresh.at(0);
    CHECK(merged->get_scalar<int>("flash", -1) == 0);                    // the labelled member's flash
    CHECK(merged->get_cluster_t0() == doctest::Approx(100.0));
    CHECK(merged->get_scalar<int>("matched_flash_gid", 7) == -1);        // written by merge_clusters, value -1
    const auto& ms = merged->local_pcs().at("cluster_scalar");
    const auto& os = other.local_pcs().at("cluster_scalar");
    CHECK(os.has("matched_flash_gid"));                                  // rev c: absent -> the append below throws
    CHECK(other.get_scalar<int>("matched_flash_gid", 7) == -1);
    Dataset a = ms;
    CHECK_NOTHROW(a.append(os));                                         // merged first (rev c: "missing keys in append")
    Dataset b = os;
    CHECK_NOTHROW(b.append(ms));
    CHECK(b.has("matched_flash_gid"));                                   // and no key silently dropped
    CHECK(a.keys() == b.keys());
}

TEST_CASE("clustering truth t0: main_flag marks labelled clusters only, and only when on (O307)")
{
    for (bool on : {false, true}) {
        Points::node_t root;
        auto& ens = *root.value.facade<Ensemble>();
        Grouping& g = ens.make_grouping("live");
        Cluster& lab = add_cluster(g, 1); add_blob(lab, 2, 200.0, {3, 3}, {100.0, 100.0});
        Cluster& nolab = add_cluster(g, 2); add_blob(nolab, 3, 300.0);
        Cluster& notime = add_cluster(g, 3); add_blob(notime, 2, 200.0, {4, 4}, {NaN, NaN});
        Configuration over; over["main_flag"] = on;
        make_visitor(on ? "mainon" : "mainoff", over)->visit(ens);
        CHECK(lab.get_flag(Flags::main_cluster) == on);
        CHECK_FALSE(nolab.get_flag(Flags::main_cluster));
        CHECK_FALSE(notime.get_flag(Flags::main_cluster));
        CHECK(lab.get_scalar<int>("flash", -1) == 0);                   // t0 / flash as before
    }
    auto icfg = Factory::lookup<IConfigurable>("ClusteringTruthT0", "mainon");
    CHECK(icfg->default_configuration()["main_flag"].isBool());
}

TEST_CASE("clustering truth t0: no cluster set -> no keys added")
{
    Points::node_t root;
    auto& ens = *root.value.facade<Ensemble>();
    Grouping& g = ens.make_grouping("live");
    Cluster& nolab = add_cluster(g, 1); add_blob(nolab, 3, 300.0);
    make_visitor("nokeys")->visit(ens);
    const auto& lpcs = nolab.local_pcs();
    auto it = lpcs.find("cluster_scalar");
    CHECK((it == lpcs.end() || (!it->second.has("cluster_t0") && !it->second.has("flash") && !it->second.has("matched_flash_gid"))));
}

TEST_CASE("clustering truth t0: t0_only re-stages cluster_t0 after a membership change, no flash / main flag (O324)")
{
    Points::node_t root;
    auto& ens = *root.value.facade<Ensemble>();
    Grouping& g = ens.make_grouping("live");
    Cluster& c = add_cluster(g, 1);
    add_blob(c, 4, 400.0, {7, 7, 7, 7}, {10e3, 10e3, 10e3, 10e3});     // primary 7 (10 us), weight 4 x 100
    Cluster& u = add_cluster(g, 2); add_blob(u, 3, 300.0);              // unlabelled
    make_visitor("first")->visit(ens);                                  // the first pass: c -> 10 us, flash 0
    REQUIRE(c.get_cluster_t0() == doctest::Approx(10e3 * units::ns));
    u.set_cluster_t0(-777.0 * units::us);                               // a carried value on the unlabelled cluster
    add_blob(c, 2, 2000.0, {9, 9}, {-50e3, -50e3});                     // membership changes: primary 9 now dominates (2 x 1000)
    c.set_scalar<int>("flash", 5);                                      // a value the re-staging pass must not touch
    // default (t0_only off) on a fresh instance would also rewrite flash; t0_only must not
    make_visitor("restage", [] { Configuration o; o["t0_only"] = true; return o; }())->visit(ens);
    CHECK(c.get_cluster_t0() == doctest::Approx(-50e3 * units::ns));     // the final membership's primary
    CHECK(c.get_scalar<int>("flash", -1) == 5);                         // untouched
    CHECK_FALSE(c.get_flag(Flags::main_cluster));                       // untouched
    CHECK(u.get_cluster_t0() == doctest::Approx(-777.0 * units::us));   // unlabelled: keeps its carried t0
    // a cluster made after the first pass (no "flash" / "matched_flash_gid" keys): the O301 / O305 homogenization still
    // writes them, at the values every reader already reads (-1), so no reader's answer changes
    Cluster& n = add_cluster(g, 3); add_blob(n, 2, 200.0, {4, 4}, {3e3, 3e3});
    make_visitor("restage2", [] { Configuration o; o["t0_only"] = true; return o; }())->visit(ens);
    CHECK(n.get_cluster_t0() == doctest::Approx(3e3 * units::ns));
    CHECK(n.get_scalar<int>("flash", -2) == -1);
    CHECK(n.get_scalar<int>("matched_flash_gid", -2) == -1);
    CHECK(c.get_scalar<int>("flash", -1) == 5);                         // still untouched on a second re-staging
    auto icfg = Factory::lookup<IConfigurable>("ClusteringTruthT0", "restage_default");
    CHECK(icfg->default_configuration()["t0_only"].isBool());
    CHECK(icfg->default_configuration()["t0_only"].asBool() == false);
}
