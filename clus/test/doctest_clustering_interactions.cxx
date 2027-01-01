// ClusteringInteractions (pr_ml doc 123, O1139, step 17): the component around InterPieces and InterGroups, with a stand-in network that
// gives every link the same score.  Order of the points, frames, times of clusters, the two results, refusals.
#include "WireCellAux/SimpleTensor.h"
#include "WireCellAux/SimpleTensorSet.h"
#include "WireCellClus/Facade.h"
#include "WireCellClus/IEnsembleVisitor.h"
#include "WireCellIface/IConfigurable.h"
#include "WireCellIface/ITensorForward.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/Persist.h"
#include "WireCellUtil/PluginManager.h"
#include "WireCellUtil/PointTree.h"
#include "WireCellUtil/Units.h"
#include "WireCellUtil/doctest.h"

#include <array>
#include <cstdio>
#include <set>
#include <string>
#include <vector>

using namespace WireCell;
using namespace WireCell::PointCloud;
using namespace WireCell::PointCloud::Tree;
using namespace WireCell::Clus;
using namespace WireCell::Clus::Facade;
using fa_float_t = WireCell::Clus::Facade::float_t;
using fa_int_t = WireCell::Clus::Facade::int_t;

namespace samescore {
    float score = 0.99f;
    bool short_answer = false;
    class Network : public ITensorForward {
      public:
        virtual ITensorSet::pointer forward(const ITensorSet::pointer& input) const
        {
            const auto& in = *input->tensors();
            REQUIRE(in.size() == 4);
            CHECK(in[0]->shape().at(1) == 36);
            CHECK(in[1]->shape().at(1) == 28);
            const size_t n = in[2]->shape().at(0) - (short_answer ? 1 : 0);
            std::vector<float> s(n + 1, score);
            return std::make_shared<Aux::SimpleTensorSet>(0, Configuration(), std::make_shared<ITensor::vector>(ITensor::vector{std::make_shared<Aux::SimpleTensor>(ITensor::shape_t{n}, s.data())}));
        }
    };
}  // namespace samescore
WIRECELL_FACTORY(DoctestSameScore, samescore::Network, WireCell::ITensorForward)

namespace {
    constexpr double kShift = 40;    // mm, corrected x minus raw x
    const int kWpid = WirePlaneId(kAllLayers, 0, 0).ident();
    using Places = std::vector<std::array<double, 3>>;    // corrected
    Places row(std::array<double, 3> at, int axis)
    {
        Places p;
        for (int i = 0; i < 20; ++i, at[axis] += 10) p.push_back(at);
        return p;
    }
    std::vector<double> one(const Places& p, int k, double add = 0)
    {
        std::vector<double> v;
        for (const auto& x : p) v.push_back(x[k] + add);
        return v;
    }

    Cluster& add(Grouping& g, int ident, double time, int flash)
    {
        Cluster& c = g.make_child();
        c.set_ident(ident);
        c.set_cluster_id(ident);
        c.set_cluster_t0(time);
        c.set_scalar<int>("matched_flash_gid", flash);
        return c;
    }
    void in_graph(Cluster& c, const Places& p)
    {
        c.local_pcs()["graph_pc"] = Dataset({{"x", Array(one(p, 0))}, {"x_raw", Array(one(p, 0, -kShift))}, {"y", Array(one(p, 1))}, {"z", Array(one(p, 2))}, {"wpid", Array(std::vector<int>(p.size(), kWpid))}});
        c.local_pcs()["mlpr"] = Dataset({{"q", Array(std::vector<double>(p.size(), 1000.0))}});
    }
    void outside(Cluster& c, const Places& p)
    {
        Blob& b = c.make_child();
        const std::vector<fa_int_t> zero{0};
        const std::vector<fa_float_t> nought{0};
        Dataset scalar({{"charge", Array(std::vector<fa_float_t>{fa_float_t(500 * p.size())})}, {"center_x", Array(nought)}, {"center_y", Array(nought)}, {"center_z", Array(nought)},
                        {"wpid", Array(std::vector<fa_int_t>{kWpid})}, {"npoints", Array(std::vector<fa_int_t>{fa_int_t(p.size())})}});
        for (const std::string k : {"slice_index_min", "slice_index_max", "u_wire_index_min", "u_wire_index_max", "v_wire_index_min", "v_wire_index_max", "w_wire_index_min", "w_wire_index_max", "max_wire_interval",
                                    "min_wire_interval", "max_wire_type", "min_wire_type"}) scalar.add(k, Array(zero));
        b.value().local_pcs()["scalar"] = scalar;
        b.value().local_pcs()["3d"] = Dataset({{"x", Array(one(p, 0, -kShift))}, {"x_t0cor", Array(one(p, 0))}, {"y", Array(one(p, 1))}, {"z", Array(one(p, 2))}});
    }

    // Two lines that meet at a vertex, in two clusters of one flash; a third line far away with another flash; and between them in the tree a
    // loose cluster without a flash, which is not in the graph.
    const Places kA = row({500, 0, 0}, 2), kB = row({500, 10, 0}, 1), kC = row({500, 1000, 0}, 2), kLoose{{500, 500, 500}, {503, 503, 503}, {506, 506, 506}};
    struct Event {
        Points::node_t root;
        Ensemble* ensemble{nullptr};
        Grouping* live{nullptr};
        explicit Event(bool timed = true)
        {
            ensemble = root.value.facade<Ensemble>();
            live = &ensemble->make_grouping("live");
            const double t = timed ? units::us : 0;
            in_graph(add(*live, 11, 5 * t, 3), kA);
            auto& loose = add(*live, 12, 0, -1);
            if (timed) loose.set_scalar<int>("no_flash", 1);
            outside(loose, kLoose);
            in_graph(add(*live, 13, 5 * t, 3), kB);
            in_graph(add(*live, 14, 500 * t, 4), kC);
            add(*live, 15, 5 * t, 3);    // no point at all
        }
    };

    struct File {
        std::string name;
        File(const std::string& n, const Json::Value& v) : name("doctest_interactions_" + n + ".json") { Persist::dump(name, v); }
        ~File() { std::remove(name.c_str()); }
    };
    Json::Value graph()
    {
        Json::Value g;
        for (const char* k : {"clumps", "segments", "trunks", "bodies"}) g[k] = Json::arrayValue;
        int id = 0;
        const int ends[3][2] = {{0, 1}, {0, 2}, {3, 4}};
        for (const auto* p : {&kA, &kB, &kC}) {
            Json::Value s;
            s["id"] = 7 + id;
            s["type"] = "track";
            s["v"].append(ends[id][0]);
            s["v"].append(ends[id][1]);
            for (const auto& x : *p) {
                Json::Value q;
                for (double v : x) q.append(v);
                s["pts"].append(q);
            }
            g["segments"].append(s);
            ++id;
        }
        return g;
    }

    Configuration settings(const std::string& file)
    {
        Configuration c, v, f;
        v["anode_x"] = 0.0;
        v["cathode_x"] = 2000.0 * units::mm;
        v["drift_sign"] = 1;
        f.append(0);
        f.append(0);
        v["faces"].append(f);
        c["volumes"].append(v);
        c["strictness"] = 0.0;
        c["graph"] = file;
        for (const std::string n : {"a", "b", "c"}) c["links"].append("DoctestSameScore:" + n);
        return c;
    }
    IEnsembleVisitor::pointer component(const std::string& name, const Configuration& change)
    {
        PluginManager::instance().add("WireCellClus");
        make_DoctestSameScore_factory();
        for (const std::string n : {"a", "b", "c"}) Factory::lookup<ITensorForward>("DoctestSameScore", n);
        auto c = Factory::lookup<IConfigurable>("ClusteringInteractions", "doctest_" + name);
        auto cfg = c->default_configuration();
        for (const auto& key : change.getMemberNames()) cfg[key] = change[key];
        c->configure(cfg);
        return Factory::find_tn<IEnsembleVisitor>("ClusteringInteractions:doctest_" + name);
    }
    template <class T>
    std::vector<T> column(const Dataset& ds, const std::string& key)
    {
        const auto a = ds.get(key);
        REQUIRE(a);
        REQUIRE(a->is_type<T>());
        const auto v = a->elements<T>();
        return {v.begin(), v.end()};
    }
    std::vector<int> groups(const Event& e)    // of the four clusters with points, each in one group
    {
        std::vector<int> out;
        for (size_t c = 0; c < 4; ++c) {
            const auto g = column<int>(e.live->children()[c]->get_pc("ia_points"), "group");
            for (int x : g) CHECK(x == g.front());
            out.push_back(g.front());
        }
        return out;
    }
    struct Score {    // the network's answer for one test
        explicit Score(float s) { samescore::score = s; }
        ~Score() { samescore::score = 0.99f; samescore::short_answer = false; }
    };
}  // namespace

TEST_CASE("clustering interactions: clouds and table")
{
    Score yes(0.99f);
    File g("table", graph());
    Event e;
    component("table", settings(g.name))->visit(*e.ensemble);
    const auto& clusters = e.live->children();

    // rows as in graph_pc, or the blob's points; x in the corrected frame
    const Places* places[4] = {&kA, &kLoose, &kB, &kC};
    for (size_t c = 0; c < 4; ++c) {
        const auto& pc = clusters[c]->get_pc("ia_points");
        CHECK(column<double>(pc, "x") == one(*places[c], 0));
        CHECK(column<double>(pc, "y") == one(*places[c], 1));
        CHECK(column<double>(pc, "z") == one(*places[c], 2));
    }
    CHECK(!clusters[4]->has_pc("ia_points"));

    const auto& table = e.live->get_pc("ia_pieces");
    const auto group = column<int>(table, "group"), kind = column<int>(table, "kind"), volume = column<int>(table, "volume"), line = column<int>(table, "line");
    const auto q = column<double>(table, "q");
    REQUIRE(group.size() == 4);
    CHECK(volume == std::vector<int>(4, 0));
    for (size_t c = 0; c < 4; ++c) {
        const auto& pc = clusters[c]->get_pc("ia_points");
        const auto p = column<int>(pc, "piece"), pg = column<int>(pc, "group");
        for (size_t i = 0; i < p.size(); ++i) {
            CHECK(p[i] == p[0]);
            CHECK(pg[i] == group.at(p[i]));
        }
        CHECK(kind.at(p[0]) == (c == 1 ? 2 : 0));
        CHECK(line.at(p[0]) == std::vector<int>{7, -1, 8, 9}[c]);
        CHECK(q.at(p[0]) == doctest::Approx(c == 1 ? 1500.0 : 20000.0));
    }
}

TEST_CASE("clustering interactions: only clusters of one time share a group")
{
    File g("time", graph());
    {
        Score yes(0.99f);
        Event e;
        component("time", settings(g.name))->visit(*e.ensemble);
        const auto o = groups(e);
        CHECK(o[0] == o[2]);    // one flash
        CHECK(o[3] != o[0]);    // another flash
        CHECK(o[1] != o[0]);    // none: alone, although the network says yes, and although ClusteringNoFlashT0 put it at time 0
        CHECK(o[1] != o[3]);
    }
    {
        Score no(0.01f);
        Event e;
        component("time", settings(g.name))->visit(*e.ensemble);
        const auto o = groups(e);
        CHECK(std::set<int>(o.begin(), o.end()).size() == 4);
    }
}

TEST_CASE("clustering interactions: times from a file")
{
    Score yes(0.99f);
    File g("file", graph());
    Json::Value t;
    for (const char* c : {"11", "13", "14"}) t[c] = 7.0;
    t["12"] = 90.0;
    File f("times", t);
    auto cfg = settings(g.name);
    cfg["cluster_times"] = f.name;
    {
        Event e(false);
        component("file", cfg)->visit(*e.ensemble);
        const auto o = groups(e);
        CHECK(o[0] == o[2]);
        CHECK(o[0] == o[3]);
        CHECK(o[1] != o[0]);
        CHECK(column<double>(e.live->children()[0]->get_pc("ia_points"), "x") == one(kA, 0));    // the file moves nothing
    }
    {
        Event e(true);    // the clusters carry times of their own
        CHECK_THROWS_AS(component("file", cfg)->visit(*e.ensemble), ValueError);
    }
    t.removeMember("12");
    File less("times_less", t);
    cfg["cluster_times"] = less.name;
    Event e(false);
    CHECK_THROWS_AS(component("file", cfg)->visit(*e.ensemble), ValueError);
}

TEST_CASE("clustering interactions: refusals, and events with nothing in them")
{
    File g("refuse", graph());
    const auto good = settings(g.name);
    for (const char* key : {"graph", "links", "volumes", "strictness"}) {
        auto cfg = good;
        cfg[key] = std::string(key) == "graph" ? Configuration("") : Configuration(Json::nullValue);
        CHECK_THROWS_AS(component("refuse", cfg), ValueError);
    }
    auto twice = good;
    twice["volumes"].append(twice["volumes"][0]);
    CHECK_THROWS_AS(component("refuse", twice), ValueError);

    {    // a face that is in no volume
        auto cfg = good;
        cfg["volumes"][0]["faces"][0][0] = 1;
        Event e;
        CHECK_THROWS_AS(component("refuse", cfg)->visit(*e.ensemble), ValueError);
    }
    {    // a graph file without trunks and bodies
        auto j = graph();
        j.removeMember("trunks");
        File f("no_trunks", j);
        Event e;
        CHECK_THROWS_AS(component("refuse", settings(f.name))->visit(*e.ensemble), ValueError);
    }
    {    // the network's points are missing
        Event e;
        e.live->children()[0]->local_pcs().erase("mlpr");
        CHECK_THROWS_AS(component("refuse", good)->visit(*e.ensemble), ValueError);
    }
    {    // fewer answers than links
        Score one(0.99f);
        samescore::short_answer = true;
        Event e;
        CHECK_THROWS_AS(component("refuse", good)->visit(*e.ensemble), RuntimeError);
    }
    {    // no point at all: no result, no stop
        Points::node_t root;
        auto* ens = root.value.facade<Ensemble>();
        auto& live = ens->make_grouping("live");
        add(live, 1, 0, -1);
        component("refuse", good)->visit(*ens);
        CHECK(!live.has_pc("ia_pieces"));
    }
    {    // one piece, no link: the network is not asked
        Points::node_t root;
        auto* ens = root.value.facade<Ensemble>();
        auto& live = ens->make_grouping("live");
        outside(add(live, 1, 0, -1), kLoose);
        Json::Value empty;
        for (const char* k : {"clumps", "segments", "trunks", "bodies"}) empty[k] = Json::arrayValue;
        File f("empty", empty);
        component("refuse", settings(f.name))->visit(*ens);
        CHECK(column<int>(live.get_pc("ia_pieces"), "group") == std::vector<int>{0});
        CHECK(column<int>(live.children()[0]->get_pc("ia_points"), "group") == std::vector<int>{0, 0, 0});
    }
}
