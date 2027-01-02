// ClusteringParticleTree (pr_ml doc 123, O1139, step 17): the component around steps 8 to 16, with stand-in networks that write down what they
// are asked.  Which interactions go to which networks, finer pieces, the table and the points, refusals.
#include "WireCellAux/SimpleTensor.h"
#include "WireCellAux/SimpleTensorSet.h"
#include "WireCellClus/Facade.h"
#include "WireCellClus/IEnsembleVisitor.h"
#include "WireCellClus/ParticleTable.h"
#include "WireCellClus/ParticleTree.h"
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
#include <map>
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

namespace treenets {
    /// One question: numbers of pieces, rows, interactions
    struct Asked {
        size_t pieces{0}, rows{0};
        int64_t interactions{0};
    };
    std::map<std::string, std::vector<Asked>> asked;
    bool short_answer = false;
    ITensorSet::pointer answer(const ITensorSet::pointer& input, const std::string& who, size_t kind_of_row, int want, int link)
    {
        const auto& in = *input->tensors();
        const size_t rows = in[kind_of_row]->shape().at(0);
        asked[who].push_back({in[0]->shape().at(0), rows, *reinterpret_cast<const int64_t*>(in.back()->data())});
        const auto* ck = reinterpret_cast<const int64_t*>(in[kind_of_row]->data());
        std::vector<float> sp, sl;
        for (size_t r = 0; r < rows; ++r) {
            sp.push_back(ck[r] == want ? 20 : 0);
            for (int k = 0; k < ParticleTree::kNumLinks; ++k) sl.push_back(k == link ? 20 : 0);
        }
        const size_t n = rows - (short_answer ? 1 : 0);
        return std::make_shared<Aux::SimpleTensorSet>(0, Configuration(), std::make_shared<ITensor::vector>(ITensor::vector{std::make_shared<Aux::SimpleTensor>(ITensor::shape_t{n}, sp.data()),
                                                                                                                         std::make_shared<Aux::SimpleTensor>(ITensor::shape_t{n, size_t(ParticleTree::kNumLinks)}, sl.data())}));
    }
    /// says yes to every link of two pieces
    class Yes : public ITensorForward {
      public:
        virtual ITensorSet::pointer forward(const ITensorSet::pointer& input) const
        {
            const size_t n = input->tensors()->at(2)->shape().at(0);
            std::vector<float> s(n + 1, 0.99f);
            return std::make_shared<Aux::SimpleTensorSet>(0, Configuration(), std::make_shared<ITensor::vector>(ITensor::vector{std::make_shared<Aux::SimpleTensor>(ITensor::shape_t{n}, s.data())}));
        }
    };
    /// everything starts at the start
    class First : public ITensorForward {
      public:
        virtual ITensorSet::pointer forward(const ITensorSet::pointer& input) const
        {
            REQUIRE(input->tensors()->size() == 12);
            return answer(input, "first", 8, 0, ParticleTree::kPrimary);
        }
    };
    class Second : public ITensorForward {
      public:
        virtual ITensorSet::pointer forward(const ITensorSet::pointer& input) const
        {
            REQUIRE(input->tensors()->size() == 7);
            return answer(input, "second", 5, 0, ParticleTree::kNeutron);
        }
    };
    /// everything comes from nothing that was seen
    class Fallback : public ITensorForward {
      public:
        virtual ITensorSet::pointer forward(const ITensorSet::pointer& input) const
        {
            REQUIRE(input->tensors()->size() == 12);
            return answer(input, "fallback", 8, 1, ParticleTree::kFar);
        }
    };
}  // namespace treenets
WIRECELL_FACTORY(DoctestTreeYes, treenets::Yes, WireCell::ITensorForward)
WIRECELL_FACTORY(DoctestTreeFirst, treenets::First, WireCell::ITensorForward)
WIRECELL_FACTORY(DoctestTreeSecond, treenets::Second, WireCell::ITensorForward)
WIRECELL_FACTORY(DoctestTreeFallback, treenets::Fallback, WireCell::ITensorForward)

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
    // loose cluster without a flash, which is not in the graph.  ClusteringInteractions, with a network that always says yes, makes three groups.
    const Places kA = row({500, 0, 0}, 2), kB = row({500, 10, 0}, 1), kC = row({500, 1000, 0}, 2), kLoose{{500, 500, 500}, {503, 503, 503}, {506, 506, 506}};
    // a clump of 300 mm with the flash of the first two lines; dense enough that parts of 25 mm keep more than the least number of points
    Places clump()
    {
        Places p;
        for (int i = 0; i < 61; ++i) {
            for (int k = 0; k < 4; ++k) p.push_back({500.0 + k % 2, 300.0 + k / 2, -5.0 * i});
        }
        return p;
    }
    const Places kClumpPoints = clump();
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
            in_graph(add(*live, 16, 5 * t, 3), kClumpPoints);
        }
    };

    struct File {
        std::string name;
        File(const std::string& n, const Json::Value& v) : name("doctest_particle_tree_" + n + ".json") { Persist::dump(name, v); }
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
        Json::Value c;
        c["id"] = 0;
        c["type"] = "shower";
        for (const auto& x : kClumpPoints) {
            Json::Value q;
            for (double v : x) q.append(v);
            c["pts"].append(q);
        }
        g["clumps"].append(c);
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
        c["graph"] = file;
        return c;
    }
    Configuration networks(const std::string& file)
    {
        auto c = settings(file);
        c["first"] = "DoctestTreeFirst";
        c["second"] = "DoctestTreeSecond";
        c["fallback"] = "DoctestTreeFallback";
        return c;
    }
    IEnsembleVisitor::pointer component(const std::string& type, const std::string& name, const Configuration& change)
    {
        PluginManager::instance().add("WireCellClus");
        make_DoctestTreeYes_factory();
        make_DoctestTreeFirst_factory();
        make_DoctestTreeSecond_factory();
        make_DoctestTreeFallback_factory();
        for (const std::string n : {"Yes", "First", "Second", "Fallback"}) Factory::lookup<ITensorForward>("DoctestTree" + n);
        auto c = Factory::lookup<IConfigurable>(type, "doctest_" + name);
        auto cfg = c->default_configuration();
        for (const auto& key : change.getMemberNames()) cfg[key] = change[key];
        c->configure(cfg);
        return Factory::find_tn<IEnsembleVisitor>(type + ":doctest_" + name);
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
    /// group of the interaction that cluster c lies in
    int group_of(const Event& e, size_t c) { return column<int>(e.live->children()[c]->get_pc("ia_points"), "group").front(); }

    /// ClusteringInteractions' results, and a start for the interaction of the first cluster
    void interactions(Event& e, const std::string& name, const std::string& file)
    {
        auto cfg = settings(file);
        cfg["strictness"] = 0.0;
        cfg["links"].append("DoctestTreeYes");
        component("ClusteringInteractions", name, cfg)->visit(*e.ensemble);
        REQUIRE(group_of(e, 0) == group_of(e, 2));
        REQUIRE(group_of(e, 0) == group_of(e, 4));
    }
    void start(Event& e, int group, std::array<double, 3> at)
    {
        e.live->local_pcs()["ia_starts"] = Dataset({{"group", Array(std::vector<int>{group})}, {"found", Array(std::vector<int>{1})}, {"x", Array(std::vector<double>{at[0]})}, {"y", Array(std::vector<double>{at[1]})}, {"z", Array(std::vector<double>{at[2]})}});
    }
    struct Clean {
        Clean() { treenets::asked.clear(); }
        ~Clean() { treenets::short_answer = false; }
    };
}  // namespace

TEST_CASE("clustering particle tree: an interaction with a start gets two passes, the others the fallback")
{
    Clean clean;
    File g("both", graph());
    Event e;
    interactions(e, "tree_both", g.name);
    start(e, group_of(e, 0), {500, 0, 0});
    component("ClusteringParticleTree", "both", networks(g.name))->visit(*e.ensemble);

    // two lines, and the clump of 300 mm: halved to 75 mm, as it is far from the start
    REQUIRE(treenets::asked["first"].size() == 1);
    CHECK(treenets::asked["first"][0].pieces == 6);
    CHECK(treenets::asked["first"][0].interactions == 1);
    REQUIRE(treenets::asked["second"].size() == 1);
    CHECK(treenets::asked["second"][0].pieces == 6);    // nothing is joined by "same"
    CHECK(treenets::asked["second"][0].interactions == 1);
    REQUIRE(treenets::asked["fallback"].size() == 1);
    CHECK(treenets::asked["fallback"][0].pieces == 2);
    CHECK(treenets::asked["fallback"][0].interactions == 2);

    const auto rows = ParticleTable::load(*e.live);
    REQUIRE(rows.size() == 8);
    const auto old_group = column<int>(e.live->get_pc("ia_pieces"), "group");
    const auto old_q = column<double>(e.live->get_pc("ia_pieces"), "q");
    std::vector<double> q(old_q.size(), 0);
    for (size_t i = 0; i < rows.size(); ++i) {
        const auto& r = rows[i];
        CHECK(r.piece == int(i));
        CHECK(r.chain == (i < 6 ? 1 : 0));
        CHECK(r.group == old_group.at(r.old));
        CHECK((r.group == group_of(e, 0)) == (r.chain == 1));
        q.at(r.old) += r.q;
        if (r.chain) {
            CHECK(r.parent1 == ParticleTree::kStart);
            CHECK(r.link1 == ParticleTree::kPrimary);
            CHECK(r.parent == ParticleTree::kStart);
            CHECK(r.link == ParticleTree::kNeutron);    // the second network's word
        }
        else {
            CHECK(r.parent == ParticleTree::kNone);
            CHECK(r.link == ParticleTree::kFar);
            CHECK(r.parent1 == r.parent);
            CHECK(r.link1 == r.link);
        }
    }
    for (size_t i = 0; i < q.size(); ++i) CHECK(q[i] == doctest::Approx(old_q[i]));

    // every point in a piece that came from its old one
    std::vector<int> points(rows.size(), 0);
    for (size_t c = 0; c < 5; ++c) {
        const auto& cluster = *e.live->children()[c];
        const auto p = column<int>(cluster.get_pc("pf_points"), "piece"), o = column<int>(cluster.get_pc("ia_points"), "piece");
        REQUIRE(p.size() == o.size());
        for (size_t i = 0; i < p.size(); ++i) {
            CHECK(rows.at(p[i]).old == o[i]);
            ++points[p[i]];
        }
    }
    for (int n : points) CHECK(n > 0);
}

TEST_CASE("clustering particle tree: near the start the pieces are finer")
{
    Clean clean;
    File g("near", graph());
    Event e;
    interactions(e, "tree_near", g.name);
    start(e, group_of(e, 0), {500, 300, -150});    // in the middle of the clump
    component("ClusteringParticleTree", "near", networks(g.name))->visit(*e.ensemble);
    const size_t n = treenets::asked["first"].at(0).pieces;
    CHECK(n > 2 + 300 / 25);    // 300 mm in parts of at most 25 mm, and the two lines
    CHECK(n < 2 + 2 * 300 / 12);
    CHECK(treenets::asked["fallback"].at(0).pieces == 2);    // the others stay as they were
}

TEST_CASE("clustering particle tree: an entry point reaches the networks, but not the finer cut")
{
    Clean clean;
    File g("entry", graph());
    std::map<int, size_t> pieces;
    for (int finer : {-1, 0, 1}) {    // -1: no such column
        treenets::asked.clear();
        Event e;
        interactions(e, "tree_entry", g.name);
        start(e, group_of(e, 0), {500, 300, -150});    // in the middle of the clump
        if (finer >= 0) e.live->local_pcs()["ia_starts"].add("finer", Array(std::vector<int>{finer}));
        component("ClusteringParticleTree", "entry", networks(g.name))->visit(*e.ensemble);
        REQUIRE(treenets::asked["first"].size() == 1);    // the two passes in any case
        CHECK(treenets::asked["second"].size() == 1);
        CHECK(treenets::asked["fallback"].at(0).pieces == 2);
        pieces[finer] = treenets::asked["first"][0].pieces;
    }
    CHECK(pieces[0] == 6);    // as with a start far from the clump
    CHECK(pieces[1] > 2 + 300 / 25);
    CHECK(pieces[1] == pieces[-1]);

    Event e;    // a column of another type
    interactions(e, "tree_entry", g.name);
    start(e, group_of(e, 0), {500, 300, -150});
    e.live->local_pcs()["ia_starts"].add("finer", Array(std::vector<double>{0}));
    CHECK_THROWS_AS(component("ClusteringParticleTree", "entry", networks(g.name))->visit(*e.ensemble), ValueError);
}

TEST_CASE("clustering particle tree: the finer cut stands at the place that the table names")
{
    Clean clean;
    File g("lower", graph());
    const auto pieces = [&](std::array<double, 3> at, int cut, std::array<double, 3> place) {
        treenets::asked.clear();
        Event e;
        interactions(e, "tree_lower", g.name);
        start(e, group_of(e, 0), at);
        auto& ds = e.live->local_pcs()["ia_starts"];
        ds.add("finer", Array(std::vector<int>{0}));
        ds.add("cut", Array(std::vector<int>{cut}));
        for (int k = 0; k < 3; ++k) ds.add(std::string("cut_") + "xyz"[k], Array(std::vector<double>{place[k]}));
        component("ClusteringParticleTree", "lower", networks(g.name))->visit(*e.ensemble);
        return treenets::asked["first"].at(0).pieces;
    };
    const std::array<double, 3> clump{500, 300, -150}, far{5000, 3000, 2000};
    CHECK(pieces(far, 1, clump) > 2 + 300 / 25);    // the start is far away, the lower end lies in the clump
    CHECK(pieces(clump, 1, far) == 6);              // the start in the clump makes no finer pieces
    CHECK(pieces(far, 0, clump) == 6);              // an interaction without a place
}

TEST_CASE("clustering particle tree: without any start")
{
    Clean clean;
    File g("none", graph());
    auto only = networks(g.name);
    only.removeMember("first");
    only.removeMember("second");
    for (const auto& cfg : {networks(g.name), only}) {
        treenets::asked.clear();
        Event e;
        interactions(e, "tree_none", g.name);
        component("ClusteringParticleTree", "none", cfg)->visit(*e.ensemble);
        CHECK(treenets::asked.count("first") == 0);
        CHECK(treenets::asked["fallback"].at(0).interactions == 3);
        const auto rows = ParticleTable::load(*e.live);
        CHECK(rows.size() == column<int>(e.live->get_pc("ia_pieces"), "group").size());
        for (const auto& r : rows) {
            CHECK(r.chain == 0);
            CHECK(r.old == r.piece);
        }
    }
    Event e;    // ClusteringInteractions did not run
    component("ClusteringParticleTree", "none", only)->visit(*e.ensemble);
    CHECK(!e.live->has_pc("pf_pieces"));
}

TEST_CASE("clustering particle tree: refusals")
{
    Clean clean;
    File g("refuse", graph());
    const auto good = networks(g.name);
    for (const char* key : {"fallback", "second", "first", "graph"}) {
        auto cfg = good;
        cfg[key] = "";
        CHECK_THROWS_AS(component("ClusteringParticleTree", "refuse", cfg), ValueError);
    }
    Event e;
    interactions(e, "tree_refuse", g.name);
    start(e, 99, {500, 0, 0});    // no such interaction
    CHECK_THROWS_AS(component("ClusteringParticleTree", "refuse", good)->visit(*e.ensemble), ValueError);
    start(e, group_of(e, 0), {500, 0, 0});
    auto only = good;
    only["first"] = only["second"] = "";
    CHECK_THROWS_AS(component("ClusteringParticleTree", "refuse", only)->visit(*e.ensemble), ValueError);
    treenets::short_answer = true;
    CHECK_THROWS_AS(component("ClusteringParticleTree", "refuse", good)->visit(*e.ensemble), RuntimeError);
    treenets::short_answer = false;
    auto& points = e.live->children()[0]->local_pcs()["ia_points"];    // other pieces than those made here
    auto piece = column<int>(points, "piece");
    ++piece[3];
    points.erase("piece");
    points.add("piece", Array(piece));
    CHECK_THROWS_AS(component("ClusteringParticleTree", "refuse", good)->visit(*e.ensemble), ValueError);
}
