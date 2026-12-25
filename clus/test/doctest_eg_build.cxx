// The external graph builder (EgBuild.h, pr_ml doc 117): its tools, small events made by hand, and the component that feeds it.
// The comparison with the frozen Python builder on real events is clus/test/check_eg_build.cxx.
#include "WireCellClus/ClusteringFuncs.h"
#include "WireCellClus/EgBuild.h"
#include "WireCellClus/ExternalGraph.h"
#include "WireCellClus/Facade.h"
#include "WireCellClus/IEnsembleVisitor.h"
#include "WireCellIface/IConfigurable.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/PluginManager.h"
#include "WireCellUtil/PointTree.h"
#include "WireCellUtil/doctest.h"

#include <algorithm>
#include <cstdio>
#include <fstream>
#include <random>

using namespace WireCell;
using namespace WireCell::Clus;

namespace {
    // points every 3 mm along the lines, each a bundle of five; edges to all points within 5 mm; one cluster
    Eg::Event event(const std::vector<std::pair<Eg::Vec3, Eg::Vec3>>& lines, const std::vector<int>& cls)
    {
        Eg::Event e;
        for (size_t l = 0; l < lines.size(); ++l) {
            const auto& [a, b] = lines[l];
            const int n = std::lround(Eg::dist(a, b) / 3);
            for (int i = 0; i <= n; ++i) {
                const auto c = a + (double(i) / n) * (b - a);
                for (const Eg::Vec3 d : {Eg::Vec3{0, 0, 0}, {0, 2, 0}, {0, -2, 0}, {0, 0, 2}, {0, 0, -2}}) {
                    e.X.push_back(c + d);
                    e.cls.push_back(cls[l]);
                    e.piece.push_back(static_cast<int>(l));
                }
            }
        }
        const size_t n = e.X.size();
        e.in.assign(n, 1);
        e.cluster.assign(n, 0);
        e.score.assign(n, 0);
        e.away.assign(n, 0.05f);
        e.q.assign(n, 1000);
        e.wpid.assign(n, 7);
        for (int k = 0; k < 3; ++k) {
            for (const auto& x : e.X) e.wire[k].push_back(std::lround(1000 + (k == 2 ? x.z : 0.5 * x.z + (k ? -0.87 : 0.87) * x.y) / 5));
        }
        for (const auto& [i, j] : Eg::Tree(e.X).pairs(5)) {
            e.a.push_back(i);
            e.b.push_back(j);
        }
        return e;
    }
    // a key point: the score falls off as the reference's target does
    void key(Eg::Event& e, const Eg::Vec3& p)
    {
        for (size_t i = 0; i < e.X.size(); ++i) {
            const double d = Eg::dist(e.X[i], p);
            e.score[i] = std::max(e.score[i], static_cast<float>(std::exp(-d * d / 50)));
        }
    }
    int near(const Eg::File& f, const Eg::Vec3& p, double r)
    {
        return std::count_if(f.vertices.begin(), f.vertices.end(), [&](const auto& v) { return Eg::dist(v.p, p) <= r; });
    }
}  // namespace

TEST_CASE("eg tools: lines, nearest points and quantiles")
{
    const Eg::Line l{{0, 0, 0}, {10, 0, 0}, {10, 5, 0}};
    CHECK(Eg::length(l) == 15);
    CHECK(Eg::arc(l) == std::vector<double>{0, 10, 15});
    const auto r = Eg::resample(l, 1.0);
    CHECK(r.size() == 16);
    CHECK(r.back() == l.back());
    const auto f = Eg::foot(l, {4, 3, 0});
    CHECK(f.d == 3);
    CHECK(f.s == 4);
    CHECK(Eg::foot(l, {20, -1, 0}).p == Eg::Vec3{10, 0, 0});

    std::mt19937 rng(7);
    std::uniform_int_distribution<int> u(0, 12);    // a coarse grid: many equal distances
    std::vector<Eg::Vec3> p(400);
    for (auto& x : p) x = {double(u(rng)), double(u(rng)), double(u(rng))};
    const Eg::Tree t(p);
    for (int k = 0; k < 200; ++k) {
        const Eg::Vec3 x{u(rng) + 0.5, double(u(rng)), double(u(rng))};
        size_t best = 0;
        std::vector<int> ball;
        for (size_t i = 0; i < p.size(); ++i) {
            if (Eg::dist(p[i], x) < Eg::dist(p[best], x)) best = i;
            if (Eg::dist(p[i], x) <= 3.5) ball.push_back(i);
        }
        CHECK(t.nearest(x).second == best);    // the lower number at a tie
        const double d = t.nearest(x).first;   // the search with a bound: min(bound, d) to the bit
        for (double bound : {0.0, 0.5 * d, d, std::nextafter(d, 0.0), std::nextafter(d, Eg::INF), 2 * d + 1, Eg::INF}) CHECK(t.nearest_within(x, bound) == std::min(bound, d));
        CHECK(t.ball(x, 3.5) == ball);
    }
    CHECK(Eg::Tree().nearest({0, 0, 0}).first == Eg::INF);
    CHECK(Eg::Tree().nearest_within({0, 0, 0}, 3.0) == 3.0);
    CHECK(Eg::quantile({4, 1, 3, 2}, 0.5) == 2.5);
}

TEST_CASE("eg tools: ways from a growing set of sources are those of a new search")
{
    std::mt19937 rng(11);
    std::uniform_int_distribution<int> node(0, 299), w(1, 3);    // whole numbers: many equally short ways
    std::vector<int> a, b;
    std::vector<double> c;
    for (int k = 0; k < 900; ++k) {
        const int i = node(rng), j = node(rng);
        if (i == j) continue;
        a.push_back(i);
        b.push_back(j);
        c.push_back(w(rng));
    }
    const Eg::Links g(300, a, b, c);
    Eg::Reach r(g);
    std::vector<int> all;
    for (int round = 0; round < 6; ++round) {
        std::vector<int> add{node(rng), node(rng)};
        all.insert(all.end(), add.begin(), add.end());
        r.add(add);
        const auto s = Eg::shortest(g, all);
        CHECK(r.d == s.d);
        for (int v = 0; v < 300; ++v) {
            if (std::isfinite(s.d[v])) CHECK(r.walk(v) == Eg::walk(s.from, v));
        }
    }
    CHECK_THROWS_AS(Eg::Reach(Eg::Links(2, {0}, {1}, {0.0})), ValueError);
}

TEST_CASE("eg build: one track between two key points")
{
    auto e = event({{{0, 0, 0}, {300, 0, 0}}}, {1});
    key(e, {0, 0, 0});
    key(e, {300, 0, 0});
    const auto f = Eg::build(e);
    REQUIRE(f.vertices.size() == 2);
    REQUIRE(f.segments.size() == 1);
    CHECK(f.segments[0].track);
    CHECK(f.clumps.empty());
    CHECK(near(f, {0, 0, 0}, 3) == 1);
    CHECK(near(f, {300, 0, 0}, 3) == 1);
    CHECK(Eg::length(f.segments[0].pts) == doctest::Approx(300).epsilon(0.02));
    CHECK(f.vertices[0].fit.empty());    // one leg: nothing to fit
}

TEST_CASE("eg build: three tracks from one vertex, which is marked for the fit")
{
    auto e = event({{{0, 0, 0}, {240, 0, 0}}, {{0, 0, 0}, {-120, 208, 0}}, {{0, 0, 0}, {-120, -208, 0}}}, {1, 1, 1});
    for (const Eg::Vec3 p : {Eg::Vec3{0, 0, 0}, {240, 0, 0}, {-120, 208, 0}, {-120, -208, 0}}) key(e, p);
    const auto f = Eg::build(e);
    REQUIRE(f.vertices.size() == 4);
    REQUIRE(f.segments.size() == 3);
    int marked = 0;
    for (const auto& v : f.vertices) {
        if (v.fit.empty()) continue;
        ++marked;
        CHECK(Eg::dist(v.p, {0, 0, 0}) < 4);
        CHECK(v.fit == std::vector<int>{0, 1, 2});
    }
    CHECK(marked == 1);

    // the file: the toolkit's reader takes it and finds the same graph
    const std::string name = "doctest_eg_build_graph.json";
    std::ofstream(name) << Eg::to_json(f);
    const auto g = PR::read_external_graph(name);
    std::remove(name.c_str());
    REQUIRE(g.vertices.size() == 4);
    REQUIRE(g.segments.size() == 3);
    for (size_t i = 0; i < 4; ++i) {
        CHECK(g.vertices[i].p.x() == f.vertices[i].p.x);
        CHECK(g.vertices[i].fit == f.vertices[i].fit);
    }
    for (size_t i = 0; i < 3; ++i) CHECK(g.segments[i].pts.size() == f.segments[i].pts.size());
}

TEST_CASE("eg build: free track ends are marked, short tracks, objects, shared and closed ones are not")
{
    Eg::File f;
    for (const Eg::Vec3 p : {Eg::Vec3{0, 0, 0}, {100, 0, 0}, {0, 100, 0}, {0, 0, 20}, {-50, 0, 0}, {300, 0, 0}}) f.vertices.push_back({p, {}, false});
    auto seg = [&](int a, int b, bool track) { f.segments.push_back({a, b, {f.vertices[a].p, f.vertices[b].p}, track}); };
    seg(0, 1, true);
    seg(0, 2, false);
    seg(0, 3, true);
    seg(4, 0, true);
    f.segments.push_back({5, 5, {{300, 0, 0}, {340, 40, 0}, {340, 0, 0}, {300, 0, 0}}, true});
    CHECK(Eg::to_json(f).find("hold") == std::string::npos);
    Eg::mark_hold(f);
    std::vector<int> held;
    for (size_t i = 0; i < f.vertices.size(); ++i) {
        if (f.vertices[i].hold) held.push_back(i);
    }
    CHECK(held == std::vector<int>{1, 4});
    CHECK(Eg::to_json(f).find("{\"id\": 1, \"p\": [100.0, 0.0, 0.0], \"hold\": true}") != std::string::npos);
}

TEST_CASE("eg build: with a tie width the graph depends neither on the order of the points nor on their last digits")
{
    // a strip of points on a lattice: many ends and ways of equal length
    std::vector<std::pair<Eg::Vec3, Eg::Vec3>> lines;
    for (int k = 0; k < 6; ++k) lines.push_back({{0, 5.0 * k, 0}, {300, 5.0 * k, 0}});
    auto e = event(lines, std::vector<int>(lines.size(), 1));
    std::fill(e.piece.begin(), e.piece.end(), 0);
    key(e, {150, 12, 0});
    std::mt19937 rng(5);
    std::uniform_real_distribution<double> u(-1e-5, 1e-5);
    std::vector<int> o(e.X.size());
    for (size_t i = 0; i < o.size(); ++i) o[i] = static_cast<int>(i);
    auto farthest = [](const Eg::File& a, const Eg::File& b) {    // of a's points from b's lines
        Eg::Line l;
        for (const auto& s : b.segments) {
            for (const auto& x : Eg::resample(s.pts, 0.1)) l.push_back(x);
        }
        const Eg::Tree t(l);
        double d = 0;
        for (const auto& s : a.segments) {
            for (const auto& x : s.pts) d = std::max(d, t.nearest(x).first);
        }
        return d;
    };
    const Eg::Steady steady{1e-3, true};
    const auto base = Eg::build(e, steady);
    REQUIRE(!base.segments.empty());
    double today = 0;
    for (int round = 0; round < 5; ++round) {
        std::shuffle(o.begin(), o.end(), rng);
        std::vector<int> to(o.size());
        for (size_t i = 0; i < o.size(); ++i) to[o[i]] = static_cast<int>(i);
        Eg::Event r;
        for (int i : o) {
            r.X.push_back(e.X[i] + Eg::Vec3{u(rng), u(rng), u(rng)});
            r.in.push_back(e.in[i]);
            r.cluster.push_back(e.cluster[i]);
            r.cls.push_back(e.cls[i]);
            r.piece.push_back(e.piece[i]);
            r.score.push_back(e.score[i]);
            r.away.push_back(e.away[i]);
            r.q.push_back(e.q[i]);
            r.wpid.push_back(e.wpid[i]);
            for (int k = 0; k < 3; ++k) r.wire[k].push_back(e.wire[k][i]);
        }
        for (size_t k = 0; k < e.a.size(); ++k) {
            r.a.push_back(to[e.b[k]]);
            r.b.push_back(to[e.a[k]]);
        }
        const auto f = Eg::build(r, steady);
        CHECK(f.segments.size() == base.segments.size());
        CHECK(f.vertices.size() == base.vertices.size());
        CHECK(farthest(f, base) < 0.11);    // the lines are sampled every 0.1 mm
        CHECK(farthest(base, f) < 0.11);
        today = std::max(today, farthest(Eg::build(r), Eg::build(e)));
    }
    CHECK(today > 1);    // what the switch is for
    CHECK(Eg::tie() == 0);
    CHECK(Eg::to_json(Eg::build(e, Eg::Steady{})) == Eg::to_json(Eg::build(e)));
    CHECK_THROWS_AS(Eg::build(e, Eg::Steady{-1, false}), ValueError);
}

TEST_CASE("eg build: a large shower without a start gets side branches only with body_any")
{
    // a slab of shower points on a lattice of 5 mm, 400 x 200 mm, one piece
    auto slab = [](bool start) {
        std::vector<std::pair<Eg::Vec3, Eg::Vec3>> lines;
        for (int k = 0; k <= 40; ++k) lines.push_back({{0, 5.0 * k, 0}, {400, 5.0 * k, 0}});
        auto e = event(lines, std::vector<int>(lines.size(), 3));
        std::fill(e.piece.begin(), e.piece.end(), 0);
        std::fill(e.away.begin(), e.away.end(), 1.0f);
        if (start) key(e, {0, 100, 0});
        return e;
    };
    auto worst = [](const Eg::Event& e, const Eg::File& f) {    // the farthest a point lies from a line
        Eg::Line l;
        for (const auto& s : f.segments) {
            for (const auto& x : Eg::resample(s.pts, 1)) l.push_back(x);
        }
        REQUIRE(!l.empty());
        const Eg::Tree t(l);
        double w = 0;
        for (const auto& x : e.X) w = std::max(w, t.nearest(x).first);
        return w;
    };
    const auto e = slab(false), s = slab(true);
    const int n = static_cast<int>(e.X.size());
    Eg::Steady off{1e-3, true}, on{1e-3, true}, large{1e-3, true};
    CHECK(off.body_any == 0);
    on.body_any = n;
    large.body_any = n + 1;
    const auto a = Eg::build(e, off), b = Eg::build(e, on);
    CHECK(worst(e, a) > 100);    // one short line
    CHECK(worst(e, b) < 100);
    CHECK(b.segments.size() > a.segments.size());
    CHECK(Eg::to_json(Eg::build(e, large)) == Eg::to_json(a));    // the part is too small
    CHECK(Eg::to_json(Eg::build(s, on)) == Eg::to_json(Eg::build(s, off)));    // with a start: as before
}

TEST_CASE("eg build: with body_follow the side branches of large showers start near the network's track line, or near a track")
{
    // a shower: a trunk along x, a bar that leaves it, and beyond the bar's end stray points far from the network's track line
    std::vector<std::pair<Eg::Vec3, Eg::Vec3>> lines{{{0, 0, 0}, {300, 0, 0}}, {{150, 0, 0}, {150, 150, 0}}, {{150, 150, 0}, {150, 190, 0}}};
    auto shower = [&](bool track) {
        auto l = lines;
        if (track) l.push_back({{60, 200, 0}, {240, 200, 0}});   // a track 10 mm from the last stray point
        std::vector<int> cls(l.size(), 3);
        if (track) cls.back() = 1;
        auto e = event(l, cls);
        for (size_t i = 0; i < e.X.size(); ++i) {
            const bool t = track && e.X[i].y > 195;
            e.piece[i] = t ? 1 : 0;
            e.away[i] = !t && e.X[i].y > 150 ? 1.0f : 0.05f;
        }
        key(e, {0, 0, 0});
        return e;
    };
    auto top = [](const Eg::File& f) {
        double y = 0;
        for (const auto& s : f.segments) {
            if (s.track) continue;
            for (const auto& x : s.pts) y = std::max(y, x.y);
        }
        return y;
    };
    const auto e = shower(false), t = shower(true);
    const int n = static_cast<int>(e.X.size());
    Eg::Steady off{1e-3, true}, on{1e-3, true}, large{1e-3, true};
    CHECK(off.body_follow == 0);
    on.body_follow = n / 2;
    large.body_follow = 10 * n;
    CHECK(top(Eg::build(e, off)) > 180);    // the branch starts at the farthest point
    CHECK(top(Eg::build(e, on)) > 130);     // the bar still has its branch ...
    CHECK(top(Eg::build(e, on)) < 160);     // ... which starts where the network sees its line
    CHECK(top(Eg::build(t, on)) > 180);     // near a track also a stray point starts one
    CHECK(Eg::to_json(Eg::build(e, large)) == Eg::to_json(Eg::build(e, off)));    // a small part stays as it is
}

TEST_CASE("eg build: points outside the graph take no part, an empty event gives an empty graph")
{
    auto e = event({{{0, 0, 0}, {300, 0, 0}}}, {1});
    key(e, {0, 0, 0});
    std::fill(e.in.begin(), e.in.end(), 0);
    CHECK(Eg::build(e).segments.empty());
    CHECK(Eg::build(Eg::Event()).vertices.empty());
}

TEST_CASE("eg build: a point without a piece, or a piece over two clusters, is refused")
{
    auto e = event({{{0, 0, 0}, {60, 0, 0}}}, {1});
    auto f = e;
    f.piece[7] = -1;
    CHECK_THROWS_AS(Eg::pieces(f), ValueError);
    f = e;
    f.cluster[7] = 1;
    CHECK_THROWS_AS(Eg::pieces(f), ValueError);
}

TEST_CASE("eg build: the component reads the clouds of the clusters and writes the builder's graph")
{
    auto e = event({{{0, 0, 0}, {240, 0, 0}}, {{0, 0, 0}, {-120, 208, 0}}, {{0, 0, 0}, {-120, -208, 0}}}, {1, 1, 1});
    for (const Eg::Vec3 p : {Eg::Vec3{0, 0, 0}, {240, 0, 0}, {-120, 208, 0}, {-120, -208, 0}}) key(e, p);

    PointCloud::Tree::Points::node_t root;
    auto& ensemble = *root.value.facade<Facade::Ensemble>();
    auto& grouping = ensemble.make_grouping("live");
    grouping.make_child();    // a cluster without a graph comes first
    auto& cluster = grouping.make_child();
    std::vector<double> x, y, z;
    for (const auto& p : e.X) {
        x.push_back(p.x);
        y.push_back(p.y);
        z.push_back(p.z);
    }
    PointCloud::Dataset pc, ml, ed;
    pc.add("x", PointCloud::Array(x));
    pc.add("y", PointCloud::Array(y));
    pc.add("z", PointCloud::Array(z));
    pc.add("wpid", PointCloud::Array(e.wpid));
    pc.add("uwire_index", PointCloud::Array(e.wire[0]));
    pc.add("vwire_index", PointCloud::Array(e.wire[1]));
    pc.add("wwire_index", PointCloud::Array(e.wire[2]));
    ml.add("cls", PointCloud::Array(e.cls));
    ml.add("piece", PointCloud::Array(e.piece));
    ml.add("kp_score", PointCloud::Array(std::vector<double>(e.score.begin(), e.score.end())));
    ml.add("kp_dist", PointCloud::Array(std::vector<double>(e.away.begin(), e.away.end())));
    ml.add("q", PointCloud::Array(e.q));
    ed.add("src", PointCloud::Array(e.a));
    ed.add("dst", PointCloud::Array(e.b));
    cluster.local_pcs().emplace("graph_pc", pc);
    cluster.local_pcs().emplace("graph_edges", ed);

    PluginManager::instance().add("WireCellClus");
    const std::string name = "doctest_eg_build_component.json";
    auto icfg = Factory::lookup<IConfigurable>("ClusteringEgBuild", "test");
    auto cfg = icfg->default_configuration();
    CHECK_THROWS_AS(icfg->configure(cfg), ValueError);    // no output file
    cfg["output"] = name;
    icfg->configure(cfg);
    auto visitor = Factory::find_tn<IEnsembleVisitor>("ClusteringEgBuild:test");
    CHECK_THROWS_AS(visitor->visit(ensemble), ValueError);    // the network has not run
    cluster.local_pcs().emplace("mlpr", ml);
    visitor->visit(ensemble);
    std::ifstream in(name);
    const std::string text((std::istreambuf_iterator<char>(in)), {});
    std::remove(name.c_str());
    CHECK(text == Eg::to_json(Eg::build(e)) + "\n");
}
