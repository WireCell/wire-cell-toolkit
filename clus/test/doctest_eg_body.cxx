// Trunks and dense cores of showers beside the lines of the external graph (EgBody.h, pr_ml doc 109).
#include "WireCellClus/EgBody.h"
#include "WireCellClus/EgTools.h"
#include "WireCellClus/ExternalGraph.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/doctest.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <numeric>
#include <random>
#include <set>

using namespace WireCell;
using namespace WireCell::Clus;

namespace {
    // a shower along z: a thin stem of 150 mm, then a block of 60 x 60 x 200 mm full of points, and a thin tail; edges within 6 mm
    Eg::Event shower()
    {
        Eg::Event e;
        auto rod = [&](double z0, double z1) {
            for (double z = z0; z <= z1; z += 3) {
                for (const auto& [x, y] : {std::pair<double, double>{0, 0}, {2, 0}, {-2, 0}, {0, 2}, {0, -2}}) e.X.push_back({x, y, z});
            }
        };
        rod(0, 147);
        for (double z = 150; z <= 350; z += 4) {
            for (double x = -30; x <= 30; x += 4) {
                for (double y = -30; y <= 30; y += 4) e.X.push_back({x, y, z});
            }
        }
        rod(353, 500);
        const size_t n = e.X.size();
        e.in.assign(n, 1);
        e.cls.assign(n, 3);
        e.piece.assign(n, 0);
        e.cluster.assign(n, 5);
        e.score.assign(n, 0);
        e.away.assign(n, 0.5f);
        e.q.assign(n, 1000);
        e.wpid.assign(n, 7);
        for (int k = 0; k < 3; ++k) {
            for (const auto& x : e.X) e.wire[k].push_back(std::lround(1000 + (k == 2 ? x.z : 0.5 * x.z + (k ? -0.87 : 0.87) * x.y) / 5));
        }
        for (const auto& [i, j] : Eg::Tree(e.X).pairs(6)) {
            e.a.push_back(i);
            e.b.push_back(j);
        }
        for (size_t i = 0; i < n; ++i) e.score[i] = static_cast<float>(std::exp(-Eg::dot(e.X[i], e.X[i]) / 50));
        return e;
    }
}  // namespace

TEST_CASE("eg body: the shape of a charge")
{
    // a rod along (0, 3, 4) / 5 with 10 mm to both sides, a heavier second half
    const Eg::Vec3 u{0, 0.6, 0.8}, v{1, 0, 0};
    std::vector<Eg::Vec3> X;
    std::vector<double> q;
    for (int i = 0; i <= 100; ++i) {
        for (double w : {-10.0, 10.0}) {
            X.push_back(static_cast<double>(i) * u + w * v);
            q.push_back(i < 50 ? 1 : 3);
        }
    }
    const Eg::Vec3 before{0, 0, 0}, behind{0, 100, 100};
    const auto a = Eg::shape(X, q, &before), b = Eg::shape(X, q, &behind), c = Eg::shape(X, q, nullptr);
    CHECK(Eg::dist(a.axis, u) < 1e-9);
    CHECK(Eg::dist(b.axis, -1.0 * u) < 1e-9);
    CHECK(Eg::dist(c.axis, u) < 1e-9);
    CHECK(a.width == doctest::Approx(10));
    CHECK(a.length == doctest::Approx(98).epsilon(0.02));    // without the outer 1 % of the charge at each end
    CHECK(Eg::dist(a.start, u) < 1.5);
    CHECK(a.profile.size() == 5);
    CHECK(std::accumulate(a.profile.begin(), a.profile.end(), 0.0) == doctest::Approx(std::accumulate(q.begin(), q.end(), 0.0)));
    CHECK(a.profile.front() < 0.5 * a.profile.back());
    CHECK_THROWS_AS(Eg::shape(X, std::vector<double>(X.size(), 0.0), nullptr), ValueError);
    CHECK_THROWS_AS(Eg::shape(X, {1.0}, nullptr), ValueError);
}

TEST_CASE("eg body: a shower's trunk and its dense core")
{
    const auto e = shower();
    Eg::Steady st{1e-3, true, 1000};
    Eg::Made made;
    const auto f = Eg::build(e, st, made);
    CHECK(Eg::to_json(f) == Eg::to_json(Eg::build(e, st)));
    Eg::CoreRule rule;
    CHECK(rule.cells == 0);
    CHECK_THROWS_AS(Eg::showers(made, st, f, rule), ValueError);
    rule.cells = 150;    // a thin rod fills about 60 cells within 30 mm, the block several hundred
    const auto s = Eg::showers(made, st, f, rule);

    REQUIRE(s.trunks.size() == 1);
    const auto& t = s.trunks[0];
    CHECK(t.found);
    CHECK(t.cluster == 5);
    CHECK(t.points == static_cast<int>(e.X.size()));
    CHECK(Eg::norm(t.start) < 6);
    CHECK(t.direction.z > 0.98);
    REQUIRE(!t.segments.empty());
    for (size_t i = 1; i < t.segments.size(); ++i) CHECK(f.segments[t.segments[i - 1]].pts.back().z <= f.segments[t.segments[i]].pts.back().z + 1);
    if (t.length > 160) CHECK(t.clean > 0);

    REQUIRE(s.bodies.size() == 1);
    const auto& b = s.bodies[0];
    CHECK(b.cluster == 5);
    CHECK(b.trunk == 0);
    size_t block = 0, in = 0;
    for (const auto& x : e.X) block += x.z >= 150 && x.z <= 350;
    for (int i : b.points) in += e.X[i].z >= 150 && e.X[i].z <= 350;
    CHECK(in > 0.7 * block);                       // its corners are less full
    CHECK(b.points.size() - in < 0.05 * block);    // hardly anything of the rods
    const std::set<int> trunk(t.segments.begin(), t.segments.end()), inside(b.segments.begin(), b.segments.end());
    for (size_t k = 0; k < f.segments.size(); ++k) {
        const auto P = Eg::resample(f.segments[k].pts, 1.0);
        size_t n = 0;
        for (const auto& x : P) n += x.z > 160 && x.z < 340 && std::abs(x.x) < 20 && std::abs(x.y) < 20;
        if (trunk.count(k)) CHECK(!inside.count(k));
        else if (n > 0.9 * P.size()) CHECK(inside.count(k));
        else if (n == 0 && P.back().z > 400) CHECK(!inside.count(k));
    }

    // not on a larger demand, and the same whatever the order of the points
    rule.part = static_cast<int>(e.X.size()) + 1;
    const auto none = Eg::showers(made, st, f, rule);
    CHECK(none.bodies.empty());
    CHECK(none.trunks.size() == 1);
    CHECK(none.trunks[0].clean == -1);
    rule.part = 1000;
    std::vector<int> o(e.X.size()), at(o.size());
    std::iota(o.begin(), o.end(), 0);
    std::shuffle(o.begin(), o.end(), std::mt19937(3));
    for (size_t i = 0; i < o.size(); ++i) at[o[i]] = static_cast<int>(i);
    auto m = e;
    for (size_t i = 0; i < o.size(); ++i) {
        m.X[i] = e.X[o[i]];
        m.score[i] = e.score[o[i]];
        for (int k = 0; k < 3; ++k) m.wire[k][i] = e.wire[k][o[i]];
    }
    for (auto& x : m.a) x = at[x];
    for (auto& x : m.b) x = at[x];
    Eg::Made other;
    const auto g = Eg::build(m, st, other);
    CHECK(Eg::to_json(g) == Eg::to_json(f));
    auto h = Eg::showers(other, st, g, rule);
    REQUIRE(h.bodies.size() == 1);
    for (int& i : h.bodies[0].points) i = o[i];
    std::sort(h.bodies[0].points.begin(), h.bodies[0].points.end());
    CHECK(Eg::to_json(g, h) == Eg::to_json(f, s));

    // in the file: today's text, then the two new keys; the fit's reader takes it
    const std::string plain = Eg::to_json(f), text = Eg::to_json(f, s);
    CHECK(text.compare(0, plain.size() - 1, plain, 0, plain.size() - 1) == 0);
    CHECK(text.find("\"bodies\": [{\"id\": 1, \"cluster\": 5, \"trunk\": 1, ") != std::string::npos);
    CHECK(text.find("\"trunks\": [{\"id\": 1, \"cluster\": 5, \"body\": 1, ") != std::string::npos);
    const std::string name = "doctest_eg_body.json";
    std::ofstream(name) << text << "\n";
    CHECK(PR::read_external_graph(name).segments.size() == f.segments.size());
    std::remove(name.c_str());
}
