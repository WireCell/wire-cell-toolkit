// StopMarks (pr_ml doc 123, O1189; d123_STOPMARKS_RULES_r2, section 4): seams and distances worked out by hand, on the areas of the two ProtoDUNEs.
#include "WireCellClus/StopMarks.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/doctest.h"

#include <cmath>
#include <vector>

using namespace WireCell;
using namespace WireCell::Clus;
using StopMarks::Area;
using StopMarks::Box2;
using StopMarks::Point2;

TEST_CASE("stop marks: the seams of the two ProtoDUNEs")
{
    const auto hd = StopMarks::seams({{0, {{76.1, 2.3}, {6060, 2302.4}}}, {2, {{76.1, 2322.9}, {6060, 4623}}}});
    REQUIRE(hd.size() == 1);
    CHECK(hd[0].low == Point2{76.1, 2302.4});
    CHECK(hd[0].high == Point2{6060, 2322.9});

    // one drift side of ProtoDUNE-VD: four anodes of two faces
    std::vector<Area> vd;
    for (int a = 0; a < 4; ++a) {
        const double z0 = a % 2 ? 1497.8 : 8.1, z1 = a % 2 ? 2984.4 : 1495.2;
        vd.push_back({a, a < 2 ? Box2{{-1684.9, z0}, {-6.1, z1}} : Box2{{6.1, z0}, {1684.9, z1}}});
        vd.push_back({a, a < 2 ? Box2{{-3363.9, z0}, {-1685.1, z1}} : Box2{{1685.1, z0}, {3363.9, z1}}});
    }
    const auto s = StopMarks::seams(vd);
    CHECK(s.size() == 6);    // four pieces along z = 1496, two along y = 0
    int y0 = 0, z1496 = 0;
    for (const auto& b : s) {
        y0 += b.low[0] == -6.1 && b.high[0] == 6.1;
        z1496 += b.low[1] == 1495.2 && b.high[1] == 1497.8;
    }
    CHECK(y0 == 2);
    CHECK(z1496 == 4);
    CHECK(StopMarks::nearest({-1685, 700}, s) == doctest::Approx(795.2));    // the line inside one anode is no seam: the next one is ...
    CHECK(StopMarks::nearest({-100, 700}, s) == doctest::Approx(93.9));       // ... the one at z = 1496, or here that at y = 0
    CHECK(StopMarks::nearest({0, 700}, s) == 0);                             // inside
    CHECK(StopMarks::nearest({16.1, 700}, s) == doctest::Approx(10));         // beside
    CHECK(StopMarks::nearest({-3373.9, 1497}, s) == doctest::Approx(10));     // at the end of one
    CHECK(StopMarks::nearest({-3366.9, 1501.8}, s) == doctest::Approx(5));    // over its corner
}

TEST_CASE("stop marks: who is a neighbour")
{
    CHECK(StopMarks::seams({}).empty());
    CHECK(StopMarks::seams({{0, {{0, 0}, {10, 10}}}}).empty());                                 // one area alone
    CHECK(StopMarks::nearest({5, 5}, std::vector<Box2>{}) == -1);
    CHECK(StopMarks::seams({{0, {{0, 0}, {10, 10}}}, {0, {{12, 0}, {20, 10}}}}).empty());    // of the same anode
    CHECK(StopMarks::seams({{0, {{0, 0}, {10, 10}}}, {1, {{12, 11}, {20, 20}}}}).empty());    // they share nothing
    CHECK(StopMarks::seams({{0, {{0, 0}, {10, 10}}}, {1, {{9, 0}, {20, 10}}}}).empty());      // they overlap
    const auto touch = StopMarks::seams({{0, {{0, 0}, {10, 10}}}, {1, {{10, 4}, {20, 20}}}});     // they touch: a line
    REQUIRE(touch.size() == 1);
    CHECK(touch[0].low == Point2{10, 4});
    CHECK(touch[0].high == Point2{10, 10});
    CHECK(StopMarks::seams({{0, {{0, 0}, {10, 10}}}, {1, {{30, 0}, {40, 10}}}, {2, {{12, 2}, {28, 3}}}}).size() == 2);    // a third one between: only with it
}

TEST_CASE("stop marks: the distance to a dead area")
{
    const std::vector<Point2> corners{{0, 0}, {100, 100}, {100, 0}, {0, 100}};    // a square, in no order
    CHECK(StopMarks::distance({50, 50}, corners) == 0);
    CHECK(StopMarks::distance({1, 99}, corners) == 0);
    CHECK(StopMarks::distance({100, 50}, corners) == doctest::Approx(0));    // on its border
    CHECK(StopMarks::distance({110, 50}, corners) == doctest::Approx(10));
    CHECK(StopMarks::distance({103, 104}, corners) == doctest::Approx(5));
    CHECK(StopMarks::distance({5, 8}, std::vector<Point2>{{0, 0}, {5, 5}, {10, 0}}) == doctest::Approx(3));    // over the tip of a triangle
    CHECK(StopMarks::distance({50, 7}, std::vector<Point2>{{0, 0}, {100, 0}}) == doctest::Approx(7));         // two corners: a line
    CHECK(StopMarks::distance({50, 0}, std::vector<Point2>{{0, 0}, {100, 0}}) == doctest::Approx(0));
    CHECK(StopMarks::distance({50, 7}, std::vector<Point2>{{0, 0}, {100, 0}, {40, 0}}) == doctest::Approx(7));    // three in a row
    CHECK(StopMarks::distance({120, 0}, std::vector<Point2>{{0, 0}, {100, 0}, {40, 0}}) == doctest::Approx(20));
    CHECK(StopMarks::distance({3, 4}, std::vector<Point2>{{0, 0}}) == doctest::Approx(5));
    CHECK_THROWS_AS(StopMarks::distance({0, 0}, std::vector<Point2>{}), ValueError);
    CHECK(StopMarks::nearest({110, 50}, std::vector<std::vector<Point2>>{{{0, 0}}, corners}) == doctest::Approx(10));
    CHECK(StopMarks::nearest({110, 50}, std::vector<std::vector<Point2>>{}) == -1);
}
