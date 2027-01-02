// FurtherMarks (pr_ml doc 123, O1160): cells, gap and miss of made-up interactions, worked out by hand.
#include "WireCellClus/FurtherMarks.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/doctest.h"

#include <algorithm>
#include <cmath>
#include <random>

using namespace WireCell;
using namespace WireCell::Clus;
using FurtherMarks::Point3;

TEST_CASE("further marks: the cells are the first points of their boxes, piece by piece")
{
    const std::vector<Point3> x{{1, 1, 1}, {9, 9, 9}, {-1, 1, 1}, {11, 1, 1}, {2, 2, 2}, {3, 3, 3}, {4, 4, 4}, {5, 5, 5}};
    const auto c = FurtherMarks::cells(x, {3, 3, 3, 3, 1, -1, 0, 0}, {0, 0, 0, 0, 0, 0, 2, -1});
    REQUIRE(c.size() == 2);
    CHECK(c.at(0) == std::vector<Point3>{{2, 2, 2}, {1, 1, 1}, {-1, 1, 1}, {11, 1, 1}});    // another piece in the same box has its own; pieces in order
    CHECK(c.at(2) == std::vector<Point3>{{4, 4, 4}});
    CHECK(FurtherMarks::cells({{.1, 0, 0}}, {0}, {0}).at(0)[0][0] == static_cast<double>(.1f));
    CHECK_THROWS_AS(FurtherMarks::cells(x, {0}, {0}), ValueError);
    CHECK(FurtherMarks::cells({}, {}, {}).empty());
}

TEST_CASE("further marks: the gap is the smallest distance of two cells")
{
    CHECK(FurtherMarks::gap({{0, 0, 0}, {0, 0, 100}}, {{3, 4, 100}, {500, 0, 0}}) == doctest::Approx(5));
    CHECK(FurtherMarks::gap({{1, 2, 3}}, {{1, 2, 3}}) == 0);
    CHECK_THROWS_AS(FurtherMarks::gap({}, {{1, 2, 3}}), ValueError);
    CHECK_THROWS_AS(FurtherMarks::gap({{1, 2, 3}}, {}), ValueError);
    std::mt19937 draw(123);    // against all pairs
    for (int t = 0; t < 50; ++t) {
        const auto cloud = [&](int n, double at) {
            std::vector<Point3> v;
            for (int i = 0; i < n; ++i) v.push_back({at + draw() % 300, double(draw() % 300), double(draw() % 20) * 10});    // many at the same z
            return v;
        };
        const auto a = cloud(1 + t, 0), b = cloud(60 - t, t * 10);
        double best = HUGE_VAL;
        for (const auto& p : a) {
            for (const auto& q : b) best = std::min(best, std::sqrt((p[0] - q[0]) * (p[0] - q[0]) + (p[1] - q[1]) * (p[1] - q[1]) + (p[2] - q[2]) * (p[2] - q[2])));
        }
        CHECK(FurtherMarks::gap(a, b) == doctest::Approx(best));
        CHECK(FurtherMarks::gap(b, a) == doctest::Approx(best));
    }
}

TEST_CASE("further marks: how far the axis passes the first start")
{
    std::vector<Point3> line;
    for (int i = 0; i < 20; ++i) line.push_back({10. * i, 0, 100});
    CHECK(FurtherMarks::miss(line, {-500, 7, 100}) == doctest::Approx(7));
    CHECK(FurtherMarks::miss(line, {900, 0, 100}) == doctest::Approx(0));    // it points back
    CHECK(FurtherMarks::miss({{0, 0, 100}}, {3, 4, 100}) == doctest::Approx(5));
    CHECK_THROWS_AS(FurtherMarks::miss({}, {0, 0, 0}), ValueError);
}
