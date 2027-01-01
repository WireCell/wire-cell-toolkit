// FitValues (pr_ml doc 123, O1139): small cases worked out by hand, and the order among places at equal distance.
#include "WireCellClus/FitValues.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/doctest.h"

#include <cmath>
#include <limits>

using namespace WireCell::Clus;
using namespace WireCell::Clus::FitValues;

namespace {
    Line line(int id, std::vector<Point3> p)
    {
        Line l;
        l.id = id;
        l.ends = {0, 1};
        l.points = std::move(p);
        return l;
    }
    /// fit points every 5 mm along z at x = off, with a charge that grows
    Segment along(int64_t id, double off, double length, double y = 0)
    {
        Segment s;
        s.id = id;
        for (double z = 0; z <= length; z += 5) {
            s.points.push_back({off, y, z});
            s.dqdx.push_back(1000 + z);
            s.chi2.push_back(1);
        }
        return s;
    }
    enum { nFit, lenMm, dqMed, dqA, dqB, dqIqr, chi2Med, distMed, reliable, inTrunk, order, inBody, tkHere, tkFound, tkLen, tkCore, tkAx, tkSx = 19, tkQ1 = 22 };
    Trunk trunk(int id, std::vector<int> lines, Point3 start, double length)
    {
        Trunk t;
        t.id = id;
        t.lines = std::move(lines);
        t.start = start;
        t.axis = {0, 0, 1};
        t.found = true;
        t.length = length;
        t.to_core = -1;
        return t;
    }
}  // namespace

TEST_CASE("fit values: a segment of the table goes to its line, the others to the nearest free one")
{
    const std::vector<Line> lines{line(7, {{0, 0, 0}, {0, 0, 100}}), line(3, {{0, 20, 0}, {0, 20, 100}}), line(5, {{0, 500, 0}, {0, 500, 100}})};
    // segment 1 lies on line 7 but the table says 3; segment 2 lies nearer to 3, which is taken
    const std::vector<Segment> s{along(1, 1, 100), along(2, 1, 100, 15)};
    auto m = match_lines(s, {{1, 3, 1, 0, 0, -1}}, lines);
    CHECK(m[0].segment == 1);
    CHECK(m[0].how == kDistance);
    CHECK(m[1].segment == 0);
    CHECK(m[1].how == kTable);
    CHECK(m[2].segment == -1);
    CHECK(m[2].how == kNoFit);
    // without the table both would like line 7 or 3: the best pair first
    m = match_lines(s, {}, lines);
    CHECK(m[0].segment == 0);
    CHECK(m[1].segment == 1);
    // too far: the sum of both mean distances is above 120 mm
    CHECK(match_lines({along(1, 61, 100)}, {}, {lines[0]})[0].segment == -1);
    CHECK(match_lines({along(1, 59, 100)}, {}, {lines[0]})[0].segment == 0);
    CHECK_THROWS_AS(match_lines(s, {{1, 3, 1, 0, 0, -1}, {2, 3, 1, 0, 1, -1}}, lines), WireCell::ValueError);
}

TEST_CASE("fit values: the values of a piece")
{
    const std::vector<Line> lines{line(4, {{0, 0, 0}, {0, 0, 100}}), line(9, {{0, 300, 0}})};
    const auto f = line_fits({along(1, 2, 100)}, {{1, 4, 0, 6, 2, -1}}, lines);
    REQUIRE(f.size() == 2);
    CHECK(f[0].length == doctest::Approx(100));
    CHECK(f[0].arc.size() == 21);
    CHECK(f[0].distance[3] == doctest::Approx(2.23606797749979));    // the nearest place is at 14 or 16 mm
    CHECK(f[1].how == kNoFit);
    CHECK(f[1].length == 0);
    // two pieces of one line, as a drift volume cuts it; a clump; a line of one point without a fit
    const auto v = piece_values({{4, {0, 60}}, {4, {60, 100}}, {}, {9, {0, 0}}}, f, {}, lines, {});
    const auto& a = v.pieces[0];
    CHECK(a[nFit] == 13);
    CHECK(a[lenMm] == 60);
    CHECK(a[dqMed] == 1030);
    CHECK(a[dqA] == doctest::Approx(1015));      // 0 to 30 mm; the place at 30 is exactly at the end
    CHECK(a[dqB] == doctest::Approx(1045));
    CHECK(a[dqIqr] == doctest::Approx(30));
    CHECK(a[chi2Med] == 1);
    CHECK(a[reliable] == 0);
    CHECK(a[inTrunk] == 1);
    CHECK(a[order] == 2);
    CHECK(a[inBody] == 0);
    CHECK(a[tkHere] == 0);
    CHECK(std::isnan(a[tkLen]));
    CHECK(v.pieces[1][nFit] == 9);
    for (float x : v.pieces[2]) CHECK(std::isnan(x));
    CHECK(v.pieces[3][nFit] == 0);
    CHECK(std::isnan(v.pieces[3][dqMed]));
    CHECK(std::isnan(v.pieces[3][reliable]));
    CHECK(v.pieces[3][inTrunk] == 0);
}

TEST_CASE("fit values: trunks")
{
    const std::vector<Line> lines{line(4, {{0, 0, 0}, {0, 0, 100}})};
    const auto f = line_fits({along(1, 2, 100)}, {}, lines);
    const std::vector<Part> parts{{4, {0, 50}}, {4, {50, 100}}};
    Profile p;
    p.trunk = 11;
    p.found = true;
    p.start = {0, 0, 90};
    p.axis = {0, 0, -1};
    p.length = 40;
    p.to_core = 12;
    p.dqdx = {5, 6, -1, 0, 7, 8, 9, 1, 2, 3};
    // 11 starts on the second piece; 12 has no row in the fit and is longer; 13 is on a line without a piece; 14 starts on the first
    const std::vector<Trunk> t{trunk(11, {4}, {0, 0, 90}, 40), trunk(12, {4}, {1, 0, 95}, 60), trunk(13, {8}, {0, 0, 0}, 9), trunk(14, {4}, {0, 0, 1}, 5)};
    auto v = piece_values(parts, f, {p}, lines, {t[0], t[2], t[3]});
    CHECK(v.trunk_piece == std::vector<int>{1, -1, 0});
    const auto& a = v.pieces[1];
    CHECK(a[tkHere] == 1);
    CHECK(a[tkLen] == 40);
    CHECK(a[tkCore] == 12);
    CHECK(a[tkAx + 2] == -1);
    CHECK(a[tkSx + 2] == 90);
    CHECK(a[tkQ1] == 5);
    CHECK(std::isnan(a[tkQ1 + 2]));
    CHECK(std::isnan(a[tkQ1 + 3]));
    CHECK(a[tkQ1 + 9] == 3);
    CHECK(v.pieces[0][tkLen] == 5);
    CHECK(std::isnan(v.pieces[0][tkCore]));
    // two trunks on one piece: the longer one's values, whatever the order
    for (bool first : {true, false}) {
        v = piece_values(parts, f, {p}, lines, first ? std::vector<Trunk>{t[0], t[1]} : std::vector<Trunk>{t[1], t[0]});
        CHECK(v.trunk_piece == std::vector<int>{1, 1});
        CHECK(v.pieces[1][tkLen] == 60);
        CHECK(std::isnan(v.pieces[1][tkQ1]));
    }
}

TEST_CASE("fit values: what does not fit together is refused; a fit without a chi2 is not")
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const std::vector<Line> lines{line(4, {{0, 0, 0}, {0, 0, 100}})};
    auto s = along(1, 2, 100);
    s.chi2[4] = nan;
    const auto f = line_fits({s}, {}, lines);
    const auto v = piece_values({{4, {0, 50}}, {4, {50, 100}}}, f, {}, lines, {});
    CHECK(std::isnan(v.pieces[0][chi2Med]));
    CHECK(v.pieces[0][dqMed] == 1025);
    CHECK(v.pieces[1][chi2Med] == 1);
    auto bad = s;
    bad.dqdx[2] = nan;
    CHECK_THROWS_AS(line_fits({bad}, {}, lines), WireCell::ValueError);
    bad = s;
    bad.points[2][1] = nan;
    CHECK_THROWS_AS(line_fits({bad}, {}, lines), WireCell::ValueError);
    bad = s;
    bad.chi2.pop_back();
    CHECK_THROWS_AS(line_fits({bad}, {}, lines), WireCell::ValueError);
    CHECK_THROWS_AS(line_fits({s, s}, {}, lines), WireCell::ValueError);                   // the same id twice
    CHECK_THROWS_AS(line_fits({s}, {}, {lines[0], lines[0]}), WireCell::ValueError);
    CHECK_THROWS_AS(line_fits({s}, {}, {line(1, {})}), WireCell::ValueError);
    CHECK_THROWS_AS(piece_values({{5, {0, 1}}}, f, {}, lines, {}), WireCell::ValueError);  // no such line
    CHECK_THROWS_AS(piece_values({{4, {2, 1}}}, f, {}, lines, {}), WireCell::ValueError);
    CHECK_THROWS_AS(piece_values({}, {}, {}, lines, {}), WireCell::ValueError);
}

TEST_CASE("fit values: the k nearest places come in scipy's order")
{
    // places on a lattice, asked at places of the lattice and half way: nearly every question has places at equal distance.  The number
    // below is that of scipy 1.14.1, cKDTree.query(x, 12); another order in the standard library's nth_element changes it
    std::vector<Point3> p;
    for (int i = 0; i < 2000; ++i) p.push_back({2.0 * (i * 7 % 13), 2.0 * (i * 11 % 17), 2.0 * (i * 5 % 11)});
    const InterPieces::Tree t(p);
    uint64_t h = 1469598103934665603ULL;
    for (int i = 0; i < 1500; ++i) {
        const auto r = t.nearest({1.0 * (i * 3 % 27), 1.0 * (i * 5 % 35), 1.0 * (i * 7 % 23)}, 12);
        REQUIRE(r.size() == 12);
        for (const auto& [j, d] : r) h = (h ^ j) * 1099511628211ULL;
    }
    CHECK(h == 5640871487569943681ULL);
    CHECK(t.nearest({3, 4, 5}, 1)[0].second == t.nearest({3, 4, 5}).second);
    const auto few = InterPieces::Tree({{0, 0, 0}}).nearest({0, 0, 2}, 3);
    CHECK(few[0].first == 0);
    CHECK(few[0].second == 2);
    CHECK(few[1].first == 1);
    CHECK(std::isinf(few[2].second));
}
