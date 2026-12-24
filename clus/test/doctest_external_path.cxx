// Where a held track end stands (ExternalPath.h, pr_ml doc 119).
#include "WireCellClus/NeutrinoPatternBase.h"   // first: it has no include guard
#include "WireCellClus/ExternalPath.h"
#include "WireCellUtil/Units.h"
#include "WireCellUtil/doctest.h"

#include <cmath>

using namespace WireCell;
using namespace WireCell::Clus;

namespace {
    using Line = std::vector<Point>;
    // points every 5 mm from a towards b, b included
    Line line(const Point& a, const Point& b)
    {
        Line p;
        const int n = std::lround((b - a).magnitude() / (5 * units::mm));
        for (int i = 0; i <= n; ++i) p.push_back(a + (b - a) * (double(i) / n));
        return p;
    }
    // one track from (0,0,0) to (200,0,0) mm, both ends free and held
    PR::ExternalGraph track(const Point& a = Point(0, 0, 0), const Point& b = Point(200, 0, 0))
    {
        PR::ExternalGraph g;
        g.vertices = {{0, a, true, {}}, {1, b, true, {}}};
        g.segments = {{7, 0, 1, line(a, b), "track"}};
        return g;
    }
    PR::FittedPoints gives(const Line& l)
    {
        return [l](int id) { return id == 7 ? l : Line(); };
    }
    void near(const Point& p, double x, double y, double z)
    {
        CHECK(p.x() == doctest::Approx(x).epsilon(1e-9));
        CHECK(p.y() == doctest::Approx(y).epsilon(1e-9));
        CHECK(p.z() == doctest::Approx(z).epsilon(1e-9));
    }
}  // namespace

TEST_CASE("external path: the end goes the full step back and across to the fitted line, drawn on beyond its end")
{
    PR::ExternalPathStats st;
    // the free fit runs 2 mm beside the track and stops 20 mm before its ends
    const auto g = PR::place_held_ends(track(), 3.0, gives(line(Point(20, 2, 0), Point(180, 2, 0))), st);
    CHECK(st.stepped == 2);
    CHECK(st.across == 2);
    near(g.vertices[0].p, 3, 2, 0);
    near(g.vertices[1].p, 197, 2, 0);
    CHECK(g.segments[0].pts.front() == g.vertices[0].p);
    CHECK(g.segments[0].pts.back() == g.vertices[1].p);
    // the points beyond the new ends are gone, those between stay as they were
    CHECK(g.segments[0].pts.size() == 41);
    near(g.segments[0].pts[1], 5, 0, 0);

    // the order of the fitted points does not matter
    PR::ExternalPathStats sr;
    const auto r = PR::place_held_ends(track(), 3.0, gives(line(Point(180, 2, 0), Point(20, 2, 0))), sr);
    CHECK(r.vertices[0].p == g.vertices[0].p);
    CHECK(r.vertices[1].p == g.vertices[1].p);
}

TEST_CASE("external path: only held free ends move")
{
    auto e = track();
    e.vertices[0].hold = false;
    e.vertices.push_back({2, Point(200, 100, 0), true, {}});
    e.segments.push_back({8, 1, 2, line(Point(200, 0, 0), Point(200, 100, 0)), "track"});    // vertex 1 has two segments now
    PR::ExternalPathStats st;
    const auto g = PR::place_held_ends(e, 2.0, gives(line(Point(20, 2, 0), Point(180, 2, 0))), st);
    CHECK(g.vertices[0].p == e.vertices[0].p);
    CHECK(g.vertices[1].p == e.vertices[1].p);
    CHECK(g.segments[0].pts == e.segments[0].pts);
    near(g.vertices[2].p, 200, 98, 0);    // no fitted line for segment 8: the step along stays
    CHECK(st.stepped == 1);
    CHECK(st.no_fit == 1);
    CHECK(st.across == 0);
}

TEST_CASE("external path: when an end keeps its place across the track")
{
    auto one = [](const PR::ExternalGraph& e, const Line& l) {
        PR::ExternalPathStats st;
        const auto g = PR::place_held_ends(e, 0.0, gives(l), st);
        CHECK(g.vertices[0].p == e.vertices[0].p);
        CHECK(g.vertices[1].p == e.vertices[1].p);
        CHECK(st.stepped == 0);
        CHECK(st.across == 0);
        return st;
    };
    CHECK(one(track(), {}).no_fit == 2);
    CHECK(one(track(), line(Point(100, 0, 0), Point(110, 0, 0))).no_line == 2);                 // a fitted line of 10 mm has no direction
    CHECK(one(track(), line(Point(100, 1, 0), Point(100, 101, 0))).turned == 2);
    CHECK(one(track(), line(Point(20, 11, 0), Point(180, 11, 0))).far == 2);                    // 11 mm beside
    CHECK(one(track(Point(0, 0, 0), Point(29, 0, 0)), line(Point(0, 1, 0), Point(29, 1, 0))).short_ == 2);    // under 30 mm

    // no step along either, where it would leave less than 30 mm
    PR::ExternalPathStats st;
    const auto e = track(Point(0, 0, 0), Point(33, 0, 0));
    const auto g = PR::place_held_ends(e, 3.0, gives({}), st);
    CHECK(st.stepped == 0);
    CHECK(g.vertices[1].p == e.vertices[1].p);
}

TEST_CASE("external path: places are rounded as in a graph file")
{
    PR::ExternalPathStats st;
    const auto g = PR::place_held_ends(track(), 0.0, gives(line(Point(20, 1.23456789, 0), Point(180, 1.23456789, 0))), st);
    CHECK(st.across == 2);
    CHECK(g.vertices[1].p.y() == 1.2346);
}

TEST_CASE("external path: a line is made to end at a place")
{
    const auto l = line(Point(0, 0, 0), Point(100, 0, 0));    // 21 points, every 5 mm
    auto ordered = [](const Line& p) {
        for (size_t i = 1; i < p.size(); ++i) CHECK((p[i] - p[i - 1]).dot(Vector(1, 0, 0)) > 0);
    };
    // it overshoots by 13 mm: the points beyond go
    auto a = PR::end_line_at(l, false, Point(87, 1, 0));
    CHECK(a.size() == 19);
    near(a[17], 85, 0, 0);
    near(a[18], 87, 1, 0);
    ordered(a);
    // it stops 20 mm short: nothing goes
    a = PR::end_line_at(l, false, Point(120, 0, 0));
    CHECK(a.size() == 22);
    near(a[20], 100, 0, 0);
    // it stops at the place, or a point stands there: no point twice
    CHECK(PR::end_line_at(l, false, Point(100, 0, 0)).size() == 21);
    CHECK(PR::end_line_at(l, false, Point(90.1, 0, 0)).size() == 19);
    // the first point is the end
    a = PR::end_line_at(l, true, Point(13, 1, 0));
    CHECK(a.size() == 19);
    near(a[0], 13, 1, 0);
    near(a[1], 15, 0, 0);
    ordered(a);
    CHECK(PR::end_line_at({}, true, Point(1, 0, 0)).size() == 1);
    CHECK(PR::end_line_at({Point(0, 0, 0)}, false, Point(1, 0, 0)).size() == 2);
}

TEST_CASE("external path: the segments with an end that was not moved across are named")
{
    PR::ExternalPathStats st;
    PR::place_held_ends(track(), 0.0, gives(line(Point(20, 11, 0), Point(180, 11, 0))), st);
    CHECK(st.not_across == std::vector<int>{7, 7});
    PR::ExternalPathStats ok;
    PR::place_held_ends(track(), 0.0, gives(line(Point(20, 1, 0), Point(180, 1, 0))), ok);
    CHECK(ok.not_across.empty());
}

namespace {
    // a fitted line with the charge per mm `q` near its first point and `r` near its last
    std::vector<PR::Fit> charged(const Line& l, double q, double r)
    {
        std::vector<PR::Fit> f(l.size());
        for (size_t i = 0; i < l.size(); ++i) {
            f[i].point = l[i];
            f[i].dx = 5 * units::mm;
            f[i].dQ = (2 * i < l.size() ? q : r) / units::mm * f[i].dx;
        }
        return f;
    }
}  // namespace

TEST_CASE("external path: the charge of a fitted line at an end")
{
    auto f = charged(line(Point(0, 0, 0), Point(200, 0, 0)), 5000, 20000);
    CHECK(*PR::end_charge(f, Point(-3, 1, 0), 20 * units::mm) * units::mm == doctest::Approx(5000));
    CHECK(*PR::end_charge(f, Point(203, 1, 0), 20 * units::mm) * units::mm == doctest::Approx(20000));
    // the points at 0, 5, 10 and 15 mm count, that at 20 mm does not
    f[3].dQ *= 5;
    CHECK(*PR::end_charge(f, Point(0, 0, 0), 20 * units::mm) * units::mm == doctest::Approx(10000));
    f[4].dQ *= 5;
    CHECK(*PR::end_charge(f, Point(0, 0, 0), 20 * units::mm) * units::mm == doctest::Approx(10000));
    // nothing to say: one point, no line, no length
    CHECK(!PR::end_charge(f, Point(0, 0, 0), 5 * units::mm));
    CHECK(!PR::end_charge({}, Point(0, 0, 0), 20 * units::mm));
    for (auto& x : f) x.dx = 0;
    CHECK(!PR::end_charge(f, Point(0, 0, 0), 20 * units::mm));
}

TEST_CASE("external path: an end with little charge takes the other step")
{
    const auto f = charged(line(Point(0, 0, 0), Point(200, 0, 0)), 5000, 20000);
    auto place = [&](double cut, double low, PR::ExternalPathStats& st) {
        PR::EndStep s{3.0 * units::mm, cut / units::mm, low * units::mm};
        s.charge = [&](int id, const Point& p) { return id == 7 ? PR::end_charge(f, p, 20 * units::mm) : std::optional<double>(); };
        return PR::place_held_ends(track(), s, gives({}), st);
    };
    PR::ExternalPathStats a, b, c, d, e;
    auto g = place(8000, 0.0, a);    // no step at the first end
    near(g.vertices[0].p, 0, 0, 0);
    near(g.vertices[1].p, 197, 0, 0);
    CHECK(a.low == 1);
    CHECK(a.stepped == 1);
    g = place(8000, -1.5, b);        // outward
    near(g.vertices[0].p, -1.5, 0, 0);
    CHECK(g.segments[0].pts.front() == g.vertices[0].p);
    near(g.segments[0].pts[1], 0, 0, 0);
    near(g.vertices[1].p, 197, 0, 0);
    CHECK(b.stepped == 2);
    g = place(30000, 1.0, c);        // both are low
    near(g.vertices[0].p, 1, 0, 0);
    near(g.vertices[1].p, 199, 0, 0);
    CHECK(c.low == 2);
    // off: as with one step
    g = place(0, 0.0, d);
    const auto h = PR::place_held_ends(track(), 3.0, gives({}), e);
    CHECK(d.low == 0);
    CHECK(g.segments[0].pts == h.segments[0].pts);
    CHECK(g.vertices[0].p == h.vertices[0].p);
    near(g.vertices[0].p, 3, 0, 0);
    // a charge that is not known: the usual step
    PR::EndStep s{3.0 * units::mm, 8000 / units::mm, 0.0};
    s.charge = [](int, const Point&) { return std::optional<double>(); };
    PR::ExternalPathStats n;
    near(PR::place_held_ends(track(), s, gives({}), n).vertices[0].p, 3, 0, 0);
    CHECK(n.low == 0);
}
