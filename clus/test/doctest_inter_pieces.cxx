#include "WireCellClus/InterPieces.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/doctest.h"

#include <algorithm>
#include <cmath>
#include <random>

using namespace WireCell::Clus::InterPieces;

namespace {
    // two volumes that share a cathode at x = 0; anodes at -1000 and 1000
    Geometry two_volumes()
    {
        Geometry g;
        g.volumes = {{-1000, 0, 1}, {1000, 0, -1}};
        return g;
    }
    void add(Image& im, double x, double y, double z, double q = 100)
    {
        im.points.push_back({x, y, z});
        im.x.push_back(x);
        im.q.push_back(q);
        im.volume.push_back(x < 0 ? 0 : 1);
    }
    Line line(int id, int v0, int v1, std::vector<Point3> p, bool track = true) { return {id, track, {v0, v1}, std::move(p)}; }
    size_t column(const std::string& name)
    {
        const auto& n = piece_names();
        return std::find(n.begin(), n.end(), name) - n.begin();
    }
    size_t link_column(const std::string& name)
    {
        const auto& n = link_names();
        return std::find(n.begin(), n.end(), name) - n.begin();
    }
}  // namespace

TEST_CASE("inter pieces: the tree finds a nearest point and keeps its choice")
{
    std::mt19937 gen(7);
    std::uniform_int_distribution<int> u(0, 30);
    std::vector<Point3> p;
    for (int i = 0; i < 3000; ++i) p.push_back({4.0 * u(gen), 4.0 * u(gen), 4.0 * u(gen)});
    const Tree t(p), again(p);
    for (int i = 0; i < 2000; ++i) {
        const Point3 x{2.0 * u(gen), 2.0 * u(gen), 2.0 * u(gen)};
        double best = 1e30;
        for (const auto& a : p) best = std::min(best, std::hypot(a[0] - x[0], a[1] - x[1], a[2] - x[2]));
        const auto [j, d] = t.nearest(x);
        REQUIRE(j < p.size());
        CHECK(d == doctest::Approx(best));
        CHECK(std::hypot(p[j][0] - x[0], p[j][1] - x[1], p[j][2] - x[2]) == doctest::Approx(best));
        CHECK(again.nearest(x).first == j);
        CHECK(t.nearer(x, best + 1).first == j);
        CHECK(t.nearer(x, best + 1).second == d);
        CHECK(t.nearer(x, d).first == p.size());    // not nearer than itself
        CHECK(t.nearer(x, d).second == d);
        for (double r : {0.0, 2.0, 2.5, 4.0}) CHECK(t.any_within(x, r) == (d <= r));
    }
    CHECK(Tree({}).nearest({0, 0, 0}).first == 0);
    CHECK(std::isinf(Tree({}).nearest({0, 0, 0}).second));
    CHECK_FALSE(Tree({}).any_within({0, 0, 0}, 1e9));
    // many points at one place do not stop it
    const Tree same(std::vector<Point3>(100, Point3{1, 2, 3}));
    CHECK(same.nearest({1, 2, 4}).second == doctest::Approx(1));
}

TEST_CASE("inter pieces: a line through the cathode gives a piece on each side; clumps join or stay alone")
{
    Image im;
    Graph g;
    std::vector<Point3> path;
    for (int i = -30; i <= 30; ++i) {
        if (!i) continue;
        path.push_back({5.0 * i, 0, 100});
        add(im, 5.0 * i, 1, 100);
    }
    g.lines = {line(4, 0, 1, path)};
    for (int i = 0; i < 4; ++i) add(im, -100.0 + i, 8, 100);        // a clump that touches the line
    for (int i = 0; i < 5; ++i) add(im, -500.0 + i, 300, 400);      // one that does not
    for (size_t i = 60; i < im.points.size(); ++i) g.clumps.push_back(im.points[i]);
    const auto p = make_pieces(im, two_volumes(), g);
    REQUIRE(p.pieces.size() == 3);
    size_t total = 0;
    for (const auto& e : p.pieces) total += e.points.size();
    CHECK(total == im.points.size());
    CHECK(std::count(p.point_piece.begin(), p.point_piece.end(), -1) == 0);
    const auto& left = p.pieces[p.point_piece[0]];
    const auto& right = p.pieces[p.point_piece[59]];
    CHECK(p.point_piece[0] != p.point_piece[59]);
    CHECK(left.volume == 0);
    CHECK(right.volume == 1);
    CHECK(left.line == 4);
    CHECK(left.units.size() == 2);
    CHECK(left.points.size() == 34);
    CHECK(left.arc[0] == doctest::Approx(0));
    CHECK(left.arc[1] == doctest::Approx(145));
    CHECK(right.arc[0] == doctest::Approx(155));
    CHECK(p.pieces[p.point_piece.back()].line == -1);
    CHECK(p.pieces[p.point_piece.back()].kind == kClump);

    const auto v = make_values(p, im, two_volumes(), g);
    const size_t a = std::min(p.point_piece[0], p.point_piece[59]), b = std::max(p.point_piece[0], p.point_piece[59]);
    const auto it = std::find(v.links.begin(), v.links.end(), std::array<int, 2>{static_cast<int>(a), static_cast<int>(b)});
    REQUIRE(it != v.links.end());
    const auto& f = v.link_values[it - v.links.begin()];
    CHECK(f[link_column("same_dv")] == 0);
    CHECK(f[link_column("adj_cathode")] == 1);
    CHECK(f[link_column("lg_end_gap")] == doctest::Approx(0));
    CHECK(f[link_column("cos_facing")] == doctest::Approx(1));
    CHECK(f[link_column("lg_oop_max")] == doctest::Approx(0));
    const auto& x = v.pieces[p.point_piece[0]];
    CHECK(x[column("lg_n_track")] == doctest::Approx(std::log(2.0)));
    CHECK(x[column("lg_q")] == doctest::Approx(std::log1p(3400.0)));
    CHECK(std::fabs(x[column("ax_x")]) > 0.99);
    CHECK(x[column("tlo")] == doctest::Approx(-0.005));
    CHECK(x[column("lg_free_ends")] == doctest::Approx(std::log(3.0)));
    CHECK(v.large[p.point_piece[0]]);
}

TEST_CASE("inter pieces: shared vertices, showers and what they point back to")
{
    Image im;
    Graph g;
    std::vector<Point3> a, b;
    for (int i = 0; i <= 20; ++i) {
        a.push_back({-500, 0, 5.0 * i});
        add(im, -500, 0, 5.0 * i);
    }
    for (int i = 0; i <= 20; ++i) {
        b.push_back({-500, 5.0 * i, 100});
        if (i) add(im, -500, 5.0 * i, 100);
    }
    std::vector<Point3> s;
    for (int i = 0; i <= 20; ++i) {
        s.push_back({-500, 0, 300 + 5.0 * i});
        add(im, -500, 0, 300 + 5.0 * i);
    }
    g.lines = {line(1, 10, 11, a), line(2, 11, 12, b), line(3, 20, 21, s, false)};
    g.trunks = {{0, {3}, {-500, 0, 300}, {0, 0, 1}, true, 100, 20}};
    g.bodies = {{0, {3}, {-500, 0, 300}, {0, 0, 1}, 0, 400, 50}};
    const auto p = make_pieces(im, two_volumes(), g);
    REQUIRE(p.pieces.size() == 3);
    const auto v = make_values(p, im, two_volumes(), g);
    const int ia = p.point_piece[0], ib = p.point_piece[30], is = p.point_piece.back();
    CHECK(v.pieces[ia][column("vtx_degree")] == doctest::Approx(std::log(2.0)));
    CHECK(v.pieces[is][column("vtx_degree")] == 0);
    CHECK(v.pieces[is][column("in_body")] == 1);
    CHECK(v.pieces[is][column("has_trunk")] == 1);
    CHECK(v.pieces[is][column("lg_body_len")] == doctest::Approx(std::log1p(400.0)));
    CHECK(v.pieces[ia][column("has_trunk")] == 0);
    auto link = [&](int i, int j) { return std::find(v.links.begin(), v.links.end(), std::array<int, 2>{std::min(i, j), std::max(i, j)}) - v.links.begin(); };
    const size_t ab = link(ia, ib), as = link(ia, is);
    REQUIRE(ab < v.links.size());
    REQUIRE(as < v.links.size());
    CHECK(v.rank[ab] == 0);
    CHECK(v.link_values[ab][link_column("share_vtx")] == 1);
    CHECK(v.rank[as] == 0);
    CHECK(v.link_values[as][link_column("n_point")] == 1);
    CHECK(v.link_values[as][link_column("cos_point")] == doctest::Approx(1));
    CHECK(v.link_values[as][link_column("lg_point_miss")] == doctest::Approx(0));
    // both ends of the line lie exactly behind the shower; the first one counts
    CHECK(v.link_values[as][link_column("lg_point_behind")] == doctest::Approx(std::log1p(300.0)));
    for (size_t i = 1; i < v.links.size(); ++i) CHECK(v.links[i - 1] < v.links[i]);
}

TEST_CASE("inter pieces: empty events, no graph, bad input")
{
    const auto p = make_pieces({}, two_volumes(), {});
    CHECK(p.pieces.empty());
    CHECK(make_values(p, {}, two_volumes(), {}).links.empty());
    Image im;
    add(im, -5, 0, 0);
    add(im, -5, 0, 0);
    add(im, -5, 0, 0, 0);
    const auto one = make_pieces(im, two_volumes(), {});
    REQUIRE(one.pieces.size() == 1);
    const auto v = make_values(one, im, two_volumes(), {});
    CHECK(v.links.empty());
    for (float x : v.pieces[0]) CHECK(std::isfinite(x));
    im.q.pop_back();
    CHECK_THROWS_AS(make_pieces(im, two_volumes(), {}), WireCell::ValueError);
    im.q.push_back(1);
    im.volume[0] = 2;
    CHECK_THROWS_AS(make_pieces(im, two_volumes(), {}), WireCell::ValueError);
}
