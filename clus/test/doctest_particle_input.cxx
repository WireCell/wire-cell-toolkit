#include "WireCellClus/InterPieces.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/doctest.h"

#include <algorithm>
#include <cmath>

using namespace WireCell::Clus::InterPieces;

namespace {
    std::vector<Point3> row(Point3 a, Point3 b, int n)
    {
        std::vector<Point3> r;
        for (int i = 0; i < n; ++i) {
            const double t = double(i) / (n - 1);
            r.push_back({a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1]), a[2] + t * (b[2] - a[2])});
        }
        return r;
    }
    struct Event {
        Image image;
        Geometry geometry;
        Graph graph;
        Pieces pieces;
        Event() { geometry.volumes = {{-1000, 1000, 1}}; }
        void piece(const std::vector<Point3>& P, bool line, std::array<int, 2> ends = {-1, -1})
        {
            const size_t k = pieces.pieces.size();
            Unit u;
            Piece p;
            u.piece = k;
            u.kind = p.kind = line ? kTrack : kClump;
            if (line) {
                u.line = graph.lines.size();
                u.path = P;
                u.whole = {true, true};
                p.line = 10 + k;
                p.arc = {0, std::hypot(P.back()[0] - P[0][0], P.back()[1] - P[0][1], P.back()[2] - P[0][2])};
                graph.lines.push_back({p.line, true, ends, P});
            }
            for (const auto& x : P) {
                const size_t i = image.points.size();
                image.points.push_back({x[0] - 50, x[1], x[2]});    // the raw frame stands apart
                image.x.push_back(x[0]);
                image.q.push_back(1);
                image.volume.push_back(0);
                u.points.push_back(i);
                p.points.push_back(i);
                pieces.point_piece.push_back(k);
                pieces.point_unit.push_back(k);
            }
            if (line) {
                for (auto& x : u.path) x[0] -= 50;
            }
            p.q = P.size();
            p.units = {k};
            pieces.units.push_back(u);
            pieces.pieces.push_back(p);
        }
    };
    size_t at(const std::string& name)
    {
        const auto& n = particle_row_names();
        const size_t k = std::find(n.begin(), n.end(), name) - n.begin();
        REQUIRE(k < n.size());
        return k;
    }
    Parent pair(int a, int b, int kind = Parent::neighbour, int trunk = -1, int back = -1)
    {
        Parent p;
        p.piece = a;
        p.parent = b;
        p.kind = kind;
        p.trunk = trunk;
        p.back = back;
        return p;
    }
}  // namespace

TEST_CASE("particle input: how two lines meet")
{
    Event e;
    e.piece(row({0, 0, 0}, {0, 0, 200}, 41), true);
    e.piece(row({0, 0, 210}, {0, 0, 400}, 39), true);
    e.piece(row({0, 10, 100}, {0, 110, 100}, 21), true);
    e.piece(row({0, 50, 150}, {0, 52, 150}, 2), false);
    const auto in = particle_input(e.pieces, e.image, e.geometry, e.graph, {pair(0, -1, Parent::start), pair(1, 0), pair(2, 0), pair(3, 0), pair(0, 1)}, {});
    REQUIRE(in.rows.size() == 5);
    for (float v : in.rows[0]) CHECK(v == 0);
    const auto &f = in.rows[1], &g = in.rows[2], &h = in.rows[3];
    CHECK(f[at("both_end")] == 1);    // goes straight on
    CHECK(f[at("cos_end")] == doctest::Approx(1));
    CHECK(f[at("cos_gap")] == doctest::Approx(1));
    CHECK(f[at("frac_p")] == 1);
    CHECK(f[at("lg_gap")] == doctest::Approx(std::log1p(10.0)).epsilon(1e-3));
    CHECK(g[at("both_end")] == 0);    // leaves from the middle
    CHECK(g[at("cos_tan")] == doctest::Approx(0));
    CHECK(g[at("frac_p")] == doctest::Approx(0.5));
    CHECK(g[at("lg_end_p")] == doctest::Approx(std::log1p(100.0)).epsilon(1e-3));
    CHECK(h[at("dir_c")] == 0);       // a clump has no direction
    CHECK(h[at("dir_p")] == 1);
    CHECK(h[at("cos_tan")] == 0);
    for (size_t k = 0; k < 24; ++k) CHECK(f[k] == in.rows[4][k]);    // the same both ways
    CHECK(in.end_piece == std::vector<int>{0, 0, 1, 1, 2, 2});
    CHECK(in.end_point[3][2] == 400);
    CHECK(in.end_direction[3][2] == -1);
    CHECK(in.cells[0][0] == 0);       // the frame of the graph
    CHECK(in.cells.size() == in.cell_piece.size());
}

TEST_CASE("particle input: a trunk, a clump ahead of it, a line behind it")
{
    Event e;
    e.piece(row({0, 0, 0}, {0, 0, 50}, 11), true, {1, 2});
    e.piece(row({0, 0, 300}, {0, 10, 300}, 3), false);
    e.piece(row({0, 0, -200}, {0, 0, -100}, 21), true, {3, 4});
    e.graph.trunks = {{0, {10}, {0, 0, 0}, {0, 0, 1}, true, 50, 0}, {1, {10}, {0, 0, 0}, {0, 1, 0}, true, 20, 0}};    // two on one piece: the longer one
    const auto in = particle_input(e.pieces, e.image, e.geometry, e.graph, {pair(1, 0, Parent::trunk_window, 0), pair(0, 2, Parent::pointed_back, -1, 0), pair(0, 1), pair(1, 2)}, {0, 0});
    const auto &cone = in.rows[0], &back = in.rows[1], &side = in.rows[2], &none = in.rows[3];
    CHECK(cone[at("tk_any")] == 1);
    CHECK(cone[at("tk_in")] == 1);
    CHECK(cone[at("tk_share")] == 1);
    CHECK(cone[at("tk_ang")] < 0.01);
    CHECK(cone[at("tk_lg_r")] == doctest::Approx(std::log1p(300.0)).epsilon(1e-3));
    CHECK(cone[at("tk_lg_along")] == doctest::Approx(std::log1p(300.0)).epsilon(1e-3));
    CHECK(back[at("bk_any")] == 1);
    CHECK(back[at("bk_ok")] == 1);
    CHECK(back[at("bk_ang")] < 1e-3);
    CHECK(side[at("bk_any")] == 1);    // the trunk of the child, and nothing behind it
    CHECK(side[at("bk_ok")] == 0);
    CHECK(none[at("tk_any")] == 0);
    CHECK(none[at("bk_any")] == 0);
}

TEST_CASE("particle input: nothing, bad input")
{
    Event e;
    CHECK(particle_input({}, {}, e.geometry, {}, {}, {}).rows.empty());
    e.piece(row({0, 0, 0}, {0, 0, 50}, 11), true, {1, 2});
    CHECK_THROWS_AS(particle_input(e.pieces, e.image, e.geometry, e.graph, {}, {0}), WireCell::ValueError);
    CHECK_THROWS_AS(particle_input(e.pieces, e.image, e.geometry, e.graph, {pair(0, 3)}, {}), WireCell::ValueError);
}
