#include "WireCellClus/InterPieces.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/doctest.h"

#include <map>
#include <set>

using namespace WireCell::Clus::InterPieces;

namespace {
    std::vector<Point3> row(Point3 a, Point3 b, int n = 40)
    {
        std::vector<Point3> r;
        for (int i = 0; i < n; ++i) {
            const double t = double(i) / (n - 1);
            r.push_back({a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1]), a[2] + t * (b[2] - a[2])});
        }
        return r;
    }
    // two lines from one point, a shower whose trunk starts behind them, a clump just ahead of it, a far line in its cone, a line of another interaction
    struct Event {
        Image image;
        Geometry geometry;
        Graph graph;
        Pieces pieces;
        std::vector<int> group{0, 0, 0, 0, 0, 1};
        Event()
        {
            geometry.volumes = {{-1000, 1000, 1}};
            const std::vector<std::vector<Point3>> P{row({0, 0, 0}, {0, 0, 200}),        row({0, 0, 0}, {0, 200, 0}),           row({0, 300, 300}, {0, 340, 340}),
                                                     row({0, 420, 410}, {0, 430, 440}, 10), row({0, 900, 900}, {0, 950, 950}), row({0, 500, 520}, {0, 520, 540})};
            const std::vector<std::array<int, 2>> ends{{7, 1}, {7, 2}, {3, 4}, {0, 0}, {5, 6}, {8, 9}};
            for (size_t k = 0; k < P.size(); ++k) {
                const bool line = k != 3;
                Unit u;
                Piece p;
                u.kind = p.kind = !line ? kClump : k == 2 ? kShower : kTrack;
                u.piece = k;
                if (line) {
                    u.line = graph.lines.size();
                    u.path = P[k];
                    u.whole = {true, true};
                    p.line = 10 + k;
                    p.arc = {0, 1e4};
                    graph.lines.push_back({p.line, k != 2, ends[k], P[k]});
                }
                for (const auto& x : P[k]) {
                    const size_t i = image.points.size();
                    image.points.push_back(x);
                    image.x.push_back(x[0]);
                    image.q.push_back(1);
                    image.volume.push_back(0);
                    u.points.push_back(i);
                    p.points.push_back(i);
                    pieces.point_piece.push_back(k);
                    pieces.point_unit.push_back(k);
                }
                p.q = P[k].size();
                p.units = {k};
                pieces.units.push_back(u);
                pieces.pieces.push_back(p);
            }
            graph.trunks = {{0, {12}, {0, 300, 300}, {0, 1, 1}, true, 50, 10}};
        }
        std::map<std::pair<int, int>, Parent> rows(size_t near = 20) const
        {
            std::map<std::pair<int, int>, Parent> r;
            const auto all = possible_parents(pieces, image, geometry, graph, group, near);
            for (const auto& p : all) r[{p.piece, p.parent}] = p;
            CHECK(r.size() == all.size());    // one row per pair
            return r;
        }
    };
}  // namespace

TEST_CASE("inter parents: who may be chosen")
{
    const Event e;
    const auto r = e.rows();
    for (int c = 0; c < 6; ++c) {
        CHECK(r.at({c, Parent::kStart}).kind == Parent::start);
        CHECK(r.at({c, Parent::kNone}).kind == Parent::none);
    }
    CHECK(r.at({0, 1}).kind == Parent::neighbour);    // a shared vertex: rank 0, both ways
    CHECK(r.at({0, 1}).rank == 0);
    CHECK(r.at({1, 0}).rank == 0);
    CHECK(r.at({0, 1}).distance == 0);
    CHECK(r.at({3, 2}).kind == Parent::neighbour);    // the clump: neighbour and in the window, one row
    CHECK(r.at({3, 2}).trunk == 0);
    CHECK(r.at({2, 3}).trunk == -1);                  // not the other way round
    CHECK(r.count({2, 2}) == 0);
    for (const auto& [ab, p] : r) {
        if (ab.second >= 0) CHECK(e.group[ab.first] == e.group[ab.second]);
    }
}

TEST_CASE("inter parents: trunks beyond the neighbours")
{
    const Event e;
    const auto r = e.rows(1);
    CHECK(r.at({4, 2}).trunk == 0);    // the far line only by the window
    CHECK(r.at({4, 2}).back == -1);
    CHECK(r.at({2, 0}).back == 0);     // the trunk points back to both lines at the start
    CHECK(r.at({2, 1}).back == 0);
    Event away;
    away.graph.trunks[0].axis = {0, -1, -1};
    const auto s = away.rows(1);
    CHECK(s.at({0, 2}).trunk == 0);
    CHECK(s.at({2, 4}).back == 0);
    if (s.count({4, 2})) CHECK(s.at({4, 2}).trunk == -1);
}

TEST_CASE("inter parents: nothing, bad input")
{
    Geometry g;
    g.volumes = {{-1000, 1000, 1}};
    CHECK(possible_parents({}, {}, g, {}, {}).empty());
    const Event e;
    CHECK_THROWS_AS(possible_parents(e.pieces, e.image, e.geometry, e.graph, {0, 0}), WireCell::ValueError);
}
