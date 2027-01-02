#include "WireCellClus/EntryPoints.h"
#include "WireCellClus/InterCut.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/doctest.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <set>

using namespace WireCell::Clus::InterPieces;

namespace {
    /// An event put together by hand: units of points, each in a piece
    struct Event {
        Image image;
        Pieces pieces;
        void unit(size_t piece, int kind, const std::vector<Point3>& points, int line = -1)
        {
            if (pieces.pieces.size() <= piece) pieces.pieces.resize(piece + 1);
            Piece& p = pieces.pieces[piece];
            const size_t u = pieces.units.size();
            Unit n;
            n.kind = kind;
            n.piece = piece;
            for (const auto& x : points) {
                const size_t i = image.points.size();
                image.points.push_back({x[0] - 7, x[1], x[2]});    // raw x stands apart from the frame of the graph
                image.x.push_back(x[0]);
                image.q.push_back(1 + i % 3);
                image.volume.push_back(0);
                n.points.push_back(i);
                p.points.push_back(i);
                p.q += image.q.back();
                pieces.point_piece.push_back(piece);
                pieces.point_unit.push_back(u);
            }
            if (kind != kClump) {
                p.kind = kind;
                p.line = line;
                p.arc = {1, 2};
            }
            p.units.push_back(u);
            pieces.units.push_back(n);
        }
    };
    std::vector<Point3> row(Point3 a, Point3 b, int n)
    {
        std::vector<Point3> r;
        for (int i = 0; i < n; ++i) {
            const double t = double(i) / (n - 1);
            r.push_back({a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1]), a[2] + t * (b[2] - a[2])});
        }
        return r;
    }
    size_t parts(const FinerPieces& f, int old) { return std::count(f.old.begin(), f.old.end(), old); }
}  // namespace

TEST_CASE("inter cut: clumps are halved, finer only near the start of their own interaction")
{
    Event e;
    e.unit(0, kClump, row({0, 0, 0}, {398, 0, 0}, 800));
    e.unit(1, kClump, row({0, 100, 0}, {398, 100, 0}, 800));
    const auto base = cut_pieces(e.pieces, e.image, {});
    CHECK(parts(base, 0) == 4);
    CHECK(parts(base, 1) == 4);
    const auto one = cut_pieces(e.pieces, e.image, {Point3{0, 0, 0}, std::nullopt});
    // parts of 99 mm: the first two have points within 150 mm, the second up to 199 mm, and its far half begins at 149.5 mm: 4 each; then 2 of the base
    CHECK(parts(one, 0) == 4 + 4 + 2);
    CHECK(parts(one, 1) == 4);    // near the same start, but of another interaction
    const auto far = cut_pieces(e.pieces, e.image, {Point3{1e5, 0, 0}, std::nullopt});
    CHECK(far.pieces.point_piece == base.pieces.point_piece);
    for (const auto* f : {&base, &one}) {
        double q = 0;
        for (size_t k = 0; k < f->pieces.pieces.size(); ++k) {
            const auto& p = f->pieces.pieces[k];
            CHECK(p.kind == kClump);
            CHECK(p.line == -1);
            CHECK(std::is_sorted(p.points.begin(), p.points.end()));
            CHECK(p.units == std::vector<size_t>{k});
            for (size_t i : p.points) CHECK(f->pieces.point_piece[i] == int(k));
            q += p.q;
        }
        CHECK(q == doctest::Approx(e.pieces.pieces[0].q + e.pieces.pieces[1].q));
        CHECK(std::is_sorted(f->old.begin(), f->old.end()));    // clumps only: the order of the old pieces
    }
}

TEST_CASE("inter cut: a clump leaves its line, small parts go back")
{
    Event e;
    e.unit(0, kClump, row({0, 500, 0}, {30, 500, 0}, 3));                 // too small, but all there is
    e.unit(1, kTrack, row({0, 0, 0}, {300, 0, 0}, 100), 12);
    e.unit(1, kClump, row({100, 9, 0}, {130, 9, 0}, 20));                 // a piece of its own now
    e.unit(1, kClump, row({200, 9, 0}, {203, 9, 0}, 4));                  // below 5 points: to the line
    auto lump = row({0, 900, 0}, {60, 900, 0}, 50);
    for (const auto& x : row({180, 900, 0}, {190, 900, 0}, 3)) lump.push_back(x);
    e.unit(2, kClump, lump);                                              // 3 points beyond the middle: back to the largest part
    const auto f = cut_pieces(e.pieces, e.image, {});
    REQUIRE(f.old == std::vector<int>{1, 0, 1, 2});                       // the line first
    const auto& p = f.pieces.pieces;
    CHECK(p[0].kind == kTrack);
    CHECK(p[0].line == 12);
    CHECK(p[0].arc == std::array<double, 2>{1, 2});
    CHECK(p[0].points.size() == 104);
    CHECK(p[1].points.size() == 3);
    CHECK(p[2].points.size() == 20);
    CHECK(p[2].line == -1);
    CHECK(p[3].points.size() == 53);
    CHECK(f.pieces.point_unit == f.pieces.point_piece);
}

TEST_CASE("inter cut: nothing, one point, equal points, bad input")
{
    CHECK(cut_pieces({}, {}, {}).pieces.pieces.empty());
    Event e;
    e.unit(0, kClump, {{1, 2, 3}});
    e.unit(1, kClump, std::vector<Point3>(9, Point3{4, 5, 6}));
    CHECK(cut_pieces(e.pieces, e.image, {Point3{1, 2, 3}, Point3{4, 5, 6}}).old == std::vector<int>{0, 1});
    const double inf = std::numeric_limits<double>::infinity();
    CHECK(cut_pieces(e.pieces, e.image, {Point3{inf, inf, inf}, std::nullopt}).old == std::vector<int>{0, 1});
    CHECK_THROWS_AS(cut_pieces(e.pieces, e.image, {std::nullopt}), WireCell::ValueError);
    e.image.q.pop_back();
    CHECK_THROWS_AS(cut_pieces(e.pieces, e.image, {}), WireCell::ValueError);
}

TEST_CASE("inter cut: a point in the very middle goes to the first half")
{
    // eleven points 11 mm apart along directions that no last digit treats alike: the sixth is the middle one
    for (const Point3& d : {Point3{1, 0, 0}, Point3{0.6, 0.8, 0}, Point3{0.48, 0.6, 0.64}, Point3{-0.36, 0.48, 0.8}, Point3{0.1, 0.7, 0.7071067811865476}}) {
        const double l = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
        Event e;
        std::vector<Point3> p;
        for (int i = 0; i < 11; ++i) p.push_back({1234.5 + 11 * i * d[0] / l, -321.1 + 11 * i * d[1] / l, 77.7 + 11 * i * d[2] / l});
        e.unit(0, kClump, p);
        const auto f = cut_pieces(e.pieces, e.image, {});
        REQUIRE(f.pieces.pieces.size() == 2);
        CHECK(f.pieces.pieces[0].points.size() == 6);
        CHECK(f.pieces.point_piece[5] == 0);
    }
}

// pr_ml doc 123, O1187: the made-up cases of d123_MICHELJOB_RULES_r1, section 4
TEST_CASE("inter cut: the clumps near a cosmic's lower end, and no others")
{
    Event e;
    e.unit(0, kTrack, row({0, 5000, 0}, {0, 3000, 0}, 201), 7);      // a cosmic's line, upper end first
    e.unit(1, kClump, row({0, 2990, 0}, {90, 2990, 0}, 31));         // at the lower end
    e.unit(2, kClump, row({0, 5010, 0}, {90, 5010, 0}, 31));         // at the upper end
    e.unit(3, kClump, row({0, 2840, 0}, {90, 2840, 0}, 31));         // 160 mm away
    e.unit(4, kTrack, row({0, 2990, 20}, {60, 2990, 20}, 21), 8);    // a line at the end
    e.unit(5, kClump, row({0, 2990, 40}, {90, 2990, 40}, 31));       // another interaction's clump
    e.unit(6, kClump, row({10, 3000, 0}, {35, 3000, 0}, 11));        // 25 mm
    e.unit(7, kClump, row({10, 3005, 0}, {35.01, 3005, 0}, 11));     // just above
    e.unit(8, kClump, {{9000, 0, 0}});                               // an interaction of one cell
    e.unit(9, kClump, row({0, -3000, 0}, {90, -3000, 0}, 31));       // the beam's
    e.unit(10, kClump, row({-45, 2980, 60}, {45, 2980, 60}, 31));    // across the cathode at 0: x after the time counts, the volume does not
    for (size_t i : e.pieces.pieces[10].points) e.image.volume[i] = e.image.x[i] > 0;
    const std::vector<int> group{0, 0, 0, 0, 0, 1, 0, 0, 2, 3, 0};

    WireCell::Clus::EntryPoints::Image seen;
    for (size_t i = 0; i < e.image.points.size(); ++i) seen.points.push_back({e.image.x[i], e.image.points[i][1], e.image.points[i][2]});
    seen.piece.assign(e.pieces.point_piece.begin(), e.pieces.point_piece.end());
    for (const auto& p : e.pieces.pieces) seen.kind.push_back(p.kind);
    seen.group = group;
    WireCell::Clus::EntryPoints::Settings set;
    set.beam_entry = Point3{0, -3000, 0};
    std::vector<std::optional<Point3>> of(4), place;
    for (const auto& r : WireCell::Clus::EntryPoints::find(seen, {3}, set)) {
        if (r.by == WireCell::Clus::EntryPoints::kUpperEnd) of[r.group] = r.other;
    }
    CHECK(of[0].value()[1] == doctest::Approx(2990));    // the lines alone give the ends
    CHECK(of[2].value()[0] == 9000);
    CHECK(!of[3]);
    of[1].reset();    // as if it had no cell
    for (int g : group) place.push_back(of[g]);

    FinerPieces first{e.pieces, {20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30}};
    const auto f = cut_again(first, e.image, place);
    CHECK(parts(f, 21) == 4);
    CHECK(parts(f, 27) == 2);
    CHECK(parts(f, 30) == 4);
    for (int same : {20, 22, 23, 24, 25, 26, 28, 29}) CHECK_MESSAGE(parts(f, same) == 1, same);
    CHECK(f.pieces.pieces.size() == 8 + 4 + 2 + 4);
}

TEST_CASE("inter cut: a second cut is not the same as one go")
{
    // 20 points in a row, and 3 far beyond: cut at 100 mm the 3 go back to the larger part, and lie in it when it is cut again
    Event e;
    auto points = row({0, 0, 0}, {95, 0, 0}, 20);
    for (const auto& p : row({190, 0, 0}, {192, 0, 0}, 3)) points.push_back(p);
    e.unit(0, kClump, points);
    const auto first = cut_pieces(e.pieces, e.image, {});
    REQUIRE(first.pieces.pieces.size() == 1);
    const std::vector<std::optional<Point3>> here{Point3{0, 0, 0}}, far{Point3{0, 5000, 0}};
    CHECK(cut_again(first, e.image, far).pieces.pieces.size() == 1);    // longer than 100 mm, and stays whole: nothing else is touched
    const auto again = cut_again(first, e.image, here);
    CHECK(again.pieces.pieces.size() > 1);
    for (int o : again.old) CHECK(o == 0);
}
