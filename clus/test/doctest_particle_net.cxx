#include "WireCellClus/ParticleNet.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/doctest.h"

#include <cmath>
#include <limits>

using namespace WireCell::Clus;
using namespace WireCell::Clus::ParticleNet;

namespace {
    const float kUnknown = std::numeric_limits<float>::quiet_NaN();
    struct Event {
        InterPieces::Pieces pieces;
        InterPieces::ParticleInput values;
        std::vector<FitRow> fit;
        std::vector<int> group{1, 0};
        std::vector<std::array<float, 3>> start{{1000, 0, 0}, {0, 0, 0}};
        Event()
        {
            // a line from z = 300 to z = 100 that passes the start at y = 30, and a clump of two cells in another interaction
            pieces.pieces.resize(2);
            pieces.pieces[0].kind = InterPieces::kTrack;
            pieces.pieces[0].line = 5;
            values.pieces.resize(2);
            values.cell_piece = {0, 0, 0, 1, 1};
            values.cells = {{0, 30, 300}, {0, 30, 200}, {0, 30, 100}, {1000, 0, 40}, {1000, 0, 60}};
            values.end_piece = {0, 0};
            values.end_point = {{0, 30, 300}, {0, 30, 100}};
            values.end_direction = {{0, 0, -1}, {0, 0, 1}};
            fit.resize(2);
            for (auto& f : fit) f.fill(kUnknown);
            fit[0][0] = 9;       // n_fit: a logarithm is taken
            fit[0][8] = 1;       // reliable: none is taken
            fit[0][12] = 1;      // holds a trunk that starts at z = 100 and leads along y
            fit[0][16] = 0;
            fit[0][17] = 1;
            fit[0][18] = 0;
            fit[0][19] = 0;
            fit[0][20] = 30;
            fit[0][21] = 100;
        }
    };
}  // namespace

TEST_CASE("particle net: values from the start")
{
    const Event e;
    const auto s = start_values(e.values, e.fit, e.group, e.start);
    REQUIRE(s.size() == 24);
    const double near = std::hypot(30, 100), far = std::hypot(30, 300);
    CHECK(s[0] == doctest::Approx(std::log1p(near)));
    CHECK(s[1] == doctest::Approx(std::log1p(std::hypot(30, 200))));
    CHECK(s[2] == doctest::Approx(std::log1p(near)));        // the second end is the nearer one
    CHECK(s[3] == doctest::Approx(std::log1p(far)));
    CHECK(s[4] == doctest::Approx(100 / near));              // leads away
    CHECK(s[5] == doctest::Approx(std::log1p(30.0)).epsilon(1e-5));
    CHECK(s[6] == 1);
    CHECK(s[7] == doctest::Approx(0));
    CHECK(s[8] == 1);
    CHECK(s[9] == doctest::Approx(std::log1p(near)));
    CHECK(s[10] == doctest::Approx(30 / near));
    CHECK(s[11] == doctest::Approx(std::log1p(100.0)).epsilon(1e-5));
    CHECK(s[12] == doctest::Approx(std::log1p(40.0)));       // the clump, from its own start
    CHECK(s[13] == doctest::Approx(std::log1p(50.0)));
    for (int k = 14; k < 24; ++k) CHECK(s[k] == 0);
}

TEST_CASE("particle net: the miss distance is rounded as torch rounds it")
{
    // ends of lines from stored events, seen from the start: small differences of large squares.  Expected: torch 2, norm(dim=1) and sum(1);
    // rounding every term of the length gives the last column
    struct Case {
        std::array<float, 3> end, direction;
        float torch, other;
    };
    const std::vector<Case> cases{{{57.0515747f, -1968.94287f, 1152.1062f}, {-0.0260953698f, 0.864889741f, -0.501283109f}, 2.3793571f, 2.38405991f},
                                  {{-87.4401855f, -3317.00415f, 927.868774f}, {-0.0271676797f, -0.9618783f, 0.272125065f}, 2.558496f, 2.56173348f},
                                  {{26.8518066f, -153.557587f, 457.766479f}, {0.0598005243f, -0.318582535f, 0.946006894f}, 1.14643228f, 1.14873838f}};
    for (const auto& c : cases) {
        InterPieces::ParticleInput v;
        v.pieces.resize(1);
        v.cell_piece = {0};
        v.cells = {c.end};
        v.end_piece = {0, 0};
        v.end_point = {{9000, 9000, 9000}, c.end};
        v.end_direction = {{0, 0, 1}, c.direction};
        FitRow f;
        f.fill(kUnknown);
        const float line = start_values(v, {f}, {0}, {{0, 0, 0}})[5];
        CHECK(std::fabs(line - c.torch) < 1e-6);
        CHECK(std::fabs(c.other - c.torch) > 1e-3);
        f[12] = 1;    // the same numbers as a trunk
        for (int k = 0; k < 3; ++k) {
            f[16 + k] = c.direction[k];
            f[19 + k] = c.end[k];
        }
        CHECK(start_values(v, {f}, {0}, {{0, 0, 0}})[11] == line);
    }
}

TEST_CASE("particle net: arrays of the first network")
{
    Event e;
    InterPieces::Parent a, b, c;
    a.piece = 0;
    a.parent = InterPieces::Parent::kStart;
    b.piece = 1;
    b.parent = InterPieces::Parent::kNone;
    b.kind = InterPieces::Parent::none;
    c.piece = 1;
    c.parent = 0;
    c.kind = InterPieces::Parent::neighbour;
    c.rank = 3;
    c.distance = 7;
    e.values.rows.resize(3);
    const auto f = first_input(e.pieces, e.values, e.fit, {a, b, c}, e.group, e.start);
    CHECK(f.pieces == 2);
    CHECK(f.rows == 3);
    CHECK(f.interactions == 2);
    CHECK(f.p == std::vector<int64_t>{2 + 2 * 1, 2 + 1, 0});
    CHECK(f.c == std::vector<int64_t>{0, 1, 1});
    CHECK(f.ck == std::vector<int64_t>{0, 1, 2});
    CHECK(f.rk[2] == 3);
    CHECK(f.ds[2] == 7);
    CHECK(f.kind == std::vector<int64_t>{0, 2});
    REQUIRE(f.g.size() == 2 * kKnownFitValues);
    CHECK(f.g[0] == doctest::Approx(std::log1p(9.0)));
    CHECK(f.g[8] == 1);
    CHECK(f.gk[0] == 1);
    CHECK(f.gk[1] == 0);
    CHECK(f.g[1] == 0);
    for (size_t k = kKnownFitValues; k < 2 * kKnownFitValues; ++k) CHECK(f.gk[k] == 0);
    CHECK(f.xn.size() == 62);
    CHECK(f.xe.size() == 3 * 46);
}

TEST_CASE("particle net: bad input")
{
    Event e;
    e.group = {1, 2};
    CHECK_THROWS_AS(start_values(e.values, e.fit, e.group, e.start), WireCell::ValueError);
    e.group = {1};
    CHECK_THROWS_AS(start_values(e.values, e.fit, e.group, e.start), WireCell::ValueError);
    e.group = {1, 0};
    CHECK_THROWS_AS(first_input(e.pieces, e.values, e.fit, {InterPieces::Parent{}}, e.group, e.start), WireCell::ValueError);
}
