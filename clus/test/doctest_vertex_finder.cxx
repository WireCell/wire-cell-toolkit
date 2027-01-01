// VertexFinder (pr_ml doc 123, O1139) without the networks: small cases worked out by hand, made-up answers, refusals.
#include "WireCellClus/VertexFinder.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/doctest.h"

#include <cmath>
#include <limits>

using namespace WireCell::Clus;
using namespace WireCell::Clus::VertexFinder;

namespace {
    using Approx = doctest::Approx;
    Approx about(double x) { return Approx(x).epsilon(1e-3); }

    /// A track along z at x = 50: image points every cm, and with them a cloud of one vertex and three fit points.
    struct Input {
        Detector detector = VertexFinder::detector("sbnd");
        std::vector<Point3f> image;
        std::vector<float> charge;
        std::vector<int> cluster;
        VertexTracks::Cloud cloud;
        std::vector<VertexTracks::Row> tracks;
        Input()
        {
            for (int i = 0; i < 20; ++i) {
                image.push_back({50.25f, 0.25f, 100.25f + i});
                charge.push_back(1000);
                cluster.push_back(7);
            }
            image.push_back({50.25f, 100.25f, 100.25f});    // far away, another cluster
            charge.push_back(500);
            cluster.push_back(3);
            cloud.points = {{50.25f, 0.25f, 100.25f}, {50.25f, 0.25f, 101.25f}, {50.25f, 0.25f, 102.25f}, {150, 0, 300}};
            cloud.q = {0, 0, 0, -1000};
            cloud.nvertex = 1;
            tracks.assign(image.size() + cloud.points.size(), VertexTracks::Row{});
        }
        Event event() const { return make_event(detector, image, charge, cluster, cloud, tracks); }
    };
    /// Every cell says no, but one votes for a place.
    Answer no(const Sample& s)
    {
        Answer a;
        a.start.assign(s.cells.size(), -20);
        a.any.assign(s.cells.size(), -20);
        a.offset.assign(3 * s.cells.size(), 0);
        a.event = 20;
        return a;
    }
    void vote(const Sample& s, Answer& a, size_t cell, const Point3& at, float strength = 20)
    {
        a.start[cell] = a.any[cell] = strength;
        for (int k = 0; k < 3; ++k) a.offset[3 * cell + k] = at[k] - s.centres[cell][k];
    }
}  // namespace

TEST_CASE("vertex finder: the points of an event and their values")
{
    const Input in;
    const auto e = in.event();
    REQUIRE(e.points.size() == 25);
    // the largest cluster is 0; a fit point takes the cluster of the image point next to it, the last one is alone
    CHECK(e.cluster[0] == 0);
    CHECK(e.cluster[20] == 1);
    CHECK(e.cluster[21] == 0);
    CHECK(e.cluster[24] == 2);
    // charge of the fit: (q + 1000) / 0.1, times the detector's ratio
    CHECK(e.charge[21] == about(10000 * 0.28822));
    CHECK(e.charge[24] == 0);
    CHECK(e.values[0][0] == about(std::log1p(1.)));
    CHECK(e.values[0][1] == about(std::log1p(23.)));
    // within half a cm of point 10: itself; within 3 cm: seven
    CHECK(e.values[10][2] == about(std::log1p(1.)));
    CHECK(e.values[10][4] == about(std::log1p(7.)));
    CHECK(e.values[10][7] == about(std::log1p(0.7)));
    // three points in a row: a line along z
    CHECK(e.values[10][8] == 1);
    CHECK(e.values[10][9] == 0);
    CHECK(e.values[10][15] == about(1));
    CHECK(e.values[20][8] == 0);
    // in the middle the charge pulls nowhere, at the end along z
    CHECK(std::abs(e.values[10][21]) < 1e-3);
    CHECK(e.values[19][21] < -0.3);
    // walls: anode, cathode, y, z, and the anode lies towards larger x
    CHECK(e.values[0][35] == about(std::log1p(201.2 - 50.25)));
    CHECK(e.values[0][36] == about(std::log1p(50.25)));
    CHECK(e.values[0][38] == about(std::log1p(100.25)));
    CHECK(e.values[0][39] == 1);
    CHECK(e.summary[0] == about(std::log1p(25.)));
    CHECK(e.summary[12] == about(std::log1p(3.)));
    CHECK(e.summary[13] == 1);
    CHECK(e.summary[14] == 0);
}

TEST_CASE("vertex finder: the walls of the three detectors")
{
    Input in;
    in.detector = detector("fdhd");    // the anodes stand inside
    auto e = in.event();
    CHECK(e.values[0][35] == about(std::log1p(50.25 - 3.95)));
    CHECK(e.values[0][36] == about(std::log1p(362.92 - 50.25)));
    CHECK(e.values[0][39] == -1);
    in.detector = detector("fdvd");    // one drift
    e = in.event();
    CHECK(e.values[0][35] == about(std::log1p(323.43 - 50.25)));
    CHECK(e.values[0][36] == about(std::log1p(325 + 50.25)));
    CHECK(e.values[0][39] == 1);
    CHECK(e.summary[15] == 1);
    CHECK_THROWS_AS(detector("pdhd"), WireCell::ValueError);
}

TEST_CASE("vertex finder: cells")
{
    const Input in;
    const auto e = in.event();
    const auto s = first_samples(in.detector, e);
    REQUIRE(s.size() == 4);
    CHECK(s[0].shape == std::array<int64_t, 3>{448, 448, 512});
    CHECK(s[0].ncell_values == 56);
    // 20 cells of the track, one alone, one of the last fit point
    REQUIRE(s[0].cells.size() == 22);
    CHECK(s[0].cells[0] == std::array<int64_t, 3>{255, 205, 105});
    // an image and a fit point share the first: two points, the fit point has more charge
    CHECK(s[0].cell_values[52] == about(std::log1p(2.)));
    CHECK(s[0].cell_values[51] == about(std::log1p((1000 + 2882.2) / 1e4)));
    CHECK(s[0].cell_values[53] == about(-0.25));
    CHECK(s[0].cell_cluster[0] == 0);
    CHECK(s[0].point_cell[21] == 0);
    CHECK(s[0].point_values.size() == 25 * 54);
    // half a cell further in x
    CHECK(s[1].cell_values[53] == about(0.25));
    CHECK(s[1].cells[0] == std::array<int64_t, 3>{255, 205, 105});
    Input out = in;
    out.image[3][0] = 300;
    CHECK_THROWS_AS(first_samples(out.detector, out.event()), WireCell::ValueError);
}

TEST_CASE("vertex finder: from votes to places")
{
    const Input in;
    const auto e = in.event();
    const auto s = first_samples(in.detector, e);
    std::vector<Answer> a;
    for (const auto& x : s) {
        a.push_back(no(x));
        vote(x, a.back(), 0, {50, 1, 99});
        vote(x, a.back(), 1, {50, 1, 99});
        vote(x, a.back(), 19, {50, 1, 120}, 0);    // half as sure
        a.back().cluster = {0, 1};
        a.back().cluster_start = {20, -20};
    }
    const auto f = first_places(s, a);
    REQUIRE(f.places.size() == 4);
    CHECK(f.places[0].voted);
    CHECK(f.places[0].at[2] == about(99));
    CHECK(f.places[0].score == about(2 / 2.25));    // weight and chance of the third: one half each
    CHECK(f.places[1].at[2] == about(120));
    CHECK(f.places[1].score == about(0.25 / 2.25));
    CHECK(!f.places[2].voted);
    CHECK(f.places[2].at[2] == about(100.25));
    CHECK(f.hot.size() == 3);
    CHECK(f.cluster.at(0) == about(1));

    // boxes of 64 cm: the charge lies downstream of the first place, a quarter of the box before it
    const auto b = second_samples(e, f);
    REQUIRE(b.boxes.size() == 4);    // the single cells lie 1.5 and 1.1 cm from the voted places: more than 1 cm, so they stay
    CHECK(b.boxes[0].low[2] == about(99 - 16));
    CHECK(b.boxes[0].high[2] == about(99 + 48));
    REQUIRE(b.samples.size() == 32);
    CHECK(b.samples[0].ncell_values == 58);
    CHECK(b.samples[0].cell_values[56] == about(1));                                     // the first network's answer
    CHECK(b.samples[0].cell_values[57] == about(std::exp(-0.5 * (0.25 * 0.25 + 0.75 * 0.75 + 1.25 * 1.25) / 4)));
    CHECK(b.samples[4].centres[0][1] == about(-0.25));                                   // mirrored in y
    CHECK(b.samples[4].cell_values[57] == b.samples[0].cell_values[57]);

    // the second network: in the mirrored samples the place comes out mirrored
    std::vector<Answer> c;
    for (size_t i = 0; i < b.samples.size(); ++i) {
        c.push_back(no(b.samples[i]));
        const double turn = i % 8 >= 4 ? -1 : 1;
        if (i < 8) vote(b.samples[i], c.back(), 0, {50, turn * 1, 99.5});
        else c.back().event = -20;
    }
    const auto p = second_places(b, c);
    REQUIRE(!p.empty());
    CHECK(p[0].voted);
    CHECK(p[0].at[0] == about(50));
    CHECK(p[0].at[1] == about(1));
    CHECK(p[0].at[2] == about(99.5));
    CHECK(p[0].score == about(1));
    c.pop_back();
    CHECK_THROWS_AS(second_places(b, c), WireCell::ValueError);
}

TEST_CASE("vertex finder: nobody votes")
{
    const Input in;
    const auto e = in.event();
    const auto s = first_samples(in.detector, e);
    std::vector<Answer> a;
    for (const auto& x : s) a.push_back(no(x));
    const auto f = first_places(s, a);
    REQUIRE(f.places.size() == 2);    // single cells only
    CHECK(!f.places[0].voted);
    CHECK(f.hot.empty());
    CHECK(second_samples(e, f).boxes.size() == 2);
}

TEST_CASE("vertex finder: what does not fit together is refused")
{
    const float nan = std::numeric_limits<float>::quiet_NaN();
    auto refused = [](auto change) {
        Input in;
        change(in);
        CHECK_THROWS_AS(in.event(), WireCell::ValueError);
    };
    refused([](Input& in) { in.charge.pop_back(); });
    refused([](Input& in) { in.cluster.pop_back(); });
    refused([](Input& in) { in.cloud.q.pop_back(); });
    refused([](Input& in) { in.tracks.pop_back(); });
    refused([&](Input& in) { in.image[0][1] = nan; });
    refused([&](Input& in) { in.charge[0] = nan; });
    refused([&](Input& in) { in.tracks[0][3] = nan; });
    refused([](Input& in) { in.detector.number = 3; });
    const Input in;
    const auto s = first_samples(in.detector, in.event());
    std::vector<Answer> a;
    for (const auto& x : s) a.push_back(no(x));
    a[1].any.pop_back();
    CHECK_THROWS_AS(first_places(s, a), WireCell::ValueError);
    a[1] = no(s[1]);
    a[1].offset[4] = nan;
    CHECK_THROWS_AS(first_places(s, a), WireCell::ValueError);
    a.pop_back();
    CHECK_THROWS_AS(first_places(s, a), WireCell::ValueError);
}
