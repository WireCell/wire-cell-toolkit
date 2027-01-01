// VertexTracks (pr_ml doc 121, O1010) on small made-up tracks with known answers.
#include "WireCellClus/VertexTracks.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/doctest.h"

#include <cmath>
#include <limits>

using namespace WireCell::Clus::VertexTracks;

namespace {
    // A straight segment from a to b: its points between the ends, `step` cm apart, each with `dqdx` electrons per cm
    void segment(std::vector<FitRow>& rows, const Point3& a, const Point3& b, double step, double dqdx)
    {
        const double l = std::hypot(b[0] - a[0], b[1] - a[1], b[2] - a[2]);
        const int n = std::lround(l / step);
        for (int i = 0; i <= n; ++i) {    // with the end points, as in the fit; make_cloud drops them
            const double f = static_cast<double>(i) / n;
            rows.push_back({{a[0] + f * (b[0] - a[0]), a[1] + f * (b[1] - a[1]), a[2] + f * (b[2] - a[2])}, 0.1 * dqdx * step - 1000, false});
        }
    }
    void vertex(std::vector<FitRow>& rows, const Point3& p) { rows.push_back({p, 0, true}); }
    doctest::Approx about(double x) { return doctest::Approx(x).epsilon(1e-4); }
}  // namespace

TEST_CASE("vertex tracks: cloud from the rows of the fit")
{
    std::vector<FitRow> rows;
    segment(rows, {0, 0, 0}, {10, 0, 0}, 0.5, 50000);
    vertex(rows, {0, 0, 0});
    vertex(rows, {10, 0, 0});
    vertex(rows, {0.00001, 0, -0.0});    // the same place as the first
    const auto c = make_cloud(rows);
    CHECK(c.nvertex == 2);
    CHECK(c.points.size() == 2 + 19);    // the segment's two end points are at the vertices
    CHECK(c.points[1][0] == 10);
    CHECK(c.points[2][0] == 0.5f);
    CHECK(c.q[2] == 1500);
    rows.erase(rows.end() - 3, rows.end());
    CHECK(make_cloud(rows).points.empty());    // no vertex, no call
}

TEST_CASE("vertex tracks: nearest, the first of equal ones")
{
    const std::vector<Point3> to{{5, 0, 0}, {1, 1, 0}, {1, -1, 0}, {1, 1, 0}, {-3, 0, 0}};
    const auto n = nearest({{1, 0, 0}, {1, 0.5, 0}, {100, 0, 0}, {-1, 0, 0}}, to);
    CHECK(n[0].first == 1);
    CHECK(n[0].second == about(1));
    CHECK(n[1].first == 1);
    CHECK(n[2].first == 0);
    CHECK(n[2].second == about(95));
    CHECK(n[3].first == 4);
    CHECK(nearest({{0, 0, 0}}, {})[0].first == -1);
}

TEST_CASE("vertex tracks: straight on through a vertex, and a side branch")
{
    // 10 cm + 20 cm in a line, and 8 cm at a right angle where they meet; the charge rises in the last 2.5 cm of the long part
    std::vector<FitRow> rows;
    const Point3 a{0, 0, 0}, m{10, 0, 0}, b{30, 0, 0}, s{10, 8, 0};
    for (const auto& p : {a, m, b, s}) vertex(rows, p);
    segment(rows, a, m, 0.5, 50000);
    segment(rows, b, m, 0.5, 50000);    // stored the other way round
    segment(rows, m, s, 0.5, 47500);
    for (auto& r : rows) {
        if (!r.vertex && r.point[0] > 27.4) r.q = 0.1 * 150000 * 0.5 - 1000;
    }
    const auto c = make_cloud(rows);
    const auto cut = cut_segments(c);
    REQUIRE(cut.segments.size() == 3);
    CHECK(cut.nodes.size() == 4);
    const auto tracks = join_segments(cut, c);
    REQUIRE(tracks.size() == 2);
    CHECK(tracks[0].size() == 2);
    CHECK(tracks[0][0] == std::make_pair(0, true));
    CHECK(tracks[0][1] == std::make_pair(1, false));

    const auto r = columns(c, {{4, 1, 0}, {28, 0, 0}, {10, 6, 0}, {4, 2, 0}, {4, 50, 0}});
    // 4 cm from the near end of a track of 30 cm that goes on through the vertex
    CHECK(r[0][kNear] == 1);
    CHECK(r[0][kLogDistance] == about(std::log1p(1)));
    CHECK(r[0][kLogDqdxMip] == about(std::log(50000 / 47500.)));
    CHECK(std::abs(r[0][kLogDqdxTrack]) < 1e-4);
    CHECK(r[0][kLogToNearEnd] == about(std::log1p(4)));
    CHECK(r[0][kLogToFarEnd] == about(std::log1p(26)));
    CHECK(r[0][kLogOthersNearEnd] == 0);
    CHECK(r[0][kLogLength] == about(std::log1p(30)));
    CHECK(std::abs(r[0][kRiseNearEnd]) < 1e-4);
    CHECK(r[0][kRiseFarEnd] == about(r[1][kRiseNearEnd]));
    CHECK(r[1][kRiseNearEnd] > 0.9);    // mean of 3 cm, most of them three times as high
    CHECK(r[1][kRiseNearEnd] < std::log(3));
    CHECK(r[1][kLogDqdxTrack] == about(std::log(3)));
    CHECK(r[1][kLogToNearEnd] == about(std::log1p(2)));
    // the side branch: 2 cm from its free end; at the other end two more segments meet
    CHECK(std::abs(r[2][kLogDqdxMip]) < 1e-4);
    CHECK(r[2][kLogToNearEnd] == about(std::log1p(2)));
    CHECK(r[2][kLogOthersNearEnd] == 0);
    CHECK(r[2][kLogOthersFarEnd] == about(std::log1p(2)));
    CHECK(r[2][kLogLength] == about(std::log1p(8)));
    // 2 cm away is not near
    CHECK(r[3][kNear] == 0);
    CHECK(r[3][kLogDistance] == about(std::log1p(2)));
    CHECK(r[3][kLogLength] == 0);
    CHECK(r[4][kLogDistance] == about(std::log1p(std::hypot(6, 42.5))));    // to the last point of the side branch, 7.5 cm up
    CHECK(r[4][kNear] == 0);
}

TEST_CASE("vertex tracks: a bend of more than 30 degrees ends a track")
{
    for (const double degrees : {25.0, 35.0}) {
        std::vector<FitRow> rows;
        const double t = degrees * M_PI / 180;
        const Point3 a{0, 0, 0}, m{10, 0, 0}, b{10 + 10 * std::cos(t), 10 * std::sin(t), 0};
        for (const auto& p : {a, m, b}) vertex(rows, p);
        segment(rows, a, m, 0.5, 50000);
        segment(rows, m, b, 0.5, 50000);
        const auto c = make_cloud(rows);
        CHECK(join_segments(cut_segments(c), c).size() == (degrees < 30 ? 1 : 2));
        // a track cuts the corner, from the last point before the vertex to the first behind it
        CHECK(columns(c, {{5, 0, 0}})[0][kLogLength] == about(std::log1p(degrees < 30 ? 19 + std::cos(t / 2) : 10)));
    }
}

TEST_CASE("vertex tracks: closed loop, single point, end without a vertex, nothing")
{
    // a closed circle: both ends at one vertex
    std::vector<FitRow> rows;
    vertex(rows, {10, 0, 0});
    for (int i = 0; i <= 120; ++i) rows.push_back({{10 * std::cos(i * M_PI / 60), 10 * std::sin(i * M_PI / 60), 0}, 1500, false});
    auto c = make_cloud(rows);
    auto cut = cut_segments(c);
    REQUIRE(cut.segments.size() == 1);
    CHECK(cut.segments[0].node == std::array<int, 2>{0, 0});
    CHECK(columns(c, {{-10, 0, 0}})[0][kLogOthersNearEnd] == about(std::log1p(1)));

    // two half circles between two vertices: each goes straight on into the other, at both ends
    vertex(rows, {-10, 0, 0});
    c = make_cloud(rows);
    cut = cut_segments(c);
    REQUIRE(cut.segments.size() == 2);
    const auto loop = join_segments(cut, c);
    REQUIRE(loop.size() == 1);
    CHECK(loop[0].size() == 2);

    // one fit point between two vertices; and one far from any vertex, which gets a node of its own
    rows.clear();
    vertex(rows, {0, 0, 0});
    vertex(rows, {1, 0, 0});
    rows.push_back({{0.5, 0, 0}, 1500, false});
    rows.push_back({{20, 0, 0}, -1000, false});
    c = make_cloud(rows);
    cut = cut_segments(c);
    CHECK(cut.segments.size() == 2);
    CHECK(cut.nodes.size() == 3);
    const auto r = columns(c, {{0.5, 0, 0}, {20, 0, 0}});
    CHECK(r[0][kLogLength] == about(std::log1p(1)));
    CHECK(r[0][kLogToNearEnd] == about(std::log1p(0.5)));
    CHECK(r[1][kLogLength] == 0);
    CHECK(r[1][kLogDqdxMip] == about(std::log(5000 / 47500.)));    // 500 e at least, on 0.1 cm at least
    for (const auto& row : r) {
        for (float v : row) CHECK(std::isfinite(v));
    }

    // no fit point, no cloud
    const Cloud nothing;
    const auto none = columns(nothing, {{0, 0, 0}})[0];
    CHECK(none[kNear] == 0);
    CHECK(none[kLogDistance] == about(std::log1p(1000)));
    CHECK(none[kLogLength] == 0);
    CHECK(columns(c, {}).empty());
}

TEST_CASE("vertex tracks: the clusters of a group")
{
    using Groups = std::map<int, std::vector<int>>;
    const std::vector<Point3> points{{0, 0, 0}, {10, 0, 0}, {20, 0, 0}};
    const std::vector<int> group{4, 7, -1};
    // cluster 3: two of three in group 4; cluster 1: one and one, exactly half of it in each: none; cluster 9: all in group 7; cluster 8: where no group is
    const std::vector<Point3> image{{1, 0, 0}, {2, 0, 0}, {9, 0, 0}, {0, 1, 0}, {10, 1, 0}, {11, 0, 0}, {19, 0, 0}, {0, 0, 1}};
    const std::vector<int> cluster{3, 3, 3, 1, 1, 9, 8, 2};
    CHECK(clusters_of_groups(image, cluster, points, group) == Groups{{4, {2, 3}}, {7, {9}}});
    // points without a group count as points of the cluster
    CHECK(clusters_of_groups({{1, 0, 0}, {19, 0, 0}, {21, 0, 0}}, {5, 5, 5}, points, group).empty());
    CHECK(clusters_of_groups({}, {}, points, group).empty());
    CHECK_THROWS_AS(clusters_of_groups(image, {1}, points, group), WireCell::ValueError);
    CHECK_THROWS_AS(clusters_of_groups(image, cluster, points, {1}), WireCell::ValueError);
    CHECK_THROWS_AS(clusters_of_groups(image, cluster, {}, {}), WireCell::ValueError);
    CHECK_THROWS_AS(clusters_of_groups({{std::numeric_limits<double>::quiet_NaN(), 0, 0}}, {1}, points, group), WireCell::ValueError);
}
