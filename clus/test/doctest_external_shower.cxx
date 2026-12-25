// pr_ml docs 92 (O825) and 109: shower bodies and trunks from the graph file to the tables of the fit file.
#include "WireCellClus/ExternalShower.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/Units.h"
#include "WireCellUtil/doctest.h"

#include <algorithm>
#include <cstdio>
#include <fstream>
#include <unistd.h>

using namespace WireCell;
using namespace WireCell::Clus;

namespace {
    std::vector<Point> line(double from, double to, double step, double y = 0)
    {
        std::vector<Point> out;
        for (double x = from; x <= to + 1e-9; x += step) out.emplace_back(x * units::mm, y * units::mm, 0);
        return out;
    }
    std::vector<PR::ChargePoint> charge(const std::vector<Point>& l, double density, double dx)
    {
        std::vector<PR::ChargePoint> out;
        for (const auto& p : l) out.push_back({p, density * dx, dx * units::mm});
        return out;
    }
    std::string file(const std::string& more)
    {
        char name[] = "/tmp/doctest_external_shower_XXXXXX.json";
        const int fd = mkstemps(name, 5);
        close(fd);
        std::ofstream(name) << R"({"version": 1, "units": "mm", "vertices": [{"id": 0, "p": [0,0,0]}, {"id": 1, "p": [10,0,0]}],
            "segments": [{"id": 7, "v": [0, 1], "pts": [[0,0,0],[10,0,0]], "type": "shower"}], "clumps": [])" << more << "}";
        return name;
    }
}

TEST_CASE("external shower: charge per length of a trunk")
{
    const auto path = line(0, 60, 5);
    auto pts = charge(line(2.5, 57.5, 5), 100, 5);      // 100 electrons per mm along the whole path
    auto q = PR::trunk_dqdx(path, pts, 10 * units::mm, 10 * units::mm, 10);
    REQUIRE(q.size() == 10);
    for (int k = 0; k < 6; ++k) CHECK(q[k] * units::mm == doctest::Approx(100));
    for (int k = 6; k < 10; ++k) CHECK(q[k] == -1);      // the trunk ends at 60 mm

    SUBCASE("a line beside it is added") {
        const auto more = charge(line(2.5, 57.5, 5, 6), 50, 5);
        pts.insert(pts.end(), more.begin(), more.end());
        q = PR::trunk_dqdx(path, pts, 10 * units::mm, 10 * units::mm, 10);
        for (int k = 0; k < 6; ++k) CHECK(q[k] * units::mm == doctest::Approx(150));
    }
    SUBCASE("a line farther than the reach is not") {
        const auto more = charge(line(2.5, 57.5, 5, 11), 50, 5);
        pts.insert(pts.end(), more.begin(), more.end());
        q = PR::trunk_dqdx(path, pts, 10 * units::mm, 10 * units::mm, 10);
        CHECK(q[2] * units::mm == doctest::Approx(100));
    }
    SUBCASE("the point of a junction, listed by every segment that ends there, counts once") {
        const auto again = pts;
        pts.insert(pts.end(), again.begin(), again.end());
        q = PR::trunk_dqdx(path, pts, 10 * units::mm, 10 * units::mm, 10);
        CHECK(q[3] * units::mm == doctest::Approx(100));
    }
    SUBCASE("a negative charge is no end of the trunk") {
        pts = charge(line(2.5, 57.5, 5), -100, 5);
        q = PR::trunk_dqdx(path, pts, 10 * units::mm, 10 * units::mm, 10);
        CHECK(q[0] * units::mm == doctest::Approx(-100));
        CHECK(q[5] * units::mm == doctest::Approx(-100));
    }
    CHECK(PR::trunk_dqdx({}, pts, 10 * units::mm, 10 * units::mm, 3) == std::vector<double>{-1, -1, -1});
}

TEST_CASE("external shower: segments joined from the trunk's start")
{
    const auto a = line(0, 20, 5);
    auto b = line(20, 40, 5);
    std::reverse(b.begin(), b.end());                     // stands the other way round in the file
    const auto l = PR::join_segments({a, b}, Point(0, 0, 0));
    REQUIRE(l.size() == 10);
    CHECK(l.front().x() == doctest::Approx(0));
    CHECK(l.back().x() == doctest::Approx(40 * units::mm));
    for (size_t i = 1; i < l.size(); ++i) CHECK(l[i].x() >= l[i - 1].x());
}

TEST_CASE("external shower: bodies and trunks of the graph file")
{
    const std::string plain = file("");
    auto eg = PR::read_external_graph(plain);
    CHECK(eg.bodies.empty());
    CHECK(eg.trunks.empty());

    const std::string body = R"(, "bodies": [{"id": 1, "cluster": 3, "trunk": 1, "n_points": 900, "start": [1,2,3], "axis": [0,0,1], "length": 120, "width": 15,
        "charge": [10, 20, 30], "charge_plane": 2, "profile_step": 20, "profile": [5, 6], "segments": [7]}],
        "trunks": [{"id": 1, "cluster": 3, "body": 1, "n_points": 1500, "found": true, "segments": [7], "start": [0,0,0], "axis": [1,0,0], "length": 10, "to_core": -1}])";
    const std::string full = file(body);
    eg = PR::read_external_graph(full);
    REQUIRE(eg.bodies.size() == 1);
    REQUIRE(eg.trunks.size() == 1);
    CHECK(eg.bodies[0].charge[2] == 30);
    CHECK(eg.bodies[0].length == doctest::Approx(120 * units::mm));
    CHECK(eg.bodies[0].axis.z() == doctest::Approx(1));
    CHECK(eg.bodies[0].profile.size() == 2);
    CHECK(eg.trunks[0].found);
    CHECK(eg.trunks[0].to_core == -1);
    CHECK(eg.segments.size() == 1);                        // the fit's own part is read as before

    std::string wrong = body;
    wrong.replace(wrong.find("\"segments\": [7]"), 15, "\"segments\": [8]");
    const std::string bad = file(wrong);
    CHECK_THROWS_AS(PR::read_external_graph(bad), ValueError);
    for (const auto& f : {plain, full, bad}) std::remove(f.c_str());
}
