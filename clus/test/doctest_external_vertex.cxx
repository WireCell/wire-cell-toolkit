// pr_ml doc 110: the "hold" mark of an external graph's vertex and its knob.
//
// Pins (1) pr_external_vertex_hold = false by default, so that "knob absent => unchanged"; (2) the reader: no mark means false, true is
// kept, anything but true / false is refused; (3) pr_external_vertex_fit = "" by default, the checks of the "fit" list, and join_path.

#include "WireCellUtil/doctest.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/PluginManager.h"
#include "WireCellUtil/Units.h"
#include "WireCellUtil/Exceptions.h"

#include "WireCellIface/IConfigurable.h"

#include "WireCellClus/ExternalGraph.h"
#include "WireCellClus/ExternalVertex.h"

#include <filesystem>
#include <fstream>
#include <string>
#include <utility>
#include <vector>

using namespace WireCell;
using namespace WireCell::Clus;

namespace {
    const char* kProbeHold = "extvertex_probe";   // a private instance name, as in doctest_external_graph

    std::string graph_file(const std::string& name, const std::string& mark)
    {
        const std::string path = (std::filesystem::current_path() / name).string();
        std::ofstream(path) << R"({"version": 1, "units": "mm", "vertices": [{"id": 3, "p": [1, 2, 3])" << mark
                            << R"(}, {"id": 7, "p": [10, 0, 0]}], "segments": [{"id": 0, "v": [3, 7], "pts": [[1, 2, 3], [10, 0, 0]],)"
                            << R"( "type": "track"}], "clumps": []})";
        return path;
    }
}

TEST_CASE("doc 110: pr_external_vertex_hold defaults to false")
{
    PluginManager::instance().add("WireCellClus");
    auto icfg = Factory::lookup<IConfigurable>("TaggerCheckNeutrino", kProbeHold);
    REQUIRE(icfg);
    auto cfg = icfg->default_configuration();
    REQUIRE(cfg.isMember("pr_external_vertex_hold"));
    CHECK(cfg["pr_external_vertex_hold"].asBool() == false);
}

TEST_CASE("doc 110: the hold mark of a vertex is read")
{
    for (const auto& [mark, want] : {std::pair<std::string, bool>{"", false}, {R"(, "hold": false)", false}, {R"(, "hold": true)", true}}) {
        const auto path = graph_file("doctest_external_vertex.json", mark);
        const auto eg = PR::read_external_graph(path);
        REQUIRE(eg.vertices.size() == 2);
        CHECK(eg.vertices[0].hold == want);
        CHECK(eg.vertices[1].hold == false);
        CHECK(eg.vertices[0].p.y() == doctest::Approx(2 * units::mm));
        std::filesystem::remove(path);
    }
}

TEST_CASE("doc 110: a hold mark that is not true or false is refused")
{
    for (const std::string mark : {R"(, "hold": 1)", R"(, "hold": [1, 2, 3])", R"(, "hold": "yes")"}) {
        const auto path = graph_file("doctest_external_vertex_bad.json", mark);
        CHECK_THROWS_AS(PR::read_external_graph(path), ValueError);
        std::filesystem::remove(path);
    }
}

TEST_CASE("doc 110: pr_external_vertex_fit is off by default")
{
    PluginManager::instance().add("WireCellClus");
    auto icfg = Factory::lookup<IConfigurable>("TaggerCheckNeutrino", kProbeHold);
    REQUIRE(icfg);
    auto cfg = icfg->default_configuration();
    REQUIRE(cfg.isMember("pr_external_vertex_fit"));
    CHECK(cfg["pr_external_vertex_fit"].asString() == "");
    CHECK(cfg["pr_external_vertex_fit_max_move"].asDouble() == doctest::Approx(8.0));
    CHECK(cfg["pr_external_vertex_fit_cut"].asDouble() == doctest::Approx(10.0));
}

TEST_CASE("doc 110: the fit list of a vertex is read and checked")
{
    // vertex 3 with two segments, 0 (3-7) and 1 (9-3)
    auto file = [](const std::string& name, const std::string& mark) {
        const std::string path = (std::filesystem::current_path() / name).string();
        std::ofstream(path) << R"({"version": 1, "units": "mm", "vertices": [{"id": 3, "p": [0, 0, 0])" << mark
                            << R"(}, {"id": 7, "p": [10, 0, 0]}, {"id": 9, "p": [0, 10, 0]}], "segments": [)"
                            << R"({"id": 0, "v": [3, 7], "pts": [[0, 0, 0], [10, 0, 0]], "type": "track"},)"
                            << R"({"id": 1, "v": [9, 3], "pts": [[0, 10, 0], [0, 0, 0]], "type": "track"},)"
                            << R"({"id": 2, "v": [7, 9], "pts": [[10, 0, 0], [0, 10, 0]], "type": "track"}], "clumps": []})";
        return path;
    };
    const auto good = file("doctest_external_vertex_fit.json", R"(, "fit": [0, 1])");
    const auto eg = PR::read_external_graph(good);
    REQUIRE(eg.vertices.size() == 3);
    CHECK(eg.vertices[0].fit == std::vector<int>{0, 1});
    CHECK(eg.vertices[1].fit.empty());
    CHECK(eg.vertices[0].hold == false);
    std::filesystem::remove(good);
    // one leg; a segment that does not end there; an unknown one; named twice; not a list; together with hold
    for (const std::string mark : {R"(, "fit": [0])", R"(, "fit": [0, 2])", R"(, "fit": [0, 5])", R"(, "fit": [0, 0])", R"(, "fit": true)",
                                   R"(, "fit": [0, "1"])", R"(, "hold": true, "fit": [0, 1])"}) {
        const auto path = file("doctest_external_vertex_fit_bad.json", mark);
        CHECK_THROWS_AS(PR::read_external_graph(path), ValueError);
        std::filesystem::remove(path);
    }
}

TEST_CASE("doc 110: join_path drops the points near the new vertex and keeps the rest")
{
    std::vector<WireCell::Point> line;
    for (int i = 0; i <= 5; ++i) line.emplace_back(6.0 * i, 0, 0);   // 0, 6, ... 30
    const WireCell::Point p(0, 3, 0);

    const auto a = PR::join_path(line, true, p, 10.0);    // 6 is 6.7 away: dropped; 12 is 12.4 away: the first that stays
    REQUIRE(a.size() == 5);
    CHECK((a[0] - p).magnitude() == doctest::Approx(0.0));
    CHECK(a[1].x() == doctest::Approx(12.0));
    CHECK(a.back().x() == doctest::Approx(30.0));

    std::vector<WireCell::Point> back(line.rbegin(), line.rend());
    const auto b = PR::join_path(back, false, p, 10.0);   // the same path the other way round
    REQUIRE(b.size() == 5);
    CHECK((b.back() - p).magnitude() == doctest::Approx(0.0));
    CHECK(b[3].x() == doctest::Approx(12.0));
    CHECK(b.front().x() == doctest::Approx(30.0));

    const auto c = PR::join_path(line, true, p, 1000.0);   // everything is near: the far end stays
    REQUIRE(c.size() == 2);
    CHECK(c[1].x() == doctest::Approx(30.0));

    const auto d = PR::join_path(line, true, p, 0.0);      // nothing is near: only the old end goes
    REQUIRE(d.size() == 6);
    CHECK(d[1].x() == doctest::Approx(6.0));
}
