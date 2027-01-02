// EntryPoints.h and ClusteringEntryPoints (pr_ml doc 123, O1154, O1166, O1167): made-up images, answers by hand
#include "WireCellUtil/doctest.h"

#include "WireCellClus/EntryPoints.h"
#include "WireCellClus/Facade_Cluster.h"
#include "WireCellClus/Facade_Grouping.h"
#include "WireCellClus/IEnsembleVisitor.h"
#include "WireCellIface/IConfigurable.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/PluginManager.h"
#include "WireCellUtil/PointTree.h"
#include "WireCellUtil/Units.h"

#include <cmath>
#include <limits>
#include <set>
#include <string>
#include <vector>

using namespace WireCell;
using namespace WireCell::Clus;
using EntryPoints::Point3;

namespace {
    struct Made {
        EntryPoints::Image image;
        /// a straight row of points every 5 mm as a piece of its own; its number
        int piece(const Point3& a, const Point3& b, int group, int kind = InterPieces::kTrack)
        {
            const double length = std::sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2]));
            const int n = std::max(1, int(std::lround(length / 5)));
            for (int i = 0; i <= n; ++i) {
                const double t = double(i) / n;
                image.points.push_back({a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1]), a[2] + t * (b[2] - a[2])});
                image.piece.push_back(image.group.size());
            }
            image.group.push_back(group);
            image.kind.push_back(kind);
            return int(image.group.size()) - 1;
        }
    };
    EntryPoints::Settings up(int axis, std::optional<Point3> beam = std::nullopt) { return {axis, beam}; }
    void check_at(const Point3& got, const Point3& want)
    {
        for (int k = 0; k < 3; ++k) CHECK(got[k] == doctest::Approx(want[k]).epsilon(1e-9));
    }
}  // namespace

TEST_CASE("entry points: a cosmic starts at its upper end")
{
    Made m;
    m.piece({1000, 2000, 300}, {-500, 5000, 800}, 0);      // drawn from below
    m.piece({2000, 5900, 100}, {2100, 400, 4000}, 2);      // drawn from above
    auto rows = EntryPoints::find(m.image, {}, up(1));
    REQUIRE(rows.size() == 2);
    CHECK(rows[0].group == 0);
    CHECK(rows[1].group == 2);    // numbers need not be dense
    check_at(rows[0].at, {-500, 5000, 800});
    check_at(rows[1].at, {2000, 5900, 100});
    check_at(rows[0].other, {1000, 2000, 300});    // the lower end
    check_at(rows[1].other, {2100, 400, 4000});
    CHECK(rows[0].by == EntryPoints::kUpperEnd);
    CHECK(rows[0].length == doctest::Approx(std::sqrt(1500. * 1500 + 3000. * 3000 + 500. * 500)));
    rows = EntryPoints::find(m.image, {}, up(0));    // x grows upwards
    check_at(rows[0].at, {1000, 2000, 300});
    check_at(rows[1].at, {2100, 400, 4000});
}

TEST_CASE("entry points: a face does not matter, only the height")
{
    // the image begins late: the upper end is 2 m below the top, the lower one at the bottom face
    Made m;
    m.piece({0, 4000, 2000}, {0, 76.1, 2500}, 0);
    check_at(EntryPoints::find(m.image, {}, up(1)).at(0).at, {0, 4000, 2000});
}

TEST_CASE("entry points: pieces with a track's line are looked at first")
{
    Made m;
    m.piece({0, 1000, 0}, {0, 3000, 0}, 0);
    m.piece({300, 3500, 0}, {400, 4000, 0}, 0, 1);    // a shower piece above it
    check_at(EntryPoints::find(m.image, {}, up(1)).at(0).at, {0, 3000, 0});
    SUBCASE("without a track all pieces count")
    {
        m.image.kind[0] = 2;
        check_at(EntryPoints::find(m.image, {}, up(1)).at(0).at, {400, 4000, 0});
    }
    SUBCASE("a track piece without a point is no track")
    {
        for (auto& p : m.image.piece) {
            if (p == 0) p = -1;
        }
        check_at(EntryPoints::find(m.image, {}, up(1)).at(0).at, {400, 4000, 0});
    }
}

TEST_CASE("entry points: cells, equal heights and small interactions")
{
    SUBCASE("the first point of a box of 10 mm stands for it")
    {
        EntryPoints::Image im;
        im.points = {{1, 2001, 1}, {1, 2009, 1}, {1, 1, 1}};    // 2009 stands in the box of 2001
        im.piece = {0, 0, 0};
        im.group = {0};
        im.kind = {0};
        check_at(EntryPoints::find(im, {}, up(1)).at(0).at, {1, 2001, 1});
    }
    SUBCASE("equally high: the lower number")
    {
        Made m;
        m.piece({500, 1000, 0}, {-500, 1000, 0}, 0);
        check_at(EntryPoints::find(m.image, {}, up(1)).at(0).at, {500, 1000, 0});
    }
    SUBCASE("two pairs equally far apart in 32 bits: the lower numbers, whatever the 64 bits say")
    {
        EntryPoints::Image im;
        im.points = {{0, 0, 0}, {100, 100, 0}, {0, 100, 0}, {100.000001, 0, 0}};    // the second diagonal is longer by less than 32 bits hold
        im.piece = {0, 0, 0, 0};
        im.group = {0};
        im.kind = {0};
        check_at(EntryPoints::find(im, {}, up(1)).at(0).at, {100, 100, 0});
        im.points[3][0] = 100.001;
        check_at(EntryPoints::find(im, {}, up(1)).at(0).at, {0, 100, 0});
    }
    SUBCASE("one point; and no point at all")
    {
        EntryPoints::Image im;
        im.points = {{7, 8, 9}};
        im.piece = {0};
        im.group = {0, 1};
        im.kind = {2, 2};
        const auto rows = EntryPoints::find(im, {}, up(1));
        REQUIRE(rows.size() == 2);
        check_at(rows[0].at, {7, 8, 9});
        CHECK(rows[0].length == 0);
        CHECK(rows[1].by == EntryPoints::kNothing);
    }
}

TEST_CASE("entry points: the beam starts nearest to its nominal entry")
{
    Made m;
    m.piece({948, 1420, 50}, {600, 0, 2000}, 0);                                  // the beam, going down
    m.piece({900, 3000, 50}, {900, 100, 60}, 1);                                  // a cosmic that passes nearby
    m.piece({940, 1420, 20}, {945, 1425, 30}, 0, 2);                              // a clump of the beam's interaction, nearer to the entry
    const auto rows = EntryPoints::find(m.image, {0}, up(0, Point3{948.25, 1419.9, 14.45}));
    check_at(rows.at(0).at, {948, 1420, 50});
    CHECK(rows.at(0).by == EntryPoints::kBeamEntry);
    CHECK(rows.at(0).length == 0);
    CHECK(rows.at(1).by == EntryPoints::kUpperEnd);
    CHECK_THROWS_AS(EntryPoints::find(m.image, {0}, up(0)), ValueError);
}

TEST_CASE("entry points: what does not fit is refused")
{
    Made m;
    m.piece({0, 0, 0}, {0, 100, 0}, 0);
    auto im = m.image;
    im.piece.pop_back();
    CHECK_THROWS_AS(EntryPoints::find(im, {}, up(1)), ValueError);
    im = m.image;
    im.piece[0] = 1;
    CHECK_THROWS_AS(EntryPoints::find(im, {}, up(1)), ValueError);
    im = m.image;
    im.kind.clear();
    CHECK_THROWS_AS(EntryPoints::find(im, {}, up(1)), ValueError);
    CHECK_THROWS_AS(EntryPoints::find(m.image, {}, up(3)), ValueError);
}

TEST_CASE("clustering entry points: the component leaves the table of starts")
{
    PluginManager::instance().add("WireCellClus");
    const auto component = [](const Configuration& change) {
        auto c = Factory::lookup<IConfigurable>("ClusteringEntryPoints", "doctest");
        auto cfg = c->default_configuration();
        for (const auto& key : change.getMemberNames()) cfg[key] = change[key];
        c->configure(cfg);
        return Factory::find_tn<IEnsembleVisitor>("ClusteringEntryPoints:doctest");
    };
    Configuration cfg;
    cfg["up"] = "x";
    PointCloud::Tree::Points::node_t root;
    auto* ensemble = root.value.facade<Facade::Ensemble>();
    auto& g = ensemble->make_grouping("live");
    component(cfg)->visit(*ensemble);    // no interactions: nothing
    CHECK(!g.has_pc("ia_starts"));

    Made m;
    m.piece({-3000, 0, 1000}, {2500, 500, 1500}, 0);
    m.piece({948, 1420, 50}, {600, 0, 2000}, 1);
    for (int p = 0; p < 2; ++p) {
        std::vector<double> x, y, z;
        std::vector<int> piece, group;
        for (size_t i = 0; i < m.image.points.size(); ++i) {
            if (m.image.piece[i] != p) continue;
            x.push_back(m.image.points[i][0]);
            y.push_back(m.image.points[i][1]);
            z.push_back(m.image.points[i][2]);
            piece.push_back(p);
            group.push_back(m.image.group[p]);
        }
        auto& c = g.make_child();
        c.set_cluster_id(p + 1);
        c.local_pcs()["ia_points"] = PointCloud::Dataset({{"x", PointCloud::Array(x)}, {"y", PointCloud::Array(y)}, {"z", PointCloud::Array(z)}, {"piece", PointCloud::Array(piece)}, {"group", PointCloud::Array(group)}});
    }
    g.local_pcs()["ia_pieces"] = PointCloud::Dataset({{"group", PointCloud::Array(m.image.group)}, {"kind", PointCloud::Array(m.image.kind)}});

    cfg["beam"].append(1);
    for (double v : {948.25, 1419.9, 14.45}) cfg["beam_entry"].append(v * units::mm);
    component(cfg)->visit(*ensemble);
    REQUIRE(g.has_pc("ia_starts"));
    const auto whole = [&](const char* k) { const auto v = g.get_pc("ia_starts").get(k)->elements<int>(); return std::vector<int>(v.begin(), v.end()); };
    const auto number = [&](const char* k) { const auto v = g.get_pc("ia_starts").get(k)->elements<double>(); return std::vector<double>(v.begin(), v.end()); };
    CHECK(whole("group") == std::vector<int>{0, 1});
    CHECK(whole("found") == std::vector<int>{1, 1});
    CHECK(whole("finer") == std::vector<int>{0, 0});
    CHECK(whole("neutrino") == std::vector<int>{0, 0});
    CHECK(whole("by") == std::vector<int>{1, 2});
    check_at({number("x")[0], number("y")[0], number("z")[0]}, {2500, 500, 1500});
    check_at({number("x")[1], number("y")[1], number("z")[1]}, {948, 1420, 50});
    for (const char* k : {"cut", "cut_x", "cut_y", "cut_z"}) CHECK(!g.get_pc("ia_starts").has(k));    // not asked for, not there

    g.local_pcs().erase("ia_starts");
    cfg["cut_lower_end"] = true;
    component(cfg)->visit(*ensemble);
    CHECK(whole("finer") == std::vector<int>{0, 0});    // the pieces near the start stay as they are
    CHECK(whole("cut") == std::vector<int>{1, 0});      // not the beam's
    check_at({number("cut_x")[0], number("cut_y")[0], number("cut_z")[0]}, {-3000, 0, 1000});
    check_at({number("x")[0], number("y")[0], number("z")[0]}, {2500, 500, 1500});
    cfg.removeMember("cut_lower_end");

    CHECK_THROWS_AS(component(cfg)->visit(*ensemble), ValueError);    // the table is there already
    g.local_pcs().erase("ia_starts");
    cfg["beam"] = "all";
    component(cfg)->visit(*ensemble);
    CHECK(whole("by") == std::vector<int>{2, 2});

    auto bad = cfg;
    bad.removeMember("beam_entry");
    CHECK_THROWS_AS(component(bad), ValueError);
    bad = cfg;
    bad["up"] = "up";
    CHECK_THROWS_AS(component(bad), ValueError);
    bad = cfg;
    bad["beam"] = "some";
    CHECK_THROWS_AS(component(bad), ValueError);
}
