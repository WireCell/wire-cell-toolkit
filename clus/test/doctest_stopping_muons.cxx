// StoppingMuons and ClusteringStoppingMuons (pr_ml doc 123, O1155, O1158, O1159): made-up trees with every case a row or a missing row can have.
#include "WireCellClus/Facade.h"
#include "WireCellClus/IEnsembleVisitor.h"
#include "WireCellClus/ParticleTable.h"
#include "WireCellClus/ParticleTree.h"
#include "WireCellClus/StoppingMuons.h"
#include "WireCellIface/IAnodeFace.h"
#include "WireCellIface/IAnodePlane.h"
#include "WireCellIface/IConfigurable.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/PluginManager.h"
#include "WireCellUtil/PointTree.h"
#include "WireCellUtil/Units.h"
#include "WireCellUtil/doctest.h"

#include <cmath>
#include <map>
#include <random>
#include <tuple>
#include <vector>

using namespace WireCell;
using namespace WireCell::Clus;
using StoppingMuons::Point3;

namespace {
    constexpr double kShift = 250;    // mm, place less raw x

    // A detector of two drift volumes that meet at x = 0, 3 m each, open from y = 0 to 6 m and z = 0 to 4 m
    StoppingMuons::Settings settings(bool readout = true)
    {
        StoppingMuons::Settings s;
        s.low = {-3000, 0, 0};
        s.high = {3000, 6000, 4000};
        if (readout) s.arrivals = {{-3010, 1000}, {3010, -1000}};
        return s;
    }
    struct Made {
        std::vector<ParticleTable::Row> tree;
        StoppingMuons::Image image;
        std::map<int, Point3> starts;
        /// a straight piece from a to b, a point every 10 mm
        int piece(const Point3& a, const Point3& b, int parent, int link, int group = 0, int kind = 0, double shift = kShift)
        {
            ParticleTable::Row r;
            r.piece = tree.size();
            r.old = r.piece;
            r.group = group;
            r.kind = kind;
            r.parent = parent;
            r.link = link;
            r.q = 1000;
            tree.push_back(r);
            const double d = std::hypot(b[0] - a[0], b[1] - a[1], b[2] - a[2]);
            const int n = std::max(1, static_cast<int>(std::lround(d / 10)));
            for (int i = 0; i <= n; ++i) {
                Point3 x;
                for (int k = 0; k < 3; ++k) x[k] = a[k] + (b[k] - a[k]) * i / n;
                image.points.push_back(x);
                image.raw_x.push_back(x[0] - shift);
                image.volume.push_back(x[0] < 0 ? 0 : 1);
                image.piece.push_back(r.piece);
            }
            return r.piece;
        }
        std::vector<StoppingMuons::Row> find(const StoppingMuons::Settings& s = settings()) const { return StoppingMuons::find(tree, image, starts, s); }
    };
    constexpr int kStart = ParticleTree::kStart, kNone = ParticleTree::kNone;
    using ParticleTree::kDelta;
    using ParticleTree::kFar;
    using ParticleTree::kMichel;
    using ParticleTree::kPrimary;
    using ParticleTree::kPrimaryGap;
    using ParticleTree::kSame;
}  // namespace

TEST_CASE("stopping muons: the two points farthest from each other")
{
    CHECK(StoppingMuons::ends({}).length == 0);
    CHECK(StoppingMuons::ends({{1, 2, 3}}).length == 0);
    const auto same = StoppingMuons::ends({{1, 2, 3}, {1, 2, 3}, {1, 2, 3}});
    CHECK(same.length == 0);
    CHECK(same.a == 0);
    CHECK(same.b == 1);
    // a square: four pairs of sides, two equal diagonals, the lower numbers win
    const auto square = StoppingMuons::ends({{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}});
    CHECK(square.a == 0);
    CHECK(square.b == 2);
    CHECK(square.length == std::sqrt(2.0));
    // against every pair
    std::mt19937 rng(7);
    for (int t = 0; t < 60; ++t) {
        std::uniform_int_distribution<int> many(2, 120), place(-9, 9);
        std::vector<Point3> p(many(rng));
        for (auto& x : p) x = {place(rng) * (t % 2 ? 1. : .1), double(place(rng)), t % 3 ? double(place(rng)) : 0.};
        size_t a = 0, b = 1;
        double best = -1;
        for (size_t i = 0; i < p.size(); ++i) {
            for (size_t j = i + 1; j < p.size(); ++j) {
                const double d = std::sqrt(std::pow(p[i][0] - p[j][0], 2) + std::pow(p[i][1] - p[j][1], 2) + std::pow(p[i][2] - p[j][2], 2));
                if (d > best + 1e-12) {
                    best = d;
                    a = i;
                    b = j;
                }
            }
        }
        const auto e = StoppingMuons::ends(p);
        CHECK(e.length == doctest::Approx(best));
        CHECK(e.a == a);
        CHECK(e.b == b);
    }
}

TEST_CASE("stopping muons: with the electron, and how strict")
{
    Made m;
    const int muon = m.piece({1000, 6000, 2000}, {1000, 4000, 2000}, kStart, kPrimary);
    const int rest = m.piece({1000, 3990, 2000}, {1000, 3000, 2000}, muon, kSame);
    const int electron = m.piece({1010, 2980, 2000}, {1200, 2900, 2000}, rest, kMichel, 0, 2);
    m.piece({1200, 2890, 2000}, {1250, 2890, 2000}, electron, kSame, 0, 2);
    m.piece({1010, 5000, 2000}, {1100, 5000, 2000}, muon, kDelta, 0, 2);
    const auto rows = m.find();    // no start is needed
    REQUIRE(rows.size() == 1);
    const auto& r = rows[0];
    CHECK(r.muon == muon);
    CHECK(r.electron == electron);
    CHECK(r.strict == 1);
    CHECK(r.direct == 1);
    CHECK(r.stop_by == StoppingMuons::kElectron);
    CHECK(r.length == doctest::Approx(3000));
    CHECK(r.along == 1);
    CHECK(r.stop_y == 3000);
    CHECK(r.entry_y == 6000);
    CHECK(r.face == doctest::Approx(2000));    // the nearest face is x = 3000
    CHECK(r.edge == doctest::Approx(1750));    // raw x 750 lies nearer to the last arrival at -1000
    CHECK(r.gap == doctest::Approx(std::hypot(10, 20)));
    CHECK(r.q == 2000);
    CHECK(r.q_electron == 2000);
    CHECK(m.find(settings(false)).at(0).edge == -1);

    auto s = settings();
    s.length = 3001;
    CHECK(m.find(s).at(0).strict == 0);    // stays, without the word
    s = settings();
    s.near = 20;
    CHECK(m.find(s).at(0).strict == 0);

    SUBCASE("a second electron is a row of its own, and no muon without one is told beside")
    {
        m.starts[0] = {1000, 6000, 2000};
        const int other = m.piece({1000, 6000, 2010}, {1000, 6000, 2100}, muon, kMichel, 0, 2);
        const auto two = m.find();
        REQUIRE(two.size() == 2);
        CHECK(two[0].electron == electron);
        CHECK(two[1].electron == other);
        CHECK(two[1].stop_y == 6000);    // the end next to it, whatever the start says
        CHECK(two[1].face == 0);
    }
    SUBCASE("no electron: another link, or it hangs from a part that does not hang from the start")
    {
        m.tree[electron].link = kDelta;
        CHECK(m.find().empty());
        m.tree[electron].link = kMichel;
        m.tree[muon].parent = kNone;
        m.tree[muon].link = kFar;
        CHECK(m.find().empty());
    }
}

TEST_CASE("stopping muons: near a face the pair stays and says how far")
{
    Made m;
    const int muon = m.piece({1000, 1500, 2000}, {1000, 40, 2000}, kStart, kPrimaryGap);
    m.piece({1010, 30, 2000}, {1100, 20, 2000}, muon, kMichel, 0, 2);
    m.starts[0] = {1000, 1500, 2000};
    const auto rows = m.find();
    REQUIRE(rows.size() == 1);
    CHECK(rows[0].electron == 1);
    CHECK(rows[0].face == doctest::Approx(40));
    CHECK(rows[0].direct == 0);
    m.tree[1].link = kDelta;    // without the electron it does not
    CHECK(m.find().empty());
}

TEST_CASE("stopping muons: without the electron")
{
    Made m;
    m.starts = {{0, {-2990, 5000, 1000}}, {1, {500, 6000, 3000}}, {2, {500, 100, 3000}}};
    SUBCASE("the end far from the start is the stop")
    {
        const int a = m.piece({-1000, 4000, 1000}, {-2990, 5000, 1000}, kStart, kPrimary);
        const auto rows = m.find();
        REQUIRE(rows.size() == 1);
        CHECK(rows[0].muon == a);
        CHECK(rows[0].electron == -1);
        CHECK(rows[0].stop_by == StoppingMuons::kFarFromStart);
        CHECK(rows[0].stop_x == -1000);
        CHECK(rows[0].gap == -1);
        CHECK(rows[0].strict == 0);
        CHECK(rows[0].face == doctest::Approx(1000));
        CHECK(rows[0].edge == doctest::Approx(1760));    // raw x -1250 in the volume at negative x
        m.starts.clear();
        CHECK(m.find().empty());    // which end is the stop is not known
    }
    SUBCASE("too short, through to a face, or cut off by the readout")
    {
        m.piece({500, 6000, 3000}, {500, 5010, 3000}, kStart, kPrimary, 1);    // 990 mm
        CHECK(m.find().empty());
        m.piece({500, 6000, 3000}, {500, 90, 3000}, kStart, kPrimary, 1);    // ends 90 mm inside
        CHECK(m.find().empty());
        m.piece({500, 6000, 3000}, {500, 100, 3000}, kStart, kPrimary, 1);    // 100 mm inside stays
        CHECK(m.find().size() == 1);
    }
    SUBCASE("50 mm from an arrival is cut off, a little more is not; without arrivals nobody is")
    {
        const double end = -1000 + 50 + kShift;    // raw x of the end: 50 mm from the last arrival
        m.piece({500, 6000, 3000}, {500, 4000, 3000}, kStart, kPrimary, 1);
        m.tree[0].link = kSame;    // joined to the next piece
        m.tree[0].parent = 1;
        m.piece({500, 4000, 3000}, {end, 4000, 3000}, kStart, kPrimary, 1);    // along the drift, so that its last point has a cell of its own
        for (size_t i = 0; i < m.image.volume.size(); ++i) m.image.volume[i] = 1;    // across x = 0, but read out from there
        CHECK(m.find().empty());
        CHECK(m.find(settings(false)).size() == 1);
        auto s = settings();
        s.edge = 49;
        const auto rows = m.find(s);
        REQUIRE(rows.size() == 1);
        CHECK(rows[0].edge == doctest::Approx(50));
        CHECK(rows[0].muon == 1);    // the piece that the other hangs from
    }
    SUBCASE("a loose chain of clumps is told by its share of track lines")
    {
        const int a = m.piece({500, 100, 3000}, {500, 2100, 3000}, kStart, kPrimaryGap, 2, 2);
        m.piece({500, 1100, 3010}, {500, 1590, 3010}, a, kSame, 2, 0);    // 5 of its 20 steps
        const auto rows = m.find();
        REQUIRE(rows.size() == 1);
        CHECK(rows[0].along == doctest::Approx(.25));
        CHECK(rows[0].direct == 0);
    }
}

TEST_CASE("stopping muons: the marks say where stop and entry lie, and change nothing else")
{
    using StopMarks::Point2;
    Made m;
    const int muon = m.piece({1000, 6000, 2000}, {1000, 3000, 2000}, kStart, kPrimary, 0);
    m.piece({1010, 2980, 2000}, {1200, 2900, 2000}, muon, kMichel, 0, 2);
    m.piece({-1000, 6100, 1000}, {-1000, 4000, 1000}, kStart, kPrimary, 1);    // comes in from outside the box
    m.piece({700, 5000, 500}, {-200, 2000, 500}, kStart, kPrimary, 2);         // its time puts the stop behind the cathode
    for (size_t i = 0; i < m.image.volume.size(); ++i) {
        if (m.image.piece[i] == 3) m.image.volume[i] = 1;
    }
    m.starts = {{1, {-1000, 6100, 1000}}, {2, {700, 5000, 500}}};
    const auto plain = m.find();
    REQUIRE(plain.size() == 3);
    auto s = settings();
    StopMarks::Ground left, right;
    left.cathode_x = -5;
    left.drift_sign = 1;
    right.cathode_x = 5;
    right.drift_sign = -1;
    right.seams.push_back({{0, 2010}, {6000, 2030}});
    left.dead.push_back({{3900, 900}, {4100, 900}, {4100, 1100}, {3900, 1100}});
    s.grounds = {left, right};
    auto rows = m.find(s);
    REQUIRE(rows.size() == 3);
    for (size_t i = 0; i < 3; ++i) {
        CHECK(std::tie(rows[i].group, rows[i].muon, rows[i].electron, rows[i].strict, rows[i].length, rows[i].face, rows[i].edge, rows[i].gap, rows[i].stop_x, rows[i].entry_y) ==
              std::tie(plain[i].group, plain[i].muon, plain[i].electron, plain[i].strict, plain[i].length, plain[i].face, plain[i].edge, plain[i].gap, plain[i].stop_x, plain[i].entry_y));
        CHECK(plain[i].seam == -1);
    }
    CHECK(rows[0].electron >= 0);
    CHECK(rows[0].seam == doctest::Approx(10));
    CHECK(rows[0].dead == -1);    // a dead area on the other side only
    CHECK(rows[0].cathode == doctest::Approx(995));
    CHECK(rows[0].entry_face == doctest::Approx(0));    // on a face
    CHECK(rows[1].electron == -1);
    CHECK(rows[1].seam == -1);    // one area alone on this side
    CHECK(rows[1].dead == 0);     // inside
    CHECK(rows[1].cathode == doctest::Approx(995));
    CHECK(rows[1].entry_face == doctest::Approx(-100));    // outside
    CHECK(rows[2].cathode == rows[2].stop_x - 5);          // behind it; the stop is a cell, up to 10 mm from the last point
    CHECK(rows[2].cathode < -190);
    CHECK(rows[2].seam == doctest::Approx(1510));
    CHECK(rows[2].entry_face == doctest::Approx(500));
    s.grounds.pop_back();
    CHECK_THROWS_AS(m.find(s), ValueError);
}

TEST_CASE("stopping muons: what does not fit is refused")
{
    Made m;
    m.piece({1000, 6000, 2000}, {1000, 4000, 2000}, kStart, kPrimary);
    auto s = settings();
    s.high[1] = 0;
    CHECK_THROWS_AS(m.find(s), ValueError);
    s = settings();
    s.arrivals.pop_back();
    CHECK_THROWS_AS(m.find(s), ValueError);
    auto bad = m;
    bad.image.piece[3] = 1;
    CHECK_THROWS_AS(bad.find(), ValueError);
    bad = m;
    bad.image.raw_x.pop_back();
    CHECK_THROWS_AS(bad.find(), ValueError);
    bad = m;
    bad.image.piece[3] = -1;    // a point of no piece is left out
    CHECK(bad.find().empty());
    CHECK(StoppingMuons::find({}, {}, {}, settings()).empty());
}

namespace {
    const int kLeft = WirePlaneId(kAllLayers, 0, 0).ident(), kRight = WirePlaneId(kAllLayers, 1, 1).ident();
    Configuration pair(double a, double b)
    {
        Configuration c;
        c.append(a * units::mm);
        c.append(b * units::mm);
        return c;
    }
    Configuration config()
    {
        Configuration c;
        const auto volume = [](double anode, int sign, int side) {
            Configuration v, f;
            v["anode_x"] = anode * units::mm;
            v["cathode_x"] = 0.0;
            v["drift_sign"] = sign;
            f.append(side);
            f.append(side);
            v["faces"].append(f);
            return v;
        };
        c["volumes"].append(volume(-3000, 1, 0));
        c["volumes"].append(volume(3000, -1, 1));
        for (const auto& corner : {Point3{-3000, 0, 0}, Point3{3000, 6000, 4000}}) {
            Configuration p;
            for (double x : corner) p.append(x * units::mm);
            c["box"].append(p);
        }
        c["arrivals"].append(pair(-3010, 1000));
        c["arrivals"].append(pair(3010, -1000));
        return c;
    }
    IEnsembleVisitor::pointer component(const Configuration& change)
    {
        PluginManager::instance().add("WireCellClus");
        auto c = Factory::lookup<IConfigurable>("ClusteringStoppingMuons", "doctest");
        auto cfg = c->default_configuration();
        for (const auto& key : change.getMemberNames()) cfg[key] = change[key];
        c->configure(cfg);
        return Factory::find_tn<IEnsembleVisitor>("ClusteringStoppingMuons:doctest");
    }
    /// Anodes that know nothing but their faces' areas
    struct Face : public IAnodeFace {
        int a, f;
        BoundingBox box;
        RayGrid::Coordinates grid;
        Face(int anode, int face, const Point& low, const Point& high)
          : a(anode)
          , f(face)
          , box(Ray(low, high))
        {
        }
        int ident() const override { return f; }
        int which() const override { return f; }
        int dirx() const override { return 1; }
        int anode() const override { return a; }
        int nplanes() const override { return 0; }
        IWirePlane::pointer plane(int) const override { return nullptr; }
        IWirePlane::vector planes() const override { return {}; }
        BoundingBox sensitive() const override { return box; }
        const RayGrid::Coordinates& raygrid() const override { return grid; }
    };
    struct Anode : public IAnodePlane {
        int a;
        IAnodeFace::vector own;
        Anode(int anode, const IAnodeFace::vector& faces)
          : a(anode)
          , own(faces)
        {
        }
        int ident() const override { return a; }
        int nfaces() const override { return own.size(); }
        IAnodeFace::pointer face(int ident) const override
        {
            for (const auto& x : own) {
                if (x->ident() == ident) return x;
            }
            return nullptr;
        }
        IAnodeFace::vector faces() const override { return own; }
        WirePlaneId resolve(int) const override { return WirePlaneId(0); }
        std::vector<int> channels() const override { return {}; }
        IChannel::pointer channel(int) const override { return nullptr; }
        IWire::vector wires(int) const override { return {}; }
    };
    /// A dead area of this face
    void dead_area(Facade::Grouping& g, const WirePlaneId& wpid, const std::vector<double>& y, const std::vector<double>& z)
    {
        using PointCloud::Array;
        auto& c = g.make_child();
        auto& b = c.make_child();
        const std::vector<Facade::float_t> nought{0};
        const std::vector<Facade::int_t> zero{0};
        PointCloud::Dataset scalar({{"charge", Array(nought)}, {"center_x", Array(nought)}, {"center_y", Array(nought)}, {"center_z", Array(nought)}, {"npoints", Array(zero)}, {"wpid", Array(std::vector<Facade::int_t>{wpid.ident()})}});
        for (const std::string k : {"slice_index_min", "slice_index_max", "u_wire_index_min", "u_wire_index_max", "v_wire_index_min", "v_wire_index_max", "w_wire_index_min", "w_wire_index_max", "max_wire_interval",
                                    "min_wire_interval", "max_wire_type", "min_wire_type"}) scalar.add(k, Array(zero));
        b.value().local_pcs()["scalar"] = scalar;
        b.value().local_pcs()["corner"] = PointCloud::Dataset({{"x", Array(std::vector<double>(y.size(), 0.0))}, {"y", Array(y)}, {"z", Array(z)}});
    }
    /// The made-up image as clusters of the graph, one per piece
    void fill(Facade::Grouping& g, const Made& m)
    {
        for (const auto& row : m.tree) {
            std::vector<double> x, raw, y, z;
            std::vector<int> wpid, piece;
            for (size_t i = 0; i < m.image.points.size(); ++i) {
                if (m.image.piece[i] != row.piece) continue;
                x.push_back(m.image.points[i][0]);
                raw.push_back(m.image.raw_x[i]);
                y.push_back(m.image.points[i][1]);
                z.push_back(m.image.points[i][2]);
                wpid.push_back(m.image.volume[i] ? kRight : kLeft);
                piece.push_back(row.piece);
            }
            auto& c = g.make_child();
            c.set_ident(row.piece + 1);
            c.set_cluster_id(row.piece + 1);
            auto& pcs = c.local_pcs();
            pcs["graph_pc"] = PointCloud::Dataset({{"x", PointCloud::Array(x)}, {"x_raw", PointCloud::Array(raw)}, {"y", PointCloud::Array(y)}, {"z", PointCloud::Array(z)}, {"wpid", PointCloud::Array(wpid)}});
            pcs["mlpr"] = PointCloud::Dataset({{"q", PointCloud::Array(std::vector<double>(x.size(), 1000.0))}});
            pcs["pf_points"] = PointCloud::Dataset({{"piece", PointCloud::Array(piece)}});
        }
        ParticleTable::store(g, m.tree);
    }
}  // namespace

TEST_CASE("clustering stopping muons: the component gives the library's rows")
{
    Made m;
    const int muon = m.piece({1000, 6000, 2000}, {1000, 3000, 2000}, kStart, kPrimary, 0);
    m.piece({1010, 2980, 2000}, {1200, 2900, 2000}, muon, kMichel, 0, 2);
    m.piece({-2990, 5000, 1000}, {-1000, 4000, 1000}, kStart, kPrimary, 1);
    m.starts[1] = {-2990, 5000, 1000};
    PointCloud::Tree::Points::node_t root;
    auto* ensemble = root.value.facade<Facade::Ensemble>();
    auto& g = ensemble->make_grouping("live");
    component(config())->visit(*ensemble);    // no tree: nothing
    CHECK(!g.has_pc("stopping_muons"));
    fill(g, m);
    component(config())->visit(*ensemble);
    CHECK(StoppingMuons::load(g).size() == 1);    // no starts: only the pair
    g.local_pcs()["ia_starts"] = PointCloud::Dataset({{"group", PointCloud::Array(std::vector<int>{0, 1})}, {"found", PointCloud::Array(std::vector<int>{0, 1})}, {"x", PointCloud::Array(std::vector<double>{0, -2990})},
                                                      {"y", PointCloud::Array(std::vector<double>{0, 5000})}, {"z", PointCloud::Array(std::vector<double>{0, 1000})}});
    component(config())->visit(*ensemble);
    const auto got = StoppingMuons::load(g), want = m.find();
    REQUIRE(got.size() == 2);
    REQUIRE(want.size() == 2);
    for (size_t i = 0; i < 2; ++i) {
        CHECK(got[i].group == want[i].group);
        CHECK(got[i].muon == want[i].muon);
        CHECK(got[i].electron == want[i].electron);
        CHECK(got[i].strict == want[i].strict);
        CHECK(got[i].direct == want[i].direct);
        CHECK(got[i].stop_by == want[i].stop_by);
        for (auto key : {&StoppingMuons::Row::length, &StoppingMuons::Row::along, &StoppingMuons::Row::face, &StoppingMuons::Row::edge, &StoppingMuons::Row::gap, &StoppingMuons::Row::q, &StoppingMuons::Row::q_electron,
                         &StoppingMuons::Row::entry_y, &StoppingMuons::Row::stop_x}) CHECK(got[i].*key == doctest::Approx(want[i].*key).epsilon(1e-4));
    }
    auto longer = config();
    longer["length"] = 2.5 * units::m;    // in the toolkit's unit
    component(longer)->visit(*ensemble);
    CHECK(StoppingMuons::load(g).size() == 1);

    auto bad = config();
    bad.removeMember("box");
    CHECK_THROWS_AS(component(bad), ValueError);
    bad = config();
    bad["arrivals"].resize(1);
    CHECK_THROWS_AS(component(bad), ValueError);
    bad = config();
    std::swap(bad["box"][0], bad["box"][1]);
    CHECK_THROWS_AS(component(bad), ValueError);
    g.children()[0]->local_pcs().erase("pf_points");
    CHECK_THROWS_AS(component(config())->visit(*ensemble), ValueError);
}

TEST_CASE("clustering stopping muons: the marks come from the anodes and the dead areas, if asked for")
{
    Made m;
    const int muon = m.piece({1000, 6000, 2000}, {1000, 3000, 2000}, kStart, kPrimary, 0);
    m.piece({1010, 2980, 2000}, {1200, 2900, 2000}, muon, kMichel, 0, 2);
    PointCloud::Tree::Points::node_t root;
    auto* ensemble = root.value.facade<Facade::Ensemble>();
    auto& g = ensemble->make_grouping("live");
    fill(g, m);
    component(config())->visit(*ensemble);
    for (const char* k : {"seam", "dead", "cathode", "entry_face"}) CHECK(!g.get_pc("stopping_muons").has(k));    // not asked for, not there
    const auto keys = g.get_pc("stopping_muons").keys();

    auto cfg = config();
    cfg["marks"] = true;
    Configuration face;    // the side at positive x gets a second anode; its first one is 1, face 1
    face.append(3);
    face.append(1);
    cfg["volumes"][1]["faces"].append(face);
    const auto area = [](int a, int f, double z0, double z1) { return IAnodeFace::pointer(new Face(a, f, Point(0, 0, z0), Point(1, 6000, z1))); };
    g.set_anodes({std::make_shared<Anode>(0, IAnodeFace::vector{area(0, 0, 0, 4000)}), std::make_shared<Anode>(1, IAnodeFace::vector{area(1, 1, 0, 2010)}), std::make_shared<Anode>(3, IAnodeFace::vector{area(3, 1, 2030, 4000)})});
    component(cfg)->visit(*ensemble);    // no dead grouping at all
    auto got = StoppingMuons::load(g);
    REQUIRE(got.size() == 1);
    CHECK(got[0].seam == doctest::Approx(10));
    CHECK(got[0].dead == -1);
    CHECK(got[0].cathode == doctest::Approx(1000));
    CHECK(got[0].entry_face == doctest::Approx(0));
    CHECK(g.get_pc("stopping_muons").keys().size() == keys.size() + 4);

    auto& dead = ensemble->make_grouping("dead");
    dead_area(dead, WirePlaneId(kAllLayers, 0, 0), {2900, 3100, 3100, 2900}, {1900, 1900, 2100, 2100});    // around the stop, on the other side
    component(cfg)->visit(*ensemble);
    CHECK(StoppingMuons::load(g)[0].dead == -1);
    dead_area(dead, WirePlaneId(kAllLayers, 1, 3), {2900, 3100, 3100, 2900}, {2030, 2030, 2100, 2100});
    component(cfg)->visit(*ensemble);
    CHECK(StoppingMuons::load(g)[0].dead == doctest::Approx(30));
    dead_area(dead, WirePlaneId(kAllLayers, 1, 1), {2900, 3100, 2900}, {1900, 2000, 2100});
    component(cfg)->visit(*ensemble);
    CHECK(StoppingMuons::load(g)[0].dead == 0);
    dead_area(dead, WirePlaneId(kAllLayers, 1, 0), {0, 1, 1}, {0, 0, 1});    // of a face in no volume
    CHECK_THROWS_AS(component(cfg)->visit(*ensemble), ValueError);
}
