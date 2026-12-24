// pr_ml doc 110: the tie between neighbouring path points (TrajectoryTie.h; TrackFitting parameter traj_tie_len_2nd, default 0 = off).
//
// The numbers are worked out by hand for equal points 6 mm apart and L = 8 mm (ratio r = (8/6)^4 = 3.16):
//   a wave that flips from point to point keeps 1 / (1 + 16 r) = 0.02;  the direction over 18 mm keeps 0.35 of its scatter;
//   a 30 degree corner without protection is cut by 1.35 mm;  a held end 2 mm aside pulls its neighbours by 1.01 and 0.35 mm.

#include "WireCellUtil/doctest.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellClus/TrackFitting.h"
#include "WireCellClus/TrajectoryTie.h"

#include <cmath>
#include <map>
#include <random>
#include <vector>

using namespace WireCell;
using namespace WireCell::Clus;
using PR::TiePoint;

namespace {
    const double kStep = 6;   // mm
    const Eigen::Matrix3d kOne = Eigen::Matrix3d::Identity();

    TiePoint free_point(const Eigen::Vector3d& start, const Eigen::Vector3d& data_shift, const Eigen::Matrix3d& A)
    {
        TiePoint p;
        p.kind = TiePoint::kFree;
        p.face = {0, 0};
        p.start = start;
        p.A = A;
        p.b = A * data_shift;   // its own solution is data_shift
        return p;
    }

    /// n points on a straight line along z
    std::vector<TiePoint> line(const std::vector<Eigen::Vector3d>& data_shift, const Eigen::Matrix3d& A)
    {
        std::vector<TiePoint> out;
        for (size_t i = 0; i < data_shift.size(); ++i) out.push_back(free_point({1000, -500, 2000 + kStep * i}, data_shift[i], A));
        return out;
    }

    PR::TieResult tie(const std::vector<TiePoint>& p, double L, std::vector<double> spacing = {}, std::vector<double> weight = {})
    {
        if (spacing.empty()) spacing.assign(p.size() - 1, kStep);
        if (weight.empty()) weight.assign(p.size(), 1.0);
        PR::TieOptions o;
        o.length = L;
        return PR::tie_path(p, spacing, weight, o);
    }

    /// 20 points on each leg of a corner of `degrees` in the y-z plane, point 20 is the corner
    std::vector<Point> corner(double degrees)
    {
        std::vector<Point> out;
        const double a = degrees * M_PI / 180;
        for (int i = -20; i <= 20; ++i) {
            const double s = kStep * i;
            out.push_back(i <= 0 ? Point(0, 0, s) : Point(0, s * std::sin(a), s * std::cos(a)));
        }
        return out;
    }
}

TEST_CASE("doc 110 tie: the parameters default to off and go round")
{
    TrackFitting tf;
    CHECK(tf.get_parameter("traj_tie_len_2nd") == 0.0);
    CHECK(tf.get_parameter("traj_tie_bend") == 10.0);
    tf.set_parameter("traj_tie_len_2nd", 8);
    tf.set_parameter("traj_tie_bend", 12);
    CHECK(tf.get_parameter("traj_tie_len_2nd") == 8.0);
    CHECK(tf.get_parameter("traj_tie_bend") == 12.0);
    CHECK_THROWS_AS(tf.set_parameter("traj_tie_len", 8), ValueError);
}

TEST_CASE("doc 110 tie: length 0 solves nothing")
{
    const auto r = tie(line(std::vector<Eigen::Vector3d>(10, {1, 1, 1}), kOne), 0);
    for (char s : r.solved) CHECK(s == 0);
    CHECK(r.chains == 0);
}

TEST_CASE("doc 110 tie: a zig-zag on a straight line goes away")
{
    std::vector<Eigen::Vector3d> d;
    for (int i = 0; i < 41; ++i) d.push_back({0, i % 2 ? 1.0 : -1.0, 0});   // each point alone: 1 mm to either side
    const auto r = tie(line(d, kOne), 8);
    REQUIRE(r.chains == 1);
    for (size_t i = 5; i + 5 < d.size(); ++i) {
        REQUIRE(r.solved[i] == 1);
        CHECK(std::abs(r.shift[i].y()) < 0.1);
        CHECK(std::abs(r.shift[i].x()) < 1e-9);
    }
}

TEST_CASE("doc 110 tie: the direction over 18 mm keeps 0.35 of its scatter at L = 8")
{
    std::mt19937 rng(110);
    std::normal_distribution<double> g(0, 1);
    std::vector<Eigen::Vector3d> d;
    for (int i = 0; i < 4000; ++i) d.push_back({0, g(rng), 0});
    const auto r = tie(line(d, kOne), 8);
    REQUIRE(r.chains == 1);
    double alone = 0, tied = 0;
    for (size_t i = 0; i + 3 < d.size(); ++i) {
        alone += std::pow(d[i + 3].y() - d[i].y(), 2);
        tied += std::pow(r.shift[i + 3].y() - r.shift[i].y(), 2);
    }
    const double ratio = std::sqrt(tied / alone);
    CHECK(ratio > 0.32);
    CHECK(ratio < 0.38);
}

TEST_CASE("doc 110 tie: L means the same along the drift and across the wires")
{
    // a point is held about 80 times more strongly along the drift (x); the same zig-zag in x and y must be treated alike
    Eigen::Matrix3d A = Eigen::Vector3d(80, 1, 1).asDiagonal();
    std::mt19937 rng(7);
    std::normal_distribution<double> g(0, 1);
    std::vector<Eigen::Vector3d> d;
    for (int i = 0; i < 60; ++i) { const double v = g(rng); d.push_back({v, v, 0}); }
    const auto r = tie(line(d, A), 8), one = tie(line(d, kOne), 8);
    REQUIRE(r.chains == 1);
    for (size_t i = 0; i < d.size(); ++i) {
        CHECK(r.shift[i].x() == doctest::Approx(r.shift[i].y()).epsilon(1e-5));
        CHECK(r.shift[i].y() == doctest::Approx(one.shift[i].y()).epsilon(1e-5));
    }
}

TEST_CASE("doc 110 tie: the size of the charge does not change the result")
{
    std::vector<Eigen::Vector3d> d;
    for (int i = 0; i < 20; ++i) d.push_back({0, i % 3 ? 0.5 : -1.0, 0});
    const auto a = tie(line(d, kOne), 8), b = tie(line(d, 1e4 * kOne), 8);
    for (size_t i = 0; i < d.size(); ++i) CHECK(a.shift[i].y() == doctest::Approx(b.shift[i].y()).epsilon(1e-9));
}

TEST_CASE("doc 110 tie: the bend rule reads a corner and keeps it")
{
    const auto path = corner(30);
    const auto angle = PR::bend_angles(path, 30);
    REQUIRE(angle.size() == path.size());
    CHECK(std::isnan(angle.front()));
    CHECK(std::isnan(angle[1]));
    CHECK(std::isnan(angle.back()));
    CHECK(std::abs(angle[10]) < 1e-3);
    CHECK(angle[20] == doctest::Approx(30).epsilon(1e-6));

    CHECK(PR::bend_weight(std::nan(""), 10) == 1);
    CHECK(PR::bend_weight(9.9, 10) == 1);
    CHECK(PR::bend_weight(15, 10) == doctest::Approx(0.5));
    CHECK(PR::bend_weight(20, 10) == 0);
    CHECK(PR::bend_weight(170, 10) == 0);

    std::vector<TiePoint> p;
    std::vector<double> w;
    for (size_t i = 0; i < path.size(); ++i) {
        p.push_back(free_point({path[i].x(), path[i].y(), path[i].z()}, {0, 0, 0}, kOne));   // the data sit on the corner
        w.push_back(PR::bend_weight(angle[i], 10));
    }
    const auto kept = tie(p, 8, {}, w), cut = tie(p, 8);
    REQUIRE(kept.chains == 1);
    double most = 0;
    for (const auto& u : kept.shift) most = std::max(most, u.norm());
    CHECK(most < 1e-6);
    CHECK(cut.shift[20].norm() > 1.30);   // the control: without the rule the corner is cut
    CHECK(cut.shift[20].norm() < 1.40);
}

TEST_CASE("doc 110 tie: a direction that one stretch does not measure is decided by the neighbours")
{
    const Eigen::Matrix3d no_y = Eigen::Vector3d(1, 0, 1).asDiagonal();
    std::vector<TiePoint> p;
    for (int i = 0; i < 25; ++i) {
        const bool blind = i >= 10 && i <= 14;
        // the starting path is 3 mm off in the blind stretch; the other points know y = 0
        p.push_back(free_point({0, blind ? 3.0 : 0.0, kStep * i}, {0, 0, 0}, blind ? no_y : kOne));
    }
    const auto r = tie(p, 8);
    REQUIRE(r.chains == 1);
    for (int i = 10; i <= 14; ++i) CHECK(std::abs(3.0 + r.shift[i].y()) < 0.8);   // alone it stays at 3

    // no point of the chain measures y: nothing to decide with, every point stays at its start
    for (auto& q : p) q = free_point(q.start, {0, 0, 0}, no_y);
    const auto s = tie(p, 8);
    REQUIRE(s.chains == 1);
    for (const auto& u : s.shift) CHECK(std::abs(u.y()) < 1e-6);
}

TEST_CASE("doc 110 tie: nothing crosses a cut")
{
    std::vector<Eigen::Vector3d> d;
    for (int i = 0; i < 24; ++i) d.push_back({0, i % 2 ? 1.0 : -1.0, 0});
    auto other = d;
    for (int i = 12; i < 24; ++i) other[i] = Eigen::Vector3d(0, 7, 0);
    const auto p = line(d, kOne), q = line(other, kOne);
    const auto joined_p = tie(p, 8), joined_q = tie(q, 8);
    CHECK(joined_p.chains == 1);
    CHECK(std::abs(joined_p.shift[11].y() - joined_q.shift[11].y()) > 0.5);   // the control: without a cut the far half matters

    auto check = [&](std::vector<TiePoint> a, std::vector<TiePoint> b, const std::vector<double>& spacing) {
        const auto ra = tie(a, 8, spacing), rb = tie(b, 8, spacing);
        CHECK(ra.chains == 2);
        for (int i = 0; i < 12; ++i) CHECK((ra.shift[i] - rb.shift[i]).norm() == 0);
    };
    std::vector<double> gap(23, kStep);
    gap[11] = 30.5;
    check(p, q, gap);                      // a gap above 30 mm
    auto a = p, b = q;
    for (int i = 12; i < 24; ++i) { a[i].face = {0, 1}; b[i].face = {0, 1}; }
    check(a, b, std::vector<double>(23, kStep));   // another face
}

TEST_CASE("doc 110 tie: a short chain keeps today's result")
{
    const auto four = tie(line(std::vector<Eigen::Vector3d>(4, {0, 1, 0}), kOne), 8);
    CHECK(four.chains == 0);
    CHECK(four.short_chains == 1);
    for (char s : four.solved) CHECK(s == 0);
    CHECK(tie(line(std::vector<Eigen::Vector3d>(5, {0, 1, 0}), kOne), 8).chains == 1);
}

TEST_CASE("doc 110 tie: a held vertex is a neighbour, a free one is not")
{
    auto p = line(std::vector<Eigen::Vector3d>(31, {0, 0, 0}), kOne);
    p[0] = TiePoint();                     // the vertex, 2 mm aside
    p[0].start = Eigen::Vector3d(1000, -498, 2000);
    const auto loose = tie(p, 8);          // free: not in the chain
    REQUIRE(loose.chains == 1);
    CHECK(loose.solved[0] == 0);
    for (const auto& u : loose.shift) CHECK(u.norm() < 1e-9);

    p[0].kind = TiePoint::kKnown;
    p[0].face = {0, 0};
    const auto held = tie(p, 8);
    REQUIRE(held.chains == 1);
    CHECK(held.solved[0] == 0);            // it never moves itself
    CHECK(held.shift[1].y() > 0.95);
    CHECK(held.shift[1].y() < 1.05);
    CHECK(held.shift[2].y() > 0.30);
    CHECK(held.shift[2].y() < 0.38);
    CHECK(std::abs(held.shift[10].y()) < 0.02);
}

// ---- r1d (doc 110 TIEDIAG r1): the tie reads every cell with its own face's wires and leaves out a cell of another time mapping.
// Two faces with the same time mapping and wire numbers 100 apart (a neighbouring readout plane, 5 mm pitch): read with the solve
// face's wires, a cell of the other face says the point is 500 mm aside.
namespace {
    PR::TieGeom wires(double wire_offset, double slope_x = 0.3)
    {
        PR::TieGeom g;
        g.offset_t = 100;
        g.slope_x = slope_x;
        const double per_mm = 1 / 5.0;
        g.slope_y[0] = per_mm * std::sin(M_PI / 3);  g.slope_z[0] = per_mm * std::cos(M_PI / 3);
        g.slope_y[1] = -per_mm * std::sin(M_PI / 3); g.slope_z[1] = per_mm * std::cos(M_PI / 3);
        g.slope_y[2] = 0;                            g.slope_z[2] = per_mm;
        for (int k = 0; k < 3; ++k) g.offset[k] = wire_offset;
        return g;
    }

    /// the three cells that a point P makes in a face of geometry g
    std::vector<PR::TieCell> cells_of(const Eigen::Vector3d& P, const std::pair<int, int>& face, const PR::TieGeom& g)
    {
        std::vector<PR::TieCell> out;
        for (int k = 0; k < 3; ++k) {
            PR::TieCell c;
            c.face = face;
            c.plane = k;
            c.wire = g.offset[k] + g.slope_y[k] * P(1) + g.slope_z[k] * P(2);
            c.time = g.offset_t + g.slope_x * P(0);
            c.scaling = 1;
            out.push_back(c);
        }
        return out;
    }

    std::vector<PR::TieCell> join(std::vector<PR::TieCell> a, const std::vector<PR::TieCell>& b)
    {
        a.insert(a.end(), b.begin(), b.end());
        return a;
    }

    const std::pair<int, int> kFaceA{1, 0}, kFaceB{2, 0}, kFaceC{3, 0};
}

TEST_CASE("doc 110 tie r1d: cells of two faces with the same time mapping, each read with its own wires, give the true point")
{
    const std::map<std::pair<int, int>, PR::TieGeom> geoms{{kFaceA, wires(0)}, {kFaceB, wires(100)}};
    const Eigen::Vector3d P(120, 40, 300), start(110, 35, 310);
    Eigen::Matrix3d A;
    Eigen::Vector3d b;
    size_t faces = 0;
    CHECK(PR::tie_normal_rows(join(cells_of(P, kFaceA, wires(0)), cells_of(P, kFaceB, wires(100))), geoms, kFaceA, start, A, b, &faces) == 6);
    CHECK(faces == 2);
    CHECK((start + A.ldlt().solve(b) - P).norm() < 1e-9);
}

TEST_CASE("doc 110 tie r1d: the same cells read with the solve face's wires (the old reading) throw the point by hundreds of mm")
{
    const std::map<std::pair<int, int>, PR::TieGeom> old_reading{{kFaceA, wires(0)}, {kFaceB, wires(0)}};
    const Eigen::Vector3d P(120, 40, 300), start(110, 35, 310);
    Eigen::Matrix3d A;
    Eigen::Vector3d b;
    CHECK(PR::tie_normal_rows(join(cells_of(P, kFaceA, wires(0)), cells_of(P, kFaceB, wires(100))), old_reading, kFaceA, start, A, b) == 6);
    CHECK((start + A.ldlt().solve(b) - P).norm() > 100);
}

TEST_CASE("doc 110 tie r1d: a cell of another time mapping, of an unknown face or of weight 0 is left out; only such cells give nothing")
{
    const std::map<std::pair<int, int>, PR::TieGeom> geoms{{kFaceA, wires(0)}, {kFaceC, wires(0, -0.3)}};
    const Eigen::Vector3d P(120, 40, 300), start(110, 35, 310);
    Eigen::Matrix3d A;
    Eigen::Vector3d b;
    size_t faces = 0;
    auto zero = cells_of(P + Eigen::Vector3d(0, 500, 0), kFaceA, wires(0));
    for (auto& c : zero) c.scaling = 0;
    const auto other = join(join(cells_of(P, kFaceC, wires(0, -0.3)), cells_of(P, {9, 0}, wires(0))), zero);
    CHECK(PR::tie_normal_rows(join(cells_of(P, kFaceA, wires(0)), other), geoms, kFaceA, start, A, b, &faces) == 3);
    CHECK(faces == 1);
    CHECK((start + A.ldlt().solve(b) - P).norm() < 1e-9);
    CHECK(PR::tie_normal_rows(other, geoms, kFaceA, start, A, b, &faces) == 0);
    CHECK(faces == 0);
    CHECK(A.norm() == 0);
    CHECK(b.norm() == 0);
    CHECK(PR::tie_normal_rows(cells_of(P, kFaceA, wires(0)), geoms, {7, 0}, start, A, b) == 0);   // a solve face without geometry
}

TEST_CASE("doc 110 tie r1d: one point with cells of two faces in a chain: read right its neighbours stay, read the old way they are dragged")
{
    const std::map<std::pair<int, int>, PR::TieGeom> right{{kFaceA, wires(0)}, {kFaceB, wires(100)}};
    const std::map<std::pair<int, int>, PR::TieGeom> old_reading{{kFaceA, wires(0)}, {kFaceB, wires(0)}};
    auto chain = [&](const std::map<std::pair<int, int>, PR::TieGeom>& geoms) {
        std::vector<TiePoint> pts;
        for (int i = 0; i < 11; ++i) {
            const Eigen::Vector3d P(120, 40, 300 + kStep * i);
            auto cells = cells_of(P, kFaceA, wires(0));
            if (i == 5) cells = join(cells, cells_of(P, kFaceB, wires(100)));
            TiePoint t;
            t.kind = TiePoint::kFree;
            t.face = kFaceA;
            t.start = P;   // the starting path is the true path
            REQUIRE(PR::tie_normal_rows(cells, geoms, kFaceA, t.start, t.A, t.b) > 0);
            pts.push_back(t);
        }
        return tie(pts, 8);
    };
    const auto ok = chain(right);
    REQUIRE(ok.chains == 1);
    for (int i = 0; i < 11; ++i) CHECK(ok.shift[i].norm() < 0.05);
    const auto bad = chain(old_reading);
    REQUIRE(bad.chains == 1);
    CHECK(bad.shift[5].norm() > 50);    // by hand: its own solution is 333 mm along z; the chain holds it at about 0.44 of that
    CHECK(bad.shift[4].norm() > 1);
    CHECK(bad.shift[6].norm() > 1);
}
