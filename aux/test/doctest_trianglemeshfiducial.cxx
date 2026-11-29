// TriangleMeshFiducial: six walls on grids, tested as one closed triangle mesh.
#include "WireCellUtil/doctest.h"
#include "WireCellUtil/PluginManager.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/Point.h"
#include "WireCellUtil/Units.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellIface/IFiducial.h"
#include "WireCellIface/IConfigurable.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <random>
#include <string>
#include <vector>

using namespace WireCell;

namespace {
    using wallfn = std::function<double(double, double)>;   // the wall coordinate at (u, v)

    std::vector<double> lin(double a, double b, int n)
    {
        std::vector<double> K;
        for (int i = 0; i < n; ++i) K.push_back(a + (b - a) * i / (n - 1));
        return K;
    }
    Json::Value arr(const std::vector<double>& K)
    {
        Json::Value j = Json::arrayValue;
        for (double k : K) j.append(k);
        return j;
    }
    // rows = V, columns = U
    Json::Value grid(const std::vector<double>& U, const std::vector<double>& V, const wallfn& f)
    {
        Json::Value j = Json::arrayValue;
        for (double v : V) {
            Json::Value row = Json::arrayValue;
            for (double u : U) row.append(f(u, v));
            j.append(row);
        }
        return j;
    }

    struct Walls {
        std::vector<double> X, Y, Z;
        wallfn xm, xp, ym, yp, zm, zp;   // x walls f(y, z); y walls f(x, z); z walls f(x, y)
    };

    IFiducial::pointer make(const std::string& name, const Walls& w, std::vector<double> cushion = {0, 0, 0})
    {
        auto icfg = Factory::lookup<IConfigurable>("TriangleMeshFiducial", name);
        auto cfg = icfg->default_configuration();
        cfg["x"] = arr(w.X);
        cfg["y"] = arr(w.Y);
        cfg["z"] = arr(w.Z);
        cfg["xm"] = grid(w.Y, w.Z, w.xm);
        cfg["xp"] = grid(w.Y, w.Z, w.xp);
        cfg["ym"] = grid(w.X, w.Z, w.ym);
        cfg["yp"] = grid(w.X, w.Z, w.yp);
        cfg["zm"] = grid(w.X, w.Y, w.zm);
        cfg["zp"] = grid(w.X, w.Y, w.zp);
        cfg["cushion"] = arr(cushion);
        icfg->configure(cfg);
        return Factory::find_tn<IFiducial>("TriangleMeshFiducial:" + name);
    }

    const double cm = units::cm;
    Walls flat_box(int n)
    {
        Walls w;
        w.X = lin(-200 * cm, 200 * cm, n);
        w.Y = lin(-190 * cm, 190 * cm, n);
        w.Z = lin(5 * cm, 495 * cm, n);
        w.xm = [](double, double) { return -201 * cm; };
        w.xp = [](double, double) { return 201 * cm; };
        w.ym = [](double, double) { return -199 * cm; };
        w.yp = [](double, double) { return 199 * cm; };
        w.zm = [](double, double) { return 1 * cm; };
        w.zp = [](double, double) { return 500 * cm; };
        return w;
    }
    bool in_box(const Point& p, double c = 0)
    {
        // low walls inside, high walls outside (as PolyFiducial)
        return p.x() >= -201 * cm + c && p.x() < 201 * cm - c && p.y() >= -199 * cm + c && p.y() < 199 * cm - c &&
               p.z() >= 1 * cm + c && p.z() < 500 * cm - c;
    }
}

TEST_CASE("aux trianglemeshfiducial flat walls are the box")
{
    PluginManager::instance().add("WireCellAux");
    for (int n : {2, 7}) {
        auto fv = make("flat" + std::to_string(n), flat_box(n));
        std::mt19937 rng(n);
        std::uniform_real_distribution<double> ux(-215 * cm, 215 * cm), uz(-15 * cm, 515 * cm);
        int bad = 0;
        for (int i = 0; i < 20000; ++i) {
            Point p(ux(rng), ux(rng), uz(rng));
            bad += fv->contained(p) != in_box(p);
        }
        CHECK(bad == 0);
        // points exactly on the walls, the edges, the corners and the knot lines
        std::vector<double> xs = {-201 * cm, -200 * cm, 0, 200 * cm, 201 * cm};
        std::vector<double> ys = {-199 * cm, -190 * cm, 0, 190 * cm, 199 * cm};
        std::vector<double> zs = {1 * cm, 5 * cm, 250 * cm, 495 * cm, 500 * cm};
        bad = 0;
        for (double x : xs)
            for (double y : ys)
                for (double z : zs) bad += fv->contained(Point(x, y, z)) != in_box(Point(x, y, z));
        CHECK(bad == 0);
    }
}

TEST_CASE("aux trianglemeshfiducial cushion moves each axis")
{
    PluginManager::instance().add("WireCellAux");
    auto fv = make("cush", flat_box(5), {1 * cm, 2 * cm, 3 * cm});
    CHECK(fv->contained(Point(-200.5 * cm, 0, 250 * cm)) == false);
    CHECK(fv->contained(Point(-199.5 * cm, 0, 250 * cm)) == true);
    CHECK(fv->contained(Point(0, 196.5 * cm, 250 * cm)) == true);
    CHECK(fv->contained(Point(0, 197.5 * cm, 250 * cm)) == false);
    CHECK(fv->contained(Point(0, 0, 3.5 * cm)) == false);
    CHECK(fv->contained(Point(0, 0, 4.5 * cm)) == true);
    CHECK(fv->contained(Point(0, 0, 496.5 * cm)) == true);
    CHECK(fv->contained(Point(0, 0, 497.5 * cm)) == false);
}

TEST_CASE("aux trianglemeshfiducial bumpy walls: one closed surface")
{
    PluginManager::instance().add("WireCellAux");
    // walls that change by some cm over the faces, a step of 1.3 cm at x = 0 on the
    // y and z walls (the two TPCs), and a dent of 8 cm at one corner of the z wall
    Walls w;
    w.X = lin(-195 * cm, 195 * cm, 40);
    w.Y = lin(-195 * cm, 195 * cm, 40);
    w.Z = lin(5 * cm, 495 * cm, 50);
    w.xm = [](double y, double z) { return -201 * cm + 1.5 * cm * std::sin(y / (37 * cm)) * std::cos(z / (53 * cm)); };
    w.xp = [](double y, double z) { return 201 * cm - 1.0 * cm - 0.8 * cm * std::cos(y / (41 * cm) + z / (61 * cm)); };
    w.ym = [](double x, double z) { return -199 * cm + (x < 0 ? 0.4 : 1.7) * cm + 0.5 * cm * std::sin(z / (29 * cm)); };
    w.yp = [](double x, double z) { return 199 * cm - (x < 0 ? 0.3 : 1.6) * cm - 0.5 * cm * std::cos(x / (33 * cm) + z / (47 * cm)); };
    w.zm = [](double x, double y) {
        double d = 1 * cm + 2 * cm * std::exp(-(x * x) / (80 * cm * 80 * cm));
        if (x < -180 * cm && y > 180 * cm) d += 8 * cm;
        return d;
    };
    w.zp = [](double x, double y) { return 500 * cm - 1 * cm - 0.7 * cm * std::sin(x / (25 * cm)) * std::sin(y / (31 * cm)); };
    auto fv = make("bumpy", w);

    // deep inside and far outside
    CHECK(fv->contained(Point(0, 0, 250 * cm)));
    CHECK(!fv->contained(Point(0, 0, -5 * cm)));
    CHECK(!fv->contained(Point(250 * cm, 0, 250 * cm)));
    // a line through the whole volume, across the cathode, on knot lines: no hole
    int holes = 0;
    for (int i = -190; i <= 190; ++i) holes += !fv->contained(Point(i * cm, -5 * cm, 255 * cm));
    for (int k = 10; k <= 490; ++k) holes += !fv->contained(Point(0, 15 * cm, k * cm));
    CHECK(holes == 0);

    // against the walls themselves, away from the surface by more than a triangle
    // can differ from the bilinear wall (a quarter of the largest twist of a cell,
    // < 1.5 cm here, except at the dent where 3 cm are used)
    auto clampv = [](double v, double a, double b) { return std::min(std::max(v, a), b); };
    auto bil = [&](const std::vector<double>& U, const std::vector<double>& V, const wallfn& f, double u, double v) {
        u = clampv(u, U.front(), U.back());
        v = clampv(v, V.front(), V.back());
        size_t i = std::min<size_t>(std::upper_bound(U.begin(), U.end(), u) - U.begin() - 1, U.size() - 2);
        size_t j = std::min<size_t>(std::upper_bound(V.begin(), V.end(), v) - V.begin() - 1, V.size() - 2);
        double t = (u - U[i]) / (U[i + 1] - U[i]), s = (v - V[j]) / (V[j + 1] - V[j]);
        return (1 - t) * (1 - s) * f(U[i], V[j]) + t * (1 - s) * f(U[i + 1], V[j]) + (1 - t) * s * f(U[i], V[j + 1]) +
               t * s * f(U[i + 1], V[j + 1]);
    };
    std::mt19937 rng(7);
    std::uniform_real_distribution<double> ux(-210 * cm, 210 * cm), uz(-10 * cm, 510 * cm);
    int bad = 0, tested = 0, inside = 0;
    for (int i = 0; i < 40000; ++i) {
        Point p(ux(rng), ux(rng), uz(rng));
        const double d = std::min({p.x() - bil(w.Y, w.Z, w.xm, p.y(), p.z()), bil(w.Y, w.Z, w.xp, p.y(), p.z()) - p.x(),
                                   p.y() - bil(w.X, w.Z, w.ym, p.x(), p.z()), bil(w.X, w.Z, w.yp, p.x(), p.z()) - p.y(),
                                   p.z() - bil(w.X, w.Y, w.zm, p.x(), p.y()), bil(w.X, w.Y, w.zp, p.x(), p.y()) - p.z()});
        const bool dent = p.x() < -175 * cm && p.y() > 175 * cm && p.z() < 20 * cm;
        if (std::abs(d) < (dent ? 3 : 1.5) * cm) continue;
        ++tested;
        inside += d > 0;
        bad += fv->contained(p) != (d > 0);
    }
    CHECK(tested > 20000);
    CHECK(inside > 10000);
    CHECK(bad == 0);
}

TEST_CASE("aux trianglemeshfiducial refuses bad input")
{
    PluginManager::instance().add("WireCellAux");
    Walls w = flat_box(4);
    // a cushion larger than half the box folds the walls over
    CHECK_THROWS_AS(make("fold", w, {300 * cm, 0, 0}), ValueError);
    auto icfg = Factory::lookup<IConfigurable>("TriangleMeshFiducial", "short");
    auto cfg = icfg->default_configuration();
    cfg["x"] = arr({1.0});
    CHECK_THROWS_AS(icfg->configure(cfg), ValueError);
}
