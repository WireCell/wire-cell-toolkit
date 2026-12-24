// The direct visibilities of flat detectors are computed for all detectors together (pr_ml doc 109).  The numbers must be those of the formula
// for one detector at a time, bit by bit.

#include "WireCellUtil/doctest.h"
#include "WireCellMatch/SemiAnalyticalModel.h"

#include <cmath>
#include <cstring>
#include <random>

using namespace WireCell;
using namespace WireCell::Match;

namespace {
    Configuration list(std::initializer_list<double> v)
    {
        Configuration c(Json::arrayValue);
        for (double x : v) c.append(x);
        return c;
    }
    Configuration flat_config()
    {
        Configuration c;
        c["FlatPDCorr"] = true;
        c["delta_angulo_vuv"] = 10.0;
        c["MaxPDDistance"] = 900.0;
        const double norm[9] = {1.24, 1.21, 1.18, 1.13, 1.05, 0.96, 0.85, 0.71, 0.55};
        const double xmax[9] = {61, 62, 60, 55, 52, 45, 38, 30, 22};
        const double width[9] = {89, 90, 95, 99, 104, 111, 117, 125, 140};
        for (int i = 0; i < 9; ++i) {
            c["GH_PARS_flat"][0].append(norm[i]);
            c["GH_PARS_flat"][1].append(xmax[i]);
            c["GH_PARS_flat"][2].append(width[i]);
            c["GH_PARS_flat"][3].append(-500.0);
        }
        c["GH_border_angulo_flat"] = list({5, 15, 25, 35, 45, 55, 65, 75, 85});
        c["GH_border_flat"][0] = list({-1e-4, -1.1e-4, -1.3e-4, -1.2e-4, -1.6e-4, -1.9e-4, -2.3e-4, -2.2e-4, -3e-4});
        c["GH_border_flat"][1] = list({-0.021, -0.024, -0.031, -0.029, -0.034, -0.04, -0.043, -0.05, -0.06});
        c["GH_border_flat"][2] = list({0.01, 0.011, 0.013, 0.012, 0.017, 0.019, 0.02, 0.024, 0.03});
        return c;
    }
}  // namespace

TEST_CASE("semi analytical model: flat detectors together give the bits of one at a time")
{
    SemiAnalyticalModel::Geometry geom;
    geom.active_center_y = 300;
    geom.active_center_z = 230;
    geom.active_size_y = 600;
    geom.active_size_z = 460;
    geom.cathode_x = 0;
    std::vector<SemiAnalyticalModel::OpticalDetector> dets;
    for (int side = -1; side <= 1; side += 2) {
        for (int j = 0; j < 10; ++j) {
            for (int k = 0; k < 9; ++k) dets.push_back({9.3, 47.75, Point(side * 363.0, 30.0 + 60.0 * j, 25.0 + 50.0 * k), 0, 0});
        }
    }
    const SemiAnalyticalModel together(flat_config(), Configuration(), geom, dets, false);
    // one detector of another kind switches to the formula for one at a time; it is masked, so it is never asked
    auto more = dets;
    more.push_back({-1, -1, Point(363.0, 0, 0), 1, 0});
    const SemiAnalyticalModel single(flat_config(), Configuration(), geom, more, false);
    std::vector<unsigned int> mask(more.size(), 1);
    mask.back() = 0;
    for (size_t i = 0; i < mask.size(); i += 7) mask[i] = 0;

    std::mt19937 rng(1);
    std::uniform_real_distribution<double> ux(-362, 362), uy(-5, 605), uz(-5, 465);
    std::vector<Point> points;
    for (int i = 0; i < 4000; ++i) points.emplace_back(ux(rng), uy(rng), uz(rng));
    for (const auto& d : dets) {    // in front of a detector: the middle, an edge, a corner, and almost there
        const double x = d.center.x() * 0.6;
        for (double a : {0.0, 0.5, 0.5 + 1e-15, 0.25, 1.0}) {
            for (double b : {0.0, 0.5, 0.5 - 1e-15, 1.0}) points.emplace_back(x, d.center.y() + a * d.h, d.center.z() - b * d.w);
        }
    }
    std::vector<double> a, b;
    size_t differ = 0, seen = 0;
    for (const auto& p : points) {
        together.detectedDirectVisibilities(a, p, &mask);
        single.detectedDirectVisibilities(b, p, &mask);
        REQUIRE(a.size() + 1 == b.size());
        differ += std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) != 0;
        for (double v : a) seen += v > 0;
    }
    CHECK(differ == 0);
    CHECK(seen > 100000);
    together.detectedDirectVisibilities(a, points[0]);    // without a mask
    single.detectedDirectVisibilities(b, points[0], &mask);
    for (size_t i = 0; i < a.size(); ++i) {
        if (mask[i]) CHECK(a[i] == b[i]);
    }
}
