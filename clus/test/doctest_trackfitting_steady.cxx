// pr_ml doc 117 (O803) -- the track fit's parameter `steady`: choices between two equal cases do not depend on the last digit.
#include "WireCellClus/TrackFitting.h"
#include "WireCellClus/TrackFitting_Util.h"
#include "WireCellUtil/doctest.h"

#include <algorithm>
#include <cmath>
#include <random>

using namespace WireCell;
using namespace WireCell::Clus;

TEST_CASE("track fit, steady: off by default, set and read by name")
{
    TrackFitting tf;
    CHECK(tf.get_parameter("steady") == 0.0);
    tf.set_parameter("steady", 1);
    CHECK(tf.get_parameter("steady") == 1.0);
    CHECK(tf.get_parameter("dqdx_end_smooth") == 1.0);
    tf.set_parameter("dqdx_end_smooth", 0);
    CHECK(tf.get_parameter("dqdx_end_smooth") == 0.0);
    CHECK(tf.get_parameter("dqdx_end_smooth_len") == 0.0);
    tf.set_parameter("dqdx_end_smooth_len", 20);
    CHECK(tf.get_parameter("dqdx_end_smooth_len") == 20.0);
    CHECK(tf.get_parameter("dqdx_empty_anchor") == 0.0);
    CHECK(tf.get_parameter("dqdx_empty_part") == 0.0);
    CHECK(tf.get_parameter("dqdx_end_err_len") == 0.0);
    tf.set_parameter("dqdx_end_err_len", 20);
    CHECK(tf.get_parameter("dqdx_end_err_len") == 20.0);
    tf.set_parameter("dqdx_empty_part", 0.05);
    CHECK(tf.get_parameter("dqdx_empty_part") == 0.05);
    tf.set_parameter("dqdx_empty_anchor", 0.015);
    CHECK(tf.get_parameter("dqdx_empty_anchor") == 0.015);
}

TEST_CASE("track fit, steady: the nearest of a lattice, asked at places halfway between its points")
{
    std::mt19937 rng(3);
    std::uniform_real_distribution<double> u(-1e-4, 1e-4);
    std::uniform_int_distribution<int> at(2, 14);
    std::vector<Point> p;
    for (int i = 0; i < 9; ++i) {
        for (int j = 0; j < 9; ++j) {
            for (int k = 0; k < 9; ++k) p.emplace_back(3.0 * i, 3.0 * j, 3.0 * k);
        }
    }
    auto nearest = [](const std::vector<Point>& pts, const Point& x) {   // what a k-d search gives: the 16 nearest, sorted
        std::vector<std::pair<size_t, double>> r;
        for (size_t i = 0; i < pts.size(); ++i) r.emplace_back(i, (pts[i] - x).dot(pts[i] - x));
        std::sort(r.begin(), r.end(), [](const auto& a, const auto& b) { return a.second < b.second; });
        r.resize(16);
        return r;
    };
    int today = 0, steady = 0;
    for (int round = 0; round < 200; ++round) {
        const Point x(1.5 * at(rng), 1.5 * at(rng), 1.5 * at(rng));    // a point, or halfway between two, four or eight
        auto q = p;    // the same lattice in another order, every point and the place moved a little
        std::shuffle(q.begin(), q.end(), rng);
        for (auto& v : q) v = v + Point(u(rng), u(rng), u(rng));
        const Point y = x + Point(u(rng), u(rng), u(rng));
        const auto a = nearest(p, x), b = nearest(q, y);
        const size_t i = TrackFittingUtil::steady_nearest(a, 0.01, [&](size_t k) { return p[k]; });
        const size_t j = TrackFittingUtil::steady_nearest(b, 0.01, [&](size_t k) { return q[k]; });
        today += (p[a[0].first] - q[b[0].first]).magnitude() > 0.1;
        steady += (p[i] - q[j]).magnitude() > 0.1;
        CHECK(std::abs((p[i] - x).magnitude() - (p[a[0].first] - x).magnitude()) < 0.01);    // never one that lies farther away
    }
    CHECK(today > 50);    // what the parameter is for
    CHECK(steady == 0);
}

TEST_CASE("clus track fitting flat error scale")
{
    using WireCell::Clus::TrackFitting;
    // an error without parts that grow stays as it is
    CHECK(TrackFitting::flat_error_scale(20000, 600, 0, 600, 0, 300, 300) == doctest::Approx(1.0));
    // charge 10000: 600 and 10 % in the cell's own error, 5 % and 300 of the plane: 1303.8 over 670.8
    const double own = std::sqrt(600. * 600 + 1000. * 1000);
    CHECK(TrackFitting::flat_error_scale(10000, own, 0.1, 600, 0.05, 300, 300) == doctest::Approx(1.94365).epsilon(1e-4));
    // it rises with the charge: a bright cell counts more than before, compared with a faint one
    const double bright = std::sqrt(600. * 600 + 4000. * 4000);
    CHECK(TrackFitting::flat_error_scale(40000, bright, 0.1, 600, 0.05, 300, 300) > TrackFitting::flat_error_scale(10000, own, 0.1, 600, 0.05, 300, 300));
    // a charge error smaller than its growing part cannot give an error of zero
    CHECK(TrackFitting::flat_error_scale(10000, 100, 0.1, 600, 0.05, 300, 300) < 2);
}
