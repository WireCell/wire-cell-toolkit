// Port stage A of the external graph network's input chain (pr_ml doc 109): each rule on made-up points with a known answer.
// Comparisons with whole events are in check_mlpr_input.cxx.

#include "WireCellUtil/doctest.h"
#include "WireCellClus/MlprInput.h"

#include <cmath>

using namespace WireCell::Clus;

namespace {
    Mlpr::InputSettings settings()
    {
        Mlpr::InputSettings s;
        s.detector = Mlpr::Detector::sbnd;
        s.frames = {{2.0, 10.0}};
        s.lifetime = 1.0;    // ms
        s.unit = 100.0;
        s.volumes = {{+1, 0.0, -10.0, 2000.0}};
        return s;
    }
    // n points at x = 1000 (no drift time issue), charge 100, error 10, alive
    Mlpr::InputPoints points(std::vector<double> x)
    {
        Mlpr::InputPoints p;
        const size_t n = x.size();
        p.x = x;
        p.y.assign(n, 5.0);
        p.z.assign(n, 7.0);
        p.dirx.assign(n, 1);
        for (auto& q : p.charge) q.assign(n, 100.0);
        for (auto& e : p.error) e.assign(n, 10.0);
        p.no_single_blob.assign(n, 0);
        return p;
    }
    const float* row(const Mlpr::NetworkInput& in, size_t i) { return &in.f[i * Mlpr::n_columns]; }
}  // namespace

TEST_CASE("mlpr median: numpy's, also for an even number")
{
    CHECK(Mlpr::median_of({3, 1, 2}) == 2);
    CHECK(Mlpr::median_of({4, 1, 3, 2}) == 2.5);
    CHECK(Mlpr::median_of({7}) == 7);
    CHECK_THROWS(Mlpr::median_of({}));
}

TEST_CASE("mlpr dead: asked in float32")
{
    CHECK(Mlpr::is_dead(1e11));
    CHECK(Mlpr::is_dead(1e12));
    CHECK(Mlpr::is_dead(static_cast<double>(static_cast<float>(1e11))));    // 99,999,997,952
    CHECK_FALSE(Mlpr::is_dead(9.9e10));
}

TEST_CASE("mlpr position: rounded in the frame without the trigger offset, then centred")
{
    const auto cfg = settings();
    const double x = 1234.56789012345;
    CHECK(Mlpr::network_x(x, 1, {2.0, 10.0}) == double(float(x + 20.0)) - 20.0);
    CHECK(Mlpr::network_x(x, -1, {2.0, 10.0}) == double(float(x - 20.0)) + 20.0);
    CHECK(Mlpr::network_x(x, 1, {2.0, 0.0}, 1.819) == double(float(x)) - 2.0 * 1.819);
    CHECK(Mlpr::network_x(x, -1, {2.0, 0.0}, 1.819) == double(float(x)) + 2.0 * 1.819);

    const auto in = Mlpr::network_input(points({0, 1000, 3000, 4000}), cfg);
    REQUIRE(in.size() == 4);
    CHECK(in.median[0] == 2000);
    CHECK(in.x[0] == -2.0f);    // metres
    CHECK(in.x[9] == 2.0f);
    CHECK(in.x[1] == 0.0f);
    for (int k = 0; k < 3; ++k) CHECK(row(in, 3)[k] == in.x[9 + k]);
}

TEST_CASE("mlpr columns: lifetime, logarithms, direction, detector")
{
    const auto cfg = settings();
    auto p = points({500, -500, 5000, -5});    // 0.25 ms of drift; and three points without a correction
    p.charge[0][0] = -3;                          // a negative charge counts as 0 in its own column
    const auto in = Mlpr::network_input(p, cfg);
    const double f = std::exp(0.25);
    CHECK(row(in, 0)[3] == 0.0f);
    CHECK(row(in, 0)[4] == doctest::Approx(std::log1p(f)).epsilon(1e-6));
    CHECK(row(in, 0)[7] == doctest::Approx(std::log1p(10 * f / (100 * f + 1))).epsilon(1e-6));
    CHECK(row(in, 1)[4] == doctest::Approx(std::log1p(1.0)).epsilon(1e-6));    // in no volume
    CHECK(row(in, 2)[4] == doctest::Approx(std::log1p(1.0)).epsilon(1e-6));    // in no volume
    CHECK(row(in, 3)[4] == doctest::Approx(std::log1p(1.0)).epsilon(1e-6));    // in the volume's margin, drift time below 0
    CHECK(in.in_no_volume == 2);
    CHECK(row(in, 0)[13] == 1.0f);
    for (int k = 14; k < 19; ++k) CHECK(row(in, 0)[k] == (k == 16 ? 1.0f : 0.0f));

    p.dirx[0] = -1;    // no volume of this direction
    const auto other = Mlpr::network_input(p, cfg);
    CHECK(other.in_no_volume == 3);
    CHECK(row(other, 0)[13] == -1.0f);
}

TEST_CASE("mlpr dead planes: not scaled, flagged, cleared only without a single saved blob")
{
    const auto cfg = settings();
    auto p = points({500, 500, 500, 500});
    p.error[0] = {1e12, 1e12, 9e10, 9e10};    // the last two become dead through the factor exp(0.25)
    p.no_single_blob = {0, 1, 0, 1};
    const auto in = Mlpr::network_input(p, cfg);
    CHECK(row(in, 0)[10] == 1.0f);
    CHECK(row(in, 0)[7] == 0.0f);
    CHECK(row(in, 1)[10] == 0.0f);    // cleared: alive, error 0
    CHECK(row(in, 1)[7] == 0.0f);
    CHECK(row(in, 2)[10] == 1.0f);
    CHECK(row(in, 3)[10] == 0.0f);
    CHECK(in.cleared[0] == 2);
    CHECK(in.cleared[1] == 0);
    CHECK(row(in, 1)[11] == 0.0f);
    CHECK(row(in, 1)[8] > 0.0f);      // a plane that is alive keeps its error
}

TEST_CASE("mlpr edge of a volume is marked; bad input is refused; an empty event is fine")
{
    const auto cfg = settings();
    const auto in = Mlpr::network_input(points({2020.0, 2010.0}), cfg);    // the margin of 20 mm ends at 2020
    CHECK(in.near_edge[0]);
    CHECK_FALSE(in.near_edge[1]);
    CHECK(Mlpr::network_input(points({}), cfg).size() == 0);
    auto p = points({1, 2});
    p.y.pop_back();
    CHECK_THROWS(Mlpr::network_input(p, cfg));
    CHECK_THROWS(Mlpr::network_input(points({1.6e9, 1.6e9 + 5}), cfg));    // no flash: a time of -1e12 was used
    p = points({1, 2});
    p.dirx[1] = 0;
    CHECK_THROWS(Mlpr::network_input(p, cfg));
    auto bad = cfg;
    bad.volumes.clear();
    CHECK_THROWS(Mlpr::network_input(points({1}), bad));
}

TEST_CASE("mlpr frames: each point is rounded and corrected with the offset and speed of its own volume")
{
    auto cfg = settings();
    cfg.frames = {{2.0, 10.0}, {1.5, -7.3}};
    auto p = points({100.123456789, 100.123456789, 500, 900});
    p.frame = {0, 1, 0, 1};
    const auto in = Mlpr::network_input(p, cfg);
    const double a = Mlpr::network_x(p.x[0], 1, cfg.frames[0]), b = Mlpr::network_x(p.x[1], 1, cfg.frames[1]);
    CHECK(a != b);
    CHECK(in.x[0] == float((a - in.median[0]) / 1000));
    CHECK(in.x[3] == float((b - in.median[0]) / 1000));
    // drift times of 900 mm at 1.5 mm/us, not at 2
    CHECK(row(in, 3)[4] == doctest::Approx(std::log1p(std::exp(900 / 1.5 / 1000))).epsilon(1e-6));
    // one frame, given or not given per point, is the same
    cfg.frames.pop_back();
    p.frame = {0, 0, 0, 0};
    const auto one = Mlpr::network_input(p, cfg);
    p.frame.clear();
    CHECK(Mlpr::network_input(p, cfg).f == one.f);
    // bad input
    p.frame = {0, 0};
    CHECK_THROWS(Mlpr::network_input(p, cfg));
    p.frame = {0, 0, 0, 5};
    CHECK_THROWS(Mlpr::network_input(p, cfg));
    cfg.frames.clear();
    CHECK_THROWS(Mlpr::network_input(points({1}), cfg));
}
