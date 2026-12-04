#include "WireCellGen/SignalVeto.h"

#include "WireCellUtil/doctest.h"

#include <cmath>
#include <random>

using namespace WireCell::Gen;

static std::vector<float> noise(std::size_t n, double sigma, double baseline, unsigned seed)
{
    std::mt19937 rng(seed);
    std::normal_distribution<double> gaus(baseline, sigma);
    std::vector<float> wave(n);
    for (auto& x : wave) x = gaus(rng);
    return wave;
}

static int nvetoed(const Veto::Ranges& ranges)
{
    int n = 0;
    for (const auto& [beg, end] : ranges) n += end - beg;
    return n;
}

TEST_CASE("signal veto spread estimate")
{
    auto wave = noise(6000, 3.0, 100.0, 1);
    auto [med, spread] = Veto::median_spread(wave);
    CHECK(med == doctest::Approx(100.0).epsilon(0.01));
    CHECK(spread == doctest::Approx(3.0).epsilon(0.1));

    // A signal on a tenth of the waveform does not move them much.
    for (int i = 1000; i < 1600; ++i) wave[i] += 500;
    std::tie(med, spread) = Veto::median_spread(wave);
    CHECK(med == doctest::Approx(100.0).epsilon(0.01));
    CHECK(spread == doctest::Approx(3.0).epsilon(0.25));
}

TEST_CASE("signal veto on pure noise")
{
    auto wave = noise(6000, 3.0, 0.0, 2);
    auto ranges = Veto::find(wave, 4.0, 25, 2);
    // Two samples in a row beyond 4 sigma is rare in white noise.
    CHECK(nvetoed(ranges) < 60);
}

TEST_CASE("signal veto finds pulses")
{
    auto wave = noise(6000, 3.0, 50.0, 3);
    // A unipolar and a bipolar pulse.
    for (int i = 0; i < 40; ++i) wave[2000 + i] += 60 * std::exp(-0.5 * std::pow((i - 20) / 6.0, 2));
    for (int i = 0; i < 60; ++i) wave[4000 + i] += (i < 30 ? 40 : -40) * std::sin(M_PI * (i % 30) / 30.0);

    const int pad = 25;
    auto ranges = Veto::find(wave, 4.0, pad, 2);
    REQUIRE(ranges.size() >= 2);

    auto covered = [&](int tick) {
        for (const auto& [beg, end] : ranges)
            if (beg <= tick && tick < end) return true;
        return false;
    };
    CHECK(covered(2020));
    CHECK(covered(2005));   // a tail, covered by the padding
    CHECK(covered(4015));
    CHECK(covered(4045));
    CHECK(!covered(1000));
    CHECK(!covered(3000));
    CHECK(!covered(5500));

    // Ranges are sorted, apart, and inside the waveform.
    for (std::size_t i = 0; i < ranges.size(); ++i) {
        CHECK(ranges[i].first >= 0);
        CHECK(ranges[i].second <= 6000);
        CHECK(ranges[i].first < ranges[i].second);
        if (i) CHECK(ranges[i - 1].second < ranges[i].first);
    }

    // The clean part is the rest.
    auto clean = Veto::clean(ranges, 6000);
    CHECK(nvetoed(clean) + nvetoed(ranges) == 6000);
    CHECK(clean.front().first == 0);
    CHECK(clean.back().second == 6000);
}

TEST_CASE("signal veto edge cases")
{
    CHECK(Veto::find({}, 4.0, 25, 2).empty());
    CHECK(Veto::clean({}, 100).size() == 1);
    // An excursion at the start is clipped to the waveform.
    std::vector<float> wave(200, 0.0f);
    for (int i = 0; i < 200; ++i) wave[i] = (i % 2) ? 0.5f : -0.5f;
    wave[0] = wave[1] = wave[2] = 100;
    auto ranges = Veto::find(wave, 4.0, 10, 2);
    REQUIRE(ranges.size() == 1);
    CHECK(ranges[0].first == 0);
    CHECK(ranges[0].second == 13);
}
