// T_rec_charge stores q = dQ*0.1 - 1000 and nq = dx [cm], not dQ in electrons
// (SbndPrMagnifyTrackingVisitor).  Reading q/nq as dQ/dx gives a number about
// 15x too small near the MIP, and the offset turns a data/MC difference of
// 12% in dQ/dx into about 17% in q/nq.  These checks pin the inversion and the
// two corrections applied after it.

#include "WireCellClus/DqdxCalibration.h"
#include "WireCellUtil/doctest.h"

#include <cmath>

using namespace WireCell::Clus::DqdxCalibration;

TEST_CASE("dqdx calibration: T_rec_charge inversion")
{
    // MIP-like point: 52500 e/cm over a 0.6 cm fit step.
    const double dx = 0.6, dqdx = 52500.0;
    const double q = trec_q(dqdx * dx);
    CHECK(q == doctest::Approx(0.1 * 52500.0 * 0.6 - 1000.0));
    CHECK(q / dx == doctest::Approx(3583.33).epsilon(1e-4));      // what the file shows
    CHECK(dqdx_from_trec(q, dx) == doctest::Approx(dqdx));        // round trip

    // The same value through the explicit closed form 10*q/nq + 1e4/nq.
    CHECK(dqdx_from_trec(q, dx) == doctest::Approx(10.0 * q / dx + 1.0e4 / dx));

    // Non-default constants are honoured.
    CHECK(dqdx_from_trec(trec_q(3.0e4, 0.2, -500.0), 1.0, 0.2, -500.0) == doctest::Approx(3.0e4));
}

TEST_CASE("dqdx calibration: the offset amplifies a data/MC ratio")
{
    const double dx = 0.6, mc = 52500.0, data = 1.12 * mc;
    const double r_stored = (trec_q(data * dx) / dx) / (trec_q(mc * dx) / dx);
    const double r_phys = dqdx_from_trec(trec_q(data * dx), dx) / dqdx_from_trec(trec_q(mc * dx), dx);
    CHECK(r_phys == doctest::Approx(1.12));
    CHECK(r_stored == doctest::Approx(1.1757).epsilon(1e-3));
    CHECK(r_stored > r_phys);
}

TEST_CASE("dqdx calibration: degenerate inputs")
{
    CHECK(std::isnan(dqdx_from_trec(1000.0, 0.0)));        // zero-length point
    CHECK(std::isnan(dqdx_from_trec(1000.0, -0.6)));
    CHECK(std::isnan(dqdx_from_trec(1000.0, 0.6, 0.0)));   // zero scale
    CHECK(std::isnan(dqdx_from_adc(1000.0, 0.0)));
}

TEST_CASE("dqdx calibration: lifetime correction")
{
    // 35 ms over the full SBND drift (about 1.28 ms): +3.7% at the cathode.
    CHECK(lifetime_correction(1.28, 35.0) == doctest::Approx(std::exp(1.28 / 35.0)));
    CHECK(lifetime_correction(1.28, 35.0) == doctest::Approx(1.0373).epsilon(1e-3));
    CHECK(lifetime_correction(0.0, 35.0) == doctest::Approx(1.0));
    // No correction without a usable lifetime.
    CHECK(lifetime_correction(1.28, std::numeric_limits<double>::infinity()) == doctest::Approx(1.0));
    CHECK(lifetime_correction(1.28, 0.0) == doctest::Approx(1.0));
    CHECK(lifetime_correction(1.28, -5.0) == doctest::Approx(1.0));
    // A longer lifetime corrects less.
    CHECK(lifetime_correction(1.28, 100.0) < lifetime_correction(1.28, 35.0));
}

TEST_CASE("dqdx calibration: area constant")
{
    // 1050 ADC*ticks/cm with the MC area constant 0.0205 is about 51.2 ke/cm.
    CHECK(dqdx_from_adc(1050.0, 0.0205) == doctest::Approx(51219.5).epsilon(1e-4));
    // The data constant is larger, so the same ADC reads fewer electrons.
    CHECK(dqdx_from_adc(1050.0, 0.0217) < dqdx_from_adc(1050.0, 0.0205));
}
