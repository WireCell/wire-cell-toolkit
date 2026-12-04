#include "WireCellGen/MorseDepos.h"

#include "WireCellUtil/Units.h"
#include "WireCellUtil/doctest.h"

#include <cmath>

using namespace WireCell;
using namespace WireCell::Gen;

TEST_CASE("morse depos pattern")
{
    Morse::Params par;          // defaults: 1 mm tracks, 0.1 mm steps
    CHECK(Morse::ntracks(par) == 6);
    CHECK(Morse::nsteps(par) == 11);

    const double pitch = 5 * units::mm;
    std::vector<Morse::Plane> planes;
    for (int index : {0, 2}) {
        Morse::Plane mp;
        mp.index = index;
        mp.center = Point(100, 0, 0);
        mp.wire = Vector(0, 1, 0);
        mp.pitch = Vector(0, 0, 1);
        mp.pitch_mag = pitch;
        planes.push_back(mp);
    }

    auto depos = Morse::generate(planes, par);
    REQUIRE(depos.size() == 2 * 6 * 11);

    double total = 0;
    for (const auto& depo : depos) {
        total += depo->charge();
        CHECK(depo->charge() < 0);
        CHECK(depo->extent_long() == 0);
        CHECK(depo->extent_tran() == 0);
        CHECK(depo->pos().x() == doctest::Approx(100));
        CHECK(std::abs(depo->pos().y()) <= 0.5 * par.length * (1 + 1e-9));
    }
    // Each track holds the charge of its length.
    CHECK(total == doctest::Approx(-2 * 6 * par.electron_density * par.length));

    // First plane at half a time jump, plane index 2 at two and a half.
    CHECK(depos.front()->time() == doctest::Approx(0.5 * par.time_jump));
    CHECK(depos.back()->time() == doctest::Approx(2.5 * par.time_jump));

    // Track i is i*(pitch_jump + impact_jump) pitches along the pitch.
    for (int itrk = 0; itrk < 6; ++itrk) {
        const auto& depo = depos[itrk * 11];
        CHECK(depo->pos().z() == doctest::Approx(itrk * pitch * (par.pitch_jump + par.impact_jump)));
    }
    // The last track is half a pitch off its wire.
    const double last = depos[5 * 11]->pos().z() / pitch;
    CHECK(last - std::floor(last) == doctest::Approx(0.5));
}
