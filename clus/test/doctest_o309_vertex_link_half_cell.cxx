// pr_ml O309 (datalane sec 6.115): TrackFitting dqdx_vertex_link_half_cell -- O299's (c) alone.  In dQ_dx_multi_fit's
// vertex dx link, a neighbour fit point with another stored solve face (Fit::paf) gives an in-face half cell instead of
// no link; equal faces give today's midpoint.  Default off.  The full path needs an event; its record is the registered
// per-detector gates of sec 6.115.
//
// Fails without the patch: the first case throws ValueError ("Unknown parameter name") on dce092b6, and the other
// cases do not compile there (PR::dqdx_vertex_link_o309 is new).
#include "WireCellClus/TrackFitting.h"
#include "WireCellClus/TrackFittingPresets.h"
#include "WireCellClus/PRSegmentFunctions.h"
#include "WireCellClus/PRCommon.h"
#include "WireCellUtil/Units.h"
#include "WireCellUtil/doctest.h"

using namespace WireCell;

TEST_CASE("o309 dqdx_vertex_link_half_cell: default off, round trip, separate from dqdx_face_rule")
{
    Clus::TrackFitting tf;
    CHECK(tf.get_parameter("dqdx_vertex_link_half_cell") == doctest::Approx(0.0));
    tf.set_parameter("dqdx_vertex_link_half_cell", 1.0);
    CHECK(tf.get_parameter("dqdx_vertex_link_half_cell") == doctest::Approx(1.0));
    CHECK(tf.get_parameter("dqdx_face_rule") == doctest::Approx(0.0));        // the two knobs are separate
    CHECK(tf.get_parameter("fit_face_from_cells") == doctest::Approx(0.0));
    CHECK(Clus::TrackFittingPresets::create_with_current_values().get_parameters().dqdx_vertex_link_half_cell == doctest::Approx(0.0));
}

TEST_CASE("o309 vertex link: a paf change gives no link today and an in-face half cell with the knob")
{
    // a PD-HD-like face change at an APA boundary (sec 6.107 (b): every GEO R2 link fails on the face)
    Clus::PR::Fit vf, nf;
    vf.point = Point(0, 0, 0); nf.point = Point(0, 0, 3 * units::cm);
    vf.paf = {0, 0}; nf.paf = {2, 0};
    const bool paf_equal = (vf.paf == nf.paf);
    CHECK_FALSE(paf_equal);
    Point out(-1, -1, -1);
    // today's rule (TrackFitting.cxx dce092b6 :8676 / :8679): no link, so a vertex whose every link is like this is skipped (:8702)
    CHECK_FALSE(Clus::PR::dqdx_vertex_link_o309(vf.point, nf.point, paf_equal, false, 0.45 * units::cm, out));
    CHECK(out.x() == doctest::Approx(-1.0));   // untouched
    // with the knob: an in-face half cell along the segment
    REQUIRE(Clus::PR::dqdx_vertex_link_o309(vf.point, nf.point, paf_equal, true, 0.45 * units::cm, out));
    CHECK(out.x() == doctest::Approx(0.0));
    CHECK(out.y() == doctest::Approx(0.0));
    CHECK(out.z() == doctest::Approx(0.45 * units::cm));
}

TEST_CASE("o309 vertex link: equal paf gives the midpoint bit for bit, with or without the knob")
{
    const Point v(1 * units::cm, 2 * units::cm, 3 * units::cm), nb(3 * units::cm, 2 * units::cm, 7 * units::cm);
    const Point mid = (nb + v) / 2.0;          // the expression of :8676 / :8679 (fits[k].point + vertex point) / 2.0
    for (bool half_cell : {false, true}) {
        Point out;
        REQUIRE(Clus::PR::dqdx_vertex_link_o309(v, nb, true, half_cell, 0.45 * units::cm, out));
        CHECK(out.x() == mid.x());
        CHECK(out.y() == mid.y());
        CHECK(out.z() == mid.z());
    }
}

TEST_CASE("o309 vertex link: a zero-length link across a paf change gives no point")
{
    const Point v(5 * units::cm, 0, 0);
    Point out(-1, -1, -1);
    CHECK_FALSE(Clus::PR::dqdx_vertex_link_o309(v, v, false, true, 0.45 * units::cm, out));
    CHECK(out.x() == doctest::Approx(-1.0));   // untouched
}
