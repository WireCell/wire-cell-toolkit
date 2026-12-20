// pr_ml O299 (datalane secs 6.80-6.81): TrackFitting dqdx_face_rule -- dQ_dx_multi_fit projects, associates, flags,
// links and lifetime-corrects each point / vertex in the trajectory fit's stored solve face (Fit::paf) instead of
// the containing face.  Default off.  The full path needs an event; its record is the registered gates of sec 6.81.
#include "WireCellClus/TrackFitting.h"
#include "WireCellClus/TrackFittingPresets.h"
#include "WireCellClus/PRSegmentFunctions.h"
#include "WireCellClus/PRCommon.h"
#include "WireCellUtil/Units.h"
#include "WireCellUtil/doctest.h"

using namespace WireCell;

TEST_CASE("o299 dqdx_face_rule: TrackFitting default off, round trip, independent of fit_face_from_cells")
{
    Clus::TrackFitting tf;
    CHECK(tf.get_parameter("dqdx_face_rule") == doctest::Approx(0.0));
    tf.set_parameter("dqdx_face_rule", 1.0);
    CHECK(tf.get_parameter("dqdx_face_rule") == doctest::Approx(1.0));
    CHECK(tf.get_parameter("fit_face_from_cells") == doctest::Approx(0.0));   // the two knobs are separate
    CHECK(Clus::TrackFittingPresets::create_with_current_values().get_parameters().dqdx_face_rule == doctest::Approx(0.0));
}

TEST_CASE("o299 vertex link: a neighbour on another face gets an in-face half cell, where today's rule gives no link")
{
    Clus::PR::Fit vf, nf;
    vf.point = Point(0, 0, 0); nf.point = Point(3 * units::cm, 0, 0);
    vf.paf = {2, 1}; nf.paf = {6, 1};          // the mirror CRP of PD-VD's smoke b (datalane sec 6.80)
    // today's rule (TrackFitting.cxx dce092b6 :8676 / :8679): a link only when the two paf are equal -> none, so a
    // vertex whose every neighbour is on another face gets no connected point and is skipped (:8702): dx 0
    CHECK_FALSE(vf.paf == nf.paf);
    Point out;
    REQUIRE(Clus::PR::dqdx_vertex_link_point(vf.point, nf.point, false, 0.45 * units::cm, out));
    CHECK(out.x() == doctest::Approx(0.45 * units::cm));
    CHECK(out.y() == doctest::Approx(0.0));
    CHECK(out.z() == doctest::Approx(0.0));
    CHECK((out - vf.point).magnitude() == doctest::Approx(0.45 * units::cm));
}

TEST_CASE("o299 vertex link: the same face gives the midpoint, as today and as the prototype")
{
    const Point v(1 * units::cm, 2 * units::cm, 3 * units::cm), nb(3 * units::cm, 2 * units::cm, 7 * units::cm);
    Point out;
    REQUIRE(Clus::PR::dqdx_vertex_link_point(v, nb, true, 0.45 * units::cm, out));
    const Point mid = (nb + v) / 2.0;          // the expression of :8676 / :8679, bit for bit
    CHECK(out.x() == mid.x());
    CHECK(out.y() == mid.y());
    CHECK(out.z() == mid.z());
}

TEST_CASE("o299 vertex link: a zero-length link on another face gives no point")
{
    const Point v(5 * units::cm, 0, 0);
    Point out(-1, -1, -1);
    CHECK_FALSE(Clus::PR::dqdx_vertex_link_point(v, v, false, 0.45 * units::cm, out));
    CHECK(out.x() == doctest::Approx(-1.0));   // untouched
}
