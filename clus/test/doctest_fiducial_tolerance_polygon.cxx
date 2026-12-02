// ai-helper issue 50 (SBND effective boundary): the tagger tolerance probe
// against a polygon fiducial.
//
// The taggers apply their margins through a tolerance vector, not through the
// fiducial volume: FiducialUtils::inside_fiducial_volume(p, tol) tests six
// probe points, p shifted along -x, +x, -y, +y, -z, +z, and requires that the
// fiducial contains all six.  The same six-probe code is repeated in
// Clustering_Util (cluster_fc_check), TaggerCheckTGM, NeutrinoTaggerCosmic,
// NeutrinoTaggerNuE and NeutrinoTaggerSinglePhoton.  All of them call only
// IFiducial::contained(), so a polygon fiducial drops in.
//
// This file pins, for a polygon fiducial (PolyFiducial x-y AND z-x):
//  * a negative tolerance shrinks the volume by |tolerance| at a flat wall;
//  * the index convention of the size-6 vector, [x_lo, x_hi, y_lo, y_hi, 4, 5]:
//    index 4 is applied as contained(z - tol[4]), so a NEGATIVE entry insets
//    the DOWNSTREAM (high z) wall, and index 5 insets the UPSTREAM (low z) wall.
//    cfg/pgrapher/experiment/sbnd/clus.jsonnet (sbnd_pr_fv_margins) relies on it;
//  * at a SLANTED wall the probe moves the POINT along an axis, it does not move
//    the wall along its normal.  The effective margin perpendicular to the wall
//    is therefore smaller than |tolerance|.  A cushion that must be exact has to
//    go into the polygon vertices (the cushion_* arguments of curved_fiducial.jsonnet).

#include "WireCellClus/FiducialUtils.h"

#include "WireCellIface/IConfigurable.h"
#include "WireCellIface/IFiducial.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/Persist.h"
#include "WireCellUtil/PluginManager.h"
#include "WireCellUtil/Point.h"
#include "WireCellUtil/doctest.h"

#include <string>
#include <vector>

using namespace WireCell;

static IFiducial::pointer make_fiducial(const std::string& type, const std::string& name,
                                        const std::string& jsonnet_data)
{
    auto icfg = Factory::lookup<IConfigurable>(type, name);
    auto cfg = icfg->default_configuration();
    const auto data = Persist::loads(jsonnet_data);
    for (const auto& key : data.getMemberNames()) {
        cfg[key] = data[key];
    }
    icfg->configure(cfg);
    return Factory::find_tn<IFiducial>(type + ":" + name);
}

// A FiducialUtils that holds only the fiducial.  inside_fiducial_volume() reads
// nothing else.
static Clus::FiducialUtils make_fu(IFiducial::pointer fid)
{
    return Clus::FiducialUtils(Clus::FiducialUtils::StaticData{nullptr, fid, nullptr});
}

TEST_CASE("fiducial tolerance: six probes against a flat polygon pair")
{
    PluginManager& pm = PluginManager::instance();
    pm.add("WireCellAux");

    // |x| < 100, |y| < 100, 0 < z < 500, as an x-y and a z-x polygon.
    make_fiducial("PolyFiducial", "i50-tol-xy", R"({
        axis: 2,
        slabs: [{ min: -1000, max: 1000, corners: [[-100,-100],[100,-100],[100,100],[-100,100]] }],
    })");
    make_fiducial("PolyFiducial", "i50-tol-zx", R"({
        axis: 1,
        slabs: [{ min: -1000, max: 1000, corners: [[0,-100],[500,-100],[500,100],[0,100]] }],
    })");
    auto fid = make_fiducial("CompositeFiducial", "i50-tol-fv", R"({
        logic: 'and',
        fiducials: ['PolyFiducial:i50-tol-xy', 'PolyFiducial:i50-tol-zx'],
    })");
    const auto fu = make_fu(fid);

    SUBCASE("an empty vector is the bare containment test") {
        CHECK(  fu.inside_fiducial_volume(Point(99, 0, 250)));
        CHECK(! fu.inside_fiducial_volume(Point(101, 0, 250)));
    }

    SUBCASE("a uniform negative tolerance shrinks every wall") {
        const std::vector<double> tol = {-5.0};
        CHECK(  fu.inside_fiducial_volume(Point(0, 0, 250), tol));
        CHECK(  fu.inside_fiducial_volume(Point(94, 0, 250), tol));
        CHECK(! fu.inside_fiducial_volume(Point(96, 0, 250), tol));
        CHECK(! fu.inside_fiducial_volume(Point(-96, 0, 250), tol));
        CHECK(! fu.inside_fiducial_volume(Point(0, 96, 250), tol));
        CHECK(! fu.inside_fiducial_volume(Point(0, -96, 250), tol));
        CHECK(! fu.inside_fiducial_volume(Point(0, 0, 4), tol));
        CHECK(! fu.inside_fiducial_volume(Point(0, 0, 496), tol));
    }

    SUBCASE("size 6: x and y margins act on both walls of their axis") {
        // The SBND shape: [-x, -x, -y, -y, -zmax, -zmin].
        const std::vector<double> tol = {-2.5, -2.5, -3.0, -3.0, -5.0, -3.0};
        CHECK(  fu.inside_fiducial_volume(Point(97, 0, 250), tol));
        CHECK(! fu.inside_fiducial_volume(Point(98, 0, 250), tol));
        CHECK(  fu.inside_fiducial_volume(Point(-97, 0, 250), tol));
        CHECK(! fu.inside_fiducial_volume(Point(-98, 0, 250), tol));
        CHECK(  fu.inside_fiducial_volume(Point(0, 96.5, 250), tol));
        CHECK(! fu.inside_fiducial_volume(Point(0, 97.5, 250), tol));
        CHECK(  fu.inside_fiducial_volume(Point(0, -96.5, 250), tol));
        CHECK(! fu.inside_fiducial_volume(Point(0, -97.5, 250), tol));
    }

    SUBCASE("size 6: index 4 insets the DOWNSTREAM z wall, index 5 the UPSTREAM z wall") {
        const std::vector<double> tol = {-2.5, -2.5, -3.0, -3.0, -5.0, -3.0};
        // downstream wall at z = 500: the margin is |tol[4]| = 5
        CHECK(  fu.inside_fiducial_volume(Point(0, 0, 494), tol));
        CHECK(! fu.inside_fiducial_volume(Point(0, 0, 496), tol));
        // upstream wall at z = 0: the margin is |tol[5]| = 3
        CHECK(  fu.inside_fiducial_volume(Point(0, 0, 4), tol));
        CHECK(! fu.inside_fiducial_volume(Point(0, 0, 2), tol));
    }

    SUBCASE("the sign of a uniform tolerance does not matter") {
        // The two probes of an axis are p - tol and p + tol.  With one value for
        // both walls the probe pair is the same for +tol and -tol, so a positive
        // uniform tolerance shrinks the volume too.  It never grows it.
        const std::vector<double> neg = {-5.0}, pos = {5.0};
        for (double z : {-6.0, -4.0, 4.0, 6.0, 250.0, 494.0, 496.0, 504.0}) {
            CAPTURE(z);
            CHECK(fu.inside_fiducial_volume(Point(0, 0, z), pos)
                  == fu.inside_fiducial_volume(Point(0, 0, z), neg));
        }
        CHECK(! fu.inside_fiducial_volume(Point(0, 0, -4), pos));
        CHECK(  fu.inside_fiducial_volume(Point(0, 0, 6), pos));
    }
}

TEST_CASE("fiducial tolerance: a slanted polygon wall")
{
    PluginManager& pm = PluginManager::instance();
    pm.add("WireCellAux");

    // An x-y polygon whose high-y wall slants: y_wall = 100 - 0.5 * x for x in
    // [0, 100] (from (0,100) down to (100,50)).  The z-x polygon is wide open.
    make_fiducial("PolyFiducial", "i50-slant-xy", R"({
        axis: 2,
        slabs: [{ min: -1000, max: 1000, corners: [[0,0],[100,0],[100,50],[0,100]] }],
    })");
    make_fiducial("PolyFiducial", "i50-slant-zx", R"({
        axis: 1,
        slabs: [{ min: -1000, max: 1000, corners: [[-1000,-1000],[1000,-1000],[1000,1000],[-1000,1000]] }],
    })");
    auto fid = make_fiducial("CompositeFiducial", "i50-slant-fv", R"({
        logic: 'and',
        fiducials: ['PolyFiducial:i50-slant-xy', 'PolyFiducial:i50-slant-zx'],
    })");
    const auto fu = make_fu(fid);

    // At x = 50 the wall is at y = 75.
    CHECK(  fu.inside_fiducial_volume(Point(50, 74, 0)));
    CHECK(! fu.inside_fiducial_volume(Point(50, 76, 0)));

    // y-only tolerance of -4: the +y probe must stay under the wall, so the
    // limit along y is 75 - 4 = 71.
    const std::vector<double> tol_y = {0.0, 0.0, -4.0, -4.0, 0.0, 0.0};
    CHECK(  fu.inside_fiducial_volume(Point(50, 70.5, 0), tol_y));
    CHECK(! fu.inside_fiducial_volume(Point(50, 71.5, 0), tol_y));

    // x-only tolerance of -4: the +x probe at x = 54 sees the wall at y = 73,
    // so the slanted wall moves down by 0.5 * 4 = 2 along y.
    const std::vector<double> tol_x = {-4.0, -4.0, 0.0, 0.0, 0.0, 0.0};
    CHECK(  fu.inside_fiducial_volume(Point(50, 72.5, 0), tol_x));
    CHECK(! fu.inside_fiducial_volume(Point(50, 73.5, 0), tol_x));

    // x and y tolerance of -4 together: each probe moves along ONE axis, so the
    // limit is the tighter of the two (71), not their sum (69).  The margin
    // perpendicular to the wall is 4 * cos(atan(0.5)) = 3.58, less than 4.
    const std::vector<double> tol_xy = {-4.0, -4.0, -4.0, -4.0, 0.0, 0.0};
    CHECK(  fu.inside_fiducial_volume(Point(50, 70.5, 0), tol_xy));
    CHECK(! fu.inside_fiducial_volume(Point(50, 71.5, 0), tol_xy));
}
