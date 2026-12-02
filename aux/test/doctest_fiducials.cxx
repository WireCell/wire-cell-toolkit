#include "WireCellUtil/doctest.h"
#include "WireCellUtil/Logging.h"
#include "WireCellUtil/PluginManager.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/Point.h"
#include "WireCellUtil/Persist.h"
#include "WireCellIface/IFiducial.h"
#include "WireCellIface/IConfigurable.h"
using namespace WireCell;
using spdlog::debug;

TEST_CASE("aux boxfiducial") {
    PluginManager& pm = PluginManager::instance();
    pm.add("WireCellAux");

    {
        auto icfg = Factory::lookup<IConfigurable>("BoxFiducial");
        auto cfg = icfg->default_configuration();
        cfg["bounds"]["tail"]["x"] = 0;
        cfg["bounds"]["tail"]["y"] = 0;
        cfg["bounds"]["tail"]["z"] = 0;
        cfg["bounds"]["head"]["x"] = 10;
        cfg["bounds"]["head"]["y"] = 10;
        cfg["bounds"]["head"]["z"] = 10;
        icfg->configure(cfg);
    }

    {
        auto fv = Factory::lookup_tn<IFiducial>("BoxFiducial");

        CHECK(fv->contained(Point(0,0,0)));
        CHECK(fv->contained(Point(10,10,10)));
        CHECK(! fv->contained(Point(10.1,10.1,10.1)));
        CHECK(! fv->contained(Point(-0.1,-0.1,-0.1)));
    }

}


TEST_CASE("aux polyfiducial") {
    PluginManager& pm = PluginManager::instance();
    pm.add("WireCellAux");

    const std::string jsonnet_config = R"(
[
    {                           // each slab
        local npts = n + 3,
        local ang = (2*3.1415)/npts,

        min: n,
        max: n+1,
        corners:[
            [std.cos(ang*i), std.sin(ang*i)]
            for i in std.range(0, npts-1)]
    } for n in std.range(0,5)
]
)";

    {
        auto icfg = Factory::lookup<IConfigurable>("PolyFiducial");
        auto cfg = icfg->default_configuration();
        cfg["slabs"] = Persist::loads(jsonnet_config);
        icfg->configure(cfg);
    }

    {
        auto fv = Factory::lookup_tn<IFiducial>("PolyFiducial");

        CHECK(! fv->contained(Point(-1,0,0))); // before on axis
        CHECK(  fv->contained(Point( 0,0,0))); // low edge on axis
        CHECK(  fv->contained(Point( 6,0,0))); // high edge on axis
        CHECK(! fv->contained(Point(6.1,0,0))); // after on axis

        // first slab is a triangle with a corner at (y=1,z=0)
        CHECK(  fv->contained(Point(0.5, 0.9999, 0)) );
        CHECK(! fv->contained(Point(0.5, 1.0001, 0)) );
        CHECK(! fv->contained(Point(0.5, 1.0, 0.1)) );

    }

}


// ---------------------------------------------------------------------------
// ai-helper issue 50 (SBND effective boundary).  The polygon fiducials below
// are the WCT form of the MicroBooNE prototype's ToyFiducial: stacked polygon
// slabs (PolyFiducial) in two projections, AND-ed by a CompositeFiducial.  The
// SBND / PDHD / PDVD curved_fiducial.jsonnet configurations rely on the
// behaviour that these tests pin.  They test the existing code only.
// ---------------------------------------------------------------------------

// Configure one named fiducial from a Jsonnet "data" object and return it.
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

TEST_CASE("aux polyfiducial multislab: slabs are OR-ed, slab edges are inclusive")
{
    PluginManager& pm = PluginManager::instance();
    pm.add("WireCellAux");

    // Two slabs along z (axis 2).  Corners are (x, y).
    //   slab 0: z in [0, 10],  x in [0, 10), y in [0, 10)
    //   slab 1: z in [10, 20], x in [0, 4),  y in [0, 10)   (a narrower polygon)
    auto fv = make_fiducial("PolyFiducial", "i50-multislab", R"({
        axis: 2,
        slabs: [
            { min: 0,  max: 10, corners: [[0,0],[10,0],[10,10],[0,10]] },
            { min: 10, max: 20, corners: [[0,0],[4,0],[4,10],[0,10]] },
        ],
    })");

    // Each slab uses its own polygon.
    CHECK(  fv->contained(Point(8, 5, 5)));    // slab 0, wide polygon
    CHECK(! fv->contained(Point(8, 5, 15)));   // slab 1, narrow polygon
    CHECK(  fv->contained(Point(2, 5, 15)));   // slab 1

    // The shared slab edge (z = 10) belongs to BOTH slabs, and slabs are OR-ed:
    // a point there is contained if either polygon contains it.
    CHECK(  fv->contained(Point(8, 5, 10)));
    CHECK(  fv->contained(Point(2, 5, 10)));

    // The outer slab edges are inclusive.
    CHECK(  fv->contained(Point(2, 5, 0)));
    CHECK(  fv->contained(Point(2, 5, 20)));

    // The union bounding box is a short circuit: a point beyond the slab span
    // is not contained, even though it is inside the polygon in (x, y).
    CHECK(! fv->contained(Point(2, 5, -0.1)));
    CHECK(! fv->contained(Point(2, 5, 20.1)));
}

TEST_CASE("aux polyfiducial: the corner order is (axis+1, axis+2) mod 3")
{
    PluginManager& pm = PluginManager::instance();
    pm.add("WireCellAux");

    // The same corner list, a = 0..10 and b = 0..2, on each axis.
    const std::string corners = "[[0,0],[10,0],[10,2],[0,2]]";
    auto along_x = make_fiducial("PolyFiducial", "i50-axis0",
                                 "{axis: 0, slabs: [{min: -100, max: 100, corners: " + corners + "}]}");
    auto along_y = make_fiducial("PolyFiducial", "i50-axis1",
                                 "{axis: 1, slabs: [{min: -100, max: 100, corners: " + corners + "}]}");
    auto along_z = make_fiducial("PolyFiducial", "i50-axis2",
                                 "{axis: 2, slabs: [{min: -100, max: 100, corners: " + corners + "}]}");

    // axis 0 (x): corners are (y, z).
    CHECK(  along_x->contained(Point(50, 8, 1)));
    CHECK(! along_x->contained(Point(50, 1, 8)));
    // axis 1 (y): corners are (z, x), NOT (x, z).
    CHECK(  along_y->contained(Point(1, 50, 8)));
    CHECK(! along_y->contained(Point(8, 50, 1)));
    // axis 2 (z): corners are (x, y).
    CHECK(  along_z->contained(Point(8, 1, 50)));
    CHECK(! along_z->contained(Point(1, 8, 50)));
}

TEST_CASE("aux compositefiducial: 'and' of an x-y and a z-x polygon, and 'or'")
{
    PluginManager& pm = PluginManager::instance();
    pm.add("WireCellAux");

    // x-y polygon (binned in z): |x| < 10, |y| < 20.
    make_fiducial("PolyFiducial", "i50-comp-xy", R"({
        axis: 2,
        slabs: [{ min: -1000, max: 1000, corners: [[-10,-20],[10,-20],[10,20],[-10,20]] }],
    })");
    // z-x polygon (binned in y), corners (z, x): 0 < z < 50, |x| < 10.
    make_fiducial("PolyFiducial", "i50-comp-zx", R"({
        axis: 1,
        slabs: [{ min: -1000, max: 1000, corners: [[0,-10],[50,-10],[50,10],[0,10]] }],
    })");
    auto fv_and = make_fiducial("CompositeFiducial", "i50-comp-and", R"({
        logic: 'and',
        fiducials: ['PolyFiducial:i50-comp-xy', 'PolyFiducial:i50-comp-zx'],
    })");
    auto fv_or = make_fiducial("CompositeFiducial", "i50-comp-or", R"({
        logic: 'or',
        fiducials: ['PolyFiducial:i50-comp-xy', 'PolyFiducial:i50-comp-zx'],
    })");

    const Point both(0, 0, 25);         // inside both projections
    const Point xy_only(0, 0, 60);      // inside x-y, outside z-x (z too large)
    const Point zx_only(0, 30, 25);     // inside z-x, outside x-y (y too large)
    const Point neither(0, 30, 60);

    CHECK(  fv_and->contained(both));
    CHECK(! fv_and->contained(xy_only));
    CHECK(! fv_and->contained(zx_only));
    CHECK(! fv_and->contained(neither));

    CHECK(  fv_or->contained(both));
    CHECK(  fv_or->contained(xy_only));
    CHECK(  fv_or->contained(zx_only));
    CHECK(! fv_or->contained(neither));
}

TEST_CASE("aux fiducials: the flat SBND polygon pair equals the sbnd_pr_fv box")
{
    PluginManager& pm = PluginManager::instance();
    pm.add("WireCellAux");

    // The sbnd_pr_fv box (cfg/pgrapher/experiment/sbnd/clus.jsonnet), in cm.
    // The numbers are scale free here: the same unit is used for box and polygons.
    const double XW = 201.05, YW = 199.312, ZLO = 0.85, ZHI = 500.15;

    auto box = make_fiducial("BoxFiducial", "i50-sbnd-box", R"({
        bounds: { tail: {x: -201.05, y: -199.312, z: 0.85},
                  head: {x:  201.05, y:  199.312, z: 500.15} },
    })");
    // What sbnd/curved_fiducial.jsonnet builds with profile = null (flat).
    make_fiducial("PolyFiducial", "i50-sbnd-flat-xy", R"({
        axis: 2,
        slabs: [{ min: -1000, max: 1000,
                  corners: [[-201.05,-199.312],[201.05,-199.312],[201.05,199.312],[-201.05,199.312]] }],
    })");
    make_fiducial("PolyFiducial", "i50-sbnd-flat-zx", R"({
        axis: 1,
        slabs: [{ min: -1000, max: 1000,
                  corners: [[0.85,-201.05],[500.15,-201.05],[500.15,201.05],[0.85,201.05]] }],
    })");
    auto flat = make_fiducial("CompositeFiducial", "i50-sbnd-flat", R"({
        logic: 'and',
        fiducials: ['PolyFiducial:i50-sbnd-flat-xy', 'PolyFiducial:i50-sbnd-flat-zx'],
    })");

    // Off the walls, box and polygon pair agree everywhere.  The grid steps are
    // chosen so that no grid point is on a wall.
    size_t ninside = 0, ntotal = 0, ndiffer = 0;
    for (double x = -210.0; x <= 210.0; x += 7.0) {
        for (double y = -210.0; y <= 210.0; y += 7.0) {
            for (double z = -10.0; z <= 510.0; z += 6.5) {
                const Point p(x, y, z);
                const bool in_box = box->contained(p);
                if (flat->contained(p) != in_box) ++ndiffer;
                ++ntotal;
                if (in_box) ++ninside;
            }
        }
    }
    CHECK(ndiffer == 0);
    CHECK(ninside > 0);
    CHECK(ninside < ntotal);

    // A step of 1e-6 each side of every wall: the two volumes agree.
    const double eps = 1e-6;
    const double walls[6][4] = {
        // axis, wall position, inside direction, (unused)
        {0, -XW, +1, 0}, {0, +XW, -1, 0},
        {1, -YW, +1, 0}, {1, +YW, -1, 0},
        {2, ZLO, +1, 0}, {2, ZHI, -1, 0},
    };
    for (const auto& w : walls) {
        const int axis = static_cast<int>(w[0]);
        Point p(10.0, 20.0, 250.0);
        p[axis] = w[1] + w[2] * eps;
        CHECK(box->contained(p));
        CHECK(flat->contained(p));
        p[axis] = w[1] - w[2] * eps;
        CHECK(! box->contained(p));
        CHECK(! flat->contained(p));
    }

    // EXACTLY on a wall the two differ, and this is the only difference.
    // The box is closed: a point on any wall is contained.  The polygon test
    // (pnpoly) is half open: a point on a LOW wall is contained, a point on a
    // HIGH wall is not.  A tagger result that changes between the box and the
    // flat polygon pair must come from a point exactly on a high wall.
    CHECK(  box->contained(Point(-XW, 20, 250)));
    CHECK( flat->contained(Point(-XW, 20, 250)));
    CHECK(  box->contained(Point(10, -YW, 250)));
    CHECK( flat->contained(Point(10, -YW, 250)));
    CHECK(  box->contained(Point(10, 20, ZLO)));
    CHECK( flat->contained(Point(10, 20, ZLO)));

    CHECK(  box->contained(Point(+XW, 20, 250)));
    CHECK(!flat->contained(Point(+XW, 20, 250)));
    CHECK(  box->contained(Point(10, +YW, 250)));
    CHECK(!flat->contained(Point(10, +YW, 250)));
    CHECK(  box->contained(Point(10, 20, ZHI)));
    CHECK(!flat->contained(Point(10, 20, ZHI)));
}
