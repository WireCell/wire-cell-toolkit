// pr_ml O310 (datalane sec 6.122): the WCT_VTX_DUMP debug lines of TrackFitting::do_multi_tracking / check_and_reset_close_vertices.
// Debug only: with the variable unset no line is formatted and no file is opened (the dump's FILE* stays null), so the
// reconstruction is byte-identical; that is the gate's job (sec 6.122), not this test's.  This test pins the line formats the
// registered read (d96_vtxread.py) parses.  Fails without the patch: the three formatters do not exist on dce092b6.
#include "WireCellClus/PRSegmentFunctions.h"
#include "WireCellUtil/Units.h"
#include "WireCellUtil/doctest.h"

#include <limits>
#include <string>

using namespace WireCell;

TEST_CASE("o310 vtx dump: the vertex line (positions in cm to 1e-4, degree, fit index, fit range)")
{
    const Point fit(12.5 * units::mm, -3 * units::cm, 100 * units::cm), wcpt(13 * units::mm, -3 * units::cm, 100.25 * units::cm);
    const std::string s = Clus::PR::vtx_dump_vertex_line(7, "org2", 42, 2, fit, wcpt, 3, 0.6 * units::cm);
    CHECK(s == "7 org2 V 42 2 1.2500 -3.0000 100.0000 1.3000 -3.0000 100.2500 3 0.6000\n");
}

TEST_CASE("o310 vtx dump: the segment line (graph index, cluster, segment id(), end vertices, fit count, end points)")
{
    const Point a(0, 0, 0), b(1 * units::cm, 2 * units::cm, 3 * units::cm);
    CHECK(Clus::PR::vtx_dump_segment_line(1, "fit1", 302, 46, 493, 184, 667, 2, a, b) ==
          "1 fit1 S 302 46 493 184 667 2 0.0000 0.0000 0.0000 1.0000 2.0000 3.0000\n");
}

TEST_CASE("o310 vtx dump: an unset graph index prints -1; the reset line flags degree-1 ends")
{
    const size_t none = std::numeric_limits<size_t>::max();
    CHECK(Clus::PR::vtx_dump_index(none) == -1);
    CHECK(Clus::PR::vtx_dump_index(5) == 5);
    CHECK(Clus::PR::vtx_dump_reset_line(9, 302, 184, none, 0.0005 * units::cm, 2, 1) == "9 reset R 302 184 -1 0.000500 2 1 0 1\n");
    const Point p(1, 2, 3);
    CHECK(Clus::PR::vtx_dump_vertex_line(1, "in", none, 0, p, p, -1, -1).rfind("1 in V -1 0 ", 0) == 0);
}
