// FitTables (pr_ml doc 123, O1139): the segments of the fit from the job's memory, with one neutrino candidate and with two.
#include "WireCellClus/Facade.h"
#include "WireCellClus/FitTables.h"
#include "WireCellClus/PRGraph.h"
#include "WireCellClus/PRSegment.h"
#include "WireCellClus/PRVertex.h"
#include "WireCellClus/TrackFitting.h"
#include "WireCellUtil/PointTree.h"
#include "WireCellUtil/Units.h"
#include "WireCellUtil/doctest.h"

#include <string>
#include <vector>

using namespace WireCell;
using namespace WireCell::Clus;
using Facade::Cluster;

namespace {
    /// A fit with a segment of three points per cluster, in this order; x tells the fit, y the cluster.
    std::shared_ptr<TrackFitting> fit_of(const std::vector<Cluster*>& clusters, double x)
    {
        auto graph = std::make_shared<PR::Graph>();
        auto fit = std::make_shared<TrackFitting>();
        fit->add_graph(graph);
        for (auto* c : clusters) {
            auto s = std::make_shared<PR::Segment>();
            std::vector<PR::Fit> f(3);
            std::vector<PR::WCPoint> w(3);
            for (int i = 0; i < 3; ++i) {
                f[i].point = w[i].point = Point(x * units::mm, c->get_cluster_id() * units::mm, i * units::cm);
                f[i].dQ = 5000;
                f[i].dx = i ? 0.5 * units::cm : 0;
                f[i].reduced_chi2 = 2;
            }
            s->cluster(c);
            s->fits(f);
            s->wcpts(w);
            PR::add_segment(*graph, s, std::make_shared<PR::Vertex>(), std::make_shared<PR::Vertex>());
        }
        return fit;
    }
    struct Event {
        PointCloud::Tree::Points::node_t root;
        Facade::Grouping& live;
        std::vector<Cluster*> clusters;
        Event()
          : live(root.value.facade<Facade::Ensemble>()->make_grouping("live"))
        {
            for (int id : {4, 9}) {
                auto& c = live.make_child();
                c.set_ident(id);
                c.set_cluster_id(id);
                clusters.push_back(&c);
            }
        }
    };
}  // namespace

TEST_CASE("fit tables: no fit, one fit")
{
    Event e;
    CHECK(FitValues::tables(e.live).segments.empty());
    e.live.set_track_fitting(fit_of(e.clusters, 1));
    const auto t = FitValues::tables(e.live);
    REQUIRE(t.segments.size() == 2);
    CHECK(t.segments[0].id < t.segments[1].id);
    REQUIRE(t.segments[0].points.size() == 3);
    CHECK(t.segments[0].points[2][1] == doctest::Approx(4));     // mm
    CHECK(t.segments[0].points[2][2] == doctest::Approx(20));
    CHECK(t.segments[0].dqdx[0] == 0);                           // no length there
    CHECK(t.segments[0].dqdx[1] == doctest::Approx(10000));      // electrons per cm
    CHECK(t.segments[0].chi2[1] == 2);
}

TEST_CASE("fit tables: two candidates, each fit holds every cluster")
{
    Event e;
    e.live.set_track_fitting("nu0", fit_of({e.clusters[0], e.clusters[1]}, 1));
    e.live.set_track_fitting("nu1", fit_of({e.clusters[1], e.clusters[0]}, 2));
    auto t = FitValues::tables(e.live);
    REQUIRE(t.segments.size() == 2);    // not four, and no stop
    for (const auto& s : t.segments) CHECK(s.points[0][0] == doctest::Approx(2));    // of the last fit
    CHECK(t.segments[0].points[0][1] == doctest::Approx(4));
    CHECK(t.segments[1].points[0][1] == doctest::Approx(9));

    Event f;    // the second fit holds its own cluster only
    f.live.set_track_fitting("nu0", fit_of(f.clusters, 1));
    f.live.set_track_fitting("nu1", fit_of({f.clusters[1]}, 2));
    t = FitValues::tables(f.live);
    REQUIRE(t.segments.size() == 2);
    CHECK(t.segments[0].points[0][0] == doctest::Approx(1));
    CHECK(t.segments[1].points[0][0] == doctest::Approx(2));
}
