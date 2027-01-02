// ClusteringVertexFinder (pr_ml doc 123, O1139, step 17): the component around VertexFinder, with two stand-in networks that take the most
// upstream cell for the start.  Which groups are asked, what stands in the table, units, refusals.
#include "WireCellAux/SimpleTensor.h"
#include "WireCellAux/SimpleTensorSet.h"
#include "WireCellClus/ClusteringFuncs.h"
#include "WireCellClus/Facade.h"
#include "WireCellClus/IEnsembleVisitor.h"
#include "WireCellClus/PRGraph.h"
#include "WireCellClus/PRSegment.h"
#include "WireCellClus/PRVertex.h"
#include "WireCellClus/TrackFitting.h"
#include "WireCellIface/IConfigurable.h"
#include "WireCellIface/ITensorForward.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/PluginManager.h"
#include "WireCellUtil/PointTree.h"
#include "WireCellUtil/Units.h"
#include "WireCellUtil/doctest.h"

#include <string>
#include <vector>

using namespace WireCell;
using namespace WireCell::PointCloud;
using namespace WireCell::PointCloud::Tree;
using namespace WireCell::Clus;
using namespace WireCell::Clus::Facade;
using fa_float_t = WireCell::Clus::Facade::float_t;
using fa_int_t = WireCell::Clus::Facade::int_t;

namespace upstream {
    int calls = 0;
    /// Every cell says no, but the one with the smallest z says: the start is here.
    class Network : public ITensorForward {
      public:
        virtual ITensorSet::pointer forward(const ITensorSet::pointer& input) const
        {
            ++calls;
            const auto& in = *input->tensors();
            REQUIRE(in.size() == 7);
            const size_t n = in[0]->shape().at(0);
            const auto* cells = reinterpret_cast<const int64_t*>(in[0]->data());
            size_t first = 0;
            for (size_t i = 1; i < n; ++i) {
                if (cells[3 * i + 2] < cells[3 * first + 2]) first = i;
            }
            std::vector<float> start(n, -20), offset(3 * n, 0), one{20}, none{0};
            start[first] = 20;
            const auto t = [](const std::vector<float>& v) { return std::make_shared<Aux::SimpleTensor>(ITensor::shape_t{v.size()}, v.data()); };
            return std::make_shared<Aux::SimpleTensorSet>(
                0, Configuration(), std::make_shared<ITensor::vector>(ITensor::vector{t(start), t(start), t(offset), t(none), t(one), t(none), t(none), t(one)}));
        }
    };
}  // namespace upstream
WIRECELL_FACTORY(DoctestUpstreamNetwork, upstream::Network, WireCell::ITensorForward)

namespace {
    const Scope kScope{"3d", {"x_t0cor", "y", "z"}};
    constexpr int kPoints = 20;
    Point on_track(double y, int i) { return Point(502.5, y, 1002.5 + 10 * i); }    // mm

    /// A track along z at this y, one image point every cm, all in one group.
    Cluster& add_track(Grouping& g, int ident, double y, int group)
    {
        Cluster& c = g.make_child();
        c.set_ident(ident);
        c.set_cluster_id(ident);
        Blob& b = c.make_child();
        std::vector<fa_int_t> zero{0};
        const std::vector<fa_float_t> nought{0};
        Dataset scalar({{"charge", Array(nought)}, {"center_x", Array(nought)}, {"center_y", Array(nought)}, {"center_z", Array(nought)}, {"npoints", Array(std::vector<fa_int_t>{kPoints})}});
        for (const std::string k : {"wpid", "slice_index_min", "slice_index_max", "u_wire_index_min", "u_wire_index_max", "v_wire_index_min", "v_wire_index_max", "w_wire_index_min", "w_wire_index_max",
                                    "max_wire_interval", "min_wire_interval", "max_wire_type", "min_wire_type"}) scalar.add(k, Array(zero));
        b.value().local_pcs()["scalar"] = scalar;
        std::vector<double> x, ys, z;
        for (int i = 0; i < kPoints; ++i) {
            const auto p = on_track(y, i);
            x.push_back(p.x());
            ys.push_back(p.y());
            z.push_back(p.z());
        }
        Dataset points({{"x", Array(x)}, {"x_t0cor", Array(x)}, {"y", Array(ys)}, {"z", Array(z)}});
        for (const std::string p : {"u", "v", "w"}) {
            points.add(p + "charge_val", Array(std::vector<double>(kPoints, 3000.0)));
            points.add(p + "charge_unc", Array(std::vector<double>(kPoints, 50.0)));
        }
        b.value().local_pcs()["3d"] = points;
        c.set_scope_filter(kScope, true);
        c.local_pcs()["ia_points"] = Dataset({{"x", Array(x)}, {"y", Array(ys)}, {"z", Array(z)}, {"group", Array(std::vector<int>(kPoints, group))}, {"piece", Array(std::vector<int>(kPoints, group))}});
        return c;
    }

    /// Group 0: the candidate's track, fitted.  Group 2: a cosmic, fitted too.  The last cluster has points without a group.
    struct Event {
        Points::node_t root;
        Ensemble* ensemble{nullptr};
        Grouping* live{nullptr};
        explicit Event(bool fitted = true)
        {
            ensemble = root.value.facade<Ensemble>();
            live = &ensemble->make_grouping("live");
            Cluster& neutrino = add_track(*live, 5, 2.5, 0);
            Cluster& cosmic = add_track(*live, 6, 1002.5, 2);
            add_track(*live, 7, -1002.5, -1);
            if (!fitted) return;
            auto graph = std::make_shared<PR::Graph>();
            auto fit = std::make_shared<TrackFitting>();
            fit->add_graph(graph);
            live->set_track_fitting(fit);
            add_line(*graph, neutrino, 2.5);
            add_line(*graph, cosmic, 1002.5);
            fit->set_main_cluster_id(5);
        }
        static void add_line(PR::Graph& graph, Cluster& seen, double y)
        {
            std::vector<PR::VertexPtr> ends;
            for (int i : {0, kPoints - 1}) {
                auto v = std::make_shared<PR::Vertex>();
                PR::Fit f;
                f.point = on_track(y, i);
                f.dQ = 50000;
                v->fit(f);
                v->cluster(&seen);
                ends.push_back(v);
            }
            auto s = std::make_shared<PR::Segment>();
            std::vector<PR::Fit> fits;
            std::vector<PR::WCPoint> way;
            for (int i = 0; i < kPoints; ++i) {
                PR::Fit f;
                f.point = on_track(y, i);
                f.dQ = 50000;
                fits.push_back(f);
                PR::WCPoint w;
                w.point = f.point;
                way.push_back(w);
            }
            s->cluster(&seen);
            s->wcpts(way);
            s->fits(fits);
            PR::add_segment(graph, s, ends[0], ends[1]);
        }
    };

    Configuration networks()
    {
        Configuration c;
        c["detector"] = "sbnd";
        c["first"] = "DoctestUpstreamNetwork:first";
        c["second"] = "DoctestUpstreamNetwork:second";
        return c;
    }
    IEnsembleVisitor::pointer finder(const std::string& name, const Configuration& change)
    {
        PluginManager::instance().add("WireCellClus");
        make_DoctestUpstreamNetwork_factory();
        for (const std::string n : {"first", "second"}) Factory::lookup<ITensorForward>("DoctestUpstreamNetwork", n);
        auto c = Factory::lookup<IConfigurable>("ClusteringVertexFinder", "doctest_" + name);
        auto cfg = c->default_configuration();
        for (const auto& key : change.getMemberNames()) cfg[key] = change[key];
        c->configure(cfg);
        return Factory::find_tn<IEnsembleVisitor>("ClusteringVertexFinder:doctest_" + name);
    }
    template <typename T>
    std::vector<T> column(const Event& e, const std::string& key)
    {
        const auto a = e.live->get_pc("ia_starts").get(key);
        REQUIRE(a);
        const auto v = a->elements<T>();
        return {v.begin(), v.end()};
    }
    using Ints = std::vector<int>;
}  // namespace

TEST_CASE("clustering vertex finder: the candidate's group gets its start, a fitted cosmic none")
{
    Event e;
    upstream::calls = 0;
    finder("candidate", networks())->visit(*e.ensemble);
    CHECK(upstream::calls > 4);    // four grids of the first network, then the boxes
    REQUIRE(e.live->has_pc("ia_starts"));
    CHECK(column<int>(e, "group") == Ints{0, 2});
    CHECK(column<int>(e, "neutrino") == Ints{1, 0});
    CHECK(column<int>(e, "found") == Ints{1, 0});
    CHECK(column<int>(e, "nclusters") == Ints{1, 1});
    const auto begin = on_track(2.5, 0);    // in mm; a cell may hold the next point, too
    CHECK(std::abs(column<double>(e, "x")[0] - begin.x()) < 0.1);
    CHECK(std::abs(column<double>(e, "y")[0] - begin.y()) < 0.1);
    CHECK(std::abs(column<double>(e, "z")[0] - begin.z()) < 5);
    CHECK(column<double>(e, "score")[0] > 0.5);
    for (const std::string k : {"x", "y", "z", "score"}) CHECK(column<double>(e, k)[1] == 0);
}

TEST_CASE("clustering vertex finder: two candidates, a start for each")
{
    Event e, other;
    auto first = e.live->get_track_fitting();
    auto second = std::make_shared<TrackFitting>();
    auto graph = std::make_shared<PR::Graph>();
    second->add_graph(graph);
    Event::add_line(*graph, *e.live->children()[1], 1002.5);
    Event::add_line(*graph, *e.live->children()[0], 2.5);
    second->set_main_cluster_id(6);
    e.live->set_track_fitting("nu0", first);
    e.live->set_track_fitting("nu1", second);
    finder("two", networks())->visit(*e.ensemble);
    CHECK(column<int>(e, "neutrino") == Ints{1, 1});
    CHECK(column<int>(e, "found") == Ints{1, 1});
    CHECK(std::abs(column<double>(e, "y")[0] - 2.5) < 0.1);
    CHECK(std::abs(column<double>(e, "y")[1] - 1002.5) < 0.1);

    finder("one", networks())->visit(*other.ensemble);    // and the first one's place is that of an event with it alone
    for (const std::string k : {"x", "y", "z", "score"}) CHECK(column<double>(e, k)[0] == column<double>(other, k)[0]);
}

TEST_CASE("clustering vertex finder: a second neutrino in the candidate's flash")
{
    auto c = networks();
    c["ask"] = "bundle";
    c["min_charge"] = 1000;
    // the second group: its flash, its charge, and whether it has a cosmic tag
    const auto second = [&](int flash, double charge, const std::string& tag) {
        Event e;
        auto clusters = e.live->children();
        for (auto* x : clusters) x->set_scalar<int>("matched_flash_gid", 3);
        clusters[1]->set_scalar<int>("matched_flash_gid", flash);
        if (!tag.empty()) clusters[1]->set_flag(tag);
        e.live->local_pcs()["ia_pieces"] = Dataset({{"group", Array(Ints{0, 2, 2})}, {"q", Array(std::vector<double>{500, charge / 2, charge / 2})}});
        finder("bundle", c)->visit(*e.ensemble);
        CHECK(column<int>(e, "neutrino")[0] == 1);    // the candidate's, however small
        CHECK(column<int>(e, "found")[0] == 1);
        CHECK(column<int>(e, "found")[1] == column<int>(e, "neutrino")[1]);
        // the marks: two tracks along z, 1 m apart
        const bool asked = column<int>(e, "neutrino")[1];
        CHECK(column<int>(e, "further") == Ints{0, asked ? 1 : -1});
        CHECK(column<double>(e, "charge") == std::vector<double>{500, charge});
        CHECK(column<double>(e, "gap")[0] == -1);
        CHECK(column<double>(e, "miss")[0] == -1);
        CHECK(column<double>(e, "gap")[1] == doctest::Approx(asked ? 1000 : -1));
        CHECK(std::abs(column<double>(e, "miss")[1] - (asked ? 1000 : -1)) < 1);    // the start is a cell's place
        return column<int>(e, "neutrino")[1];
    };
    CHECK(second(3, 5000, "") == 1);
    CHECK(second(3, 1000, "") == 1);
    CHECK(second(3, 999, "") == 0);             // a small fragment
    CHECK(second(4, 5000, "") == 0);            // another flash
    CHECK(second(-1, 5000, "") == 0);           // no flash
    CHECK(second(3, 5000, Flags::TGM) == 0);    // cosmic
    CHECK(second(3, 5000, Flags::STM) == 0);

    Event e;    // no table with the charges
    CHECK_THROWS_AS(finder("bundle2", c)->visit(*e.ensemble), ValueError);

    Event plain;    // without the rule the table has no marks
    finder("plain", networks())->visit(*plain.ensemble);
    for (const std::string k : {"further", "charge", "gap", "miss"}) CHECK(!plain.live->get_pc("ia_starts").has(k));
}

TEST_CASE("clustering vertex finder: the marks with two candidates, and with a candidate that has no start")
{
    auto c = networks();
    c["ask"] = "bundle";
    c["min_charge"] = 1000;
    const auto one_flash = [](Event& e, int second) {
        auto clusters = e.live->children();
        clusters[0]->set_scalar<int>("matched_flash_gid", 3);
        clusters[1]->set_scalar<int>("matched_flash_gid", second);
        e.live->local_pcs()["ia_pieces"] = Dataset({{"group", Array(Ints{0, 2})}, {"q", Array(std::vector<double>{5000, 6000})}});
    };
    const auto lines = [](Event& e, int main, const std::vector<int>& which) {
        auto fit = std::make_shared<TrackFitting>();
        auto graph = std::make_shared<PR::Graph>();
        fit->add_graph(graph);
        for (int i : which) Event::add_line(*graph, *e.live->children()[i], i ? 1002.5 : 2.5);
        fit->set_main_cluster_id(main);
        return fit;
    };
    for (const int flash : {4, 3}) {    // two candidates in two flashes, and even in one: both are first ones
        Event e;
        one_flash(e, flash);
        e.live->set_track_fitting("nu0", lines(e, 5, {0, 1}));
        e.live->set_track_fitting("nu1", lines(e, 6, {1, 0}));
        finder("marks", c)->visit(*e.ensemble);
        CHECK(column<int>(e, "further") == Ints{0, 0});
        CHECK(column<double>(e, "charge") == std::vector<double>{5000, 6000});
        CHECK(column<double>(e, "gap") == std::vector<double>{-1, -1});
        CHECK(column<double>(e, "miss") == std::vector<double>{-1, -1});
    }
    Event e(false);    // the candidate's own cluster has no line in the fit
    one_flash(e, 3);
    e.live->set_track_fitting("nu0", lines(e, 5, {1}));
    finder("marks", c)->visit(*e.ensemble);
    CHECK(column<int>(e, "neutrino") == Ints{1, 1});
    CHECK(column<int>(e, "found") == Ints{0, 1});
    CHECK(column<int>(e, "further") == Ints{0, 1});
    CHECK(column<double>(e, "gap")[1] == doctest::Approx(1000));
    CHECK(column<double>(e, "miss") == std::vector<double>{-1, -1});
}

TEST_CASE("clustering vertex finder: the flashes of two detector halves are one flash if they come together")
{
    // the candidate's track (flash 9, half 0), and two more groups with other flashes; flash table as QLMatching leaves it
    struct Light {
        int gid, half;
        double us;
    };
    const auto light = [](Event& e, const std::vector<Light>& flashes) {
        std::vector<int> gid, apa, ch;
        std::vector<double> time, pe;
        for (const auto& f : flashes) {
            for (int c : {1, 0}) {    // a row per flash and light channel
                gid.push_back(f.gid);
                apa.push_back(f.half);
                ch.push_back(c);
                time.push_back(f.us * units::us);
                pe.push_back(50);
            }
        }
        e.live->local_pcs()["opflash"] = Dataset({{"gid", Array(gid)}, {"apa", Array(apa)}, {"ch", Array(ch)}, {"time", Array(time)}, {"pe", Array(pe)}});
    };
    const auto flash_of = [](Event& e, const std::vector<int>& flash) {
        auto clusters = e.live->children();
        for (size_t i = 0; i < flash.size(); ++i) clusters[i]->set_scalar<int>("matched_flash_gid", flash[i]);
        e.live->local_pcs()["ia_pieces"] = Dataset({{"group", Array(Ints{0, 2, 3})}, {"q", Array(std::vector<double>{5000, 6000, 7000})}});
    };
    auto c = networks();
    c["ask"] = "bundle";
    c["min_charge"] = 1000;
    const auto further = [&](const std::vector<int>& flash, const std::vector<Light>& flashes) {
        Event e;
        flash_of(e, flash);
        if (!flashes.empty()) light(e, flashes);
        finder("halves", c)->visit(*e.ensemble);
        CHECK(column<int>(e, "further")[0] == 0);
        CHECK((column<double>(e, "gap")[1] >= 0) == (column<int>(e, "further")[1] == 1));
        return column<int>(e, "further")[1];
    };
    CHECK(further({9, 1000009}, {{9, 0, 1.000}, {1000009, 1, 1.040}}) == 1);     // the other half, 40 ns
    CHECK(further({9, 1000009}, {{9, 0, 1.000}, {1000009, 1, 1.060}}) == -1);    // too late
    CHECK(further({9, 10}, {{9, 0, 1.000}, {10, 0, 1.001}}) == -1);              // the same half: two flashes
    CHECK(further({9, 10}, {{9, 0, 1.000}, {10, 0, 1.060}, {1000009, 1, 1.030}}) == 1);    // joined by one of the other half
    CHECK(further({9, 9}, {{9, 0, 1.000}, {1000009, 1, 1.040}}) == 1);           // the same number, as before
    CHECK(further({9, 1000009}, {}) == -1);                                      // no flash table: the number decides
    CHECK(further({0, 0}, {}) == 1);                                             // an event without light: one number for all
    CHECK(further({9, 1000009}, {{9, 0, 1.000}}) == -1);                         // a flash that the table does not hold
    c["flash_pair_dt"] = 0;
    CHECK(further({9, 1000009}, {{9, 0, 1.000}, {1000009, 1, 1.040}}) == -1);    // by number, as it was
    CHECK(further({9, 9}, {{9, 0, 1.000}, {1000009, 1, 1.040}}) == 1);
    c["flash_pair_dt"] = 100 * units::ns;    // in the toolkit's unit
    CHECK(further({9, 1000009}, {{9, 0, 1.000}, {1000009, 1, 1.060}}) == 1);
    c.removeMember("flash_pair_dt");

    // two candidates, one per half, and a further group in each half and in a third flash of the group
    for (const int flash : {9, 1000009, 1000010}) {
        Event e(false);
        auto& more = add_track(*e.live, 8, 1402.5, 3);    // 1.4 m from the first candidate, .4 m from the second
        flash_of(e, {9, 1000009});
        more.set_scalar<int>("matched_flash_gid", flash);
        light(e, {{9, 0, 1.000}, {1000009, 1, 1.010}, {1000010, 1, 1.020}});
        for (int i : {0, 1}) {
            auto fit = std::make_shared<TrackFitting>();
            auto graph = std::make_shared<PR::Graph>();
            fit->add_graph(graph);
            Event::add_line(*graph, *e.live->children()[0], 2.5);
            Event::add_line(*graph, *e.live->children()[1], 1002.5);
            Event::add_line(*graph, more, 1402.5);
            fit->set_main_cluster_id(5 + i);
            e.live->set_track_fitting("nu" + std::to_string(i), fit);
        }
        finder("two halves", c)->visit(*e.ensemble);
        CHECK(column<int>(e, "group") == Ints{0, 2, 3});
        CHECK(column<int>(e, "further") == Ints{0, 0, 1});    // asked once
        CHECK(column<double>(e, "gap")[2] == doctest::Approx(flash == 1000009 ? 400 : 1400));    // to the candidate of its own flash, else to the first
    }
}

TEST_CASE("clustering vertex finder: nobody is asked")
{
    upstream::calls = 0;
    Configuration none;
    none["ask"] = "none";    // needs neither networks nor a detector
    Event e;
    finder("none", none)->visit(*e.ensemble);
    CHECK(column<int>(e, "group") == Ints{0, 2});
    CHECK(column<int>(e, "neutrino") == Ints{0, 0});
    CHECK(column<int>(e, "found") == Ints{0, 0});

    Event without(false);    // no fit, so no candidate
    finder("nofit", networks())->visit(*without.ensemble);
    CHECK(column<int>(without, "neutrino") == Ints{0, 0});
    Event untold;    // a fit that does not say for whom
    untold.live->get_track_fitting()->set_main_cluster_id(-1);
    finder("untold", networks())->visit(*untold.ensemble);
    CHECK(column<int>(untold, "neutrino") == Ints{0, 0});
    CHECK(upstream::calls == 0);
}

TEST_CASE("clustering vertex finder: a list of groups")
{
    auto c = networks();
    c["ask"].append(2);
    Event e;
    finder("list", c)->visit(*e.ensemble);
    CHECK(column<int>(e, "neutrino") == Ints{0, 1});
    CHECK(column<int>(e, "found") == Ints{0, 1});
    CHECK(std::abs(column<double>(e, "y")[1] - 1002.5) < 0.1);
    upstream::calls = 0;
    Event without(false);
    finder("list2", c)->visit(*without.ensemble);
    CHECK(column<int>(without, "neutrino") == Ints{0, 1});    // asked, but without a fit there is no start
    CHECK(column<int>(without, "found") == Ints{0, 0});
    CHECK(upstream::calls == 0);
}

TEST_CASE("clustering vertex finder: without image points there is no table")
{
    Event e;
    for (auto* c : e.live->children()) c->local_pcs().erase("ia_points");
    finder("nopoints", networks())->visit(*e.ensemble);
    CHECK(!e.live->has_pc("ia_starts"));
}

TEST_CASE("clustering vertex finder: what it refuses")
{
    const auto refused = [](const std::string& key, const Configuration& value) {
        auto c = networks();
        c[key] = value;
        CHECK_THROWS_AS(finder("refused", c), ValueError);
    };
    refused("detector", "pdhd");
    refused("first", "");
    refused("second", "");
    refused("ask", "fitted");
    refused("ask", "bundle");    // without min_charge
    refused("digits", 18);
    refused("coords", Configuration(Json::arrayValue));
}
