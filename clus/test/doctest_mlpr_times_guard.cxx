// ClusteringMlpr with a cluster_times file (pr_ml doc 92, O881): the file is for simulated trees whose clusters carry no time.  Where a
// cluster has a time of its own, its positions are corrected already and the file would move them a second time; such an event is refused.
#include "WireCellClus/Facade.h"
#include "WireCellClus/IEnsembleVisitor.h"
#include "WireCellIface/IConfigurable.h"
#include "WireCellIface/IDetectorVolumes.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/Persist.h"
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

namespace timesguard {
    // one face that drifts along +x at 1.6 mm/us
    class Volumes : public IDetectorVolumes {
      public:
        virtual WirePlaneId contained_by(const Point&) const { return WirePlaneId(kAllLayers, 0, 0); }
        virtual int face_dirx(WirePlaneId) const { return 1; }
        virtual Vector wire_direction(WirePlaneId) const { return Vector(0, 1, 0); }
        virtual Vector pitch_vector(WirePlaneId) const { return Vector(0, 0, 1); }
        virtual BoundingBox inner_bounds(WirePlaneId) const { return BoundingBox(Ray(Point(0, 0, 0), Point(1000, 1000, 1000))); }
        virtual Configuration metadata(WirePlaneId) const
        {
            Configuration c;
            c["drift_speed"] = 1.6 * units::mm / units::us;
            return c;
        }
        virtual const std::map<int, IAnodeFace::pointer>& wpident_faces() const { return m_faces; }

      private:
        std::map<int, IAnodeFace::pointer> m_faces{{WirePlaneId(kAllLayers, 0, 0).ident(), nullptr}};
    };
}  // namespace timesguard
WIRECELL_FACTORY(TimesGuardVolumes, timesguard::Volumes, WireCell::IDetectorVolumes)

namespace {
    // one blob of three points outside the graph (no graph_pc), with the columns that the step reads
    void add_points(Cluster& cluster, double x0)
    {
        Blob& b = cluster.make_child();
        std::vector<fa_int_t> zero{0};
        b.value().local_pcs()["scalar"] = Dataset({
            {"charge", Array(std::vector<fa_float_t>{3000})}, {"center_x", Array(std::vector<fa_float_t>{0})},
            {"center_y", Array(std::vector<fa_float_t>{0})}, {"center_z", Array(std::vector<fa_float_t>{0})},
            {"wpid", Array(std::vector<fa_int_t>{WirePlaneId(kAllLayers, 0, 0).ident()})}, {"npoints", Array(std::vector<fa_int_t>{3})},
            {"slice_index_min", Array(zero)}, {"slice_index_max", Array(zero)}, {"u_wire_index_min", Array(zero)},
            {"u_wire_index_max", Array(zero)}, {"v_wire_index_min", Array(zero)}, {"v_wire_index_max", Array(zero)},
            {"w_wire_index_min", Array(zero)}, {"w_wire_index_max", Array(zero)}, {"max_wire_interval", Array(zero)},
            {"min_wire_interval", Array(zero)}, {"max_wire_type", Array(zero)}, {"min_wire_type", Array(zero)},
        });
        const std::vector<double> x{x0, x0 + 3, x0 + 6}, y{10, 13, 16}, z{20, 23, 26}, q(3, 1000.0), e(3, 50.0);
        Dataset ds({{"x", Array(x)}, {"y", Array(y)}, {"z", Array(z)}, {"x_t0cor", Array(x)}});
        for (const std::string p : {"u", "v", "w"}) {
            ds.add(p + "charge_val", Array(q));
            ds.add(p + "charge_unc", Array(e));
        }
        b.value().local_pcs()["3d"] = ds;
    }

    // two clusters, idents 1 and 2, with their own times
    struct Clusters {
        Points::node_t root;
        Ensemble* ens{nullptr};
        Clusters(double t1, double t2)
        {
            ens = root.value.facade<Ensemble>();
            Grouping& g = ens->make_grouping("live");
            int ident = 1;
            for (double t : {t1, t2}) {
                Cluster& c = g.make_child();
                c.set_ident(ident);
                c.set_cluster_id(ident);
                if (t != 0) c.set_cluster_t0(t);
                add_points(c, 100.0 * ident++);
            }
        }
    };

    // the step, inputs only (no network), with these times (us) in a file; no names = no file
    IEnsembleVisitor::pointer make_step(const std::string& name, const std::vector<std::pair<std::string, double>>& times = {})
    {
        PluginManager::instance().add("WireCellClus");
        make_TimesGuardVolumes_factory();
        Factory::lookup<IDetectorVolumes>("TimesGuardVolumes");
        auto icfg = Factory::lookup<IConfigurable>("ClusteringMlpr", "timesguard_" + name);
        auto cfg = icfg->default_configuration();
        cfg["detector_volumes"] = "TimesGuardVolumes";
        cfg["detector"] = "sbnd";
        cfg["corrected_x"] = "x_t0cor";
        cfg["unit"] = 1000.0;
        cfg["lifetime"] = 10.0 * units::ms;
        cfg["drift_volumes"][0]["dirx"] = 1;
        cfg["drift_volumes"][0]["x_response"] = 0.0;
        cfg["drift_volumes"][0]["x_anode"] = -10.0;
        cfg["drift_volumes"][0]["x_cathode"] = 2000.0;
        if (!times.empty()) {
            Configuration jt;
            for (const auto& [id, t] : times) jt[id] = t;
            const std::string file = "doctest-mlpr-times-guard-" + name + ".json";
            Persist::dump(file, jt);
            cfg["cluster_times"] = file;
        }
        icfg->configure(cfg);
        return Factory::find_tn<IEnsembleVisitor>("ClusteringMlpr:timesguard_" + name);
    }

    // the message of the refusal; empty when the event goes through
    std::string refusal(const IEnsembleVisitor::pointer& step, Clusters& tree)
    {
        try {
            step->visit(*tree.ens);
        }
        catch (const std::exception& e) {
            return e.what();
        }
        return "";
    }
    bool has(const std::string& text, const std::string& part) { return text.find(part) != std::string::npos; }
}  // namespace

TEST_CASE("mlpr times guard: a times file on a tree without times is used")
{
    Clusters tree(0, 0);
    CHECK(refusal(make_step("plain", {{"1", 5.0}, {"2", -7.0}}), tree) == "");
}

TEST_CASE("mlpr times guard: a tree with times and no file goes through")
{
    Clusters tree(5 * units::us, -7 * units::us);
    CHECK(refusal(make_step("nofile"), tree) == "");
}

TEST_CASE("mlpr times guard: a times file on a tree that carries times is refused, with the cluster and both times")
{
    Clusters tree(0, 1234.5 * units::us);    // one cluster is enough
    const auto text = refusal(make_step("both", {{"1", 5.0}, {"2", -7.25}}), tree);
    CAPTURE(text);
    CHECK(has(text, "cluster_times"));
    CHECK(has(text, "cluster 2"));
    CHECK(has(text, "1234.5"));
    CHECK(has(text, "-7.25"));
    CHECK(has(text, "refused"));
}

TEST_CASE("mlpr times guard: also when the file holds only zeros or the same times")
{
    Clusters tree(5 * units::us, 0);
    CHECK(has(refusal(make_step("zeros", {{"1", 0.0}, {"2", 0.0}}), tree), "refused"));
    CHECK(has(refusal(make_step("same", {{"1", 5.0}, {"2", 0.0}}), tree), "refused"));
}
