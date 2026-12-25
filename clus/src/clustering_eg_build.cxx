// ClusteringEgBuild -- the external graph from the network's pieces and key points (pr_ml doc 117, port stages D and E).
//
// Input, per cluster of the grouping: the clouds "graph_pc" and "graph_edges" that CreateSteinerGraph writes with graph_export, and the
// cloud "mlpr" of ClusteringMlpr (rows as in graph_pc: piece, cls, kp_score, kp_dist, q).  Clusters without graph_pc take no part.
// All clusters go into the builder (EgBuild.h) together: its joins cross clusters.
//
// Positions: graph_pc x, y, z, the corrected ones, the same that the fit uses.  No formula of our own (Xin's O711).
//
// Output: the graph file that TaggerCheckNeutrino reads as pr_external_graph (ExternalGraph.h, version 1, mm).  Run this visitor before it,
// in the same pipeline.  An event without a point in the graph gives a file without vertices.
//
// A NEW component: absent from every existing pipeline => no output changes unless a config names it.  Deterministic: tree order.

#include "WireCellClus/ClusteringFuncs.h"
#include "WireCellClus/EgBuild.h"
#include "WireCellClus/Facade_Cluster.h"
#include "WireCellClus/Facade_Grouping.h"
#include "WireCellClus/IEnsembleVisitor.h"

#include "WireCellAux/Logger.h"
#include "WireCellIface/IConfigurable.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/Units.h"

#include <array>
#include <chrono>
#include <fstream>
#include <string>

class ClusteringEgBuild;
WIRECELL_FACTORY(ClusteringEgBuild, ClusteringEgBuild, WireCell::INamed, WireCell::IConfigurable, WireCell::Clus::IEnsembleVisitor)

using namespace WireCell;
using namespace WireCell::Clus;
using namespace WireCell::Clus::Facade;

namespace {
    template <class T>
    std::vector<T> column(const PointCloud::Dataset& ds, const std::string& name, const std::string& cloud, size_t cluster)
    {
        const auto arr = ds.get(name);
        if (!arr) raise<ValueError>("ClusteringEgBuild: cluster %d: cloud \"%s\" has no column \"%s\"", cluster, cloud, name);
        if (!arr->is_type<T>()) raise<ValueError>("ClusteringEgBuild: cluster %d: column \"%s\" of \"%s\" has another type", cluster, name, cloud);
        const auto v = arr->elements<T>();
        return std::vector<T>(v.begin(), v.end());
    }
}  // namespace

class ClusteringEgBuild : public Aux::Logger, public IConfigurable, public Clus::IEnsembleVisitor {
  public:
    ClusteringEgBuild()
      : Aux::Logger("ClusteringEgBuild", "clus")
    {
    }
    virtual ~ClusteringEgBuild() {}

    virtual Configuration default_configuration() const
    {
        Configuration cfg;
        cfg["grouping"] = m_grouping;
        cfg["cloud"] = m_cloud;
        cfg["output"] = m_output;
        cfg["hold_ends"] = m_hold_ends;
        cfg["tie"] = m_steady.tie * units::mm;
        cfg["spread_places"] = m_steady.places;
        cfg["body_any"] = m_steady.body_any;
        cfg["body_follow"] = m_steady.body_follow;
        return cfg;
    }

    // grouping   name of the grouping
    // cloud      name of ClusteringMlpr's cloud
    // output     the graph file (.json); needed
    // hold_ends  mark the free track ends "hold", for TaggerCheckNeutrino's pr_external_vertex_hold and pr_external_path; default false
    // tie        length; lengths this near count as equal, and the points are put in an order of their own first (Eg::Steady); default 0, off
    // spread_places  a key point is placed only along the directions in which its points spread (Eg::Steady); default false
    // body_any  > 0: a shower part of at least so many points gets side branches also when no start was found at it; default 0 = off
    // body_follow  > 0: in a shower part of at least so many points the side branches keep nearer to the network's track line; default 0 = off
    virtual void configure(const Configuration& cfg)
    {
        m_grouping = get(cfg, "grouping", m_grouping);
        m_cloud = get(cfg, "cloud", m_cloud);
        m_output = get(cfg, "output", m_output);
        m_hold_ends = get(cfg, "hold_ends", m_hold_ends);
        m_steady.tie = get(cfg, "tie", m_steady.tie * units::mm) / units::mm;
        m_steady.places = get(cfg, "spread_places", m_steady.places);
        m_steady.body_any = get(cfg, "body_any", m_steady.body_any);
        m_steady.body_follow = get(cfg, "body_follow", m_steady.body_follow);
        if (m_steady.body_follow < 0) raise<ValueError>("ClusteringEgBuild: body_follow below 0");
        if (m_steady.body_any < 0) raise<ValueError>("ClusteringEgBuild: body_any below 0");
        if (!(m_steady.tie >= 0)) raise<ValueError>("ClusteringEgBuild: tie below 0");
        if (m_output.empty()) raise<ValueError>("ClusteringEgBuild: no output file");
    }

    virtual void visit(Ensemble& ensemble) const
    {
        auto vec = ensemble.with_name(m_grouping);
        if (vec.empty()) {
            log->warn("no '{}' grouping, skipping", m_grouping);
            return;
        }
        Eg::Event ev;
        size_t nc = 0;
        const auto& clusters = vec.at(0)->children();
        for (size_t c = 0; c < clusters.size(); ++c) nc += add(ev, *clusters[c], c);

        const auto t0 = std::chrono::steady_clock::now();
        auto g = Eg::build(ev, m_steady);
        if (m_hold_ends) Eg::mark_hold(g);
        const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::ofstream out(m_output);
        out << Eg::to_json(g) << "\n";
        out.close();
        if (!out) raise<IOError>("ClusteringEgBuild: cannot write %s", m_output);

        size_t tracks = 0, marks = 0;
        for (const auto& s : g.segments) tracks += s.track;
        for (const auto& v : g.vertices) marks += !v.fit.empty();
        log->debug("{} clusters, {} points, {} edges -> {} vertices ({} to be fitted), {} segments ({} tracks), {} clumps; {:.2f} s; {}", nc,
                   ev.X.size(), ev.a.size(), g.vertices.size(), marks, g.segments.size(), tracks, g.clumps.size(), sec, m_output);
    }

  private:
    // one cluster's points and edges behind those that are there; false if it has no graph
    bool add(Eg::Event& ev, const Cluster& cluster, size_t c) const
    {
        const auto& lpcs = cluster.local_pcs();
        const auto ig = lpcs.find("graph_pc"), im = lpcs.find(m_cloud), ie = lpcs.find("graph_edges");
        if (ig == lpcs.end()) return false;
        if (im == lpcs.end()) raise<ValueError>("ClusteringEgBuild: cluster %d has graph_pc but no \"%s\"; ClusteringMlpr must run before", c, m_cloud);
        const auto &pc = ig->second, &ml = im->second;
        const size_t n = pc.size_major(), at = ev.X.size();
        if (ml.size_major() != n) raise<ValueError>("ClusteringEgBuild: cluster %d: %d points, but %d rows of the network", c, n, ml.size_major());
        const auto x = column<double>(pc, "x", "graph_pc", c), y = column<double>(pc, "y", "graph_pc", c), z = column<double>(pc, "z", "graph_pc", c);
        for (size_t i = 0; i < n; ++i) ev.X.push_back({x[i] / units::mm, y[i] / units::mm, z[i] / units::mm});
        auto append = [](auto& to, const auto& from) { to.insert(to.end(), from.begin(), from.end()); };
        append(ev.wpid, column<int>(pc, "wpid", "graph_pc", c));
        const std::array<std::string, 3> wires{"uwire_index", "vwire_index", "wwire_index"};
        for (int k = 0; k < 3; ++k) append(ev.wire[k], column<int>(pc, wires[k], "graph_pc", c));
        append(ev.cls, column<int>(ml, "cls", m_cloud, c));
        append(ev.piece, column<int>(ml, "piece", m_cloud, c));
        append(ev.score, column<double>(ml, "kp_score", m_cloud, c));    // values of float16: nothing is lost in float
        append(ev.away, column<double>(ml, "kp_dist", m_cloud, c));
        append(ev.q, column<double>(ml, "q", m_cloud, c));
        ev.in.resize(at + n, 1);
        ev.cluster.resize(at + n, static_cast<int>(c));
        if (ie == lpcs.end()) return true;    // a cluster of single points
        const auto a = column<int>(ie->second, "src", "graph_edges", c), b = column<int>(ie->second, "dst", "graph_edges", c);
        for (size_t k = 0; k < a.size(); ++k) {
            if (a[k] < 0 || b[k] < 0 || size_t(a[k]) >= n || size_t(b[k]) >= n) raise<ValueError>("ClusteringEgBuild: cluster %d, edge %d names no point", c, k);
            ev.a.push_back(static_cast<int>(at) + a[k]);
            ev.b.push_back(static_cast<int>(at) + b[k]);
        }
        return true;
    }

    std::string m_grouping{"live"};
    std::string m_cloud{"mlpr"};
    std::string m_output;
    bool m_hold_ends{false};
    Eg::Steady m_steady;    // tie in mm
};
