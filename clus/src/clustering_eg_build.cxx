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
// With core_cells above 0 the file also gets "bodies" and "trunks" (EgBody.h; pr_ml doc 109, Xin's O825 to O829): every shower's trunk, and its
// dense core with a charge taken from the image.  Everything else in the file stays as it is.
//
// A NEW component: absent from every existing pipeline => no output changes unless a config names it.  Deterministic: tree order.

#include "WireCellClus/ClusteringFuncs.h"
#include "WireCellClus/EgBody.h"
#include "WireCellClus/EgBuild.h"
#include "WireCellClus/Facade_Cluster.h"
#include "WireCellClus/Facade_Grouping.h"
#include "WireCellClus/IEnsembleVisitor.h"

#include "WireCellAux/Logger.h"
#include "WireCellIface/IConfigurable.h"
#include "WireCellIface/WirePlaneId.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/Units.h"

#include <array>
#include <chrono>
#include <fstream>
#include <map>
#include <string>
#include <tuple>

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
        cfg["core_cells"] = m_core.cells;
        cfg["core_part"] = m_core.part;
        cfg["core_least"] = m_core.least;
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
    // core_cells  > 0: write "bodies" and "trunks"; a point belongs to a shower's core if so many cells of a 5 mm grid hold a point within 30 mm of
    //            it.  A number per detector, 1.5 times that of its straight tracks.  Default 0 = off, the file is then as without the option
    // core_part, core_least  the points that a shower part and a body need; default 1000 and 200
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
        m_core.cells = get(cfg, "core_cells", m_core.cells);
        m_core.part = get(cfg, "core_part", m_core.part);
        m_core.least = get(cfg, "core_least", m_core.least);
        if (m_core.cells < 0 || m_core.part < 1 || m_core.least < 1) raise<ValueError>("ClusteringEgBuild: core_cells below 0, or core_part or core_least below 1");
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
        Image image;
        size_t nc = 0;
        const auto& clusters = vec.at(0)->children();
        for (size_t c = 0; c < clusters.size(); ++c) nc += add(ev, image, *clusters[c], c);

        const auto t0 = std::chrono::steady_clock::now();
        Eg::Made made;
        auto g = Eg::build(ev, m_steady, made);
        if (m_hold_ends) Eg::mark_hold(g);
        const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::ofstream out(m_output);
        if (m_core.cells > 0) {
            const auto t1 = std::chrono::steady_clock::now();
            auto s = Eg::showers(made, m_steady, g, m_core);
            for (auto& b : s.bodies) {
                measure(b, s, ev, image, *vec.at(0));
                for (int& i : b.points) i = image.row[i];
                b.cluster = clusters[b.cluster]->ident();
            }
            for (auto& t : s.trunks) t.cluster = clusters[t.cluster]->ident();
            out << Eg::to_json(g, s) << "\n";
            size_t lines = 0;
            for (const auto& b : s.bodies) lines += b.segments.size();
            log->debug("{} trunks, {} bodies with {} segments in them; {:.2f} s", s.trunks.size(), s.bodies.size(), lines,
                       std::chrono::duration<double>(std::chrono::steady_clock::now() - t1).count());
        }
        else out << Eg::to_json(g) << "\n";
        out.close();
        if (!out) raise<IOError>("ClusteringEgBuild: cannot write %s", m_output);

        size_t tracks = 0, marks = 0;
        for (const auto& s : g.segments) tracks += s.track;
        for (const auto& v : g.vertices) marks += !v.fit.empty();
        log->debug("{} clusters, {} points, {} edges -> {} vertices ({} to be fitted), {} segments ({} tracks), {} clumps; {:.2f} s; {}", nc,
                   ev.X.size(), ev.a.size(), g.vertices.size(), marks, g.segments.size(), tracks, g.clumps.size(), sec, m_output);
    }

  private:
    // the blobs of the image behind the points; filled only for bodies
    struct Tile {
        int apa{0}, face{0};
        int points{0};                      // of the event
        std::array<int, 2> slice{{0, 0}};   // from, to (not included), as the blobs' ranges
        std::array<std::array<int, 2>, 3> wire{};
    };
    struct Image {
        std::vector<int> tile;   // of every point
        std::vector<int> row;    // of every point in its cluster's cloud
        std::vector<Tile> tiles;
    };

    // The body's charge: the cells (time slice, wire) of the tiles with at least half of their points in it, each cell once, per plane, as the
    // image holds them (Grouping::get_overlap_good_ch_charge).  A cell also holds the charge of whatever else crosses that wire at that time.
    // The body's own is the collection plane's; another plane's if the collection plane is without charge at more than half of the tiles.
    // For the shape a cell is shared by the tiles that hold it, and a tile stands at the mean of its points in the body
    void measure(Eg::Body& b, const Eg::Showers& s, const Eg::Event& ev, const Image& image, const Grouping& grouping) const
    {
        std::map<int, std::pair<int, Eg::Vec3>> in;   // tile -> its points in the body, their sum
        for (int i : b.points) {
            auto& [n, x] = in[image.tile[i]];
            ++n;
            x = x + ev.X[i];
        }
        std::vector<int> tiles;
        std::vector<Eg::Vec3> at;
        std::map<std::pair<int, int>, std::array<std::array<int, 2>, 4>> box;   // apa, face -> ranges of wires and slices
        for (const auto& [t, v] : in) {
            const auto& T = image.tiles[t];
            if (2 * v.first < T.points) continue;
            tiles.push_back(t);
            at.push_back(v.second / v.first);
            const auto [it, fresh] = box.emplace(std::make_pair(T.apa, T.face), std::array<std::array<int, 2>, 4>{T.wire[0], T.wire[1], T.wire[2], T.slice});
            for (int k = 0; k < 4 && !fresh; ++k) {
                const auto& r = k < 3 ? T.wire[k] : T.slice;
                it->second[k] = {std::min(it->second[k][0], r[0]), std::max(it->second[k][1], r[1])};
            }
        }
        std::array<std::vector<double>, 3> q;
        std::array<size_t, 3> hit{{0, 0, 0}};
        for (int p = 0; p < 3; ++p) {
            std::map<std::tuple<int, int, int, int>, std::pair<double, std::vector<size_t>>> cells;   // apa, face, slice, wire -> charge, its tiles
            q[p].assign(tiles.size(), 0.0);
            for (const auto& [af, r] : box) {
                const auto seen = grouping.get_overlap_good_ch_charge(r[3][0], r[3][1], r[p][0], r[p][1], af.first, af.second, p);
                for (size_t k = 0; k < tiles.size(); ++k) {
                    const auto& T = image.tiles[tiles[k]];
                    if (std::make_pair(T.apa, T.face) != af) continue;
                    bool any = false;
                    for (auto it = seen.lower_bound({T.slice[0], T.wire[p][0]}); it != seen.end() && it->first.first < T.slice[1]; ++it) {
                        const int w = it->first.second;
                        if (w < T.wire[p][0] || w >= T.wire[p][1] || !(it->second.first > 0)) continue;
                        auto& c = cells[{af.first, af.second, it->first.first, w}];
                        c.first = it->second.first;
                        c.second.push_back(k);
                        any = true;
                    }
                    hit[p] += any;
                }
            }
            for (const auto& [c, v] : cells) {
                b.charge[p] += v.first;
                for (size_t k : v.second) q[p][k] += v.first / v.second.size();
            }
        }
        b.plane = 2;
        if (2 * hit[2] < tiles.size()) {
            for (int p : {0, 1}) {
                if (hit[p] > hit[b.plane]) b.plane = p;
            }
        }
        if (!(b.charge[b.plane] > 0)) {
            b.plane = -1;
            return;
        }
        b.shape = Eg::shape(at, q[b.plane], b.trunk < 0 ? nullptr : &s.trunks[b.trunk].start);
    }

    // one cluster's points and edges behind those that are there; false if it has no graph
    bool add(Eg::Event& ev, Image& image, const Cluster& cluster, size_t c) const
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
        if (m_core.cells > 0) {
            const auto ib = lpcs.find("graph_blobs");
            if (ib == lpcs.end()) raise<ValueError>("ClusteringEgBuild: cluster %d has no graph_blobs", c);
            const auto& bl = ib->second;
            const int first = static_cast<int>(image.tiles.size());
            const auto id = column<int>(bl, "wpid", "graph_blobs", c), s0 = column<int>(bl, "slice_index_min", "graph_blobs", c), s1 = column<int>(bl, "slice_index_max", "graph_blobs", c);
            image.tiles.resize(first + id.size());
            for (size_t k = 0; k < id.size(); ++k) {
                const WirePlaneId w(id[k]);
                image.tiles[first + k].apa = w.apa();
                image.tiles[first + k].face = w.face();
                image.tiles[first + k].slice = {s0[k], s1[k]};
            }
            for (int p = 0; p < 3; ++p) {
                const std::string name(1, "uvw"[p]);
                const auto lo = column<int>(bl, name + "_wire_index_min", "graph_blobs", c), hi = column<int>(bl, name + "_wire_index_max", "graph_blobs", c);
                for (size_t k = 0; k < id.size(); ++k) image.tiles[first + k].wire[p] = {lo[k], hi[k]};
            }
            for (int k : column<int>(pc, "blob", "graph_pc", c)) {
                if (k < 0 || size_t(k) >= id.size()) raise<ValueError>("ClusteringEgBuild: cluster %d: a point names blob %d of %d", c, k, id.size());
                image.tile.push_back(first + k);
                ++image.tiles[first + k].points;
            }
            for (size_t i = 0; i < n; ++i) image.row.push_back(static_cast<int>(i));
        }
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
    Eg::CoreRule m_core;
};
