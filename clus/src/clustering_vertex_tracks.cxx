// ClusteringVertexTracks -- the points of the neutrino vertex network's input, with the eleven numbers of the fitted tracks (pr_ml doc 121,
// O902, O997, O1010; VertexTracks.h).
//
// Runs after the track fit (TaggerCheckNeutrino) in the same pipeline and reads the finished fit; it changes nothing in the event.  For every
// "call" (the clusters of one neutrino) it puts together what the network's input is made of, as the converter of the training did from the
// files of the job (tracking-pr.root, mabc-pr.zip), and writes it to one npz file:
//   names          one name per call, one per line (bytes)
//   <i>/cloud      vertices of the fit, then the fit points of the segments (cm); rows in the order of the fit file
//   <i>/cloud_q    0.1 dQ - 1000
//   <i>/nv         number of vertices
//   <i>/space      image points of every cluster that comes within "touch" of the cloud (cm)
//   <i>/space_q    their charge: mean over the planes whose wire is not dead
//   <i>/space_c    their cluster
//   <i>/tracks     the eleven numbers, for the rows of space, then of cloud
// A call without a fitted vertex is written with nv = 0 and empty arrays.
//
// The network was trained with image points read from the display file, which holds six significant digits.  "digits" rounds them in the
// same way (up to 0.0005 cm), so that the numbers are those of the training; points and charge then equal the file's.
//
// Which clusters make a neutrino is given ("calls"): this step does not decide it.
//
// A NEW component: absent from every existing pipeline => no output changes unless a config names it.  Deterministic: candidates, clusters,
// vertices and segments in the order of the fit file, image points in tree order.

#include "WireCellClus/ClusteringFuncs.h"
#include "WireCellClus/Facade_Cluster.h"
#include "WireCellClus/Facade_Grouping.h"
#include "WireCellClus/IEnsembleVisitor.h"
#include "WireCellClus/PRGraph.h"
#include "WireCellClus/PRSegment.h"
#include "WireCellClus/PRVertex.h"
#include "WireCellClus/TrackFitting.h"
#include "WireCellClus/VertexTracks.h"

#include "WireCellAux/Logger.h"
#include "WireCellIface/IConfigurable.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/Persist.h"
#include "WireCellUtil/Units.h"
#include "WireCellUtil/cnpy.h"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <tuple>
#include <vector>

class ClusteringVertexTracks;
WIRECELL_FACTORY(ClusteringVertexTracks, ClusteringVertexTracks, WireCell::INamed, WireCell::IConfigurable,
                 WireCell::Clus::IEnsembleVisitor)

using namespace WireCell;
using namespace WireCell::Clus;
using namespace WireCell::Clus::Facade;

class ClusteringVertexTracks : public Aux::Logger, public IConfigurable, public Clus::IEnsembleVisitor {
  public:
    ClusteringVertexTracks()
      : Aux::Logger("ClusteringVertexTracks", "clus")
    {
    }
    virtual ~ClusteringVertexTracks() {}

    virtual Configuration default_configuration() const
    {
        Configuration cfg;
        cfg["grouping"] = m_grouping;
        cfg["output"] = m_output;
        cfg["calls"] = "";
        cfg["touch"] = m_touch;
        cfg["digits"] = m_digits;
        cfg["pcname"] = m_scope.pcname;
        for (const auto& c : m_scope.coords) cfg["coords"].append(c);
        return cfg;
    }

    // grouping   name of the grouping
    // output     the npz file; needed
    // calls      the neutrinos: a list of {"name": text, "clusters": [numbers]}, or the name of a json file that holds one.  Default "":
    //            one call, "all", with every fitted cluster
    // touch      length; image clusters with a point this near to the cloud belong to the call; default 1 cm
    // digits     significant digits of the image points and their charge, as in the display file; default 6; 0 = not rounded
    // pcname, coords  the image points, as in the display's layer "clustering"; default "3d" with x_t0cor, y, z
    virtual void configure(const Configuration& cfg)
    {
        m_grouping = get(cfg, "grouping", m_grouping);
        m_output = get(cfg, "output", m_output);
        m_touch = get(cfg, "touch", m_touch);
        m_digits = get(cfg, "digits", m_digits);
        m_scope.pcname = get(cfg, "pcname", m_scope.pcname);
        m_scope.coords = get(cfg, "coords", m_scope.coords);
        if (m_output.empty()) raise<ValueError>("ClusteringVertexTracks: no output file");
        if (m_digits < 0 || m_digits > 17) raise<ValueError>("ClusteringVertexTracks: digits is not between 0 and 17");
        if (m_scope.coords.size() != 3) raise<ValueError>("ClusteringVertexTracks: coords needs three names");
        m_calls.clear();
        m_all = true;
        auto calls = cfg["calls"];
        if (calls.isString() && !calls.asString().empty()) calls = Persist::load(calls.asString());
        if (calls.isNull() || calls.isString()) return;
        if (!calls.isArray()) raise<ValueError>("ClusteringVertexTracks: calls is not a list");
        m_all = false;
        for (const auto& c : calls) {
            const auto name = c["name"].asString();
            if (name.empty() || name.find('\n') != std::string::npos || !c["clusters"].isArray()) {
                raise<ValueError>("ClusteringVertexTracks: a call needs a name and a list of clusters");
            }
            Call call{name, {}};
            for (const auto& i : c["clusters"]) call.clusters.insert(i.asInt());
            m_calls.push_back(std::move(call));
        }
    }

    virtual void visit(Ensemble& ensemble) const
    {
        auto vec = ensemble.with_name(m_grouping);
        if (vec.empty()) {
            log->warn("no '{}' grouping, skipping", m_grouping);
            return;
        }
        auto& grouping = *vec.at(0);
        const auto fit = fit_rows(grouping);
        const auto image = image_points(grouping);

        auto calls = m_calls;
        if (m_all) {
            calls.push_back({"all", {}});
            for (const auto& r : fit) calls.back().clusters.insert(r.first);
        }
        std::string names;
        for (const auto& c : calls) names += c.name + "\n";
        cnpy::npz_save(m_output, "names", names.data(), {names.size()}, "w");
        for (size_t i = 0; i < calls.size(); ++i) write(std::to_string(i) + "/", calls[i], fit, image);
    }

  private:
    using Point3 = VertexTracks::Point3;
    using Point3f = VertexTracks::Point3f;
    struct Call {
        std::string name;
        std::set<int> clusters;
    };
    using FitRows = std::vector<std::pair<int, VertexTracks::FitRow>>;    // cluster, row
    struct Image {
        std::vector<Point3> points;    // cm
        std::vector<double> q;
        std::vector<int> cluster;
    };

    static Point3 in_cm(const Point& p) { return {p.x() / units::cm, p.y() / units::cm, p.z() / units::cm}; }

    static VertexTracks::FitRow row_of(const PR::Fit& f, bool vertex) { return {in_cm(f.point), f.dQ * 0.1 - 1000.0, vertex}; }

    // The rows of the fit file (T_rec_charge), in its order: see SbndPrMagnifyTrackingVisitor and PdvdPrMagnifyTrackingVisitor in root.  The
    // order matters: neighbours in a segment, and segments that follow each other.
    static FitRows fit_rows(Grouping& grouping)
    {
        std::vector<std::shared_ptr<TrackFitting>> fits;
        for (int i = 0;; ++i) {
            auto tf = grouping.get_track_fitting("nu" + std::to_string(i));
            if (!tf) break;
            fits.push_back(tf);
        }
        if (fits.empty()) fits.push_back(grouping.get_track_fitting());

        const auto key = [](const PR::Fit& f) { return std::make_tuple(f.point.x(), f.point.y(), f.point.z()); };
        FitRows out;
        for (const auto& tf : fits) {
            const auto graph = tf ? tf->get_graph() : nullptr;
            if (!graph) continue;
            struct Parts {
                std::vector<PR::VertexPtr> vertices;
                std::vector<PR::SegmentPtr> segments;
            };
            std::map<Cluster*, Parts, PR::ClusterPtrCmp> parts;
            for (auto [v, end] = boost::vertices(*graph); v != end; ++v) {
                const auto vtx = (*graph)[*v].vertex;
                if (vtx && vtx->cluster()) parts[vtx->cluster()].vertices.push_back(vtx);
            }
            for (auto [e, end] = boost::edges(*graph); e != end; ++e) {
                const auto seg = (*graph)[*e].segment;
                if (seg && seg->cluster()) parts[seg->cluster()].segments.push_back(seg);
            }
            for (auto& [cluster, p] : parts) {
                std::sort(p.vertices.begin(), p.vertices.end(), [&](const auto& a, const auto& b) {
                    const auto ka = key(a->fit()), kb = key(b->fit());
                    return ka != kb ? ka < kb : a->get_graph_index() < b->get_graph_index();
                });
                std::sort(p.segments.begin(), p.segments.end(), [&](const auto& a, const auto& b) {
                    const auto ia = a->get_graph_index(), ib = b->get_graph_index();
                    if (ia != ib) return ia < ib;
                    if (a->fits().empty() || b->fits().empty()) return a->fits().size() < b->fits().size();
                    return key(a->fits().front()) < key(b->fits().front());
                });
                const int id = cluster->get_cluster_id();
                for (const auto& v : p.vertices) out.emplace_back(id, row_of(v->fit(), true));
                for (const auto& s : p.segments) {
                    if (s->wcpts().empty()) continue;
                    for (const auto& f : s->fits()) out.emplace_back(id, row_of(f, false));
                }
            }
        }
        return out;
    }

    // As the display file's writer does: jsoncpp prints with %.<digits>g
    double rounded(double v) const
    {
        if (!m_digits) return v;
        char text[40];
        std::snprintf(text, sizeof text, "%.*g", m_digits, v);
        return std::strtod(text, nullptr);
    }

    // Mean charge over the planes whose wire is not dead (MultiAlgBlobClustering::fill_bee_points_from_cluster)
    static double charge_at(const Cluster& cluster, const Point& p)
    {
        const size_t i = cluster.get_closest_point_index(p);
        double sum = 0;
        int n = 0;
        for (int plane = 0; plane < 3; ++plane) {
            if (cluster.is_wire_dead(i, plane, 1e10)) continue;
            sum += cluster.charge_value(i, plane);
            ++n;
        }
        return n ? sum / n : 0.0;
    }

    // The points of the display's layer: clusters in tree order, those that pass the scope's filter
    Image image_points(const Grouping& grouping) const
    {
        Image out;
        for (const auto* cluster : grouping.children()) {
            if (!cluster->get_scope_filter(m_scope)) continue;
            const int id = cluster->get_cluster_id();
            for (const auto& pc : cluster->sv<double>(m_scope).pcs()) {
                const auto x = pc.get().get(m_scope.coords[0])->elements<double>();
                const auto y = pc.get().get(m_scope.coords[1])->elements<double>();
                const auto z = pc.get().get(m_scope.coords[2])->elements<double>();
                for (size_t i = 0; i < x.size(); ++i) {
                    const Point p(x[i], y[i], z[i]);
                    auto cm = in_cm(p);
                    for (double& v : cm) v = rounded(v);
                    out.points.push_back(cm);
                    out.q.push_back(rounded(charge_at(*cluster, p)));
                    out.cluster.push_back(id);
                }
            }
        }
        return out;
    }

    void write(const std::string& at, const Call& call, const FitRows& fit, const Image& image) const
    {
        std::vector<VertexTracks::FitRow> rows;
        for (const auto& [id, r] : fit) {
            if (call.clusters.count(id)) rows.push_back(r);
        }
        const auto cloud = VertexTracks::make_cloud(rows);

        // whole image clusters that touch the cloud
        std::vector<Point3f> points;
        std::vector<float> charge;
        std::vector<int> of;
        if (!cloud.points.empty()) {
            const auto near = VertexTracks::nearest(image.points, cloud.exact);
            std::set<int> touched;
            for (size_t i = 0; i < near.size(); ++i) {
                if (near[i].second <= m_touch / units::cm) touched.insert(image.cluster[i]);
            }
            for (size_t i = 0; i < near.size(); ++i) {
                if (!touched.count(image.cluster[i])) continue;
                const auto& p = image.points[i];
                points.push_back({static_cast<float>(p[0]), static_cast<float>(p[1]), static_cast<float>(p[2])});
                charge.push_back(static_cast<float>(image.q[i]));
                of.push_back(image.cluster[i]);
            }
        }
        const size_t nspace = points.size();
        points.insert(points.end(), cloud.points.begin(), cloud.points.end());
        const auto tracks = VertexTracks::columns(cloud, points);

        const std::vector<int> nv{static_cast<int>(cloud.nvertex)};
        save(at + "cloud", flat(cloud.points), {cloud.points.size(), 3});
        save(at + "cloud_q", cloud.q, {cloud.q.size()});
        save(at + "nv", nv, {1});
        points.resize(nspace);
        save(at + "space", flat(points), {nspace, 3});
        save(at + "space_q", charge, {nspace});
        save(at + "space_c", of, {nspace});
        save(at + "tracks", flat(tracks), {tracks.size(), static_cast<size_t>(VertexTracks::kColumns)});
        log->debug("call {}: {} clusters, {} vertices, {} fit points, {} image points", call.name, call.clusters.size(), cloud.nvertex,
                   cloud.points.size() - cloud.nvertex, nspace);
    }

    template <size_t N>
    static std::vector<float> flat(const std::vector<std::array<float, N>>& v)
    {
        std::vector<float> out;
        out.reserve(N * v.size());
        for (const auto& a : v) out.insert(out.end(), a.begin(), a.end());
        return out;
    }

    template <class T>
    void save(const std::string& name, const std::vector<T>& v, const std::vector<size_t>& shape) const
    {
        static const T none{};    // an empty vector may have no address, and zlib's checksum starts anew at a null pointer
        cnpy::npz_save(m_output, name, v.empty() ? &none : v.data(), shape, "a");
    }

    std::string m_grouping{"live"};
    std::string m_output;
    std::vector<Call> m_calls;
    bool m_all{true};
    double m_touch{1 * units::cm};
    int m_digits{6};
    Scope m_scope{"3d", {"x_t0cor", "y", "z"}};
};
