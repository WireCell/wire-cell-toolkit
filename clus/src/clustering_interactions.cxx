// ClusteringInteractions -- which image points belong to one interaction (pr_ml doc 123, O1139, step 17 of the port; steps 1 to 5 joined:
// InterPieces.h, InterGroups.h).
//
// Runs after ClusteringMlpr and ClusteringEgBuild, which write the graph.  It
//   1  cuts the image into pieces: lines of the graph, and clumps, each within one drift volume;
//   2  makes the numbers of pieces and of links between them;
//   3  asks the link networks (ITensorForward, TorchTensorSetService with the exported files), and averages their answers;
//   4  makes bundles of pieces whose clusters have the same time;
//   5  joins pieces to groups, one group per interaction.
// Result, lengths in mm, x in the frame of the graph and the fit:
//   on every cluster with image points a cloud (default "ia_points"), rows as in graph_pc, or without one the "3d" rows of its blobs:
//     x, y, z, piece, group
//   on the grouping a table (default "ia_pieces"), a row per piece: group, kind (0 track, 1 shower, 2 clump), volume, line (its number in the
//     graph, -1 none), q (charge, electrons)
//
// A NEW component: absent from every existing pipeline => no output changes unless a config names it.  It changes nothing in the event but for
// its two results.  Deterministic: clusters, blobs and points in tree order.

#include "WireCellClus/ClusteringFuncs.h"
#include "WireCellClus/Facade_Cluster.h"
#include "WireCellClus/Facade_Grouping.h"
#include "WireCellClus/IEnsembleVisitor.h"
#include "WireCellClus/InterGroups.h"
#include "WireCellClus/InterImage.h"
#include "WireCellClus/InterPieces.h"
#include "WireCellClus/MlprInput.h"

#include "WireCellAux/Logger.h"
#include "WireCellAux/SimpleTensor.h"
#include "WireCellAux/SimpleTensorSet.h"
#include "WireCellIface/IConfigurable.h"
#include "WireCellIface/ITensorForward.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/Units.h"
#include "WireCellUtil/cnpy.h"

#include <algorithm>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <vector>

class ClusteringInteractions;
WIRECELL_FACTORY(ClusteringInteractions, ClusteringInteractions, WireCell::INamed, WireCell::IConfigurable,
                 WireCell::Clus::IEnsembleVisitor)

using namespace WireCell;
using namespace WireCell::Clus;
using namespace WireCell::Clus::Facade;

class ClusteringInteractions : public Aux::Logger, public IConfigurable, public Clus::IEnsembleVisitor {
  public:
    ClusteringInteractions()
      : Aux::Logger("ClusteringInteractions", "clus")
    {
    }
    virtual ~ClusteringInteractions() {}

    virtual Configuration default_configuration() const
    {
        Configuration cfg;
        cfg["grouping"] = m_grouping;
        cfg["graph"] = m_graph;
        cfg["points"] = m_points;
        cfg["pieces"] = m_pieces;
        cfg["cloud"] = m_names.cloud;
        cfg["corrected_x"] = m_names.corrected_x;
        cfg["cluster_times"] = "";
        cfg["dump"] = m_dump;
        return cfg;
    }

    // grouping    name of the grouping
    // graph       the graph file that ClusteringEgBuild wrote, with trunks and bodies (its core_cells > 0); needed
    // volumes, past_cathode   the drift volumes and their anode faces (InterImage::detector); needed
    // strictness  taken off the links' logits, chosen for each detector with its networks; needed
    // links       type:name of the link networks, each an ITensorForward; their logits are averaged; needed
    // cluster_times  file {"<ident of a cluster>": time in us}, the same as ClusteringMlpr's; empty = the clusters' own times
    // points, pieces   names of the two results
    // cloud, corrected_x   ClusteringMlpr's cloud, and the "3d" column with the corrected x
    // dump        npz file with what went in and came out, for tests; empty = none
    virtual void configure(const Configuration& cfg)
    {
        m_grouping = get(cfg, "grouping", m_grouping);
        m_graph = get(cfg, "graph", m_graph);
        m_points = get(cfg, "points", m_points);
        m_pieces = get(cfg, "pieces", m_pieces);
        m_names.cloud = get(cfg, "cloud", m_names.cloud);
        m_names.corrected_x = get(cfg, "corrected_x", m_names.corrected_x);
        m_dump = get(cfg, "dump", m_dump);
        if (m_graph.empty()) raise<ValueError>("ClusteringInteractions: no graph file");
        m_detector = InterImage::detector(cfg);
        if (!cfg["strictness"].isNumeric()) raise<ValueError>("ClusteringInteractions: strictness is needed, a number for each detector");
        m_strictness = cfg["strictness"].asDouble();
        m_times = InterImage::read_times(get<std::string>(cfg, "cluster_times", ""));
        m_links.clear();
        for (const auto& tn : cfg["links"]) m_links.push_back(Factory::find_tn<ITensorForward>(tn.asString()));
        if (m_links.empty()) raise<ValueError>("ClusteringInteractions: no link network");
    }

    virtual void visit(Ensemble& ensemble) const
    {
        auto vec = ensemble.with_name(m_grouping);
        if (vec.empty()) {
            log->warn("no '{}' grouping, skipping", m_grouping);
            return;
        }
        auto& grouping = *vec.at(0);
        const auto ev = InterImage::read(grouping, m_detector, m_names);
        const size_t n = ev.cluster.size();
        if (n == 0) {
            log->debug("no image point, nothing to do");
            return;
        }
        const auto graph = InterImage::read_graph(m_graph);
        const auto p = InterPieces::make_pieces(ev.image, m_detector.geometry, graph);
        const auto v = InterPieces::make_values(p, ev.image, m_detector.geometry, graph);
        const auto l = InterGroups::nearest_links(v);
        const auto scores = ask(v, l);
        const auto label = InterImage::labels(grouping, ev, m_times);
        const auto b = InterGroups::make_bundles(p, ev.cluster, ev.image.q, label);
        std::vector<double> q;
        for (const auto& a : p.pieces) q.push_back(a.q);
        const auto group = InterGroups::make_groups(q, l.links, l.across, scores, m_strictness, b.bundle, InterGroups::drift_ranges(p, v, m_detector.geometry));
        store(grouping, ev, p, group);
        const size_t groups = group.empty() ? 0 : 1 + *std::max_element(group.begin(), group.end());
        log->debug("{} points, {} outside the graph, {} clusters, {} with a time; {} pieces, {} links, {} bundles -> {} groups", n, ev.outside, ev.parts.size(),
                   label.size(), p.pieces.size(), l.links.size(), std::set<int64_t>(b.bundle.begin(), b.bundle.end()).size(), groups);
        if (!m_dump.empty()) dump(grouping, ev, p, l, scores, label, b, group);
    }

  private:
    template <class T>
    static ITensor::pointer tensor(const ITensor::shape_t& shape, std::vector<T> v)
    {
        v.resize(v.size() + 1);    // an empty vector may have no address
        return std::make_shared<Aux::SimpleTensor>(shape, v.data());
    }

    // one list per network, a number for each link
    std::vector<std::vector<float>> ask(const InterPieces::Values& v, const InterGroups::Links& l) const
    {
        const size_t np = v.pieces.size(), nl = l.links.size();
        std::vector<std::vector<float>> out(m_links.size());
        if (nl == 0) return out;
        std::vector<float> xn, xe;
        std::vector<int64_t> lo, hi;
        for (const auto& a : v.pieces) xn.insert(xn.end(), a.begin(), a.end());
        for (size_t k = 0; k < nl; ++k) {
            xe.insert(xe.end(), l.values[k].begin(), l.values[k].end());
            lo.push_back(l.links[k][0]);
            hi.push_back(l.links[k][1]);
        }
        auto in = std::make_shared<ITensor::vector>(ITensor::vector{tensor<float>({np, InterPieces::kPieceValues}, xn), tensor<float>({nl, InterPieces::kLinkValues}, xe),
                                                                    tensor<int64_t>({nl}, lo), tensor<int64_t>({nl}, hi)});
        const auto set = std::make_shared<Aux::SimpleTensorSet>(0, Configuration(), in);
        for (size_t k = 0; k < m_links.size(); ++k) {
            const auto got = m_links[k]->forward(set);
            Mlpr::clear_wide_registers();
            if (!got || got->tensors()->empty()) raise<RuntimeError>("ClusteringInteractions: network %d gave no answer (see the log of the forward service)", k);
            const auto t = got->tensors()->at(0);
            if (t->element_type() != typeid(float) || t->size() != nl * sizeof(float)) {
                raise<RuntimeError>("ClusteringInteractions: the answer of network %d is not a float32 for each of the %d links", k, nl);
            }
            const auto* a = reinterpret_cast<const float*>(t->data());
            out[k].assign(a, a + nl);
        }
        return out;
    }

    void store(Grouping& grouping, const InterImage::Event& ev, const InterPieces::Pieces& p, const std::vector<int>& group) const
    {
        size_t at = 0;
        for (const auto& [cluster, rows] : ev.parts) {
            std::vector<double> x(rows), y(rows), z(rows);
            std::vector<int> piece(rows), g(rows);
            for (size_t i = 0; i < rows; ++i, ++at) {
                x[i] = ev.image.x[at];
                y[i] = ev.image.points[at][1];
                z[i] = ev.image.points[at][2];
                piece[i] = p.point_piece[at];
                g[i] = group.at(piece[i]);
            }
            PointCloud::Dataset ds;
            ds.add("x", PointCloud::Array(x));
            ds.add("y", PointCloud::Array(y));
            ds.add("z", PointCloud::Array(z));
            ds.add("piece", PointCloud::Array(piece));
            ds.add("group", PointCloud::Array(g));
            cluster->local_pcs()[m_points] = std::move(ds);
        }
        std::vector<int> kind, volume, line;
        std::vector<double> q;
        for (const auto& a : p.pieces) {
            kind.push_back(a.kind);
            volume.push_back(a.volume);
            line.push_back(a.line);
            q.push_back(a.q);
        }
        PointCloud::Dataset ds;
        ds.add("group", PointCloud::Array(group));
        ds.add("kind", PointCloud::Array(kind));
        ds.add("volume", PointCloud::Array(volume));
        ds.add("line", PointCloud::Array(line));
        ds.add("q", PointCloud::Array(q));
        grouping.local_pcs()[m_pieces] = std::move(ds);
    }

    template <class T>
    void save(const std::string& name, const std::vector<T>& v, const std::vector<size_t>& shape, bool first = false) const
    {
        static const T none{};
        cnpy::npz_save(m_dump, name, v.empty() ? &none : v.data(), shape, first ? "w" : "a");
    }
    void dump(const Grouping& grouping, const InterImage::Event& ev, const InterPieces::Pieces& p, const InterGroups::Links& l, const std::vector<std::vector<float>>& scores,
              const std::map<int, InterGroups::Label>& label, const InterGroups::Bundles& b, const std::vector<int>& group) const
    {
        const size_t n = ev.cluster.size(), np = group.size();
        std::vector<float> raw, all;
        for (const auto& a : ev.image.points) {
            for (double c : a) raw.push_back(static_cast<float>(c));
        }
        for (const auto& s : scores) all.insert(all.end(), s.begin(), s.end());
        std::vector<int> number, ident, links;
        std::vector<double> time, id;
        for (const auto& [c, t] : label) {
            number.push_back(c);
            ident.push_back(grouping.children()[c]->get_cluster_id());
            time.push_back(t.time);
            id.push_back(t.id);
        }
        for (const auto& a : l.links) links.insert(links.end(), a.begin(), a.end());
        save("raw", raw, {n, 3}, true);
        save("x", ev.image.x, {n});
        save("q", ev.image.q, {n});
        save("volume", ev.image.volume, {n});
        save("cluster", ev.cluster, {n});
        save("wpid", ev.wpid, {n});
        save("piece", p.point_piece, {n});
        save("label_cluster", number, {number.size()});
        save("label_ident", ident, {ident.size()});
        save("label_time", time, {time.size()});
        save("label_id", id, {id.size()});
        save("links", links, {l.links.size(), 2});
        save("scores", all, {scores.size(), l.links.size()});
        save("bundle", b.bundle, {np});
        save("group", group, {np});
    }

    std::string m_grouping{"live"}, m_graph, m_points{"ia_points"}, m_pieces{"ia_pieces"}, m_dump;
    InterImage::Names m_names;
    InterImage::Detector m_detector;
    std::map<int, double> m_times;
    double m_strictness{0};
    std::vector<ITensorForward::pointer> m_links;
};
