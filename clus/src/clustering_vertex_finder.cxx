// ClusteringVertexFinder -- where the neutrino of an event starts, inside the job (pr_ml doc 123, O1127, O1139, step 17 of the port; steps 6
// and 7 joined: VertexTracks.h, VertexFinder.h).
//
// Runs after the track fit (TaggerCheckNeutrino), and after the component that gives every image point of the graph a group: one group per
// interaction.  For every group that is asked for:
//   - its clusters: those with more than half of all their image points nearest to points of the group;
//   - the input of the vertex networks, as ClusteringVertexTracks makes it for its file: vertices and points of the fit of these clusters,
//     and the image points of every cluster that comes within "touch" of them;
//   - both networks (ITensorForward, TorchTensorSetService with the exported files), and from their answers the place.
// Result: on the grouping a table (default "ia_starts"), a row per group, by rising number:
//   group, neutrino (1: was asked), found, x, y, z (mm, the frame of the graph and the fit), score, nclusters
// Without a found place x, y, z and score are 0.  With ask "bundle" also the marks of Xin's O1160 (FurtherMarks.h):
//   further   0 the candidate's group, 1 a further one of its flash that was asked, -1 not asked
//   charge    of the group, electrons
//   gap, miss how a further one lies to the candidate's group, mm; -1: no further one, or (miss) the candidate's group has no found place
//
// Which group is a neutrino's: "ask".  "candidate": the track fit is made for a neutrino candidate, whose main cluster TaggerCheckNeutrino
// chose (flash in the beam window, no cosmic tag, the longest); the group that holds this cluster is asked, with the rows of this fit.  That a
// cluster was fitted says nothing: with pr_external_all_clusters the cosmics are fitted, too.  "bundle" (Xin's O1146, for two neutrinos in one
// flash): the candidates' groups, and with them every other group that has a cluster of a candidate's flash, no cluster with a cosmic tag, and at
// least min_charge electrons; asked with the rows of this candidate's fit.  "The same flash" is the same flash group (Xin's O1196): flashes of
// different drift sides less than flash_pair_dt apart are one flash, which SBND's two halves number apart (PR::group_flashes).  A list of numbers: these (for tests), with the
// rows of the first fit.  "none": nobody is asked, every row says not found (detectors without these networks).
//
// A NEW component: absent from every existing pipeline => no output changes unless a config names it.  It changes nothing in the event but for
// its table.  Deterministic: clusters, points and rows of the fit in the order of ClusteringVertexTracks.

#include "WireCellClus/ClusteringFuncs.h"
#include "WireCellClus/Facade_Cluster.h"
#include "WireCellClus/Facade_Grouping.h"
#include "WireCellClus/FurtherMarks.h"
#include "WireCellClus/IEnsembleVisitor.h"
#include "WireCellClus/NuBundleCensus.h"
#include "WireCellClus/PRGraph.h"
#include "WireCellClus/PRSegment.h"
#include "WireCellClus/PRVertex.h"
#include "WireCellClus/TrackFitting.h"
#include "WireCellClus/VertexFinder.h"
#include "WireCellClus/VertexTracks.h"

#include "WireCellAux/Logger.h"
#include "WireCellAux/SimpleTensor.h"
#include "WireCellAux/SimpleTensorSet.h"
#include "WireCellIface/IConfigurable.h"
#include "WireCellIface/ITensorForward.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/Units.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <tuple>
#include <vector>

class ClusteringVertexFinder;
WIRECELL_FACTORY(ClusteringVertexFinder, ClusteringVertexFinder, WireCell::INamed, WireCell::IConfigurable,
                 WireCell::Clus::IEnsembleVisitor)

using namespace WireCell;
using namespace WireCell::Clus;
using namespace WireCell::Clus::Facade;

class ClusteringVertexFinder : public Aux::Logger, public IConfigurable, public Clus::IEnsembleVisitor {
  public:
    ClusteringVertexFinder()
      : Aux::Logger("ClusteringVertexFinder", "clus")
    {
    }
    virtual ~ClusteringVertexFinder() {}

    virtual Configuration default_configuration() const
    {
        Configuration cfg;
        cfg["grouping"] = m_grouping;
        cfg["points"] = m_points;
        cfg["table"] = m_table;
        cfg["pieces"] = m_pieces;
        cfg["ask"] = "candidate";
        cfg["flash_pair_dt"] = m_flash_pair_dt;
        cfg["touch"] = m_touch;
        cfg["digits"] = m_digits;
        cfg["pcname"] = m_scope.pcname;
        for (const auto& c : m_scope.coords) cfg["coords"].append(c);
        return cfg;
    }

    // grouping   name of the grouping
    // detector   sbnd, fdhd or fdvd: the numbers the networks were trained with (VertexFinder::detector)
    // first, second  type:name of the two networks, each an ITensorForward; needed unless ask is "none"
    // ask        "candidate" (default), "bundle", "none" or a list of group numbers
    // min_charge smallest charge of a further group, electrons; needed for "bundle", which has no default for it.  Working value for SBND: 1 million,
    //            under test (O1188)
    // flash_pair_dt  two flashes of different drift sides closer than this in time are one flash, read for "bundle" only; default .05 us, as
    //            TaggerCheckNeutrino's flash_pair_dt_us.  0: every flash by itself, "the same flash" is the same number
    // pieces     name of the grouping's table with the charge of the pieces: group and q; read for "bundle" only; default "ia_pieces"
    // points     name of the clusters' cloud with the image points: x, y, z (mm, corrected) and group; default "ia_points"
    // table      name of the result on the grouping; default "ia_starts"
    // touch, digits, pcname, coords   as for ClusteringVertexTracks; the networks were trained with the defaults
    virtual void configure(const Configuration& cfg)
    {
        m_grouping = get(cfg, "grouping", m_grouping);
        m_points = get(cfg, "points", m_points);
        m_table = get(cfg, "table", m_table);
        m_pieces = get(cfg, "pieces", m_pieces);
        m_flash_pair_dt = get(cfg, "flash_pair_dt", m_flash_pair_dt);
        m_touch = get(cfg, "touch", m_touch);
        m_digits = get(cfg, "digits", m_digits);
        m_scope.pcname = get(cfg, "pcname", m_scope.pcname);
        m_scope.coords = get(cfg, "coords", m_scope.coords);
        if (m_digits < 0 || m_digits > 17) raise<ValueError>("ClusteringVertexFinder: digits is not between 0 and 17");
        if (m_scope.coords.size() != 3) raise<ValueError>("ClusteringVertexFinder: coords needs three names");
        const auto ask = cfg["ask"];
        m_list.clear();
        m_ask = Ask::kCandidate;
        if (ask.isArray()) {
            m_ask = Ask::kList;
            for (const auto& g : ask) m_list.insert(g.asInt());
        }
        else if (ask.isString() && ask.asString() == "none") m_ask = Ask::kNone;
        else if (ask.isString() && ask.asString() == "bundle") {
            m_ask = Ask::kBundle;
            if (!cfg["min_charge"].isNumeric() || cfg["min_charge"].asDouble() < 0) raise<ValueError>("ClusteringVertexFinder: \"bundle\" needs min_charge, in electrons");
            m_min_charge = cfg["min_charge"].asDouble();
        }
        else if (!ask.isNull() && !(ask.isString() && ask.asString() == "candidate")) raise<ValueError>("ClusteringVertexFinder: ask is \"candidate\", \"bundle\", \"none\" or a list of groups");
        if (m_ask == Ask::kNone) return;
        m_detector = VertexFinder::detector(get<std::string>(cfg, "detector", ""));
        const auto first = get<std::string>(cfg, "first", ""), second = get<std::string>(cfg, "second", "");
        if (first.empty() || second.empty()) raise<ValueError>("ClusteringVertexFinder: two networks are needed, \"first\" and \"second\"");
        m_first = Factory::find_tn<ITensorForward>(first);
        m_second = Factory::find_tn<ITensorForward>(second);
    }

    virtual void visit(Ensemble& ensemble) const
    {
        auto vec = ensemble.with_name(m_grouping);
        if (vec.empty()) {
            log->warn("no '{}' grouping, skipping", m_grouping);
            return;
        }
        auto& grouping = *vec.at(0);
        std::vector<Point3> points;
        std::vector<int> group;
        if (!grouped_points(grouping, points, group)) {
            log->debug("no cluster with '{}', nothing to do", m_points);
            return;
        }
        std::set<int> groups(group.begin(), group.end());
        groups.erase(groups.begin(), groups.lower_bound(0));

        const auto fits = fit_rows(grouping);
        const auto image = image_points(grouping);
        const auto clusters = VertexTracks::clusters_of_groups(image.points, image.cluster, points, group);

        const auto charge = m_ask == Ask::kBundle ? charge_of_groups(grouping) : std::map<int, double>{};
        const auto pairs = m_ask == Ask::kBundle ? flash_groups(grouping) : std::map<int, int>{};

        std::map<std::string, std::vector<int>> whole;
        std::map<std::string, std::vector<double>> number;
        std::vector<int> first;    // of a further one: the main cluster of the candidate whose flash it shares; -1: no further one
        for (const int g : groups) {
            const auto it = clusters.find(g);
            const std::set<int> own = it == clusters.end() ? std::set<int>{} : std::set<int>(it->second.begin(), it->second.end());
            const FitOf* fit = nullptr;    // the one to take the rows from
            if (m_ask == Ask::kCandidate || m_ask == Ask::kBundle) {
                const auto f = std::find_if(fits.begin(), fits.end(), [&](const FitOf& x) { return own.count(x.main_cluster) > 0; });
                if (f != fits.end()) fit = &*f;
            }
            first.push_back(-1);
            if (m_ask == Ask::kBundle && !fit) {
                fit = of_bundle(grouping, fits, own, charge.count(g) ? charge.at(g) : 0, pairs);
                if (fit) first.back() = fit->main_cluster;
            }
            const bool ask = fit || (m_ask == Ask::kList && m_list.count(g));
            if (ask && !fit && !fits.empty()) fit = &fits.front();
            VertexFinder::Place place;
            const bool found = fit && has_vertex(fit->rows, own) && find(g, own, fit->rows, image, place);
            whole["group"].push_back(g);
            whole["neutrino"].push_back(ask);
            whole["found"].push_back(found);
            whole["nclusters"].push_back(own.size());
            for (int k = 0; k < 3; ++k) number[std::string(1, "xyz"[k])].push_back(found ? place.at[k] * 10 : 0.0);
            number["score"].push_back(found ? place.score : 0.0);
        }
        if (m_ask == Ask::kBundle) marks(grouping, clusters, charge, first, whole, number);
        std::map<std::string, PointCloud::Array> columns;
        for (const auto& [k, v] : whole) columns.emplace(k, PointCloud::Array(v));
        for (const auto& [k, v] : number) columns.emplace(k, PointCloud::Array(v));
        if (!columns.empty()) grouping.local_pcs()[m_table] = PointCloud::Dataset(columns);
    }

  private:
    using Point3 = VertexTracks::Point3;
    using Point3f = VertexTracks::Point3f;
    using FitRows = std::vector<std::pair<int, VertexTracks::FitRow>>;    // cluster, row
    struct FitOf {
        int main_cluster{-1};    // of the candidate that the fit was made for
        FitRows rows;
    };
    static bool has_vertex(const FitRows& fit, const std::set<int>& own)
    {
        return std::any_of(fit.begin(), fit.end(), [&](const auto& r) { return r.second.vertex && own.count(r.first); });
    }
    std::map<int, double> charge_of_groups(const Grouping& grouping) const
    {
        const auto& pc = grouping.get_pc(m_pieces);
        const auto group = pc.get("group"), q = pc.get("q");
        if (!group || !q) raise<ValueError>("ClusteringVertexFinder: \"bundle\" needs the table '%s' with group and q", m_pieces);
        const auto gv = group->elements<int>();
        const auto qv = q->elements<double>();
        std::map<int, double> out;
        for (size_t i = 0; i < gv.size(); ++i) out[gv[i]] += qv[i];
        return out;
    }
    // Columns further, charge, gap, miss; rows as the others.  first: see visit().
    void marks(const Grouping& grouping, const std::map<int, std::vector<int>>& clusters, const std::map<int, double>& charge, const std::vector<int>& first,
               std::map<std::string, std::vector<int>>& whole, std::map<std::string, std::vector<double>>& number) const
    {
        const auto group = whole["group"], asked = whole["neutrino"], found = whole["found"];
        const auto cells = cells_of_groups(grouping);
        for (size_t i = 0; i < group.size(); ++i) {
            number["charge"].push_back(charge.count(group[i]) ? charge.at(group[i]) : 0);
            whole["further"].push_back(!asked[i] ? -1 : first[i] >= 0);
            double gap = -1, miss = -1;
            for (size_t j = 0; first[i] >= 0 && j < group.size(); ++j) {
                const auto it = clusters.find(group[j]);
                if (it == clusters.end() || !std::count(it->second.begin(), it->second.end(), first[i])) continue;
                gap = FurtherMarks::gap(cells.at(group[j]), cells.at(group[i]));
                if (found[j]) miss = FurtherMarks::miss(cells.at(group[i]), {number["x"][j], number["y"][j], number["z"][j]});
                break;
            }
            number["gap"].push_back(gap);
            number["miss"].push_back(miss);
        }
    }
    std::map<int, std::vector<FurtherMarks::Point3>> cells_of_groups(const Grouping& grouping) const
    {
        std::vector<FurtherMarks::Point3> points;
        std::vector<int> piece, group;
        for (const bool in_graph : {false, true}) {    // the order of the saved records, as in grouped_points
            for (const auto* cluster : grouping.children()) {
                if (!cluster->has_pc(m_points) || cluster->has_pc("graph_pc") != in_graph) continue;
                const auto& own = cluster->get_pc(m_points);
                const auto p = own.get("piece"), g = own.get("group"), x = own.get("x"), y = own.get("y"), z = own.get("z");
                if (!p || !g || !x || !y || !z) raise<ValueError>("ClusteringVertexFinder: cluster %d: '%s' needs x, y, z, piece and group for the marks", cluster->get_cluster_id(), m_points);
                const auto pv = p->elements<int>(), gv = g->elements<int>();
                const auto xv = x->elements<double>(), yv = y->elements<double>(), zv = z->elements<double>();
                piece.insert(piece.end(), pv.begin(), pv.end());
                group.insert(group.end(), gv.begin(), gv.end());
                for (size_t i = 0; i < xv.size(); ++i) points.push_back({xv[i], yv[i], zv[i]});
            }
        }
        return FurtherMarks::cells(points, piece, group);
    }
    // Flash number -> flash group; empty without a flash table (an event without light).  A number that is not in it stands for itself.
    std::map<int, int> flash_groups(const Grouping& grouping) const
    {
        std::map<int, int> out;
        if (!(m_flash_pair_dt > 0) || !grouping.has_pc("opflash") || !grouping.has_pcarray("gid", "opflash") || !grouping.has_pcarray("apa", "opflash")) return out;
        const auto gid = grouping.get_pcarray<int>("gid", "opflash"), apa = grouping.get_pcarray<int>("apa", "opflash");    // a row per flash and light channel
        std::map<int, int> side;
        for (size_t i = 0; i < gid.size(); ++i) side.emplace(gid[i], apa[i]);
        std::vector<int> number, where;
        std::vector<double> time;
        for (const auto& [g, a] : side) {
            const auto flash = grouping.flash_by_gid(g);
            number.push_back(g);
            where.push_back(a);
            time.push_back(flash ? flash.time() / units::us : std::nan(""));    // one that cannot be resolved has no partner
        }
        const auto group = PR::group_flashes(number, where, time, m_flash_pair_dt / units::us);
        for (size_t i = 0; i < number.size(); ++i) out[number[i]] = group[i];
        return out;
    }
    // The fit in whose candidate's flash this further group stands: the same number first, else the first one of the same flash group; none: it
    // is not asked.
    const FitOf* of_bundle(const Grouping& grouping, const std::vector<FitOf>& fits, const std::set<int>& own, double charge, const std::map<int, int>& pairs) const
    {
        if (charge < m_min_charge) return nullptr;
        std::set<int> flashes;
        std::map<int, int> flash_of;
        for (const auto* c : grouping.children()) {
            const int id = c->get_cluster_id(), flash = c->get_scalar<int>("matched_flash_gid", -1);
            flash_of[id] = flash;
            if (!own.count(id)) continue;
            if (c->get_flag(Flags::TGM) || c->get_flag(Flags::STM)) return nullptr;    // one cluster with a cosmic tag: out
            if (flash >= 0) flashes.insert(flash);
        }
        const auto pair = [&](int flash) {
            const auto it = pairs.find(flash);
            return it == pairs.end() ? flash : it->second;
        };
        std::set<int> groups;
        for (int f : flashes) groups.insert(pair(f));
        for (const bool by_number : {true, false}) {
            for (const auto& f : fits) {
                const auto it = flash_of.find(f.main_cluster);
                if (it == flash_of.end() || it->second < 0) continue;
                if (by_number ? flashes.count(it->second) : groups.count(pair(it->second))) return &f;
            }
        }
        return nullptr;
    }
    struct Image {
        std::vector<Point3> points;    // cm
        std::vector<double> q;
        std::vector<int> cluster;
    };
    enum class Ask { kCandidate, kBundle, kList, kNone };

    static Point3 in_cm(const Point& p) { return {p.x() / units::cm, p.y() / units::cm, p.z() / units::cm}; }

    // The image points with their groups, in the order of the saved records, which decides between points at equal distance: the clusters
    // outside the graph first, then those with graph_pc, both in tree order.  In cm and 32 bits, as the trained chain had them.
    bool grouped_points(const Grouping& grouping, std::vector<Point3>& points, std::vector<int>& group) const
    {
        bool any = false;
        for (const bool in_graph : {false, true}) {
            for (const auto* cluster : grouping.children()) {
                if (!cluster->has_pc(m_points) || cluster->has_pc("graph_pc") != in_graph) continue;
                any = true;
                const auto& own = cluster->get_pc(m_points);
                const auto g = own.get("group"), x = own.get("x"), y = own.get("y"), z = own.get("z");
                if (!g || !x || !y || !z) raise<ValueError>("ClusteringVertexFinder: cluster %d: '%s' needs x, y, z and group", cluster->get_cluster_id(), m_points);
                const auto gv = g->elements<int>();
                const auto xv = x->elements<double>(), yv = y->elements<double>(), zv = z->elements<double>();
                const auto cm = [](double v) { return static_cast<double>(static_cast<float>(v) / 10.0f); };
                for (size_t i = 0; i < gv.size(); ++i) {
                    points.push_back({cm(xv[i]), cm(yv[i]), cm(zv[i])});
                    group.push_back(gv[i]);
                }
            }
        }
        return any;
    }

    // ---- the next four are those of ClusteringVertexTracks, duplicated so that it stays as it is

    static VertexTracks::FitRow row_of(const PR::Fit& f, bool vertex) { return {in_cm(f.point), f.dQ * 0.1 - 1000.0, vertex}; }

    // For every fit the rows that it has in the fit file (T_rec_charge), in their order: see SbndPrMagnifyTrackingVisitor and PdvdPrMagnifyTrackingVisitor in root.
    static std::vector<FitOf> fit_rows(Grouping& grouping)
    {
        std::vector<std::shared_ptr<TrackFitting>> fits;
        for (int i = 0;; ++i) {
            auto tf = grouping.get_track_fitting("nu" + std::to_string(i));
            if (!tf) break;
            fits.push_back(tf);
        }
        if (fits.empty()) fits.push_back(grouping.get_track_fitting());

        const auto key = [](const PR::Fit& f) { return std::make_tuple(f.point.x(), f.point.y(), f.point.z()); };
        std::vector<FitOf> all;
        for (const auto& tf : fits) {
            const auto graph = tf ? tf->get_graph() : nullptr;
            if (!graph) continue;
            all.push_back({tf->get_main_cluster_id(), {}});
            auto& out = all.back().rows;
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
        return all;
    }

    double rounded(double v) const
    {
        if (!m_digits) return v;
        char text[40];
        std::snprintf(text, sizeof text, "%.*g", m_digits, v);
        return std::strtod(text, nullptr);
    }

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

    // ---- networks

    template <typename T>
    static ITensor::pointer tensor(const ITensor::shape_t& shape, const std::vector<T>& v)
    {
        static const T none{};    // an empty vector may have no address
        return std::make_shared<Aux::SimpleTensor>(shape, v.empty() ? &none : v.data());
    }
    static std::vector<float> floats(const ITensor::pointer& t)
    {
        if (t->element_type() != typeid(float)) raise<ValueError>("ClusteringVertexFinder: an answer that is not float32");
        const auto* p = reinterpret_cast<const float*>(t->data());
        return {p, p + t->size() / sizeof(float)};
    }
    static std::vector<VertexFinder::Answer> ask_network(const ITensorForward::pointer& net, const std::vector<VertexFinder::Sample>& samples)
    {
        std::vector<VertexFinder::Answer> out;
        for (const auto& s : samples) {
            const size_t n = s.cells.size(), m = s.point_cell.size();
            std::vector<int64_t> cells;
            for (const auto& c : s.cells) cells.insert(cells.end(), c.begin(), c.end());
            auto in = std::make_shared<ITensor::vector>(ITensor::vector{
                tensor<int64_t>({n, 3}, cells), tensor<int64_t>({3}, {s.shape.begin(), s.shape.end()}), tensor<float>({n, s.ncell_values}, s.cell_values),
                tensor<int64_t>({n}, s.cell_cluster), tensor<float>({m, VertexFinder::kPointValues + 3}, s.point_values), tensor<int64_t>({m}, s.point_cell),
                tensor<float>({1, VertexFinder::kEventValues}, {s.summary.begin(), s.summary.end()})});
            const auto y = net->forward(std::make_shared<Aux::SimpleTensorSet>(0, Configuration(), in));
            if (!y || y->tensors()->size() != 8) raise<RuntimeError>("ClusteringVertexFinder: the network gave no answer of eight arrays");
            const auto& t = *y->tensors();
            VertexFinder::Answer a;
            a.start = floats(t[0]);
            a.any = floats(t[1]);
            a.offset = floats(t[2]);
            a.event = floats(t[4]).at(0);
            for (float c : floats(t[6])) a.cluster.push_back(std::lround(c));
            a.cluster_start = floats(t[7]);
            out.push_back(std::move(a));
        }
        return out;
    }

    // The place for the clusters of one group; false when there is none.
    bool find(int group, const std::set<int>& own, const FitRows& fit, const Image& image, VertexFinder::Place& place) const
    {
        std::vector<VertexTracks::FitRow> rows;
        for (const auto& [id, r] : fit) {
            if (own.count(id)) rows.push_back(r);
        }
        const auto cloud = VertexTracks::make_cloud(rows);
        if (cloud.points.empty()) return false;
        const auto near = VertexTracks::nearest(image.points, cloud.exact);
        std::set<int> touched;
        for (size_t i = 0; i < near.size(); ++i) {
            if (near[i].second <= m_touch / units::cm) touched.insert(image.cluster[i]);
        }
        std::vector<Point3f> points;
        std::vector<float> charge;
        std::vector<int> of;
        for (size_t i = 0; i < near.size(); ++i) {
            if (!touched.count(image.cluster[i])) continue;
            const auto& p = image.points[i];
            points.push_back({static_cast<float>(p[0]), static_cast<float>(p[1]), static_cast<float>(p[2])});
            charge.push_back(static_cast<float>(image.q[i]));
            of.push_back(image.cluster[i]);
        }
        auto all = points;
        all.insert(all.end(), cloud.points.begin(), cloud.points.end());
        const auto tracks = VertexTracks::columns(cloud, all);
        try {
            const auto event = VertexFinder::make_event(m_detector, points, charge, of, cloud, tracks);
            const auto cells = VertexFinder::first_samples(m_detector, event);
            const auto first = VertexFinder::first_places(cells, ask_network(m_first, cells));
            const auto boxes = VertexFinder::second_samples(event, first);
            const auto places = VertexFinder::second_places(boxes, ask_network(m_second, boxes.samples));
            log->debug("group {}: {} clusters, {} image points, {} of the fit; {} places, {} boxes", group, own.size(), points.size(), cloud.points.size(), first.places.size(), boxes.boxes.size());
            if (places.empty()) return false;
            place = places.front();
        }
        catch (const ValueError& e) {    // too few points, or one outside the detector's box
            log->warn("group {}: no start, {}", group, errstr(e));
            return false;
        }
        return true;
    }

    std::string m_grouping{"live"}, m_points{"ia_points"}, m_table{"ia_starts"}, m_pieces{"ia_pieces"};
    double m_min_charge{0}, m_flash_pair_dt{0.05 * units::us};
    Ask m_ask{Ask::kCandidate};
    std::set<int> m_list;
    VertexFinder::Detector m_detector;
    ITensorForward::pointer m_first, m_second;
    double m_touch{1 * units::cm};
    int m_digits{6};
    Scope m_scope{"3d", {"x_t0cor", "y", "z"}};
};
