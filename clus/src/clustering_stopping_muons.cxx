// ClusteringStoppingMuons -- stopping muons for the calibration, with and without the electron of their decay, from the particle tree (pr_ml doc
// 123, O1155, O1158, O1159; StoppingMuons.h says what is a row).
//
// Runs after ClusteringParticleTree (pf_pieces, pf_points) and reads the table of starts (ia_starts), if there is one.
// Result: on the grouping a table (default "stopping_muons"), a row per muon without an electron and per pair of muon and electron; the fit
// file's writers turn it into T_stopping_muons.  It removes nothing from the event.
//
// With "marks" every row also says where the stop and the entry lie: seam, dead, cathode, entry_face (O1189; StopMarks.h).  The seams come from the
// job's own anodes, the dead areas from the "dead" grouping of the event, the cathode from "volumes".  No row and no other column changes.
//
// A NEW component: absent from every existing pipeline => no output changes unless a config names it.  It changes nothing in the event but for
// its table.  Deterministic: points in the order of InterImage::read, pieces by number.

#include "WireCellClus/ClusteringFuncs.h"
#include "WireCellClus/Facade_Cluster.h"
#include "WireCellClus/Facade_Grouping.h"
#include "WireCellClus/IEnsembleVisitor.h"
#include "WireCellClus/InterImage.h"
#include "WireCellClus/ParticleTable.h"
#include "WireCellClus/StoppingMuons.h"

#include "WireCellAux/Logger.h"
#include "WireCellIface/IAnodeFace.h"
#include "WireCellIface/IAnodePlane.h"
#include "WireCellIface/IConfigurable.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/Units.h"

#include <algorithm>
#include <map>
#include <string>
#include <vector>

class ClusteringStoppingMuons;
WIRECELL_FACTORY(ClusteringStoppingMuons, ClusteringStoppingMuons, WireCell::INamed, WireCell::IConfigurable,
                 WireCell::Clus::IEnsembleVisitor)

using namespace WireCell;
using namespace WireCell::Clus;
using namespace WireCell::Clus::Facade;

class ClusteringStoppingMuons : public Aux::Logger, public IConfigurable, public Clus::IEnsembleVisitor {
  public:
    ClusteringStoppingMuons()
      : Aux::Logger("ClusteringStoppingMuons", "clus")
    {
    }
    virtual ~ClusteringStoppingMuons() {}

    virtual Configuration default_configuration() const
    {
        Configuration cfg;
        cfg["grouping"] = m_grouping;
        cfg["pieces"] = m_pieces;
        cfg["points"] = m_points;
        cfg["ia_starts"] = m_ia_starts;
        cfg["table"] = m_table;
        cfg["cloud"] = m_names.cloud;
        cfg["corrected_x"] = m_names.corrected_x;
        cfg["length"] = m_set.length * units::mm;
        cfg["face"] = m_set.face * units::mm;
        cfg["edge"] = m_set.edge * units::mm;
        cfg["near"] = m_set.near * units::mm;
        cfg["marks"] = m_marks;
        cfg["dead"] = m_dead;
        return cfg;
    }

    // Lengths in the toolkit's unit.
    // grouping    name of the grouping
    // volumes, past_cathode, cloud, corrected_x    the same as ClusteringInteractions'
    // box         [[low x, y, z], [high x, y, z]], the faces of the active volume in the frame of the graph; needed
    // arrivals    per drift volume [raw x of the first, of the last arrival that the readout holds]; without them the readout's edges are not
    //             known: the rows say edge = -1, and no muon is left out for them
    // length, face, edge, near    StoppingMuons::Settings; the values of the counts of pr_ml doc 123
    // marks       (bool, false) the four further columns; false: the table is as without the key
    // dead        name of the grouping with the dead areas, for the marks
    // pieces, points, ia_starts   the results of the components before; without starts there is no muon without an electron
    // table       name of the result
    virtual void configure(const Configuration& cfg)
    {
        m_grouping = get(cfg, "grouping", m_grouping);
        m_pieces = get(cfg, "pieces", m_pieces);
        m_points = get(cfg, "points", m_points);
        m_ia_starts = get(cfg, "ia_starts", m_ia_starts);
        m_table = get(cfg, "table", m_table);
        m_names.cloud = get(cfg, "cloud", m_names.cloud);
        m_names.corrected_x = get(cfg, "corrected_x", m_names.corrected_x);
        m_detector = InterImage::detector(cfg);
        const auto box = cfg["box"];
        if (!box.isArray() || box.size() != 2 || box[0].size() != 3 || box[1].size() != 3) raise<ValueError>("ClusteringStoppingMuons: box is [[low x, y, z], [high x, y, z]]");
        for (int k = 0; k < 3; ++k) {
            m_set.low[k] = box[0][k].asDouble() / units::mm;
            m_set.high[k] = box[1][k].asDouble() / units::mm;
            if (!(m_set.low[k] < m_set.high[k])) raise<ValueError>("ClusteringStoppingMuons: the box is empty");
        }
        m_set.arrivals.clear();
        for (const auto& a : cfg["arrivals"]) {
            if (!a.isArray() || a.size() != 2) raise<ValueError>("ClusteringStoppingMuons: arrivals holds [first, last] for every drift volume");
            m_set.arrivals.push_back({a[0].asDouble() / units::mm, a[1].asDouble() / units::mm});
        }
        if (!m_set.arrivals.empty() && m_set.arrivals.size() != m_detector.geometry.volumes.size()) {
            raise<ValueError>("ClusteringStoppingMuons: %d pairs of arrivals for %d drift volumes", m_set.arrivals.size(), m_detector.geometry.volumes.size());
        }
        m_set.length = get(cfg, "length", m_set.length * units::mm) / units::mm;
        m_set.face = get(cfg, "face", m_set.face * units::mm) / units::mm;
        m_set.edge = get(cfg, "edge", m_set.edge * units::mm) / units::mm;
        m_set.near = get(cfg, "near", m_set.near * units::mm) / units::mm;
        m_marks = get(cfg, "marks", m_marks);
        m_dead = get(cfg, "dead", m_dead);
    }

    virtual void visit(Ensemble& ensemble) const
    {
        auto vec = ensemble.with_name(m_grouping);
        if (vec.empty()) {
            log->warn("no '{}' grouping, skipping", m_grouping);
            return;
        }
        auto& grouping = *vec.at(0);
        if (!grouping.has_pc(m_pieces)) {
            log->debug("no '{}' on the grouping, nothing to do", m_pieces);
            return;
        }
        const auto tree = ParticleTable::load(grouping, m_pieces);
        const auto event = InterImage::read(grouping, m_detector, m_names);
        StoppingMuons::Image image;
        image.points = event.image.points;
        for (size_t i = 0; i < image.points.size(); ++i) {
            image.raw_x.push_back(image.points[i][0]);
            image.points[i][0] = event.image.x[i];
        }
        image.volume = event.image.volume;
        for (const auto& [cluster, n] : event.parts) {
            if (!cluster->has_pc(m_points)) raise<ValueError>("ClusteringStoppingMuons: cluster %d has points, but no \"%s\"", cluster->get_cluster_id(), m_points);
            const auto piece = column<int>(cluster->get_pc(m_points), m_points, "piece");
            if (piece.size() != n) raise<ValueError>("ClusteringStoppingMuons: cluster %d has %d points, but \"%s\" %d", cluster->get_cluster_id(), n, m_points, piece.size());
            image.piece.insert(image.piece.end(), piece.begin(), piece.end());
        }

        std::map<int, StoppingMuons::Point3> starts;
        if (grouping.has_pc(m_ia_starts)) {
            const auto& ds = grouping.get_pc(m_ia_starts);
            const auto group = column<int>(ds, m_ia_starts, "group"), found = column<int>(ds, m_ia_starts, "found");
            const auto x = column<double>(ds, m_ia_starts, "x"), y = column<double>(ds, m_ia_starts, "y"), z = column<double>(ds, m_ia_starts, "z");
            for (size_t i = 0; i < group.size(); ++i) {
                if (found[i]) starts[group[i]] = {x[i], y[i], z[i]};
            }
        }
        auto set = m_set;
        if (m_marks) set.grounds = grounds(ensemble, grouping);
        const auto rows = StoppingMuons::find(tree, image, starts, set);
        StoppingMuons::store(grouping, rows, m_table, m_marks);
        const size_t with = std::count_if(rows.begin(), rows.end(), [](const auto& r) { return r.electron >= 0; });
        log->debug("{} rows with an electron, {} muons without one; {} interactions with a start", with, rows.size() - with, starts.size());
    }

  private:
    // What the marks are measured to, per drift volume
    std::vector<StopMarks::Ground> grounds(Ensemble& ensemble, const Grouping& grouping) const
    {
        const size_t n = m_detector.geometry.volumes.size();
        std::vector<StopMarks::Ground> out(n);
        for (size_t v = 0; v < n; ++v) {
            out[v].cathode_x = m_detector.geometry.volumes[v].cathode_x;
            out[v].drift_sign = m_detector.geometry.volumes[v].drift_sign;
        }
        std::vector<std::vector<StopMarks::Area>> areas(n);
        for (const auto& [where, v] : m_detector.volume) {
            const auto face = grouping.get_anode(where.first)->face(where.second);
            if (!face) raise<ValueError>("ClusteringStoppingMuons: anode %d has no face %d", where.first, where.second);
            const auto box = face->sensitive().bounds();
            const auto &a = box.first, &b = box.second;
            StopMarks::Area area;
            area.anode = where.first;
            area.box.low = {std::min(a.y(), b.y()) / units::mm, std::min(a.z(), b.z()) / units::mm};
            area.box.high = {std::max(a.y(), b.y()) / units::mm, std::max(a.z(), b.z()) / units::mm};
            if (area.box.low[0] < area.box.high[0] && area.box.low[1] < area.box.high[1]) areas[v].push_back(area);    // a face without wires has none
        }
        for (size_t v = 0; v < n; ++v) out[v].seams = StopMarks::seams(areas[v]);

        for (const auto* dead : ensemble.with_name(m_dead)) {
            for (const auto* cluster : dead->children()) {
                for (const auto* blob : cluster->children()) {
                    const auto wpid = blob->wpid();
                    const auto it = m_detector.volume.find({wpid.apa(), wpid.face()});
                    if (it == m_detector.volume.end()) raise<ValueError>("ClusteringStoppingMuons: a dead area of anode %d, face %d, which is in no drift volume", wpid.apa(), wpid.face());
                    const auto& pcs = blob->node()->value.local_pcs();
                    const auto pc = pcs.find("corner");
                    if (pc == pcs.end()) raise<ValueError>("ClusteringStoppingMuons: a dead area without corners");
                    const auto y = column<double>(pc->second, "corner", "y"), z = column<double>(pc->second, "corner", "z");
                    std::vector<StopMarks::Point2> corners;
                    for (size_t i = 0; i < y.size(); ++i) corners.push_back({y[i] / units::mm, z[i] / units::mm});
                    if (!corners.empty()) out[it->second].dead.push_back(std::move(corners));
                }
            }
        }
        for (size_t v = 0; v < n; ++v) log->debug("drift volume {}: {} areas, {} seams, {} dead areas", v, areas[v].size(), out[v].seams.size(), out[v].dead.size());
        return out;
    }

    template <class T>
    static std::vector<T> column(const PointCloud::Dataset& ds, const std::string& cloud, const std::string& name)
    {
        const auto arr = ds.get(name);
        if (!arr || !arr->is_type<T>()) raise<ValueError>("ClusteringStoppingMuons: \"%s\" has no column \"%s\" of the right type", cloud, name);
        const auto v = arr->elements<T>();
        return std::vector<T>(v.begin(), v.end());
    }

    std::string m_grouping{"live"}, m_pieces{"pf_pieces"}, m_points{"pf_points"}, m_ia_starts{"ia_starts"}, m_table{"stopping_muons"};
    InterImage::Names m_names;
    InterImage::Detector m_detector;
    StoppingMuons::Settings m_set;
    bool m_marks{false};
    std::string m_dead{"dead"};
};
