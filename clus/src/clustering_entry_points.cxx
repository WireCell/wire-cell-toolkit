// ClusteringEntryPoints -- where the cosmic muons and the beam particle of a ProtoDUNE event enter, from the image alone (pr_ml doc 123, O1154,
// O1166, O1167; EntryPoints.h says how).
//
// Runs after ClusteringInteractions (ia_points, ia_pieces) and before ClusteringParticleTree, which then asks the networks that take a start.
// Result: on the grouping the table of starts (default "ia_starts"), a row per interaction:
//   group, found, x, y, z (mm, the frame of the graph), neutrino = 0, finer = 0, by (1 upper end, 2 nearest to the nominal beam entry),
//   length (between a cosmic's two ends, mm)
//   with cut_lower_end also: cut (1 for a cosmic), cut_x, cut_y, cut_z: the lower end, near which ClusteringParticleTree then cuts the clumps
//   finer, so that the electron of a muon's decay stands in pieces of its own (pr_ml doc 123, O1187)
// The fit file's writers turn it into T_particle_start.
//
// Which interactions are the beam's is not found here: "beam" says it.  Every other interaction is taken as a cosmic.
//
// A NEW component: absent from every existing pipeline => no output changes unless a config names it.  It changes nothing in the event but for
// its table.  Deterministic: points in the order of InterImage::read, pieces by number.

#include "WireCellClus/ClusteringFuncs.h"
#include "WireCellClus/EntryPoints.h"
#include "WireCellClus/Facade_Cluster.h"
#include "WireCellClus/Facade_Grouping.h"
#include "WireCellClus/IEnsembleVisitor.h"

#include "WireCellAux/Logger.h"
#include "WireCellIface/IConfigurable.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/Units.h"

#include <algorithm>
#include <set>
#include <string>
#include <vector>

class ClusteringEntryPoints;
WIRECELL_FACTORY(ClusteringEntryPoints, ClusteringEntryPoints, WireCell::INamed, WireCell::IConfigurable,
                 WireCell::Clus::IEnsembleVisitor)

using namespace WireCell;
using namespace WireCell::Clus;
using namespace WireCell::Clus::Facade;

class ClusteringEntryPoints : public Aux::Logger, public IConfigurable, public Clus::IEnsembleVisitor {
  public:
    ClusteringEntryPoints()
      : Aux::Logger("ClusteringEntryPoints", "clus")
    {
    }
    virtual ~ClusteringEntryPoints() {}

    virtual Configuration default_configuration() const
    {
        Configuration cfg;
        cfg["grouping"] = m_grouping;
        cfg["points"] = m_points;
        cfg["pieces"] = m_pieces;
        cfg["table"] = m_table;
        cfg["beam"] = "none";
        cfg["cut_lower_end"] = m_cut;
        return cfg;
    }

    // grouping    name of the grouping
    // up          "x" or "y": the coordinate that grows upwards; needed
    // beam        "none" (default), "all" (simulated beam events without cosmics) or a list of interaction numbers
    // beam_entry  [x, y, z] of the nominal beam entry in the frame of the graph, in the toolkit's unit; needed unless beam is "none"
    // cut_lower_end    (bool, false) the clumps near the lower end of every cosmic are to be cut finer; false: the table is as without the key
    // points, pieces   the results of ClusteringInteractions
    // table       name of the result; it must not be there yet (ClusteringVertexFinder writes the same one for neutrinos)
    virtual void configure(const Configuration& cfg)
    {
        m_grouping = get(cfg, "grouping", m_grouping);
        m_points = get(cfg, "points", m_points);
        m_pieces = get(cfg, "pieces", m_pieces);
        m_table = get(cfg, "table", m_table);
        m_cut = get(cfg, "cut_lower_end", m_cut);
        const auto up = get<std::string>(cfg, "up", "");
        if (up != "x" && up != "y") raise<ValueError>("ClusteringEntryPoints: up is \"x\" or \"y\"");
        m_set.up = up == "x" ? 0 : 1;
        const auto beam = cfg["beam"];
        m_list.clear();
        m_all = false;
        if (beam.isArray()) {
            for (const auto& g : beam) m_list.insert(g.asInt());
        }
        else if (beam.isString() && beam.asString() == "all") m_all = true;
        else if (!beam.isNull() && !(beam.isString() && beam.asString() == "none")) raise<ValueError>("ClusteringEntryPoints: beam is \"none\", \"all\" or a list of interactions");
        m_set.beam_entry.reset();
        const auto at = cfg["beam_entry"];
        if (at.isArray() && at.size() == 3) m_set.beam_entry = EntryPoints::Point3{at[0].asDouble() / units::mm, at[1].asDouble() / units::mm, at[2].asDouble() / units::mm};
        else if (!at.isNull()) raise<ValueError>("ClusteringEntryPoints: beam_entry is [x, y, z]");
        if ((m_all || !m_list.empty()) && !m_set.beam_entry) raise<ValueError>("ClusteringEntryPoints: the beam's start needs beam_entry");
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
        if (grouping.has_pc(m_table)) raise<ValueError>("ClusteringEntryPoints: the table \"%s\" is there already", m_table);
        EntryPoints::Image image;
        image.group = column<int>(grouping.get_pc(m_pieces), m_pieces, "group");
        image.kind = column<int>(grouping.get_pc(m_pieces), m_pieces, "kind");
        for (const bool in_graph : {false, true}) {    // the order of InterImage::read
            for (const auto* cluster : grouping.children()) {
                if (!cluster->has_pc(m_points) || cluster->has_pc("graph_pc") != in_graph) continue;
                const auto& ds = cluster->get_pc(m_points);
                const auto x = column<double>(ds, m_points, "x"), y = column<double>(ds, m_points, "y"), z = column<double>(ds, m_points, "z");
                const auto piece = column<int>(ds, m_points, "piece");
                for (size_t i = 0; i < x.size(); ++i) {
                    image.points.push_back({x[i], y[i], z[i]});
                    image.piece.push_back(piece[i]);
                }
            }
        }
        const auto beam = m_all ? std::set<int>(image.group.begin(), image.group.end()) : m_list;
        const auto rows = EntryPoints::find(image, beam, m_set);
        EntryPoints::store(grouping, rows, m_table, m_cut);
        const auto count = [&](int by) { return std::count_if(rows.begin(), rows.end(), [&](const auto& r) { return r.by == by; }); };
        log->debug("{} interactions: {} start at their upper end, {} at the beam's entry, {} without an image point", rows.size(), count(EntryPoints::kUpperEnd), count(EntryPoints::kBeamEntry),
                   count(EntryPoints::kNothing));
    }

  private:
    template <class T>
    static std::vector<T> column(const PointCloud::Dataset& ds, const std::string& cloud, const std::string& name)
    {
        const auto arr = ds.get(name);
        if (!arr || !arr->is_type<T>()) raise<ValueError>("ClusteringEntryPoints: \"%s\" has no column \"%s\" of the right type", cloud, name);
        const auto v = arr->elements<T>();
        return std::vector<T>(v.begin(), v.end());
    }

    std::string m_grouping{"live"}, m_points{"ia_points"}, m_pieces{"ia_pieces"}, m_table{"ia_starts"};
    EntryPoints::Settings m_set;
    std::set<int> m_list;
    bool m_all{false}, m_cut{false};
};
