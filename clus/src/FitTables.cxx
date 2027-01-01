// See FitTables.h.  The rows are those of SbndPrMagnifyTrackingVisitor and PdvdPrMagnifyTrackingVisitor (root), read as d122_fitfeat_r1.py
// reads them: rows of a vertex left out, charge per length 0 where the fit gives no length.
#include "WireCellClus/FitTables.h"

#include "WireCellClus/Facade_Cluster.h"
#include "WireCellClus/PRGraph.h"
#include "WireCellClus/PRSegment.h"
#include "WireCellClus/PrSegmentId.h"
#include "WireCellClus/TrackFitting.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/Units.h"

#include <map>
#include <memory>
#include <string>

using namespace WireCell;
using namespace WireCell::Clus;

namespace {
    /// A column of a cluster's table as numbers; whole ones are stored as int.
    std::vector<double> column(const PointCloud::Dataset& table, const std::string& name)
    {
        const auto a = table.get(name);
        if (!a) raise<ValueError>("FitTables: a table without the column %s", name);
        std::vector<double> v;
        if (a->is_type<int>()) {
            const auto e = a->elements<int>();
            v.assign(e.begin(), e.end());
        }
        else {
            const auto e = a->elements<double>();
            v.assign(e.begin(), e.end());
        }
        return v;
    }
}  // namespace

FitValues::Tables FitValues::tables(Facade::Grouping& grouping)
{
    Tables out;
    std::vector<std::shared_ptr<TrackFitting>> fits;
    for (int i = 0;; ++i) {
        auto tf = grouping.get_track_fitting("nu" + std::to_string(i));
        if (!tf) break;
        fits.push_back(tf);
    }
    if (fits.empty()) fits.push_back(grouping.get_track_fitting());

    // Several candidates: each fit holds every cluster (pr_external_all_clusters), and the numbers of its segments are its own.  A cluster is
    // taken from the last fit that holds it: the tables on the clusters, which name segments, are written anew by every fit.
    std::map<int, const TrackFitting*> fit_of;
    for (const auto& tf : fits) {
        const auto graph = tf ? tf->get_graph() : nullptr;
        if (!graph) continue;
        for (auto [e, end] = boost::edges(*graph); e != end; ++e) {
            const auto seg = (*graph)[*e].segment;
            if (seg && seg->cluster()) fit_of[seg->cluster()->get_cluster_id()] = tf.get();
        }
    }
    std::map<int64_t, Segment> segments;
    for (const auto& tf : fits) {
        const auto graph = tf ? tf->get_graph() : nullptr;
        if (!graph) continue;
        for (auto [e, end] = boost::edges(*graph); e != end; ++e) {
            const auto seg = (*graph)[*e].segment;
            if (!seg || !seg->cluster() || seg->fits().empty() || seg->wcpts().empty()) continue;
            if (fit_of.at(seg->cluster()->get_cluster_id()) != tf.get()) continue;
            const int64_t id = pr_segment_id(seg->cluster()->get_cluster_id(), static_cast<int>(seg->get_graph_index()), true);
            if (id < 0) continue;
            auto& s = segments[id];
            if (!s.points.empty()) raise<ValueError>("FitTables: two fitted segments with the number %d", id);
            s.id = id;
            for (const auto& f : seg->fits()) {
                const double dx = f.dx / units::cm;
                s.points.push_back({f.point.x() / units::cm * 10, f.point.y() / units::cm * 10, f.point.z() / units::cm * 10});
                s.dqdx.push_back(dx > 0 ? f.dQ / dx : 0);
                s.chi2.push_back(f.reduced_chi2);
            }
        }
    }
    for (auto& s : segments) out.segments.push_back(std::move(s.second));

    for (const auto* cluster : grouping.children()) {
        if (cluster->has_pc("segment_body")) {
            const auto& t = cluster->get_pc("segment_body");
            const auto id = column(t, "segment_id"), line = column(t, "graph_segment_id"), reliable = column(t, "reliable"), trunk = column(t, "trunk_id"), order = column(t, "trunk_order"), body = column(t, "body_id");
            for (size_t i = 0; i < id.size(); ++i) out.members.push_back({static_cast<int64_t>(id[i]), int(line[i]), int(reliable[i]), int(trunk[i]), int(order[i]), int(body[i])});
        }
        if (cluster->has_pc("shower_trunk")) {
            const auto& t = cluster->get_pc("shower_trunk");
            const auto id = column(t, "trunk_id"), found = column(t, "found"), length = column(t, "length"), core = column(t, "to_core");
            std::array<std::vector<double>, 3> start, axis;
            std::array<std::vector<double>, 10> dqdx;
            for (int k = 0; k < 3; ++k) {
                start[k] = column(t, std::string("start_") + "xyz"[k]);
                axis[k] = column(t, std::string("axis_") + "xyz"[k]);
            }
            for (int k = 0; k < 10; ++k) dqdx[k] = column(t, "dqdx_" + std::to_string(k));
            for (size_t i = 0; i < id.size(); ++i) {
                Profile p;
                p.trunk = int(id[i]);
                p.found = found[i] != 0;
                p.length = length[i] * 10;
                p.to_core = core[i];
                for (int k = 0; k < 3; ++k) {
                    p.start[k] = start[k][i] * 10;
                    p.axis[k] = axis[k][i];
                }
                for (int k = 0; k < 10; ++k) p.dqdx[k] = dqdx[k][i];
                out.profiles.push_back(p);
            }
        }
    }
    return out;
}
