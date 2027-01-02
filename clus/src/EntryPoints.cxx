// See EntryPoints.h.
#include "WireCellClus/EntryPoints.h"
#include "WireCellClus/MlprInput.h"
#include "WireCellClus/StoppingMuons.h"
#include "WireCellUtil/Exceptions.h"

#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <utility>

using namespace WireCell;
using namespace WireCell::Clus;
using EntryPoints::Row;
using InterPieces::Point3;

namespace {
    constexpr double kCell = 10;    // mm

    double distance2(const Point3& a, const Point3& b) { return (a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2]); }
}  // namespace

std::vector<Row> EntryPoints::find(const Image& image, const std::set<int>& beam, const Settings& set)
{
    const int np = image.group.size();
    if (image.piece.size() != image.points.size()) raise<ValueError>("EntryPoints: %d points, and the pieces of %d", image.points.size(), image.piece.size());
    if (image.kind.size() != image.group.size()) raise<ValueError>("EntryPoints: %d pieces, and the kinds of %d", np, image.kind.size());
    if (set.up < 0 || set.up > 2) raise<ValueError>("EntryPoints: up is 0, 1 or 2");

    // the cells of every piece; cells are numbered by piece, and in it by the order of the points
    std::vector<std::vector<Point3>> cells(np);
    std::vector<std::set<std::array<int64_t, 3>>> seen(np);
    for (size_t i = 0; i < image.points.size(); ++i) {
        const int p = image.piece[i];
        if (p < -1 || p >= np) raise<ValueError>("EntryPoints: point %d stands in piece %d of %d", i, p, np);
        if (p < 0) continue;
        const auto& x = image.points[i];
        if (seen[p].insert({static_cast<int64_t>(std::floor(x[0] / kCell)), static_cast<int64_t>(std::floor(x[1] / kCell)), static_cast<int64_t>(std::floor(x[2] / kCell))}).second) {
            // in 32 bits, as the stored cells of the trained chain: two pairs of ends that are equally far apart there are so here, too
            cells[p].push_back({Mlpr::through_float(x[0]), Mlpr::through_float(x[1]), Mlpr::through_float(x[2])});
        }
    }
    std::map<int, std::vector<int>> pieces;    // of every interaction, by rising number
    for (int p = 0; p < np; ++p) {
        if (image.group[p] >= 0) pieces[image.group[p]].push_back(p);
    }

    std::vector<Row> out;
    for (const auto& [group, own] : pieces) {
        std::vector<Point3> look;
        for (const bool track_only : {true, false}) {
            for (const int p : own) {
                if (track_only && image.kind[p] != InterPieces::kTrack) continue;
                look.insert(look.end(), cells[p].begin(), cells[p].end());
            }
            if (!look.empty()) break;
        }
        Row row;
        row.group = group;
        if (look.empty()) {
            out.push_back(row);
            continue;
        }
        if (beam.count(group)) {
            if (!set.beam_entry) raise<ValueError>("EntryPoints: interaction %d is the beam's, and no nominal beam entry is given", group);
            size_t best = 0;
            for (size_t i = 1; i < look.size(); ++i) {
                if (distance2(look[i], *set.beam_entry) < distance2(look[best], *set.beam_entry)) best = i;
            }
            row.by = kBeamEntry;
            row.at = look[best];
        }
        else {
            const auto ends = StoppingMuons::ends(look);    // the lower number first
            row.by = kUpperEnd;
            const bool a_up = look[ends.a][set.up] >= look[ends.b][set.up];
            row.at = a_up ? look[ends.a] : look[ends.b];
            row.other = a_up ? look[ends.b] : look[ends.a];
            row.length = ends.length;
        }
        out.push_back(row);
    }
    return out;
}

void EntryPoints::store(Facade::Grouping& grouping, const std::vector<Row>& rows, const std::string& name, bool cut_lower_end)
{
    std::map<std::string, std::vector<int>> whole;
    std::map<std::string, std::vector<double>> number;
    for (const char* k : {"group", "neutrino", "found", "finer", "by"}) whole[k];
    for (const char* k : {"x", "y", "z", "length"}) number[k];
    if (cut_lower_end) {
        whole["cut"];
        for (const char* k : {"cut_x", "cut_y", "cut_z"}) number[k];
    }
    for (const auto& r : rows) {
        whole["group"].push_back(r.group);
        whole["neutrino"].push_back(0);
        whole["found"].push_back(r.by != kNothing);
        whole["finer"].push_back(0);
        whole["by"].push_back(r.by);
        for (int k = 0; k < 3; ++k) number[std::string(1, "xyz"[k])].push_back(r.at[k]);
        number["length"].push_back(r.length);
        if (cut_lower_end) {
            whole["cut"].push_back(r.by == kUpperEnd);
            for (int k = 0; k < 3; ++k) number[std::string("cut_") + "xyz"[k]].push_back(r.other[k]);
        }
    }
    std::map<std::string, PointCloud::Array> columns;
    for (const auto& [k, v] : whole) columns.emplace(k, PointCloud::Array(v));
    for (const auto& [k, v] : number) columns.emplace(k, PointCloud::Array(v));
    grouping.local_pcs()[name] = PointCloud::Dataset(columns);
}
