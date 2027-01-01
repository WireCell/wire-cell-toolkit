#include "WireCellClus/InterImage.h"

#include "WireCellClus/Facade_Blob.h"
#include "WireCellClus/Facade_Cluster.h"
#include "WireCellClus/Facade_Grouping.h"
#include "WireCellClus/MlprPieces.h"

#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/Persist.h"
#include "WireCellUtil/Units.h"

#include <algorithm>
#include <cmath>

using namespace WireCell;
using namespace WireCell::Clus;
using InterPieces::Point3;

namespace {
    template <class T>
    std::vector<T> column(const PointCloud::Dataset& ds, const std::string& name, const std::string& cloud, size_t cluster)
    {
        const auto arr = ds.get(name);
        if (!arr) raise<ValueError>("InterImage: cloud \"%s\" of cluster %d has no column \"%s\"", cloud, cluster, name);
        if (!arr->is_type<T>()) raise<ValueError>("InterImage: column \"%s\" of \"%s\" of cluster %d has another type", name, cloud, cluster);
        const auto v = arr->elements<T>();
        return std::vector<T>(v.begin(), v.end());
    }

    Point3 point(const Json::Value& v) { return {v[0].asDouble(), v[1].asDouble(), v[2].asDouble()}; }
    std::vector<int> numbers(const Json::Value& v)
    {
        std::vector<int> o;
        for (const auto& x : v) o.push_back(x.asInt());
        return o;
    }
}  // namespace

InterImage::Detector InterImage::detector(const Configuration& cfg)
{
    Detector d;
    for (const auto& v : cfg["volumes"]) {
        const int sign = get(v, "drift_sign", 0);
        if (sign != 1 && sign != -1) raise<ValueError>("InterImage: the drift sign of a volume is +1 or -1");
        const int row = d.geometry.volumes.size();
        d.geometry.volumes.push_back({get(v, "anode_x", 0.0) / units::mm, get(v, "cathode_x", 0.0) / units::mm, static_cast<double>(sign)});
        for (const auto& f : v["faces"]) {
            if (!d.volume.emplace(std::make_pair(f[0].asInt(), f[1].asInt()), row).second) {
                raise<ValueError>("InterImage: face %d of APA %d is named twice", f[1].asInt(), f[0].asInt());
            }
        }
    }
    if (d.geometry.volumes.empty() || d.volume.empty()) raise<ValueError>("InterImage: volumes with their faces are needed");
    if (!cfg["past_cathode"].isNull()) d.geometry.past_cathode = cfg["past_cathode"].asDouble() / units::mm;
    return d;
}

InterImage::Event InterImage::read(const Facade::Grouping& grouping, const Detector& detector, const Names& names)
{
    Event ev;
    auto& im = ev.image;
    const auto add = [&](int cluster, double x, const Point3& raw, double q, int wpid) {
        const WirePlaneId w(wpid);
        const auto it = detector.volume.find({w.apa(), w.face()});
        if (it == detector.volume.end()) raise<ValueError>("InterImage: face %d of APA %d is in no drift volume; event refused", w.face(), w.apa());
        im.points.push_back({Mlpr::as_recorded(raw[0] / units::mm), Mlpr::as_recorded(raw[1] / units::mm), Mlpr::as_recorded(raw[2] / units::mm)});
        im.x.push_back(x / units::mm);
        im.q.push_back(q);
        im.volume.push_back(it->second);
        ev.cluster.push_back(cluster);
        ev.wpid.push_back(wpid);
    };

    const auto& clusters = grouping.children();
    for (size_t c = 0; c < clusters.size(); ++c) {    // outside the graph
        if (clusters[c]->local_pcs().count("graph_pc")) continue;
        const size_t before = ev.cluster.size();
        for (const Facade::Blob* blob : clusters[c]->children()) {
            const auto& lpcs = blob->value().local_pcs();
            const auto it = lpcs.find("3d");
            if (it == lpcs.end() || it->second.size_major() == 0) continue;
            const auto& ds = it->second;
            // SBND data shifts each drift volume in y and z; the correction then keeps its own columns
            const bool shifted = ds.has("y_cor") && ds.has("z_cor");
            const auto xc = column<double>(ds, names.corrected_x, "3d", c), x = column<double>(ds, "x", "3d", c),
                       y = column<double>(ds, shifted ? "y_cor" : "y", "3d", c), z = column<double>(ds, shifted ? "z_cor" : "z", "3d", c);
            const double q = std::max(Mlpr::through_float(blob->charge() / std::max<int>(blob->npoints(), 1)), 0.0);
            const int wpid = blob->wpid().ident();
            for (size_t i = 0; i < x.size(); ++i) add(c, xc[i], {x[i], y[i], z[i]}, q, wpid);
        }
        if (ev.cluster.size() > before) ev.parts.emplace_back(const_cast<Facade::Cluster*>(clusters[c]), ev.cluster.size() - before);
    }
    ev.outside = ev.cluster.size();

    for (size_t c = 0; c < clusters.size(); ++c) {    // the graph's points
        const auto& lpcs = clusters[c]->local_pcs();
        const auto ig = lpcs.find("graph_pc"), im2 = lpcs.find(names.cloud);
        if (ig == lpcs.end()) continue;
        const auto& ds = ig->second;
        const size_t n = ds.size_major();
        if (n == 0) continue;
        if (im2 == lpcs.end()) raise<ValueError>("InterImage: cluster %d has graph_pc but no \"%s\"; ClusteringMlpr must run before", c, names.cloud);
        const auto x = column<double>(ds, "x", "graph_pc", c), xr = column<double>(ds, "x_raw", "graph_pc", c), y = column<double>(ds, "y", "graph_pc", c),
                   z = column<double>(ds, "z", "graph_pc", c), q = column<double>(im2->second, "q", names.cloud, c);
        const auto wpid = column<int>(ds, "wpid", "graph_pc", c);
        if (q.size() != n) raise<ValueError>("InterImage: cluster %d: %d points, but %d rows of \"%s\"", c, n, q.size(), names.cloud);
        for (size_t i = 0; i < n; ++i) add(c, x[i], {xr[i], y[i], z[i]}, q[i], wpid[i]);
        ev.parts.emplace_back(const_cast<Facade::Cluster*>(clusters[c]), n);
    }
    return ev;
}

InterPieces::Graph InterImage::read_graph(const std::string& file)
{
    const auto J = Persist::load(file);
    for (const char* key : {"clumps", "segments", "trunks", "bodies"}) {
        if (!J.isMember(key)) raise<ValueError>("InterImage: %s has no \"%s\"", file, key);
    }
    InterPieces::Graph g;
    for (const auto& c : J["clumps"]) {
        for (const auto& p : c["pts"]) g.clumps.push_back(point(p));
    }
    for (const auto& s : J["segments"]) {
        InterPieces::Line l;
        l.id = s["id"].asInt();
        l.track = s["type"].asString() == "track";
        l.ends = {s["v"][0].asInt(), s["v"][1].asInt()};
        for (const auto& p : s["pts"]) l.points.push_back(point(p));
        g.lines.push_back(std::move(l));
    }
    for (const auto& t : J["trunks"]) {
        g.trunks.push_back({t["id"].asInt(), numbers(t["segments"]), point(t["start"]), point(t["axis"]), t["found"].asBool(), t["length"].asDouble(),
                            t["to_core"].asDouble()});
    }
    for (const auto& b : J["bodies"]) {
        g.bodies.push_back({b["id"].asInt(), numbers(b["segments"]), point(b["start"]), point(b["axis"]), b["trunk"].asInt(), b["length"].asDouble(),
                            b["width"].asDouble()});
    }
    return g;
}

std::map<int, double> InterImage::read_times(const std::string& file)
{
    std::map<int, double> out;
    if (file.empty()) return out;
    const auto J = Persist::load(file);
    for (const auto& name : J.getMemberNames()) out[std::stoi(name)] = J[name].asDouble();
    return out;
}

std::map<int, InterGroups::Label> InterImage::labels(const Facade::Grouping& grouping, const Event& event, const std::map<int, double>& times)
{
    std::vector<char> has(grouping.nchildren(), 0);
    for (int c : event.cluster) has[c] = 1;
    std::map<int, InterGroups::Label> out;
    const auto& clusters = grouping.children();
    for (size_t c = 0; c < clusters.size(); ++c) {
        if (!has[c]) continue;
        const auto& cluster = *clusters[c];
        const double own = cluster.get_cluster_t0();
        if (!times.empty()) {
            const auto it = times.find(cluster.get_cluster_id());
            if (it == times.end()) raise<ValueError>("InterImage: cluster %d is not in cluster_times; event refused", cluster.get_cluster_id());
            if (own != 0.0) raise<ValueError>("InterImage: cluster_times is given, but cluster %d carries a time of its own; event refused", cluster.get_cluster_id());
            out[c] = {it->second, it->second};
            continue;
        }
        if (cluster.get_scalar<int>("no_flash", 0) == 1 || !(own > -1e11)) continue;    // the limit of ClusteringNoFlashT0
        const int flash = cluster.get_scalar<int>("matched_flash_gid", -1);
        const double t = own / units::us;
        out[c] = {t, flash >= 0 ? static_cast<double>(flash) : t};
    }
    return out;
}
