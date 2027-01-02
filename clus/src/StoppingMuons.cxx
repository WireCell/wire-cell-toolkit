// See StoppingMuons.h.
#include "WireCellClus/StoppingMuons.h"
#include "WireCellClus/ParticleTree.h"
#include "WireCellUtil/Exceptions.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <set>
#include <tuple>
#include <utility>

using namespace WireCell;
using namespace WireCell::Clus;
using InterPieces::Point3;
using StoppingMuons::Row;

namespace {
    constexpr double kCell = 10;    // mm

    double distance(const Point3& a, const Point3& b) { return std::sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2])); }

    // the cells of a part, as rows of the image
    struct Part {
        std::vector<size_t> rows;
        std::vector<Point3> cells;
        std::vector<char> track;    // of each cell: its piece is part of a track's line
        double q{0};
        StoppingMuons::Ends ends;
    };

    double nearest(const Part& p, const Point3& x)
    {
        double d = HUGE_VAL;
        for (const auto& c : p.cells) d = std::min(d, distance(c, x));
        return d;
    }

    // share of the steps of the straight way between the ends that hold a cell of a track's line; a step without a cell counts
    double along(const Part& p, double step)
    {
        const double length = p.ends.length;
        if (!(length > 0)) return std::count(p.track.begin(), p.track.end(), 1) ? 1 : 0;
        const int n = std::max(1, static_cast<int>(std::ceil(length / step - 1e-9)));
        const Point3 a = p.cells[p.ends.a], b = p.cells[p.ends.b];
        std::vector<char> held(n, 0);
        for (size_t i = 0; i < p.cells.size(); ++i) {
            if (!p.track[i]) continue;
            double s = 0;
            for (int k = 0; k < 3; ++k) s += (p.cells[i][k] - a[k]) * (b[k] - a[k]) / length;
            held[std::clamp(static_cast<int>(std::floor(s / (length / n))), 0, n - 1)] = 1;
        }
        return static_cast<double>(std::count(held.begin(), held.end(), 1)) / n;
    }

    const std::vector<std::pair<std::string, int Row::*>> kWhole{{"group", &Row::group}, {"muon", &Row::muon}, {"electron", &Row::electron}, {"strict", &Row::strict}, {"direct", &Row::direct}, {"stop_by", &Row::stop_by}};
    const std::vector<std::pair<std::string, double Row::*>> kNumber{{"length", &Row::length}, {"along", &Row::along}, {"face", &Row::face}, {"edge", &Row::edge}, {"gap", &Row::gap}, {"q", &Row::q},
                                                                     {"q_electron", &Row::q_electron}, {"entry_x", &Row::entry_x}, {"entry_y", &Row::entry_y}, {"entry_z", &Row::entry_z},
                                                                     {"stop_x", &Row::stop_x}, {"stop_y", &Row::stop_y}, {"stop_z", &Row::stop_z}};
    const std::vector<std::pair<std::string, double Row::*>> kMark{{"seam", &Row::seam}, {"dead", &Row::dead}, {"cathode", &Row::cathode}, {"entry_face", &Row::entry_face}};
}  // namespace

StoppingMuons::Ends StoppingMuons::ends(const std::vector<Point3>& points)
{
    Ends out;
    const size_t n = points.size();
    if (n < 2) return out;
    Point3 middle{};
    for (const auto& p : points) {
        for (int k = 0; k < 3; ++k) middle[k] += p[k] / n;
    }
    // farthest from the middle first: two points cannot be farther apart than both are from the middle
    std::vector<std::pair<double, size_t>> order;
    for (size_t i = 0; i < n; ++i) order.emplace_back(-distance(points[i], middle), i);
    std::sort(order.begin(), order.end());
    out.length = -1;
    for (size_t i = 0; i < n; ++i) {
        if (-2 * order[i].first < out.length * (1 - 1e-12)) break;
        for (size_t j = i + 1; j < n; ++j) {
            if (-order[i].first - order[j].first < out.length * (1 - 1e-12)) break;
            const size_t a = std::min(order[i].second, order[j].second), b = std::max(order[i].second, order[j].second);
            const double d = distance(points[a], points[b]);
            if (d > out.length || (d == out.length && std::tie(a, b) < std::tie(out.a, out.b))) out = {a, b, d};
        }
    }
    return out;
}

std::vector<Row> StoppingMuons::find(const std::vector<ParticleTable::Row>& tree, const Image& image, const std::map<int, Point3>& starts, const Settings& set)
{
    const size_t n = image.points.size();
    const int np = tree.size();
    if (image.raw_x.size() != n || image.volume.size() != n || image.piece.size() != n) raise<ValueError>("StoppingMuons: point arrays of different length");
    for (int k = 0; k < 3; ++k) {
        if (!(set.low[k] < set.high[k])) raise<ValueError>("StoppingMuons: the box of the active volume is empty");
    }

    // the piece that leads the part of a piece; ParticleTable::store has refused loops and parents that do not exist
    std::vector<int> lead(np);
    for (int i = 0; i < np; ++i) {
        int x = i;
        while (tree[x].link == ParticleTree::kSame && tree[x].parent >= 0) x = tree[x].parent;
        lead[i] = x;
    }
    std::vector<std::vector<size_t>> points(np);
    for (size_t i = 0; i < n; ++i) {
        const int p = image.piece[i];
        if (p < -1 || p >= np) raise<ValueError>("StoppingMuons: point %d stands in piece %d of %d", i, p, np);
        if (p < 0) continue;
        if (!set.arrivals.empty() && (image.volume[i] < 0 || size_t(image.volume[i]) >= set.arrivals.size())) raise<ValueError>("StoppingMuons: no arrivals for drift volume %d", image.volume[i]);
        if (!set.grounds.empty() && (image.volume[i] < 0 || size_t(image.volume[i]) >= set.grounds.size())) raise<ValueError>("StoppingMuons: nothing known about drift volume %d", image.volume[i]);
        points[p].push_back(i);
    }

    std::map<int, Part> parts;    // those that hang from the start, and electrons; by leading piece
    std::map<int, std::vector<int>> electrons;
    for (int i = 0; i < np; ++i) {
        if (lead[i] != i) continue;
        if (tree[i].parent == ParticleTree::kStart) parts[i];
        else if (tree[i].link == ParticleTree::kMichel && tree[i].parent >= 0) {
            const int m = lead[tree[i].parent];
            if (tree[m].parent != ParticleTree::kStart) continue;
            parts[i];
            electrons[m].push_back(i);
        }
    }
    for (int i = 0; i < np; ++i) {
        const auto it = parts.find(lead[i]);
        if (it == parts.end()) continue;
        auto& part = it->second;
        part.q += tree[i].q;
        std::set<std::array<int64_t, 3>> seen;
        for (size_t row : points[i]) {
            const auto& x = image.points[row];
            if (!seen.insert({static_cast<int64_t>(std::floor(x[0] / kCell)), static_cast<int64_t>(std::floor(x[1] / kCell)), static_cast<int64_t>(std::floor(x[2] / kCell))}).second) continue;
            part.rows.push_back(row);
            part.cells.push_back(x);
            part.track.push_back(tree[i].kind == InterPieces::kTrack);
        }
    }

    std::vector<Row> out;
    for (auto& [m, muon] : parts) {
        if (tree[m].parent != ParticleTree::kStart || muon.cells.size() < 2) continue;
        muon.ends = ends(muon.cells);
        const Point3 a = muon.cells[muon.ends.a], b = muon.cells[muon.ends.b];
        Row r;
        r.group = tree[m].group;
        r.muon = m;
        r.direct = tree[m].link == ParticleTree::kPrimary;
        r.length = muon.ends.length;
        r.along = along(muon, set.step);
        r.q = muon.q;
        const auto place = [&](bool stops_at_a) {
            const Point3 &stop = stops_at_a ? a : b, &entry = stops_at_a ? b : a;
            std::tie(r.stop_x, r.stop_y, r.stop_z) = std::tie(stop[0], stop[1], stop[2]);
            std::tie(r.entry_x, r.entry_y, r.entry_z) = std::tie(entry[0], entry[1], entry[2]);
            r.face = HUGE_VAL;
            for (int k = 0; k < 3; ++k) r.face = std::min({r.face, stop[k] - set.low[k], set.high[k] - stop[k]});
            r.edge = -1;
            if (!set.arrivals.empty()) {
                const size_t row = muon.rows[stops_at_a ? muon.ends.a : muon.ends.b];
                const auto& t = set.arrivals[image.volume[row]];
                r.edge = std::min(std::abs(image.raw_x[row] - t[0]), std::abs(image.raw_x[row] - t[1]));
            }
            if (!set.grounds.empty()) {
                const auto& g = set.grounds[image.volume[muon.rows[stops_at_a ? muon.ends.a : muon.ends.b]]];
                const StopMarks::Point2 p{stop[1], stop[2]};
                r.seam = StopMarks::nearest(p, g.seams);
                r.dead = StopMarks::nearest(p, g.dead);
                r.cathode = (g.cathode_x - stop[0]) * g.drift_sign;
                r.entry_face = HUGE_VAL;
                for (int k = 0; k < 3; ++k) r.entry_face = std::min({r.entry_face, entry[k] - set.low[k], set.high[k] - entry[k]});
            }
        };

        const auto with = electrons.find(m);
        bool any = false;
        if (with != electrons.end()) {
            for (int e : with->second) {
                const auto& electron = parts.at(e);
                if (electron.cells.empty()) continue;
                const double da = nearest(electron, a), db = nearest(electron, b);
                place(da <= db);
                r.electron = e;
                r.stop_by = kElectron;
                r.gap = std::min(da, db);
                r.q_electron = electron.q;
                r.strict = r.length >= set.length && r.gap <= set.near;
                out.push_back(r);
                any = true;
            }
        }
        if (any) continue;
        const auto start = starts.find(r.group);
        if (start == starts.end() || r.length < set.length) continue;
        place(distance(a, start->second) >= distance(b, start->second));
        r.stop_by = kFarFromStart;
        if (r.face < set.face || (r.edge >= 0 && r.edge <= set.edge)) continue;
        out.push_back(r);
    }
    std::sort(out.begin(), out.end(), [](const Row& x, const Row& y) { return std::tie(x.group, x.muon, x.electron) < std::tie(y.group, y.muon, y.electron); });
    return out;
}

void StoppingMuons::store(Facade::Grouping& grouping, const std::vector<Row>& rows, const std::string& name, bool marks)
{
    std::map<std::string, PointCloud::Array> columns;
    for (const auto& [key, member] : kWhole) {
        std::vector<int> v;
        for (const auto& r : rows) v.push_back(r.*member);
        columns.emplace(key, PointCloud::Array(v));
    }
    auto numbers = kNumber;
    if (marks) numbers.insert(numbers.end(), kMark.begin(), kMark.end());
    for (const auto& [key, member] : numbers) {
        std::vector<double> v;
        for (const auto& r : rows) v.push_back(r.*member);
        columns.emplace(key, PointCloud::Array(v));
    }
    grouping.local_pcs()[name] = PointCloud::Dataset(columns);
}

std::vector<Row> StoppingMuons::load(const Facade::Grouping& grouping, const std::string& name)
{
    if (!grouping.has_pc(name)) return {};
    const auto& pc = grouping.get_pc(name);
    std::vector<Row> rows(pc.size_major());
    const auto column = [&](const std::string& key) {
        const auto a = pc.get(key);
        if (!a) raise<ValueError>("StoppingMuons: '%s' has no column %s", name, key);
        return a;
    };
    for (const auto& [key, member] : kWhole) {
        const auto v = column(key)->elements<int>();
        for (size_t i = 0; i < rows.size(); ++i) rows[i].*member = v[i];
    }
    auto numbers = kNumber;
    if (pc.has(kMark.front().first)) numbers.insert(numbers.end(), kMark.begin(), kMark.end());
    for (const auto& [key, member] : numbers) {
        const auto v = column(key)->elements<double>();
        for (size_t i = 0; i < rows.size(); ++i) rows[i].*member = v[i];
    }
    return rows;
}
