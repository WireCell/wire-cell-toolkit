// See FitValues.h.  Python: d122_fitfeat_r1.py (dense, both, join, event) and d122_piecefeat_r3.py (part, holders, feats).
#include "WireCellClus/FitValues.h"
#include "WireCellUtil/Exceptions.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <tuple>

using namespace WireCell;
using namespace WireCell::Clus;
using namespace WireCell::Clus::FitValues;

namespace {
    constexpr double kStep = 2, kEnd = 30, kFarthest = 120, kSlack = 0.5;
    constexpr size_t kNear = 12;
    const double kUnknown = std::numeric_limits<double>::quiet_NaN();

    double distance(const Point3& a, const Point3& b)
    {
        const double x = a[0] - b[0], y = a[1] - b[1], z = a[2] - b[2];
        return std::sqrt(x * x + y * y + z * z);
    }
    bool finite(const Point3& p) { return std::isfinite(p[0]) && std::isfinite(p[1]) && std::isfinite(p[2]); }

    std::vector<double> arcs(const std::vector<Point3>& p)
    {
        std::vector<double> s(p.size(), 0);
        for (size_t i = 1; i < p.size(); ++i) s[i] = s[i - 1] + distance(p[i], p[i - 1]);
        return s;
    }
    /// numpy.interp for one place
    Point3 at(const std::vector<Point3>& p, const std::vector<double>& s, double x)
    {
        if (x >= s.back()) return p.back();
        if (x < s.front()) return p.front();
        const size_t j = std::upper_bound(s.begin(), s.end(), x) - s.begin() - 1;
        Point3 r;
        for (int k = 0; k < 3; ++k) r[k] = (p[j + 1][k] - p[j][k]) / (s[j + 1] - s[j]) * (x - s[j]) + p[j][k];
        return r;
    }

    /// Points along a line every 2 mm and at its own points, with their arc.
    struct Dense {
        std::vector<Point3> points;
        std::vector<double> arc;
        std::shared_ptr<InterPieces::Tree> tree;
        explicit Dense(const std::vector<Point3>& p)
        {
            if (p.size() == 1) {
                points = p;
                arc = {0};
            }
            else {
                const auto s = arcs(p);
                arc = s;
                for (int64_t i = 0; i * kStep < s.back(); ++i) arc.push_back(i * kStep);
                std::sort(arc.begin(), arc.end());
                arc.erase(std::unique(arc.begin(), arc.end()), arc.end());
                for (double x : arc) points.push_back(at(p, s, x));
            }
            tree = std::make_shared<InterPieces::Tree>(points);
        }
    };
    std::vector<Dense> densify(const std::vector<Line>& lines)
    {
        std::vector<Dense> d;
        d.reserve(lines.size());
        for (const auto& l : lines) d.emplace_back(l.points);
        return d;
    }

    double mean_distance(const std::vector<Point3>& from, const InterPieces::Tree& to)
    {
        double s = 0;
        for (const auto& p : from) s += to.nearest(p).second;
        return s / from.size();
    }

    std::map<int, size_t> line_rows(const std::vector<Line>& lines)
    {
        std::map<int, size_t> m;
        for (size_t i = 0; i < lines.size(); ++i) {
            if (!m.emplace(lines[i].id, i).second) raise<ValueError>("FitValues: line %d stands twice", lines[i].id);
            if (lines[i].points.empty()) raise<ValueError>("FitValues: line %d has no point", lines[i].id);
            for (const auto& p : lines[i].points)
                if (!finite(p)) raise<ValueError>("FitValues: a point of line %d is no number", lines[i].id);
        }
        return m;
    }

    std::vector<Match> match(const std::vector<Segment>& segments, const std::vector<Member>& members, const std::vector<Line>& lines,
                             const std::vector<Dense>& dense)
    {
        const auto row = line_rows(lines);
        for (size_t i = 0; i < segments.size(); ++i) {
            const auto& g = segments[i];
            if (i && g.id <= segments[i - 1].id) raise<ValueError>("FitValues: segments are not in the order of their ids");
            if (g.points.empty() || g.points.size() != g.dqdx.size() || g.points.size() != g.chi2.size()) raise<ValueError>("FitValues: sizes of a segment");
            for (size_t k = 0; k < g.points.size(); ++k)
                if (!finite(g.points[k]) || !std::isfinite(g.dqdx[k])) raise<ValueError>("FitValues: a fit value is no number");
        }
        std::vector<Match> found(lines.size());
        std::map<int64_t, int> table;
        for (const auto& m : members) table[m.segment] = m.line;
        std::vector<size_t> rest, open;
        for (size_t i = 0; i < segments.size(); ++i) {
            const auto t = table.find(segments[i].id);
            const auto l = t == table.end() ? row.end() : row.find(t->second);
            if (l == row.end()) {
                rest.push_back(i);
                continue;
            }
            if (found[l->second].segment >= 0) raise<ValueError>("FitValues: two segments on line %d", t->second);
            found[l->second] = {static_cast<int>(i), kTable};
        }
        for (size_t l = 0; l < lines.size(); ++l)
            if (found[l].segment < 0) open.push_back(l);
        if (rest.empty() || open.empty()) return found;

        // the candidates of a segment: the lines that hold one of the 12 nearest places of any of its points.  Places at equal distance
        // are common (lines that meet share a point), and then scipy's order decides who is the twelfth
        std::vector<Point3> places;
        std::vector<size_t> owner;
        for (size_t l : open) {
            places.insert(places.end(), dense[l].points.begin(), dense[l].points.end());
            owner.resize(places.size(), l);
        }
        const InterPieces::Tree all(places);
        const size_t k = std::min(kNear, places.size());
        std::vector<std::tuple<double, size_t, int, size_t>> pairs;    // distance, segment, line's id, line
        for (size_t i : rest) {
            std::set<size_t> near;
            for (const auto& p : segments[i].points)
                for (const auto& [j, d] : all.nearest(p, k)) near.insert(owner[j]);
            const InterPieces::Tree tree(segments[i].points);
            for (size_t l : near)
                pairs.emplace_back(mean_distance(segments[i].points, *dense[l].tree) + mean_distance(dense[l].points, tree), i, lines[l].id, l);
        }
        std::sort(pairs.begin(), pairs.end());
        std::vector<char> done(segments.size(), 0);
        for (const auto& [d, i, id, l] : pairs) {
            if (done[i] || found[l].segment >= 0 || d > kFarthest) continue;
            found[l] = {static_cast<int>(i), kDistance};
            done[i] = 1;
        }
        return found;
    }

    double median(std::vector<double> v)
    {
        for (double x : v)
            if (std::isnan(x)) return kUnknown;    // as numpy.median: the fit gives some points no chi2
        if (v.empty()) return kUnknown;
        const size_t n = v.size(), h = n / 2;
        std::nth_element(v.begin(), v.begin() + h, v.end());
        const double b = v[h];
        if (n % 2) return b;
        return (*std::max_element(v.begin(), v.begin() + h) + b) / 2;
    }
    /// numpy.percentile, linear; v sorted
    double quantile(const std::vector<double>& v, double q)
    {
        const double x = q * (v.size() - 1);
        const size_t j = std::min(static_cast<size_t>(std::floor(x)), v.size() - 1), k = std::min(j + 1, v.size() - 1);
        const double t = x - j, d = v[k] - v[j];
        return t >= 0.5 ? v[k] - d * (1 - t) : v[j] + d * t;
    }

    /// The points of a line between two places, both put in.
    std::vector<Point3> part(const std::vector<Point3>& p, double a, double b)
    {
        if (p.size() == 1) return p;
        const auto s = arcs(p);
        std::vector<double> x{a, b};
        for (double v : s)
            if (v > a && v < b) x.push_back(v);
        std::sort(x.begin(), x.end());
        x.erase(std::unique(x.begin(), x.end()), x.end());
        std::vector<Point3> r;
        for (double v : x) r.push_back(at(p, s, v));
        return r;
    }

    enum Column { nFit, lenMm, dqMed, dqA, dqB, dqIqr, chi2Med, distMed, reliable, inTrunk, order, inBody, tkHere, tkFound, tkLen, tkCore, tkAx, tkSx = tkAx + 3, tkQ1 = tkSx + 3 };
    static_assert(tkQ1 + 10 == kFitValues);
}  // namespace

const std::array<std::string, kFitValues>& FitValues::names()
{
    static const std::array<std::string, kFitValues> n{
        "n_fit",  "len_mm", "dq_med",  "dq_a",     "dq_b",      "dq_iqr",     "chi2_med", "dist_med", "reliable", "in_trunk", "order",
        "in_body", "tk_here", "tk_found", "tk_len_mm", "tk_core_mm", "tk_ax",    "tk_ay",    "tk_az",    "tk_sx",    "tk_sy",
        "tk_sz",  "tk_q1",  "tk_q2",   "tk_q3",    "tk_q4",     "tk_q5",      "tk_q6",    "tk_q7",    "tk_q8",    "tk_q9",    "tk_q10"};
    return n;
}

std::vector<Match> FitValues::match_lines(const std::vector<Segment>& segments, const std::vector<Member>& members, const std::vector<Line>& lines)
{
    line_rows(lines);
    return match(segments, members, lines, densify(lines));
}

std::vector<LineFit> FitValues::line_fits(const std::vector<Segment>& segments, const std::vector<Member>& members, const std::vector<Line>& lines)
{
    line_rows(lines);
    const auto dense = densify(lines);
    const auto found = match(segments, members, lines, dense);
    std::map<int, const Member*> member;
    for (const auto& m : members) member[m.line] = &m;
    std::vector<LineFit> out(lines.size());
    for (size_t l = 0; l < lines.size(); ++l) {
        auto& o = out[l];
        o.line = lines[l].id;
        o.how = found[l].how;
        o.length = dense[l].arc.back();
        if (const auto m = member.find(o.line); m != member.end()) {
            o.reliable = m->second->reliable;
            o.trunk = m->second->trunk;
            o.order = m->second->order;
            o.body = m->second->body;
        }
        if (found[l].segment < 0) continue;
        const auto& g = segments[found[l].segment];
        std::vector<std::pair<double, double>> where;    // arc, distance
        for (const auto& p : g.points) {
            const auto [j, d] = dense[l].tree->nearest(p);
            where.emplace_back(dense[l].arc[j], d);
        }
        std::vector<size_t> by(where.size());
        std::iota(by.begin(), by.end(), 0);
        std::stable_sort(by.begin(), by.end(), [&](size_t a, size_t b) { return where[a].first < where[b].first; });
        for (size_t i : by) {
            o.arc.push_back(where[i].first);
            o.distance.push_back(where[i].second);
            o.dqdx.push_back(g.dqdx[i]);
            o.chi2.push_back(g.chi2[i]);
        }
    }
    return out;
}

Values FitValues::piece_values(const std::vector<Part>& parts, const std::vector<LineFit>& fits, const std::vector<Profile>& profiles,
                               const std::vector<Line>& lines, const std::vector<Trunk>& trunks)
{
    const auto row = line_rows(lines);
    if (fits.size() != lines.size()) raise<ValueError>("FitValues: one fit per line");
    for (size_t l = 0; l < lines.size(); ++l)
        if (fits[l].line != lines[l].id) raise<ValueError>("FitValues: fits and lines in another order");
    std::map<int, const Profile*> profile;
    for (const auto& p : profiles) profile[p.trunk] = &p;
    std::map<int, std::vector<int>> on;    // pieces of a line
    Values out;
    std::array<float, kFitValues> none;
    none.fill(static_cast<float>(kUnknown));
    out.pieces.assign(parts.size(), none);

    for (size_t u = 0; u < parts.size(); ++u) {
        if (parts[u].line < 0) continue;
        const auto r = row.find(parts[u].line);
        if (r == row.end()) raise<ValueError>("FitValues: a piece on line %d, which does not exist", parts[u].line);
        on[parts[u].line].push_back(u);
        const double a = parts[u].arc[0], b = parts[u].arc[1];
        if (!std::isfinite(a) || !std::isfinite(b) || b < a) raise<ValueError>("FitValues: the range of a piece");
        const auto& f = fits[r->second];
        auto& x = out.pieces[u];
        std::vector<double> q, qa, qb, chi, dist;
        for (size_t i = 0; i < f.arc.size(); ++i) {
            const double s = f.arc[i];
            if (s < a - kSlack || s > b + kSlack) continue;
            q.push_back(f.dqdx[i]);
            if (s <= a + kEnd) qa.push_back(f.dqdx[i]);
            if (s >= b - kEnd) qb.push_back(f.dqdx[i]);
            chi.push_back(f.chi2[i]);
            dist.push_back(f.distance[i]);
        }
        x[nFit] = q.size();
        x[lenMm] = b - a;
        if (!q.empty()) {
            x[dqMed] = median(q);
            x[dqA] = median(qa);
            x[dqB] = median(qb);
            std::sort(q.begin(), q.end());
            x[dqIqr] = quantile(q, 0.75) - quantile(q, 0.25);
            x[chi2Med] = median(chi);
            x[distMed] = median(dist);
        }
        x[reliable] = f.reliable >= 0 ? f.reliable : kUnknown;
        x[inTrunk] = f.trunk >= 0;
        x[order] = f.order >= 0 ? f.order : kUnknown;
        x[inBody] = f.body >= 0;
        x[tkHere] = 0;
    }

    out.trunk_piece.assign(trunks.size(), -1);
    for (size_t k = 0; k < trunks.size(); ++k) {
        const auto& t = trunks[k];
        // the piece that holds the start: of those on the trunk's lines the nearest one, then the one with the smaller number
        std::pair<double, int> best{std::numeric_limits<double>::infinity(), -1};
        for (int id : std::set<int>(t.lines.begin(), t.lines.end())) {
            const auto o = on.find(id);
            if (o == on.end()) continue;
            for (int u : o->second) {
                double d = std::numeric_limits<double>::infinity();
                for (const auto& p : part(lines[row.at(id)].points, parts[u].arc[0], parts[u].arc[1])) d = std::min(d, distance(p, t.start));
                best = best.second < 0 ? std::make_pair(d, u) : std::min(best, std::make_pair(d, u));
            }
        }
        const int u = best.second;
        if (u < 0) continue;
        out.trunk_piece[k] = u;
        auto& x = out.pieces[u];
        if (x[tkHere] == 1 && !(t.length > x[tkLen])) continue;    // two trunks on one piece: the values of the longer one
        const auto p = profile.find(t.id);
        const bool has = p != profile.end();    // else: place, axis and length are known, no charge
        const Point3& axis = has ? p->second->axis : t.axis;
        const Point3& start = has ? p->second->start : t.start;
        const double core = has ? p->second->to_core : t.to_core;
        x[tkHere] = 1;
        x[tkFound] = has ? p->second->found : t.found;
        x[tkLen] = has ? p->second->length : t.length;
        x[tkCore] = core >= 0 ? core : kUnknown;
        for (int i = 0; i < 3; ++i) {
            x[tkAx + i] = axis[i];
            x[tkSx + i] = start[i];
        }
        for (int i = 0; i < 10; ++i) x[tkQ1 + i] = has && p->second->dqdx[i] > 0 ? p->second->dqdx[i] : kUnknown;
    }
    return out;
}
