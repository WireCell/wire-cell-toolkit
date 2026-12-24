// pr_ml doc 117: the external graph builder, the content of the graph file and the marks of the vertex fit (port stage E; EgBuild.h).
// Port of flat_core.py (5b07c6ca); the reference's function stands above each one.

#include "EgPrivate.h"

#include "WireCellUtil/Spdlog.h"   // for fmt

#include <Eigen/Dense>

#include <algorithm>
#include <optional>

using namespace WireCell::Clus;
using namespace WireCell::Clus::Eg;

namespace {

    constexpr double MERGE = 0.5, SPLIT = 1.0, OWN = 3.0, LOOP = 10.0;                    // gr_MERGE, gr_SPLIT, gr_OWN, wr_LOOP_MM
    constexpr double LEG = 30, OPEN = 15, WIDE = 60, WIDEST = 120, NEAR = 10, FAR = 50;   // vm_: mm and degrees

    // Rounding to single precision, as the reference stores its graph (ca_slim).  The volatile keeps it: GCC 12.2 at -O2 drops
    // double -> float -> double for neighbouring numbers.
    double f32(double v)
    {
        volatile float f = static_cast<float>(v);
        return static_cast<double>(f);
    }
    // numpy's round(4)
    double r4(double v) { return std::nearbyint(v * 1e4) / 1e4; }
    Vec3 r4(const Vec3& p) { return {r4(p.x), r4(p.y), r4(p.z)}; }
    Line r4(Line p)
    {
        for (auto& x : p) x = r4(x);
        return p;
    }

    // gr_clean: without points that repeat the one before; empty = fewer than two are left
    Line clean(const Line& p)
    {
        Line out;
        for (size_t i = 0; i < p.size(); ++i) {
            if (i == 0 || dist(p[i], p[i - 1]) > 1e-6) out.push_back(p[i]);
        }
        return out.size() >= 2 ? out : Line{};
    }

    // wr_cut: the line cut at fractions of its length; false if a cut lies within 0.5 mm of an end or of the cut before
    bool cut_at(const Line& q, const std::vector<double>& fr, std::vector<Line>& pieces, Line& pts)
    {
        const auto L = arc(q);
        const double tot = L.back();
        double prev = 0;
        for (double f : fr) {
            if (f * tot - prev <= MERGE) return false;
            prev = f * tot;
        }
        if (tot - prev <= MERGE) return false;
        pieces.clear();
        pts.clear();
        Vec3 start = q[0];
        size_t j0 = 0;
        for (double f : fr) {
            const double c = f * tot;
            const int k = static_cast<int>(std::upper_bound(L.begin(), L.end(), c) - L.begin()) - 1;
            const size_t i = std::min<size_t>(std::max(k, 0), q.size() - 2);
            const double u = (c - L[i]) / std::max(L[i + 1] - L[i], 1e-12);
            const Vec3 p = q[i] + u * (q[i + 1] - q[i]);
            Line x{start};
            for (size_t m = j0 + 1; m <= i; ++m) x.push_back(q[m]);
            x.push_back(p);
            pieces.push_back(clean(x));
            pts.push_back(p);
            start = p;
            j0 = i;
        }
        Line x{start};
        x.insert(x.end(), q.begin() + j0 + 1, q.end());
        pieces.push_back(clean(x));
        return std::none_of(pieces.begin(), pieces.end(), [](const Line& y) { return y.empty(); });
    }

    struct Piece {
        Line P;
        bool track;
    };

    // wr_loop_collapse: closed chains under 10 mm become one straight segment between their two farthest points.
    // Gives first segment -> the two points, and marks all segments of such chains
    std::map<size_t, std::pair<Vec3, Vec3>> small_loops(const std::vector<Piece>& segs, const std::vector<int>& vid, const Line& verts, std::vector<char>& member)
    {
        const size_t nv = verts.size();
        std::vector<int> deg(nv, 0);
        Union u(nv);
        for (size_t k = 0; k < segs.size(); ++k) {
            const int a = vid[2 * k], b = vid[2 * k + 1];
            ++deg[a];
            ++deg[b];
            const int ra = u.find(a), rb = u.find(b);
            if (ra != rb) u.join(std::max(ra, rb), std::min(ra, rb));
        }
        std::map<int, std::vector<size_t>> comp;
        for (size_t k = 0; k < segs.size(); ++k) comp[u.find(vid[2 * k])].push_back(k);
        std::map<size_t, std::pair<Vec3, Vec3>> head;
        for (const auto& [root, ks] : comp) {
            bool ring = true;
            Line P, first;
            for (size_t k : ks) {
                ring = ring && deg[vid[2 * k]] == 2 && deg[vid[2 * k + 1]] == 2;
                Line q = segs[k].P;
                q.front() = verts[vid[2 * k]];
                q.back() = verts[vid[2 * k + 1]];
                if (first.empty()) first = q;
                append(P, q);
            }
            if (!ring) continue;
            Vec3 lo = P[0], hi = P[0];
            for (const auto& p : P) {
                lo = {std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
                hi = {std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
            }
            if (std::max({hi.x - lo.x, hi.y - lo.y, hi.z - lo.z}) >= LOOP) continue;
            double far = -1;
            size_t i = 0, j = 0;
            for (size_t a = 0; a < P.size(); ++a) {
                for (size_t b = 0; b < P.size(); ++b) {
                    if (dist(P[a], P[b]) > far) {
                        far = dist(P[a], P[b]);
                        i = a;
                        j = b;
                    }
                }
            }
            if (far >= LOOP || far <= MERGE) continue;
            std::vector<Line> pieces;
            Line pts;
            if (ks.size() == 1 && !cut_at(first, {1.0 / 3, 2.0 / 3}, pieces, pts)) continue;
            head[ks[0]] = {P[std::min(i, j)], P[std::max(i, j)]};
            for (size_t k : ks) member[k] = 1;
        }
        return head;
    }

}  // namespace

// ca_slim, wr_to_graph2
Eg::File Eg::write(const Graph& g, const Event& ev)
{
    std::vector<Line> trk, obj;
    for (const auto& s : g.segs) {
        Line p;
        for (const auto& x : s.P) p.push_back({f32(x.x), f32(x.y), f32(x.z)});
        p = clean(p);
        if (!p.empty()) (s.track ? trk : obj).push_back(std::move(p));
    }
    // an object that starts within 1 mm of a track splits the track there
    for (auto& P : obj) {
        Foot f;
        size_t t = 0;
        for (size_t k = 0; k < trk.size(); ++k) {
            const Foot h = foot(trk[k], P[0]);
            if (h.d < f.d) {
                f = h;
                t = k;
            }
        }
        if (!(f.d <= SPLIT)) continue;
        const Line T = trk[t];
        const bool at_start = f.edge == 0 && f.t <= 1e-6, at_end = f.edge == T.size() - 2 && f.t >= 0.999999;
        if (at_start || at_end) {
            P[0] = at_start ? T.front() : T.back();
            continue;
        }
        Line A(T.begin(), T.begin() + f.edge + 1), B{f.p};
        A.push_back(f.p);
        B.insert(B.end(), T.begin() + f.edge + 1, T.end());
        A = clean(A);
        B = clean(B);
        if (A.empty() || B.empty()) continue;
        trk[t] = A;
        trk.push_back(B);
        if (dist(P[0], f.p) > 1e-6) P[0] = f.p;
    }
    std::vector<Piece> segs;
    for (auto& p : trk) segs.push_back({std::move(p), true});
    for (auto& p : obj) segs.push_back({std::move(p), false});

    // vertices: ends within 0.5 mm of the first one that has none yet
    Line ends, verts;
    for (const auto& s : segs) {
        ends.push_back(s.P.front());
        ends.push_back(s.P.back());
    }
    std::vector<int> vid(ends.size(), -1);
    const Tree te(ends);
    for (size_t i = 0; i < ends.size(); ++i) {
        if (vid[i] >= 0) continue;
        for (int j : te.ball(ends[i], MERGE)) {
            if (vid[j] < 0) vid[j] = static_cast<int>(verts.size());
        }
        verts.push_back(ends[i]);
    }
    std::vector<char> member(segs.size(), 0);
    const auto loops = small_loops(segs, vid, verts, member);

    std::vector<File::Seg> out, tail;
    std::map<std::pair<int, int>, int> occ;   // pair of vertices -> the one segment between them, -1 = more than one
    auto vertex = [&](const Vec3& p) {
        verts.push_back(p);
        return static_cast<int>(verts.size()) - 1;
    };
    for (size_t k = 0; k < segs.size(); ++k) {
        const bool track = segs[k].track;
        if (member[k]) {
            const auto it = loops.find(k);
            if (it == loops.end()) continue;
            const int va = vertex(it->second.first), vb = vertex(it->second.second);
            occ[{va, vb}] = static_cast<int>(out.size());
            out.push_back({va, vb, r4(Line{it->second.first, it->second.second}), track});
            continue;
        }
        const int v0 = vid[2 * k], v1 = vid[2 * k + 1];
        Line q = segs[k].P;
        q.front() = verts[v0];
        q.back() = verts[v1];
        std::vector<Line> c;
        Line m;
        if (v0 == v1) {   // a loop: three segments
            if (!cut_at(q, {1.0 / 3, 2.0 / 3}, c, m)) continue;
            const int va = vertex(m[0]), vb = vertex(m[1]);
            tail.push_back({v0, va, c[0], track});
            tail.push_back({va, vb, c[1], track});
            tail.push_back({vb, v1, c[2], track});
            continue;
        }
        const std::pair<int, int> key = std::minmax(v0, v1);
        const auto seen = occ.find(key);
        if (seen != occ.end()) {   // a second one between the same vertices: it is cut in two, or, if too short, the first one is
            if (cut_at(q, {0.5}, c, m)) {
                const int vm = vertex(m[0]);
                out.push_back({v0, vm, r4(c[0]), track});
                tail.push_back({vm, v1, c[1], track});
                continue;
            }
            const int j = seen->second;
            if (j >= 0 && cut_at(out[j].pts, {0.5}, c, m)) {
                const int vm = vertex(m[0]);
                tail.push_back({vm, out[j].v1, c[1], out[j].track});
                out[j] = {out[j].v0, vm, r4(c[0]), out[j].track};
                occ[key] = static_cast<int>(out.size());
                out.push_back({v0, v1, r4(q), track});
                continue;
            }
            occ[key] = -1;
        }
        else occ[key] = static_cast<int>(out.size());
        out.push_back({v0, v1, r4(q), track});
    }
    for (auto& s : tail) {
        s.pts = r4(s.pts);
        out.push_back(std::move(s));
    }

    // clumps: the points more than 3 mm from every segment, by the cells of the 12 mm grid that hold a centre
    File f;
    Line all;
    for (const auto& s : out) append(all, resample(s.pts, 1.0));
    const Tree ta(all);
    auto cell = [](const Vec3& p) { return std::array<long, 3>{std::lround(std::floor(p.x / GRID)), std::lround(std::floor(p.y / GRID)), std::lround(std::floor(p.z / GRID))}; };
    std::map<std::array<long, 3>, std::vector<int>> grid;
    for (size_t i = 0; i < ev.X.size(); ++i) {
        if (ev.in[i] && (ta.empty() || ta.nearest(ev.X[i]).first > OWN)) grid[cell(ev.X[i])].push_back(static_cast<int>(i));
    }
    std::set<std::array<long, 3>> seen_c;
    for (const auto& c : g.clumps) {
        const auto k = cell({f32(c.x), f32(c.y), f32(c.z)});
        const auto it = grid.find(k);
        if (seen_c.insert(k).second && it != grid.end()) f.clumps.push_back(r4(take(ev.X, it->second)));
    }

    std::map<int, int> num;   // the vertices in use, renumbered
    for (const auto& s : out) {
        num[s.v0] = 0;
        num[s.v1] = 0;
    }
    for (auto& [v, i] : num) {
        i = static_cast<int>(f.vertices.size());
        f.vertices.push_back({r4(verts[v]), {}});
    }
    for (auto& s : out) {
        s.v0 = num[s.v0];
        s.v1 = num[s.v1];
    }
    f.segments = std::move(out);
    return f;
}

namespace {

    // vm_direction: the line through the points 10 to 50 mm from the end; with fewer than three the chord
    Vec3 leaves(const Line& Q)
    {
        const auto s = arc(Q);
        Line P;
        for (size_t i = 0; i < Q.size(); ++i) {
            if (s[i] >= NEAR && s[i] <= FAR) P.push_back(Q[i]);
        }
        Vec3 v = Q.back() - Q.front();
        if (P.size() >= 3) {
            Vec3 c;
            for (const auto& p : P) c = c + p;
            c = c / static_cast<double>(P.size());
            Eigen::MatrixXd M(P.size(), 3);
            for (size_t i = 0; i < P.size(); ++i) M.row(i) << P[i].x - c.x, P[i].y - c.y, P[i].z - c.z;
            const Eigen::Vector3d a = Eigen::JacobiSVD<Eigen::MatrixXd>(M, Eigen::ComputeThinU | Eigen::ComputeThinV).matrixV().col(0);
            v = {a[0], a[1], a[2]};
            if (!(dot(v, P.back() - P.front()) >= 0)) v = -1.0 * v;
        }
        return v / std::max(norm(v), 1e-12);
    }
    double open_angle(const Vec3& u, const Vec3& v) { return std::acos(std::clamp(dot(u, v), -1.0, 1.0)) * (180.0 / M_PI); }
    // vm_fold, the widest over all pairs; 0 without a pair
    double widest(const std::vector<Vec3>& U)
    {
        double w = 0;
        for (size_t a = 0; a < U.size(); ++a) {
            for (size_t b = 0; b < a; ++b) {
                const double x = open_angle(U[a], U[b]);
                w = std::max(w, std::min(x, 180 - x));
            }
        }
        return w;
    }

}  // namespace

// vm_choose, vm_tracks, vm_mark_fit
void Eg::mark_fit(File& f)
{
    struct Leg {
        int seg;
        bool track;
        Vec3 u;
    };
    std::vector<std::vector<Leg>> at(f.vertices.size());
    std::vector<int> nseg(f.vertices.size(), 0);
    for (size_t i = 0; i < f.segments.size(); ++i) {
        const auto& s = f.segments[i];
        if (s.v0 == s.v1) continue;
        const bool longer = dist(s.pts.front(), s.pts.back()) >= LEG;
        ++nseg[s.v0];
        ++nseg[s.v1];
        if (longer) at[s.v0].push_back({static_cast<int>(i), s.track, leaves(s.pts)});
        if (longer && s.track) at[s.v1].push_back({static_cast<int>(i), true, leaves(Line(s.pts.rbegin(), s.pts.rend()))});   // an object counts at its start only
    }
    for (size_t v = 0; v < at.size(); ++v) {
        const auto& L = at[v];
        if (nseg[v] < 2 || L.size() < 2) continue;
        std::vector<Vec3> U, T;
        std::vector<int> ids;
        for (const auto& l : L) {
            U.push_back(l.u);
            if (l.track) {
                T.push_back(l.u);
                ids.push_back(l.seg);
            }
        }
        const size_t no = L.size() - T.size();
        const double w = widest(U), wt = widest(T);
        if (T.empty() || w < OPEN) continue;                                            // no track leg; legs on one line
        if (no > 0 && T.size() == 2 && open_angle(T[0], T[1]) > WIDEST) continue;       // two tracks that open by more than 120 degrees, with trunks
        if (no > 0 && T.size() > 2 && wt < OPEN) continue;                              // a through-going track with trunks
        if (L.size() < 3 && w < WIDE) continue;                                         // two legs at a small angle
        if (T.size() < 2 || wt < (T.size() >= 3 ? OPEN : WIDE)) continue;               // the tracks alone
        f.vertices[v].fit = ids;
    }
}

// hm_choose, hm_mark
void Eg::mark_hold(File& f)
{
    std::vector<std::vector<int>> at(f.vertices.size());
    for (size_t i = 0; i < f.segments.size(); ++i) {
        at[f.segments[i].v0].push_back(static_cast<int>(i));
        at[f.segments[i].v1].push_back(static_cast<int>(i));
    }
    for (size_t v = 0; v < at.size(); ++v) {
        if (at[v].size() != 1) continue;    // also a closed segment, which stands there twice
        const auto& s = f.segments[at[v][0]];
        f.vertices[v].hold = s.track && dist(s.pts.front(), s.pts.back()) >= LEG;
    }
}

// the graph file as the reference writes it: version 1, mm, four decimals
std::string Eg::to_json(const File& f)
{
    auto num = [](double v) {   // the shortest text that gives the number back, always with a point
        auto s = fmt::format("{}", v);
        return s.find_first_of(".en") == std::string::npos ? s + ".0" : s;
    };
    auto point = [&](const Vec3& p) { return "[" + num(p.x) + ", " + num(p.y) + ", " + num(p.z) + "]"; };
    auto points = [&](const Line& l) {
        std::string s;
        for (const auto& p : l) s += (s.empty() ? "" : ", ") + point(p);
        return "[" + s + "]";
    };
    auto list = [](const std::vector<int>& n) {
        std::string s;
        for (int i : n) s += (s.empty() ? "" : ", ") + std::to_string(i);
        return s;
    };
    std::string v, s, c;
    for (size_t i = 0; i < f.vertices.size(); ++i) {
        const auto& x = f.vertices[i];
        v += fmt::format("{}{{\"id\": {}, \"p\": {}", i ? ", " : "", i, point(x.p));
        if (!x.fit.empty()) v += ", \"fit\": [" + list(x.fit) + "]";
        if (x.hold) v += ", \"hold\": true";
        v += "}";
    }
    for (size_t i = 0; i < f.segments.size(); ++i) {
        const auto& x = f.segments[i];
        s += fmt::format("{}{{\"id\": {}, \"v\": [{}, {}], \"pts\": {}, \"type\": \"{}\"}}", i ? ", " : "", i, x.v0, x.v1, points(x.pts), x.track ? "track" : "object");
    }
    for (size_t i = 0; i < f.clumps.size(); ++i) c += fmt::format("{}{{\"id\": {}, \"pts\": {}, \"type\": \"clump\"}}", i ? ", " : "", i, points(f.clumps[i]));
    return "{\"version\": 1, \"units\": \"mm\", \"vertices\": [" + v + "], \"segments\": [" + s + "], \"clumps\": [" + c + "]}";
}
