// pr_ml doc 117: the external graph builder, tracks, objects and their joins (the reference's gk_gki; EgBuild.h).
// Port of flat_core.py (5b07c6ca); the reference's function or its block stands above each one.

#include "EgPrivate.h"

#include <algorithm>
#include <numeric>
#include <optional>

using namespace WireCell::Clus;
using namespace WireCell::Clus::Eg;

namespace {

    /// a dict of Python: keeps the order in which the keys came
    class PlaceOf {
      public:
        /// the value of a key that is there already stays
        void add(int node, int place)
        {
            if (m_at.emplace(node, place).second) m_order.push_back(node);
        }
        void set(int node, int place)
        {
            add(node, place);
            m_at[node] = place;
        }
        int get(int node) const
        {
            const auto it = m_at.find(node);
            return it == m_at.end() ? -1 : it->second;
        }
        const std::vector<int>& nodes() const { return m_order; }

      private:
        std::map<int, int> m_at;
        std::vector<int> m_order;
    };

    /// index of the largest finite distance among the allowed points, the first one at a tie (gk_track_part's far)
    int farthest(const std::vector<double>& d, const std::vector<char>* allowed)
    {
        int k = 0;
        double best = -INF;
        for (size_t i = 0; i < d.size(); ++i) {
            const double v = std::isfinite(d[i]) && (!allowed || (*allowed)[i]) ? d[i] : -1.0;
            if (above(v, best)) {
                best = v;
                k = static_cast<int>(i);
            }
        }
        return k;
    }

    /// the cost of the edges by the distance to the part's own middle line (gk_track_part, cost_c = 2)
    void cost_by_middle_line(Links& g, const std::vector<Vec3>& X)
    {
        const auto d0 = shortest(g, {0}).d;
        const int f0 = farthest(d0, nullptr);
        const auto dd = shortest(g, {f0}).d;
        std::vector<double> fin;
        for (double d : dd) {
            if (std::isfinite(d)) fin.push_back(d);
        }
        const double ext = dist(X[farthest(dd, nullptr)], X[f0]);
        const int nb = static_cast<int>(std::max(2.0, std::min(static_cast<double>(fin.size() / 3), (ext + tie()) / 10.0)));
        std::vector<double> qs;
        for (int k = 0; k <= nb; ++k) qs.push_back(quantile(fin, k == nb ? 1.0 : k * (1.0 / nb)));
        std::vector<Vec3> sum(nb);
        std::vector<int> num(nb, 0);
        for (size_t i = 0; i < X.size(); ++i) {
            if (!std::isfinite(dd[i])) continue;
            const int b = std::clamp(static_cast<int>(std::upper_bound(qs.begin(), qs.end(), dd[i] + tie()) - qs.begin()) - 1, 0, nb - 1);
            sum[b] = sum[b] + X[i];
            ++num[b];
        }
        Line cm;
        for (int b = 0; b < nb; ++b) {
            if (num[b]) cm.push_back(sum[b] / num[b]);
        }
        if (cm.size() < 2) return;
        const Tree t(resample(smooth(cm, 30.0), 2.0));
        std::vector<double> down;
        for (const auto& x : X) down.push_back(std::min(t.nearest(x).first, 40.0));
        for (size_t v = 0; v < g.size(); ++v) {
            for (size_t k = g.ptr()[v]; k < g.ptr()[v + 1]; ++k) {
                const int u = g.to()[k];
                g.w()[k] = (dist(X[v], X[u]) + 1e-6) * (1 + std::min(down[v], down[u]) / 5.0);
            }
        }
    }

    // gk_track_part: one connected part of a track piece.  The side routes of the reference can never act with the adopted options
    // (off_reach = 1e9 mm) and are left out: a place away from the way counts only if its node lies on the way.
    // Gives the way (empty = none) as point numbers, and adds the places on it to `on`.
    std::vector<int> track_way(const std::vector<int>& rows, const Links& all, const Event& ev, const std::vector<double>& dc,
                               const std::map<int, int>& snap_global, const Line& PL, PlaceOf& on)
    {
        Links g = all.part(rows);
        const auto X = take(ev.X, rows);
        const auto dcs = take(dc, rows);
        std::map<int, int> snap;   // place -> node of the part
        for (const auto& [v, s] : snap_global) snap[v] = static_cast<int>(std::lower_bound(rows.begin(), rows.end(), s) - rows.begin());
        if (rows.size() >= 10) cost_by_middle_line(g, X);

        const double thr = std::max(5.0, quantile(dcs, 0.4));
        std::vector<char> core(rows.size());
        int ncore = 0;
        for (size_t i = 0; i < rows.size(); ++i) {
            core[i] = dcs[i] <= thr;
            ncore += core[i];
        }
        const std::vector<char>* use = ncore >= 2 ? &core : nullptr;
        const int e0 = farthest(shortest(g, {0}).d, use);
        const auto D0 = shortest(g, {e0}).d;
        const int e1 = farthest(D0, use);
        const auto D1 = shortest(g, {e1}).d;

        // the place at an end: the nearest within 15 mm; else, within 45 mm, one whose node lies farther out than the end
        auto place_at = [&](int e, int skip, const std::vector<double>& D) {
            int best = -1;
            double val = 0;
            for (const auto& [v, s] : snap) {
                const double d = dist(X[e], PL[v]);
                if (v != skip && !above(d, 15.0) && (best < 0 || below(d, val))) {
                    best = v;
                    val = d;
                }
            }
            if (best >= 0) return best;
            for (const auto& [v, s] : snap) {
                if (v == skip || above(dist(X[e], PL[v]), 45.0) || !std::isfinite(D[s]) || below(D[s], D[e])) continue;
                if (best < 0 || above(D[s], val)) {
                    best = v;
                    val = D[s];
                }
            }
            return best;
        };
        const int v0 = place_at(e0, -1, D1), v1 = place_at(e1, v0, D0);
        const int t0 = v0 >= 0 ? snap[v0] : e0, t1 = v1 >= 0 ? snap[v1] : e1;
        if (t0 == t1) return {};
        const Routes r = shortest(g, {t0});
        if (!std::isfinite(r.d[t1])) return {};
        std::vector<int> p = walk(r.from, t1);
        std::reverse(p.begin(), p.end());

        PlaceOf vn;
        if (v0 >= 0) vn.set(t0, v0);
        if (v1 >= 0) vn.set(t1, v1);
        const Tree pt(take(X, p));
        std::vector<int> off;
        for (const auto& [v, s] : snap) {
            if (v == v0 || v == v1) continue;
            const auto [d, j] = pt.nearest(PL[v]);
            if (!above(d, 10.0)) vn.add(p[j], v);
            else off.push_back(v);
        }
        for (int v : off) {
            if (std::find(p.begin(), p.end(), snap[v]) != p.end()) vn.add(snap[v], v);
        }
        // an end without a place, and a place within 15 mm of it on the way: the way starts there
        for (int side = 0; side < 2; ++side) {
            if (side) std::reverse(p.begin(), p.end());
            if (vn.get(p[0]) < 0) {
                const auto s = arc(take(X, p));
                size_t cut = 1;
                while (cut < p.size() && vn.get(p[cut]) < 0) ++cut;
                if (cut + 1 < p.size() && !above(s[cut], 15.0)) p.erase(p.begin(), p.begin() + cut);
            }
            if (side) std::reverse(p.begin(), p.end());
        }
        for (int j : vn.nodes()) on.set(rows[j], vn.get(j));
        for (int& j : p) j = rows[j];
        return p;
    }

    // gk_split_near: the line split at its point nearest x; false when that is an end
    bool split_near(const Line& p, const Vec3& x, Vec3& y, Line& a, Line& b)
    {
        size_t k = 0;
        double best = INF, tk = 0;
        for (size_t i = 0; i + 1 < p.size(); ++i) {
            const Vec3 d = p[i + 1] - p[i];
            const double t = std::clamp(dot(x - p[i], d) / std::max(dot(d, d), 1e-12), 0.0, 1.0);
            const Vec3 q = p[i] + t * d;
            if (below(dist(q, x), best)) {
                best = dist(q, x);
                k = i;
                tk = t;
                y = q;
            }
        }
        a.assign(p.begin(), p.begin() + k + 1);
        if (tk > 1e-9) a.push_back(y);
        a.back() = y;
        b.assign(1, y);
        b.insert(b.end(), p.begin() + std::min(p.size(), tk < 0.999999999 ? k + 1 : k + 2), p.end());
        return a.size() >= 2 && b.size() >= 2 && length(a) > 1e-6 && length(b) > 1e-6;
    }

    /// a point about 20 mm (or `mm`) before the end of a line, by arc length
    Vec3 before_end(const Line& p, const std::vector<double>& c, bool at_end, double mm)
    {
        if (at_end) {
            const int k = static_cast<int>(std::upper_bound(c.begin(), c.end(), c.back() - std::min(mm, c.back()) + tie()) - c.begin()) - 1;
            return p[std::min<size_t>(std::max(k, 0), p.size() - 1)];
        }
        const size_t k = std::lower_bound(c.begin(), c.end(), std::min(mm, c.back()) - tie()) - c.begin();
        return p[std::min(k, p.size() - 1)];
    }

    struct FreeEnd {
        size_t seg;
        bool at_end;
        Vec3 x, u;   // the end and its outward direction
    };
    Tree all_ends(const std::vector<Segment>& segs)
    {
        std::vector<Vec3> e;
        for (const auto& s : segs) {
            e.push_back(s.P.front());
            e.push_back(s.P.back());
        }
        return Tree(e);
    }
    /// ends without a place that stand alone (no other end within 1 mm).  bridge[i]: this segment is left out, and so are those under 2 mm
    std::vector<FreeEnd> free_ends(const std::vector<Segment>& segs, const std::vector<char>* bridge)
    {
        const Tree te = all_ends(segs);
        std::vector<FreeEnd> out;
        for (size_t i = 0; i < segs.size(); ++i) {
            const auto& P = segs[i].P;
            const auto c = arc(P);
            if (bridge && ((*bridge)[i] || c.back() < 2.0)) continue;
            for (bool at_end : {false, true}) {
                const Vec3 x = at_end ? P.back() : P.front();
                if ((at_end ? segs[i].v1 : segs[i].v0) >= 0 || te.ball(x, 1.0).size() > 1) continue;
                const Vec3 u = x - before_end(P, c, at_end, 20.0);
                const double nu = norm(u);
                if (nu > 1e-6) out.push_back({i, at_end, x, u / nu});
            }
        }
        return out;
    }
    struct Pair {
        double g;
        int a, b;
        bool operator<(const Pair& o) const { return std::tie(g, a, b) < std::tie(o.g, o.a, o.b); }
    };
    bool facing(const FreeEnd& a, const FreeEnd& b, double g)
    {
        const Vec3 w = b.x - a.x;
        return g > 1e-6 && g <= 30 && dot(a.u, w) / g >= 0.5 && dot(b.u, -1.0 * w) / g >= 0.5;
    }

    // ---- the blocks of gk_gki, in its order

    // a segment that lies along a longer one of its piece (90 % within 6 mm) goes, if it has no place at its ends
    void drop_doubles(std::vector<Segment>& out)
    {
        if (out.size() < 2) return;
        std::vector<Line> S;
        std::vector<double> L;
        for (const auto& s : out) {
            S.push_back(resample(s.P, 2.0));
            L.push_back(arc(s.P).back());
        }
        std::vector<size_t> order(out.size());
        std::iota(order.begin(), order.end(), 0);
        std::stable_sort(order.begin(), order.end(), [&](size_t i, size_t j) { return L[i] < L[j]; });
        std::vector<char> drop(out.size(), 0);
        for (size_t i : order) {
            if (out[i].v0 >= 0 || out[i].v1 >= 0) continue;
            Line oth;
            for (size_t j = 0; j < out.size(); ++j) {
                if (j != i && !drop[j] && out[j].piece == out[i].piece && above(L[j], L[i])) append(oth, S[j]);
            }
            if (oth.empty()) continue;
            const Tree t(oth);
            int near = 0;
            for (const auto& x : S[i]) near += !above(t.nearest(x).first, 6);
            if (static_cast<double>(near) / S[i].size() >= 0.9) drop[i] = 1;
        }
        std::vector<Segment> keep;
        for (size_t i = 0; i < out.size(); ++i) {
            if (!drop[i]) keep.push_back(std::move(out[i]));
        }
        out = std::move(keep);
    }

    // a free end is tied to a used place within 15 mm, beyond 5 mm only if it points there
    void tie_to_places(std::vector<Segment>& out, const std::map<int, int>& used, const Line& VP)
    {
        std::vector<int> uv;
        for (const auto& [v, n] : used) {
            if (n >= 1) uv.push_back(v);
        }
        if (uv.empty() || out.empty()) return;
        const Tree tu(take(VP, uv)), te = all_ends(out);
        for (auto& s : out) {
            for (bool at_end : {false, true}) {
                auto& P = s.P;
                const Vec3 x = at_end ? P.back() : P.front();
                int& key = at_end ? s.v1 : s.v0;
                if (key >= 0 || te.ball(x, 1.0).size() > 1) continue;
                const auto [d, j] = tu.nearest(x);
                if (above(d, 15)) continue;
                const Vec3 u = x - before_end(P, arc(P), at_end, 20.0), w = VP[uv[j]] - x;
                const double nu = norm(u);
                if (d > 5.0 && (nu < 1e-6 || dot(u, w) / (nu * d) < 0.5)) continue;
                P.insert(at_end ? P.end() : P.begin(), VP[uv[j]]);
                key = uv[j];
            }
        }
    }

    // two free ends of one piece that face each other across at most 30 mm: a straight bridge between them
    void bridge_holes(std::vector<Segment>& out, std::vector<char>& bridge)
    {
        const auto fe = free_ends(out, nullptr);
        std::vector<Pair> cand;
        for (size_t a = 0; a < fe.size(); ++a) {
            for (size_t b = a + 1; b < fe.size(); ++b) {
                if (fe[a].seg == fe[b].seg || out[fe[a].seg].piece != out[fe[b].seg].piece) continue;
                const double g = dist(fe[a].x, fe[b].x);
                if (facing(fe[a], fe[b], g)) cand.push_back({g, static_cast<int>(a), static_cast<int>(b)});
            }
        }
        std::sort(cand.begin(), cand.end());
        std::vector<char> done(fe.size(), 0);
        for (const auto& c : cand) {
            if (done[c.a] || done[c.b]) continue;
            done[c.a] = done[c.b] = 1;
            const Vec3 xa = fe[c.a].x, xb = fe[c.b].x;
            const int n = std::max(2, static_cast<int>(std::ceil(c.g / 2.0)) + 1);
            Segment s;
            s.track = true;
            s.piece = out[fe[c.a].seg].piece;
            for (int k = 0; k < n; ++k) s.P.push_back(xa + (k == n - 1 ? 1.0 : k * (1.0 / (n - 1))) * (xb - xa));
            out.push_back(std::move(s));
            bridge.push_back(1);
        }
    }

    // two free ends, also of two pieces, that face each other (30 mm) or run against each other (20 mm) meet halfway
    void tie_free_ends(std::vector<Segment>& out, const std::vector<char>& bridge)
    {
        const auto fe = free_ends(out, &bridge);
        if (fe.size() < 2) return;
        std::vector<Vec3> x;
        for (const auto& f : fe) x.push_back(f.x);
        std::vector<Pair> cand;
        for (const auto& [a, b] : Tree(x).pairs(30.0)) {
            if (fe[a].seg == fe[b].seg) continue;
            const double g = dist(fe[a].x, fe[b].x);
            if (facing(fe[a], fe[b], g) || (g <= 20 && dot(fe[a].u, fe[b].u) <= -0.5)) cand.push_back({g, a, b});
        }
        std::sort(cand.begin(), cand.end());
        std::vector<char> done(fe.size(), 0);
        for (const auto& c : cand) {
            if (done[c.a] || done[c.b]) continue;
            done[c.a] = done[c.b] = 1;
            const Vec3 V = 0.5 * (fe[c.a].x + fe[c.b].x);
            for (int f : {c.a, c.b}) {
                Line& P = out[fe[f].seg].P;
                if (!fe[f].at_end) std::reverse(P.begin(), P.end());
                while (P.size() > 1 && dot(P.back() - V, fe[f].u) > 0) P.pop_back();
                const Vec3 last = P.back();
                const double d = dist(V, last);
                if (d > 1e-6) {
                    const int m = std::max(1, static_cast<int>(std::ceil(d / 2.0)));
                    for (int k = 1; k <= m; ++k) P.push_back(last + (static_cast<double>(k) / m) * (V - last));
                }
                if (!fe[f].at_end) std::reverse(P.begin(), P.end());
            }
        }
    }

    // gj_odir: the outward direction over the last 15 mm; false for a line without length
    bool outward15(const Line& p, bool at_end, Vec3& u)
    {
        u = (at_end ? p.back() : p.front()) - before_end(p, arc(p), at_end, 15.0);
        const double n = norm(u);
        if (!(n > 1e-6)) return false;
        u = u / n;
        return true;
    }

    // gj_tmerge: two track segments whose free ends meet (0.5 mm), alone, within 30 degrees of a straight line become one
    void merge_tracks(std::vector<Segment>& out)
    {
        const double ca = std::cos(150.0 * M_PI / 180.0);
        while (out.size() >= 1) {
            std::vector<Vec3> x;
            for (const auto& s : out) {
                x.push_back(s.P.front());
                x.push_back(s.P.back());
            }
            const Tree T(x);
            bool found = false;
            for (const auto& [a, b] : T.pairs(0.5)) {
                const size_t i = a / 2, j = b / 2;
                const bool ea = a % 2, eb = b % 2;
                if (i == j || (ea ? out[i].v1 : out[i].v0) >= 0 || (eb ? out[j].v1 : out[j].v0) >= 0 || T.ball(x[a], 1.0).size() != 2) continue;
                Vec3 da, db;
                if (!outward15(out[i].P, ea, da) || !outward15(out[j].P, eb, db) || dot(da, db) >= ca) continue;
                Segment s = out[i];
                Line pb = out[j].P;
                if (!ea) std::reverse(s.P.begin(), s.P.end());
                if (eb) std::reverse(pb.begin(), pb.end());
                s.P.insert(s.P.end(), pb.begin() + 1, pb.end());
                s.v0 = ea ? out[i].v0 : out[i].v1;
                s.v1 = eb ? out[j].v0 : out[j].v1;
                out.erase(out.begin() + std::max(i, j));
                out.erase(out.begin() + std::min(i, j));
                out.push_back(std::move(s));
                found = true;
                break;
            }
            if (!found) break;
        }
    }

    // bd_add_back for one part of an object piece without a place: a path that starts at a track within 15 mm, or at the part's own end
    void add_object(const std::vector<int>& rows, Type t, int piece, const Event& ev, const std::vector<double>& near_place, const Tree& tt,
                    const Line& tpts, std::vector<Segment>& osegs, std::vector<Vec3>& clumps)
    {
        const auto X = take(ev.X, rows);
        const auto q = take(ev.q, rows);
        Vec3 c;
        for (const auto& x : X) c = c + x;
        c = c / static_cast<double>(X.size());
        auto far_from = [&](const Vec3& y) {
            std::vector<double> d;
            for (const auto& x : X) d.push_back(dist(x, y));
            return argmax(d);
        };
        const size_t e0 = far_from(c), e1 = far_from(X[e0]);
        const double ext = dist(X[e0], X[e1]);
        std::optional<Vec3> V;   // the point of the track
        Vec3 start;
        if (!tt.empty()) {
            double best = INF;
            size_t k = 0, j = 0;
            for (size_t i = 0; i < X.size(); ++i) {
                const auto [d, m] = tt.nearest(X[i]);
                if (below(d, best)) {
                    best = d;
                    k = i;
                    j = m;
                }
            }
            if (!above(best, R_ATT)) {
                V = tpts[j];
                start = X[k];
            }
        }
        Line path;
        if (t == STUB || t == DELTA || t == MICHEL) {
            if (!below(ext, L_SEG) && V) path = slab_path(X, q, start, X[far_from(start)], 1e9, 0);
            else if (!below(ext, L_SEG) && t != MICHEL) path = slab_path(X, q, X[e0], X[e1], 1e9, 0);
        }
        else if (rows.size() >= 20 && !below(ext, 30.0)) {   // a shower, or a piece of low energy
            if (!V) start = !below(near_place[rows[e0]], near_place[rows[e1]]) ? X[e0] : X[e1];
            std::vector<char> near;
            int n = 0;
            for (const auto& x : X) {
                near.push_back(!above(dist(x, start), TRUNK));
                n += near.back();
            }
            if (n >= 3) path = slab_path(X, q, start, weighted_mean(X, q, near), TRUNK, 0);
        }
        if (path.size() < 2) {
            append(clumps, clump_centres(X, q));
            return;
        }
        if (V && dist(*V, path[0]) > 0.5) path.insert(path.begin(), *V);
        const auto d = to_line(X, path);
        std::vector<Vec3> rest;
        std::vector<double> qr;
        for (size_t i = 0; i < X.size(); ++i) {
            if (above(d[i], R_OWN)) {
                rest.push_back(X[i]);
                qr.push_back(q[i]);
            }
        }
        append(clumps, clump_centres(rest, qr));
        Segment s;
        s.P = std::move(path);
        s.kind = t;
        s.piece = piece;
        osegs.push_back(std::move(s));
    }

}  // namespace

// gk_gki
Graph Eg::first_graph(const Event& ev, const Places& places, const Pieces& pc)
{
    const auto& X = ev.X;
    const Line& PL = places.p;
    const size_t n = X.size();
    const auto tp = point_types(pc);
    std::vector<double> dc(n);
    for (size_t i = 0; i < n; ++i) dc[i] = std::min(static_cast<double>(ev.away[i]) * 40.0, 40.0);
    Graph G;

    // ---- the connected parts of the track pieces
    auto trk = [&](int i) { return ev.in[i] && tp[i] == TRACK; };
    Links A;
    {
        const Cost c = edge_cost(ev);
        std::vector<int> a, b;
        std::vector<double> w;
        for (size_t k = 0; k < c.a.size(); ++k) {
            if (trk(c.a[k]) && trk(c.b[k]) && pc.of[c.a[k]] == pc.of[c.b[k]]) {
                a.push_back(c.a[k]);
                b.push_back(c.b[k]);
                w.push_back(c.w[k]);
            }
        }
        A = Links(n, a, b, w);
    }
    int nlab = 0;
    const auto lab = components(A, &nlab);
    std::vector<std::vector<int>> parts(nlab);
    std::vector<int> rt;
    for (size_t i = 0; i < n; ++i) {
        if (!trk(static_cast<int>(i))) continue;
        parts[lab[i]].push_back(static_cast<int>(i));
        rt.push_back(static_cast<int>(i));
    }
    // part -> {place: its node}: the nearest point within 10 mm, among those near the track line where there are any
    std::map<int, std::map<int, int>> inc;
    {
        const Tree tt(take(X, rt));
        for (size_t v = 0; v < PL.size(); ++v) {
            std::map<int, std::vector<int>> by;
            for (int k : tt.ball(PL[v], 10.0)) by[lab[rt[k]]].push_back(rt[k]);
            for (const auto& [u, cnd] : by) {
                const bool core = std::any_of(cnd.begin(), cnd.end(), [&](int i) { return dc[i] <= 5.0; });
                int best = -1;
                for (int i : cnd) {
                    if (core && !(dc[i] <= 5.0)) continue;
                    if (best < 0 || below(dist(X[i], PL[v]), dist(X[best], PL[v]))) best = i;
                }
                inc[u][static_cast<int>(v)] = best;
            }
        }
    }
    struct Way {
        std::vector<int> nodes;
        int piece;
    };
    std::vector<Way> ways;
    std::vector<std::vector<int>> small;
    PlaceOf vn;   // node -> place
    for (int u = 0; u < nlab; ++u) {
        const auto& rows = parts[u];
        if (rows.empty()) continue;
        std::vector<int> p;
        if (static_cast<int>(rows.size()) >= NMIN) p = track_way(rows, A, ev, dc, inc[u], PL, vn);
        if (p.empty()) small.push_back(rows);
        else ways.push_back({std::move(p), pc.of[rows[0]]});
    }
    std::set<int> ends;
    for (const auto& w : ways) {
        ends.insert(w.nodes.front());
        ends.insert(w.nodes.back());
    }
    std::map<int, int> used;   // place -> how many segments use it
    for (int x : ends) {
        if (vn.get(x) >= 0) ++used[vn.get(x)];
    }
    std::set<int> at_track;   // places at an end of a track
    for (const auto& [v, k] : used) at_track.insert(v);

    // ---- objects that lie at a place
    std::map<int, std::vector<int>> pinc;   // point of an object -> places within 10 mm
    std::vector<double> near_place(n, 0.0);
    {
        std::vector<int> rn;
        for (size_t i = 0; i < n; ++i) {
            if (ev.in[i] && tp[i] > TRACK) rn.push_back(static_cast<int>(i));
        }
        const Tree tn(take(X, rn));
        std::map<int, std::set<int>> of_piece;
        for (size_t v = 0; v < PL.size(); ++v) {
            for (int k : tn.ball(PL[v], 10.0)) {
                pinc[rn[k]].push_back(static_cast<int>(v));
                of_piece[pc.of[rn[k]]].insert(static_cast<int>(v));
            }
        }
        std::map<int, Tree> trees;
        for (const auto& [p, vs] : of_piece) trees.emplace(p, Tree(take(PL, std::vector<int>(vs.begin(), vs.end()))));
        for (int r : rn) {
            const auto it = trees.find(pc.of[r]);
            if (it != trees.end()) near_place[r] = -it->second.nearest(X[r]).first;
        }
    }
    struct Later {
        std::vector<int> rows;
        Type t;
        int piece;
    };
    std::vector<Segment> osegs;
    std::vector<Later> later;
    for (const auto& rows : units(ev, pc, tp)) {
        const Type t = tp[rows[0]];
        const int piece = pc.of[rows[0]];
        const auto Xu = take(X, rows);
        const auto qu = take(ev.q, rows);
        if (rows.size() < 2) {
            append(G.clumps, Xu);
            continue;
        }
        Vec3 cen;
        for (const auto& x : Xu) cen = cen + x;
        cen = cen / static_cast<double>(Xu.size());
        auto far_from = [&](const Vec3& y) {
            std::vector<double> d;
            for (const auto& x : Xu) d.push_back(dist(x, y));
            return argmax(d);
        };
        const size_t e0 = far_from(cen), e1 = far_from(Xu[e0]);
        const double ext = dist(Xu[e0], Xu[e1]);
        std::set<int> vs;
        for (int r : rows) {
            const auto it = pinc.find(r);
            if (it != pinc.end()) vs.insert(it->second.begin(), it->second.end());
        }
        Line path;
        int v = -1;
        if (!vs.empty() && (t == STUB || t == DELTA || t == MICHEL) && !below(ext, L_SEG)) {
            std::tuple<bool, double> best;
            for (int w : vs) {   // a place at a track first, then the nearest
                double d = INF;
                for (const auto& x : Xu) d = std::min(d, dist(x, PL[w]));
                const std::tuple<bool, double> key{!at_track.count(w), d};
                if (v < 0 || key < best) {
                    v = w;
                    best = key;
                }
            }
            path = slab_path(Xu, qu, PL[v], Xu[far_from(PL[v])], INF, 24);
        }
        else if (!vs.empty() && t == SHOWER && rows.size() >= 20 && !below(ext, 30.0)) {
            std::tuple<bool, double, double, int> best;
            for (int w : vs) {   // be_bsc_pick, the start rule S1: a place at a track, then the highest score, then the nearest to an end
                const std::tuple<bool, double, double, int> key{!at_track.count(w), -places.score[w], std::min(dist(Xu[e0], PL[w]), dist(Xu[e1], PL[w])), w};
                if (v < 0 || key < best) {
                    v = w;
                    best = key;
                }
            }
            path = trunk_path(Xu, qu, PL[v]);
        }
        if (path.size() < 2) {
            later.push_back({rows, t, piece});
            continue;
        }
        ++used[v];
        const auto d = to_line(Xu, path);
        std::vector<Vec3> rest;
        std::vector<double> qr;
        for (size_t i = 0; i < Xu.size(); ++i) {
            if (above(d[i], R_OWN)) {
                rest.push_back(Xu[i]);
                qr.push_back(qu[i]);
            }
        }
        append(G.clumps, clump_centres(rest, qr));
        Segment s;
        s.P = std::move(path);
        s.kind = t;
        s.piece = piece;
        s.v0 = v;
        osegs.push_back(std::move(s));
    }

    // ---- places on a way: a cut there; a place that only objects use cuts softly, once, at the way's nearest point
    auto n_used = [&](int v) {
        const auto it = used.find(v);
        return it == used.end() ? 0 : it->second;
    };
    std::map<int, std::pair<double, int>> best;   // place -> the nearest of its nodes
    for (int x : vn.nodes()) {
        const int v = vn.get(x);
        if (ends.count(x) || at_track.count(v) || n_used(v) < 1) continue;
        const double d = dist(X[x], PL[v]);
        const auto it = best.find(v);
        if (it == best.end() || below(d, it->second.first)) best[v] = {d, x};
    }
    std::set<int> br = ends;
    std::map<int, int> soft;   // node -> place
    for (int x : vn.nodes()) {
        const int v = vn.get(x);
        if (ends.count(x)) continue;
        if (!at_track.count(v) && n_used(v) >= 1) {
            if (best.at(v).second == x) soft[x] = v;
        }
        else br.insert(x);
    }
    Line VP = PL;
    std::vector<Segment> out;
    for (const auto& w : ways) {
        std::vector<std::vector<int>> cuts;
        std::vector<int> cur{w.nodes[0]};
        for (size_t i = 1; i < w.nodes.size(); ++i) {
            cur.push_back(w.nodes[i]);
            if (br.count(w.nodes[i])) {
                cuts.push_back(cur);
                cur.assign(1, w.nodes[i]);
            }
        }
        if (cur.size() >= 2) cuts.push_back(cur);
        for (const auto& nodes : cuts) {
            const int v0 = br.count(nodes.front()) ? vn.get(nodes.front()) : -1, v1 = br.count(nodes.back()) ? vn.get(nodes.back()) : -1;
            Line P = poly(X, nodes, v0 >= 0 ? &PL[v0] : nullptr, v1 >= 0 ? &PL[v1] : nullptr);
            auto add = [&](const Line& p, int a, int b) {
                if (p.size() < 2 || !(length(p) > 1e-6)) return;
                Segment s;
                s.P = p;
                s.track = true;
                s.piece = w.piece;
                s.v0 = a;
                s.v1 = b;
                out.push_back(std::move(s));
            };
            int va = v0;
            for (size_t i = 1; i + 1 < nodes.size(); ++i) {
                const auto it = soft.find(nodes[i]);
                if (it == soft.end()) continue;
                Vec3 y;
                Line a, b;
                if (!split_near(P, PL[it->second], y, a, b)) continue;
                VP[it->second] = y;
                add(a, va, it->second);
                P = b;
                va = it->second;
            }
            add(P, va, v1);
        }
    }
    // objects follow a place that moved onto the track
    for (auto& s : osegs) {
        if (s.v0 < 0 || VP[s.v0] == PL[s.v0]) continue;
        if (dist(s.P[0], PL[s.v0]) <= 1e-6 && s.P.size() >= 2) s.P[0] = VP[s.v0];
        else s.P = with_start(s.P, VP[s.v0]);
    }

    drop_doubles(out);
    tie_to_places(out, used, VP);
    std::vector<char> bridge(out.size(), 0);
    bridge_holes(out, bridge);
    tie_free_ends(out, bridge);

    // ---- objects without a place, and what is left over
    Line tpts;
    for (const auto& s : out) append(tpts, resample(s.P, 2.0));
    const Tree tt(tpts);
    for (const auto& l : later) add_object(l.rows, l.t, l.piece, ev, near_place, tt, tpts, osegs, G.clumps);
    std::vector<char> is_small(n, 0);
    for (const auto& rows : small) {
        append(G.clumps, clump_centres(take(X, rows), take(ev.q, rows)));
        for (int r : rows) is_small[r] = 1;
    }
    std::vector<int> far;   // points of track pieces more than 20 mm from every track
    for (int r : rt) {
        if (!is_small[r] && (tt.empty() || above(tt.nearest(X[r]).first, 20))) far.push_back(r);
    }
    append(G.clumps, clump_centres(take(X, far), take(ev.q, far)));

    merge_tracks(out);
    append(out, osegs);
    G.segs = std::move(out);
    return G;
}
