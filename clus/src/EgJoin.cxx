// pr_ml doc 117: the external graph builder, the later steps (the reference's fx_fix): shower bodies, gaps, nodes, joins through points.
// Port of flat_core.py (5b07c6ca); the reference's function stands above each one.

#include "EgPrivate.h"

#include "WireCellUtil/Exceptions.h"

#include <algorithm>
#include <numeric>
#include <queue>
#include <tuple>

using namespace WireCell;
using namespace WireCell::Clus;
using namespace WireCell::Clus::Eg;

namespace {

    struct Nodes {
        std::vector<int> of;   // per end: 2 x segment, + 1 for the last point
        Line p;
        size_t size() const { return p.size(); }
    };

    // fx_end_nodes: ends within 1 mm are one node, numbered by its lowest end; its place is the mean of its ends
    Nodes end_nodes(const std::vector<Segment>& segs)
    {
        Line ep;
        for (const auto& s : segs) {
            ep.push_back(s.P.front());
            ep.push_back(s.P.back());
        }
        Nodes n;
        if (ep.empty()) return n;
        Union u(ep.size());
        for (const auto& [a, b] : Tree(ep).pairs(R_NODE)) u.join(a, b);
        std::map<int, int> num;
        std::vector<int> count;
        for (size_t i = 0; i < ep.size(); ++i) {
            const auto [it, fresh] = num.emplace(u.find(static_cast<int>(i)), static_cast<int>(num.size()));
            if (fresh) {
                n.p.push_back({});
                count.push_back(0);
            }
            n.of.push_back(it->second);
            n.p[it->second] = n.p[it->second] + ep[i];
            ++count[it->second];
        }
        for (size_t i = 0; i < n.p.size(); ++i) n.p[i] = n.p[i] / count[i];
        return n;
    }

    bool shower(const Segment& s) { return !s.track && s.kind == SHOWER; }

    // fx_shw_starts: nodes at which a shower segment starts
    std::set<int> shower_starts(const std::vector<Segment>& segs, const Nodes& n)
    {
        std::set<int> out;
        for (size_t i = 0; i < segs.size(); ++i) {
            if (shower(segs[i])) out.insert(n.of[2 * i]);
        }
        return out;
    }

    // ================================================================ shower bodies (fx_bs)

    // the points explained by a way: within 15 mm and of the way's piece, within 6 mm, or within 40 mm of the piece and within 12 mm in all three views
    // fresh: gets the points that were not explained before
    void explain(const std::vector<int>& way, const std::vector<int>& rows, const std::vector<Vec3>& X, const Tree& tree, const Event& ev,
                 const View& view, const std::vector<int>& piece, std::vector<char>& expl, std::vector<int>& fresh)
    {
        auto mark = [&](int k) {
            if (!expl[k]) fresh.push_back(k);
            expl[k] = 1;
        };
        std::set<int> wide;
        for (int v : way) {
            for (int k : tree.ball(X[v], R_EXP)) {
                if (piece[rows[k]] == piece[rows[v]]) mark(k);
            }
        }
        for (int v : way) {
            for (int k : tree.ball(X[v], 6.0)) mark(k);
        }
        for (int v : way) {
            for (int k : tree.ball(X[v], R_2DCAP)) {
                if (!expl[k]) wide.insert(k);
            }
        }
        const Tree tw(take(X, way));
        std::map<int, std::vector<int>> by;   // face -> candidates
        for (int k : wide) {
            if (piece[rows[k]] == piece[rows[way[tw.nearest(X[k]).second]]]) by[view.af[rows[k]]].push_back(k);
        }
        std::vector<int> found;
        for (const auto& [f, cand] : by) {
            std::vector<int> on;
            for (int v : way) {
                if (view.af[rows[v]] == f) on.push_back(rows[v]);
            }
            bool ok = !on.empty();
            for (int k : cand) {
                for (int p = 0; p < 3; ++p) ok = ok && view.ok[p][rows[k]];
            }
            if (!ok) continue;
            std::array<Tree, 3> t;
            for (int p = 0; p < 3; ++p) {
                std::vector<Vec3> y;
                for (int g : on) y.push_back({ev.X[g].x, view.c[p][g], 0});
                t[p] = Tree(y);
            }
            for (int k : cand) {
                bool good = true;
                for (int p = 0; p < 3 && good; ++p) good = !above(t[p].nearest({ev.X[rows[k]].x, view.c[p][rows[k]], 0}).first, R_2D);
                if (good) found.push_back(k);
            }
        }
        for (int k : found) mark(k);
    }

    // fx_explain_bs for one part of a shower: ways that explain the part's points, the seed (the trunk) first.  Each new way starts at the
    // farthest point of the largest unexplained group and runs to the ways so far, not to the guarded points near the shower's start.
    // no_start: points at which no way starts (empty = none)
    std::vector<std::vector<int>> body_ways(const std::vector<int>& rows, const Links& g, const Event& ev, const View& view, const std::vector<int>& piece,
                                            const std::vector<int>& seed, const std::vector<char>& guarded, const std::vector<char>& no_start)
    {
        const auto X = take(ev.X, rows);
        const Tree tree(X);
        const size_t c = rows.size();
        std::vector<int> p;
        for (int v : seed) p.push_back(static_cast<int>(std::lower_bound(rows.begin(), rows.end(), v) - rows.begin()));
        std::vector<char> expl(c, 0), gl(c, 0);
        bool any = false;
        for (size_t i = 0; i < c; ++i) {
            gl[i] = guarded[rows[i]];
            any = any || gl[i];
        }
        // The reference searches the whole part anew for every way.  Here only what changed is done again, with the same result: distances
        // only fall as ways are added, and only a group that lost points can fall apart.  The distance to the ways is asked for one group at a
        // time, so a group gets it for all ways added since its last turn at once, and a group that is never asked does not get it.
        Reach reach(any ? g.without(gl) : g);
        std::vector<double> near(c, INF);   // to the ways so far, as far as the point's group has seen them
        std::vector<Vec3> added;            // the points of all ways so far that count for that distance
        std::vector<int> fresh;             // points explained since the groups were last brought up to date
        struct Group {
            std::vector<int> m;             // rising
            size_t seen;                    // so many of the added points are in near
        };
        auto add = [&](const std::vector<int>& way) {
            std::vector<int> src;
            for (int v : way) {
                if (!gl[v]) src.push_back(v);
            }
            explain(way, rows, X, tree, ev, view, piece, expl, fresh);
            if (src.empty()) return;
            reach.add(src);
            for (int v : src) added.push_back(X[v]);
        };
        auto look = [&](Group& o) {
            if (o.seen == added.size()) return;
            const Tree t(std::vector<Vec3>(added.begin() + o.seen, added.end()));
            for (int i : o.m) near[i] = t.nearest_within(X[i], near[i]);
            o.seen = added.size();
        };
        std::vector<std::vector<int>> loc{p};
        std::vector<Group> groups;          // the connected ones of points that are not explained
        std::vector<int> in(c, -1);         // point -> its group
        add(p);
        // the connected groups of the nodes (rising numbers), in the order of their lowest node: components(g.part(nodes)), walked on g itself
        std::vector<int> label(c, -1), todo;   // -1: not among the nodes
        {
            std::vector<int> nodes;
            for (size_t i = 0; i < c; ++i) {
                if (!expl[i]) nodes.push_back(static_cast<int>(i));
            }
            for (int v : nodes) label[v] = 0;
            for (int s : nodes) {
                if (label[s] > 0) continue;
                groups.push_back({{}, 0});
                const int num = static_cast<int>(groups.size());   // 1, 2, ...
                label[s] = num;
                todo.push_back(s);
                while (!todo.empty()) {
                    const int v = todo.back();
                    todo.pop_back();
                    for (size_t k = g.ptr()[v]; k < g.ptr()[v + 1]; ++k) {
                        const int u = g.to()[k];
                        if (label[u] == 0) {
                            label[u] = num;
                            todo.push_back(u);
                        }
                    }
                }
            }
            for (int v : nodes) {
                groups[label[v] - 1].m.push_back(v);
                in[v] = label[v] - 1;
                label[v] = -1;
            }
            fresh.clear();
        }
        // group i lost the points gone: what is left of it, in connected groups.  Each of these touches a lost point, for the group was connected.
        // So searches start at the neighbours of the lost points and go on in turn, one point each; two that meet are one.  When all but one have
        // come to their end, the last one is the rest of the group, and nobody has to walk through it.
        std::vector<int> up;                    // search -> the search it was joined to
        std::vector<std::vector<int>> open, all;   // per search: points still to look around, and all its points
        auto root = [&](int k) {
            while (up[k] != k) k = up[k] = up[up[k]];
            return k;
        };
        auto fall_apart = [&](int i, const std::vector<int>& gone) {
            up.clear();
            open.clear();
            all.clear();
            auto inside = [&](int u) { return in[u] == i && !expl[u]; };
            for (int v : gone) {
                for (size_t k = g.ptr()[v]; k < g.ptr()[v + 1]; ++k) {
                    const int u = g.to()[k];
                    if (!inside(u) || label[u] >= 0) continue;
                    label[u] = static_cast<int>(up.size());
                    up.push_back(label[u]);
                    open.push_back({u});
                    all.push_back({u});
                }
            }
            std::vector<int> turn(up), next, listed(up.size(), -1);   // turn: the searches that are not at their end
            int lap = 0;
            while (turn.size() > 1) {
                next.clear();
                for (int k : turn) {
                    if (root(k) != k || open[k].empty()) continue;   // joined to another one, or a whole group
                    const int v = open[k].back();
                    open[k].pop_back();
                    int a = k;
                    for (size_t e = g.ptr()[v]; e < g.ptr()[v + 1]; ++e) {
                        const int u = g.to()[e];
                        if (!inside(u)) continue;
                        if (label[u] < 0) {
                            label[u] = a;
                            open[a].push_back(u);
                            all[a].push_back(u);
                            continue;
                        }
                        int b = root(label[u]);
                        if (a == b) continue;
                        if (all[a].size() < all[b].size()) std::swap(a, b);
                        up[b] = a;
                        append(open[a], open[b]);
                        append(all[a], all[b]);
                        open[b].clear();
                        all[b].clear();
                    }
                    next.push_back(a);
                }
                turn.clear();
                for (int k : next) {
                    if (root(k) != k || open[k].empty() || listed[k] == lap) continue;
                    listed[k] = lap;
                    turn.push_back(k);
                }
                ++lap;
            }
            for (const auto& a : all) {
                for (int v : a) label[v] = -1;
            }
            const int rest = turn.empty() ? -1 : turn[0];
            const size_t seen = groups[i].seen;
            for (size_t k = 0; k < all.size(); ++k) {
                if (all[k].empty() || static_cast<int>(k) == rest) continue;
                std::sort(all[k].begin(), all[k].end());
                for (int v : all[k]) in[v] = static_cast<int>(groups.size());
                groups.push_back({all[k], seen});
            }
            auto& m = groups[i].m;              // the rest keeps the group's place
            m.erase(std::remove_if(m.begin(), m.end(), [&](int v) { return !inside(v); }), m.end());
        };
        for (int round = 0; round < 400; ++round) {
            size_t big = groups.size();   // the largest group, at a tie the one with the lowest point
            for (size_t i = 0; i < groups.size(); ++i) {
                if (groups[i].m.empty()) continue;   // given up or used up
                if (big == groups.size() || groups[i].m.size() > groups[big].m.size() || (groups[i].m.size() == groups[big].m.size() && groups[i].m[0] < groups[big].m[0])) big = i;
            }
            if (big == groups.size() || static_cast<int>(groups[big].m.size()) < NMIN) break;
            look(groups[big]);
            const auto mem = groups[big].m;
            int f = -1;
            double far = -1;
            for (int m : mem) {
                if (std::isfinite(reach.d[m]) && above(near[m], far) && (no_start.empty() || !no_start[m])) {
                    far = near[m];
                    f = m;
                }
            }
            std::vector<int> q;
            if (f >= 0) {
                q = reach.walk(f);
                if (!(!below(dist(X[f], X[q.back()]), R_EXP + L_SEG))) q.clear();   // b2_branch_ok
            }
            if (q.empty()) {   // refused: the group is left as it is
                for (int m : mem) expl[m] = 1;
                groups[big].m.clear();
                continue;
            }
            add(q);
            for (int m : mem) {
                if (dist(X[m], X[f]) < 1e-6 && !expl[m]) {
                    expl[m] = 1;
                    fresh.push_back(m);
                }
            }
            std::map<int, std::vector<int>> lost;   // group -> the points it lost
            for (int v : fresh) {
                if (in[v] >= 0) lost[in[v]].push_back(v);
            }
            fresh.clear();
            for (const auto& [i, gone] : lost) fall_apart(i, gone);
            loc.push_back(std::move(q));
        }
        for (auto& w : loc) {
            for (int& v : w) v = rows[v];
        }
        return loc;
    }

    // fx_snap_seed: the part's points nearest the trunk's 2 mm samples, within 8 mm, each once
    std::vector<int> snap_seed(const Line& P, const std::vector<int>& rows, const Event& ev)
    {
        const Tree t(take(ev.X, rows));
        std::vector<int> out;
        std::set<int> seen;
        for (const auto& x : resample(P, 2.0)) {
            const auto [d, j] = t.nearest(x);
            if (!above(d, R_OWN) && seen.insert(rows[j]).second) out.push_back(rows[j]);
        }
        return out;
    }

    // fx_cut_poly: the line cut at arc lengths (rising, each inside)
    std::vector<Line> cut_line(const Line& P, const std::vector<double>& cuts)
    {
        const auto s = arc(P);
        std::vector<Line> out;
        Line cur{P[0]};
        size_t i = 1;
        for (double c : cuts) {
            while (i < P.size() && s[i] < c) cur.push_back(P[i++]);
            const size_t j = std::min(i, P.size() - 1);
            const double t = (c - s[j - 1]) / std::max(s[j] - s[j - 1], 1e-12);
            const Vec3 x = P[j - 1] + t * (P[j] - P[j - 1]);
            if (dist(x, cur.back()) > 1e-9) cur.push_back(x);
            out.push_back(cur);
            cur.assign(1, x);
        }
        for (const Vec3 last = cur.back(); i < P.size(); ++i) {
            if (dist(P[i], last) > 1e-9) cur.push_back(P[i]);   // compared with the last cut point, as in the reference
        }
        out.push_back(cur);
        out.erase(std::remove_if(out.begin(), out.end(), [](const Line& x) { return x.size() < 2; }), out.end());
        return out;
    }

    // body_follow: the true charge of a shower lies near the network's track line (Event::away), stray points of the image do not.  So in large parts
    // the detour that keeps a way near the line counts twice (its factor squared), and the half of a part's points farthest from the line starts no
    // way.  Points within 20 mm of a track may always start one: they tie the shower to the track
    const double FOLLOW_SHARE = 0.5, FOLLOW_TRACK = 20;
    Links follow_line(const Event& ev)
    {
        Cost cost = edge_cost(ev);
        for (size_t k = 0; k < cost.w.size(); ++k) cost.w[k] *= cost.w[k] / (dist(ev.X[cost.a[k]], ev.X[cost.b[k]]) + 1e-6);
        return Links(ev.X.size(), cost.a, cost.b, cost.w);
    }
    std::vector<char> off_line(const std::vector<int>& rows, const Event& ev, const Tree& tracks)
    {
        std::vector<float> away = take(ev.away, rows);
        std::sort(away.begin(), away.end());
        const float cut = away[std::min(away.size() - 1, static_cast<size_t>((1 - FOLLOW_SHARE) * away.size()))];
        std::vector<char> off(rows.size(), 0);
        for (size_t i = 0; i < rows.size(); ++i) off[i] = ev.away[rows[i]] > cut && !(tracks.nearest(ev.X[rows[i]]).first <= FOLLOW_TRACK);
        return off;
    }

    void shower_bodies(Graph& G, const Event& ev, const Places& places, const Pieces& pc, int body_any, int body_follow)
    {
        const auto tp = point_types(pc);
        const View view = view_of(ev);
        std::vector<std::vector<int>> parts;
        for (auto& u : units(ev, pc, tp)) {
            if (tp[u[0]] == SHOWER) parts.push_back(std::move(u));
        }
        const Cost cost = edge_cost(ev);
        const Links all(ev.X.size(), cost.a, cost.b, cost.w);
        const Links line = body_follow > 0 ? follow_line(ev) : Links{};
        Line on_track;
        for (size_t i = 0; i < ev.X.size() && body_follow > 0; ++i) {
            if (ev.in[i] && tp[i] == TRACK) on_track.push_back(ev.X[i]);
        }
        const Tree tracks(on_track);
        std::vector<char> taken(G.clumps.size(), 0);
        std::vector<Vec3> add_cl;
        std::vector<Segment> out;
        std::set<int> done;
        for (const auto& s : G.segs) {
            const std::vector<int>* rows_ = nullptr;
            if (shower(s) && (s.v0 >= 0 || body_any > 0) && s.P.size() >= 2) {   // a trunk: its part is the one with the most points within 8 mm
                const int least = s.v0 >= 0 ? BS_MINPTS : std::max(BS_MINPTS, body_any);
                int most = -1;
                Vec3 lo = s.P[0], hi = s.P[0];   // the trunk's box, 1 mm wider than what counts: a point outside is not near
                for (const auto& x : s.P) {
                    lo = {std::min(lo.x, x.x), std::min(lo.y, x.y), std::min(lo.z, x.z)};
                    hi = {std::max(hi.x, x.x), std::max(hi.y, x.y), std::max(hi.z, x.z)};
                }
                const double m = R_OWN + 1;
                for (const auto& u : parts) {
                    if (pc.of[u[0]] != s.piece || static_cast<int>(u.size()) < least) continue;
                    std::vector<Vec3> close;
                    for (int i : u) {
                        const Vec3& x = ev.X[i];
                        if (x.x > lo.x - m && x.x < hi.x + m && x.y > lo.y - m && x.y < hi.y + m && x.z > lo.z - m && x.z < hi.z + m) close.push_back(x);
                    }
                    int near = 0;
                    if (!close.empty()) {
                        for (double d : to_line(close, s.P)) near += !above(d, R_OWN);
                    }
                    if (near > most) {
                        most = near;
                        rows_ = &u;
                    }
                }
            }
            if (!rows_ || !done.insert(rows_->front()).second) {
                out.push_back(s);
                continue;
            }
            const auto& rows = *rows_;
            const Line& trunk = s.P;
            const auto sd = snap_seed(trunk, rows, ev);
            if (sd.size() < 2) {
                out.push_back(s);
                continue;
            }
            const auto Xu = take(ev.X, rows);
            const auto qu = take(ev.q, rows);
            // fx_arc_on: places along the trunk, by its 0.25 mm samples
            const Line fine = resample(trunk, 0.25);
            const auto sfine = arc(fine);
            const Tree tfine(fine);
            std::vector<char> guard(ev.X.size(), 0);
            const auto dtr = to_line(Xu, trunk);
            for (size_t i = 0; i < rows.size(); ++i) guard[rows[i]] = below(sfine[tfine.nearest(Xu[i]).second], BS_GUARD) && !above(dtr[i], R_OWN);
            const double Lt = arc(trunk).back();

            const bool follow = body_follow > 0 && static_cast<int>(rows.size()) >= body_follow;
            auto ways = body_ways(rows, (follow ? line : all).part(rows), ev, view, pc.of, sd, guard, follow ? off_line(rows, ev, tracks) : std::vector<char>{});
            const std::set<int> sset(sd.begin(), sd.end());
            std::vector<std::vector<int>> br;
            for (auto& w : ways) {
                if (w.size() == sd.size() && std::set<int>(w.begin(), w.end()) == sset) continue;
                if (w.size() >= 2) br.push_back(std::move(w));
            }
            // the trunk is cut where a branch leaves it
            auto key = [&](int node) { return std::round(sfine[tfine.nearest(ev.X[node]).second] * 1e6) / 1e6; };
            std::map<double, Vec3> cuts;
            for (const auto& w : br) {
                if (sset.count(w.back())) cuts.emplace(key(w.back()), fine[tfine.nearest(ev.X[w.back()]).second]);
            }
            std::vector<double> cut_s;
            for (const auto& [c, x] : cuts) {
                if (c > 1e-6 && c < Lt - 1e-6) cut_s.push_back(c);
            }
            const std::vector<Line> lines = cut_s.empty() ? std::vector<Line>{trunk} : cut_line(trunk, cut_s);
            std::vector<Line> all_lines = lines;
            for (size_t k = 0; k < lines.size(); ++k) {
                Segment t = s;
                t.P = lines[k];
                if (!cut_s.empty()) {
                    t.v0 = k == 0 ? s.v0 : -1;
                    t.v1 = -1;
                }
                out.push_back(std::move(t));
            }
            // bd_split_paths: branches are cut at each other's ends
            std::set<int> stop;
            for (const auto& w : br) {
                stop.insert(w.front());
                stop.insert(w.back());
            }
            for (const auto& w : br) {
                std::vector<int> cur{w[0]};
                for (size_t i = 1; i < w.size(); ++i) {
                    cur.push_back(w[i]);
                    if (!stop.count(w[i]) && i + 1 < w.size()) continue;
                    std::vector<int> nodes(cur.rbegin(), cur.rend());   // from the attachment outwards
                    const Vec3* x0 = nullptr;
                    if (sset.count(nodes[0])) {
                        const auto it = cuts.find(key(nodes[0]));
                        if (it != cuts.end()) x0 = &it->second;
                    }
                    Segment t;
                    t.P = poly(ev.X, nodes, x0, nullptr);
                    t.kind = SHOWER;
                    t.piece = s.piece;
                    if (t.P.size() >= 2) {
                        all_lines.push_back(t.P);
                        out.push_back(std::move(t));
                    }
                    cur.assign(1, w[i]);
                }
            }
            // the shower's old clumps (points off the trunk as it was first made) make way for those off all its lines
            const Line g = s.v0 < 0 ? trunk : s.v0 < static_cast<int>(places.p.size()) ? trunk_path(Xu, qu, places.p[s.v0]) : Line{};
            if (g.size() < 2) continue;
            auto left_over = [&](const std::vector<Line>& L) {
                Line pts;
                for (const auto& l : L) append(pts, resample(l, 1.0));
                const Tree t(pts);
                std::vector<Vec3> x;
                std::vector<double> q;
                for (size_t i = 0; i < Xu.size(); ++i) {
                    if (above(t.nearest(Xu[i]).first, R_OWN)) {
                        x.push_back(Xu[i]);
                        q.push_back(qu[i]);
                    }
                }
                return clump_centres(x, q);
            };
            std::vector<size_t> hit;
            const auto old = left_over({g});   // the same functions on the same numbers as in first_graph: equal to the last bit
            for (const auto& c : old) {
                size_t k = 0;
                while (k < G.clumps.size() && (taken[k] || !(G.clumps[k] == c))) ++k;
                if (k == G.clumps.size()) break;
                taken[k] = 1;
                hit.push_back(k);
            }
            if (hit.size() < old.size()) {
                for (size_t k : hit) taken[k] = 0;
                continue;
            }
            append(add_cl, left_over(all_lines));
        }
        std::vector<Vec3> keep;
        for (size_t k = 0; k < G.clumps.size(); ++k) {
            if (!taken[k]) keep.push_back(G.clumps[k]);
        }
        append(keep, add_cl);
        G.clumps = std::move(keep);
        G.segs = std::move(out);
    }

    // ================================================================ gaps (fx_a4)

    // objects are cut where they run more than 10 mm without a point of the graph within 6 mm; of a piece of low energy the longest segment stays
    void cut_gaps(std::vector<Segment>& segs, const Pieces& pc, const Tree& tin)
    {
        auto type = [&](const Segment& s) { return s.piece >= 0 && s.piece < static_cast<int>(pc.type.size()) ? pc.type[s.piece] : NONE; };
        std::vector<Segment> out;
        for (const auto& s : segs) {
            const Type t = type(s);
            const Line P = (t == DELTA || t == MICHEL || t == SHOWER || t == LE) && !tin.empty() ? resample(s.P, 1.0) : Line{};
            if (P.size() < 2) {
                out.push_back(s);
                continue;
            }
            const auto c = arc(P);
            std::vector<char> cut(P.size(), 0);
            bool any = false;
            int last = -1;
            for (size_t i = 0; i < P.size(); ++i) {
                if (above(tin.nearest(P[i]).first, 6.0)) continue;
                if (last >= 0 && static_cast<int>(i) - last > 1 && above(c[i] - c[last], 10.0)) {
                    std::fill(cut.begin() + last + 1, cut.begin() + i, 1);
                    any = true;
                }
                last = static_cast<int>(i);
            }
            if (!any) {
                out.push_back(s);
                continue;
            }
            for (size_t i = 0; i < P.size();) {
                if (cut[i]) {
                    ++i;
                    continue;
                }
                size_t j = i;
                while (j < P.size() && !cut[j]) ++j;
                Segment q = s;
                q.P.assign(P.begin() + i, P.begin() + j);
                q.v0 = i == 0 ? s.v0 : -1;
                q.v1 = j == P.size() ? s.v1 : -1;
                if (q.P.size() >= 2 && !(arc(q.P).back() < 2.0)) out.push_back(std::move(q));
                i = j;
            }
        }
        std::map<int, size_t> best;
        for (size_t i = 0; i < out.size(); ++i) {
            if (type(out[i]) != LE) continue;
            const auto it = best.find(out[i].piece);
            if (it == best.end() || above(length(out[i].P), length(out[it->second].P))) best[out[i].piece] = i;
        }
        segs.clear();
        for (size_t i = 0; i < out.size(); ++i) {
            if (type(out[i]) != LE || best.at(out[i].piece) == i) segs.push_back(std::move(out[i]));
        }
    }

    // ================================================================ nodes (fx_a1)

    // fx_outward: the direction of an end over its last 20 mm
    Vec3 outward(const Line& P, bool at_end)
    {
        const auto c = arc(P);
        if (P.size() < 2 || c.back() <= 1e-9) return {};
        if (at_end) {
            const int k = static_cast<int>(std::upper_bound(c.begin(), c.end(), c.back() - std::min(20.0, c.back()) + tie()) - c.begin()) - 1;
            return unit(P.back() - P[std::max(k, 0)]);
        }
        const size_t k = std::lower_bound(c.begin(), c.end(), std::min(20.0, c.back()) - tie()) - c.begin();
        return unit(P[0] - P[std::min(k, P.size() - 1)]);
    }

    // fx_move_end: the line led on to V in steps of at most 2 mm
    void move_end(Line& P, bool at_end, const Vec3& V)
    {
        const Vec3 x = at_end ? P.back() : P.front();
        const double d = dist(V, x);
        if (d <= 1e-9) return;
        const int n = std::max(1, static_cast<int>(std::ceil(d / 2.0)));
        Line add;
        for (int k = 1; k <= n; ++k) add.push_back(x + (static_cast<double>(k) / n) * (V - x));
        if (at_end) P.insert(P.end(), add.begin(), add.end());
        else P.insert(P.begin(), add.rbegin(), add.rend());
    }

    void merge_nodes(std::vector<Segment>& segs)
    {
        const Nodes N = end_nodes(segs);
        const int nn = static_cast<int>(N.size());
        if (nn < 1) return;
        std::vector<std::vector<int>> ends(nn);   // node -> its ends
        for (size_t e = 0; e < N.of.size(); ++e) ends[N.of[e]].push_back(static_cast<int>(e));
        const auto ss = shower_starts(segs, N);
        auto deg = [&](int a) { return ends[a].size(); };
        auto other = [&](int a) { return deg(a) == 1 ? N.of[ends[a][0] ^ 1] : -1; };   // the node at the other end of a single segment
        auto faces = [&](int a, int b) {
            if (deg(a) != 1) return false;
            const Vec3 w = N.p[b] - N.p[a];
            return norm(w) <= 3.0 || angle(outward(segs[ends[a][0] / 2].P, ends[a][0] % 2), w) <= 60.0;
        };
        std::vector<std::tuple<double, int, int>> cand;
        for (const auto& [a, b] : Tree(N.p).pairs(15.0)) {
            if ((deg(a) >= 2 && deg(b) >= 2) || faces(a, b) || faces(b, a)) cand.emplace_back(dist(N.p[a], N.p[b]), a, b);
        }
        std::sort(cand.begin(), cand.end());
        std::vector<std::vector<int>> grp(nn);
        std::vector<int> of(nn);
        for (int i = 0; i < nn; ++i) {
            grp[i] = {i};
            of[i] = i;
        }
        for (const auto& [d, a, b] : cand) {
            const int ga = of[a], gb = of[b];
            if (ga == gb) continue;
            auto mem = grp[ga];
            append(mem, grp[gb]);
            bool ok = true;
            int starts = 0;
            for (int x : mem) {
                starts += ss.count(x);
                for (int y : mem) ok = ok && !(dist(N.p[x], N.p[y]) > 15.0);
                ok = ok && std::find(mem.begin(), mem.end(), other(x)) == mem.end();
            }
            if (!ok || starts >= 2) continue;
            for (int x : grp[gb]) of[x] = ga;
            grp[ga] = std::move(mem);
            grp[gb].clear();
        }
        // a group's place: a shower's start, else the node with the most ends, else the lowest number
        std::vector<int> top(nn, -1);
        for (int g = 0; g < nn; ++g) {
            if (grp[g].size() < 2) continue;
            top[g] = *std::min_element(grp[g].begin(), grp[g].end(), [&](int x, int y) {
                return std::make_tuple(!ss.count(x), -static_cast<int>(deg(x)), x) < std::make_tuple(!ss.count(y), -static_cast<int>(deg(y)), y);
            });
        }
        std::vector<Segment> out;   // fx_regroup
        for (size_t i = 0; i < segs.size(); ++i) {
            const int g0 = of[N.of[2 * i]], g1 = of[N.of[2 * i + 1]];
            if (g0 == g1 && length(segs[i].P) <= 30.0) continue;
            Segment s = segs[i];
            if (top[g0] >= 0) move_end(s.P, false, N.p[top[g0]]);
            if (top[g1] >= 0) move_end(s.P, true, N.p[top[g1]]);
            out.push_back(std::move(s));
        }
        // of two segments between the same nodes, of similar length and within 5 mm of each other, the longer stays
        const Nodes M = end_nodes(out);
        std::map<std::pair<int, int>, std::vector<size_t>> by;
        for (size_t i = 0; i < out.size(); ++i) {
            const auto [lo, hi] = std::minmax(M.of[2 * i], M.of[2 * i + 1]);
            if (lo != hi) by[{lo, hi}].push_back(i);
        }
        std::vector<char> drop(out.size(), 0);
        for (auto& [k, ix] : by) {
            if (ix.size() < 2) continue;
            std::stable_sort(ix.begin(), ix.end(), [&](size_t i, size_t j) { return length(out[i].P) > length(out[j].P); });
            for (size_t a = 0; a < ix.size(); ++a) {
                for (size_t b = a + 1; b < ix.size(); ++b) {
                    const size_t i = ix[a], j = ix[b];
                    if (drop[i] || drop[j]) continue;
                    const double Li = length(out[i].P), Lj = length(out[j].P);
                    if (Li <= 0 || std::abs(Li - Lj) > 0.3 * std::max(Li, Lj)) continue;
                    const Line Si = resample(out[i].P, 2.0), Sj = resample(out[j].P, 2.0);
                    const Tree ti(Si), tj(Sj);
                    double hd = 0;
                    for (const auto& x : Sj) hd = std::max(hd, ti.nearest(x).first);
                    for (const auto& x : Si) hd = std::max(hd, tj.nearest(x).first);
                    if (hd < 5.0) drop[j] = 1;
                }
            }
        }
        segs.clear();
        for (size_t i = 0; i < out.size(); ++i) {
            if (!drop[i]) segs.push_back(std::move(out[i]));
        }
    }

    // ================================================================ joins through the points (fx_bjoin)

    // fx_pgraph: the points of the graph, with edges of at most 10 mm; an edge given twice is there twice
    struct PointGraph {
        std::vector<Vec3> X;
        Tree tree;
        std::vector<std::vector<std::pair<int, double>>> nb;   // by number, then length
    };
    PointGraph point_graph(const Event& ev)
    {
        PointGraph g;
        std::vector<int> loc(ev.X.size(), -1);
        for (size_t i = 0; i < ev.X.size(); ++i) {
            if (!ev.in[i]) continue;
            loc[i] = static_cast<int>(g.X.size());
            g.X.push_back(ev.X[i]);
        }
        g.tree = Tree(g.X);
        g.nb.resize(g.X.size());
        for (size_t k = 0; k < ev.a.size(); ++k) {
            const int a = loc[ev.a[k]], b = loc[ev.b[k]];
            if (a < 0 || b < 0 || a == b) continue;
            const double w = dist(g.X[a], g.X[b]);
            if (above(w, 10.0)) continue;
            g.nb[a].emplace_back(b, w);
            g.nb[b].emplace_back(a, w);
        }
        for (auto& v : g.nb) std::sort(v.begin(), v.end());
        return g;
    }

    struct Reach {
        std::map<int, double> d;   // point -> way from the end, at most 30 mm
        std::map<int, int> from;
    };
    // fx_dijkstra from the points within 6 mm of an end
    Reach reach(const PointGraph& g, const Vec3& x)
    {
        Reach r;
        using Item = std::pair<double, int>;
        std::priority_queue<Item, std::vector<Item>, std::greater<Item>> h;
        for (int s : g.tree.ball(x, 6.0)) {
            const double d = dist(g.X[s], x);
            r.d[s] = d;
            r.from[s] = -1;
            h.emplace(d, s);
        }
        std::set<int> done;
        while (!h.empty()) {
            const auto [d, u] = h.top();
            h.pop();
            if (!done.insert(u).second) continue;
            if (tie() > 0 && r.from[u] >= 0) {   // of all ways that are as short: straight from the end, else over the lowest number
                int& f = r.from[u];
                for (const auto& [v, w] : g.nb[u]) {
                    if (v < f && done.count(v) && r.d[v] + w <= d + tie()) f = v;
                }
                const double straight = dist(g.X[u], x);
                if (!above(straight, 6.0) && straight <= d + tie()) f = -1;
            }
            for (const auto& [v, w] : g.nb[u]) {
                const double nd = d + w;
                const auto it = r.d.find(v);
                if (!above(nd, 30.0) && (it == r.d.end() || nd < it->second)) {
                    r.d[v] = nd;
                    r.from[v] = u;
                    h.emplace(nd, v);
                }
            }
        }
        return r;
    }

    // fx_comps: which segments hang together: by common nodes, or a node within 2.5 mm of a segment.  deg: ends at a node, and 2 for each segment passing
    struct Together {
        std::vector<int> comp, deg;
        Nodes n;
    };
    Together together(const std::vector<Segment>& segs)
    {
        Together t;
        t.n = end_nodes(segs);
        Line ap;
        std::vector<int> aseg;
        for (size_t i = 0; i < segs.size(); ++i) {
            const Line s = resample(segs[i].P, 2.0);
            append(ap, s);
            aseg.insert(aseg.end(), s.size(), static_cast<int>(i));
        }
        const Tree ta(ap);
        std::vector<std::set<int>> touch(t.n.size());
        t.deg.assign(t.n.size(), 0);
        for (size_t e = 0; e < t.n.of.size(); ++e) {
            touch[t.n.of[e]].insert(static_cast<int>(e / 2));
            ++t.deg[t.n.of[e]];
        }
        Union u(segs.size());
        for (size_t k = 0; k < t.n.size(); ++k) {
            const auto own = touch[k];
            for (int j : ta.ball(t.n.p[k], R_PASS)) {
                if (!own.count(aseg[j]) && touch[k].insert(aseg[j]).second) t.deg[k] += 2;
            }
            for (int s : touch[k]) u.join(s, *touch[k].begin());
        }
        for (size_t i = 0; i < segs.size(); ++i) t.comp.push_back(u.find(static_cast<int>(i)));
        return t;
    }

    void join_through_points(std::vector<Segment>& segs, const Event& ev)
    {
        const PointGraph g = point_graph(ev);
        if (g.X.empty()) return;
        std::map<std::tuple<double, double, double>, Reach> cache;
        while (segs.size() >= 2) {
            const Together t = together(segs);
            const auto ss = shower_starts(segs, t.n);
            Line ap;
            std::vector<int> aseg;
            for (size_t i = 0; i < segs.size(); ++i) {
                const Line s = resample(segs[i].P, 1.0);
                append(ap, s);
                aseg.insert(aseg.end(), s.size(), static_cast<int>(i));
            }
            const Tree ta(ap);
            // fx_b_cands: the shortest way from a free end through at most 30 mm of points to a segment of another part
            struct Cand {
                double T;
                int i, e, j, p;
                bool operator<(const Cand& o) const
                {
                    if (below(T, o.T)) return true;
                    return !below(o.T, T) && std::tie(i, e, j, p) < std::tie(o.i, o.e, o.j, o.p);
                }
            };
            Cand best{INF, 0, 0, 0, 0};
            const Reach* way = nullptr;
            for (int i = 0; i < static_cast<int>(segs.size()); ++i) {
                for (int e = 0; e < 2; ++e) {
                    const int node = t.n.of[2 * i + e];
                    if (t.deg[node] != 1 || ss.count(node)) continue;
                    const Vec3 x = e ? segs[i].P.back() : segs[i].P.front();
                    const auto key = std::make_tuple(x.x, x.y, x.z);
                    auto it = cache.find(key);
                    if (it == cache.end()) it = cache.emplace(key, reach(g, x)).first;
                    for (const auto& [p, d] : it->second.d) {
                        for (int m : ta.ball(g.X[p], 6.0)) {
                            const int j = aseg[m];
                            if (t.comp[j] == t.comp[i]) continue;
                            if (segs[i].piece >= 0 && segs[i].piece == segs[j].piece) continue;   // "samepiece"
                            if (segs[i].kind == SHOWER && segs[j].kind == SHOWER) continue;        // "emem"
                            const Cand c{d + dist(g.X[p], ap[m]), i, e, j, p};
                            if (!above(c.T, 30.0) && c < best) {
                                best = c;
                                way = &it->second;
                            }
                        }
                    }
                }
            }
            if (!way) break;
            std::vector<int> path{best.p};
            while (way->from.at(path.back()) >= 0) path.push_back(way->from.at(path.back()));
            std::reverse(path.begin(), path.end());
            int i = best.i;
            const int j = best.j;
            const Foot f = foot(segs[j].P, g.X[best.p]);
            const double Lj = arc(segs[j].P).back();
            Vec3 V;
            if (f.s <= R_NODE || Lj - f.s <= R_NODE) {
                V = f.s <= Lj - f.s ? segs[j].P.front() : segs[j].P.back();
            }
            else {   // fx_split_at
                const Line P = segs[j].P;
                Segment a = segs[j], b = segs[j];
                a.P.assign(P.begin(), P.begin() + f.edge + 1);
                if (!(dist(P[f.edge], f.p) <= 1e-9)) a.P.push_back(f.p);
                b.P.clear();
                if (!(dist(P[f.edge + 1], f.p) <= 1e-9)) b.P.push_back(f.p);
                b.P.insert(b.P.end(), P.begin() + f.edge + 1, P.end());
                a.v1 = -1;
                b.v0 = -1;
                segs[j] = std::move(a);
                segs.insert(segs.begin() + j + 1, std::move(b));
                V = f.p;
                if (i > j) ++i;
            }
            // fx_extend
            Line add = take(g.X, path);
            add.push_back(V);
            Line& P = segs[i].P;
            if (dist(add.front(), best.e ? P.back() : P.front()) <= 1e-9) add.erase(add.begin());
            if (best.e) P.insert(P.end(), add.begin(), add.end());
            else P.insert(P.begin(), add.rbegin(), add.rend());
        }
    }

}  // namespace

namespace {
    // made: its event is there; the rest is filled here
    File build_from(Eg::Made& made, const Steady& steady)
    {
        const Event& ev = made.event;
        made.places = places(ev, steady.places);
        made.pieces = pieces(ev);
        made.first = first_graph(ev, made.places, made.pieces);
        File f = write(joined(made.first, ev, made.places, made.pieces, steady.body_any, steady.body_follow), ev);
        mark_fit(f);
        return f;
    }
}  // namespace

// fx_fix
Graph Eg::joined(const Graph& g0, const Event& ev, const Places& pl, const Pieces& pc, int body_any, int body_follow)
{
    Graph G = g0;
    shower_bodies(G, ev, pl, pc, body_any, body_follow);
    std::vector<Vec3> in;
    for (size_t i = 0; i < ev.X.size(); ++i) {
        if (ev.in[i]) in.push_back(ev.X[i]);
    }
    cut_gaps(G.segs, pc, Tree(in));
    merge_nodes(G.segs);
    join_through_points(G.segs, ev);
    return G;
}

Eg::File Eg::build(const Event& ev, const Steady& steady, Made& made)
{
    if (!(steady.tie >= 0)) raise<ValueError>("external graph builder: a tie of %f mm", steady.tie);
    const Tie tie(steady.tie);
    if (steady.tie > 0) made.event = ordered(ev, steady.tie, &made.was);
    else {
        made.event = ev;
        made.was.resize(ev.X.size());
        std::iota(made.was.begin(), made.was.end(), 0);
    }
    return build_from(made, steady);
}

Eg::File Eg::build(const Event& ev, const Steady& steady)
{
    Made made;
    return build(ev, steady, made);
}

Eg::File Eg::build(const Event& ev) { return build(ev, Steady{}); }

// the points' own order; along each axis the positions are numbered, those within `mm` of the one before share a number
Eg::Event Eg::ordered(const Event& ev, double mm, std::vector<int>* was)
{
    const size_t n = ev.X.size();
    std::vector<int> o(n);
    std::iota(o.begin(), o.end(), 0);
    std::array<std::vector<int>, 3> at;
    for (int k = 0; k < 3; ++k) {
        auto x = [&](int i) { return k == 0 ? ev.X[i].x : k == 1 ? ev.X[i].y : ev.X[i].z; };
        auto by = o;
        std::sort(by.begin(), by.end(), [&](int i, int j) { return x(i) < x(j); });
        at[k].resize(n);
        for (size_t i = 0, num = 0; i < n; ++i) {
            if (i > 0 && x(by[i]) - x(by[i - 1]) > mm) ++num;
            at[k][by[i]] = static_cast<int>(num);
        }
    }
    auto key = [&](int i) {
        return std::make_tuple(at[0][i], at[1][i], at[2][i], ev.cluster[i], ev.wpid[i], ev.wire[0][i], ev.wire[1][i], ev.wire[2][i], ev.q[i], ev.score[i]);
    };
    std::stable_sort(o.begin(), o.end(), [&](int i, int j) { return key(i) < key(j); });
    std::vector<int> to(n);
    for (size_t i = 0; i < n; ++i) to[o[i]] = static_cast<int>(i);
    Event r;
    r.X = take(ev.X, o);
    r.in = take(ev.in, o);
    r.cluster = take(ev.cluster, o);
    r.cls = take(ev.cls, o);
    r.piece = take(ev.piece, o);
    r.score = take(ev.score, o);
    r.away = take(ev.away, o);
    r.q = take(ev.q, o);
    r.wpid = take(ev.wpid, o);
    for (int k = 0; k < 3; ++k) r.wire[k] = take(ev.wire[k], o);
    std::map<int, int> num;
    for (size_t i = 0; i < n; ++i) {
        if (r.in[i] && r.piece[i] >= 0) r.piece[i] = num.emplace(r.piece[i], static_cast<int>(num.size())).first->second;
    }
    std::vector<std::pair<int, int>> e;
    e.reserve(ev.a.size());
    for (size_t k = 0; k < ev.a.size(); ++k) e.push_back(std::minmax(to[ev.a[k]], to[ev.b[k]]));
    std::sort(e.begin(), e.end());
    for (const auto& [a, b] : e) {
        r.a.push_back(a);
        r.b.push_back(b);
    }
    if (was) *was = std::move(o);
    return r;
}
