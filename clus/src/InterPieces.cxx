// Steps and numbers are those of pr_ml/docs/122_results/mlpr_r1/d122_pieces_r1.py, 121_results/scripts/d121_realpack_r{2,3,5}.py and
// 106_results/scripts/d106_pack_r2.py; function names of the Python programs stand at each part.
#include "WireCellClus/InterPieces.h"
#include "WireCellUtil/Exceptions.h"

#include <Eigen/Core>
#include <Eigen/Eigenvalues>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <tuple>

using namespace WireCell;
using namespace WireCell::Clus::InterPieces;

namespace {
    constexpr double kInf = std::numeric_limits<double>::infinity();
    constexpr double kStep = 3.0;         // points along a line
    constexpr double kTouch = 10.0;       // a clump's points, and a clump and its line
    constexpr double kFar = 60.0;         // no point belongs to a line farther away
    constexpr double kClumpPoint = 0.5;   // a point of a clump is found again
    constexpr double kVoxel = 10.0;
    constexpr double kEndLength = 30.0;   // direction and charge at the end of a line
    constexpr double kTolDrift = 5.0, kTolClip = 10.0;
    constexpr double kSameWall = 100.0;   // two volumes share a cathode or an anode
    constexpr double kLargeShare = 0.01;
    constexpr double kSmallToLarge = 2000.0, kSmallToSmall = 300.0;
    constexpr size_t kSmallNear = 4, kRestAcross = 2, kPointTo = 4;
    constexpr double kPointBack = 2000.0, kAtStart = 5.0;

    Point3 sub(const Point3& a, const Point3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
    double dot(const Point3& a, const Point3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
    double norm(const Point3& a) { return std::sqrt(dot(a, a)); }
    double norm_yz(const Point3& a) { return std::sqrt(a[1] * a[1] + a[2] * a[2]); }
    Point3 cross(const Point3& a, const Point3& b)
    {
        return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
    }

    // numpy's sum: the order of the additions decides the last digit, and the order of the pieces can hang on it
    double np_sum(const double* a, size_t n)
    {
        if (n < 8) {
            double r = 0;
            for (size_t i = 0; i < n; ++i) r += a[i];
            return r;
        }
        if (n <= 128) {
            double r[8];
            std::copy(a, a + 8, r);
            size_t i = 8;
            for (; i < n - n % 8; i += 8) {
                for (size_t k = 0; k < 8; ++k) r[k] += a[i + k];
            }
            double s = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
            for (; i < n; ++i) s += a[i];
            return s;
        }
        size_t half = n / 2;
        half -= half % 8;
        return np_sum(a, half) + np_sum(a + half, n - half);
    }
    double np_sum(const std::vector<double>& a) { return np_sum(a.data(), a.size()); }

    // Python's round(x, 3): right in the decimal sense, as printf
    double round3(double x)
    {
        char s[400];
        std::snprintf(s, sizeof s, "%.3f", x);
        return std::strtod(s, nullptr);
    }

    // d121_realpack_r2.densify
    void densify(const std::vector<Point3>& p, std::vector<Point3>& out)
    {
        if (p.empty()) return;
        out.push_back(p[0]);
        for (size_t i = 1; i < p.size(); ++i) {
            const Point3 d = sub(p[i], p[i - 1]);
            const int n = std::max(static_cast<int>(std::ceil(norm(d) / kStep)), 1);
            for (int k = 1; k <= n; ++k) {
                const double t = static_cast<double>(k) / n;
                out.push_back({p[i - 1][0] + d[0] * t, p[i - 1][1] + d[1] * t, p[i - 1][2] + d[2] * t});
            }
        }
    }

    // d106_census.components: points joined within r; the groups in the order of their first rows, rows ascending
    std::vector<std::vector<size_t>> components(const std::vector<Point3>& points, const std::vector<size_t>& rows, double r)
    {
        using Cell = std::array<int64_t, 3>;
        const size_t n = rows.size();
        std::vector<std::pair<Cell, size_t>> cells(n);
        for (size_t i = 0; i < n; ++i) {
            for (size_t k = 0; k < 3; ++k) cells[i].first[k] = static_cast<int64_t>(std::floor(points[rows[i]][k] / r));
            cells[i].second = i;
        }
        std::sort(cells.begin(), cells.end());
        std::vector<size_t> up(n);
        std::iota(up.begin(), up.end(), 0);
        auto find = [&](size_t a) {
            while (up[a] != a) a = up[a] = up[up[a]];
            return a;
        };
        std::vector<std::pair<Cell, std::pair<size_t, size_t>>> box;    // cell, its range
        for (size_t i = 0; i < n;) {
            size_t j = i;
            while (j < n && cells[j].first == cells[i].first) ++j;
            box.push_back({cells[i].first, {i, j}});
            i = j;
        }
        for (size_t b = 0; b < box.size(); ++b) {
            for (int dx = 0; dx <= 1; ++dx) {
                for (int dy = -1; dy <= 1; ++dy) {
                    for (int dz = -1; dz <= 1; ++dz) {
                        const Cell c{box[b].first[0] + dx, box[b].first[1] + dy, box[b].first[2] + dz};
                        if (c < box[b].first) continue;
                        const auto it = std::lower_bound(box.begin() + b, box.end(), c, [](const auto& x, const Cell& y) { return x.first < y; });
                        if (it == box.end() || it->first != c) continue;
                        for (size_t i = box[b].second.first; i < box[b].second.second; ++i) {
                            for (size_t j = it->second.first; j < it->second.second; ++j) {
                                const size_t p = cells[i].second, q = cells[j].second;
                                const Point3 d = sub(points[rows[p]], points[rows[q]]);
                                if (p == q || dot(d, d) > r * r) continue;
                                const size_t u = find(p), v = find(q);
                                up[std::max(u, v)] = std::min(u, v);    // so a root is the first of its group
                            }
                        }
                    }
                }
            }
        }
        std::vector<std::vector<size_t>> out;
        std::vector<size_t> at(n);
        for (size_t i = 0; i < n; ++i) {
            const size_t u = find(i);
            if (u == i) {
                at[i] = out.size();
                out.emplace_back();
            }
            out[at[u]].push_back(rows[i]);
        }
        return out;
    }

    std::vector<Point3> graph_frame(const Image& image)
    {
        std::vector<Point3> p = image.points;
        for (size_t i = 0; i < p.size(); ++i) p[i][0] = image.x[i];
        return p;
    }

    void check(const Image& image, const Geometry& geometry)
    {
        const size_t n = image.points.size();
        if (image.x.size() != n || image.q.size() != n || image.volume.size() != n) raise<ValueError>("InterPieces: image arrays of different length");
        for (int v : image.volume) {
            if (v < 0 || static_cast<size_t>(v) >= geometry.volumes.size()) raise<ValueError>("InterPieces: a point in no drift volume");
        }
    }

    // what stands per piece while the values are made (the dicts of d106_pack_r2.build_nodes)
    struct End {
        Point3 p, dir;
        double drift;    // from the anode
        double dqdx;
    };
    struct Body_ {
        int volume;
        double Q, L, tlo, thi;
        size_t n;
        Point3 c, axis;
        std::vector<End> ends;
        std::vector<Point3> voxels;
        std::optional<std::pair<Point3, Point3>> points_back;    // start and axis of a shower
    };

    Point3 centre(const Image& image, const std::vector<size_t>& rows, double& Q)
    {
        std::vector<double> w(rows.size());
        for (size_t i = 0; i < rows.size(); ++i) w[i] = image.q[rows[i]];
        Q = np_sum(w);
        if (!(Q > 0)) std::fill(w.begin(), w.end(), 1.0);
        Point3 c{0, 0, 0};
        for (size_t i = 0; i < rows.size(); ++i) {
            for (size_t k = 0; k < 3; ++k) c[k] += image.points[rows[i]][k] * w[i];
        }
        const double s = np_sum(w);
        for (double& v : c) v /= s;
        return c;
    }

    Point3 canon(Point3 a)
    {
        for (int k : {2, 1, 0}) {
            if (std::fabs(a[k]) > 1e-9) return a[k] > 0 ? a : Point3{-a[0], -a[1], -a[2]};
        }
        return a;
    }

    double path_length(const std::vector<Point3>& p)
    {
        double s = 0;
        for (size_t i = 1; i < p.size(); ++i) s += norm(sub(p[i], p[i - 1]));
        return s;
    }

    // d92_step0.end_dir: an end of a line and the direction out of it
    void end_direction(const std::vector<Point3>& path, bool first, Point3& e, Point3& d)
    {
        const size_t n = path.size();
        auto at = [&](size_t i) -> const Point3& { return first ? path[i] : path[n - 1 - i]; };
        e = at(0);
        d = {0, 0, 0};
        if (n < 2) return;
        double s = 0;
        size_t k = 0;
        while (k < n - 1 && s < kEndLength) {
            ++k;
            s += norm(sub(at(k), at(k - 1)));
        }
        const Point3 v = sub(e, at(std::max<size_t>(k, 1)));
        const double r = norm(v);
        if (r > 0) d = {v[0] / r, v[1] / r, v[2] / r};
    }

    std::vector<Point3> voxels(const Image& image, const std::vector<size_t>& rows)
    {
        std::set<std::array<int64_t, 3>> seen;
        std::vector<Point3> out;
        for (size_t i : rows) {
            const Point3& p = image.points[i];
            if (seen.insert({static_cast<int64_t>(std::floor(p[0] / kVoxel)), static_cast<int64_t>(std::floor(p[1] / kVoxel)), static_cast<int64_t>(std::floor(p[2] / kVoxel))}).second) out.push_back(p);
        }
        return out;
    }

    struct Pointing {
        double cosine, miss, distance;
        bool operator<(const Pointing& o) const { return std::tie(cosine, miss, distance) < std::tie(o.cosine, o.miss, o.distance); }
    };
    // d121_realpack_r3.point_back: the place that lies best behind the start of a shower
    std::optional<Pointing> point_back(const std::pair<Point3, Point3>& shower, const Body_& b)
    {
        std::optional<Pointing> best;
        auto one = [&](const Point3& p) {
            const Point3 v = sub(shower.first, p);
            const double r = norm(v), al = dot(v, shower.second);
            if (!(r <= kPointBack && (al > 0 || r <= kAtStart))) return;
            const double c = r > kAtStart ? al / std::max(r, 1e-9) : 1.0;
            if (!best || c > best->cosine) best = Pointing{c, std::sqrt(std::max(r * r - al * al, 0.0)), r};
        };
        if (b.ends.empty()) {
            for (const auto& p : b.voxels) one(p);
        }
        else {
            for (const auto& e : b.ends) one(e.p);
        }
        return best;
    }

    enum Wall { kApart, kSame, kCathode, kAnode };
    Wall wall(const Geometry& g, int a, int b)
    {
        if (a == b) return kSame;
        const Volume &u = g.volumes[a], &v = g.volumes[b];
        if (u.drift_sign == v.drift_sign) return kApart;
        if (std::fabs(u.cathode_x - v.cathode_x) <= kSameWall) return kCathode;
        if (std::fabs(u.anode_x - v.anode_x) <= kSameWall) return kAnode;
        return kApart;
    }

    // d106_pack_r2.Dist: closest distance of the voxel points, in y and z only across volumes
    class Distance {
      public:
        explicit Distance(const std::vector<Body_>& b)
          : m_b(b)
          , m_tree(2 * b.size())
        {
        }
        double operator()(size_t a, size_t b)
        {
            const auto key = std::minmax(a, b);
            const auto it = m_known.find(key);
            if (it != m_known.end()) return it->second;
            const bool flat = m_b[a].volume != m_b[b].volume;
            if (m_b[a].voxels.size() > m_b[b].voxels.size()) std::swap(a, b);
            auto& tree = m_tree[2 * b + flat];
            if (!tree) tree.emplace(points(b, flat));
            double d = kInf;
            for (Point3 p : m_b[a].voxels) {
                if (flat) p[0] = 0;
                d = tree->nearer(p, d).second;
            }
            return m_known[key] = d;
        }

      private:
        const std::vector<Body_>& m_b;
        std::vector<std::optional<Tree>> m_tree;
        std::map<std::pair<size_t, size_t>, double> m_known;
        std::vector<Point3> points(size_t i, bool flat) const
        {
            std::vector<Point3> p = m_b[i].voxels;
            if (flat) {
                for (auto& x : p) x[0] = 0;
            }
            return p;
        }
    };

    // d121_realpack_r3.links: pair -> rank
    std::map<std::pair<size_t, size_t>, int> make_links(const std::vector<Body_>& N, const std::vector<char>& large, const Geometry& g,
                                                        const std::set<std::pair<size_t, size_t>>& shared, Distance& dist, size_t near, size_t across)
    {
        const size_t n = N.size();
        std::map<std::pair<size_t, size_t>, int> out;
        auto put = [&](size_t a, size_t b, int r) {
            const auto it = out.emplace(std::minmax(a, b), r).first;
            it->second = std::min(it->second, r);
        };
        std::vector<double> r3(n, 0), r2(n, 0);
        for (size_t i = 0; i < n; ++i) {
            for (const auto& p : N[i].voxels) {
                r3[i] = std::max(r3[i], norm(sub(p, N[i].c)));
                r2[i] = std::max(r2[i], norm_yz(sub(p, N[i].c)));
            }
        }
        const size_t nv = g.volumes.size();
        std::vector<std::vector<size_t>> big(nv), small(nv), all(nv);
        for (size_t i = 0; i < n; ++i) {
            (large[i] ? big : small)[N[i].volume].push_back(i);
            all[N[i].volume].push_back(i);
        }
        // the k nearest of `pool` within R; pieces are looked at in the order of a lower bound of their distance
        auto nearest = [&](size_t a, const std::vector<size_t>& pool, size_t k, double R, bool flat) {
            std::vector<std::pair<double, size_t>> low, got;
            for (size_t b : pool) {
                if (b == a) continue;
                const Point3 d = sub(N[b].c, N[a].c);
                low.push_back({flat ? norm_yz(d) - r2[b] - r2[a] : norm(d) - r3[b] - r3[a], b});
            }
            std::stable_sort(low.begin(), low.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
            for (const auto& [l, b] : low) {
                if (l > R || (got.size() >= k && l > got[k - 1].first)) break;
                const double d = dist(a, b);
                if (d <= R) got.insert(std::upper_bound(got.begin(), got.end(), std::make_pair(d, b)), {d, b});
            }
            if (got.size() > k) got.resize(k);
            return got;
        };
        auto add = [&](size_t a, const std::vector<std::pair<double, size_t>>& got) {
            for (size_t r = 0; r < got.size(); ++r) put(a, got[r].second, static_cast<int>(r) + 1);
        };
        for (size_t a = 0; a < n; ++a) {
            add(a, nearest(a, big[N[a].volume], near, large[a] ? 1e9 : kSmallToLarge, false));
            if (!large[a]) add(a, nearest(a, small[N[a].volume], kSmallNear, kSmallToSmall, false));
        }
        for (size_t v = 0; v < nv; ++v) {
            for (size_t w = 0; w < nv; ++w) {
                const Wall kind = wall(g, v, w);
                if (v == w || kind == kApart || all[v].empty() || all[w].empty()) continue;
                std::vector<size_t> with, without;
                for (size_t b : big[w]) (N[b].ends.empty() ? without : with).push_back(b);
                auto drift = [&](size_t i, const End& e) { return e.drift - (kind == kCathode ? N[i].L : 0.0); };
                for (size_t a : all[v]) {
                    const bool ends = large[a] && !N[a].ends.empty();
                    if (ends && !with.empty()) {
                        std::vector<std::pair<double, size_t>> m;    // best pair of ends: gap in y, z and difference of the drift
                        for (size_t b : with) {
                            double best = kInf;
                            for (const End& e : N[a].ends) {
                                for (const End& f : N[b].ends) best = std::min(best, norm_yz(sub(f.p, e.p)) + std::fabs(drift(b, f) - drift(a, e)));
                            }
                            m.push_back({best, b});
                        }
                        std::stable_sort(m.begin(), m.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
                        if (m.size() > across) m.resize(across);
                        add(a, m);
                    }
                    add(a, nearest(a, ends ? without : big[w], kRestAcross, large[a] ? 1e9 : kSmallToLarge, true));
                }
            }
        }
        for (const auto& [a, b] : shared) put(a, b, 0);
        for (size_t a = 0; a < n; ++a) {
            if (!large[a] || !N[a].points_back) continue;
            std::vector<std::pair<double, size_t>> c;
            for (size_t b : big[N[a].volume]) {
                if (b == a) continue;
                if (const auto p = point_back(*N[a].points_back, N[b])) c.push_back({-p->cosine, b});
            }
            std::sort(c.begin(), c.end());
            for (size_t i = 0; i < std::min(c.size(), kPointTo); ++i) put(a, c[i].second, 0);
        }
        return out;
    }

    // d106_pack_r2.pair_feats: the first 22 values of a link
    std::array<double, kLinkValues> pair_values(const Body_& A, const Body_& B, Wall kind, double closest, const Tree& image)
    {
        enum { same_dv, adj_cathode, adj_anode, lg_dclose, lg_dcent, cos_axes, q_ratio, n_ratio, t_overlap, t_overlap_ok, has_ends, lg_end_gap, cos_facing, lg_pmiss_min,
               lg_pmiss_max, under_gap, lg_oop_min, lg_oop_max, tstar, tstar_in, lg_dpierce, dqdx_ratio };
        std::array<double, kLinkValues> f{};
        const bool same = kind == kSame, cathode = kind == kCathode;
        f[same_dv] = same;
        f[adj_cathode] = cathode;
        f[adj_anode] = kind == kAnode;
        f[lg_dclose] = std::log1p(closest);
        const Point3 dc = sub(A.c, B.c);
        f[lg_dcent] = std::log1p(same ? norm(dc) : norm_yz(dc));
        f[cos_axes] = std::fabs(dot(A.axis, B.axis));
        f[q_ratio] = std::min(A.Q, B.Q) / std::max({A.Q, B.Q, 1e-9});
        f[n_ratio] = static_cast<double>(std::min(A.n, B.n)) / std::max(A.n, B.n);
        f[t_overlap] = std::min(A.thi, B.thi) - std::max(A.tlo, B.tlo);
        f[t_overlap_ok] = f[t_overlap] >= 0;
        if (A.ends.empty() || B.ends.empty()) return f;
        f[has_ends] = 1;
        auto drift = [&](const Body_& b, const End& e) { return cathode ? e.drift - b.L : e.drift; };
        const End *ea = nullptr, *eb = nullptr;
        double best = kInf;
        for (const End& e : A.ends) {
            for (const End& g : B.ends) {
                const Point3 d = sub(e.p, g.p);
                const double m = same ? norm(d) : norm_yz(d) + std::fabs(drift(A, e) - drift(B, g));
                if (!ea || m < best) {
                    best = m;
                    ea = &e;
                    eb = &g;
                }
            }
        }
        const Point3 &pa = ea->p, &pb = eb->p, ab = sub(pb, pa), ba = sub(pa, pb);
        f[cos_facing] = -dot(ea->dir, eb->dir);
        f[dqdx_ratio] = std::min(ea->dqdx, eb->dqdx) / std::max({ea->dqdx, eb->dqdx, 1e-9});
        if (same) {
            const double g = norm(ba);
            f[lg_end_gap] = std::log1p(g);
            const double la = norm(cross(ab, ea->dir)), lb = norm(cross(ba, eb->dir));
            f[lg_pmiss_min] = std::log1p(std::min(la, lb));
            f[lg_pmiss_max] = std::log1p(std::max(la, lb));
            if (g <= 12.0) {
                f[under_gap] = 1;
            }
            else {
                const int m = std::max(static_cast<int>(std::floor(g / 5)), 1);
                int hit = 0;
                for (int k = 1; k <= m; ++k) {
                    const double t = static_cast<double>(k) / (m + 1);
                    hit += image.any_within({pa[0] + ab[0] * t, pa[1] + ab[1] * t, pa[2] + ab[2] * t}, 6.0);
                }
                f[under_gap] = static_cast<double>(hit) / m;
            }
            return f;
        }
        f[lg_end_gap] = std::log1p(norm_yz(ba));
        auto out_of_plane = [](const Point3& dir, const Point3& to) {    // the distance that no time can repair
            const Point3 n = cross(dir, {1, 0, 0});
            const double r = norm(n);
            return r > 1e-6 ? std::fabs((n[0] / r) * to[0] + (n[1] / r) * to[1] + (n[2] / r) * to[2]) : norm_yz(to);
        };
        const double oa = out_of_plane(ea->dir, ab), ob = out_of_plane(eb->dir, ba);
        f[lg_oop_min] = std::log1p(std::min(oa, ob));
        f[lg_oop_max] = std::log1p(std::max(oa, ob));
        const double ts = 0.5 * (drift(A, *ea) / A.L + drift(B, *eb) / B.L), tol = kTolDrift / (0.5 * (A.L + B.L));
        f[tstar] = ts;
        f[tstar_in] = A.tlo - tol <= ts && ts <= A.thi + tol && B.tlo - tol <= ts && ts <= B.thi + tol;
        f[lg_dpierce] = std::log1p(std::fabs(drift(A, *ea) - drift(B, *eb)));
        return f;
    }
}  // namespace

// ---- the search tree: scipy/spatial/ckdtree, build and query, balanced and with compact nodes, 16 points in a leaf, one neighbour

Tree::Tree(std::vector<Point3> points)
  : m_points(std::move(points))
  , m_order(m_points.size())
{
    std::iota(m_order.begin(), m_order.end(), 0);
    if (!m_points.empty()) m_low = m_high = m_points[0];
    for (const auto& p : m_points) {
        for (size_t k = 0; k < 3; ++k) {
            m_low[k] = std::min(m_low[k], p[k]);
            m_high[k] = std::max(m_high[k], p[k]);
        }
    }
    build(0, m_points.size());
}

int Tree::build(size_t begin, size_t end)
{
    const int me = m_nodes.size();
    m_nodes.emplace_back();
    m_nodes[me].begin = begin;
    m_nodes[me].end = end;
    if (end - begin <= 16) return me;
    Point3 low = m_points[m_order[begin]], high = low;
    for (size_t i = begin + 1; i < end; ++i) {
        const Point3& p = m_points[m_order[i]];
        for (size_t k = 0; k < 3; ++k) {
            low[k] = std::min(low[k], p[k]);
            high[k] = std::max(high[k], p[k]);
        }
    }
    int axis = 0;
    double size = 0;
    for (int k = 0; k < 3; ++k) {
        if (high[k] - low[k] > size) {
            axis = k;
            size = high[k] - low[k];
        }
    }
    if (high[axis] == low[axis]) return me;
    const auto b = m_order.begin() + begin, e = m_order.begin() + end, mid = b + (end - begin) / 2;
    auto at = [&](size_t i) { return m_points[i][axis]; };
    std::nth_element(b, mid, e, [&](size_t i, size_t j) { return at(i) < at(j); });
    double split = at(*mid);
    auto below = [&](size_t i) { return at(i) < split; };
    auto p = std::partition(b, mid, below);
    if (p == b) {    // no point below: the smallest ones go to one side
        split = std::nextafter(low[axis], kInf);
        p = std::partition(b, e, below);
    }
    const size_t cut = p - m_order.begin();
    const int less = build(begin, cut), more = build(cut, end);
    m_nodes[me].axis = axis;
    m_nodes[me].split = split;
    m_nodes[me].less = less;
    m_nodes[me].more = more;
    return me;
}

std::pair<size_t, double> Tree::nearest(const Point3& x) const
{
    const auto [i, d2] = search(x, kInf);
    return {i, std::sqrt(d2)};
}

std::pair<size_t, double> Tree::nearer(const Point3& x, double bound) const
{
    // the squares are compared, so the bound is made a little wider and the root decides
    const auto [i, d2] = search(x, bound * bound * (1 + 1e-12));
    const double d = std::sqrt(d2);
    if (i == m_points.size() || !(d < bound)) return {m_points.size(), bound};
    return {i, d};
}

bool Tree::any_within(const Point3& x, double r) const
{
    const double wide = r * r * (1 + 1e-12);
    std::array<std::pair<int, double>, 128> stack;    // node, square of the distance to its side of the splits passed
    size_t n = 0;
    stack[n++] = {0, 0.0};
    while (n) {
        const auto [at, d2] = stack[--n];
        const Node& c = m_nodes[at];
        if (c.axis < 0) {
            for (size_t i = c.begin; i < c.end; ++i) {
                const Point3 d = sub(m_points[m_order[i]], x);
                if (std::sqrt(dot(d, d)) <= r) return true;
            }
            continue;
        }
        const double t = x[c.axis] - c.split;
        const bool less = x[c.axis] < c.split;
        const double far = std::max(d2, t * t);    // enough to leave cells out, and never too large
        if (n + 2 > stack.size()) raise<RuntimeError>("InterPieces: search tree too deep");    // 128 levels hold any tree of halves
        if (far <= wide) stack[n++] = {less ? c.more : c.less, far};
        stack[n++] = {less ? c.less : c.more, d2};
    }
    return false;
}

std::pair<size_t, double> Tree::search(const Point3& x, double best) const
{
    struct Cell {
        int node;
        double d2;       // smallest possible square of the distance
        Point3 side;     // its parts
    };
    size_t found = m_points.size();
    Cell c{0, 0, {}};
    for (size_t k = 0; k < 3; ++k) {
        const double t = std::max(0.0, std::max(x[k] - m_high[k], m_low[k] - x[k]));
        c.side[k] = t * t;
        c.d2 += c.side[k];
    }
    std::vector<Cell> heap;    // the order of cells at equal distance matters, too: no std::priority_queue
    auto push = [&](const Cell& v) {
        heap.push_back(v);
        for (size_t i = heap.size() - 1; i > 0 && heap[i].d2 < heap[(i - 1) / 2].d2; i = (i - 1) / 2) std::swap(heap[i], heap[(i - 1) / 2]);
    };
    auto pop = [&]() {
        const Cell r = heap[0];
        heap[0] = heap.back();
        heap.pop_back();
        const size_t n = heap.size();
        for (size_t i = 0, j = 1, k = 2; (j < n && heap[i].d2 > heap[j].d2) || (k < n && heap[i].d2 > heap[k].d2); j = 2 * i + 1, k = 2 * i + 2) {
            const size_t l = (k < n && heap[j].d2 > heap[k].d2) ? k : j;
            std::swap(heap[l], heap[i]);
            i = l;
        }
        return r;
    };
    while (true) {
        const Node& n = m_nodes[c.node];
        if (n.axis < 0) {
            for (size_t i = n.begin; i < n.end; ++i) {
                const Point3 d = sub(m_points[m_order[i]], x);
                const double s = dot(d, d);
                if (s < best) {
                    best = s;
                    found = m_order[i];
                }
            }
            if (heap.empty()) break;
            c = pop();
            continue;
        }
        if (c.d2 > best) break;
        Cell far = c;
        const double t = std::fabs(x[n.axis] - n.split);
        const bool less = x[n.axis] < n.split;
        c.node = less ? n.less : n.more;
        far.node = less ? n.more : n.less;
        far.d2 += t * t - far.side[n.axis];
        far.side[n.axis] = t * t;
        if (c.d2 > far.d2) std::swap(c, far);
        if (far.d2 <= best) push(far);
    }
    return {found, best};
}

std::vector<std::pair<size_t, double>> Tree::nearest(const Point3& x, size_t k) const
{
    // the walk of search(), written once more; the places found so far stand in a heap with the farthest on top, as in scipy
    struct Cell {
        double rank;     // smallest square of the distance
        int node;
        Point3 side;
    };
    struct Place {
        double rank;     // minus the square of the distance
        size_t row;
    };
    auto push = [](auto& heap, const auto& v) {
        heap.push_back(v);
        for (size_t i = heap.size() - 1; i > 0 && heap[i].rank < heap[(i - 1) / 2].rank; i = (i - 1) / 2) std::swap(heap[i], heap[(i - 1) / 2]);
    };
    auto pop = [](auto& heap) {
        const auto r = heap[0];
        heap[0] = heap.back();
        heap.pop_back();
        const size_t n = heap.size();
        for (size_t i = 0, j = 1, l = 2; (j < n && heap[i].rank > heap[j].rank) || (l < n && heap[i].rank > heap[l].rank); j = 2 * i + 1, l = 2 * i + 2) {
            const size_t m = (l < n && heap[j].rank > heap[l].rank) ? l : j;
            std::swap(heap[m], heap[i]);
            i = m;
        }
        return r;
    };
    std::vector<std::pair<size_t, double>> out(k, {m_points.size(), kInf});
    if (!k || m_points.empty()) return out;
    std::vector<Cell> cells;
    std::vector<Place> places;
    double bound = kInf;
    Cell c{0, 0, {}};
    for (size_t i = 0; i < 3; ++i) {
        const double t = std::max(0.0, std::max(x[i] - m_high[i], m_low[i] - x[i]));
        c.side[i] = t * t;
        c.rank += c.side[i];
    }
    while (true) {
        const Node& n = m_nodes[c.node];
        if (n.axis < 0) {
            for (size_t i = n.begin; i < n.end; ++i) {
                const Point3 d = sub(m_points[m_order[i]], x);
                const double s = dot(d, d);
                if (!(s < bound)) continue;
                if (places.size() == k) pop(places);
                push(places, Place{-s, m_order[i]});
                if (places.size() == k) bound = -places[0].rank;
            }
            if (cells.empty()) break;
            c = pop(cells);
            continue;
        }
        if (c.rank > bound) break;
        Cell far = c;
        const double t = std::fabs(x[n.axis] - n.split);
        const bool less = x[n.axis] < n.split;
        c.node = less ? n.less : n.more;
        far.node = less ? n.more : n.less;
        far.rank += t * t - far.side[n.axis];
        far.side[n.axis] = t * t;
        if (c.rank > far.rank) std::swap(c, far);
        if (far.rank <= bound) push(cells, far);
    }
    for (size_t i = places.size(); i-- > 0;) {
        const Place p = pop(places);
        out[i] = {p.row, std::sqrt(-p.rank)};
    }
    return out;
}

// ---- step 1: d122_pieces_r1.pieces

Pieces WireCell::Clus::InterPieces::make_pieces(const Image& image, const Geometry& geometry, const Graph& graph)
{
    check(image, geometry);
    const size_t n = image.points.size(), nv = geometry.volumes.size();
    const auto& X = image.points;
    const auto& vol = image.volume;
    const std::vector<Point3> framed = graph_frame(image);
    const Tree here(framed);
    Pieces out;
    out.point_piece.assign(n, -1);
    out.point_unit.assign(n, -1);

    // points of a clump stay out; every other goes to its nearest line
    std::vector<char> clump(n, 0);
    if (n) {
        for (const auto& p : graph.clumps) {
            const auto [i, d] = here.nearest(p);
            if (d < kClumpPoint) clump[i] = 1;
        }
    }
    std::vector<Point3> dense;
    std::vector<int> dense_line;
    for (size_t l = 0; l < graph.lines.size(); ++l) {
        densify(graph.lines[l].points, dense);
        dense_line.resize(dense.size(), static_cast<int>(l));
    }
    std::vector<std::vector<size_t>> own(graph.lines.size());
    if (!dense.empty()) {
        const Tree lines(dense);
        for (size_t i = 0; i < n; ++i) {
            if (clump[i]) continue;
            const auto [j, d] = lines.nearest(framed[i]);
            if (!(d > kFar)) own[dense_line[j]].push_back(i);
        }
    }

    // a line is cut at the walls of the drift volumes; of two stretches in one volume the longer one counts
    struct Arc {
        int id;
        double from, to;
    };
    std::vector<Arc> arcs;
    std::vector<int> unit(n, -1);
    for (size_t l = 0; l < graph.lines.size() && n; ++l) {
        const auto& P = graph.lines[l].points;
        std::vector<Point3> raw = P;
        std::vector<int> at(P.size());
        std::vector<double> arc(P.size(), 0);
        for (size_t i = 0; i < P.size(); ++i) {
            const size_t j = here.nearest(P[i]).first;
            raw[i][0] += X[j][0] - framed[j][0];
            at[i] = vol[j];
            if (i) arc[i] = arc[i - 1] + norm(sub(P[i], P[i - 1]));
        }
        std::vector<std::tuple<size_t, size_t, size_t>> stretch;    // number of points, from, to
        for (size_t i = 0; i < P.size();) {
            size_t j = i;
            while (j < P.size() && at[j] == at[i]) ++j;
            stretch.push_back({j - i, i, j});
            i = j;
        }
        std::sort(stretch.rbegin(), stretch.rend());
        std::set<int> done;
        for (const auto& [m, a, b] : stretch) {
            const int v = at[a];
            if (done.count(v) || m < 2) continue;
            Unit u;
            for (size_t i : own[l]) {
                if (vol[i] == v) u.points.push_back(i);
            }
            if (u.points.empty()) continue;
            done.insert(v);
            u.kind = graph.lines[l].track ? kTrack : kShower;
            u.path.assign(raw.begin() + a, raw.begin() + b);
            u.line = l;
            u.whole = {a == 0, b == P.size()};
            for (size_t i : u.points) unit[i] = out.units.size();
            arcs.push_back({graph.lines[l].id, arc[a], arc[b - 1]});
            out.units.push_back(std::move(u));
        }
    }
    const size_t nline = out.units.size();

    // the rest is clumped anew; a clump that touches a line goes to it
    std::vector<size_t> home(nline);
    std::iota(home.begin(), home.end(), 0);    // group of each unit, here the unit that leads it
    for (size_t v = 0; v < nv; ++v) {
        std::vector<size_t> rest, lined;
        std::vector<Point3> lined_points;
        for (size_t i = 0; i < n; ++i) {
            if (vol[i] != static_cast<int>(v)) continue;
            if (unit[i] < 0) {
                rest.push_back(i);
            }
            else {
                lined.push_back(i);
                lined_points.push_back(X[i]);
            }
        }
        if (rest.empty()) continue;
        const Tree tree(lined_points);
        for (auto& p : components(X, rest, kTouch)) {
            size_t to = out.units.size();
            if (!lined.empty()) {
                double best = kInf;
                size_t j = 0;
                for (size_t i : p) {
                    const auto [k, d] = tree.nearest(X[i]);
                    if (d < best) {
                        best = d;
                        j = k;
                    }
                }
                if (best <= kTouch) to = unit[lined[j]];
            }
            home.push_back(to);
            Unit u;
            u.points = std::move(p);
            out.units.push_back(std::move(u));
        }
    }

    // pieces in the order of place and charge (d106_pack_r2.build_nodes)
    std::vector<std::vector<size_t>> group(out.units.size());
    for (size_t k = 0; k < out.units.size(); ++k) group[home[k]].push_back(k);
    using Key = std::tuple<double, double, double, size_t, size_t>;
    std::vector<std::pair<Key, Piece>> pieces;
    for (auto& g : group) {
        if (g.empty()) continue;
        Piece p;
        for (size_t k : g) p.points.insert(p.points.end(), out.units[k].points.begin(), out.units[k].points.end());
        std::sort(p.points.begin(), p.points.end());
        p.volume = vol[p.points[0]];
        const Point3 c = centre(image, p.points, p.q);
        if (g[0] < nline) {
            p.kind = out.units[g[0]].kind;
            p.line = arcs[g[0]].id;
            p.arc = {arcs[g[0]].from, arcs[g[0]].to};
        }
        p.units = std::move(g);
        const Key key{round3(c[2]), round3(c[1]), round3(p.q), p.points.size(), p.points[0]};
        pieces.push_back({key, std::move(p)});
    }
    std::sort(pieces.begin(), pieces.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    for (auto& [key, p] : pieces) {
        const int i = out.pieces.size();
        for (size_t k : p.units) {
            out.units[k].piece = i;
            for (size_t j : out.units[k].points) {
                out.point_piece[j] = i;
                out.point_unit[j] = static_cast<int>(k);
            }
        }
        out.pieces.push_back(std::move(p));
    }
    return out;
}

// ---- step 2: d121_realpack_r3.event

const std::array<std::string, kPieceValues>& WireCell::Clus::InterPieces::piece_names()
{
    static const std::array<std::string, kPieceValues> names{
        "lg_n_track", "lg_n_shower", "lg_n_clump", "lg_q", "lg_npts", "lg_trk_len", "lg_seg_len", "lg_sd1", "lg_sd2", "lg_sd3", "ax_x", "ax_y",
        "ax_z", "lg_extent", "linearity", "cy_m", "cz_m", "drift_sign", "tlo", "thi", "t_width", "late", "early", "clip_end", "lg_free_ends", "lg_units",
        "leftover_share", "vtx_degree", "in_body", "has_trunk", "trunk_found", "lg_trunk_len", "lg_to_core", "has_body", "lg_body_len", "lg_body_width"};
    return names;
}

const std::array<std::string, kLinkValues>& WireCell::Clus::InterPieces::link_names()
{
    static const std::array<std::string, kLinkValues> names{
        "same_dv", "adj_cathode", "adj_anode", "lg_dclose", "lg_dcent", "cos_axes", "q_ratio", "n_ratio", "t_overlap", "t_overlap_ok", "has_ends", "lg_end_gap",
        "cos_facing", "lg_pmiss_min", "lg_pmiss_max", "under_gap", "lg_oop_min", "lg_oop_max", "tstar", "tstar_in", "lg_dpierce", "dqdx_ratio", "share_vtx",
        "same_body", "n_point", "lg_point_miss", "lg_point_behind", "cos_point"};
    return names;
}

namespace {
    // the pieces as the link rule sees them, and their values
    struct Described {
        std::vector<Body_> bodies;
        std::vector<std::array<double, kPieceValues>> values;
        std::vector<int> shower;                            // number of the body each piece belongs to, -1 none
        std::set<std::pair<size_t, size_t>> shared;         // pairs of pieces that meet in a vertex
        double total{0};
    };
}

static Described describe(const Pieces& pieces, const Image& image, const Geometry& geometry, const Graph& graph)
{
    check(image, geometry);
    const auto& X = image.points;
    const size_t n = pieces.pieces.size();
    Described out;
    auto& N = out.bodies;
    auto& x = out.values;
    double& total = out.total;
    N.resize(n);
    x.resize(n);
    for (size_t i = 0; i < n; ++i) {
        const Piece& p = pieces.pieces[i];
        const Volume& v = geometry.volumes[p.volume];
        Body_& b = N[i];
        b.volume = p.volume;
        b.n = p.points.size();
        b.c = centre(image, p.points, b.Q);
        b.L = std::fabs(v.cathode_x - v.anode_x);
        total += b.Q;

        // widths and main axis, by charge
        Point3 sd{0, 0, 0};
        b.axis = {0, 0, 1};
        if (b.n >= 3) {
            Eigen::Matrix3d C = Eigen::Matrix3d::Zero();
            double s = 0;
            for (size_t j : p.points) {
                const Point3 d = sub(X[j], b.c);
                const double w = b.Q > 0 ? image.q[j] : 1.0;
                s += w;
                for (int k = 0; k < 3; ++k) {
                    for (int l = 0; l < 3; ++l) C(k, l) += d[k] * w * d[l];
                }
            }
            C /= s;
            const Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> e(C);
            for (int k = 0; k < 3; ++k) sd[k] = std::sqrt(std::max(e.eigenvalues()[2 - k], 0.0));
            b.axis = canon({e.eigenvectors()(0, 2), e.eigenvectors()(1, 2), e.eigenvectors()(2, 2)});
        }
        else if (b.n == 2) {
            const Point3 d = sub(X[p.points[1]], X[p.points[0]]);
            const double r = norm(d);
            if (r > 0) b.axis = canon({d[0] / r, d[1] / r, d[2] / r});
            sd[0] = r / 2;
        }
        double tmin = kInf, tmax = -kInf, dmin = kInf, dmax = -kInf;
        for (size_t j : p.points) {
            const double t = dot(sub(X[j], b.c), b.axis), d = v.drift_sign * (X[j][0] - v.anode_x);
            tmin = std::min(tmin, t);
            tmax = std::max(tmax, t);
            dmin = std::min(dmin, d);
            dmax = std::max(dmax, d);
        }
        b.tlo = (dmax - b.L) / b.L;
        b.thi = dmin / b.L;
        b.voxels = voxels(image, p.points);

        std::array<int, 3> count{};
        double track = 0, line = 0;
        for (size_t k : p.units) {
            const Unit& u = pieces.units[k];
            ++count[u.kind];
            if (u.kind == kClump) continue;
            const double l = path_length(u.path);
            line += l;
            if (u.kind == kTrack) track += l;
            for (bool first : {true, false}) {
                End e;
                end_direction(u.path, first, e.p, e.dir);
                e.drift = v.drift_sign * (e.p[0] - v.anode_x);
                double q = 0, lo = kInf, hi = -kInf;
                size_t m = 0;
                for (size_t j : u.points) {
                    const Point3 d = sub(X[j], e.p);
                    if (norm(d) > kEndLength) continue;
                    ++m;
                    q += image.q[j];
                    const double t = dot(d, e.dir);
                    lo = std::min(lo, t);
                    hi = std::max(hi, t);
                }
                e.dqdx = q / std::max(m > 1 && norm(e.dir) > 0 ? hi - lo : 0.0, 5.0);
                b.ends.push_back(e);
            }
        }
        size_t k = 0;
        for (double y : {std::log1p(count[kTrack]), std::log1p(count[kShower]), std::log1p(count[kClump]), std::log1p(b.Q), std::log1p(static_cast<double>(b.n)), std::log1p(track),
                         std::log1p(line), std::log1p(sd[0]), std::log1p(sd[1]), std::log1p(sd[2]), b.axis[0], b.axis[1], b.axis[2], std::log1p(tmax - tmin),
                         sd[0] > 0 ? (sd[0] - sd[1]) / sd[0] : 0.0, b.c[1] / 1000, b.c[2] / 1000, v.drift_sign, b.tlo, b.thi, b.thi - b.tlo, double(dmax > b.L + kTolDrift),
                         double(dmin < -kTolDrift), double(geometry.past_cathode && dmax >= b.L + *geometry.past_cathode - kTolClip), std::log1p(static_cast<double>(b.ends.size())),
                         std::log1p(static_cast<double>(p.units.size())), 0.0}) {
            x[i][k++] = y;
        }
    }

    // what the graph says of vertices and showers
    enum { vtx_degree = 27, in_body, has_trunk, trunk_found, lg_trunk_len, lg_to_core, has_body, lg_body_len, lg_body_width };
    std::map<int, int> degree;
    for (const auto& l : graph.lines) {
        for (int v : l.ends) ++degree[v];
    }
    std::map<int, size_t> body_row;
    for (size_t b = 0; b < graph.bodies.size(); ++b) body_row[graph.bodies[b].id] = b;    // one body per number, the last one
    std::vector<size_t> body_order;
    {
        std::set<int> seen;
        for (const auto& b : graph.bodies) {
            if (seen.insert(b.id).second) body_order.push_back(body_row[b.id]);
        }
    }
    std::map<int, int> body_of;
    for (size_t b : body_order) {
        for (int l : graph.bodies[b].lines) body_of[l] = graph.bodies[b].id;
    }
    auto& body = out.shower;
    body.assign(n, -1);
    std::map<int, std::vector<size_t>> of_line;                       // number of a line -> its pieces
    std::map<std::pair<int, int>, std::vector<size_t>> at_vertex;     // vertex and volume -> pieces
    for (const Unit& u : pieces.units) {
        if (u.kind == kClump) continue;
        const Line& l = graph.lines[u.line];
        double d = 0;
        for (size_t e : {0, 1}) {
            if (!u.whole[e]) continue;
            d += degree[l.ends[e]] - 1;
            at_vertex[{l.ends[e], N[u.piece].volume}].push_back(u.piece);
        }
        const auto it = body_of.find(l.id);
        x[u.piece][vtx_degree] = std::log1p(d);
        if (it != body_of.end()) body[u.piece] = it->second;
        x[u.piece][in_body] = it != body_of.end() && it->second >= 0;
        of_line[l.id].push_back(u.piece);
    }
    const std::vector<Point3> framed = graph_frame(image);
    const Tree here(framed);
    auto raw = [&](Point3 p) {
        const size_t j = here.nearest(p).first;
        p[0] += X[j][0] - framed[j][0];
        return std::make_pair(p, image.volume[j]);
    };
    std::vector<const Trunk*> trunks;
    for (const auto& t : graph.trunks) trunks.push_back(&t);
    std::stable_sort(trunks.begin(), trunks.end(), [](const Trunk* a, const Trunk* b) { return a->id < b->id; });
    for (const Trunk* t : trunks) {
        if (!n) break;
        const auto [start, v] = raw(t->start);
        std::optional<size_t> i;
        for (int l : t->lines) {
            for (size_t p : of_line[l]) {
                if (!i && N[p].volume == v) i = p;
            }
        }
        if (!i || x[*i][has_trunk] != 0) continue;
        N[*i].points_back = {start, t->axis};
        x[*i][has_trunk] = 1;
        x[*i][trunk_found] = t->found;
        x[*i][lg_trunk_len] = std::log1p(t->length);
        x[*i][lg_to_core] = std::log1p(std::max(t->to_core, 0.0));
    }
    for (size_t k : body_order) {    // the line with most charge carries the size; it points only if the shower has no trunk
        const Body& b = graph.bodies[k];
        std::optional<size_t> i;
        for (int l : b.lines) {
            for (size_t p : of_line[l]) {
                if (!i || N[p].Q > N[*i].Q || (N[p].Q == N[*i].Q && p < *i)) i = p;
            }
        }
        if (!i) continue;
        x[*i][has_body] = 1;
        x[*i][lg_body_len] = std::log1p(b.length);
        x[*i][lg_body_width] = std::log1p(b.width);
        const auto [start, v] = raw(b.start);
        if (b.trunk < 0 && !N[*i].points_back && N[*i].volume == v) N[*i].points_back = {start, b.axis};
    }

    for (const auto& [at, p] : at_vertex) {
        for (size_t i = 0; i < p.size(); ++i) {
            for (size_t j = i + 1; j < p.size(); ++j) {
                if (p[i] != p[j]) out.shared.insert(std::minmax(p[i], p[j]));
            }
        }
    }
    return out;
}

Values WireCell::Clus::InterPieces::make_values(const Pieces& pieces, const Image& image, const Geometry& geometry, const Graph& graph, size_t near, size_t across)
{
    const Described D = describe(pieces, image, geometry, graph);
    const auto& N = D.bodies;
    const auto& body = D.shower;
    const auto& shared = D.shared;
    const Tree all(image.points);
    const size_t n = N.size();
    Values out;
    out.pieces.resize(n);
    out.large.resize(n);
    for (size_t i = 0; i < n; ++i) {
        out.large[i] = pieces.pieces[i].line >= 0 || !N[i].ends.empty() || N[i].Q >= kLargeShare * D.total;
        for (size_t k = 0; k < kPieceValues; ++k) out.pieces[i][k] = static_cast<float>(D.values[i][k]);
    }
    Distance dist(N);
    for (const auto& [ab, rank] : make_links(N, out.large, geometry, shared, dist, near, across)) {
        const auto [a, b] = ab;
        const Wall kind = wall(geometry, N[a].volume, N[b].volume);
        auto f = pair_values(N[a], N[b], kind, dist(a, b), all);
        if (kind == kSame) {
            std::optional<Pointing> best;
            int count = 0;
            for (const auto& p : {N[a].points_back ? point_back(*N[a].points_back, N[b]) : std::nullopt, N[b].points_back ? point_back(*N[b].points_back, N[a]) : std::nullopt}) {
                if (!p) continue;
                ++count;
                if (!best || *best < *p) best = p;
            }
            f[22] = shared.count(ab);
            f[23] = body[a] >= 0 && body[a] == body[b];
            f[24] = count;
            if (best) {
                f[25] = std::log1p(best->miss);
                f[26] = std::log1p(best->distance);
                f[27] = best->cosine;
            }
        }
        out.links.push_back({static_cast<int>(a), static_cast<int>(b)});
        out.rank.push_back(rank);
        out.link_values.emplace_back();
        for (size_t k = 0; k < kLinkValues; ++k) out.link_values.back()[k] = static_cast<float>(f[k]);
    }
    return out;
}

// ---- step 10: d122_candidates_r1.table, d123_cand_r2

namespace {
    constexpr double kWindowNear = 1000.0, kWindowFar = 2000.0;    // a trunk's window: 45 degrees to 1 m, 30 degrees to 2 m

    double degrees(double radian) { return radian * (180.0 / 3.14159265358979323846); }
    // the arc of a line stands as a 32-bit number in Python's files; volatile, as a compiler may drop the rounding
    double through_float(double x)
    {
        volatile float f = static_cast<float>(x);
        return f;
    }
    Point3 unit(const Point3& v)
    {
        const double r = std::max(norm(v), 1e-9);
        return {v[0] / r, v[1] / r, v[2] / r};
    }

    // d122_walk_r1.part: a line between two places along it, a point every 5 mm at most
    std::vector<Point3> stretch(const std::vector<Point3>& P, double a, double b)
    {
        std::vector<double> s(P.size(), 0);
        for (size_t i = 1; i < P.size(); ++i) s[i] = s[i - 1] + norm(sub(P[i], P[i - 1]));
        const int m = std::max(static_cast<int>((b - a) / 5) + 1, 2);
        std::vector<double> t;
        const double step = (b - a) / (m - 1);
        for (int i = 0; i < m; ++i) t.push_back(i == m - 1 ? b : i * step + a);
        for (double v : s) {
            if (v > a && v < b) t.push_back(v);
        }
        std::sort(t.begin(), t.end());
        t.erase(std::unique(t.begin(), t.end()), t.end());
        std::vector<Point3> out;
        for (double v : t) {
            if (v <= s.front()) {
                out.push_back(P.front());
                continue;
            }
            if (v >= s.back()) {
                out.push_back(P.back());
                continue;
            }
            const size_t j = std::upper_bound(s.begin(), s.end(), v) - s.begin() - 1;
            Point3 p;
            for (int k = 0; k < 3; ++k) p[k] = (P[j + 1][k] - P[j][k]) / (s[j + 1] - s[j]) * (v - s[j]) + P[j][k];
            out.push_back(p);
        }
        return out;
    }
}

std::vector<Parent> WireCell::Clus::InterPieces::possible_parents(const Pieces& pieces, const Image& image, const Geometry& geometry, const Graph& graph,
                                                                  const std::vector<int>& group, size_t near, size_t across, size_t trunks)
{
    const size_t n = pieces.pieces.size();
    if (group.size() != n) raise<ValueError>("InterPieces: %d groups for %d pieces", group.size(), n);
    const Described D = describe(pieces, image, geometry, graph);
    const std::vector<Point3> X = graph_frame(image);
    std::map<int, const Line*> line;
    for (const auto& l : graph.lines) line[l.id] = &l;
    std::map<int, std::vector<size_t>> members;
    for (size_t i = 0; i < n; ++i) members[group[i]].push_back(i);

    std::vector<Parent> out;
    for (const auto& [number, I] : members) {
        std::map<std::pair<size_t, size_t>, Parent> row;
        for (size_t c : I) {
            out.push_back({static_cast<int>(c), Parent::kStart, Parent::start});
            out.push_back({static_cast<int>(c), Parent::kNone, Parent::none});
        }

        // neighbours: the link rule of step 2, as if the interaction were alone
        {
            std::vector<Body_> N;
            std::map<size_t, size_t> at;
            double Q = 0;
            for (size_t c : I) {
                at[c] = N.size();
                N.push_back(D.bodies[c]);
                Q += N.back().Q;
            }
            std::vector<char> large;
            for (size_t j = 0; j < I.size(); ++j) large.push_back(pieces.pieces[I[j]].line >= 0 || N[j].Q >= kLargeShare * Q);
            std::set<std::pair<size_t, size_t>> shared;
            for (const auto& [a, b] : D.shared) {
                const auto i = at.find(a), j = at.find(b);
                if (i != at.end() && j != at.end()) shared.insert({i->second, j->second});
            }
            Distance dist(N);
            for (const auto& [ab, rank] : make_links(N, large, geometry, shared, dist, near, across)) {
                const double d = dist(ab.first, ab.second);
                const size_t a = I[ab.first], b = I[ab.second];
                row[{a, b}] = {static_cast<int>(a), static_cast<int>(b), Parent::neighbour, -1, -1, rank, static_cast<float>(d)};
                row[{b, a}] = {static_cast<int>(b), static_cast<int>(a), Parent::neighbour, -1, -1, rank, static_cast<float>(d)};
            }
        }

        // trunks whose window a piece enters; lines a trunk points back to
        std::map<size_t, std::vector<Point3>> path;
        for (size_t c : I) {
            const Piece& p = pieces.pieces[c];
            if (p.line >= 0) path[c] = stretch(line.at(p.line)->points, through_float(p.arc[0]), through_float(p.arc[1]));
        }
        struct Ball {
            Point3 c{};
            double r{0};
        };
        std::vector<Ball> ball;    // around the points of each piece of I; only to leave out pieces that cannot reach a window
        for (size_t c : I) {
            Ball b;
            const auto& rows = pieces.pieces[c].points;
            for (size_t i : rows) {
                for (int k = 0; k < 3; ++k) b.c[k] += X[i][k] / rows.size();
            }
            for (size_t i : rows) b.r = std::max(b.r, norm(sub(X[i], b.c)));
            b.r += 1e-3;
            ball.push_back(b);
        }
        using Seen = std::tuple<double, int>;                                     // distance, trunk
        using Behind = std::tuple<double, double, int>;                           // angle, distance, trunk
        std::map<size_t, std::map<size_t, Seen>> seen;                            // piece -> holder of a trunk
        std::map<size_t, std::map<size_t, Behind>> behind;                        // holder -> line
        for (size_t t = 0; t < graph.trunks.size(); ++t) {
            const Trunk& T = graph.trunks[t];
            std::optional<std::pair<double, size_t>> holder;
            for (const auto& [c, P] : path) {
                if (std::find(T.lines.begin(), T.lines.end(), pieces.pieces[c].line) == T.lines.end()) continue;
                double d = kInf;
                for (const auto& p : P) d = std::min(d, norm(sub(p, T.start)));
                if (!holder || std::make_pair(d, c) < *holder) holder = {d, c};
            }
            if (!holder) continue;
            const size_t h = holder->second;
            const Point3 axis = unit(T.axis);
            for (size_t j = 0; j < I.size(); ++j) {
                const size_t c = I[j];
                if (c == h) continue;
                const Point3 to = sub(ball[j].c, T.start);
                const double far = norm(to), along = dot(to, axis);
                if (far - ball[j].r > kWindowFar) continue;
                // distance of the centre from the cone of 45 degrees: (across - along) / sqrt(2)
                if (std::sqrt(std::max(far * far - along * along, 0.0)) - along > 1.4143 * ball[j].r) continue;
                double best = kInf;
                for (size_t i : pieces.pieces[c].points) {
                    const Point3 v = sub(X[i], T.start);
                    const double r = norm(v), al = dot(v, axis);
                    if (!(r < best && r <= kWindowFar) || al < 0.7 * r) continue;    // cos 45 = .7071
                    const double angle = degrees(std::atan2(std::sqrt(std::max(r * r - al * al, 0.0)), al));
                    if (angle <= 30 || (angle <= 45 && r <= kWindowNear)) best = r;
                }
                if (!(best < kInf)) continue;
                const Seen s{best, static_cast<int>(t)};
                const auto it = seen[c].emplace(h, s).first;
                it->second = std::min(it->second, s);
            }
            for (const auto& [c, P] : path) {
                if (c == h) continue;
                std::optional<Behind> best;
                double cosine = -2;
                for (const auto& p : P) {
                    const Point3 v = sub(T.start, p);
                    const double r = norm(v), al = dot(v, axis);
                    if (!(r <= kPointBack && (al > 0 || r <= kAtStart))) continue;
                    const double x = std::clamp(al / std::max(r, 1e-9), -1.0, 1.0);
                    if (!(x > cosine)) continue;    // a smaller cosine has no smaller angle
                    cosine = x;
                    const double angle = degrees(std::acos(x));
                    if (!best || angle < std::get<0>(*best)) best = Behind{angle, r, static_cast<int>(t)};
                }
                if (!best) continue;
                const auto it = behind[h].emplace(c, *best).first;
                it->second = std::min(it->second, *best);
            }
        }
        for (const auto& [c, holders] : seen) {
            std::vector<std::tuple<double, int, size_t>> s;
            for (const auto& [h, v] : holders) s.push_back({std::get<0>(v), std::get<1>(v), h});
            std::sort(s.begin(), s.end());
            for (size_t j = 0; j < std::min(s.size(), trunks); ++j) {
                const auto& [d, t, h] = s[j];
                const auto it = row.find({c, h});
                if (it != row.end()) it->second.trunk = t;
                else row[{c, h}] = {static_cast<int>(c), static_cast<int>(h), Parent::trunk_window, t, -1, static_cast<int>(j), static_cast<float>(d)};
            }
        }
        for (const auto& [h, lines] : behind) {
            std::vector<std::tuple<double, size_t, double, int>> s;
            for (const auto& [c, v] : lines) s.push_back({std::get<0>(v), c, std::get<1>(v), std::get<2>(v)});
            std::sort(s.begin(), s.end());
            for (size_t j = 0; j < std::min(s.size(), trunks); ++j) {
                const auto& [angle, c, d, t] = s[j];
                const auto it = row.find({h, c});
                if (it != row.end()) it->second.back = t;
                else row[{h, c}] = {static_cast<int>(h), static_cast<int>(c), Parent::pointed_back, -1, t, static_cast<int>(j), static_cast<float>(d)};
            }
        }
        for (const auto& [ab, p] : row) out.push_back(p);
    }
    std::sort(out.begin(), out.end(), [](const Parent& a, const Parent& b) { return std::tie(a.piece, a.kind, a.parent) < std::tie(b.piece, b.kind, b.parent); });
    return out;
}

// ---- step 11: d122_input_r1 (Line, contact, pairs, job), d123_input_r1

namespace {
    constexpr double kAtEnd = 15.0;    // a contact this near to an end of a line counts as the end

    /// Names of the values that no piece has in common with a link of step 2
    enum {
        r_share = 22, r_body, lg_gap, lg_end_c, lg_end_p, frac_p, both_end, cos_end, cos_tan, cos_gap, dir_c, dir_p,
        tk_any, tk_in, tk_share, tk_lg_r, tk_ang, tk_lg_off, tk_lg_along, bk_any, bk_ok, bk_ang, bk_lg_miss, bk_lg_behind
    };

    /// v as a 16-bit number holds it: nearest, ties to even
    float through_half(float v)
    {
        const double a = std::fabs(static_cast<double>(v));
        if (!(a > 0)) return v;
        double r;
        if (a < 6.103515625e-05) {
            r = std::nearbyint(a * 16777216.0) / 16777216.0;
        }
        else {
            int e;
            const double m = std::frexp(a, &e);
            r = std::ldexp(std::nearbyint(m * 2048.0), e - 11);
            if (r > 65504.0) r = kInf;
        }
        return static_cast<float>(std::copysign(r, v));
    }

    /// The line of a piece: points, way along it, direction from each end into it
    struct Way {
        std::vector<Point3> points;
        std::vector<double> way;
        std::array<Point3, 2> into{};
        struct Place {
            double to_end;
            Point3 from_end, tangent;
        };
        explicit Way(std::vector<Point3> p)
          : points(std::move(p))
          , way(points.size(), 0)
        {
            for (size_t i = 1; i < points.size(); ++i) way[i] = way[i - 1] + norm(sub(points[i], points[i - 1]));
            const size_t n = points.size();
            if (n < 2) return;
            const size_t k = std::max<size_t>(std::min(at(30.0), n - 1), 1);
            into = {unit(sub(points[k], points[0])), unit(sub(points[n - 1 - k], points[n - 1]))};
        }
        size_t at(double s) const { return std::lower_bound(way.begin(), way.end(), s) - way.begin(); }
        Place place(size_t i) const
        {
            const size_t n = points.size();
            const double s = way[i], rest = way.back() - s;
            if (n < 2) return {0, into[0], into[0]};
            const size_t a = std::min(at(s - 15), n - 2), b = std::max(std::min(at(s + 15), n - 1), a + 1);
            return {std::min(s, rest), into[s > rest], unit(sub(points[b], points[a]))};
        }
    };

    struct Contact {
        double gap;
        size_t i, j;    // places in the two pieces
    };
    /// Nearest points of two sets, with the choice Python makes: each point of the smaller set asks the tree of the other
    Contact contact(const std::vector<Point3>& a, const std::vector<Point3>& b, std::optional<Tree>& ta, std::optional<Tree>& tb)
    {
        const bool turn = a.size() > b.size();
        const auto& few = turn ? b : a;
        auto& tree = turn ? ta : tb;
        if (!tree) tree.emplace(turn ? a : b);
        Contact c{kInf, 0, 0};
        for (size_t i = 0; i < few.size() && c.gap > 0; ++i) {
            const auto [j, d] = i ? tree->nearer(few[i], c.gap) : tree->nearest(few[i]);
            if (d < c.gap) c = {d, i, j};
        }
        if (turn) std::swap(c.i, c.j);
        return c;
    }
}  // namespace

const std::array<std::string, kParticleRowValues>& WireCell::Clus::InterPieces::particle_row_names()
{
    static const auto names = [] {
        std::array<std::string, kParticleRowValues> n;
        std::copy_n(link_names().begin(), 24, n.begin());
        const std::array<std::string, 22> more{"lg_gap", "lg_end_c", "lg_end_p", "frac_p", "both_end", "cos_end", "cos_tan", "cos_gap", "dir_c", "dir_p", "tk_any",
                                               "tk_in", "tk_share", "tk_lg_r", "tk_ang", "tk_lg_off", "tk_lg_along", "bk_any", "bk_ok", "bk_ang", "bk_lg_miss", "bk_lg_behind"};
        std::copy(more.begin(), more.end(), n.begin() + 24);
        return n;
    }();
    return names;
}

ParticleInput WireCell::Clus::InterPieces::particle_input(const Pieces& pieces, const Image& image, const Geometry& geometry, const Graph& graph,
                                                          const std::vector<Parent>& parents, const std::vector<int>& holder)
{
    const size_t n = pieces.pieces.size();
    if (holder.size() != graph.trunks.size()) raise<ValueError>("InterPieces: %d holders for %d trunks", holder.size(), graph.trunks.size());
    for (int h : holder) {
        if (h >= static_cast<int>(n)) raise<ValueError>("InterPieces: a trunk in a piece that is none");
    }
    const Described D = describe(pieces, image, geometry, graph);
    const auto& N = D.bodies;
    const std::vector<Point3> X = graph_frame(image);
    ParticleInput out;

    // values of the pieces: this network knows more kinds of lines than there are
    out.pieces.resize(n);
    for (size_t i = 0; i < n; ++i) {
        const auto& v = D.values[i];
        auto& w = out.pieces[i];
        w.fill(0);
        w[0] = static_cast<float>(v[0]);
        w[2] = static_cast<float>(v[1]);
        w[6] = static_cast<float>(v[2]);
        for (size_t k = 3; k < 27; ++k) w[k + 4] = static_cast<float>(v[k]);
    }

    // cells, lines and ends, all in the frame of the graph
    auto floats = [](const Point3& p) { return std::array<float, 3>{static_cast<float>(p[0]), static_cast<float>(p[1]), static_cast<float>(p[2])}; };
    std::map<int, const Line*> by_id;
    for (const auto& l : graph.lines) by_id[l.id] = &l;
    Image framed = image;
    framed.points = X;
    std::vector<std::vector<Point3>> cells(n);
    std::vector<std::optional<Way>> line(n);
    for (size_t i = 0; i < n; ++i) {
        const Piece& p = pieces.pieces[i];
        cells[i] = p.points.size() > 1 ? voxels(framed, p.points) : std::vector<Point3>{X[p.points.at(0)]};
        for (const auto& c : cells[i]) {
            out.cell_piece.push_back(static_cast<int>(i));
            out.cells.push_back(floats(c));
        }
        if (p.line < 0) continue;
        line[i].emplace(stretch(by_id.at(p.line)->points, through_float(p.arc[0]), through_float(p.arc[1])));
        for (int e : {0, 1}) {
            out.end_piece.push_back(static_cast<int>(i));
            out.end_point.push_back(floats(e ? line[i]->points.back() : line[i]->points.front()));
            out.end_direction.push_back(floats(line[i]->into[e]));
        }
    }
    auto skeleton = [&](size_t i) -> const std::vector<Point3>& { return line[i] ? line[i]->points : cells[i]; };

    // trunks; several on one piece: the longest one speaks, unless the row names its own
    std::vector<int> longest(n, -1);
    for (size_t t = 0; t < holder.size(); ++t) {
        if (holder[t] < 0) continue;
        int& l = longest[holder[t]];
        if (l < 0 || graph.trunks[t].length > graph.trunks[l].length) l = static_cast<int>(t);
    }
    struct Cone {
        double share, nearest, off, along;
    };
    struct Back {
        bool ok{false};
        double angle{0}, miss{0}, behind{0};
    };
    std::map<std::pair<int, size_t>, Cone> cones;    // trunk, piece that may hang on it
    std::map<std::pair<int, size_t>, Back> backs;    // trunk, piece it may hang on
    std::vector<Point3> middle(n, Point3{0, 0, 0});
    for (size_t i = 0; i < n; ++i) {
        for (int k = 0; k < 3; ++k) {
            for (const auto& c : cells[i]) middle[i][k] += c[k];
            middle[i][k] /= static_cast<double>(cells[i].size());
        }
    }
    auto cone = [&](int t, size_t i) -> const Cone& {
        const auto [it, fresh] = cones.try_emplace({t, i});
        if (!fresh) return it->second;
        const Point3 axis = unit(graph.trunks[t].axis), &a = graph.trunks[t].start;
        size_t in = 0;
        double best = kInf;
        for (const auto& c : cells[i]) {
            const Point3 v = sub(c, a);
            const double r = norm(v), al = dot(v, axis);
            best = std::min(best, r);
            if (r > kWindowFar || al < 0.7 * r) continue;    // cos 45 = .7071
            const double angle = degrees(std::atan2(std::sqrt(std::max(r * r - al * al, 0.0)), al));
            in += angle <= 30 || (angle <= 45 && r <= kWindowNear);
        }
        const Point3 v = sub(middle[i], a);
        const double r = norm(v), al = dot(v, axis);
        return it->second = {static_cast<double>(in) / cells[i].size(), best, std::sqrt(std::max(r * r - al * al, 0.0)), al};
    };
    auto back = [&](int t, size_t i) -> const Back& {
        const auto [it, fresh] = backs.try_emplace({t, i});
        if (!fresh) return it->second;
        const Point3 axis = unit(graph.trunks[t].axis), &a = graph.trunks[t].start;
        Back& b = it->second;
        double cosine = -2;
        for (const auto& p : skeleton(i)) {
            const Point3 v = sub(a, p);
            const double r = norm(v), al = dot(v, axis);
            if (!(r <= kPointBack && (al > 0 || r <= kAtStart))) continue;
            const double x = std::clamp(al / std::max(r, 1e-9), -1.0, 1.0);
            if (b.ok && !(x > cosine)) continue;    // a smaller cosine has no smaller angle
            cosine = x;
            const double angle = degrees(std::acos(x));
            if (!b.ok || angle < b.angle) b = {true, angle, std::sqrt(std::max(r * r - al * al, 0.0)), r};
        }
        return b;
    };

    // rows
    const Tree all(image.points);
    Distance dist(N);
    std::vector<std::optional<Tree>> trees(n);
    struct Pair {
        std::array<double, 24> f;
        Contact c;
    };
    std::map<std::pair<size_t, size_t>, Pair> known;
    out.rows.resize(parents.size());
    for (size_t r = 0; r < parents.size(); ++r) {
        auto& row = out.rows[r];
        row.fill(0);
        const Parent& R = parents[r];
        if (R.piece < 0 || R.piece >= static_cast<int>(n) || R.parent >= static_cast<int>(n)) raise<ValueError>("InterPieces: a row with a piece that is none");
        if (R.kind == Parent::start || R.kind == Parent::none) continue;
        const size_t a = R.piece, b = R.parent;
        const auto key = std::minmax(a, b);
        auto it = known.find(key);
        if (it == known.end()) {
            const auto [u, v] = key;
            Pair p;
            p.f.fill(0);
            const Wall kind = wall(geometry, N[u].volume, N[v].volume);
            if (kind != kApart) {
                const auto f = pair_values(N[u], N[v], kind, dist(u, v), all);
                std::copy_n(f.begin(), 22, p.f.begin());
            }
            p.f[r_share] = D.shared.count(key);
            p.f[r_body] = D.shower[u] >= 0 && D.shower[u] == D.shower[v];
            p.c = contact(skeleton(u), skeleton(v), trees[u], trees[v]);
            it = known.emplace(key, p).first;
        }
        std::array<double, kParticleRowValues> f{};
        std::copy(it->second.f.begin(), it->second.f.end(), f.begin());
        Contact c = it->second.c;
        if (a != key.first) std::swap(c.i, c.j);

        // the contact, child a and parent b
        f[lg_gap] = std::log1p(c.gap);
        std::optional<Way::Place> pa, pb;
        if (line[a]) {
            pa = line[a]->place(c.i);
            f[lg_end_c] = std::log1p(pa->to_end);
            f[dir_c] = 1;
        }
        if (line[b]) {
            pb = line[b]->place(c.j);
            f[lg_end_p] = std::log1p(pb->to_end);
            f[frac_p] = line[b]->way[c.j] / std::max(line[b]->way.back(), 1e-9);
            f[dir_p] = 1;
        }
        const bool ea = pa && pa->to_end <= kAtEnd, eb = pb && pb->to_end <= kAtEnd;
        if (pa && pb) {
            f[cos_tan] = std::fabs(dot(ea ? pa->from_end : pa->tangent, pb->tangent));
            if (ea && eb) {
                f[both_end] = 1;
                f[cos_end] = -dot(pa->from_end, pb->from_end);
            }
        }
        if (ea && c.gap > 3) f[cos_gap] = dot(sub(skeleton(a)[c.i], skeleton(b)[c.j]), pa->from_end) / c.gap;

        // the parent holds a trunk; the child holds one
        if (const int t = R.trunk >= 0 ? R.trunk : longest[b]; t >= 0 && holder.at(t) >= 0) {
            const Cone& k = cone(t, a);
            f[tk_any] = 1;
            f[tk_in] = R.trunk >= 0;
            f[tk_share] = k.share;
            f[tk_lg_r] = std::log1p(k.nearest);
            f[tk_ang] = degrees(std::atan2(k.off, k.along)) / 180;
            f[tk_lg_off] = std::log1p(k.off);
            f[tk_lg_along] = std::copysign(std::log1p(std::fabs(k.along)), k.along);
        }
        if (const int t = R.back >= 0 ? R.back : longest[a]; t >= 0 && holder.at(t) >= 0) {
            const Back& k = back(t, b);
            f[bk_any] = 1;
            if (k.ok) {
                f[bk_ok] = 1;
                f[bk_ang] = k.angle / 180;
                f[bk_lg_miss] = std::log1p(k.miss);
                f[bk_lg_behind] = std::log1p(k.behind);
            }
        }
        for (size_t k = 0; k < kParticleRowValues; ++k) {
            volatile float x = static_cast<float>(f[k]);
            row[k] = through_half(x);
        }
    }
    return out;
}
