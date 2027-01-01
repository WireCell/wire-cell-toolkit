// See SecondPass.h.  Python: d123_parts2_r5.py (shares, rootsof, make, back).
#include "WireCellClus/SecondPass.h"
#include "WireCellUtil/Exceptions.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>

using namespace WireCell;
using namespace WireCell::Clus;
using namespace WireCell::Clus::SecondPass;
using ParticleTree::kNone;
using ParticleTree::kNumLinks;
using ParticleTree::kSame;
using ParticleTree::kStart;

namespace {
    constexpr size_t kNearInAngle = 4, kInCone = 2;
    constexpr double kTiny = 1e-9, kShort = 1e-3;
    const double kCos10 = std::cos(10 * (M_PI / 180)), kCos20 = std::cos(20 * (M_PI / 180));
    const double kInf = std::numeric_limits<double>::infinity();

    Point3 operator-(const Point3& a, const Point3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
    double dot(const Point3& a, const Point3& b) { return 0.0 + a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }    // never -0, as numpy's sum
    double norm(const Point3& a) { return std::sqrt(dot(a, a)); }
    Point3 cross(const Point3& a, const Point3& b) { return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}; }
    Point3 unit(const Point3& v)
    {
        const double n = norm(v);
        return n > kShort ? Point3{v[0] / n, v[1] / n, v[2] / n} : Point3{0, 0, 0};
    }
    double degrees(double x) { return x * (180 / M_PI); }
    double angle(const Point3& a, const Point3& b) { return degrees(std::atan2(norm(cross(a, b)), dot(a, b))); }
    double lg(double x) { return std::log1p(x); }
    double ratio(double a, double b, double limit) { return std::clamp(std::log((a + 1) / (b + 1)), -limit, limit); }
    bool finite(const Point3& p) { return std::isfinite(p[0]) && std::isfinite(p[1]) && std::isfinite(p[2]); }

    /// A number as 16 bits hold it, ties to even.
    float half(float x)
    {
        if (x == 0 || !std::isfinite(x)) return x;
        const double step = std::ldexp(1.0, std::max(std::ilogb(x), -14) - 10);
        return static_cast<float>(std::nearbyint(x / step) * step);
    }

    // ---- eigenvectors, after LAPACK 3.9 to 3.11: dsytd2, dsteqr, dorm2r, dlartg, dlaev2, dlapy2, dlasr; std::fma where OpenBLAS has it

    double hypotenuse(double x, double y)
    {
        const double w = std::max(std::abs(x), std::abs(y)), z = std::min(std::abs(x), std::abs(y));
        return z == 0 ? w : w * std::sqrt(1 + (z / w) * (z / w));
    }
    struct Turn {
        double c{1}, s{0};
    };
    Turn turn(double f, double g, double& r)
    {
        if (g == 0) {
            r = f;
            return {1, 0};
        }
        if (f == 0) {
            r = std::abs(g);
            return {0, std::copysign(1.0, g)};
        }
        const double low = 1.5e-154, high = 6e153;    // beyond them the squares leave the range of a double
        const double most = std::max(std::abs(f), std::abs(g)), least = std::min(std::abs(f), std::abs(g));
        const double u = least > low && most < high ? 1 : std::max(most, std::numeric_limits<double>::min());
        f /= u;
        g /= u;
        const double d = std::sqrt(f * f + g * g);
        r = std::copysign(d, f);
        const Turn t{std::abs(f) / d, g / r};
        r *= u;
        return t;
    }
    /// The symmetric 2 x 2 matrix (a b; b c): the larger eigenvalue (by size) first, and its vector.
    Turn two_by_two(double a, double b, double c, double& first, double& second)
    {
        const double sm = a + c, df = a - c, adf = std::abs(df), tb = b + b, ab = std::abs(tb);
        const double most = std::abs(a) > std::abs(c) ? a : c, least = std::abs(a) > std::abs(c) ? c : a;
        const double rt = adf > ab ? adf * std::sqrt(1 + (ab / adf) * (ab / adf)) : adf < ab ? ab * std::sqrt(1 + (adf / ab) * (adf / ab)) : ab * std::sqrt(2.0);
        int sign1 = 1;
        if (sm == 0) {
            first = 0.5 * rt;
            second = -0.5 * rt;
        }
        else {
            sign1 = sm < 0 ? -1 : 1;
            first = sm < 0 ? 0.5 * (sm - rt) : 0.5 * (sm + rt);
            second = (most / first) * least - (b / first) * b;
        }
        const int sign2 = df >= 0 ? 1 : -1;
        const double cs = df >= 0 ? df + rt : df - rt;
        Turn t;
        if (std::abs(cs) > ab) {
            const double ct = -tb / cs;
            t.s = 1 / std::sqrt(1 + ct * ct);
            t.c = ct * t.s;
        }
        else if (ab != 0) {
            const double tn = -cs / tb;
            t.c = 1 / std::sqrt(1 + tn * tn);
            t.s = tn * t.c;
        }
        return sign1 == sign2 ? Turn{-t.s, t.c} : t;
    }
    using Matrix = std::array<std::array<double, 3>, 3>;
    /// Columns j and j + 1 turned.
    void apply(Matrix& z, int j, const Turn& t)
    {
        if (t.c == 1 && t.s == 0) return;
        for (auto& row : z) {
            const double x = row[j + 1];
            row[j + 1] = t.c * x - t.s * row[j];
            row[j] = t.s * x + t.c * row[j];
        }
    }
    /// Diagonal d and side e to eigenvalues and vectors: dsteqr for three rows (nothing is scaled, numbers near the ends of the range are not expected).
    void tridiagonal(std::array<double, 3>& d, std::array<double, 2>& e, Matrix& z)
    {
        const double eps = std::numeric_limits<double>::epsilon() / 2, eps2 = eps * eps, least = std::numeric_limits<double>::min();
        constexpr int n = 3, most = 90;
        z = {{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
        int steps = 0;
        std::array<Turn, 2> turns;
        for (int next = 0; next < n && steps < most;) {
            if (next > 0) e[next - 1] = 0;
            int m = next;
            for (; m < n - 1; ++m) {
                const double t = std::abs(e[m]);
                if (t == 0) break;
                if (t <= std::sqrt(std::abs(d[m])) * std::sqrt(std::abs(d[m + 1])) * eps) {
                    e[m] = 0;
                    break;
                }
            }
            int l = next, end = m;
            next = m + 1;
            if (l == end) continue;
            if (std::abs(d[end]) < std::abs(d[l])) std::swap(l, end);
            // up: QL, l rises to end; else QR, l falls to it.  e between k and its neighbour on the way is e[k - back]
            const bool up = end > l;
            const int way = up ? 1 : -1, back = up ? 0 : 1;
            while (up ? l <= end : l >= end) {
                for (m = l; m != end; m += way) {
                    const double t = std::abs(e[m - back]);
                    if (t * t <= (eps2 * std::abs(d[m])) * std::abs(d[m + way]) + least) break;
                }
                if (m != end) e[m - back] = 0;
                double p = d[l];
                if (m == l) {
                    l += way;
                    continue;
                }
                if (m == l + way) {
                    const int i = std::min(l, m);
                    const Turn t = two_by_two(d[i], e[i], d[i + 1], d[i], d[i + 1]);
                    apply(z, i, t);
                    e[i] = 0;
                    l += 2 * way;
                    continue;
                }
                if (steps == most) break;
                ++steps;
                double g = (d[l + way] - p) / (2 * e[l - back]), r = hypotenuse(g, 1);
                g = d[m] - p + (e[l - back] / (g + std::copysign(r, g)));
                Turn t{1, 1};
                p = 0;
                for (int k = m; k != l; k -= way) {    // from k to its neighbour towards l
                    const int i = k - way, side = std::min(i, k);
                    const double f = t.s * e[side], b = t.c * e[side];
                    t = turn(g, f, r);
                    if (k != m) e[k - back] = r;
                    g = d[k] - p;
                    r = (d[i] - g) * t.s + 2 * t.c * b;
                    p = t.s * r;
                    d[k] = g + p;
                    g = t.c * r - b;
                    turns[side] = {t.c, up ? -t.s : t.s};
                }
                for (int k = m; k != l; k -= way) apply(z, std::min(k, k - way), turns[std::min(k, k - way)]);
                d[l] -= p;
                e[l - back] = g;
            }
        }
        if (steps >= most) raise<ValueError>("SecondPass: no eigenvectors");
        for (int i = 0; i < n - 1; ++i) {
            const int k = std::min_element(d.begin() + i, d.end()) - d.begin();
            if (k == i) continue;
            std::swap(d[k], d[i]);
            for (auto& row : z) std::swap(row[k], row[i]);
        }
    }

    // ---- names

    enum { DQ_MED = 2, TK_Q1 = 10 };
    const std::array<std::string, 15> kFit{"n_fit", "len_mm", "dq_med", "dq_a", "dq_b", "dq_iqr", "in_trunk", "in_body", "tk_here", "tk_core_mm", "tk_q1", "tk_q2", "tk_q3", "tk_q4", "tk_q5"};
    bool in_log(size_t i) { return i < 6 || i > 8; }    // all but in_trunk, in_body and tk_here

    /// The fit values of a piece as the second network reads them: 15 numbers, 0 where not known, and whether the charge and the trunk's are known.
    std::array<double, 17> fit_numbers(const std::array<float, FitValues::kFitValues>& fit)
    {
        static const auto place = [] {
            std::array<size_t, 15> p{};
            const auto& all = FitValues::names();
            for (size_t i = 0; i < p.size(); ++i) {
                p[i] = std::find(all.begin(), all.end(), kFit[i]) - all.begin();
                if (p[i] == all.size()) raise<LogicError>("SecondPass: no fit value %s", kFit[i]);
            }
            return p;
        }();
        std::array<double, 17> r{};
        for (size_t i = 0; i < place.size(); ++i) {
            const double v = fit[place[i]];
            const bool known = std::isfinite(v);
            r[i] = !known ? 0 : in_log(i) ? lg(std::max(v, 0.0)) : v;
            if (i == DQ_MED) r[15] = known;
            if (i == TK_Q1) r[16] = known;
        }
        return r;
    }

    enum RowNumber {
        ANG, LG_ANG, COS, LG_ANG_NEAR, LG_R_RATIO, LG_OFF, LG_NEAR_RATIO, IN10, IN20, REV10, REV20, TUBE50, TUBE100, ANG_AXES, LG_GAP, POS_Q, LG_Q_END, LG_C_END, ANG_POINT, ANG_LEAVE, LG_LEVER,
        IN20_P, LG_E_GAP, ANG_E, IN20_E, LG_Q_RATIO, LARGER, SAME_DV, PJ_MAX, PJ_BACK, PJ_MEAN, P_PAR, LG_P_PAR, HAS_ROW, P_LINK, IS_P1 = P_LINK + kNumLinks, SIBLING, BELOW, GRAND, ROW_NUMBERS
    };
    static_assert(ROW_NUMBERS == kRowValues);

    // ---- small helpers

    /// The first piece of the part that each piece belongs to.
    std::vector<int> first_pieces(const Tree& t)
    {
        const int n = t.parent.size();
        if (t.link.size() != t.parent.size()) raise<ValueError>("SecondPass: %d parents, %d links", n, t.link.size());
        std::vector<int> g(n);
        for (int i = 0; i < n; ++i) {
            if (t.parent[i] < kNone || t.parent[i] >= n || t.parent[i] == i) raise<ValueError>("SecondPass: a parent that does not exist");
            g[i] = t.link[i] == kSame && t.parent[i] >= 0 ? t.parent[i] : i;
        }
        for (int i = 0; i < n; ++i) {
            int r = i, steps = 0;
            while (g[r] != r) {
                r = g[r];
                if (++steps > n) raise<ValueError>("SecondPass: a loop in the tree");
            }
            g[i] = r;
        }
        return g;
    }

    /// Log share of a row among the rows of its piece, and of each link allowed in it.
    struct Shares {
        std::vector<double> parent;
        std::vector<std::array<double, kNumLinks>> link;
    };
    Shares shares(int npieces, const Rows& rows)
    {
        const size_t n = rows.child.size();
        Shares r;
        r.parent.resize(n);
        r.link.resize(n);
        std::vector<double> top(npieces, -kInf), sum(npieces, 0);
        for (size_t i = 0; i < n; ++i) top[rows.child[i]] = std::max(top[rows.child[i]], double(rows.parent_score[i]));
        for (size_t i = 0; i < n; ++i) {
            r.parent[i] = rows.parent_score[i] - top[rows.child[i]];
            sum[rows.child[i]] += std::exp(r.parent[i]);
        }
        for (size_t i = 0; i < n; ++i) {
            r.parent[i] -= std::log(sum[rows.child[i]]);
            double most = -kInf, all = 0;
            auto& z = r.link[i];
            for (int k = 0; k < kNumLinks; ++k) {
                z[k] = ParticleTree::allowed(rows.parent[i], k) ? double(rows.link_score[i * kNumLinks + k]) : -kInf;
                most = std::max(most, z[k]);
            }
            for (auto& x : z) all += std::exp(x -= most);
            for (auto& x : z) x -= std::log(all);
        }
        return r;
    }

    void check(const Pieces& p, const Rows& rows, const Tree& tree)
    {
        const size_t n = p.kind.size(), m = rows.child.size();
        if (n == 0 || p.volume.size() != n || p.interaction.size() != n || p.charge.size() != n || p.fit.size() != n || tree.parent.size() != n) raise<ValueError>("SecondPass: numbers of pieces that do not fit together");
        if (p.cells.size() != p.cell_piece.size()) raise<ValueError>("SecondPass: %d cells, %d pieces of cells", p.cells.size(), p.cell_piece.size());
        if (rows.parent.size() != m || rows.parent_score.size() != m || rows.link_score.size() != m * kNumLinks) raise<ValueError>("SecondPass: %d rows, and another number of parents or scores", m);
        for (size_t i = 0; i < n; ++i) {
            if (p.kind[i] < 0 || p.kind[i] > 2) raise<ValueError>("SecondPass: kind %d of a piece", p.kind[i]);
            if (p.interaction[i] < 0 || p.interaction[i] >= int(p.starts.size())) raise<ValueError>("SecondPass: a piece of an interaction without a start");
            if (!std::isfinite(p.charge[i])) raise<ValueError>("SecondPass: a charge that is not finite");
        }
        for (int c : p.cell_piece) {
            if (c < 0 || c >= int(n)) raise<ValueError>("SecondPass: a cell of a piece that does not exist");
        }
        for (const auto* v : {&p.cells, &p.starts}) {
            for (const auto& x : *v) {
                if (!finite(x)) raise<ValueError>("SecondPass: a place that is not finite");
            }
        }
        for (size_t i = 0; i < m; ++i) {
            if (rows.child[i] < 0 || rows.child[i] >= int(n) || rows.parent[i] < kNone || rows.parent[i] >= int(n) || rows.parent[i] == rows.child[i]) raise<ValueError>("SecondPass: a row that names a piece that does not exist");
        }
        for (const auto* v : {&rows.parent_score, &rows.link_score}) {
            for (float s : *v) {
                if (!std::isfinite(s)) raise<ValueError>("SecondPass: a score that is not finite");
            }
        }
    }
}  // namespace

const std::array<std::string, kPartValues>& SecondPass::part_names()
{
    static const auto names = [] {
        std::array<std::string, kPartValues> r{"lg_q", "q_share", "lg_rank", "lg_np", "lg_n_line", "lg_n_shower", "lg_n_clump", "qs_line", "qs_shower", "qs_clump", "lg_r_cen", "lg_r_near", "lg_r_far", "lg_len", "lg_w2", "lg_w3", "linearity",
                                               "cos_axis_start", "lg_miss_start", "dir_ok", "lg_q_mm", "lg_q50", "lg_q100", "p_start", "p_none", "p_best_part", "p_same_in", "p_same_min", "p1_start", "p1_none", "p1_depth", "n_kids", "lg_nparts", "lg_qint"};
        size_t i = 34;
        for (const std::string where : {"root", "near"}) {
            for (const auto& f : kFit) r[i++] = where + "_" + f;
            for (size_t f : {DQ_MED, TK_Q1}) r[i++] = where + "_k_" + kFit[f];
        }
        return r;
    }();
    return names;
}

const std::array<std::string, kRowValues>& SecondPass::row_names()
{
    static const std::array<std::string, kRowValues> names{"ang", "lg_ang", "cos", "lg_ang_near", "lg_r_ratio", "lg_off", "lg_near_ratio", "in10", "in20", "rev10", "rev20", "tube50", "tube100", "ang_axes", "lg_gap", "pos_q",
                                                           "lg_q_end", "lg_c_end", "ang_point", "ang_leave", "lg_lever", "in20_p", "lg_e_gap", "ang_e", "in20_e", "lg_q_ratio", "larger", "same_dv", "pj_max", "pj_back", "pj_mean", "p_par",
                                                           "lg_p_par", "has_row", "p_link0", "p_link1", "p_link2", "p_link3", "p_link4", "p_link5", "p_link6", "p_link7", "p_link8", "is_p1", "sibling", "below", "grand"};
    return names;
}

SecondPass::Axes SecondPass::axes_of(const Matrix& a)
{
    std::array<double, 3> d{a[0][0], a[1][1], a[2][2]};
    double b32 = a[2][1], tau = 0, v = 0;
    std::array<double, 2> e{a[1][0], 0};
    if (a[2][0] != 0) {    // one reflection takes the corner away
        const double al = a[1][0], be = -std::copysign(hypotenuse(al, a[2][0]), al);
        tau = (be - al) / be;
        v = a[2][0] * (1 / (al - be));
        e[0] = be;
        const double t2 = tau * v;
        const double y1 = std::fma(tau, b32 * v, std::fma(tau, d[1], 0.0)), y2 = std::fma(t2, d[2], std::fma(tau, b32, 0.0));
        const double alpha = -0.5 * tau * std::fma(y2, v, y1), w1 = std::fma(alpha, 1.0, y1), w2 = std::fma(alpha, v, y2);
        d[1] = std::fma(-1.0, w1, std::fma(-w1, 1.0, d[1]));
        b32 = std::fma(-v, w1, std::fma(-w2, 1.0, b32));
        d[2] = std::fma(-v, w2, std::fma(-w2, v, d[2]));
    }
    e[1] = b32;
    Axes r;
    tridiagonal(d, e, r.vector);
    r.value = d;
    if (tau != 0) {
        for (int j = 0; j < 3; ++j) {
            const double q = -tau * (r.vector[2][j] * v + r.vector[1][j]);
            r.vector[1][j] = std::fma(q, 1.0, r.vector[1][j]);
            r.vector[2][j] = std::fma(q, v, r.vector[2][j]);
        }
    }
    return r;
}

Parts SecondPass::make_parts(const Pieces& event, const Rows& rows, const Tree& tree)
{
    check(event, rows, tree);
    const int npieces = event.kind.size(), nrows = rows.child.size();
    const auto first = first_pieces(tree);

    // parts, numbered by their first piece; what they hang from
    Parts out;
    auto& root = out.first_piece;
    std::vector<int> part(npieces, -1);
    for (int i = 0; i < npieces; ++i) {
        if (first[i] != i) continue;
        part[i] = root.size();
        root.push_back(i);
    }
    for (int i = 0; i < npieces; ++i) part[i] = part[first[i]];
    const int n = root.size();
    std::vector<int> hangs(n);
    for (int a = 0; a < n; ++a) hangs[a] = tree.parent[root[a]] >= 0 ? part[tree.parent[root[a]]] : tree.parent[root[a]];
    std::vector<int> depth(n, 0), kids(n, 0);
    for (int a = 0; a < n; ++a) {
        if (hangs[a] >= 0) ++kids[hangs[a]];
        for (int x = hangs[a]; x >= 0; x = hangs[x]) {
            if (++depth[a] > n) raise<ValueError>("SecondPass: a loop in the tree");
        }
    }

    // charge, place by charge in the interaction, the piece with the most charge
    std::vector<double> q(npieces), weight(npieces), charge(n, 0), heavy(n, 0), charge_all(event.starts.size(), 0);
    std::vector<int> of(n), count(event.starts.size(), 0), size(n, 0), big(n, -1), rank(n);
    std::array<std::vector<double>, 3> charge_kind;
    std::array<std::vector<int>, 3> count_kind;
    for (int k = 0; k < 3; ++k) {
        charge_kind[k].assign(n, 0);
        count_kind[k].assign(n, 0);
    }
    for (int i = 0; i < npieces; ++i) {
        const int a = part[i];
        q[i] = std::max(double(event.charge[i]), 0.0);
        weight[i] = std::max(q[i], 1.0);
        charge[a] += q[i];
        heavy[a] += weight[i];
        charge_kind[event.kind[i]][a] += q[i];
        ++count_kind[event.kind[i]][a];
        ++size[a];
        if (big[a] < 0 || q[i] > q[big[a]]) big[a] = i;
    }
    std::vector<std::vector<int>> members(event.starts.size());    // parts of an interaction
    for (int a = 0; a < n; ++a) {
        of[a] = event.interaction[root[a]];
        charge_all[of[a]] += charge[a];
        ++count[of[a]];
        members[of[a]].push_back(a);
    }
    auto by_rank = members;
    for (auto& m : by_rank) {
        std::stable_sort(m.begin(), m.end(), [&](int a, int b) { return charge[a] > charge[b]; });
        for (size_t i = 0; i < m.size(); ++i) rank[m[i]] = i;
    }

    // cells, sorted by part; centre, axes, ends
    std::vector<int> cells_of(npieces, 0), from(n + 1, 0);
    for (int c : event.cell_piece) {
        ++cells_of[c];
        ++from[part[c] + 1];
    }
    for (int a = 0; a < n; ++a) {
        if (from[a + 1] == 0) raise<ValueError>("SecondPass: a part without a cell");
        from[a + 1] += from[a];
    }
    const int ncells = event.cells.size();
    std::vector<Point3> cell(ncells), toward(ncells);    // toward: direction seen from the start
    std::vector<int> cell_piece(ncells);
    std::vector<double> w(ncells), away(ncells);
    {
        auto at = from;
        for (int i = 0; i < ncells; ++i) {
            const int p = event.cell_piece[i], k = at[part[p]]++;
            cell[k] = event.cells[i];
            cell_piece[k] = p;
            w[k] = weight[p] / cells_of[p];
        }
    }
    struct Shape {
        Point3 centre, seen, seen_unit, axis, near, near_unit, end;    // seen: centre from the start; near: cell nearest to the start; end: last cell along the axis
        double weight{0}, distance{0}, near_distance{0}, far_distance{0}, low{0}, high{0}, along{0}, wide{0}, thin{0}, length{0}, near50{0}, near100{0};
        bool point{false};
        int near_cell{0};
    };
    std::vector<Shape> shape(n);
    for (int a = 0; a < n; ++a) {
        auto& s = shape[a];
        const Point3& start = event.starts[of[a]];
        Point3 sum{0, 0, 0};
        s.near_cell = from[a];
        for (int i = from[a]; i < from[a + 1]; ++i) {
            const Point3 d = cell[i] - start;
            away[i] = norm(d);
            for (int k = 0; k < 3; ++k) {
                toward[i][k] = d[k] / std::max(away[i], kTiny);
                sum[k] += w[i] * cell[i][k];
            }
            s.weight += w[i];
            if (away[i] < away[s.near_cell]) s.near_cell = i;
            s.far_distance = std::max(s.far_distance, away[i]);
        }
        for (int k = 0; k < 3; ++k) s.centre[k] = sum[k] / s.weight;
        Matrix spread{};
        for (int i = from[a]; i < from[a + 1]; ++i) {
            const Point3 d = cell[i] - s.centre;
            for (int j = 0; j < 3; ++j) {
                for (int k = 0; k < 3; ++k) spread[j][k] += w[i] * d[j] * d[k];
            }
        }
        for (auto& r : spread) {
            for (auto& x : r) x /= s.weight;
        }
        const auto axes = axes_of(spread);
        s.thin = std::sqrt(std::max(axes.value[0], 0.0));
        s.wide = std::sqrt(std::max(axes.value[1], 0.0));
        s.along = std::sqrt(std::max(axes.value[2], 0.0));
        s.axis = {axes.vector[0][2], axes.vector[1][2], axes.vector[2][2]};
        s.near = cell[s.near_cell];
        s.near_distance = away[s.near_cell];
        s.seen = s.centre - start;
        s.distance = norm(s.seen);
        s.seen_unit = unit(s.seen);
        s.near_unit = unit(s.near - start);
        double sign = dot(s.centre - s.near, s.axis);    // the axis points away from the near end
        if (!(std::abs(sign) > kShort)) sign = dot(s.seen, s.axis);
        if (sign < 0) s.axis = {-s.axis[0], -s.axis[1], -s.axis[2]};
        s.point = s.along < kShort;
        if (s.point) s.axis = s.seen_unit;
        int last = from[a];
        for (int i = from[a]; i < from[a + 1]; ++i) {
            const double x = dot(cell[i] - s.centre, s.axis), d = norm(cell[i] - s.near);
            if (i == from[a]) s.low = s.high = x;
            s.low = std::min(s.low, x);
            if (x > s.high) {
                s.high = x;
                last = i;
            }
            if (d < 50) s.near50 += w[i];
            if (d < 100) s.near100 += w[i];
        }
        s.end = cell[last];
        s.length = s.high - s.low;
    }
    /// share of part a inside the cones of 10 and 20 degrees from the start around the direction of part b
    auto in_cones = [&](int a, int b) {
        const Point3 u = shape[b].seen_unit;
        double in10 = 0, in20 = 0;
        for (int i = from[a]; i < from[a + 1]; ++i) {
            const double c = dot(toward[i], u);
            in10 += w[i] * (c >= kCos10);
            in20 += w[i] * (c >= kCos20);
        }
        return std::array<float, 2>{static_cast<float>(in10 / shape[a].weight), static_cast<float>(in20 / shape[a].weight)};
    };

    // the first pass's opinion
    const auto share = shares(npieces, rows);
    std::vector<char> of_root(nrows);
    std::vector<double> p_start(n, 0), p_none(n, 0), p_in(npieces, 1), p_in_min(n, 1), p_in_sum(n, 0);
    std::vector<std::array<double, kNumLinks>> outside(n);    // links to START and NONE
    for (auto& x : outside) x.fill(0);
    std::vector<int> row_in(npieces, -1);
    for (int r = 0; r < nrows; ++r) {
        const int c = rows.child[r], a = part[c], p = rows.parent[r];
        of_root[r] = root[a] == c;
        if (tree.link[c] == kSame && p == tree.parent[c] && row_in[c] < 0) row_in[c] = r;
        if (!of_root[r] || p >= 0) continue;
        (p == kStart ? p_start : p_none)[a] += std::exp(share.parent[r]);
        for (int k = 0; k < kNumLinks; ++k) outside[a][k] += std::exp(share.parent[r]) * std::exp(share.link[r][k]);
    }
    for (int i = 0; i < npieces; ++i) {
        if (tree.link[i] == kSame) p_in[i] = row_in[i] < 0 ? 0 : std::exp(share.parent[row_in[i]] + share.link[row_in[i]][kSame]);
        p_in_min[part[i]] = std::min(p_in_min[part[i]], p_in[i]);
        p_in_sum[part[i]] += p_in[i] * weight[i];
    }

    // which parts may be the parent of a part
    struct Pair {
        int why{0};
        double most{0}, mean{0}, parent{0};
        bool has_row{false};
        std::array<double, kNumLinks> link{};
    };
    std::vector<std::map<int, Pair>> pairs(n);
    for (int r = 0; r < nrows; ++r) {
        if (rows.parent[r] < 0) continue;
        const int c = rows.child[r], a = part[c], b = part[rows.parent[r]];
        if (a == b) continue;
        if (of[a] != of[b]) raise<ValueError>("SecondPass: a row between two interactions");
        auto& p = pairs[a][b];
        const double x = std::exp(share.parent[r]), same = std::exp(share.parent[r] + share.link[r][kSame]);
        p.why |= kFirstRow;
        p.has_row = true;
        p.most = std::max(p.most, same);
        p.mean += same * weight[c];
        if (!of_root[r]) continue;
        p.parent += x;
        for (int k = 0; k < kNumLinks; ++k) p.link[k] += x * std::exp(share.link[r][k]);
    }
    for (int a = 0; a < n; ++a) {
        if (hangs[a] >= 0) {
            if (of[a] != of[hangs[a]]) raise<ValueError>("SecondPass: a parent in another interaction");
            pairs[a][hangs[a]].why |= kFirstParent;
        }
        std::vector<std::pair<double, int>> larger;    // angle, part
        for (int b : members[of[a]]) {
            if (rank[b] < rank[a]) larger.emplace_back(degrees(std::acos(std::clamp(dot(shape[a].seen_unit, shape[b].seen_unit), -1.0, 1.0))), b);
        }
        const size_t k = std::min(kNearInAngle, larger.size());
        std::partial_sort(larger.begin(), larger.begin() + k, larger.end());
        for (size_t i = 0; i < k; ++i) pairs[a][larger[i].second].why |= kAngle;
        size_t found = 0;
        for (int i = 0; i < rank[a] && found < kInCone; ++i) {
            const int b = by_rank[of[a]][i];
            if (in_cones(a, b)[0] < 0.5f) continue;
            pairs[a][b].why |= kCone;
            ++found;
        }
    }

    // rows
    std::vector<int> begin(n + 1, 0);
    for (int a = 0; a < n; ++a) begin[a + 1] = begin[a] + 2 + pairs[a].size();
    const int nout = begin[n];
    out.child.resize(nout);
    out.parent.resize(nout);
    out.why.assign(nout, 0);
    out.numbers.assign(nout, {});
    std::vector<std::vector<int>> by_parent(n);
    std::vector<double> best(n, 0);
    for (int a = 0; a < n; ++a) {
        for (int r = begin[a]; r < begin[a + 1]; ++r) out.child[r] = a;
        for (int none = 0; none < 2; ++none) {
            const int r = begin[a] + none;
            auto& e = out.numbers[r];
            out.parent[r] = none ? kNone : kStart;
            e[P_PAR] = none ? p_none[a] : p_start[a];
            e[LG_P_PAR] = std::log(std::max(e[P_PAR], 1e-6f));
            e[IS_P1] = hangs[a] == out.parent[r];
            for (int k = 0; k < kNumLinks; ++k) {
                if (ParticleTree::allowed(out.parent[r], k)) e[P_LINK + k] = outside[a][k];
            }
        }
        int r = begin[a] + 2;
        const auto& s = shape[a];
        for (const auto& [b, p] : pairs[a]) {
            const auto& t = shape[b];
            auto& e = out.numbers[r];
            out.parent[r] = b;
            out.why[r] = p.why;
            by_parent[b].push_back(r++);
            const double th = angle(s.seen_unit, t.seen_unit);
            e[ANG] = th / 180;
            e[LG_ANG] = lg(th);
            e[COS] = dot(s.seen_unit, t.seen_unit);
            e[LG_ANG_NEAR] = lg(angle(s.near_unit, t.near_unit));
            e[LG_R_RATIO] = ratio(s.distance, t.distance, 4);
            e[LG_OFF] = lg(norm(cross(s.seen, t.seen_unit)));
            e[LG_NEAR_RATIO] = ratio(s.near_distance, t.near_distance, 6);
            const auto in = in_cones(a, b), reversed = in_cones(b, a);
            e[IN10] = in[0];
            e[IN20] = in[1];
            e[REV10] = reversed[0];
            e[REV20] = reversed[1];
            e[ANG_AXES] = angle(s.axis, t.axis) / 180;
            e[LG_Q_RATIO] = ratio(charge[a], charge[b], 10);
            e[LARGER] = rank[b] < rank[a];
            e[SAME_DV] = event.volume[big[a]] == event.volume[big[b]];
            e[IS_P1] = hangs[a] == b;
            e[SIBLING] = hangs[a] == hangs[b];
            e[GRAND] = hangs[a] >= 0 && hangs[hangs[a]] == b;
            for (int x = hangs[b]; x >= 0; x = hangs[x]) {
                if (x == a) e[BELOW] = 1;
            }
            const auto back = pairs[b].find(a);
            e[PJ_MAX] = p.most;
            e[PJ_BACK] = back == pairs[b].end() ? 0 : back->second.most;
            e[PJ_MEAN] = p.mean / std::max(heavy[a], kTiny);
            e[HAS_ROW] = p.has_row;
            e[P_PAR] = p.parent;
            e[LG_P_PAR] = std::log(std::max(p.parent, 1e-6));
            for (int k = 0; k < kNumLinks; ++k) e[P_LINK + k] = p.link[k];
            best[a] = std::max(best[a], double(e[P_PAR]));
        }
    }
    // the nearest cells of two parts, and what follows from them
    for (int b = 0; b < n; ++b) {
        if (by_parent[b].empty()) continue;
        const auto& t = shape[b];
        const InterPieces::Tree near({cell.begin() + from[b], cell.begin() + from[b + 1]});
        for (int r : by_parent[b]) {
            const int a = out.child[r];
            const auto& s = shape[a];
            auto& e = out.numbers[r];
            double gap = kInf, all = 0, in50 = 0, in100 = 0, from_near = 0, from_end = 0;
            int here = from[a], there = from[b];
            for (int i = from[a]; i < from[a + 1]; ++i) {    // the first cell of the child at the smallest distance
                const auto [k, d] = std::isinf(gap) ? near.nearest(cell[i]) : near.nearer(cell[i], gap);
                if (!(d < gap)) continue;
                gap = d;
                here = i;
                there = from[b] + k;
            }
            const Point3 leave = cell[there], lever = s.centre - leave, lever_end = s.centre - t.end, to = unit(lever), to_end = unit(lever_end);
            for (int i = from[a]; i < from[a + 1]; ++i) {
                const double d = norm(cross(cell[i] - t.centre, t.axis));
                const Point3 x = cell[i] - leave, y = cell[i] - t.end;
                all += w[i];
                in50 += w[i] * (d < 50);
                in100 += w[i] * (d < 100);
                from_near += w[i] * (dot(x, to) >= kCos20 * norm(x) - 1e-6);
                from_end += w[i] * (dot(y, to_end) >= kCos20 * norm(y) - 1e-6);
            }
            e[LG_GAP] = lg(gap);
            e[TUBE50] = in50 / all;
            e[TUBE100] = in100 / all;
            e[IN20_P] = from_near / all;
            e[IN20_E] = from_end / all;
            e[POS_Q] = t.length > 1 ? (dot(leave - t.centre, t.axis) - t.low) / t.length : 0.5;
            e[LG_Q_END] = lg(norm(leave - t.end));
            e[LG_C_END] = lg(norm(cell[here] - s.near));
            e[ANG_POINT] = angle(s.axis, to) / 180;
            e[ANG_LEAVE] = angle(t.axis, to) / 180;
            e[LG_LEVER] = lg(norm(lever));
            e[ANG_E] = angle(s.axis, to_end) / 180;
            e[LG_E_GAP] = lg(norm(s.near - t.end));
        }
    }
    for (auto& e : out.numbers) {
        for (auto& x : e) {
            if (!std::isfinite(x)) raise<ValueError>("SecondPass: a number of a row that is not finite");
            x = half(x);
        }
    }

    // numbers of the parts
    out.values.resize(n);
    for (int a = 0; a < n; ++a) {
        const auto& s = shape[a];
        const int i = of[a];
        out.interaction.push_back(i);
        out.kind.push_back(event.kind[big[a]]);
        out.charge.push_back(charge[a]);
        const double most = std::max(charge[a], kTiny);
        const std::array<double, 34> v{
            lg(charge[a]), charge[a] / std::max(charge_all[i], kTiny), lg(rank[a]), lg(size[a]), lg(count_kind[0][a]), lg(count_kind[1][a]), lg(count_kind[2][a]), charge_kind[0][a] / most, charge_kind[1][a] / most, charge_kind[2][a] / most,
            lg(s.distance), lg(s.near_distance), lg(s.far_distance), lg(s.length), lg(s.wide), lg(s.thin), s.point ? 1 : 1 - s.wide / std::max(s.along, kShort), dot(s.axis, s.seen_unit), lg(norm(cross(event.starts[i] - s.centre, s.axis))),
            double(s.distance > kShort), lg(charge[a] / std::max(s.length, 10.0)), lg(s.near50), lg(s.near100), p_start[a], p_none[a], best[a], p_in_sum[a] / heavy[a], p_in_min[a], double(hangs[a] == kStart), double(hangs[a] == kNone),
            lg(depth[a]), lg(kids[a]), lg(count[i]), lg(charge_all[i])};
        auto at = std::copy(v.begin(), v.end(), out.values[a].begin());
        for (int p : {root[a], cell_piece[s.near_cell]}) {
            const auto f = fit_numbers(event.fit[p]);
            at = std::copy(f.begin(), f.end(), at);
        }
        for (float x : out.values[a]) {
            if (!std::isfinite(x)) raise<ValueError>("SecondPass: a number of a part that is not finite");
        }
    }
    return out;
}

Question SecondPass::question(const Parts& parts)
{
    const size_t n = parts.first_piece.size(), m = parts.child.size();
    if (parts.interaction.size() != n || parts.kind.size() != n || parts.values.size() != n || parts.parent.size() != m || parts.numbers.size() != m) raise<ValueError>("SecondPass: parts that do not fit together");
    Question q;
    q.parts = n;
    q.rows = m;
    for (size_t a = 0; a < n; ++a) {
        if (parts.interaction[a] < 0) raise<ValueError>("SecondPass: interaction %d", parts.interaction[a]);
        q.xn.insert(q.xn.end(), parts.values[a].begin(), parts.values[a].end());
        q.kind.push_back(parts.kind[a]);
        q.interactions = std::max<int64_t>(q.interactions, parts.interaction[a] + 1);
    }
    for (size_t r = 0; r < m; ++r) {
        const int a = parts.child[r], b = parts.parent[r];
        if (a < 0 || a >= int(n) || b < kNone || b >= int(n)) raise<ValueError>("SecondPass: a row that names a part that does not exist");
        q.xe.insert(q.xe.end(), parts.numbers[r].begin(), parts.numbers[r].end());
        q.c.push_back(a);
        q.p.push_back(b >= 0 ? b : static_cast<int64_t>(n) + 2 * parts.interaction[a] + (b == kNone));
        q.ck.push_back(b >= 0 ? 2 : b == kNone);
    }
    return q;
}

SecondPass::Tree SecondPass::put_back(const Parts& parts, const Tree& tree, const std::vector<float>& parent_score, const std::vector<float>& link_score)
{
    const auto first = first_pieces(tree);
    const int npieces = first.size(), n = parts.first_piece.size();
    int k = 0;
    for (int i = 0; i < npieces; ++i) {
        if (first[i] == i && (k >= n || parts.first_piece[k++] != i)) raise<ValueError>("SecondPass: other parts");
    }
    if (k != n) raise<ValueError>("SecondPass: other parts");
    const auto best = ParticleTree::decode(n, parts.child, parts.parent, parent_score, link_score);
    Tree out{tree.parent, tree.link, std::vector<int>(npieces, -1)};
    for (int a = 0; a < n; ++a) {
        const int i = parts.first_piece[a], old = tree.parent[i], now = best.parent[a] >= 0 ? parts.first_piece[best.parent[a]] : best.parent[a];
        const bool kept = now >= 0 && old >= 0 && first[old] == now;
        out.parent[i] = kept ? old : now;
        out.link[i] = best.link[a];
        out.row[i] = best.row[a];
    }
    return out;
}
