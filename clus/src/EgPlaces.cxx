// pr_ml doc 117: the external graph builder, places and pieces, and the helpers of all steps (EgBuild.h).
// Port of flat_core.py (5b07c6ca); the reference's function stands above each one.

#include "EgPrivate.h"

#include "WireCellUtil/Exceptions.h"

#include <Eigen/Dense>
#include <unsupported/Eigen/NonLinearOptimization>

#include <algorithm>
#include <numeric>

using namespace WireCell;
using namespace WireCell::Clus;
using namespace WireCell::Clus::Eg;

namespace {

    // The place that a group of scores points to: weighted differences between the distance to each point and the distance its score stands
    // for.  scipy's least_squares(method = "lm") is MINPACK's lmdif, and so is this solver.
    struct Rings {
        using Scalar = double;
        enum { InputsAtCompileTime = Eigen::Dynamic, ValuesAtCompileTime = Eigen::Dynamic };
        using InputType = Eigen::VectorXd;
        using ValueType = Eigen::VectorXd;
        using JacobianType = Eigen::MatrixXd;

        std::vector<Vec3> p;
        std::vector<double> d, w;

        int inputs() const { return 3; }
        int values() const { return static_cast<int>(p.size()); }
        int operator()(const InputType& x, ValueType& f) const
        {
            const Vec3 c{x[0], x[1], x[2]};
            for (size_t i = 0; i < p.size(); ++i) f[i] = w[i] * (dist(p[i], c) - d[i]);
            return 0;
        }
        // fdjac2's forward differences.  The number given back is counted against maxfev: 3, as MINPACK counts them
        int df(const InputType& x, JacobianType& J) const
        {
            const double eps = std::sqrt(std::numeric_limits<double>::epsilon());
            ValueType f0(values()), f1(values());
            (*this)(x, f0);
            InputType y = x;
            for (int j = 0; j < 3; ++j) {
                double h = eps * std::abs(x[j]);
                if (h == 0) h = eps;
                y[j] = x[j] + h;
                (*this)(y, f1);
                y[j] = x[j];
                J.col(j) = (f1 - f0) / h;
            }
            return 3;
        }
    };

    // The same, but the place moves only along the directions in which the points spread by more than 0.1 mm.  Around a peak on a thin track
    // the points often stand on one line: the distances then fix no more than a circle around it, and the last digit chose the point on it.
    struct Spread {
        using Scalar = double;
        enum { InputsAtCompileTime = Eigen::Dynamic, ValuesAtCompileTime = Eigen::Dynamic };
        using InputType = Eigen::VectorXd;
        using ValueType = Eigen::VectorXd;
        using JacobianType = Eigen::MatrixXd;

        const Rings& f;
        Vec3 a;               // the peak
        Eigen::MatrixXd B;    // the directions, as columns

        int inputs() const { return static_cast<int>(B.cols()); }
        int values() const { return f.values(); }
        Vec3 at(const InputType& u) const
        {
            const Eigen::Vector3d x = B * u;
            return a + Vec3{x[0], x[1], x[2]};
        }
        int operator()(const InputType& u, ValueType& r) const
        {
            const Vec3 y = at(u);
            Eigen::VectorXd x(3);
            x << y.x, y.y, y.z;
            return f(x, r);
        }
        int df(const InputType& u, JacobianType& J) const
        {
            const Vec3 y = at(u);
            for (size_t i = 0; i < f.p.size(); ++i) {
                const Vec3 v = y - f.p[i];
                const double n = norm(v);
                for (int j = 0; j < B.cols(); ++j) {
                    J(i, j) = n > 1e-9 ? f.w[i] * (v.x * B(0, j) + v.y * B(1, j) + v.z * B(2, j)) / n : 0.0;
                }
            }
            return 1;
        }
    };
    // false: no direction, or the solver did not end well
    bool spread_place(const Rings& f, const Vec3& a, Vec3& y)
    {
        Eigen::Vector3d m = Eigen::Vector3d::Zero();
        for (const auto& p : f.p) m += Eigen::Vector3d(p.x, p.y, p.z);
        m /= static_cast<double>(f.p.size());
        Eigen::Matrix3d C = Eigen::Matrix3d::Zero();
        for (const auto& p : f.p) {
            const Eigen::Vector3d v = Eigen::Vector3d(p.x, p.y, p.z) - m;
            C += v * v.transpose();
        }
        const Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> es(Eigen::Matrix3d(C / static_cast<double>(f.p.size())));
        std::vector<int> use;
        for (int k = 2; k >= 0; --k) {
            if (es.eigenvalues()[k] > 0.1 * 0.1) use.push_back(k);
        }
        if (use.empty()) return false;
        Spread s{f, a, Eigen::MatrixXd(3, use.size())};
        for (size_t j = 0; j < use.size(); ++j) s.B.col(j) = es.eigenvectors().col(use[j]);
        Eigen::VectorXd u = Eigen::VectorXd::Zero(use.size());
        Eigen::LevenbergMarquardt<Spread> lm(s);
        lm.parameters.ftol = lm.parameters.xtol = lm.parameters.gtol = 1e-10;
        lm.parameters.maxfev = 1000;
        const int info = lm.minimize(u);
        y = s.at(u);
        return info > 0 && info != Eigen::LevenbergMarquardtSpace::TooManyFunctionEvaluation;
    }

    // tb_tri
    Line pointed_places(const Event& ev, const std::vector<int>& rows, const std::vector<int>& peaks, bool spread)
    {
        Line out = take(ev.X, peaks);
        std::vector<int> cand;
        for (int r : rows) {
            if (ev.score[r] >= 0.1) cand.push_back(r);
        }
        if (cand.empty()) return out;
        const Tree t(take(ev.X, cand));
        for (size_t j = 0; j < peaks.size(); ++j) {
            const Vec3 a = ev.X[peaks[j]];
            const auto nb = t.ball(a, spread ? 8.01 : 8.0);   // on the lattice points at just 8 mm are common
            if (nb.size() < 3) continue;
            Rings f;
            for (int k : nb) {
                const double s = std::clamp(static_cast<double>(ev.score[cand[k]]), 1e-6, 1.0);
                f.p.push_back(ev.X[cand[k]]);
                f.d.push_back(5.0 * std::sqrt(-2.0 * std::log(s)));
                f.w.push_back(std::sqrt(s));
            }
            if (spread) {
                Vec3 y;
                if (spread_place(f, a, y) && dist(y, a) <= 12.0) out[j] = y;
                continue;
            }
            Eigen::VectorXd x(3);
            x << a.x, a.y, a.z;
            Eigen::LevenbergMarquardt<Rings> lm(f);
            lm.parameters.ftol = lm.parameters.xtol = lm.parameters.gtol = 1e-8;
            lm.parameters.factor = 100;
            lm.parameters.maxfev = 60;
            lm.diag = Eigen::VectorXd::Ones(3);
            lm.useExternalScaling = true;
            const int info = lm.minimize(x);
            const Vec3 y{x[0], x[1], x[2]};
            const bool good = info >= 1 && info <= 4 && std::isfinite(y.x) && std::isfinite(y.y) && std::isfinite(y.z);   // scipy's "success"
            if (good && dist(y, a) <= 12.0) out[j] = y;
        }
        return out;
    }

}  // namespace

// ks_decode, t_nms, tb_merge
Places Eg::places(const Event& ev, bool spread)
{
    std::vector<int> rows, high;
    for (size_t i = 0; i < ev.X.size(); ++i) {
        if (!ev.in[i]) continue;
        rows.push_back(static_cast<int>(i));
        if (ev.score[i] >= 0.5f) high.push_back(static_cast<int>(i));
    }
    // peaks: from the highest score down, 10 mm apart; equal scores in the order of the points
    std::stable_sort(high.begin(), high.end(), [&](int i, int j) { return ev.score[i] > ev.score[j]; });
    const Tree t(take(ev.X, high));
    std::vector<char> taken(high.size(), 0);
    std::vector<int> peaks;
    for (size_t k = 0; k < high.size(); ++k) {
        if (taken[k]) continue;
        peaks.push_back(high[k]);
        for (int j : t.ball(ev.X[high[k]], 10.0)) taken[j] = 1;
    }
    Places out;
    if (peaks.empty()) return out;
    const Line loc = pointed_places(ev, rows, peaks, spread);
    // places within 10 mm become one: that of the highest score
    std::vector<int> a, b;
    for (const auto& [i, j] : Tree(loc).pairs(10.0)) {
        a.push_back(i);
        b.push_back(j);
    }
    int ng = 0;
    const auto g = components(Links(loc.size(), a, b, std::vector<double>(a.size(), 1.0)), &ng);
    std::vector<int> best(ng, -1);
    for (size_t i = 0; i < loc.size(); ++i) {
        if (best[g[i]] < 0 || ev.score[peaks[i]] > ev.score[peaks[best[g[i]]]]) best[g[i]] = static_cast<int>(i);
    }
    for (int i : best) {
        out.p.push_back(loc[i]);
        out.score.push_back(ev.score[peaks[i]]);
    }
    return out;
}

// tb_from_e1, given_pieces
Pieces Eg::pieces(const Event& ev)
{
    static const int GROUP[7] = {0, 1, 2, 3, 3, 5, 6};                                  // tc_CLSEM: the class groups of the decode
    static const Type TYPE[7] = {NONE, TRACK, STUB, SHOWER, LE, MICHEL, DELTA};         // tb_CLS2TYPE
    std::map<int, std::vector<int>> by;   // the network's number -> points
    for (size_t i = 0; i < ev.X.size(); ++i) {
        if (!ev.in[i]) continue;
        if (ev.piece[i] < 0) raise<ValueError>("external graph builder: point %d of the graph has no piece", i);
        by[ev.piece[i]].push_back(static_cast<int>(i));
    }
    Pieces out;
    out.of.assign(ev.X.size(), -1);
    for (const auto& [num, rows] : by) {
        std::vector<int> count(7, 0);
        for (int r : rows) {
            ++count[ev.cls[r]];
            if (ev.cluster[r] != ev.cluster[rows[0]] || GROUP[ev.cls[r]] != GROUP[ev.cls[rows[0]]]) {
                raise<ValueError>("external graph builder: piece %d lies over two clusters or class groups", num);
            }
        }
        const Type t = TYPE[argmax(count)];
        if (t == NONE) continue;
        for (int r : rows) out.of[r] = static_cast<int>(out.type.size());
        out.type.push_back(t);
    }
    return out;
}

// v2_fit_dirs, bd_view_info: the direction across the wires is fitted from the points' own wire numbers
View Eg::view_of(const Event& ev)
{
    const size_t n = ev.X.size();
    View v;
    v.af.resize(n);
    std::map<int, std::vector<int>> by;
    for (size_t i = 0; i < n; ++i) {
        v.af[i] = (ev.wpid[i] >> 4) * 2 + ((ev.wpid[i] >> 3) & 1);
        by[v.af[i]].push_back(static_cast<int>(i));
    }
    for (int k = 0; k < 3; ++k) {
        v.c[k].assign(n, 0.0);
        v.ok[k].assign(n, 0);
        for (const auto& [af, rows] : by) {
            std::vector<int> r;
            for (int i : rows) {
                if (ev.wire[k][i] >= 0) r.push_back(i);
            }
            if (r.size() < 50) continue;
            Eigen::MatrixXd M(r.size(), 3);
            Eigen::VectorXd w(r.size());
            for (size_t i = 0; i < r.size(); ++i) {
                M.row(i) << ev.X[r[i]].y, ev.X[r[i]].z, 1.0;
                w[i] = ev.wire[k][r[i]];
            }
            const Eigen::Vector3d c = M.completeOrthogonalDecomposition().solve(w);
            const double g = std::hypot(c[0], c[1]);
            for (int i : rows) {
                v.c[k][i] = c[0] / g * ev.X[i].y + c[1] / g * ev.X[i].z;
                v.ok[k][i] = 1;
            }
        }
    }
    return v;
}

// bd_edge_cost; the network's distance is worked with in single precision, as the reference does
Cost Eg::edge_cost(const Event& ev)
{
    Cost c;
    auto d = [&](int i) { return std::min(ev.away[i] * 40.0f, 40.0f); };
    for (size_t k = 0; k < ev.a.size(); ++k) {
        const int a = ev.a[k], b = ev.b[k];
        if (!ev.in[a] || !ev.in[b]) continue;
        const float f = 1.0f + std::min(d(a), d(b)) / 5.0f;
        c.a.push_back(a);
        c.b.push_back(b);
        c.w.push_back((dist(ev.X[a], ev.X[b]) + 1e-6) * static_cast<double>(f));
    }
    return c;
}

std::vector<Type> Eg::point_types(const Pieces& pc)
{
    std::vector<Type> tp;
    tp.reserve(pc.of.size());
    for (int p : pc.of) tp.push_back(p >= 0 ? pc.type[p] : NONE);
    return tp;
}

// gk_units, b_cc_on; every type but tracks
std::vector<std::vector<int>> Eg::units(const Event& ev, const Pieces& pc, const std::vector<Type>& tp)
{
    auto use = [&](int i) { return ev.in[i] && tp[i] > TRACK; };
    std::vector<int> a, b;
    for (size_t k = 0; k < ev.a.size(); ++k) {
        if (use(ev.a[k]) && use(ev.b[k]) && pc.of[ev.a[k]] == pc.of[ev.b[k]]) {
            a.push_back(ev.a[k]);
            b.push_back(ev.b[k]);
        }
    }
    int nc = 0;
    const auto lab = components(Links(ev.X.size(), a, b, std::vector<double>(a.size(), 1.0)), &nc);
    std::vector<std::vector<int>> by(nc), out;
    for (size_t i = 0; i < lab.size(); ++i) {
        if (use(static_cast<int>(i))) by[lab[i]].push_back(static_cast<int>(i));
    }
    for (auto& r : by) {
        if (!r.empty()) out.push_back(std::move(r));
    }
    return out;
}

// bd_clump_centres
std::vector<Vec3> Eg::clump_centres(const std::vector<Vec3>& X, const std::vector<double>& q)
{
    std::map<std::array<long, 3>, std::pair<Vec3, double>> cells;
    for (size_t i = 0; i < X.size(); ++i) {
        auto& [s, W] = cells[{cell_number(X[i].x, GRID), cell_number(X[i].y, GRID), cell_number(X[i].z, GRID)}];
        const double w = std::max(q[i], 1.0);
        s = s + w * X[i];
        W += w;
    }
    std::vector<Vec3> out;
    for (const auto& [key, c] : cells) out.push_back(c.first / c.second);
    return out;
}

Vec3 Eg::weighted_mean(const std::vector<Vec3>& X, const std::vector<double>& q, const std::vector<char>& use)
{
    Vec3 s;
    double W = 0;
    for (size_t i = 0; i < X.size(); ++i) {
        if (!use[i]) continue;
        const double w = std::max(q[i], 1.0);
        s = s + w * X[i];
        W += w;
    }
    return s / W;
}

// bd_slab_path (max_gap = 0) and gk_obj_path (lmax = infinite, max_gap = 24)
Line Eg::slab_path(const std::vector<Vec3>& X, const std::vector<double>& q, const Vec3& start, const Vec3& target, double lmax, double max_gap)
{
    Vec3 ax = target - start;
    const double L = norm(ax);
    if (L < 1e-6) return {};
    ax = ax / L;
    std::map<long, std::pair<Vec3, double>> slabs;
    for (size_t i = 0; i < X.size(); ++i) {
        const Vec3 v = X[i] - start;
        const double t = dot(v, ax);
        if (!(above(t, 3.0) && !above(t, lmax) && !above(norm(v - t * ax), R_CORE))) continue;
        auto& [s, W] = slabs[cell_number(t, 6.0)];
        const double w = std::max(q[i], 1.0);
        s = s + w * X[i];
        W += w;
    }
    if (slabs.empty()) return {};
    Line out{start};
    long last = 0;
    for (const auto& [n, c] : slabs) {
        if (max_gap > 0 && (n - last) * 6.0 > max_gap) break;
        out.push_back(c.first / c.second);
        last = n;
    }
    return out.size() >= 2 ? out : Line{};
}

// the trunk of gk_gki and fx_gki_clump_path, with fx_ts_anchor and fx_ts_s2
Line Eg::trunk_path(const std::vector<Vec3>& X, const std::vector<double>& q, const Vec3& pl)
{
    std::vector<char> near(X.size(), 0);
    int n = 0;
    for (size_t i = 0; i < X.size(); ++i) {
        near[i] = !above(dist(X[i], pl), TRUNK);
        n += near[i];
    }
    if (n < 3) return {};
    const Vec3 tg = weighted_mean(X, q, near);
    Line p = slab_path(X, q, pl, tg, TRUNK, 0);
    if (p.size() < 2) return {};
    // the slabs' centres are pulled towards the axis, fully at the place and not at all at 100 mm; then smoothed
    const Vec3 v = tg - pl, ax = v / norm(v);
    for (size_t i = 1; i < p.size(); ++i) {
        const double t = dot(p[i] - pl, ax), w = std::clamp(1.0 - t / TRUNK, 0.0, 1.0);
        p[i] = p[i] + w * ((pl + t * ax) - p[i]);
    }
    return smooth(p, SMOOTH);
}

// gk_with_start
Line Eg::with_start(const Line& p, const Vec3& x)
{
    size_t i = 0;
    while (i + 1 < p.size() && !above(dist(p[i], x), 3.0)) ++i;
    if (i + 1 == p.size() && dist(p[i], x) <= 1e-6) return Line(p.begin() + i, p.end());
    Line out{x};
    out.insert(out.end(), p.begin() + i, p.end());
    return out;
}

// gk_poly
Line Eg::poly(const std::vector<Vec3>& X, const std::vector<int>& nodes, const Vec3* x0, const Vec3* x1)
{
    Line p = take(X, nodes);
    if (x0) p = with_start(p, *x0);
    if (x1) {
        std::reverse(p.begin(), p.end());
        p = with_start(p, *x1);
        std::reverse(p.begin(), p.end());
    }
    return smooth(p, SMOOTH);
}
