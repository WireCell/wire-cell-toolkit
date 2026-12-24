// pr_ml doc 117: see EgTools.h.  Each function names the reference's (flat_core.py) it stands for.

#include "WireCellClus/EgTools.h"
#include "WireCellUtil/Exceptions.h"

#include <algorithm>
#include <map>
#include <numeric>
#include <queue>

using namespace WireCell::Clus;

namespace {
    thread_local double g_tie = 0;
}
double Eg::tie() { return g_tie; }
Eg::Tie::Tie(double mm)
  : m_before(g_tie)
{
    g_tie = mm;
}
Eg::Tie::~Tie() { g_tie = m_before; }

// bd_arc, gk_arc, fx_arc
std::vector<double> Eg::arc(const Line& p)
{
    std::vector<double> s(p.size(), 0.0);
    for (size_t i = 1; i < p.size(); ++i) s[i] = s[i - 1] + dist(p[i], p[i - 1]);
    return s;
}

// fx_slen
double Eg::length(const Line& p) { return p.size() < 2 ? 0.0 : arc(p).back(); }

// bd_resample: np.arange, np.interp
Eg::Line Eg::resample(const Line& p, double step)
{
    if (p.size() < 2) return p;
    const auto s = arc(p);
    const double S = s.back();
    if (S <= 0) return {p.front()};
    std::vector<double> g;
    const size_t n = static_cast<size_t>(std::ceil(S / step));
    g.reserve(n + 1);
    for (size_t i = 0; i < n; ++i) g.push_back(i * step);
    g.push_back(S);
    if (g.size() >= 2 && g[g.size() - 1] - g[g.size() - 2] < 0.25 * step) g.erase(g.end() - 2);
    Line out;
    out.reserve(g.size());
    size_t j = 0;
    for (double x : g) {
        while (j + 1 < s.size() && s[j + 1] <= x) ++j;   // the last j with s[j] <= x
        if (j + 1 >= s.size() || x == s[j]) {
            out.push_back(p[std::min(j, s.size() - 1)]);
            continue;
        }
        const Vec3 slope = (p[j + 1] - p[j]) / (s[j + 1] - s[j]);
        out.push_back((x - s[j]) * slope + p[j]);
    }
    return out;
}

// bd_smooth, with the reference's running sums
Eg::Line Eg::smooth(const Line& p, double win)
{
    if (p.size() < 3) return p;
    const auto s = arc(p);
    Line c(p.size() + 1), out(p);
    for (size_t i = 0; i < p.size(); ++i) c[i + 1] = c[i] + p[i];
    for (size_t i = 1; i + 1 < p.size(); ++i) {
        const size_t lo = std::lower_bound(s.begin(), s.end(), s[i] - 0.5 * win - tie()) - s.begin();
        const size_t hi = std::upper_bound(s.begin(), s.end(), s[i] + 0.5 * win + tie()) - s.begin();
        out[i] = (c[hi] - c[lo]) / static_cast<double>(hi - lo);
    }
    return out;
}

// fx_unit, fx_angle
Eg::Vec3 Eg::unit(const Vec3& v)
{
    const double n = norm(v);
    return n > 1e-9 ? v / n : Vec3{};
}
double Eg::angle(const Vec3& u, const Vec3& v)
{
    return std::acos(std::clamp(dot(unit(u), unit(v)), -1.0, 1.0)) * (180.0 / M_PI);
}

// fx_proj_polyline
Eg::Foot Eg::foot(const Line& p, const Vec3& x)
{
    Foot f;
    if (p.empty()) return f;
    if (p.size() == 1) {
        f.d = dist(p[0], x);
        f.p = p[0];
        return f;
    }
    const auto s = arc(p);
    for (size_t k = 0; k + 1 < p.size(); ++k) {
        const Vec3 ab = p[k + 1] - p[k];
        const double L2 = dot(ab, ab);
        const double t = L2 > 0 ? std::clamp(dot(x - p[k], ab) / L2, 0.0, 1.0) : 0.0;
        const Vec3 q = p[k] + t * ab;
        const double d = dist(q, x);
        if (below(d, f.d)) f = Foot{d, q, s[k] + t * std::sqrt(L2), k, t};
    }
    return f;
}

// ---------------------------------------------------------------------------------------------- the tree
namespace {
    inline double at(const Eg::Vec3& p, int axis) { return axis == 0 ? p.x : axis == 1 ? p.y : p.z; }
    constexpr int LEAF = 12;
}

Eg::Tree::Tree(const std::vector<Vec3>& points)
  : m_p(points)
  , m_i(points.size())
{
    std::iota(m_i.begin(), m_i.end(), 0);
    if (!m_p.empty()) build(0, static_cast<int>(m_p.size()));
}

int Eg::Tree::build(int lo, int hi)
{
    const int id = static_cast<int>(m_n.size());
    m_n.push_back(Node{lo, hi, -1, -1, 0, 0.0});
    if (hi - lo <= LEAF) return id;
    Vec3 a = m_p[m_i[lo]], b = a;
    for (int k = lo; k < hi; ++k) {
        const Vec3& p = m_p[m_i[k]];
        a = {std::min(a.x, p.x), std::min(a.y, p.y), std::min(a.z, p.z)};
        b = {std::max(b.x, p.x), std::max(b.y, p.y), std::max(b.z, p.z)};
    }
    const Vec3 w = b - a;
    const int axis = w.x >= w.y && w.x >= w.z ? 0 : w.y >= w.z ? 1 : 2;
    if (at(w, axis) <= 0) return id;   // all at one place: a large leaf
    const int mid = (lo + hi) / 2;
    std::nth_element(m_i.begin() + lo, m_i.begin() + mid, m_i.begin() + hi, [&](int i, int j) {
        const double u = at(m_p[i], axis), v = at(m_p[j], axis);
        return u < v || (u == v && i < j);
    });
    const double cut = at(m_p[m_i[mid]], axis);
    const int l = build(lo, mid), r = build(mid, hi);
    m_n[id].left = l;
    m_n[id].right = r;
    m_n[id].axis = axis;
    m_n[id].cut = cut;
    return id;
}

std::pair<double, size_t> Eg::Tree::nearest(const Vec3& x) const
{
    if (m_p.empty()) return {INF, 0};
    double best = INF;
    int num = 0;
    std::vector<std::pair<int, double>> todo{{0, 0.0}};   // node, square of the distance to its half space
    while (!todo.empty()) {
        const auto [id, far] = todo.back();
        todo.pop_back();
        if (far > best) continue;
        const Node& n = m_n[id];
        if (n.left < 0) {
            for (int k = n.lo; k < n.hi; ++k) {
                const Vec3 v = m_p[m_i[k]] - x;
                const double d2 = dot(v, v);
                if (d2 < best || (d2 == best && m_i[k] < num)) {
                    best = d2;
                    num = m_i[k];
                }
            }
            continue;
        }
        const double u = at(x, n.axis) - n.cut;
        const int near_ = u < 0 ? n.left : n.right, other = u < 0 ? n.right : n.left;
        todo.emplace_back(other, std::max(far, u * u));
        todo.emplace_back(near_, far);
    }
    if (tie() > 0) {   // of all that are as near, the lowest number
        for (int k : within(x, std::sqrt(best) + tie())) num = std::min(num, k);
        return {dist(m_p[num], x), static_cast<size_t>(num)};
    }
    return {std::sqrt(best), static_cast<size_t>(num)};
}

double Eg::Tree::nearest_within(const Vec3& x, double bound) const
{
    if (m_p.empty()) return bound;
    const double inf2 = bound * bound * (1 + 1e-12);   // a little beyond the bound: the last word is the comparison of the distances
    double best = std::isfinite(inf2) ? inf2 : INF;
    bool found = false;
    static thread_local std::vector<std::pair<int, double>> todo;
    todo.assign(1, {0, 0.0});
    while (!todo.empty()) {
        const auto [id, far] = todo.back();
        todo.pop_back();
        if (far > best) continue;
        const Node& n = m_n[id];
        if (n.left < 0) {
            for (int k = n.lo; k < n.hi; ++k) {
                const Vec3 v = m_p[m_i[k]] - x;
                const double d2 = dot(v, v);
                if (d2 < best) {
                    best = d2;
                    found = true;
                }
            }
            continue;
        }
        const double u = at(x, n.axis) - n.cut;
        const int near_ = u < 0 ? n.left : n.right, other = u < 0 ? n.right : n.left;
        todo.emplace_back(other, std::max(far, u * u));
        todo.emplace_back(near_, far);
    }
    return found ? std::min(bound, std::sqrt(best)) : bound;
}

std::vector<int> Eg::Tree::ball(const Vec3& x, double r) const
{
    auto out = within(x, r + tie());
    std::sort(out.begin(), out.end());
    return out;
}

std::vector<int> Eg::Tree::within(const Vec3& x, double r) const
{
    std::vector<int> out;
    if (m_p.empty()) return out;
    const double r2 = r * r;
    std::vector<int> todo{0};
    while (!todo.empty()) {
        const Node& n = m_n[todo.back()];
        todo.pop_back();
        if (n.left < 0) {
            for (int k = n.lo; k < n.hi; ++k) {
                const Vec3 v = m_p[m_i[k]] - x;
                if (dot(v, v) <= r2) out.push_back(m_i[k]);
            }
            continue;
        }
        const double u = at(x, n.axis) - n.cut;
        if (u <= r) todo.push_back(n.left);
        if (u >= -r) todo.push_back(n.right);
    }
    return out;
}

std::vector<std::pair<int, int>> Eg::Tree::pairs(double r) const
{
    std::vector<std::pair<int, int>> out;
    for (size_t i = 0; i < m_p.size(); ++i) {
        for (int j : ball(m_p[i], r)) {
            if (j > static_cast<int>(i)) out.emplace_back(static_cast<int>(i), j);
        }
    }
    return out;
}

// bd_d_poly
std::vector<double> Eg::to_line(const std::vector<Vec3>& q, const Line& line)
{
    std::vector<double> d;
    d.reserve(q.size());
    if (line.size() == 1) {
        for (const auto& x : q) d.push_back(dist(x, line[0]));
        return d;
    }
    const Tree t(resample(line, 1.0));
    for (const auto& x : q) d.push_back(t.nearest(x).first);
    return d;
}

// ---------------------------------------------------------------------------------------------- the graph
Eg::Links::Links(size_t n, const std::vector<int>& a, const std::vector<int>& b, const std::vector<double>& w)
{
    std::vector<size_t> count(n + 1, 0);
    for (size_t k = 0; k < a.size(); ++k) {
        ++count[a[k] + 1];
        ++count[b[k] + 1];
    }
    for (size_t i = 0; i < n; ++i) count[i + 1] += count[i];
    std::vector<std::pair<int, double>> e(2 * a.size());
    auto next = count;
    for (size_t k = 0; k < a.size(); ++k) e[next[a[k]]++] = {b[k], w[k]};   // first all a -> b, then all b -> a, as np.r_ puts them
    for (size_t k = 0; k < a.size(); ++k) e[next[b[k]]++] = {a[k], w[k]};
    m_ptr.assign(1, 0);
    m_ptr.reserve(n + 1);
    for (size_t i = 0; i < n; ++i) {
        std::stable_sort(e.begin() + count[i], e.begin() + count[i + 1], [](const auto& u, const auto& v) { return u.first < v.first; });
        for (size_t k = count[i]; k < count[i + 1]; ++k) {
            if (m_to.size() > m_ptr.back() && m_to.back() == e[k].first) {
                m_w.back() += e[k].second;
            }
            else {
                m_to.push_back(e[k].first);
                m_w.push_back(e[k].second);
            }
        }
        m_ptr.push_back(m_to.size());
    }
}

Eg::Links Eg::Links::part(const std::vector<int>& nodes) const
{
    Links out;
    std::vector<int> loc(size(), -1);
    for (size_t i = 0; i < nodes.size(); ++i) loc[nodes[i]] = static_cast<int>(i);
    out.m_ptr.assign(1, 0);
    for (int v : nodes) {
        for (size_t k = m_ptr[v]; k < m_ptr[v + 1]; ++k) {
            if (loc[m_to[k]] < 0) continue;
            out.m_to.push_back(loc[m_to[k]]);
            out.m_w.push_back(m_w[k]);
        }
        out.m_ptr.push_back(out.m_to.size());
    }
    return out;
}

Eg::Links Eg::Links::without(const std::vector<char>& flagged) const
{
    Links out;
    out.m_ptr.assign(1, 0);
    for (size_t v = 0; v < size(); ++v) {
        for (size_t k = m_ptr[v]; k < m_ptr[v + 1]; ++k) {
            if (flagged[v] || flagged[m_to[k]]) continue;
            out.m_to.push_back(m_to[k]);
            out.m_w.push_back(m_w[k]);
        }
        out.m_ptr.push_back(out.m_to.size());
    }
    return out;
}

std::vector<int> Eg::components(const Links& g, int* count)
{
    std::vector<int> lab(g.size(), -1), todo;
    int n = 0;
    for (size_t s = 0; s < g.size(); ++s) {
        if (lab[s] >= 0) continue;
        lab[s] = n;
        todo.push_back(static_cast<int>(s));
        while (!todo.empty()) {
            const int v = todo.back();
            todo.pop_back();
            for (size_t k = g.ptr()[v]; k < g.ptr()[v + 1]; ++k) {
                if (lab[g.to()[k]] < 0) {
                    lab[g.to()[k]] = n;
                    todo.push_back(g.to()[k]);
                }
            }
        }
        ++n;
    }
    if (count) *count = n;
    return lab;
}

Eg::Routes Eg::shortest(const Links& g, const std::vector<int>& sources)
{
    Routes r{std::vector<double>(g.size(), INF), std::vector<int>(g.size(), -1)};
    using Item = std::pair<double, int>;
    std::priority_queue<Item, std::vector<Item>, std::greater<Item>> h;
    std::vector<char> done(g.size(), 0);
    for (int s : sources) {
        r.d[s] = 0;
        h.emplace(0.0, s);
    }
    while (!h.empty()) {
        const auto [d, u] = h.top();
        h.pop();
        if (done[u]) continue;
        if (tie() > 0 && r.from[u] >= 0) {   // of all ways that are as short, the one over the lowest number
            for (size_t k = g.ptr()[u]; k < g.ptr()[u + 1]; ++k) {
                const int v = g.to()[k];
                if (done[v] && v < r.from[u] && r.d[v] + g.w()[k] <= d + tie()) r.from[u] = v;
            }
        }
        done[u] = 1;
        for (size_t k = g.ptr()[u]; k < g.ptr()[u + 1]; ++k) {
            const int v = g.to()[k];
            const double nd = d + g.w()[k];
            if (!done[v] && nd < r.d[v]) {
                r.d[v] = nd;
                r.from[v] = u;
                h.emplace(nd, v);
            }
        }
    }
    return r;
}

Eg::Reach::Reach(Links g)
  : d(g.size(), INF)
  , m_g(std::move(g))
{
    for (double w : m_g.w()) {
        if (!(w > 0)) raise<ValueError>("Eg::Reach: a weight of %f", w);
    }
}
void Eg::Reach::add(const std::vector<int>& sources)
{
    using Item = std::pair<double, int>;
    std::priority_queue<Item, std::vector<Item>, std::greater<Item>> h;
    for (int s : sources) {
        if (d[s] == 0) continue;
        d[s] = 0;
        h.emplace(0.0, s);
    }
    while (!h.empty()) {
        const auto [x, u] = h.top();
        h.pop();
        if (x > d[u]) continue;
        for (size_t k = m_g.ptr()[u]; k < m_g.ptr()[u + 1]; ++k) {
            const double nd = x + m_g.w()[k];
            if (nd < d[m_g.to()[k]]) {
                d[m_g.to()[k]] = nd;
                h.emplace(nd, m_g.to()[k]);
            }
        }
    }
}
// the node before v is, of all from which v is reached at its distance, the one that shortest() settles first
std::vector<int> Eg::Reach::walk(int v) const
{
    std::vector<int> out{v};
    while (d[v] > 0) {
        int from = -1;
        for (size_t k = m_g.ptr()[v]; k < m_g.ptr()[v + 1]; ++k) {
            const int u = m_g.to()[k];
            if (tie() > 0) {
                if (d[u] < d[v] && d[u] + m_g.w()[k] <= d[v] + tie() && (from < 0 || u < from)) from = u;
            }
            else if (d[u] + m_g.w()[k] == d[v] && (from < 0 || d[u] < d[from] || (d[u] == d[from] && u < from))) from = u;
        }
        if (from < 0) raise<ValueError>("Eg::Reach: no way back from node %d", v);
        out.push_back(v = from);
    }
    return out;
}

// bd_walk
std::vector<int> Eg::walk(const std::vector<int>& from, int v)
{
    std::vector<int> out{v};
    while (from[v] >= 0) {
        v = from[v];
        out.push_back(v);
    }
    return out;
}

// np.quantile / np.percentile, method "linear" (numpy's own form of the interpolation)
double Eg::quantile(std::vector<double> v, double q)
{
    if (v.empty()) return std::numeric_limits<double>::quiet_NaN();
    std::sort(v.begin(), v.end());
    const double pos = (v.size() - 1) * q;
    const size_t i = std::min(static_cast<size_t>(std::floor(pos)), v.size() - 1), j = std::min(i + 1, v.size() - 1);
    const double t = pos - i, a = v[i], b = v[j];
    return t >= 0.5 ? b - (b - a) * (1 - t) : a + (b - a) * t;
}

Eg::Union::Union(size_t n)
  : m_par(n)
{
    std::iota(m_par.begin(), m_par.end(), 0);
}
int Eg::Union::find(int a)
{
    while (m_par[a] != a) {
        m_par[a] = m_par[m_par[a]];
        a = m_par[a];
    }
    return a;
}
