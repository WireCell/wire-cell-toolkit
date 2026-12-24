#include "WireCellClus/MlprPieces.h"

#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/nanoflann.hpp"

#include <Eigen/Core>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <map>
#include <numeric>
#include <unordered_set>

using namespace WireCell;
using namespace WireCell::Clus;

// ---------------------------------------------------------------------- float16

uint16_t Mlpr::half_bits(double x)
{
    uint64_t b;
    std::memcpy(&b, &x, sizeof(b));
    const uint16_t sign = static_cast<uint16_t>((b >> 48) & 0x8000u);
    const int e = static_cast<int>((b >> 52) & 0x7ff);
    const uint64_t frac = b & ((uint64_t(1) << 52) - 1);
    if (e == 0x7ff) return sign | 0x7c00u | (frac ? 0x200u : 0u);    // inf, nan
    const int ue = e - 1023;
    if (ue > 15) return sign | 0x7c00u;
    uint64_t q, rest, tie;
    if (ue >= -14) {
        q = (static_cast<uint64_t>(ue + 15) << 10) | (frac >> 42);
        rest = frac & ((uint64_t(1) << 42) - 1);
        tie = uint64_t(1) << 41;
    }
    else {
        // subnormal: a multiple of 2^-24
        const int shift = 28 - ue;
        if (e == 0 || shift > 63) return sign;
        const uint64_t full = frac | (uint64_t(1) << 52);
        q = full >> shift;
        rest = full & ((uint64_t(1) << shift) - 1);
        tie = uint64_t(1) << (shift - 1);
    }
    if (rest > tie || (rest == tie && (q & 1))) ++q;    // the carry may run into the exponent, up to inf
    return sign | static_cast<uint16_t>(q);
}

double Mlpr::half_value(uint16_t h)
{
    const double s = (h & 0x8000u) ? -1.0 : 1.0;
    const int e = (h >> 10) & 0x1f;
    const int f = h & 0x3ff;
    if (e == 0) return s * std::ldexp(static_cast<double>(f), -24);
    if (e == 0x1f) return f ? std::numeric_limits<double>::quiet_NaN() : s * std::numeric_limits<double>::infinity();
    return s * std::ldexp(static_cast<double>(f | 0x400), e - 25);
}

// ---------------------------------------------------------------------- after the network

std::array<uint16_t, 17> Mlpr::point_columns(const float* logit, const float* emb, const float* term,
                                             const std::array<double, 7>& class_weights)
{
    std::array<uint16_t, 17> out;
    // softmax in float32, as the reference takes it, then rounded to float16
    const float top = *std::max_element(logit, logit + 7);
    std::array<float, 7> p;
    float sum = 0;
    for (int k = 0; k < 7; ++k) sum += p[k] = std::exp(logit[k] - top);
    std::array<double, 7> share;
    double total = 0;
    for (int k = 0; k < 7; ++k) total += share[k] = as_half(p[k] / sum) / std::pow(class_weights[k], 0.75);
    for (int k = 0; k < 7; ++k) out[k] = half_bits(share[k] / total);    // from the double, never through a float
    for (int k = 0; k < 8; ++k) out[7 + k] = half_bits(emb[k]);
    out[15] = half_bits(1.0f / (1.0f + std::exp(-term[0])));
    out[16] = half_bits(std::min(std::expm1(term[1]), 40.0f) / 40.0f);
    return out;
}

// ---------------------------------------------------------------------- random numbers

uint32_t Mlpr::text_seed(const std::string& text)
{
    uint32_t c = 0xffffffffu;
    for (unsigned char ch : text) {
        c ^= ch;
        for (int k = 0; k < 8; ++k) c = (c & 1u) ? (c >> 1) ^ 0xEDB88320u : c >> 1;
    }
    return ~c;
}

namespace {
    __extension__ typedef unsigned __int128 u128;    // a release build compiles with -pedantic -Werror
    constexpr uint64_t mul_hi = 0x2360ED051FC65DA4ull, mul_lo = 0x4385DF649FCCF645ull;
    inline u128 join(uint64_t hi, uint64_t lo) { return (static_cast<u128>(hi) << 64) | lo; }
}  // namespace

// numpy: SeedSequence(seed).generate_state(4, uint64), then PCG64's srandom
Mlpr::Draws::Draws(uint32_t seed)
{
    uint32_t c = 0x43B0D7E5u;
    auto hashed = [&c](uint32_t v, uint32_t mult) {
        v ^= c;
        c *= mult;
        v *= c;
        return v ^ (v >> 16);
    };
    std::array<uint32_t, 4> pool{};
    for (int a = 0; a < 4; ++a) pool[a] = hashed(a == 0 ? seed : 0u, 0x931E8875u);
    for (int a = 0; a < 4; ++a) {
        for (int b = 0; b < 4; ++b) {
            if (a == b) continue;
            const uint32_t v = hashed(pool[a], 0x931E8875u);
            const uint32_t x = 0xCA01F9DDu * pool[b] - 0x4973F715u * v;
            pool[b] = x ^ (x >> 16);
        }
    }
    c = 0x8B51F9DDu;
    std::array<uint64_t, 4> q{};
    for (int k = 0; k < 8; ++k) {
        const uint64_t v = hashed(pool[k % 4], 0x58F38DEDu);
        q[k / 2] |= v << (32 * (k % 2));    // low half first
    }
    const u128 inc = (join(q[2], q[3]) << 1) | 1;
    m_inc_hi = static_cast<uint64_t>(inc >> 64);
    m_inc_lo = static_cast<uint64_t>(inc);
    step();
    const u128 s = join(m_hi, m_lo) + join(q[0], q[1]);
    m_hi = static_cast<uint64_t>(s >> 64);
    m_lo = static_cast<uint64_t>(s);
    step();
}

void Mlpr::Draws::step()
{
    const u128 s = join(m_hi, m_lo) * join(mul_hi, mul_lo) + join(m_inc_hi, m_inc_lo);
    m_hi = static_cast<uint64_t>(s >> 64);
    m_lo = static_cast<uint64_t>(s);
}

uint64_t Mlpr::Draws::raw()
{
    step();
    const uint64_t x = m_hi ^ m_lo;
    const unsigned r = static_cast<unsigned>(m_hi >> 58);
    return (x >> r) | (x << ((64 - r) & 63));    // r = 0 occurs; a shift by 64 is undefined
}

// ---------------------------------------------------------------------- links

int Mlpr::class_of(const uint16_t* seven)
{
    int best = 0;
    double v = half_value(seven[0]);
    for (int k = 1; k < 7; ++k) {
        const double w = half_value(seven[k]);
        if (w > v) {
            v = w;
            best = k;
        }
    }
    return best;
}

int Mlpr::class_group(int cls)
{
    static const std::array<int, 7> group{0, 1, 2, 3, 3, 5, 6};
    return group.at(cls);
}

namespace {
    // the points of one search; rows into a larger array, or all of it
    struct Cloud {
        const std::vector<Mlpr::Point3>& x;
        const std::vector<int>* rows;    // null = all points
        size_t kdtree_get_point_count() const { return rows ? rows->size() : x.size(); }
        double kdtree_get_pt(size_t i, size_t d) const { return x[rows ? (*rows)[i] : i][d]; }
        template <class B>
        bool kdtree_get_bbox(B&) const
        {
            return false;
        }
    };
    using Metric = nanoflann::L2_Simple_Adaptor<double, Cloud, double, uint32_t>;
    using Index = nanoflann::KDTreeSingleIndexAdaptor<Metric, Cloud, 3, uint32_t>;

    // Per point its q nearest points (itself among them) with a squared distance below r2, nearest first.  Returns the counts.
    struct Neighbours {
        size_t q;
        std::vector<uint32_t> index;
        std::vector<double> d2;
        std::vector<size_t> found;
    };
    // steady: distances that differ by less than 0.003 mm count as equal, and the points of one distance come in the order of their rows; the
    // point itself is always the first.
    Neighbours search(const Cloud& cloud, size_t q, double r, bool steady = false)
    {
        const size_t n = cloud.kdtree_get_point_count();
        if (steady) {
            const size_t more = std::min(q + 12, n);    // enough for the ties of a lattice
            q = std::min(q, n);
            const auto all = search(cloud, more, r);
            Neighbours out{q, std::vector<uint32_t>(n * q), std::vector<double>(n * q), std::vector<size_t>(n)};
            std::vector<std::pair<uint32_t, double>> row;
            for (size_t i = 0; i < n; ++i) {
                row.clear();
                for (size_t c = 0; c < all.found[i]; ++c) row.emplace_back(all.index[i * more + c], all.d2[i * more + c]);
                for (size_t a = 0; a < row.size();) {
                    size_t b = a + 1;
                    while (b < row.size() && std::sqrt(row[b].second) - std::sqrt(row[b - 1].second) < 0.003) ++b;
                    std::sort(row.begin() + a, row.begin() + b, [i](const auto& u, const auto& v) {
                        return (u.first == i) != (v.first == i) ? u.first == i : u.first < v.first;
                    });
                    a = b;
                }
                out.found[i] = std::min(q, row.size());
                for (size_t c = 0; c < out.found[i]; ++c) std::tie(out.index[i * q + c], out.d2[i * q + c]) = row[c];
            }
            return out;
        }
        q = std::min(q, n);
        Index tree(3, cloud, nanoflann::KDTreeSingleIndexAdaptorParams(10));
        tree.buildIndex();
        Neighbours out{q, std::vector<uint32_t>(n * q), std::vector<double>(n * q), std::vector<size_t>(n)};
        const double r2 = r * r;
        for (size_t i = 0; i < n; ++i) {
            const double p[3] = {cloud.kdtree_get_pt(i, 0), cloud.kdtree_get_pt(i, 1), cloud.kdtree_get_pt(i, 2)};
            const size_t got = tree.knnSearch(p, q, &out.index[i * q], &out.d2[i * q]);
            size_t m = 0;
            while (m < got && out.d2[i * q + m] < r2) ++m;    // scipy's distance_upper_bound: strictly below
            out.found[i] = m;
        }
        return out;
    }

    // sort by (i, j), each pair once; of a pair found twice the first one stays (numpy.unique's return_index)
    Mlpr::Links pairs_once(const Mlpr::Links& in)
    {
        std::vector<size_t> order(in.size());
        std::iota(order.begin(), order.end(), size_t(0));
        std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
            return in.i[a] != in.i[b] ? in.i[a] < in.i[b] : in.j[a] < in.j[b];
        });
        Mlpr::Links out;
        for (size_t o : order) {
            if (out.size() && out.i.back() == in.i[o] && out.j.back() == in.j[o]) continue;
            out.add(in.i[o], in.j[o], in.d[o]);
        }
        return out;
    }

    double distance(const Mlpr::Point3& a, const Mlpr::Point3& b)
    {
        const double dx = a[0] - b[0], dy = a[1] - b[1], dz = a[2] - b[2];
        return std::sqrt(dx * dx + dy * dy + dz * dz);
    }
}  // namespace

Mlpr::Links Mlpr::near_links(const std::vector<Point3>& x, int k, double r, bool steady)
{
    Links out;
    if (x.size() < 2) return out;
    const auto nb = search(Cloud{x, nullptr}, k + 1, r, steady);
    // the first answer is dropped as "the point itself", also when another point stands at the same place (as Python does)
    for (size_t c = 1; c < nb.q; ++c) {
        for (size_t i = 0; i < x.size(); ++i) {
            if (c < nb.found[i]) {
                out.add(static_cast<int>(i), static_cast<int>(nb.index[i * nb.q + c]), std::sqrt(nb.d2[i * nb.q + c]));
            }
        }
    }
    return out;
}

Mlpr::Links Mlpr::far_links(const std::vector<Point3>& x, const std::vector<int64_t>& group, uint32_t seed, int n_far, double lo,
                            double hi, double box)
{
    const size_t n = x.size();
    if (group.size() != n) raise<ValueError>("Mlpr::far_links: %d points but %d groups", n, group.size());
    Links drawn;
    if (n < 2) return drawn;
    Draws rng(seed);
    Point3 off, low = x[0];
    for (auto& o : off) o = box * rng.unit();
    for (const auto& p : x) {
        for (int a = 0; a < 3; ++a) low[a] = std::min(low[a], p[a]);
    }
    std::vector<std::array<int64_t, 4>> key(n);
    for (size_t i = 0; i < n; ++i) {
        key[i][0] = group[i];
        for (int a = 0; a < 3; ++a) key[i][a + 1] = static_cast<int64_t>(std::floor((x[i][a] - low[a] + off[a]) / box));
    }
    std::vector<int> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return key[a] < key[b]; });
    std::vector<size_t> first(n), size(n);    // the box of each point as a run of `order`
    for (size_t a = 0; a < n;) {
        size_t b = a;
        while (b < n && key[order[b]] == key[order[a]]) ++b;
        for (size_t c = a; c < b; ++c) {
            first[order[c]] = a;
            size[order[c]] = b - a;
        }
        a = b;
    }
    for (size_t i = 0; i < n; ++i) {
        for (int f = 0; f < n_far; ++f) {
            const auto pick = static_cast<size_t>(rng.unit() * static_cast<double>(size[i]));
            const int j = order[first[i] + std::min(pick, size[i] - 1)];
            const double d = distance(x[i], x[j]);
            if (d >= lo && d <= hi) drawn.add(std::min<int>(i, j), std::max<int>(i, j), d);
        }
    }
    return pairs_once(drawn);
}

// where a point is, in steps of 0.1 mm; the shift keeps round numbers away from the edges of the steps
static std::array<int64_t, 3> place_of(const Mlpr::Point3& p)
{
    std::array<int64_t, 3> k;
    for (int a = 0; a < 3; ++a) k[a] = static_cast<int64_t>(std::floor((p[a] + 0.037) / 0.1));
    return k;
}

std::vector<int> Mlpr::order_of_places(const std::vector<Point3>& x)
{
    std::vector<std::pair<std::array<int64_t, 3>, int>> k(x.size());
    for (size_t i = 0; i < x.size(); ++i) k[i] = {place_of(x[i]), static_cast<int>(i)};
    std::sort(k.begin(), k.end(), [&x](const auto& a, const auto& b) {
        if (a.first != b.first) return a.first < b.first;
        return x[a.second] != x[b.second] ? x[a.second] < x[b.second] : a.second < b.second;
    });
    std::vector<int> out(x.size());
    for (size_t i = 0; i < x.size(); ++i) out[i] = k[i].second;
    return out;
}

Mlpr::Links Mlpr::steady_far_links(const std::vector<Point3>& x, const std::vector<int64_t>& group, uint32_t seed, int n_far, double lo, double hi,
                                   double box)
{
    const size_t n = x.size();
    if (group.size() != n) raise<ValueError>("Mlpr::steady_far_links: %d points but %d groups", n, group.size());
    // numbers that look random, from the seed, a number and a place (the mixing steps of splitmix64)
    const auto mix = [](uint64_t h) {
        h = (h ^ (h >> 30)) * 0xBF58476D1CE4E5B9ull;
        h = (h ^ (h >> 27)) * 0x94D049BB133111EBull;
        return h ^ (h >> 31);
    };
    const auto number = [seed, mix](uint64_t what, const std::array<int64_t, 3>& place) {
        uint64_t h = (uint64_t(seed) << 8) + what;
        for (const int64_t v : {int64_t(0), place[0], place[1], place[2]}) h = mix(h + static_cast<uint64_t>(v) + 0x9E3779B97F4A7C15ull);
        return h;
    };
    Draws rng(seed);
    Point3 off;
    for (auto& o : off) o = box * rng.unit();
    std::vector<std::array<int64_t, 3>> place(n);
    std::vector<std::pair<std::array<int64_t, 4>, int>> key(n);
    for (size_t i = 0; i < n; ++i) {
        place[i] = place_of(x[i]);
        key[i].second = static_cast<int>(i);
        key[i].first[0] = group[i];
        for (int a = 0; a < 3; ++a) key[i].first[a + 1] = static_cast<int64_t>(std::floor((x[i][a] + off[a]) / box));
    }
    std::sort(key.begin(), key.end());
    // In each box every point has a slot of a table with at least twice as many slots, by its place.  A draw names slots, one after the other,
    // until it finds one that is taken: each point of the box is equally likely, no draw depends on another one, and a point more or less
    // changes only the draws that come to its slot.
    Links drawn;
    std::vector<std::vector<int>> table;
    for (size_t a = 0; a < n;) {
        size_t b = a;
        while (b < n && key[b].first == key[a].first) ++b;
        size_t slots = 2;
        while (slots < 2 * (b - a)) slots *= 2;
        table.assign(slots, {});
        for (size_t c = a; c < b; ++c) table[number(0, place[key[c].second]) & (slots - 1)].push_back(key[c].second);
        for (size_t c = a; b - a > 1 && c < b; ++c) {
            const int i = key[c].second;
            uint64_t h = number(1, place[i]);
            for (int f = 0; f < n_far; ++f) {
                // several points in one slot: the slot stands for as many places as it has points, up to eight
                const std::vector<int>* t = nullptr;
                size_t k = 0;
                do {
                    h = mix(h + 0x9E3779B97F4A7C15ull);
                    t = &table[h & (slots - 1)];
                    k = (h >> 61);
                } while (k >= t->size());
                const int j = (*t)[k];
                const double d = distance(x[i], x[j]);
                if (d >= lo && d <= hi) drawn.add(std::min(i, j), std::max(i, j), d);
            }
        }
        a = b;
    }
    return pairs_once(drawn);
}

Mlpr::Links Mlpr::long_links(const std::vector<Point3>& x, const std::vector<int64_t>& group, const std::vector<char>& takes,
                             double rmax, int k, int q, double rmin, bool steady)
{
    if (group.size() != x.size() || takes.size() != x.size()) {
        raise<ValueError>("Mlpr::long_links: %d points but %d groups, %d flags", x.size(), group.size(), takes.size());
    }
    std::map<int64_t, std::vector<int>> members;
    for (size_t i = 0; i < x.size(); ++i) {
        if (takes[i]) members[group[i]].push_back(static_cast<int>(i));
    }
    Links all;
    for (const auto& [_, rows] : members) {
        if (rows.size() < 2) continue;
        const auto nb = search(Cloud{x, &rows}, q + 1, rmax, steady);
        for (size_t i = 0; i < rows.size(); ++i) {
            int taken = 0;
            for (size_t c = 0; c < nb.found[i] && taken < k; ++c) {
                const double d = std::sqrt(nb.d2[i * nb.q + c]);
                if (d < rmin) continue;
                ++taken;
                const int a = rows[i], b = rows[nb.index[i * nb.q + c]];
                all.add(std::min(a, b), std::max(a, b), d);
            }
        }
    }
    return pairs_once(all);
}

// ---------------------------------------------------------------------- the pair network

Mlpr::PairNet::PairNet(std::array<Layer, 3> layers, int dim)
  : m_layers(std::move(layers))
  , m_dim(dim)
{
    int nin = 4 * dim + 3;
    for (const auto& l : m_layers) {
        if (l.nin != nin || l.nout < 1 || l.weight.size() != size_t(l.nin) * l.nout || l.bias.size() != size_t(l.nout)) {
            raise<ValueError>("Mlpr::PairNet: a layer of %d x %d does not take %d inputs", l.nout, l.nin, nin);
        }
        nin = l.nout;
    }
    if (nin != 1) raise<ValueError>("Mlpr::PairNet: %d outputs, not 1", nin);
}

// Two short loops hold most of the pair network's time.  On x86 they are compiled a second time for AVX2 and the processor chooses.  Without
// fused multiply-add (AVX2 alone does not switch it on) both versions round alike, so the numbers do not depend on the machine.
#if defined(__x86_64__) && defined(__GNUC__) && !defined(__clang__)
#define MLPR_CLONES __attribute__((target_clones("avx2", "default"), optimize("O3")))
#else
#define MLPR_CLONES
#endif
#ifdef __clang__
#define MLPR_PICK(a, b, i, j, k, l) __builtin_shufflevector(a, b, i, j, k, l)
#else
#define MLPR_PICK(a, b, i, j, k, l) __builtin_shuffle(a, b, Four_l{i, j, k, l})
#endif

namespace {
    // The exact GELU, x * Phi(x), about eight times faster than through std::erf: Phi from a table with step 1/64 and its Taylor series to the
    // sixth power.  The series' error is below 1e-17; Phi differs from 0.5 * (1 + erf(x / sqrt 2)) by its rounding only (2e-16).
    constexpr int gelu_half = 545;    // 8.5 * 64 + 1
    std::vector<double> gelu_table()
    {
        std::vector<double> c;
        for (int a = -gelu_half; a <= gelu_half; ++a) {
            const double t = a / 64.0, p = std::exp(-0.5 * t * t) / std::sqrt(2.0 * M_PI), t2 = t * t;
            for (double v : {0.5 * std::erfc(-t / std::sqrt(2.0)), p, -p * t / 2.0, p * (t2 - 1.0) / 6.0, -p * t * (t2 - 3.0) / 24.0,
                             p * (t2 * (t2 - 6.0) + 3.0) / 120.0, -p * t * (t2 * (t2 - 10.0) + 15.0) / 720.0, 0.0}) {
                c.push_back(v);
            }
        }
        return c;
    }

    typedef double Four __attribute__((vector_size(32), aligned(8)));    // four numbers at a time
    typedef long long Four_l __attribute__((vector_size(32)));
    typedef int Four_i __attribute__((vector_size(16)));

    inline double gelu_one(double x, const double* table)
    {
        if (!(x > -8.5)) return x < -8.5 ? 0.0 * x : x;    // not a number stays one
        if (x > 8.5) return x;
        const int a = static_cast<int>(x * 64.0 + gelu_half + 0.5);
        const double* c = table + 8L * a;
        const double d = x - (a - gelu_half) / 64.0;
        return x * (c[0] + d * (c[1] + d * (c[2] + d * (c[3] + d * (c[4] + d * (c[5] + d * c[6]))))));
    }

    MLPR_CLONES void gelu(double* v, long n, const double* table)
    {
        long i = 0;
        for (; i + 4 <= n; i += 4) {
            Four& y = *reinterpret_cast<Four*>(v + i);
            const Four x = y, lo = {-8.5, -8.5, -8.5, -8.5}, hi = {8.5, 8.5, 8.5, 8.5};
            y = x > lo ? x : lo;    // inside the table; not a number becomes -8.5 here and is put back below
            y = y < hi ? y : hi;
            const Four_i a = __builtin_convertvector(y * 64.0 + (gelu_half + 0.5), Four_i);
            const Four d = y - (__builtin_convertvector(a, Four) - double(gelu_half)) * 0.015625;
            const double* t[4] = {table + 8L * a[0], table + 8L * a[1], table + 8L * a[2], table + 8L * a[3]};
            Four c[8];    // c[k] = coefficient k of the four numbers: two 4 x 4 blocks turned
            for (int h = 0; h < 8; h += 4) {
                const Four r0 = *reinterpret_cast<const Four*>(t[0] + h), r1 = *reinterpret_cast<const Four*>(t[1] + h);
                const Four r2 = *reinterpret_cast<const Four*>(t[2] + h), r3 = *reinterpret_cast<const Four*>(t[3] + h);
                const Four a0 = MLPR_PICK(r0, r1, 0, 4, 2, 6), a1 = MLPR_PICK(r0, r1, 1, 5, 3, 7);
                const Four b0 = MLPR_PICK(r2, r3, 0, 4, 2, 6), b1 = MLPR_PICK(r2, r3, 1, 5, 3, 7);
                c[h] = MLPR_PICK(a0, b0, 0, 1, 4, 5);
                c[h + 1] = MLPR_PICK(a1, b1, 0, 1, 4, 5);
                c[h + 2] = MLPR_PICK(a0, b0, 2, 3, 6, 7);
                c[h + 3] = MLPR_PICK(a1, b1, 2, 3, 6, 7);
            }
            const Four z = x * (c[0] + d * (c[1] + d * (c[2] + d * (c[3] + d * (c[4] + d * (c[5] + d * c[6]))))));
            const Four low = x < lo ? 0.0 * x : x;    // x itself above 8.5 and if it is not a number, a zero below -8.5
            y = ((x >= lo) & (x <= hi)) ? z : low;
        }
        for (; i < n; ++i) v[i] = gelu_one(v[i], table);
    }

    // out[r][o] = sum over k of a[r][k] * w[k][o] + b[o], the sum taken with rising k.  Eight outputs of four
    // rows run at a time; the last one to three rows one by one, the last outputs beyond a multiple of 8 too.
    template <int Rows>
    inline __attribute__((always_inline)) void times_rows(const double* a, long n_in, const double* w, long n_out, const double* b, double* out)
    {
        long o = 0;
        for (; o + 8 <= n_out; o += 8) {
            Four s[Rows][2] = {};
            const double* v = w + o;
            for (long k = 0; k < n_in; ++k, v += n_out) {
                const Four w0 = *reinterpret_cast<const Four*>(v), w1 = *reinterpret_cast<const Four*>(v + 4);
                for (int r = 0; r < Rows; ++r) {
                    const double t = a[r * n_in + k];
                    const Four x = {t, t, t, t};
                    s[r][0] += x * w0;
                    s[r][1] += x * w1;
                }
            }
            for (int r = 0; r < Rows; ++r) {
                for (int q = 0; q < 8; ++q) out[r * n_out + o + q] = s[r][q / 4][q % 4] + b[o + q];
            }
        }
        for (; o < n_out; ++o) {
            for (int r = 0; r < Rows; ++r) {
                double t = 0;
                for (long k = 0; k < n_in; ++k) t += a[r * n_in + k] * w[k * n_out + o];
                out[r * n_out + o] = t + b[o];
            }
        }
    }
    MLPR_CLONES void times(const double* a, long rows, long n_in, const double* w, long n_out, const double* b, double* out)
    {
        long r = 0;
        for (; r + 4 <= rows; r += 4) times_rows<4>(a + r * n_in, n_in, w, n_out, b, out + r * n_out);
        for (; r < rows; ++r) times_rows<1>(a + r * n_in, n_in, w, n_out, b, out + r * n_out);
    }
}  // namespace

// The first layer's input of a pair is (p_i, p_j, p_i - p_j, p_i * p_j, s).  With its weights (A, B, C, D, S) the layer gives
//   (A + C) p_i + (B - C) p_j + D (p_i * p_j) + S s,   and for the pair the other way round   (A + C) p_j + (B - C) p_i + D (p_i * p_j) - S s.
// The first two terms belong to single points and are computed once per point.  Both ways are added in the same order, so that the links
// i -> j and j -> i get exactly the same probability: their order in the watershed then follows the place in the list, as in the reference.
std::vector<double> Mlpr::PairNet::p_cut(const std::vector<double>& pp, const std::vector<Point3>& xnet, const Links& links) const
{
    using Matrix = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
    using MapM = Eigen::Map<const Matrix>;
    using MapV = Eigen::Map<const Eigen::RowVectorXd>;
    static const std::vector<double> table = gelu_table();
    clear_wide_registers();
    if (pp.size() != xnet.size() * m_dim) raise<ValueError>("Mlpr::PairNet: %d pair numbers for %d points", pp.size(), xnet.size());
    std::vector<double> out(links.size());
    if (links.size() == 0) return out;
    const auto weight = [&](int l) { return MapM(m_layers[l].weight.data(), m_layers[l].nout, m_layers[l].nin); };
    const auto bias = [&](int l) { return MapV(m_layers[l].bias.data(), m_layers[l].nout); };
    const auto w0 = weight(0);
    const int dim = m_dim, h0 = m_layers[0].nout;
    const Matrix first = (w0.middleCols(0, dim) + w0.middleCols(2 * dim, dim)).transpose();
    const Matrix second = (w0.middleCols(dim, dim) - w0.middleCols(2 * dim, dim)).transpose();
    const Matrix both = w0.middleCols(3 * dim, dim).transpose(), step = w0.middleCols(4 * dim, 3).transpose();
    const Matrix w1 = weight(1).transpose(), w2 = weight(2).transpose();
    const size_t chunk = 1024;
    const MapM points(pp.data(), xnet.size(), dim);
    const Matrix as_first = points * first, as_second = points * second;
    // Near links stand in the list in both directions; the second one takes the number of the first.
    std::vector<int> only, twin(links.size(), -1);
    {
        std::vector<int> start(xnet.size() + 1, 0), at;
        for (int i : links.i) ++start[i + 1];
        std::partial_sum(start.begin(), start.end(), start.begin());
        at = start;
        std::vector<int> by(links.size());
        for (size_t e = 0; e < links.size(); ++e) by[at[links.i[e]]++] = e;
        for (size_t e = 0; e < links.size(); ++e) {
            const int i = links.i[e], j = links.j[e];
            if (i > j) {
                for (int q = start[j]; q < start[j + 1]; ++q) {
                    if (links.j[by[q]] == i) {
                        twin[e] = by[q];
                        break;
                    }
                }
            }
            if (twin[e] < 0) only.push_back(e);
        }
    }
    const std::vector<double> none(h0, 0.0);
    Matrix product(chunk, dim), ds(chunk, 3), same(chunk, h0), other(chunk, h0), h(2 * chunk, h0), g(2 * chunk, w1.cols());    // rows 0 .. m-1: (i, j), rows m .. 2m-1: (j, i)
    for (size_t c = 0; c < only.size(); c += chunk) {
        const Eigen::Index m = std::min(chunk, only.size() - c);
        for (Eigen::Index a = 0; a < m; ++a) {
            const int i = links.i[only[c + a]], j = links.j[only[c + a]];
            product.row(a) = points.row(i).cwiseProduct(points.row(j));
            for (int k = 0; k < 3; ++k) ds(a, k) = (xnet[j][k] - xnet[i][k]) / 10.0;
        }
        times(product.data(), m, dim, both.data(), h0, m_layers[0].bias.data(), same.data());
        times(ds.data(), m, 3, step.data(), h0, none.data(), other.data());
        h.resize(2 * m, h0);
        for (Eigen::Index a = 0; a < m; ++a) {
            const int i = links.i[only[c + a]], j = links.j[only[c + a]];
            h.row(a) = (as_first.row(i) + as_second.row(j)) + (same.row(a) + other.row(a));
            h.row(m + a) = (as_first.row(j) + as_second.row(i)) + (same.row(a) - other.row(a));
        }
        gelu(h.data(), h.size(), table.data());
        g.resize(2 * m, w1.cols());
        times(h.data(), 2 * m, h0, w1.data(), w1.cols(), m_layers[1].bias.data(), g.data());
        gelu(g.data(), g.size(), table.data());
        const Matrix last = (g * w2).rowwise() + bias(2);
        for (Eigen::Index a = 0; a < m; ++a) out[only[c + a]] = 1.0 / (1.0 + std::exp(-0.5 * (last(a, 0) + last(m + a, 0))));
    }
    for (size_t e = 0; e < links.size(); ++e) {
        if (twin[e] >= 0) out[e] = out[twin[e]];
    }
    return out;
}

// ---------------------------------------------------------------------- the watershed

std::vector<Mlpr::Bond> Mlpr::bonds(const Links& near, const std::vector<double>& p_near, const Links& lng,
                                    const std::vector<double>& p_long, const Links& far, const std::vector<double>& p_far,
                                    double t_near, double t_long, double t_far)
{
    if (near.size() != p_near.size() || lng.size() != p_long.size() || far.size() != p_far.size()) {
        raise<ValueError>("Mlpr::bonds: links and probabilities differ in number");
    }
    std::vector<Bond> out;
    int64_t place = 0;
    for (size_t e = 0; e < near.size(); ++e) {
        if (p_near[e] < t_near) out.push_back({near.i[e], near.j[e], 1.0 - p_near[e], false, place++});
    }
    for (size_t e = 0; e < lng.size(); ++e) {
        if (p_long[e] < t_long) out.push_back({lng.i[e], lng.j[e], 1.0 - p_long[e], false, place++});
    }
    for (size_t e = 0; e < far.size(); ++e) {
        if (p_far[e] > t_far) out.push_back({far.i[e], far.j[e], p_far[e], true, place++});
    }
    std::sort(out.begin(), out.end(), [](const Bond& a, const Bond& b) {
        if (a.weight != b.weight) return a.weight > b.weight;
        if (a.repulsive != b.repulsive) return b.repulsive;
        return a.place < b.place;
    });
    return out;
}

std::vector<int> Mlpr::watershed(int n, const std::vector<Bond>& sorted)
{
    std::vector<int> parent(n);
    std::iota(parent.begin(), parent.end(), 0);
    // per set (its root) the roots that it must not join.  The sets are walked only to rename a root, so their order has no effect.
    std::vector<std::unordered_set<int>> forbidden(n);
    const auto find = [&parent](int x) {
        int r = x;
        while (parent[r] != r) r = parent[r];
        while (parent[x] != r) {
            const int next = parent[x];
            parent[x] = r;
            x = next;
        }
        return r;
    };
    for (const auto& b : sorted) {
        int u = find(b.i), v = find(b.j);
        if (u == v) continue;
        if (b.repulsive) {
            forbidden[u].insert(v);
            forbidden[v].insert(u);
            continue;
        }
        if (forbidden[u].count(v)) continue;
        if (forbidden[u].size() < forbidden[v].size()) std::swap(u, v);
        parent[v] = u;
        for (int x : forbidden[v]) {
            forbidden[x].erase(v);
            forbidden[x].insert(u);
            forbidden[u].insert(x);
        }
        std::unordered_set<int>().swap(forbidden[v]);
    }
    std::vector<int> number(n, -1), out(n);
    int next = 0;
    for (int i = 0; i < n; ++i) {
        int& k = number[find(i)];
        if (k < 0) k = next++;
        out[i] = k;
    }
    return out;
}

// ---------------------------------------------------------------------- all of it

std::vector<int> Mlpr::cut_pieces(const PieceInput& given, const PairNet& net, PieceCounts* counts)
{
    const size_t n = given.xraw.size();
    PieceInput sorted;
    std::vector<int> order;
    if (given.steady && given.xnet.size() == n && given.cls.size() == n && given.cluster.size() == n && given.pp.size() == n * net.dim()) {
        order = order_of_places(given.xraw);
        sorted.seed = given.seed;
        sorted.steady = true;
        sorted.pp.reserve(given.pp.size());
        for (int i : order) {
            sorted.xraw.push_back(given.xraw[i]);
            sorted.xnet.push_back(given.xnet[i]);
            sorted.pp.insert(sorted.pp.end(), given.pp.begin() + size_t(i) * net.dim(), given.pp.begin() + size_t(i + 1) * net.dim());
            sorted.cls.push_back(given.cls[i]);
            sorted.cluster.push_back(given.cluster[i]);
        }
    }
    const PieceInput& in = order.empty() ? given : sorted;
    if (in.xnet.size() != n || in.cls.size() != n || in.cluster.size() != n || in.pp.size() != n * net.dim()) {
        raise<ValueError>("Mlpr::cut_pieces: the arrays of the points differ in length");
    }
    if (n == 0) return {};
    const int64_t low = *std::min_element(in.cluster.begin(), in.cluster.end());
    std::vector<int64_t> group(n);
    std::vector<char> takes(n);
    for (size_t i = 0; i < n; ++i) {
        group[i] = (in.cluster[i] - low) * 8 + class_group(in.cls[i]);
        takes[i] = takes_long_links(in.cls[i]);
    }
    const Links all = near_links(in.xraw, 8, 20.0, in.steady);
    Links near;
    for (size_t e = 0; e < all.size(); ++e) {
        if (group[all.i[e]] == group[all.j[e]]) near.add(all.i[e], all.j[e], all.d[e]);
    }
    const Links far = in.steady ? steady_far_links(in.xraw, group, in.seed) : far_links(in.xraw, group, in.seed);
    const Links lng = long_links(in.xraw, group, takes, 100.0, 8, 32, 10.0, in.steady);
    const auto list = bonds(near, net.p_cut(in.pp, in.xnet, near), lng, net.p_cut(in.pp, in.xnet, lng), far,
                            net.p_cut(in.pp, in.xnet, far));
    if (counts) *counts = {near.size(), far.size(), lng.size(), list.size()};
    const auto piece = watershed(static_cast<int>(n), list);
    if (order.empty()) return piece;
    // back to the order of the input, numbered by the first point as without the option
    std::vector<int> out(n), number(n, -1);
    for (size_t a = 0; a < n; ++a) out[order[a]] = piece[a];
    int next = 0;
    for (auto& p : out) {
        if (number[p] < 0) number[p] = next++;
        p = number[p];
    }
    return out;
}
