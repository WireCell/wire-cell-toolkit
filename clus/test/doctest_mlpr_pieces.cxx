// Port stage C of the external graph network's input chain (pr_ml doc 109): float16, numpy's draws, links, pair network, watershed.
// The expected numbers are numpy's or follow by hand; comparisons with whole events are in check_mlpr_pieces.cxx.

#include "WireCellUtil/doctest.h"
#include "WireCellClus/MlprPieces.h"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <map>
#include <numeric>
#include <set>
#include <limits>

using namespace WireCell::Clus;

TEST_CASE("mlpr float16: nearest, ties to even, subnormals, overflow, and no detour through float32")
{
    CHECK(Mlpr::half_bits(0.0) == 0x0000);
    CHECK(Mlpr::half_bits(-0.0) == 0x8000);
    CHECK(Mlpr::half_bits(1.0) == 0x3c00);
    CHECK(Mlpr::half_bits(-2.0) == 0xc000);
    CHECK(Mlpr::half_bits(1.0 + 0x1p-11) == 0x3c00);             // a tie, to even: down
    CHECK(Mlpr::half_bits(1.0 + 3 * 0x1p-11) == 0x3c02);         // a tie, to even: up
    CHECK(Mlpr::half_bits(1.0 + 0x1p-11 + 0x1p-40) == 0x3c01);   // just above the tie: up
    CHECK(Mlpr::half_bits(static_cast<double>(static_cast<float>(1.0 + 0x1p-11 + 0x1p-40))) == 0x3c00);   // the trap
    CHECK(Mlpr::half_bits(0x1p-24) == 0x0001);
    CHECK(Mlpr::half_bits(0x1p-25) == 0x0000);
    CHECK(Mlpr::half_bits(0x1p-25 + 0x1p-60) == 0x0001);
    CHECK(Mlpr::half_bits(0x1p-14 - 0x1p-26) == 0x0400);         // rounds up into the normal numbers
    CHECK(Mlpr::half_bits(65504.0) == 0x7bff);
    CHECK(Mlpr::half_bits(65519.9) == 0x7bff);
    CHECK(Mlpr::half_bits(65520.0) == 0x7c00);
    CHECK(Mlpr::half_bits(1e300) == 0x7c00);
    CHECK(Mlpr::half_bits(1e-300) == 0x0000);
    CHECK(std::isnan(Mlpr::half_value(Mlpr::half_bits(std::numeric_limits<double>::quiet_NaN()))));
    int bad = 0;
    for (int h = 0; h < 0x7c00; ++h) bad += Mlpr::half_bits(Mlpr::half_value(h)) != h;
    CHECK(bad == 0);
}

TEST_CASE("mlpr draws: CRC-32 of a text, and numpy's default_rng")
{
    CHECK(Mlpr::text_seed("123456789") == 0xCBF43926u);
    CHECK(Mlpr::text_seed("") == 0u);
    // numpy.random.default_rng(0).random(2) and its first 64-bit number
    CHECK(Mlpr::Draws(0).raw() == 11749869230777074271ull);
    Mlpr::Draws d(0);
    CHECK(d.unit() == doctest::Approx(0.6369616873214543).epsilon(1e-15));
    CHECK(d.unit() == doctest::Approx(0.2697867137638703).epsilon(1e-15));
}

namespace {
    // as the component stores a point: several coordinates side by side.  noipa: the compiler must not see the numbers
    [[gnu::noipa]] void store(std::vector<Mlpr::Point3>& out, const Mlpr::Point3& p)
    {
        out.push_back({Mlpr::as_recorded(p[0]), Mlpr::as_recorded(p[1]), Mlpr::as_recorded(p[2])});
    }
}  // namespace

TEST_CASE("mlpr as_recorded: rounds to float32 also where the compiler converts two numbers at once")
{
    // GCC 12.2 at -O2 turns double -> float -> double of a pair of neighbours into nothing (its SLP vectorizer)
    std::vector<Mlpr::Point3> out;
    store(out, {281.899999999986, 3543.5623677926383, 119.608711241});
    CHECK(out[0][0] == 281.899993896484375);
    CHECK(out[0][1] == 3543.562255859375);
    CHECK(out[0][2] == 119.60871124267578125);
}

TEST_CASE("mlpr class: the first of the largest; groups")
{
    uint16_t c[7] = {0, 5, 9, 9, 3, 0, 1};
    CHECK(Mlpr::class_of(c) == 2);
    CHECK(Mlpr::class_group(3) == Mlpr::class_group(4));
    CHECK(Mlpr::class_group(5) == 5);
    CHECK_FALSE(Mlpr::takes_long_links(2));
    CHECK(Mlpr::takes_long_links(3));
}

TEST_CASE("mlpr near links: strictly below the radius, k nearest, neighbour by neighbour")
{
    // on a line at 0, 5, 15, 35 mm
    const std::vector<Mlpr::Point3> x{{0, 0, 0}, {5, 0, 0}, {15, 0, 0}, {35, 0, 0}};
    auto l = Mlpr::near_links(x, 8, 20.0);    // 15 to 35 is exactly 20: not taken
    CHECK(l.i == std::vector<int>{0, 1, 2, 0, 1, 2});
    CHECK(l.j == std::vector<int>{1, 0, 1, 2, 2, 0});
    CHECK(l.d == std::vector<double>{5, 5, 10, 15, 10, 15});
    l = Mlpr::near_links(x, 1, 20.0);
    CHECK(l.size() == 3);
    CHECK(Mlpr::near_links({{1, 2, 3}}, 8, 20.0).size() == 0);
    CHECK(Mlpr::near_links({}, 8, 20.0).size() == 0);
    // two points at one place: each has a neighbour at distance 0, itself or the other
    l = Mlpr::near_links({{0, 0, 0}, {0, 0, 0}}, 8, 20.0);
    CHECK(l.size() == 2);
    CHECK(l.d == std::vector<double>{0, 0});
}

TEST_CASE("mlpr long links: 10 mm is taken, 100 mm is not, one group only, each pair once")
{
    const std::vector<Mlpr::Point3> x{{0, 0, 0}, {10, 0, 0}, {100, 0, 0}, {4, 0, 0}, {0, 30, 0}};
    const std::vector<int64_t> g{3, 3, 3, 3, 5};
    auto l = Mlpr::long_links(x, g, {1, 1, 1, 0, 1});
    CHECK(l.i == std::vector<int>{0, 1});
    CHECK(l.j == std::vector<int>{1, 2});
    CHECK(l.d == std::vector<double>{10, 90});
    CHECK_THROWS(Mlpr::long_links(x, g, {1}));
}

TEST_CASE("mlpr far links: 20 to 50 mm, inside a group, sorted, each pair once, same seed same links")
{
    std::vector<Mlpr::Point3> x;
    std::vector<int64_t> g;
    for (int i = 0; i < 60; ++i) {
        x.push_back({3.0 * i, 0.0, 0.0});
        g.push_back(i % 2);
    }
    const auto l = Mlpr::far_links(x, g, 7);
    REQUIRE(l.size() > 20);
    for (size_t e = 0; e < l.size(); ++e) {
        CHECK(l.i[e] < l.j[e]);
        CHECK(g[l.i[e]] == g[l.j[e]]);
        CHECK((l.d[e] >= 20.0 && l.d[e] <= 50.0));
        if (e) CHECK((l.i[e - 1] < l.i[e] || (l.i[e - 1] == l.i[e] && l.j[e - 1] < l.j[e])));
    }
    CHECK(Mlpr::far_links(x, g, 7).j == l.j);
    CHECK(Mlpr::far_links(x, g, 8).j != l.j);
}

TEST_CASE("mlpr pair network: both orders of a pair count the same; wrong layers are refused")
{
    Mlpr::PairNet::Layer a{2, 7, std::vector<double>(14, 0.0), {0.0, 0.0}}, b{1, 2, {1.0, 1.0}, {0.0}}, c{1, 1, {1.0}, {0.25}};
    a.weight[2] = 1.0;    // first unit: p_i - p_j
    a.weight[7 + 4] = 1.0;    // second unit: the step in x, in cm
    const Mlpr::PairNet net({a, b, c}, 1);
    Mlpr::Links l;
    l.add(0, 1, 0);
    l.add(1, 0, 0);
    const auto p = net.p_cut({0.5, -0.25}, {{0, 0, 0}, {10, 0, 0}}, l);
    REQUIRE(p.size() == 2);
    CHECK(p[0] == p[1]);
    const auto gelu = [](double v) { return 0.5 * v * (1 + std::erf(v / std::sqrt(2.0))); };
    const auto one = [&](double d, double s) { return gelu(gelu(d) + gelu(s)) + 0.25; };
    CHECK(p[0] == doctest::Approx(1 / (1 + std::exp(-0.5 * (one(0.75, 1.0) + one(-0.75, -1.0))))).epsilon(1e-14));
    CHECK_THROWS(Mlpr::PairNet({a, b, c}, 2));
}

namespace {
    // near links with their P(cut), far links with theirs -> pieces of n points
    std::vector<int> cut(int n, std::vector<std::array<int, 2>> near, std::vector<double> pn, std::vector<std::array<int, 2>> far,
                         std::vector<double> pf)
    {
        Mlpr::Links a, b;
        for (auto [i, j] : near) a.add(i, j, 0);
        for (auto [i, j] : far) b.add(i, j, 0);
        return Mlpr::watershed(n, Mlpr::bonds(a, pn, {}, {}, b, pf, 0.5));
    }
}  // namespace

TEST_CASE("mlpr watershed: the cases of the reference's own test")
{
    using V = std::vector<int>;
    CHECK(cut(3, {{0, 1}, {1, 2}}, {0.1, 0.2}, {{0, 2}}, {0.95}) == V{0, 0, 1});    // a strong veto keeps 2 out
    CHECK(cut(3, {{0, 1}, {1, 2}}, {0.1, 0.2}, {{0, 2}}, {0.7}) == V{0, 0, 0});     // a weak one comes too late
    CHECK(cut(3, {{0, 1}, {1, 2}}, {0.1, 0.2}, {{0, 2}}, {0.85}) == V{0, 0, 1});
    CHECK(cut(3, {{0, 1}, {1, 2}}, {0.1, 0.2}, {{0, 2}}, {0.4}) == V{0, 0, 0});     // below the threshold: no veto
    CHECK(cut(3, {{0, 1}, {1, 2}}, {0.1, 0.6}, {}, {}) == V{0, 0, 1});
    // the veto moves with a join: 0-1, veto 1|3, 0-2, then 2-3 is refused
    CHECK(cut(4, {{0, 1}, {0, 2}, {2, 3}}, {0.01, 0.1, 0.2}, {{1, 3}}, {0.95}) == V{0, 0, 0, 1});
    // equal weight: attractive first
    CHECK(cut(2, {{0, 1}}, {0.25}, {{0, 1}}, {0.75}) == V{0, 0});
    CHECK(cut(0, {}, {}, {}, {}).empty());
}

TEST_CASE("mlpr columns after the network: shares, embedding, score, capped distance")
{
    const float logit[7] = {0, 0, 0, 0, 0, 0, 0}, emb[8] = {1, -1, 0.5, 0, 2, 3, 4, 5}, near[2] = {0, 0}, far[2] = {-200, 10};
    const std::array<double, 7> w{1, 1, 16, 1, 1, 1, 1};    // 16^0.75 = 8
    auto c = Mlpr::point_columns(logit, emb, near, w);
    const double seventh = Mlpr::as_half(1.0 / 7.0), total = 6 * seventh + seventh / 8;
    CHECK(c[0] == Mlpr::half_bits(seventh / total));
    CHECK(c[2] == Mlpr::half_bits(seventh / 8 / total));
    CHECK(Mlpr::class_of(c.data()) == 0);
    CHECK(Mlpr::half_value(c[7]) == 1);
    CHECK(Mlpr::half_value(c[14]) == 5);
    CHECK(Mlpr::half_value(c[15]) == 0.5);
    CHECK(Mlpr::half_value(c[16]) == 0);
    c = Mlpr::point_columns(logit, emb, far, w);
    CHECK(c[15] == 0);
    CHECK(Mlpr::half_value(c[16]) == 1);    // 40 mm and more
}

TEST_CASE("mlpr pair network: equal to the plain formula, also far out; both directions of a link exactly equal")
{
    // three layers with fixed pseudo-random weights; the first ones large, so that the GELU's table, its ends and beyond are used
    const int dim = 4, n = 60;
    Mlpr::Draws draw(5);
    const auto layer = [&](int nout, int nin, double size) {
        Mlpr::PairNet::Layer l{nout, nin, {}, {}};
        for (int a = 0; a < nout * nin; ++a) l.weight.push_back(size * (2 * draw.unit() - 1));
        for (int a = 0; a < nout; ++a) l.bias.push_back(2 * draw.unit() - 1);
        return l;
    };
    const auto a = layer(8, 4 * dim + 3, 6.0), b = layer(8, 8, 0.6), c = layer(1, 8, 0.2);
    std::vector<double> pp;
    std::vector<Mlpr::Point3> x;
    for (int i = 0; i < n * dim; ++i) pp.push_back(Mlpr::as_half(2 * draw.unit() - 1));
    for (int i = 0; i < n; ++i) x.push_back({30 * draw.unit(), 30 * draw.unit(), 30 * draw.unit()});
    Mlpr::Links l;
    for (int r = 0; r < 1500; ++r) {    // more than one chunk
        const int i = draw.raw() % n, j = draw.raw() % n;
        l.add(i, j, 0);
        l.add(j, i, 0);
    }
    const auto gelu = [](double v) { return 0.5 * v * std::erfc(-v / std::sqrt(2.0)); };
    double lowest = 0, highest = 0;
    const auto apply = [](const Mlpr::PairNet::Layer& w, const std::vector<double>& in) {
        std::vector<double> out(w.bias);
        for (int o = 0; o < w.nout; ++o) {
            for (int k = 0; k < w.nin; ++k) out[o] += w.weight[o * w.nin + k] * in[k];
        }
        return out;
    };
    const auto plain = [&](int i, int j) {
        std::vector<double> in(4 * dim + 3);
        for (int k = 0; k < dim; ++k) {
            const double p = pp[i * dim + k], q = pp[j * dim + k];
            in[k] = p;
            in[dim + k] = q;
            in[2 * dim + k] = p - q;
            in[3 * dim + k] = p * q;
        }
        for (int k = 0; k < 3; ++k) in[4 * dim + k] = (x[j][k] - x[i][k]) / 10.0;
        for (const auto* w : {&a, &b}) {
            in = apply(*w, in);
            for (double& v : in) {
                lowest = std::min(lowest, v);
                highest = std::max(highest, v);
                v = gelu(v);
            }
        }
        return apply(c, in)[0];
    };
    const auto p = Mlpr::PairNet({a, b, c}, dim).p_cut(pp, x, l);
    double worst = 0;
    int unequal = 0;
    for (size_t e = 0; e < l.size(); e += 2) {
        unequal += p[e] != p[e + 1];
        worst = std::max(worst, std::abs(p[e] - 1 / (1 + std::exp(-0.5 * (plain(l.i[e], l.j[e]) + plain(l.j[e], l.i[e]))))));
    }
    CHECK(unequal == 0);
    CHECK(worst < 1e-14);
    CHECK(lowest < -9);
    CHECK(highest > 9);
}

namespace {
    // a lattice (many equal distances), 5 x 4.8 x 3 mm, with a wavy class border and pair vectors from the place; the same for a place always
    struct Lattice {
        Mlpr::PieceInput in;
        explicit Lattice(int nx)
        {
            in.seed = 12345;
            in.steady = true;
            for (int i = 0; i < nx; ++i) {
                for (int j = 0; j < 6; ++j) {
                    for (int k = 0; k < 6; ++k) {
                        const Mlpr::Point3 p{Mlpr::as_recorded(5.0 * i + 1.3), Mlpr::as_recorded(4.8 * j), Mlpr::as_recorded(3.0 * k)};
                        in.xraw.push_back(p);
                        in.xnet.push_back(p);
                        in.cls.push_back(j > 3 && i % 9 == 0 ? 3 : 1);
                        in.cluster.push_back(7);
                        in.pp.push_back(std::sin(0.11 * p[0]) + 0.3 * std::sin(0.9 * p[1]));
                    }
                }
            }
        }
        Mlpr::PieceInput rows(const std::vector<int>& r) const
        {
            Mlpr::PieceInput o;
            o.seed = in.seed;
            o.steady = in.steady;
            for (int i : r) {
                o.xraw.push_back(in.xraw[i]);
                o.xnet.push_back(in.xnet[i]);
                o.cls.push_back(in.cls[i]);
                o.cluster.push_back(in.cluster[i]);
                o.pp.push_back(in.pp[i]);
            }
            return o;
        }
    };
    // another order of n rows
    std::vector<int> other_order(size_t n)
    {
        std::vector<int> r(n);
        std::iota(r.begin(), r.end(), 0);
        Mlpr::Draws rng(99);
        for (size_t i = n - 1; i > 0; --i) std::swap(r[i], r[size_t(rng.unit() * double(i + 1))]);
        return r;
    }
    // the same division of the points?
    bool same_pieces(const std::vector<int>& a, const std::vector<int>& b)
    {
        std::map<int, int> ab, ba;
        for (size_t i = 0; i < a.size(); ++i) {
            if (ab.emplace(a[i], b[i]).first->second != b[i] || ba.emplace(b[i], a[i]).first->second != a[i]) return false;
        }
        return a.size() == b.size();
    }
}  // namespace

TEST_CASE("mlpr steady pieces: another order of the points and other last digits give the same pieces")
{
    const Lattice all(80);
    const size_t n = all.in.xraw.size();
    // a pair is cut when the vectors differ: |p_i - p_j| through two units
    const Mlpr::PairNet net({Mlpr::PairNet::Layer{2, 7, {0, 0, 9, 0, 0, 0, 0, 0, 0, -9, 0, 0, 0, 0}, {0, 0}}, Mlpr::PairNet::Layer{1, 2, {1, 1}, {0}},
                             Mlpr::PairNet::Layer{1, 1, {1}, {-1.5}}},
                            1);
    const auto ref = Mlpr::cut_pieces(all.in, net);
    REQUIRE(ref.size() == n);
    CHECK(ref[0] == 0);    // numbered by the first point
    CHECK(*std::max_element(ref.begin(), ref.end()) > 2);
    const auto r = other_order(n);
    std::vector<int> want;
    for (int i : r) want.push_back(ref[i]);
    CHECK(same_pieces(Mlpr::cut_pieces(all.rows(r), net), want));
    auto digits = all.in;
    Mlpr::Draws rng(5);
    for (auto& p : digits.xraw) {
        for (auto& v : p) v += 1e-4 * (rng.unit() - 0.5);
    }
    CHECK(same_pieces(Mlpr::cut_pieces(digits, net), ref));
}

TEST_CASE("mlpr steady far links: 20 to 50 mm, as many as with the draw, and a point less changes only its neighbourhood")
{
    const Lattice all(80);
    const size_t n = all.in.xraw.size();
    const std::vector<int64_t> group(n, 0);
    const auto a = Mlpr::steady_far_links(all.in.xraw, group, 1), b = Mlpr::steady_far_links(all.in.xraw, group, 2);
    const auto today = Mlpr::far_links(all.in.xraw, group, 1);
    CHECK(double(a.size()) / double(today.size()) == doctest::Approx(1.0).epsilon(0.05));
    CHECK(a.i != b.i);    // the seed counts
    for (size_t e = 0; e < a.size(); ++e) CHECK((a.i[e] < a.j[e] && a.d[e] >= 20.0 && a.d[e] <= 50.0));

    // without the first point, the lowest one: links between places
    using Pair = std::pair<Mlpr::Point3, Mlpr::Point3>;
    const auto places = [](const Mlpr::Links& l, const std::vector<Mlpr::Point3>& x) {
        std::set<Pair> s;
        for (size_t e = 0; e < l.size(); ++e) s.insert({std::min(x[l.i[e]], x[l.j[e]]), std::max(x[l.i[e]], x[l.j[e]])});
        return s;
    };
    const std::vector<Mlpr::Point3> less(all.in.xraw.begin() + 1, all.in.xraw.end());
    const std::vector<int64_t> g(n - 1, 0);
    const auto differ = [&](const Mlpr::Links& u, const Mlpr::Links& v) {
        const auto p = places(u, all.in.xraw), q = places(v, less);
        std::vector<Pair> d;
        std::set_symmetric_difference(p.begin(), p.end(), q.begin(), q.end(), std::back_inserter(d));
        return d.size();
    };
    CHECK(differ(a, Mlpr::steady_far_links(less, g, 1)) < a.size() / 50);
    CHECK(differ(today, Mlpr::far_links(less, g, 1)) > a.size());    // today: nearly all of them
    CHECK_THROWS(Mlpr::steady_far_links(less, group, 1));
}
