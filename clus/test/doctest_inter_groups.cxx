#include "WireCellClus/InterGroups.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/doctest.h"

#include <cmath>

using namespace WireCell::Clus;
using namespace WireCell::Clus::InterGroups;

namespace {
    std::vector<InterPieces::Point3> lattice(int n, double step)
    {
        std::vector<InterPieces::Point3> p;
        for (int i = 0; i < n * n * n; ++i) p.push_back({step * ((i * 7) % n), step * ((i / n * 5) % n), step * (i / (n * n))});
        return p;
    }
    // pieces that only know their points: piece of each point
    InterPieces::Pieces pieces(const std::vector<int>& point_piece)
    {
        InterPieces::Pieces p;
        p.point_piece = point_piece;
        for (int i : point_piece) {
            if (static_cast<size_t>(i) >= p.pieces.size()) p.pieces.resize(i + 1);
        }
        return p;
    }
    float sure(double logit) { return static_cast<float>(1 / (1 + std::exp(-logit))); }
}  // namespace

// The pieces hang on which of several equally near points the tree takes, and that on the order GNU's std::nth_element leaves behind, which
// the standard does not fix.  The numbers are the choices of scipy 1.14.1, with which the networks' inputs were made; every one of these
// questions has equally near places.  If this test fails after a change of compiler or library, pieces can come out differently from those
// the networks were trained on: do not change the numbers, look at InterPieces::Tree.
TEST_CASE("inter pieces: among equally near places the tree takes the one that scipy takes")
{
    const auto check = [](int n, double step, uint64_t expected, const std::vector<size_t>& first) {
        const auto p = lattice(n, step);
        const InterPieces::Tree t(p);
        uint64_t h = 14695981039346656037ULL;
        size_t k = 0;
        for (int part = 0; part < 2; ++part) {
            for (const auto& a : p) {
                const size_t j = t.nearest({a[0] + step / 2, a[1] + (part ? 0 : step / 2), a[2] + (part ? 0 : step / 2)}).first;
                if (k < first.size()) CHECK(j == first[k]);
                ++k;
                h = (h ^ j) * 1099511628211ULL;
            }
        }
        CHECK(h == expected);
    };
    check(9, 3.0, 3971758227260660748ULL, {103, 104, 2, 102, 103, 104, 24, 88});
    check(13, 10.0, 10819155179710984408ULL, {169, 1, 2, 172, 173, 176, 279, 176});
}

TEST_CASE("inter groups: the nearest links of each kind")
{
    InterPieces::Values v;
    auto add = [&](int a, int b, int rank, bool same) {
        v.links.push_back({a, b});
        v.rank.push_back(rank);
        std::array<float, InterPieces::kLinkValues> x{};
        x[0] = same;    // same_dv
        x[5] = rank;
        v.link_values.push_back(x);
    };
    add(0, 1, 12, true);
    add(0, 2, 13, true);
    add(0, 3, 8, false);
    add(0, 4, 9, false);
    add(1, 2, 0, false);
    const auto o = nearest_links(v);
    REQUIRE(o.links.size() == 3);
    CHECK(o.links[0] == Link{0, 1});
    CHECK(o.links[1] == Link{0, 3});
    CHECK(o.links[2] == Link{1, 2});
    CHECK(o.across == std::vector<char>{0, 1, 1});
    CHECK(o.values[1][5] == 8);
    CHECK(nearest_links(v, 24, 9).links.size() == 5);
    v.rank.pop_back();
    CHECK_THROWS_AS(nearest_links(v), WireCell::ValueError);
}

TEST_CASE("inter groups: bundles of clusters with the same time")
{
    // piece 0: cluster 5 (10) and 6 (30); piece 1: cluster 7; piece 2: cluster 8, no flash; piece 3: clusters 8 and 9, both without;
    // piece 4: cluster 10, flash 0.9 us after that of 6; piece 5: cluster 11, 0.9 us later still; piece 6: cluster 12, far away
    const auto p = pieces({0, 0, 1, 2, 3, 3, 4, 5, 6, 0});
    const std::vector<int> cluster{5, 6, 7, 8, 8, 9, 10, 11, 12, 6};
    const std::vector<double> q{10, 15, 5, 7, 4, 4, 1, 1, 1, 15};
    std::map<int, Label> flash{{5, {100, 1}}, {6, {3.0, 2}}, {7, {3.0, 2}}, {10, {3.9, 3}}, {11, {4.8, 4}}, {12, {-50, 5}}};
    const auto b = make_bundles(p, cluster, q, flash);
    CHECK(b.bundle[0] == b.bundle[1]);
    CHECK(b.bundle[4] == b.bundle[0]);    // times chain
    CHECK(b.bundle[5] == b.bundle[0]);
    CHECK(b.bundle[6] == 0);
    CHECK(b.bundle[0] == 1);
    CHECK(b.time[0] == 3.0);
    CHECK(b.id[0] == 2);
    CHECK(b.bundle[2] == kAlone + 8);
    CHECK(b.bundle[3] == kAlone + 8);    // equal charge and points: the lower cluster
    CHECK(b.cluster[3] == 8);
    CHECK(b.cluster[0] == -1);
    CHECK(std::isnan(b.time[2]));
    CHECK(make_bundles(p, cluster, q, flash, 0.5).bundle[4] != make_bundles(p, cluster, q, flash, 0.5).bundle[0]);

    // two clusters of one flash count together against a third
    const auto one = pieces({0, 0, 0});
    const auto c = make_bundles(one, {1, 2, 3}, {4, 4, 7}, {{1, {10, 1}}, {2, {10, 1}}, {3, {20, 2}}});
    CHECK(c.time[0] == 10);
    // nothing known at all
    const auto none = make_bundles(p, cluster, q, {});
    CHECK(none.bundle[1] == kAlone + 7);
    // equal charge: more points; equal points, too: one with a time
    CHECK(make_bundles(pieces({0, 0, 0}), {1, 2, 2}, {4, 2, 2}, {{1, {10, 1}}}).cluster[0] == 2);
    CHECK(make_bundles(pieces({0, 0}), {1, 2}, {4, 4}, {{2, {10, 1}}}).time[0] == 10);

    CHECK_THROWS_AS(make_bundles(p, {1}, q, flash), WireCell::ValueError);
    CHECK_THROWS_AS(make_bundles(pieces({0, 2}), {1, 1}, {1, 1}, {}), WireCell::ValueError);    // piece 1 has no point
}

TEST_CASE("inter groups: the search joins by score, inside bundles and drift ranges")
{
    const std::vector<double> q(5, 1e4);
    const std::vector<Link> l{{0, 1}, {1, 2}, {2, 3}, {3, 4}};
    const std::vector<char> in(4, 0);
    const std::vector<Range> wide(5, {-1000, 1000});
    const std::vector<int64_t> one(5, 0);
    const std::vector<std::vector<float>> yes{{sure(3), sure(3), sure(-3), sure(3)}};
    CHECK(make_groups(q, l, in, yes, 0, one, wide) == std::vector<int>{0, 0, 0, 1, 1});
    CHECK(make_groups(q, l, in, yes, 4, one, wide) == std::vector<int>{0, 1, 2, 3, 4});              // stricter than any score
    CHECK(make_groups(q, l, in, yes, 0, {0, 0, 1, 1, 1}, wide) == std::vector<int>{0, 0, 1, 2, 2});    // two bundles
    auto r = wide;
    r[2] = {1020, 1100};    // 20 mm beyond the others: just allowed with 10 mm on each side
    CHECK(make_groups(q, l, in, yes, 0, one, r) == std::vector<int>{0, 0, 0, 1, 1});
    r[2] = {1021, 1100};
    CHECK(make_groups(q, l, in, yes, 0, one, r) == std::vector<int>{0, 0, 1, 2, 2});
    // the average of the networks decides
    CHECK(make_groups(q, {{0, 1}}, {0}, {{sure(3)}, {sure(-1)}, {sure(-1)}}, 0, one, wide)[1] == 0);
    CHECK(make_groups(q, {{0, 1}}, {0}, {{sure(3)}, {sure(-2)}, {sure(-2)}}, 0, one, wide)[1] == 1);
    // links across come after all others: 0 and 1 join first, and then their common range no longer fits piece 2
    const std::vector<Range> s{{0, 100}, {80, 300}, {0, 50}, {0, 1}, {0, 1}};
    CHECK(make_groups(q, {{0, 2}, {0, 1}}, {1, 0}, {{sure(5), sure(1)}}, 0, one, s) == std::vector<int>{0, 0, 1, 2, 3});
    CHECK(make_groups(q, {{0, 2}, {0, 1}}, {0, 0}, {{sure(5), sure(1)}}, 0, one, s) == std::vector<int>{0, 1, 0, 2, 3});
    CHECK(make_groups({}, {}, {}, {{}}, 0, {}, {}).empty());
    CHECK_THROWS_AS(make_groups(q, l, in, {}, 0, one, wide), WireCell::ValueError);
    CHECK_THROWS_AS(make_groups(q, {{0, 9}}, {0}, {{0.5f}}, 0, one, wide), WireCell::ValueError);
}

TEST_CASE("inter groups: drift ranges")
{
    InterPieces::Pieces p;
    p.pieces.resize(2);
    p.pieces[1].volume = 1;
    InterPieces::Values v;
    v.pieces.resize(2);
    v.pieces[0][18] = -0.5f;    // tlo
    v.pieces[0][19] = 0.25f;    // thi
    v.pieces[1][19] = 1.0f;
    const auto r = drift_ranges(p, v, {{{-1000, 0, 1}, {3000, 0, -1}}, {}});
    CHECK(r[0].low == -500);
    CHECK(r[0].high == 250);
    CHECK(r[1].high == 3000);
}
