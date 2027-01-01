// ParticleTree (pr_ml doc 123, O1116) on small cases: against every possible tree, and with known answers.
#include "WireCellClus/ParticleTree.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/doctest.h"

#include <cmath>
#include <limits>
#include <random>

using namespace WireCell::Clus::ParticleTree;

namespace {
    struct Rows {
        int npieces{0};
        std::vector<int> child, parent;
        std::vector<double> score;
        void add(int c, int p, double s)
        {
            child.push_back(c);
            parent.push_back(p);
            score.push_back(s);
        }
        std::vector<int> best() const { return best_tree(npieces, child, parent, score); }
        // the sum of the scores if these rows make a tree, else -infinity
        double sum(const std::vector<int>& taken) const
        {
            double s = 0;
            for (int c = 0; c < npieces; ++c) {
                int at = c;
                for (int step = 0; at >= 0; ++step) {
                    if (step > npieces) return -std::numeric_limits<double>::infinity();
                    at = parent[taken[at]];
                }
                s += score[taken[c]];
            }
            return s;
        }
        // the largest sum over all possible trees
        double largest() const
        {
            std::vector<std::vector<int>> of(npieces);
            for (size_t i = 0; i < child.size(); ++i) of[child[i]].push_back(i);
            std::vector<size_t> at(npieces, 0);
            double best = -std::numeric_limits<double>::infinity();
            while (true) {
                std::vector<int> taken(npieces);
                for (int c = 0; c < npieces; ++c) taken[c] = of[c][at[c]];
                best = std::max(best, sum(taken));
                int c = 0;
                while (c < npieces && ++at[c] == of[c].size()) at[c++] = 0;
                if (c == npieces) return best;
            }
        }
    };
}  // namespace

TEST_CASE("particle tree: two pieces that want each other")
{
    Rows r;
    r.npieces = 2;
    r.add(0, kStart, -3);
    r.add(0, 1, 0);
    r.add(1, kStart, -4);
    r.add(1, 0, 0);
    CHECK(r.best() == std::vector<int>{0, 3});    // the cheaper way out of the loop: piece 0 from START
}

TEST_CASE("particle tree: a loop within a loop")
{
    // 0 and 1 want each other, then the two and piece 2 want each other; only piece 2 has a cheap way to NONE
    Rows r;
    r.npieces = 3;
    r.add(0, 1, 0);
    r.add(1, 0, 0);
    r.add(1, 2, -1);
    r.add(2, 0, -0.5);
    r.add(0, kStart, -50);
    r.add(1, kStart, -50);
    r.add(2, kNone, -2);
    CHECK(r.best() == std::vector<int>{0, 2, 6});
}

TEST_CASE("particle tree: equal scores take the first row by child, parent, row")
{
    Rows r;
    r.npieces = 2;
    r.add(1, 0, 0);
    r.add(1, 0, 0);
    r.add(1, kStart, 0);
    r.add(0, kStart, 0);
    r.add(0, kNone, 0);
    r.add(1, kStart, 0);
    CHECK(r.best() == std::vector<int>{4, 2});
}

TEST_CASE("particle tree: against every possible tree")
{
    std::mt19937 g(3);
    std::uniform_real_distribution<double> u(0, 1);
    std::normal_distribution<double> gauss;
    int cases = 0, loops = 0;
    for (int t = 0; t < 2000; ++t) {
        Rows r;
        r.npieces = 1 + g() % 5;
        for (int c = 0; c < r.npieces; ++c) {
            auto score = [&] { return t % 3 ? gauss(g) : -static_cast<double>(g() % 4); };
            const double far = t % 2 ? 2 : 0;    // START and NONE made dear: more loops
            r.add(c, kStart, score() - far);
            if (u(g) < 0.5) r.add(c, kNone, score() - far);
            for (int p = 0; p < r.npieces; ++p) {
                if (p != c && u(g) < 0.7) r.add(c, p, score());
            }
        }
        const auto taken = r.best();
        REQUIRE(taken.size() == static_cast<size_t>(r.npieces));
        for (int c = 0; c < r.npieces; ++c) REQUIRE(r.child[taken[c]] == c);
        REQUIRE(std::abs(r.sum(taken) - r.largest()) < 1e-9);
        // the best row of every piece alone: does it make a loop?
        std::vector<int> alone(r.npieces, -1);
        for (size_t i = 0; i < r.child.size(); ++i) {
            int& a = alone[r.child[i]];
            if (a < 0 || r.score[i] > r.score[a]) a = i;
        }
        loops += !std::isfinite(r.sum(alone));
        ++cases;
    }
    CHECK(cases == 2000);
    CHECK(loops > 300);
}

TEST_CASE("particle tree: from the scores of the network")
{
    // three pieces; 1 and 2 want each other, 1 also goes well with 0
    const std::vector<int> child{0, 0, 0, 1, 1, 1, 1, 2, 2, 2}, parent{kStart, kNone, 1, kStart, kNone, 0, 2, kStart, kNone, 1};
    const std::vector<float> ps{5, 0, 1, 0, 0, 1, 6, 0, 0, 6};
    std::vector<float> ls(child.size() * kNumLinks, 0);
    for (size_t i = 0; i < child.size(); ++i) ls[i * kNumLinks + kFar] = 9;    // not allowed but from NONE
    ls[0 * kNumLinks + kPrimary] = 9;
    ls[5 * kNumLinks + kSame] = 9;
    ls[6 * kNumLinks + kSame] = 9;
    ls[9 * kNumLinks + kDaughter] = 9;
    const auto t = decode(3, child, parent, ps, ls);
    CHECK(t.parent == std::vector<int>{kStart, 0, 1});
    CHECK(t.link == std::vector<int>{kPrimary, kSame, kDaughter});
    CHECK(t.row == std::vector<int>{0, 5, 9});
}

TEST_CASE("particle tree: which links are allowed")
{
    for (int k = 0; k < kNumLinks; ++k) {
        CHECK(allowed(7, k) == (k <= kGap || k == kNeutron));
        CHECK(allowed(kStart, k) == (k >= kPrimary && k <= kNeutron));
        CHECK(allowed(kNone, k) == (k == kFar));
    }
}

TEST_CASE("particle tree: input that is refused")
{
    const double nan = std::numeric_limits<double>::quiet_NaN(), inf = std::numeric_limits<double>::infinity();
    CHECK(best_tree(0, {}, {}, {}).empty());
    CHECK_THROWS_AS(best_tree(1, {}, {}, {}), WireCell::ValueError);                                // no row
    CHECK_THROWS_AS(best_tree(2, {0, 1}, {kStart, 0}, {0, 0}), WireCell::ValueError);               // piece 1 without START and NONE
    CHECK_THROWS_AS(best_tree(1, {0, 0}, {kStart, 0}, {0, 0}), WireCell::ValueError);               // its own parent
    CHECK_THROWS_AS(best_tree(1, {0, 0}, {kStart, 1}, {0, 0}), WireCell::ValueError);               // no such parent
    CHECK_THROWS_AS(best_tree(1, {0, 0}, {kStart, -3}, {0, 0}), WireCell::ValueError);
    CHECK_THROWS_AS(best_tree(1, {0, 1}, {kStart, kStart}, {0, 0}), WireCell::ValueError);          // no such piece
    CHECK_THROWS_AS(best_tree(1, {0}, {kStart}, {nan}), WireCell::ValueError);
    CHECK_THROWS_AS(best_tree(1, {0}, {kStart}, {-inf}), WireCell::ValueError);
    CHECK_THROWS_AS(best_tree(1, {0}, {kStart}, {0, 0}), WireCell::ValueError);
    CHECK_THROWS_AS(decode(1, {0}, {kStart}, {0}, {0, 0}), WireCell::ValueError);                   // nine scores of links are wanted
}
