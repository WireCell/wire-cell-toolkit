// SecondPass (pr_ml doc 123, O1139): small cases worked out by hand, refusals, and the last digit of the axes.
#include "WireCellClus/SecondPass.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/doctest.h"

#include <algorithm>
#include <cmath>
#include <limits>

using namespace WireCell::Clus;
using namespace WireCell::Clus::SecondPass;
using ParticleTree::kNone;
using ParticleTree::kStart;

namespace {
    struct Event {
        Pieces pieces;
        Rows rows;
        /// a piece with cells at equal charge
        int piece(float charge, std::vector<Point3> cells, int kind = 0, int interaction = 0)
        {
            const int i = pieces.kind.size();
            pieces.kind.push_back(kind);
            pieces.volume.push_back(0);
            pieces.interaction.push_back(interaction);
            pieces.charge.push_back(charge);
            pieces.fit.emplace_back();
            pieces.fit.back().fill(std::numeric_limits<float>::quiet_NaN());
            for (const auto& c : cells) {
                pieces.cell_piece.push_back(i);
                pieces.cells.push_back(c);
            }
            return i;
        }
        /// a row; the named link gets all of the row's link share
        void row(int child, int parent, float score, int link)
        {
            rows.child.push_back(child);
            rows.parent.push_back(parent);
            rows.parent_score.push_back(score);
            for (int k = 0; k < ParticleTree::kNumLinks; ++k) rows.link_score.push_back(k == link ? 50 : 0);
        }
        Tree tree() const { return ParticleTree::decode(pieces.kind.size(), rows.child, rows.parent, rows.parent_score, rows.link_score); }
        Parts parts() const { return make_parts(pieces, rows, tree()); }
    };
    template <size_t N>
    size_t place(const std::array<std::string, N>& names, const std::string& n)
    {
        const auto it = std::find(names.begin(), names.end(), n);
        REQUIRE(it != names.end());
        return it - names.begin();
    }
    float value(const Parts& p, int part, const std::string& n) { return p.values.at(part)[place(part_names(), n)]; }
    float number(const Parts& p, int child, int parent, const std::string& n)
    {
        for (size_t r = 0; r < p.child.size(); ++r) {
            if (p.child[r] == child && p.parent[r] == parent) return p.numbers[r][place(row_names(), n)];
        }
        FAIL("no such row");
        return 0;
    }
    std::vector<Point3> along_z(double from, double to, double x = 0)
    {
        std::vector<Point3> c;
        for (double z = from; z <= to; z += 10) c.push_back({x, 0, z});
        return c;
    }
    /// Two pieces of one track from the start along z, a third piece that hangs from the second, and one far to the side with no parent.
    Event four()
    {
        Event e;
        e.pieces.starts = {{0, 0, 0}};
        e.piece(1000, along_z(0, 100));
        e.piece(600, along_z(110, 200));
        e.piece(300, along_z(210, 300));
        e.piece(50, {{500, 0, 0}}, 2);
        e.row(0, kStart, 10, 5);
        e.row(0, kNone, 0, 8);
        e.row(1, kStart, 0, 5);
        e.row(1, 0, 10, 0);
        e.row(2, kStart, 0, 5);
        e.row(2, 1, 10, 1);
        e.row(3, kStart, 0, 5);
        e.row(3, kNone, 10, 8);
        return e;
    }
}  // namespace

TEST_CASE("second pass: parts, and why a part may be a parent")
{
    const auto p = four().parts();
    CHECK(p.first_piece == std::vector<int>{0, 2, 3});
    CHECK(p.interaction == std::vector<int>{0, 0, 0});
    CHECK(p.kind == std::vector<int>{0, 0, 2});
    CHECK(p.charge == std::vector<float>{1600, 300, 50});
    // every part: START, NONE, parts.  Part 2 is smaller than both others: both are near enough in angle, none has it in its cone
    CHECK(p.child == std::vector<int>{0, 0, 1, 1, 1, 2, 2, 2, 2});
    CHECK(p.parent == std::vector<int>{kStart, kNone, kStart, kNone, 0, kStart, kNone, 0, 1});
    CHECK(p.why == std::vector<int>{0, 0, 0, 0, kFirstRow | kFirstParent | kAngle | kCone, 0, 0, kAngle, kAngle});
}

TEST_CASE("second pass: numbers of the parts")
{
    const auto p = four().parts();
    CHECK(value(p, 0, "lg_q") == doctest::Approx(std::log1p(1600.)));
    CHECK(value(p, 1, "q_share") == doctest::Approx(300 / 1950.));
    CHECK(value(p, 2, "lg_rank") == doctest::Approx(std::log1p(2.)));
    CHECK(value(p, 0, "lg_np") == doctest::Approx(std::log1p(2.)));
    CHECK(value(p, 0, "lg_len") == doctest::Approx(std::log1p(200.)));
    CHECK(value(p, 0, "linearity") == 1);
    CHECK(value(p, 0, "lg_r_near") == 0);
    CHECK(value(p, 1, "lg_r_near") == doctest::Approx(std::log1p(210.)));
    CHECK(value(p, 1, "lg_r_far") == doctest::Approx(std::log1p(300.)));
    CHECK(value(p, 0, "cos_axis_start") == doctest::Approx(1));
    CHECK(value(p, 0, "p_start") == doctest::Approx(1).epsilon(1e-3));
    CHECK(value(p, 2, "p_none") == doctest::Approx(1).epsilon(1e-3));
    CHECK(value(p, 1, "p_best_part") == doctest::Approx(1).epsilon(1e-3));
    CHECK(value(p, 0, "p1_start") == 1);
    CHECK(value(p, 2, "p1_none") == 1);
    CHECK(value(p, 1, "p1_depth") == doctest::Approx(std::log1p(1.)));
    CHECK(value(p, 0, "n_kids") == doctest::Approx(std::log1p(1.)));
    // one cell: no length, called straight, its axis points away from the start
    CHECK(value(p, 2, "lg_len") == 0);
    CHECK(value(p, 2, "linearity") == 1);
    CHECK(value(p, 2, "cos_axis_start") == 1);
    // a fit that says nothing: 0, and "not known"
    CHECK(value(p, 0, "root_dq_med") == 0);
    CHECK(value(p, 0, "root_k_dq_med") == 0);
}

TEST_CASE("second pass: numbers of the rows")
{
    const auto p = four().parts();
    CHECK(number(p, 1, 0, "ang") == 0);
    CHECK(number(p, 1, 0, "cos") == 1);
    CHECK(number(p, 1, 0, "in10") == 1);
    CHECK(number(p, 1, 0, "lg_gap") == doctest::Approx(std::log1p(10.)).epsilon(1e-3));
    CHECK(number(p, 1, 0, "pos_q") == 1);
    CHECK(number(p, 1, 0, "lg_q_end") == 0);
    CHECK(number(p, 1, 0, "tube50") == 1);
    CHECK(number(p, 1, 0, "larger") == 1);
    CHECK(number(p, 1, 0, "is_p1") == 1);
    CHECK(number(p, 1, 0, "has_row") == 1);
    CHECK(number(p, 1, 0, "p_link1") == doctest::Approx(1).epsilon(1e-3));
    CHECK(number(p, 0, kStart, "p_link5") == doctest::Approx(1).epsilon(1e-3));
    CHECK(number(p, 2, kNone, "is_p1") == 1);
    CHECK(number(p, 2, 0, "ang") == 0.5);
    CHECK(number(p, 2, 0, "has_row") == 0);
    CHECK(number(p, 2, 0, "tube100") == 0);
    CHECK(number(p, 2, 1, "sibling") == 0);
    // 16 bits: a third is not held exactly
    Event e;
    e.pieces.starts = {{0, 0, 0}};
    e.piece(1000, {{0, 0, 100}});
    e.piece(500, {{0, 0, 200}, {0, 50, 100}, {0, 100, 100}});
    e.row(0, kStart, 0, 5);
    e.row(1, kStart, 0, 5);
    CHECK(number(e.parts(), 1, 0, "in10") == 0.333251953125f);
}

TEST_CASE("second pass: interactions stay apart")
{
    Event e;
    e.pieces.starts = {{0, 0, 0}, {0, 0, 50}};
    e.piece(1000, along_z(0, 100));
    e.piece(10, along_z(100, 200), 0, 1);
    e.row(0, kStart, 0, 5);
    e.row(1, kStart, 0, 5);
    const auto p = e.parts();
    CHECK(p.parent == std::vector<int>{kStart, kNone, kStart, kNone});
    CHECK(value(p, 1, "lg_rank") == 0);
    CHECK(value(p, 1, "lg_r_near") == doctest::Approx(std::log1p(50.)));
    e.row(1, 0, 0, 1);
    CHECK_THROWS_AS(e.parts(), WireCell::ValueError);
}

TEST_CASE("second pass: what the network is asked")
{
    Event e;
    e.pieces.starts = {{0, 0, 0}, {0, 0, 50}};
    e.piece(1000, along_z(0, 100));
    e.piece(100, along_z(110, 200), 1);
    e.piece(10, {{0, 500, 0}}, 2, 1);
    for (int i = 0; i < 3; ++i) e.row(i, kStart, 0, 5);
    auto p = e.parts();
    const auto q = question(p);
    CHECK(q.parts == 3);
    CHECK(q.interactions == 2);
    CHECK(q.kind == std::vector<int64_t>{0, 1, 2});
    CHECK(q.c == std::vector<int64_t>{0, 0, 1, 1, 1, 2, 2});
    CHECK(q.p == std::vector<int64_t>{3, 4, 3, 4, 0, 5, 6});
    CHECK(q.ck == std::vector<int64_t>{0, 1, 0, 1, 2, 0, 1});
    CHECK(q.xn.size() == 3 * kPartValues);
    CHECK(q.xe.size() == 7 * kRowValues);
    CHECK(q.xn[kPartValues] == p.values[1][0]);
    p.child[0] = 3;
    CHECK_THROWS_AS(question(p), WireCell::ValueError);
    p.child.pop_back();
    CHECK_THROWS_AS(question(p), WireCell::ValueError);
}

TEST_CASE("second pass: the choice put back on the pieces")
{
    const auto e = four();
    const auto tree = e.tree();
    const auto p = e.parts();
    REQUIRE(tree.parent == std::vector<int>{kStart, 0, 1, kNone});
    auto back = [&](std::vector<int> parent, std::vector<int> link) {
        std::vector<float> sp, sl;
        for (size_t r = 0; r < p.child.size(); ++r) {
            sp.push_back(p.parent[r] == parent[p.child[r]] ? 10 : 0);
            for (int k = 0; k < ParticleTree::kNumLinks; ++k) sl.push_back(k == link[p.child[r]] ? 10 : 0);
        }
        return put_back(p, tree, sp, sl);
    };
    // kept: piece 2 still hangs from piece 1, not from the first piece of the part; only the link changes
    auto t = back({kStart, 0, kNone}, {5, 2, 8});
    CHECK(t.parent == std::vector<int>{kStart, 0, 1, kNone});
    CHECK(t.link == std::vector<int>{5, 0, 2, 8});
    CHECK(t.row == std::vector<int>{0, -1, 4, 6});
    // changed: from the first piece of the new parent; piece 1 stays in its part
    t = back({kStart, kStart, 1}, {5, 5, 4});
    CHECK(t.parent == std::vector<int>{kStart, 0, kStart, 2});
    CHECK(t.link == std::vector<int>{5, 0, 5, 4});
    auto other = tree;
    other.link[1] = ParticleTree::kDaughter;
    CHECK_THROWS_AS(put_back(p, other, std::vector<float>(p.child.size()), std::vector<float>(p.child.size() * ParticleTree::kNumLinks)), WireCell::ValueError);
}

TEST_CASE("second pass: what does not fit together is refused")
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const auto good = four();
    const auto tree = good.tree();
    auto refused = [&](auto change) {
        auto e = good;
        auto t = tree;
        change(e, t);
        CHECK_THROWS_AS(make_parts(e.pieces, e.rows, t), WireCell::ValueError);
    };
    refused([](Event& e, Tree&) { e.pieces.volume.pop_back(); });
    refused([](Event& e, Tree&) { e.pieces.cells.pop_back(); });
    refused([](Event& e, Tree&) { e.pieces.starts.clear(); });
    refused([](Event& e, Tree&) { e.rows.link_score.pop_back(); });
    refused([](Event& e, Tree&) { e.rows.parent[3] = 9; });
    refused([](Event& e, Tree&) { e.pieces.cell_piece.back() = 2; });    // part of piece 3 without a cell
    refused([&](Event& e, Tree&) { e.pieces.charge[0] = nan; });
    refused([&](Event& e, Tree&) { e.pieces.cells[3][1] = nan; });
    refused([&](Event& e, Tree&) { e.pieces.starts[0][0] = nan; });
    refused([&](Event& e, Tree&) { e.rows.parent_score[0] = nan; });
    refused([](Event&, Tree& t) { t.parent[0] = 1; t.link[0] = 0; });    // a loop
    // a piece without a cell in a part that has cells is accepted, as in Python
    auto e = good;
    for (auto& c : e.pieces.cell_piece) c = c == 1 ? 0 : c;
    CHECK(make_parts(e.pieces, e.rows, tree).first_piece.size() == 3);
}

TEST_CASE("second pass: axes to the last digit of numpy.linalg.eigh")
{
    // made with numpy 2.1.1 (OpenBLAS 0.3.27); a symmetric set of cells can have several ends, and the last digit then decides
    {
        const auto a = axes_of({{{0x1.0000000000000p+2, 0x1.0000000000000p+0, 0x1.0000000000000p+1}, {0x1.0000000000000p+0, 0x1.8000000000000p+1, 0x1.0000000000000p-1}, {0x1.0000000000000p+1, 0x1.0000000000000p-1, 0x1.4000000000000p+2}}});
        CHECK(a.value == std::array<double, 3>{0x1.0c5ad202d2be6p+1, 0x1.893ea26becc21p+1, 0x1.b53345c8a03fbp+2});
        CHECK(a.vector[0] == std::array<double, 3>{-0x1.6ef8f27ab1e93p-1, -0x1.4d95efa3c5290p-2, -0x1.3baeb0c883c3ep-1});
        CHECK(a.vector[1] == std::array<double, 3>{0x1.2655b465f991cp-1, -0x1.8d91a7938cce4p-1, -0x1.0832512fc6568p-2});
        CHECK(a.vector[2] == std::array<double, 3>{0x1.943078b0e5669p-2, 0x1.14285e018ffb7p-1, -0x1.7cd6e56500197p-1});
    }
    {
        const auto a = axes_of({{{0x1.0aaaaaaaaaaabp+5, 0x1.0aaaaaaaaaaabp+5, 0x0.0p+0}, {0x1.0aaaaaaaaaaabp+5, 0x1.0aaaaaaaaaaabp+6, 0x1.4000000000000p+3}, {0x0.0p+0, 0x1.4000000000000p+3, 0x1.c000000000000p+2}}});
        CHECK(a.value == std::array<double, 3>{0x1.9d762d09b905ep+1, 0x1.f367ff0edb7dfp+3, 0x1.60a74eb5d6c81p+6});
        CHECK(a.vector[0] == std::array<double, 3>{0x1.749024ad387b3p-2, 0x1.8cd5bcabeaff4p-1, -0x1.08826ae4b5443p-1});
        CHECK(a.vector[1] == std::array<double, 3>{-0x1.5075b62ad46fep-2, -0x1.a614323d4cd42p-2, -0x1.b3178d8532093p-1});
        CHECK(a.vector[2] == std::array<double, 3>{0x1.be40cfa9ada44p-1, -0x1.ea6c00ad6fe2cp-2, -0x1.acdafe90a910cp-4});
    }
    {
        const auto a = axes_of({{{0x1.0000000000000p+1, 0x1.0624dd2f1a9fcp-10, -0x1.0000000000000p+0}, {0x1.0624dd2f1a9fcp-10, 0x1.0000000000000p+1, 0x1.0000000000000p+0}, {-0x1.0000000000000p+0, 0x1.0000000000000p+0, 0x1.0000000000000p+1}}});
        CHECK(a.value == std::array<double, 3>{0x1.2baaa7018cb94p-1, 0x1.0020c49ba5e36p+1, 0x1.b4f491a3f6ee6p+1});
        CHECK(a.vector[0] == std::array<double, 3>{0x1.000b958efb052p-1, 0x1.6a09e667f3bcbp-1, -0x1.ffe8d3d59a7d8p-2});
        CHECK(a.vector[1] == std::array<double, 3>{-0x1.000b958efb04fp-1, 0x1.6a09e667f3bcep-1, 0x1.ffe8d3d59a7d5p-2});
        CHECK(a.vector[2] == std::array<double, 3>{0x1.69f983bb45ad1p-1, -0x1.60fe2084ec440p-56, 0x1.6a1a4856d1cb6p-1});
    }
    {
        const auto a = axes_of({{{0x1.0000000000000p+0, 0x0.0p+0, 0x0.0p+0}, {0x0.0p+0, 0x1.0000000000000p+0, 0x0.0p+0}, {0x0.0p+0, 0x0.0p+0, 0x1.0000000000000p+0}}});
        CHECK(a.value == std::array<double, 3>{0x1.0000000000000p+0, 0x1.0000000000000p+0, 0x1.0000000000000p+0});
        CHECK(a.vector[0] == std::array<double, 3>{0x1.0000000000000p+0, 0x0.0p+0, 0x0.0p+0});
        CHECK(a.vector[1] == std::array<double, 3>{0x0.0p+0, 0x1.0000000000000p+0, 0x0.0p+0});
        CHECK(a.vector[2] == std::array<double, 3>{0x0.0p+0, 0x0.0p+0, 0x1.0000000000000p+0});
    }
    {
        const auto a = axes_of({{{0x1.4000000000000p+2, 0x1.0000000000000p+1, 0x0.0p+0}, {0x1.0000000000000p+1, 0x1.4000000000000p+2, 0x0.0p+0}, {0x0.0p+0, 0x0.0p+0, 0x1.2000000000000p+3}}});
        CHECK(a.value == std::array<double, 3>{0x1.8000000000000p+1, 0x1.c000000000000p+2, 0x1.2000000000000p+3});
        CHECK(a.vector[0] == std::array<double, 3>{-0x1.6a09e667f3bccp-1, 0x1.6a09e667f3bccp-1, 0x0.0p+0});
        CHECK(a.vector[1] == std::array<double, 3>{0x1.6a09e667f3bccp-1, 0x1.6a09e667f3bccp-1, 0x0.0p+0});
        CHECK(a.vector[2] == std::array<double, 3>{0x0.0p+0, 0x0.0p+0, 0x1.0000000000000p+0});
    }
}
