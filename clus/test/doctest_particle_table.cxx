// ParticleTable (pr_ml doc 123, O1133): the particle tree in the clusters' data, there and back, and what is refused.
#include "WireCellClus/Facade.h"
#include "WireCellClus/ParticleTable.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/PointTree.h"
#include "WireCellUtil/doctest.h"

using namespace WireCell;
using namespace WireCell::Clus;
using ParticleTable::Row;

namespace {
    /// 0 starts at the neutrino, 1 goes on from it, 2 is its shower; 3 belongs to another interaction
    std::vector<Row> rows()
    {
        std::vector<Row> r(4);
        for (int i = 0; i < 4; ++i) {
            r[i].piece = r[i].old = i;
            r[i].group = i == 3;
            r[i].q = 100.5 * i;
        }
        r[0].parent = r[0].parent1 = -1;
        r[0].link = r[0].link1 = 5;
        r[1].parent = r[1].parent1 = 0;
        r[1].link = r[1].link1 = 0;
        r[1].line = 7;
        r[1].arc1 = 12.25;
        r[2].parent = 1;
        r[2].link = 2;
        r[2].parent1 = 0;
        r[2].link1 = 1;
        r[3].chain = 0;
        return r;
    }
}  // namespace

TEST_CASE("particle table: there and back")
{
    PointCloud::Tree::Points::node_t root;
    auto& g = root.value.facade<Facade::Ensemble>()->make_grouping("live");
    CHECK(ParticleTable::load(g).empty());
    ParticleTable::store(g, rows());
    REQUIRE(g.has_pc("pf_pieces"));
    const auto back = ParticleTable::load(g);
    REQUIRE(back.size() == 4);
    CHECK(back[1].line == 7);
    CHECK(back[1].arc1 == 12.25);
    CHECK(back[2].parent == 1);
    CHECK(back[2].parent1 == 0);
    CHECK(back[2].link1 == 1);
    CHECK(back[3].group == 1);
    CHECK(back[3].chain == 0);
    CHECK(back[3].parent == -2);
    CHECK(back[3].q == 301.5);
    ParticleTable::store(g, {});    // replaced, also by nothing
    CHECK(ParticleTable::load(g).empty());
}

TEST_CASE("particle table: what is no tree is refused, and nothing is stored")
{
    PointCloud::Tree::Points::node_t root;
    auto& g = root.value.facade<Facade::Ensemble>()->make_grouping("live");
    auto refused = [&](auto change) {
        auto r = rows();
        change(r);
        CHECK_THROWS_AS(ParticleTable::store(g, r), ValueError);
    };
    refused([](auto& r) { r[1].piece = 2; });
    refused([](auto& r) { r[1].parent = 4; });
    refused([](auto& r) { r[1].parent = -3; });
    refused([](auto& r) { r[1].parent = 1; });
    refused([](auto& r) { r[1].parent = 2; });     // a loop
    refused([](auto& r) { r[1].parent1 = 2; r[2].parent1 = 1; });    // one in the first tree
    refused([](auto& r) { r[1].link = 9; });
    refused([](auto& r) { r[3].parent = 0; });     // another interaction
    CHECK(!g.has_pc("pf_pieces"));
}
