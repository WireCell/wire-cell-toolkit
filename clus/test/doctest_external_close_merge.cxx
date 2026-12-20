// pr_ml doc 92 O346: the external path's Type II merge knob and its id bookkeeping (WireCellClus/ExternalCloseMerge.h).
// Pins (1) the knob's legacy default (TaggerCheckNeutrino pr_external_close_merge = false), and (2) the successor rule that keeps
// every graph-file segment id on the segment that carries it after a merge: the merged segment is dropped, a segment x-v2 goes to
// the new x-v1, an old x-v1 that the new one aliases (one edge per vertex pair) goes to it too, chained merges compose, and anything
// else removed is reported lost.  Without the patch this file does not compile (no header) and test (1) has no key.

#include "WireCellUtil/doctest.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/PluginManager.h"
#include "WireCellIface/IConfigurable.h"

#include "WireCellClus/ExternalCloseMerge.h"

#include <algorithm>

using namespace WireCell;
using namespace WireCell::Clus;
using PR::CloseMergeSnap;

namespace {
    // vertices are small integers, segments 100+; identities only
    CloseMergeSnap sg(std::uintptr_t s, std::uintptr_t a, std::uintptr_t b) { return CloseMergeSnap{s, a, b}; }
    bool has(const std::vector<std::uintptr_t>& v, std::uintptr_t x) { return std::find(v.begin(), v.end(), x) != v.end(); }
}

TEST_CASE("o346 pr_external_close_merge defaults off")
{
    PluginManager::instance().add("WireCellClus");
    auto icfg = Factory::lookup<IConfigurable>("TaggerCheckNeutrino", "o346_probe");
    REQUIRE(icfg);
    auto cfg = icfg->default_configuration();
    REQUIRE(cfg.isMember("pr_external_close_merge"));
    CHECK(cfg["pr_external_close_merge"].asBool() == false);
}

TEST_CASE("o346 merge bookkeeping: a triangle becomes one segment carrying both other ids (alias)")
{
    // triangle v1=1, v2=2, x=3: a{1,2} merged, b{3,2} re-routed to new n{3,1}, which takes c{3,1}'s edge; d{3,9} untouched
    std::vector<CloseMergeSnap> before{sg(100, 1, 2), sg(101, 3, 2), sg(102, 3, 1), sg(103, 3, 9)};
    std::vector<CloseMergeSnap> after{sg(110, 3, 1), sg(103, 3, 9)};
    auto d = PR::close_merge_diff(before, after, 1, 2);
    CHECK(d.dropped == std::vector<std::uintptr_t>{100});
    CHECK(d.carried.size() == 2);
    CHECK(d.carried.at(101) == 110);
    CHECK(d.carried.at(102) == 110);
    CHECK(d.lost.empty());
    CHECK(d.added == std::vector<std::uintptr_t>{110});
    CHECK(d.v2_gone);
    PR::CloseMergeIds st;
    st.ids[100] = {7};
    st.ids[101] = {8};
    st.ids[102] = {9};
    st.ids[103] = {4};
    PR::close_merge_carry(st, d);
    CHECK(st.ids.at(110) == std::vector<int>{8, 9});
    CHECK(st.ids.at(103) == std::vector<int>{4});
    CHECK(st.gone.at(7) == "merged");
    CHECK(st.ids.count(100) == 0);
}

TEST_CASE("o346 merge bookkeeping: a degree-1 end is dropped with nothing added")
{
    std::vector<CloseMergeSnap> before{sg(100, 1, 2), sg(101, 1, 5)};
    std::vector<CloseMergeSnap> after{sg(101, 1, 5)};
    auto d = PR::close_merge_diff(before, after, 1, 2);
    CHECK(d.dropped == std::vector<std::uintptr_t>{100});
    CHECK(d.carried.empty());
    CHECK(d.added.empty());
    CHECK(d.v2_gone);
}

TEST_CASE("o346 merge bookkeeping: every segment at v2 is re-routed to v1, one to one")
{
    std::vector<CloseMergeSnap> before{sg(100, 1, 2), sg(101, 2, 3), sg(102, 4, 2), sg(103, 1, 6)};
    std::vector<CloseMergeSnap> after{sg(103, 1, 6), sg(110, 3, 1), sg(111, 4, 1)};
    auto d = PR::close_merge_diff(before, after, 1, 2);
    CHECK(d.carried.at(101) == 110);
    CHECK(d.carried.at(102) == 111);
    CHECK(has(d.dropped, 100));
    CHECK(d.lost.empty());
}

TEST_CASE("o346 merge bookkeeping: chained merges compose; an unmatched removal is lost")
{
    PR::CloseMergeIds st;
    st.ids[100] = {1};
    st.ids[101] = {2};
    st.ids[102] = {3};
    // merge 1: v2=2 into v1=1; b{2,3} -> n{1,3}
    auto d1 = PR::close_merge_diff({sg(100, 1, 2), sg(101, 2, 3), sg(102, 3, 4)}, {sg(110, 1, 3), sg(102, 3, 4)}, 1, 2);
    PR::close_merge_carry(st, d1);
    CHECK(st.ids.at(110) == std::vector<int>{2});
    // merge 2: the new n{1,3} is itself the merged segment (v2=3 into v1=1); c{3,4} -> m{1,4}
    auto d2 = PR::close_merge_diff({sg(110, 1, 3), sg(102, 3, 4)}, {sg(120, 1, 4)}, 1, 3);
    PR::close_merge_carry(st, d2);
    CHECK(st.gone.at(1) == "merged");
    CHECK(st.gone.at(2) == "merged");
    CHECK(st.ids.at(120) == std::vector<int>{3});
    // a removed segment with no candidate successor (its re-route failed) is lost, not silently dropped
    auto d3 = PR::close_merge_diff({sg(130, 1, 2), sg(131, 2, 5)}, {}, 1, 2);
    CHECK(has(d3.lost, 131));
    CHECK(has(d3.dropped, 130));
}
