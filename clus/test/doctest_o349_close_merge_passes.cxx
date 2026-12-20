// pr_ml doc 92 O349 (B) (datalane sec 6.188): the close merge's pass mode (WireCellClus/ExternalCloseMerge.h).
// Pins (1) TaggerCheckNeutrino's legacy defaults (pr_external_close_merge_mode "sequential", pass cap 20), and (2) the
// per-pass selection: in ordered_edges order a pick is taken when neither of its vertices is in a pick already taken, so
// no vertex takes part in two merges of one pass.  The full path (surgery, one refit per pass) needs an event; its
// record is the registered pin17 gates.  Without the patch this file does not compile (close_merge_select is new) and
// test (1) has no keys.

#include "WireCellUtil/doctest.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/PluginManager.h"
#include "WireCellIface/IConfigurable.h"

#include "WireCellClus/ExternalCloseMerge.h"

using namespace WireCell;
using namespace WireCell::Clus;
using PR::CloseMergeSnap;

namespace {
    // segments 100+, vertices small integers (va = v1 kept, vb = v2 merged away); identities only
    CloseMergeSnap pk(std::uintptr_t s, std::uintptr_t a, std::uintptr_t b) { return CloseMergeSnap{s, a, b}; }
}

TEST_CASE("o349 pr_external_close_merge_mode defaults sequential, pass cap 20")
{
    PluginManager::instance().add("WireCellClus");
    auto icfg = Factory::lookup<IConfigurable>("TaggerCheckNeutrino", "o349_probe");
    REQUIRE(icfg);
    auto cfg = icfg->default_configuration();
    REQUIRE(cfg.isMember("pr_external_close_merge_mode"));
    CHECK(cfg["pr_external_close_merge_mode"].asString() == "sequential");
    REQUIRE(cfg.isMember("pr_external_close_merge_pass_cap"));
    CHECK(cfg["pr_external_close_merge_pass_cap"].asInt() == 20);
    CHECK(cfg["pr_external_close_merge"].asBool() == false);   // O346's knob untouched
}

TEST_CASE("o349 pass selection: no vertex in two merges of one pass, edge order decides")
{
    // a chain 1-2-3 plus 4-5-6 and 3-7: picks in edge order
    std::vector<CloseMergeSnap> picks{pk(100, 1, 2), pk(101, 2, 3), pk(102, 4, 5), pk(103, 5, 6), pk(104, 3, 7)};
    CHECK(PR::close_merge_select(picks) == std::vector<size_t>{0, 2, 4});
    // the same picks in another edge order choose another set
    std::vector<CloseMergeSnap> rev(picks.rbegin(), picks.rend());   // 104, 103, 102, 101, 100
    CHECK(PR::close_merge_select(rev) == std::vector<size_t>{0, 1, 4});   // 3-7, 5-6, 1-2
    // a triangle 1-2, 2-3, 3-1: one merge per pass
    CHECK(PR::close_merge_select({pk(100, 1, 2), pk(101, 2, 3), pk(102, 3, 1)}) == std::vector<size_t>{0});
    CHECK(PR::close_merge_select({}).empty());
}
