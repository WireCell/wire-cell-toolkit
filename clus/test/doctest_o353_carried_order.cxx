// pr_ml O353 (datalane sec 6.195): the EXTMERGE "carried" items in graph-index order, not in the order of the segment identities
// (heap addresses) that key CloseMergeDiff::carried.  Without the patch this file does not compile (close_merge_carried_ordered is new).
#include "WireCellUtil/doctest.h"
#include "WireCellClus/ExternalCloseMerge.h"

#include <map>

using namespace WireCell::Clus;

TEST_CASE("o353 carried items in graph-index order, whatever the identities")
{
    // identities 900 < 500 order reversed against their graph indices: 900 -> gi 13, 500 -> gi 17; new segments 77 -> 966, 66 -> 967
    PR::CloseMergeDiff d;
    d.carried[900] = 77;
    d.carried[500] = 66;
    std::map<std::uintptr_t, long> gi{{900, 13}, {500, 17}, {77, 966}, {66, 967}};
    auto v = PR::close_merge_carried_ordered(d, [&](std::uintptr_t k) { return gi.at(k); });
    REQUIRE(v.size() == 2);
    CHECK(v[0].first == 900);   // gi 13 first, though its identity is the larger key
    CHECK(v[1].first == 500);
    // equal old indices: the new segment's index decides
    PR::CloseMergeDiff e;
    e.carried[1] = 30;
    e.carried[2] = 20;
    std::map<std::uintptr_t, long> g2{{1, -1}, {2, -1}, {30, 5}, {20, 4}};
    auto w = PR::close_merge_carried_ordered(e, [&](std::uintptr_t k) { return g2.at(k); });
    CHECK(w[0].first == 2);
    CHECK(w[1].first == 1);
    CHECK(PR::close_merge_carried_ordered(PR::CloseMergeDiff{}, [](std::uintptr_t) { return 0L; }).empty());
}
