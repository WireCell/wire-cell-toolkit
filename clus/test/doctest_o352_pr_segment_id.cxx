// pr_ml doc 92 O352 (datalane sec 6.187, rev b): the shared segment-id encoding (WireCellClus/PrSegmentId.h) and
// PRTruthExport's wide_sid knob (pr_segments seg_id, joined by the labels to T_rec_charge's sub_cluster_id).
//
// Fails without the patch: WireCellClus/PrSegmentId.h is new (this file does not compile there), and PRTruthExport's
// default configuration has no wide_sid key.
#include "WireCellUtil/doctest.h"

#include "WireCellClus/PrSegmentId.h"
#include "WireCellIface/IConfigurable.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/PluginManager.h"

using namespace WireCell;

TEST_CASE("o352 pr_segment_id: legacy factor 1000 unchanged, wide factor 100000, overflow test")
{
    CHECK(Clus::pr_segment_id(19, 30, false) == 19030);
    CHECK(Clus::pr_segment_id(19, 30, true) == 1900030);
    // the production overflow of sec 6.184: index 1030 in cluster 19 reads as cluster 20 in the legacy encoding
    CHECK(Clus::pr_segment_id(19, 1030, false) / 1000 == 20);
    CHECK(Clus::pr_segment_id(19, 1030, true) / 100000 == 19);
    CHECK(Clus::pr_segment_id(19, 1030, true) % 100000 == 1030);
    CHECK(Clus::pr_segment_id_overflows(19, 1030, false));
    CHECK_FALSE(Clus::pr_segment_id_overflows(19, 1030, true));
    // int32 headroom: 21473 * 100000 + 99999 = 2147399999 fits; 21474 * 100000 + 99999 = 2147499999 does not (rev c: rev b's
    // test claimed cluster ids up to 21474 for every index, which is wrong; PrSegmentId.h's comment says 21474 likewise and is
    // corrected in the doc, not in the header, so that no library changes)
    CHECK_FALSE(Clus::pr_segment_id_overflows(21473, 99999, true));
    CHECK(Clus::pr_segment_id_overflows(21474, 99999, true));
    CHECK_FALSE(Clus::pr_segment_id_overflows(21474, 83647, true));   // 2147483647 = INT_MAX exactly
    CHECK(Clus::pr_segment_id_overflows(21474, 83648, true));
    CHECK(Clus::pr_segment_id_overflows(21475, 0, true));
    CHECK(Clus::pr_segment_id_overflows(1, 100000, true));
}

TEST_CASE("o352 wide_sid: PRTruthExport defaults false, round trip")
{
    PluginManager::instance().add("WireCellClus");
    auto icfg = Factory::lookup<IConfigurable>("PRTruthExport", "o352_probe");
    REQUIRE(icfg);
    auto cfg = icfg->default_configuration();
    REQUIRE_MESSAGE(cfg.isMember("wide_sid"), "missing knob: wide_sid");
    CHECK(cfg["wide_sid"].asBool() == false);
    cfg["wide_sid"] = true;
    icfg->configure(cfg);
    CHECK(icfg->default_configuration()["wide_sid"].asBool() == true);
}
