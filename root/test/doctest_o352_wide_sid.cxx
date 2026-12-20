// pr_ml doc 92 O352 (datalane secs 6.186 / 6.187, rev b): the PR tracking writers' wide_sid knob.  T_rec_charge's
// sub_cluster_id / real_cluster_id = cluster_id * 1000 + graph index (legacy, default) or * 100000 (wide_sid true);
// the encoding itself (WireCellClus/PrSegmentId.h) is tested in clus/test/doctest_o352_pr_segment_id.cxx.  The writers'
// full path needs an event; its record is the registered null (knob absent) and the pin17 gates.
//
// Fails without the patch: the writers' default configurations have no wide_sid key.
#include "WireCellUtil/doctest.h"

#include "WireCellIface/IConfigurable.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/PluginManager.h"

using namespace WireCell;

TEST_CASE("o352 wide_sid: both PR tracking writers default false, round trip")
{
    PluginManager::instance().add("WireCellRoot");
    for (const char* type : {"PdvdPrMagnifyTrackingVisitor", "SbndPrMagnifyTrackingVisitor"}) {
        CAPTURE(type);
        auto icfg = Factory::lookup<IConfigurable>(type, "o352_probe");
        REQUIRE(icfg);
        auto cfg = icfg->default_configuration();
        REQUIRE_MESSAGE(cfg.isMember("wide_sid"), "missing knob: wide_sid");
        CHECK(cfg["wide_sid"].asBool() == false);
    }
}
