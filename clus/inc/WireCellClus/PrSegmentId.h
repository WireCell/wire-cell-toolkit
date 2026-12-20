// pr_ml doc 92 O352 (Xin, 2026-11-30: "widen the sid encoding"; rev b: in clus, so PRTruthExport shares it): the
// segment id the PR tracking writers store in T_rec_charge's sub_cluster_id / real_cluster_id, cluster_id * factor +
// graph_index, and PRTruthExport's pr_segments seg_id (cluster_id * factor + segment id, graph index when unset).  The legacy factor 1000
// overflows into the next cluster's range once a cluster's graph index reaches 1000 (pr_ml datalane sec 6.184: fdhd
// numu_b32037_e23, index 1030 in production, 17 rows read into a wrong cluster).  The wide factor 100000 leaves
// graph indices up to 99999 and cluster ids up to 21473 within a signed 32-bit int (the largest cluster id over
// c1's 109 events is 59).  Each user takes it behind its own knob "wide_sid" (default false => factor 1000 =>
// byte-identical); a chain sets them together (the label join needs one factor).
#ifndef WIRECELLCLUS_PRSEGMENTID_H
#define WIRECELLCLUS_PRSEGMENTID_H

namespace WireCell::Clus {

    constexpr int kPrSidFactorLegacy = 1000;
    constexpr int kPrSidFactorWide = 100000;

    /// cluster_id * (wide ? 100000 : 1000) + local id (graph index)
    inline int pr_segment_id(int cluster_id, int local_id, bool wide)
    {
        return cluster_id * (wide ? kPrSidFactorWide : kPrSidFactorLegacy) + local_id;
    }

    /// true when the id cannot be decoded back (graph index >= factor, or the product leaves int range)
    inline bool pr_segment_id_overflows(int cluster_id, int graph_index, bool wide)
    {
        const long long f = wide ? kPrSidFactorWide : kPrSidFactorLegacy;
        const long long v = (long long) cluster_id * f + graph_index;
        return graph_index < 0 || graph_index >= f || v > 2147483647LL || v < -2147483648LL;
    }

}

#endif
