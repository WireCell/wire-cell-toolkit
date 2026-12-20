// pr_ml doc 92 O346 (Xin, 2026-11-30: "Type II merge knob now"): the traditional close-vertex merge (Type II,
// PatternAlgorithms::examine_vertices_2, called UNCHANGED) for TaggerCheckNeutrino's pr_fit_only = "external"
// path, behind the knob pr_external_close_merge (default false), and the bookkeeping that keeps every
// external (graph-file) segment id linked to the segment that carries it after a merge.
//
// Why the bookkeeping is needed: a Type II merge removes the segment v1-v2 and the vertex v2, and replaces
// every other segment x-v2 by a NEW segment x-v1 routed on the cluster's Steiner graph.  The PR graph holds
// at most one edge per vertex pair, so when x-v1 already exists (a triangle) the new segment takes that
// edge (PR::add_segment's alias branch) and the old x-v1 segment leaves the graph.  Both old segments'
// external ids then belong to the one new segment.
#ifndef WIRECELLCLUS_EXTERNALCLOSEMERGE_H
#define WIRECELLCLUS_EXTERNALCLOSEMERGE_H

// NeutrinoPatternBase.h has no include guard and TaggerCheckNeutrino.cxx includes it first, so it is NOT included here:
// PatternAlgorithms is forward-declared, and ExternalCloseMerge.cxx includes NeutrinoPatternBase.h itself.
#include "WireCellClus/PRGraph.h"
#include "WireCellClus/Facade_Cluster.h"
#include "WireCellClus/TrackFitting.h"
#include "WireCellIface/IDetectorVolumes.h"

#include <cstdint>
#include <functional>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace WireCell::Clus::PR {

    class PatternAlgorithms;

    /// One segment as the bookkeeping sees it: object identities only (no graph needed).
    struct CloseMergeSnap {
        std::uintptr_t seg{0}, va{0}, vb{0};
    };

    /// What one Type II merge did, from the segments before and after it and the merge's (kept, merged-away) vertices.
    struct CloseMergeDiff {
        std::vector<std::uintptr_t> dropped;                 // removed segments joining v1 and v2 (the merged one): no successor
        std::map<std::uintptr_t, std::uintptr_t> carried;    // removed segment -> the new segment that replaces it
        std::vector<std::uintptr_t> lost;                    // removed segments neither dropped nor carried
        std::vector<std::uintptr_t> added;                   // segments present only after
        bool v2_gone{false};                                 // v2 is no segment's end afterwards
    };

    /// The successor rule: a removed segment {v1, v2} is dropped; a removed segment {x, v2} or {x, v1} (x != v1, v2) is
    /// carried to the added segment {x, v1} when exactly one exists; anything else removed is lost.  Pure function.
    CloseMergeDiff close_merge_diff(const std::vector<CloseMergeSnap>& before, const std::vector<CloseMergeSnap>& after,
                                    std::uintptr_t v1, std::uintptr_t v2);

    /// External ids per segment, carried through merges.  ids[seg] may hold several ids after an alias; gone[id] is
    /// "merged" (its segment was the merged one) or "lost".
    struct CloseMergeIds {
        std::map<std::uintptr_t, std::vector<int>> ids;
        std::map<int, std::string> gone;
    };
    void close_merge_carry(CloseMergeIds& state, const CloseMergeDiff& d);

    /// pr_ml O353 (log order; datalane sec 6.195): d.carried in the order of the removed segment's graph index, ties broken by
    /// the new segment's, so the EXTMERGE text no longer follows heap addresses (d.carried is keyed by segment identity;
    /// toolkit CLAUDE.md: never iterate pointer-keyed containers).  Log order only: close_merge_carry's result does not depend
    /// on it (it re-sorts the ids).
    std::vector<std::pair<std::uintptr_t, std::uintptr_t>> close_merge_carried_ordered(const CloseMergeDiff& d,
                                                                                       const std::function<long(std::uintptr_t)>& gi_of);

    /// The segment examine_vertices_2 will merge next on this cluster, by its own selection rule (NeutrinoStructureExaminer.cxx
    /// examine_vertices_2, the loop before "Merge vertices if found", duplicated here: first segment in ordered_edges order of
    /// the cluster, protected-break ends skipped, fit point if valid else wcpt, distance < 0.45 cm, or < 1.5 cm with both
    /// vertices of graph degree 2).  Returns {segment, v1 (kept), v2 (merged away)} or nulls.
    struct CloseMergePick {
        SegmentPtr seg;
        VertexPtr v1, v2;
        double dist{-1};
        Facade::geo_point_t p1, p2;   // the positions the rule compared (fit point if valid, else wcpt)
    };
    CloseMergePick close_merge_pick(Graph& graph, const Facade::Cluster& cluster);

    struct CloseMergeStats {
        int merges{0}, dropped{0}, carried{0}, lost{0}, added{0}, unresolved{0};
        std::vector<std::string> lines;   // one EXTMERGE line per merge (the caller logs them): cluster, v1 / v2 graph indices and the
                                          // positions the merge compared (mm), the merged segment's graph index and file ids, each
                                          // re-routed (carried) segment's file ids with its old and new graph index, lost, added
    };

    /// O346: examine_vertices_2 on ONE cluster, repeated until it merges nothing or the cluster holds <= 2 vertices (as
    /// examine_vertices conditions its Type II call), main vertex null.  examine_vertices_2 refits the cluster after every
    /// merge (its own do_multi_tracking with the pattern algorithms' fit_exclusion), so nothing more is fitted here.
    /// `used` (file id, segment), as build_external_graph returns it, is rewritten in place: each id now names the segment
    /// that carries it (several ids may share one); ids whose segment was merged away or lost are removed from `used` and
    /// added to `gone` (id -> "merged" | "lost").
    CloseMergeStats external_close_merge(PatternAlgorithms& pa, Graph& graph, Facade::Cluster& cluster, TrackFitting& tf,
                                         IDetectorVolumes::pointer dv, std::vector<std::pair<int, SegmentPtr>>& used,
                                         std::map<int, std::string>& gone);

    // ---- pr_ml doc 92 O349 (B) (Xin, 2026-11-30: "Assembly fix + merge in passes"): the pass mode, TaggerCheckNeutrino
    // pr_external_close_merge_mode = "passes" (default "sequential" = external_close_merge above, unchanged).  Per pass: every
    // pair examine_vertices_2's rule would merge on the CURRENT fit, a non-overlapping subset in ordered_edges order (no vertex
    // in two merges of one pass), each merged with examine_vertices_2's own graph surgery but no refit, then ONE refit of the
    // cluster (examine_vertices_2's own call).  Repeat until a pass finds no pair, the cluster holds <= 2 vertices, or
    // pass_cap passes have run.  Not byte-equal to the sequential mode by design (later merges of a pass are decided on the
    // pass's starting fit).

    /// The picks merged in one pass: in order, a pick is taken when neither of its vertices (va = v1, vb = v2) is a vertex of a
    /// pick already taken.  Pure function on identities; returns indices into `picks`.
    std::vector<size_t> close_merge_select(const std::vector<CloseMergeSnap>& picks);

    /// Every segment examine_vertices_2's rule would merge on this cluster now (close_merge_pick's loop without its early
    /// return), in ordered_edges order.
    std::vector<CloseMergePick> close_merge_candidates(Graph& graph, const Facade::Cluster& cluster);

    /// One Type II merge's graph surgery, duplicated from examine_vertices_2's merge block (NeutrinoStructureExaminer.cxx,
    /// pin16 :1867-1925) WITHOUT its closing do_multi_tracking: sg removed, every other segment at v2 re-routed to v1
    /// (do_rough_path + create_segment_for_cluster, add_segment, old one removed), v2 removed, the cluster's isolated vertices
    /// removed.
    void close_merge_surgery(PatternAlgorithms& pa, Graph& graph, Facade::Cluster& cluster, IDetectorVolumes::pointer dv,
                             SegmentPtr sg, VertexPtr v1, VertexPtr v2);

    struct CloseMergePassStats {
        CloseMergeStats s;    // merges, counts, and in s.lines the EXTMERGE lines (sequential format) and one EXTPASS line
                              // per pass, in the order they happened
        int passes{0};        // passes that merged at least one pair (= refits)
        bool cap_reached{false};
    };

    /// O349 (B): the pass mode of external_close_merge; `used` / `gone` as there.
    CloseMergePassStats external_close_merge_passes(PatternAlgorithms& pa, Graph& graph, Facade::Cluster& cluster, TrackFitting& tf,
                                                    IDetectorVolumes::pointer dv, std::vector<std::pair<int, SegmentPtr>>& used,
                                                    std::map<int, std::string>& gone, int pass_cap);

}  // namespace WireCell::Clus::PR

#endif
