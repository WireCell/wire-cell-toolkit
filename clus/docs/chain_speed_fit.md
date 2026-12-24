# Track fit and external graph builder: seven speed changes without a switch

*pr_ml doc 92 O798, 2026-12-24. Record: wcp-porting-validation, pr_ml/docs/117_results/d117_speed_RESULT_r1.md.*

Status: **always on, output equal to bc34d9a4 in every gate.** No parameter, no change of settings, no change in the log.

## Repro

```bash
./build/clus/wcdoctest-clus -tc="dqdx cells*"      # charge integrals and sharing matrix against the old code, bit by bit
./build/clus/wcdoctest-clus -tc="eg tools*"        # the builder's distance with a bound
./build/clus/wcdoctest-clus -tc="doc 92: assign*"  # segments to clusters against measuring every cluster
# gates (wcp-porting-validation, pr_ml/docs/117_results/scripts): d117_speed_cmp_r1.py (the 199 events, whole chain),
# run_d117_speed_off_r1.sh (the 101 standard events)
```

## What was slow, and what changed

| step | file | before | after |
|---|---|---|---|
| charge integrals | GausCells.h, TrackFitting.cxx | the response of a point in a cell is a time factor times a wire factor; both were worked out for every cell | each factor once per time bin and once per wire bin of the point |
| sharing matrix | TrackFitting.cxx, `calculate_compact_matrix_multi` | maps of sets, a lookup by search for every value | sorted arrays, walked in the same order |
| shared cells | TrackFitting.cxx, `update_dQ_dx_data` | every fit looked up every charge cell of the event for a blob of another cluster | the list is kept (`m_shared_cells`) while the clusters, their blobs and the maps are the same |
| count of tied points | TrackFitting.cxx, `multi_trajectory_fit` | the cluster's extent, which only feeds a count, for every segment | once per cluster and fit |
| blobs of a segment | TrackFitting.cxx, `add_segment` | all blobs of all clusters put into a set for every segment | only when a cluster is new |
| segments to clusters | ExternalGraph.cxx, `assign_external_graph` | every segment and clump measured against every cluster | clusters whose box is already farther than the nearest one's distance are left out |
| shower bodies | EgJoin.cxx, EgTools.cxx | a graph of its own for every regrouping; a full search for every distance | the groups are walked on the graph that is there; the search stops at the distance known so far |

## Why the output is the same

- **Integrals, sharing matrix:** the same expressions in the same order of summation. The unit tests keep the old code and compare the bits.
- **Shared cells:** the answer depends only on what is compared before the list is used again: the clusters, a sum over their blobs' addresses, and the sizes of both maps. Every place that fills, clears or copies the maps forgets the list. A copied fitter does not use the list of the original.
- **Count of tied points:** it does not fill `m_cluster_xext_cache`. That cache is keyed by a number that two clusters can share, so filling it earlier could change a later answer.
- **Segments to clusters:** the median of the distances to a box is never above the median distance to the points in it. The margin of 1e-9 covers rounding. Ties still go to the earlier cluster.
- **Shower bodies:** the same groups in the same order; the smaller of the known distance and the new one, to the bit.

## What was left

The solver (`spd_cg_ic_solve`: Eigen's incomplete Cholesky factorization and conjugate gradient) is now the largest part of the charge fit on large far-detector events. No faster way with the same bits is known.
