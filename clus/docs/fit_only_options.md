# Options for fits of an external graph and for simulation with true times

*pr_ml doc 110, 2026-12-20. Numbers: records tkprep_r1/build, check3, check4.*

Status: **off by default; output equal to the toolkit before (8b3a1a83) when off, in every gate.** The production of simulated training events (pr_ml, "S3") runs with most of them on.

## Repro

```bash
for t in "steiner reuse*" "clustering truth t0*" "o299 *" "o309 *" "o310 *" "o346 *" "o349 *" "o350 *" "o352 *" "o353 *" "track fit, steady*"; do ./build/clus/wcdoctest-clus -tc="$t"; done
./build/root/wcdoctest-root -tc="o352 *"
# the gates: wcp-porting-validation, pr_ml/docs/110_results: records tkprep_r1/{build,check2,check3,check4}; launchers in scripts/, as of commit
# 652cb2378 (build), 93c021d35 (check2: the 303 jobs), 380ec81c6 (check3: comparison and fits), 16b3c63cc (check4: run_d110_tkver_r1.sh)
```

## The options

| option (component) | default | what it does |
|---|---|---|
| `carry_steiner` (ClusteringSwitchScope), `reuse_steiner` (CreateSteinerGraph) | false | use the Steiner points stored in the input instead of building them again. Only for inputs whose stored points equal a fresh build (PD-HD, PD-VD, SBND; not the far detectors) |
| ClusteringTruthT0 (new component), `main_flag`, `t0_only` | absent; false | simulation only: a cluster gets the start time of its main true particle |
| `primary_time` (TruthPointLabeler) | false | writes the true particle and its time per point; ClusteringTruthT0 needs it |
| `dqdx_vertex_link_half_cell` (TrackFitting parameter) | 0 | a vertex whose neighbour lies on another detector face gets half a cell of length there, not none |
| `dqdx_face_rule` (TrackFitting parameter) | 0 | the charge fit takes the face from the path fit, not from the position |
| `pr_external_steady` (pr_ml doc 117) | false | true: the TrackFitting parameter `steady` is set to 1 after the parameter file is read. The set `eg_build` switches it on unless it says `steady: false`; every other job leaves it off |
| `pr_external_end_err_len` (pr_ml doc 119) | 0 | > 0 (mm): the TrackFitting parameter `dqdx_end_err_len` is set to it after the parameter file is read: the charge of a track's last stretch of this length is solved with errors that do not grow with the charge. The set `eg_build` gives 20 unless it says `end_charge: ''`; every other job leaves it off |
| `steady` (TrackFitting parameter; pr_ml doc 117) | 0 | > 0: choices that fall exactly between two cases always go the same way, whatever the last digit: of two image or Steiner points equally near (0.01 mm) the one with the lowest x, y, z; wires, ticks and steps within 0.003 of a half are rounded up; a length within 0.01 mm of a limit counts as on it. Fitted length that jumps by more than 1 mm when the graph is moved by 0.0003 mm: 2.06 % to 0.17 % (750 events). **On changes the fits:** 4.9 % of the length once; nine measures against the truth without harm (117_results/d117_steadyfit_RESULT_r1.md) |
| `pr_external_close_merge` (TaggerCheckNeutrino) | false | vertices of the external graph that lie very close are merged, and the cluster is fitted again |
| `pr_external_close_merge_mode`, `_pass_cap` | "sequential", 20 | "passes": all separate pairs at once, one fit per pass |
| `keep_existing_t0` (ClusteringBundleNoLight) | false | a cluster that has a time keeps it |
| `wide_sid` (PRTruthExport and the PD-VD and SBND fit-file writers) | false | segment number = cluster x 100000 + index, not x 1000. Set it in all three together |
| `WCT_VTX_DUMP=<file>` (environment) | unset | debug: every vertex at every stage of the fit |
| `--steiner-raw` (truth/python/steiner_truth.py) | off | reads positions before the time correction |

## How to switch them on

Only the first three have arguments in the job files (`truth_t0`, `truth_t0_restage`, `truth_primary_time`, and for SBND `truth_t0_main_flag`, `trigger_offset_us`; `carry_steiner` and `reuse_steiner` in common/clus.jsonnet). **The others are set in the finished job file**, in the `data` of the component:

```json
{"type": "TaggerCheckNeutrino", "data": {"pr_fit_only": "external", "pr_external_graph": "/graphs/ev.json",
  "pr_external_close_merge": true, "pr_external_close_merge_mode": "passes"}}
{"type": "ClusteringBundleNoLight", "data": {"keep_existing_t0": true}}
```

and the fit parameter in the track-fitting file: `{"dqdx_vertex_link_half_cell": 1}`. Check the finished job for the key before running: an option at a wrong place has no effect and gives no error.

## What was seen with the options ON

Three checks of November ended with the verdict FAIL. Xin decided each time that the option stays.

| option | check | what failed | Xin's ruling |
|---|---|---|---|
| close merge, one after the other | 109 events (pr_ml datalane 6.179) | 257 new charge points without a value on 46 events, at segment ends and vertices without charge; wrong segment numbers on one event with more than 1,000 segments in a cluster | November 30 (O351): "Keep, re-gate with O309 on (Recommended)"; (O352): "Widen the encoding in pin17" |
| close merge in passes, with `dqdx_vertex_link_half_cell`, `wide_sid` | 109 events (6.197) | 46 to 48 such points on 11 events. All segment numbers right | production runs with it (O359, November 30: "pin18 for production (Recommended)") |
| true times, second stamp (`t0_only`) | 44 events of PD-HD and PD-VD (6.155) | on 6 events, 8 clusters get a wrong time again in the pattern-recognition job | November 30 (O332): "Close now, accept the 8 (Recommended)" |

The merge also moves charge: the merged clusters hold 0.6 to 1.8 % less per detector.

## To know

- **A comment in PrSegmentId.h is wrong by one:** with the wide factor, cluster numbers up to **21473** fit, not 21474. The source is left as production's; correct it after the commit.
- **Root includes one more header of Clus** (PrSegmentId.h). It depended on Clus before (TrackFitting.h).
- o353 is part of this group: with the merge on, its log lines come in a fixed order. No switch, log only.

## How to compare two versions of the toolkit

- **uBooNE, table T_rec_charge:** the order of its rows changes from run to run of one and the same program. The writer (root/src/UbooneMagnifyTrackingVisitor.cxx) walks through clusters and vertices in the order of memory addresses. Compare the rows without their order; the values are equal. The archive and tagger check (ab_check.sh) does not see it.
- **uBooNE, event 5384-136-6805** has more than one result with one and the same program (pr_ml doc 79).
- **SBND fit files** carry the version text of the toolkit (tree Trun, branch wct_version) when the job hands over a provenance map. Files of two builds are never equal in that branch.
- **Fit files of ProtoDUNE-HD, ProtoDUNE-VD, FD-HD and FD-VD** (the two Pdvd writers) carry the same branch always, without a switch (pr_ml doc 92, O796). Files written before that have no such branch.
- **PD-HD:** 16 of the 114 archives of the standard ProtoDUNE events are always empty, the anode sides that face the wall.

## Verification, options off

| gate | result |
|---|---|
| unit tests with groups 1 and 2 | clus 597 of 597, truth 38, root 12, test-steiner-raw.bats 1; none failed (before: 556, 37, 11) |
| 23 compiled jobs (SBND, PD-HD, PD-VD, FD-HD, FD-VD, uBooNE) | byte-equal; with the switches of the true times on, ClusteringTruthT0 appears twice in each of three jobs |
| off = today, with all three groups: uBooNE 35, SBND 60, ProtoDUNE 6 | no item differs: uBooNE 43,282 in 34 events, SBND 11,073, ProtoDUNE 114 archives (98 with content). uBooNE event 6805 (1,273 items) equals one of three runs of the toolkit before. See "How to compare" in fit_only_options.md |
| five production fits with every option taken out | 5 of 5 equal, archive and every branch: 10,094 fitted points; no option writes a log line |

**Options on:** fits of five of the 200 confirmation events (pr_ml doc 110), one per detector, against the fits made with production's library: PD-HD, PD-VD, FD-HD and FD-VD equal in the archive and every branch; SBND equal in the archive and in 1,415 of 1,416 branches, the one being the toolkit's version text. These jobs use the close merge in passes, the half cell, kept times, wide ids and the fixed log order.

**Not run switched on in this check:** stored Steiner points (o180), true cluster times (o282: only settings, unit tests and the shell test), the vertex dump (o310) and `dqdx_face_rule`. They ran switched on in November (pr_ml docs 87, 88 and 92). **Xin decided on November 30 to keep `dqdx_face_rule` off** (O354: "Keep O299 off (Recommended)"); `dqdx_vertex_link_half_cell` is the part of it that production uses.
