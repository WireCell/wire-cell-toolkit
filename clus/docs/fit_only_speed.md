# Fit-only jobs: three speed changes without a switch

*pr_ml doc 110, 2026-12-20. Numbers: records tkprep_r1/build, check3, check4.*

Status: **always on, output equal to the toolkit before (8b3a1a83) in every gate.** No parameter, no change of settings. One log line changes, see below.

## Repro

```bash
./build/clus/wcdoctest-clus -tc="o349 *"
# the gates: wcp-porting-validation, pr_ml/docs/110_results: records tkprep_r1/{build,check2,check3,check4}; launchers in scripts/, as of commit
# 652cb2378 (build), 93c021d35 (check2: the 303 jobs), 380ec81c6 (check3: comparison and fits), 16b3c63cc (check4: run_d110_tkver_r1.sh)
```

## What was slow, and what changed

| change | file | before | after |
|---|---|---|---|
| **o175** | TaggerCheckNeutrino.cxx | with the dual chain on, a first pass without exclusion runs to suggest a vertex. A fit-only job (`pr_fit_only` not empty) leaves the stage before anything reads the suggestion | the pass is not run in a fit-only job |
| **o176** | improvecluster_2.cxx | the gap-filling step asks the network about all cells, also where there is no candidate to judge | without a candidate the network is not asked |
| **o349** | TrackFitting.cxx, SparseInsertReplay.h | the charge matrices are filled entry by entry; every time a column is full, all later columns are moved | the entries are collected, the space is reserved, then they are inserted in the same order |

## Why the output is the same

- **o175:** the suggestion's only readers are the learned-vertex choice and its output tree. Both come after the point where a fit-only job leaves. Jobs with the full chain are not touched.
- **o176:** without a candidate, every cell the network can keep is a base cell or a piece of one. Base cells are kept whatever it says, and pieces are skipped (`skip_base_subcells`, default on). The network is still asked when that option is off or a debug dump is requested.
- **o349:** Eigen keeps each column sorted, and equal entries in the order of insertion. Same entries, same order, same matrix. Nothing reads the matrices before they are filled.

## Visible change

Where o176 skips the network, the log line reads

`retile_gapfill ident=… apa=…: base N + candidates 0 -> candidates kept 0 (model not run: no candidates) sampled …`

instead of `… (model kept …, threshold …, …) …`. A script that reads the old form does not see these clusters.

## Verification

| gate | result |
|---|---|
| unit tests with this change alone | clus 560 of 560 (556 before), truth 37, root 11; none failed |
| five production fits, one per detector, every option taken out, this change alone against the toolkit before | 5 of 5 equal, archive and every branch: 10,094 fitted points. o176 acts in all five (5 to 36 times), o175 in the SBND one; the toolkit before writes neither line |
| off = today, with all three groups: uBooNE 35, SBND 60, ProtoDUNE 6 | no item differs: uBooNE 43,282 in 34 events, SBND 11,073, ProtoDUNE 114 archives (98 with content). uBooNE event 6805 (1,273 items) equals one of three runs of the toolkit before. See "How to compare" in fit_only_options.md |
| the same 101 events with this change alone | **not run**; they do not reach o175 or o176, only o349 |
| before: 100 production jobs at SDCC (o175, o176), November 28 | all outputs equal |
| before: 109 events at SDCC (o349), November 30 | 109 of 109 equal |

o349 writes no log line: that it runs follows from the code (every multi-track charge fit), not from a control in the check.

## Time and memory

| | before | with the change |
|---|---|---|
| five production fits, processor time | 47 s and 46 s (two runs) | 35 s: **about 25 % less** |
| the same, wall time, 8 jobs side by side | 60 s and 58 s | 50 s |
| of these: SBND / FD-VD / FD-HD / PD-HD / PD-VD, processor time | 13 / 16 / 10 / 5 / 3 s | 8 / 12 / 8 / 4 / 3 s |
| largest memory, SBND | 1.37 GB | 1.30 GB |
| the 101 standard events, wall time, all three groups | uBooNE 499 s, SBND 273 s, ProtoDUNE 375 s | 502 s, 274 s, 374 s: **no change** |

Profiles from November, not repeated: the moving of columns took 48 % of the time of one slow far-detector fit (fdhd numu_b32037_e23, 2,703 s under the profiler). The skipped pass took an estimated 58.5 % of SBND's fit-only time (the gap between two log lines, not a direct measurement).
