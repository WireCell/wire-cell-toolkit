# The vertex fit for external graphs

*pr_ml doc 110, 2026-12-20; code notes: d110_vertex_code_r1.md. Numbers: records tkprep_r1/build, check3, check4.*

Status: **off by default; output equal to the toolkit before (8b3a1a83) when off, in every gate.** Acts only with `pr_fit_only = "external"`.

## Repro

```bash
./build/clus/wcdoctest-clus -tc="doc 110: *"      # 6 cases
# the gates: wcp-porting-validation, pr_ml/docs/110_results: records tkprep_r1/{build,check2,check3,check4}; launchers in scripts/, as of commit
# 652cb2378 (build), 93c021d35 (check2: the 303 jobs), 380ec81c6 (check3: comparison and fits), 16b3c63cc (check4: run_d110_tkver_r1.sh)
```

## What it is for

The track fit treats every path point alone, also a vertex. Where two or more tracks meet, production's chain fits the vertex from the tracks (MyFCN). In a fit of an external graph this step was missing. The option adds it: MyFCN places the marked vertex, it is held there, and the cluster is fitted once more. MyFCN, `fit_vertex`, TrackFitting and the merge of close vertices are called, not changed.

## The graph file

| key of a vertex | meaning | the job stops if |
|---|---|---|
| `"fit": [segment ids]` | the tracks through which the vertex is fitted | fewer than two; an id that does not end there; one named twice; together with `hold` |
| `"hold": true` | the file's position is the vertex | anything but true or false |

**In jobs with `pr_fit_only = "external"` these keys are checked even with the options off:** a file with a malformed key stops the job. Files without the keys are not affected.

## The options (TaggerCheckNeutrino)

| option | default | values |
|---|---|---|
| `pr_external_vertex_fit` | "" | **"keep"**: the path stays and is joined to the new place (the tested one). EVERY segment at the vertex is joined, also one that is not in `fit`, such as a shower trunk. "steiner": the first centimetres are drawn again. "refit": a control, nothing is moved |
| `pr_external_vertex_fit_max_move` | 8 mm | a larger move is not made; 0 = no limit |
| `pr_external_vertex_fit_cut` | 10 mm | path points nearer than this, or than twice the move, are dropped ("keep") |
| `pr_external_vertex_hold` | false | the file's place is the vertex; **use it only for exact places.** On 199 events: directions 3.0 +- 0.4 degrees better with places 0.13 mm from the truth; with places about 3 mm off no gain, and 1.9 +- 0.4 degrees worse where there is no true vertex |

They have no argument in the job files; set them in the finished job:

```json
{"type": "TaggerCheckNeutrino", "data": {"pr_fit_only": "external", "pr_external_graph": "/graphs/ev.json",
  "pr_external_vertex_fit": "keep", "mvfit_robust": false}}
```

The tested setting has `mvfit_robust` off. "keep" calls MyFCN directly and does not read it; "steiner" does.

One log line per marked vertex (EXTVTXFIT: old place, new place, move, status) and one per cluster (EXTVTXFITSUM). The statuses: **accepted**; gone (merged away, or fewer than two of the named tracks still end there), no_fit, low_charge, too_far, outside (the detector). In all but the first the vertex stays free.

## Where it differs from production's chain, on purpose

- A vertex that is not accepted stays free, as today. `fit_vertex` would hold it at the old place when its charge test fails.
- The vertex starts the second fit at its new place, not at the nearest Steiner point.
- A held vertex (`hold`) is protected from the merge of close vertices. One with `fit` is not: the merge comes first.

## What it does

With E-1 v1's graphs, vertices where two or more tracks meet, 200 events that were not used for any choice:

| | change |
|---|---|
| direction of the tracks over 20 mm | -1.86 +- 0.39 degrees |
| vertices nearer to / farther from the true one by more than 1 mm | 39 / 23 of 114 |
| charge, mid-track, directions at places without a true vertex | not worse |

It does not show a better vertex place. Shower trunks have no say in where the vertex goes; a trunk attached to a fitted vertex is joined to its new place. No gain for them is shown. Result page: pr_ml/docs/110_results/d110_conf200_result_r1.md.

## Verification

| gate | result |
|---|---|
| unit tests with all three groups | clus 603 of 603, the six cases of this option by name; truth 38, root 12; none failed |
| off = today: uBooNE 35, SBND 60, ProtoDUNE 6, five production fits | no item differs; numbers and how to compare: fit_only_options.md |
| on = tested: five of the 200 events, one per detector, against the fits made with the tested library | PD-HD, PD-VD, FD-HD and FD-VD equal in the archive and every branch; SBND equal in the archive and in 1,415 of 1,416 branches, the one being the toolkit's version text |
| on differs from off, same five events | 5 of 5 |
