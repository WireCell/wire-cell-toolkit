# The external graph network inside the toolkit

*pr_ml doc 109 (port stages A, B, C), 2026-12-24. Components `ClusteringMlpr` and `ClusteringNoFlashT0`; settings in `cfg/pgrapher/common/mlpr.jsonnet`.*

Status: **new components. No existing pipeline names them, so existing jobs give the same output as before.**

## Repro

```bash
./build/clus/wcdoctest-clus -tc="mlpr*,no flash*"
# one event of simulation from a saved point tree; <...> are your files
wcsonnet -A det=pdhd -A input=<tree.tar.gz> -A dump=<out.npz> -A output_dir=<dir> -A model=<e1.ts> -A pairs=<pairs.json> \
         -S trigger_offset_us=249.562 clus/test/mlpr-perevt.jsonnet > job.json
wire-cell -l wct.log -L debug -c job.json
```

The numbers below come from the wcp-porting-validation repository, pr_ml/docs/109_results: d109_port_ABC_RESULT_r1.md with its additions, and d109_real30_RESULT_r1.md.

## What it does

`ClusteringMlpr` gives every point of the clusters to a trained network and cuts the points into pieces, each piece a part of one particle.

| stage | step | code |
|---|---|---|
| A | reads the points of all clusters and makes the network's two inputs | `MlprInput` |
| B | runs the network through `TorchTensorSetService` (package pytorch; clus knows only the interface `ITensorForward`) | `clustering_mlpr.cxx` |
| C | links nearby points, scores the links with a small second network, and cuts (mutex watershed) | `MlprPieces` |

The points of the graph are the cloud `graph_pc` that `CreateSteinerGraph` writes with `graph_export` on. The network also sees the points of all other clusters, but only the graph's points get pieces.

**Result:** each cluster with a `graph_pc` gets a cloud `mlpr` with the same rows:

| column | meaning |
|---|---|
| `piece` | number of the piece within the event; only the grouping has a meaning |
| `cls` | class of the point: 0 ghost, 1 track, 2 stub, 3 shower, 4 blip, 5 Michel, 6 delta |
| `kp_score` | how strongly the network sees a key point (a track end or a vertex) near this point, 0 to 1 |
| `kp_dist` | distance to that key point, cut at 40 mm and divided by 40 mm |
| `q` | total charge of the point, not corrected for the electron lifetime |

Without `forward` only the inputs are made, without `pair_weights` no pieces. `dump` writes all steps to an npz file for tests.

## Clusters without a matched flash

The light matching writes the time -1e12 on a cluster it matches to no flash. The T0 correction would move such a cluster by kilometres. `ClusteringNoFlashT0` sets the time to 0, as in the training, marks the cluster with `no_flash` = 1 and takes off its main-cluster flag.

**Do not combine it with `flag_unmatched` of `ClusteringFlagMatchedMains`**, which would make these clusters main again.

## Order of the steps on data

1. `ClusteringNoFlashT0`: after the light matching, before anything that uses the time.
2. `ClusteringSwitchScope`: the corrected positions.
3. The main-cluster flags (ProtoDUNE) or the separation of the bundles (SBND), then the separation of the associated clusters.
4. `ClusteringImageDeghost`: puts the second image in place of the first.
5. `CreateSteinerGraph` with `graph_export` on.
6. `ClusteringMlpr`.

**Step 4 is needed on ProtoDUNE and SBND.** The network was trained on images made a second time, with the learned ghost removal. The light matching keeps using the first image. On 30 data events the network called 17, 24 and 51 % of the points ghosts with the first image (ProtoDUNE-HD, ProtoDUNE-VD, SBND), and 0.5, 0.3 and 4.5 % with the second. The values are in `images` of `mlpr.jsonnet`; they are stricter than those stored with the ghost-removal models. The far detectors have one image only.

## The per-event jobs

`cfg/pgrapher/experiment/{pdhd,protodunevd,sbnd}/wct-ext-graph-perevt.jsonnet` run all of this on the point tree after the light matching. They are the detector's PR job with the steps above and the training's settings. The image folder, the two network files and `reality` (data or simulation) have no default, nor has the drift speed of ProtoDUNE-VD. A missing one stops the compilation.

The steps are named `no_flash_t0` and `mlpr` in the PR jobs' `pipeline_names`; `mlpr` takes its settings from the argument `mlpr` (see `step()` in `mlpr.jsonnet`). A job that names neither compiles to the same configuration as before.

## Settings that go wrong without an error

| setting | what to do |
|---|---|
| drift speed | taken from the job's detector volumes. The job defaults of ProtoDUNE-VD (1.568 mm/us) and FD-HD (1.6) are not those of our simulation (1.48073 and 1.60563): give the speed for simulated events |
| trigger offset | also from the detector volumes. ProtoDUNE-VD data has one for the bottom and one for the top drift volume; both are used |
| electron lifetime | the detector's value for simulation. No correction on data for now: `lifetime: mlpr.no_lifetime_correction` |
| `unit`, `class_weights` | belong to the trained network. Never compute them again from new events |
| the two network files | the module and the pair weights must come from the same training |
| `extra_time` | FD-HD only, 1.819 us, in the network's input only |
| `fixed_grid` | on by default in the step `mlpr` since 24 December 2026, off in the component itself and with `mlpr={..., fixed_grid: false}`. On: the network's cells lie at fixed places of the detector. Off: they hang on the event's median and lowest points, and one point more or less at the event's edge gives another class to 0.2 to 0.5 % of all points; on, to less than 0.01 %. The quality against the truth is the same within its scatter |
| `steady_pieces` | on by default in the step `mlpr` since 24 December 2026, off in the component itself and with `mlpr={..., steady_pieces: false}`. On: the pieces depend on the places of the points and the seed only. Off: another order of the points gives another piece to 0.3 % of them, because each far link is drawn after all links before it and equally distant neighbours are taken as they come. The quality against the truth is the same within its scatter |

## Fixed in the code, not options

They are part of the trained method:

- Dead-plane marks are cleared for points whose cell is not exactly one saved blob.
- Near links: 8 neighbours within 20 mm. Far links: 20 to 50 mm. Long links: 10 to 100 mm.
- Links are searched in raw x and kept only inside one cluster and one class group. The second network scores them with the corrected positions.
- Positions are rounded to float32, network numbers to float16, where the training did so. Use `Mlpr::through_float()` for this: GCC 12.2 at -O2 removes a plain pair of casts.
- The far links use random numbers. Their seed is made from the text "run/subrun/event", so the same event gives the same pieces. `seed_text` replaces that text.

A point whose wire plane id is in no detector volume stops the job, on purpose: a default would shift points unnoticed.

`cluster_times` (a file with the time of every cluster) is for simulated trees whose clusters carry no time. If any cluster of the event has a time of its own (`cluster_t0` not 0), the event is refused, and the message names the cluster and both times: its positions are corrected already, and the file would move them a second time. Run such a tree without the file. There is no switch; until 25 December 2026 such a job ran and gave a wrong input without a word. Test: `doctest_mlpr_times_guard.cxx`.

## Agreement with the Python reference

| test | result |
|---|---|
| input, 14.0 million points, five detectors | positions bit for bit, all flags equal |
| pieces, 13.9 million points, Python's network output given | 0.049 % of the points in another piece, at most 3.0 % in one event |
| whole component, FD-HD and FD-VD, 40 events | positions and classes equal; 135 of 1.8 million points in another piece |

What is left comes from the choice among equally distant points.

## Time and memory

One core, on the largest event measured (535,038 points): 21 s for all of `ClusteringMlpr`. The job needs up to 6.6 GB. The time grows with the number of points.

**The pair network** spends its time in two short loops. On x86 with GCC they are compiled for AVX2 as well and the processor chooses; without fused multiply-add both versions round alike. A near link stands in the list in both directions, and the second one takes the probability of the first.

**A trap:** a library can leave the wide vector registers of the processor in use, and all later code of that thread that is built without AVX then runs 2 to 5 times slower. No result changes, so nothing shows it but the time. It was seen after the network and after reading compressed files. `Mlpr::clear_wide_registers()` ends that state; the component calls it after the network, so the steps behind it profit as well.

## Known limits

- A cluster without a flash is placed at time 0, so its x is not its true place.
- On data, a median of 8 to 11 % of the first image's charge has no place in the second. Whether that is all ghost charge is not known.
- FD-VD has no per-event job in the toolkit; the test job uses its geometry alone.
