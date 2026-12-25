# The external graph: from the network's pieces to the track fit

*pr_ml docs 117 (builder) and 119 (path), 2026-12-24. Component `ClusteringEgBuild`; options `pr_external_path`, `pr_external_whole_event`, `pr_external_selected_only` of `TaggerCheckNeutrino`; settings in `cfg/pgrapher/common/eg_build.jsonnet`. The network before it: [external_graph_network.md](external_graph_network.md).*

Status: **all off by default. No existing pipeline names the step `eg_build`, so existing jobs compile to the same configuration and give the same output as before.**

## Repro

```bash
./build/clus/wcdoctest-clus -tc="eg tools*,eg build*,external path*"
# network, graph, path and fit of one event, with your own files for <...>
wcsonnet -A input=<tree.tar.gz> -A image=<folder> -A model=<e1.ts> -A pairs=<pairs.json> -A reality=sim -A output_dir=<dir> -S trigger_offset_us=249.562 \
  -A trackfitting_config=pgrapher/experiment/pdhd/pdhd_track_fitting_ext_graph_sim.json -S 'eg_build={graph: "<dir>/graph.json"}' \
  -S 'pipeline_names=["no_flash_t0","switch_scope","flag_mains","unmerge_assoc","image_deghost","steiner","mlpr","eg_build","fiducialutils","tagger_check_neutrino","tracking_visitor"]' \
  pgrapher/experiment/pdhd/wct-ext-graph-perevt.jsonnet > job.json
```

Numbers below: wcp-porting-validation, pr_ml/docs, 117_results (d117_egbuild_RESULT_r1.md, egcpp_r3) and 119_results (pathcpp_r1, pathb_r1).

## The builder

`ClusteringEgBuild` reads the clouds `graph_pc`, `graph_edges` (CreateSteinerGraph with `graph_export`) and `mlpr` (ClusteringMlpr) of every cluster and writes one graph file (format: `ExternalGraph.h`).

| step | what | code |
|---|---|---|
| places | peaks of the key-point score, each fitted to the scores around it | `EgPlaces.cxx` |
| tracks | a line per track piece along shortest ways, cut at the places | `EgTracks.cxx` |
| joins | pieces joined at the places, bodies tied to what they belong to | `EgJoin.cxx` |
| file | vertices, segments, clumps of shower charge, and the marks | `EgWrite.cxx` |

- The marks: `"fit"` on a vertex that the vertex fit should place, `"hold"` on a free track end 30 mm and more from the other end (`hold_ends`).
- It is the port of a frozen Python program with its adopted choices, the start rule S1 among them. Its only options are the steady rules below.
- **Ties:** of two equally short ways, or two equally near points, the lower number wins. Python takes what its library gives. That is the only difference in the code.
- It uses the wire numbers that the toolkit stored with each point, and computes no wire position.

**Agreement:** with the same rule for ties in Python every step gives Python's result on 199 of 199 events. The places come from a small fit that two libraries stop at slightly different points (below 0.001 mm mostly). On 800 validation events the final reading does not change: 1 event of 800 differs in one of five rows.

## Steady rules (on by default in the set `eg_build` since 24 December 2026; `steady: false` switches them off)

The image points stand on a lattice, so equal lengths are common. Without these rules the last digit, or the order in which the points come, decides which of two equal ways is taken.

| option of `ClusteringEgBuild` | value of `steady` | what it does |
|---|---|---|
| `tie` | 0.001 mm | lengths this near count as equal. The points are first put in an order of their own, by position; at a tie the first one wins. A length within `tie` of a limit counts as inside |
| `spread_places` | true | a key point's place is fitted only along the directions in which the points around it spread by more than 0.1 mm. Often they stand on one line, and the distances then fix no more than a circle around it |

Share of the graphs' length that ends up more than 1 mm elsewhere, 199 events: points in another order 13.5 % to 0.00 %; last digits changed 0.80 % to 0.01 %. **On changes the graphs:** 16 % of the length moves once. The final reading on 800 validation events has no row worse beyond its limit (117_results/d117_steady_RESULT_r1.md). Off: the 800 graphs are byte for byte those of before.

## Big shower parts without a start (`body_any`)

A shower part gets its side branches from a trunk that begins at a start place. A part in which no point reaches the start score of 0.5 got one line of about 70 mm and nothing else. With `body_any` > 0 a part of at least that many points gets its side branches without a start too; no start is made, and all other parts stay as they are. 0 = off is the default of the C++; `eg_build` sets 1000 for all detectors (key `bodies`; `''` = off).

| simulation | off | 1000 |
|---|---|---|
| shower parts of 1,000 points and more without lines, 199 events: SBND / PDHD / FD-HD / FD-VD, of 46 / 88 / 91 / 42 | 7 / 12 / 13 / 8 | 1 / 1 / 1 / 2 |
| length of the added lines within 5 mm of a true deposit (of the lines there before) | (39 %) | 41 % |

- 800 validation events: 166 graphs change, no row of the final reading is worse in any event.
- Not cured: a big part with a wrong start inside it.
- Source: pr_ml 109_results/d109_shower_any_RESULT_r1.md.

## Trunks and dense cores of showers (`core_cells`)

Where the image is much fuller than round a track, a shower's line stands for little: with another time grid it runs elsewhere (50 simulated events, lines more than 5 mm elsewhere: 13 to 52 % from 1.5 times a track's fullness on, 3 to 21 % below). With `core_cells` > 0 the graph file gets two more keys after `clumps`. No vertex, segment or clump changes, and `version` stays 1. 0 = off is the default of the C++; `eg_build` sets the detector's number (key `core`; `''` = off).

- **Fullness of a point:** the number of cells of a 5 mm grid that hold a point of the image within 30 mm of it, the mean of two grids half a cell apart.
- **Core:** the points of a shower part of at least `core_part` (1000) points whose fullness is `core_cells` or more. **Body:** a connected group of at least `core_least` (200) core points; cells with at most one empty cell between them are connected.

| `bodies` | |
|---|---|
| `id`, `cluster`, `trunk` | from 1; the cluster's ident; the trunk of its shower part, -1 = none |
| `n_points`, `points` | rows of the cluster's cloud `graph_pc` |
| `charge`, `charge_plane` | electrons per plane U, V, W: the image's cells of time slice and wire under the body, each once. A cell also holds what else crosses the wire at that time; a dead region makes a plane low. The body's own charge is the plane named: the collection plane, or another one if more than half of the body has no charge there; -1 = none |
| `start`, `axis`, `length`, `width` | main direction of the charge, away from the trunk's start (without a trunk towards larger z); from 1 to 99 % of the charge; rms distance from the axis, mm |
| `profile_step`, `profile` | charge in steps along the axis from `start`; the first and last hold what lies before and behind |
| `segments` | objects with more than half of their length in the body: not reliable |

| `trunks` | |
|---|---|
| `id`, `cluster`, `n_points` | `n_points` of its shower part |
| `segments` | its segments in order: the trunk is cut where a side branch leaves it. Never among those not reliable |
| `found`, `start`, `axis`, `length` | false: no start place of the network, then its first end is not known to be the start; direction over the first 30 mm |
| `body`, `to_core` | the first body it meets and the way there in mm; -1 = it meets none, and `body` is then the largest of its part, or -1 |

No charge of the track fit is used. Source: pr_ml 109_results/d109_shower_body_DRAFT_r1.md.
### In the fit's file

With bodies or trunks in the graph file the writers put up to four trees beside the track fit's. No other tree changes. Every row also has `cluster_id`. Lengths in cm, charge in electrons, charge per length in electrons per cm.

| tree | one row per | what it holds |
|---|---|---|
| `T_shower_body` | body | `body_id`, `trunk_id`, `n_points`, start, axis, `length`, `width`, the image's charge on each plane (`charge_u`, `_v`, `_w`), `charge_plane` = the plane that counts |
| `T_shower_body_profile` | step along a body | `body_id`, `from`, `step`, `charge` |
| `T_segment_body` | segment that a body or a trunk names | `graph_segment_id` (graph file), `segment_id` (as in `T_segment` and `T_rec_charge`), `body_id`, `reliable` (0 = in a body), `trunk_id`, `trunk_order` |
| `T_shower_trunk` | trunk | start, axis, `length`, `to_core`, `body_id`, and `dqdx_0` to `dqdx_9`: fitted charge per cm in ten steps of 1 cm from the start, -1 = the trunk ends before |

- **A tree without rows is not written.** An event without a dense shower has no `T_shower_body`: 0 bodies, not an error.
- `T_segment_body` has no row for tracks outside showers, nor for a named segment that the fit did not take (merged away at a close junction, or too far from the image).
- `dqdx_0` to `dqdx_9` add every line that shares the trunk. Where two particles start together this is their sum; it is a description, not a measured charge of one particle.

## Side branches of large showers near the network's track line (`body_follow`)

A side branch starts at the point farthest from all lines so far. In a large shower that is often a stray point at the edge of the image, with no true charge near it. The network gives every point a distance to the true track line. With `body_follow` > 0, in shower parts of at least that many points:

1. the detour that keeps a branch near that line counts twice (its factor is squared);
2. the half of the part's points farthest from the line starts no branch;
3. points within 20 mm of a track may always start one: they tie the shower to the track.

Smaller parts stay as they are. 0 = off is the default; `eg_build` sets 1000 for all detectors (key `branches`; `''` = off).

| simulation, 50 events that chose the numbers | SBND | PDHD | PDVD | FD-HD | FD-VD |
|---|---|---|---|---|---|
| shower lines within 5 mm of a true deposit, % | 82.3 to 83.8 | 40.9 to 43.4 | 70.4 to 72.5 | 35.8 to 42.0 | 46.6 to 60.8 |
| shower lines more than 5 mm elsewhere with another time grid, % | 5.4 to 4.8 | 18.9 to 17.4 | 17.4 to 16.4 | 29.2 to 22.6 | 24.9 to 18.6 |

Source: pr_ml 109_results/d109_shower_follow_REG_r1.md.

## The path of held track ends (`pr_external_path`)

A held end goes a fixed step back along its track (`pr_external_path_step`, one number per detector) and then to the nearest point of the line that a FREE fit gives its segment, drawn on straight beyond its end. The fit keeps it there. An end stays where the step put it when its segment has no such line, the line runs another way, or the shift would be above 10 mm.

| value | how the free line is found | time of the fit job, mean, PDHD |
|---|---|---|
| `""` (default) | no path: a held end stays at the file's position | 43 s |
| `"two_passes"` | a whole free fit first, on its own graph and fitter; then the fit | 63 s |
| `"extra_round"` | one fit: the line after its second round; then the second round once more | 47 s |

- `two_passes` gives the reference fits (version 3) in every branch, 199 of 199.
- `extra_round` puts 96 to 99.8 % of the ends within 3 mm of those of `two_passes`, by detector, and no measure against the truth is worse by its limit. Protons within 3 mm of their true end: 71.3 % against 73.3 %.
- Both need `pr_external_vertex_hold`.

### Ends with little charge (`pr_external_path_low_charge`, `pr_external_path_low_step`)

The step back was measured on stopping protons. Other free ends then stand too early. With `two_passes`, an end whose charge density over the last 20 mm of the free first fit is below `pr_external_path_low_charge` (electrons per mm) takes `pr_external_path_low_step` instead (negative = outward). Both are 0 = off in the C++. `eg_build` sets them by default for the detectors in the table (key `ends`; `''` = off); for ProtoDUNE there is no number, and asking for it is refused.

### Charge of a track's last 20 mm (`pr_external_end_err_len`)

The error of a measured charge grows with the charge. Where the charge per mm rises steeply, at the end of a stopping proton, the bright cells then count little and the smoothing pulls the result down. With `pr_external_end_err_len` > 0 (mm) the cells that belong to the last stretch of this length at a free track end are solved with errors that do not grow with the charge. 0 = off in the C++. `eg_build` sets 20 mm by default (key `end_charge: 'flat'`; `''` = off). Fitted over true charge of the last 10 mm of 123 simulated stopping protons: 0.73 without, 1.03 with it; clean tracks change by at most 0.001. In showers of the horizontal-drift far detector the share of points above ten times the typical density goes from 0.09 % to 0.40 % (pr_ml docs, 119_results/d119_endcharge_choice_page_r1.md).

| simulation, events that did not choose the numbers | cut | step | free ends that are not stopping protons, within 3 mm of the true end | stopping protons |
|---|---|---|---|---|
| SBND | 8,000 e/mm | 3 mm outward | 45.0 % to 84.6 % | 93.5 % to 93.5 % |
| FD-HD | 8,000 e/mm | 1 mm outward | 34.7 % to 53.2 % | 68.1 % to 67.6 % |
| FD-VD | 8,000 e/mm | 1 mm outward | 61.2 % to 68.1 % | 75.0 % to 75.0 % |

- Price on FD-HD: ends more than 3 mm too far out rise from 6 to 14 %.
- A place outside the sensitive volume is not held; the fit then places that end.
- The cut is an absolute charge. Compare it with the charge scale of a detector's data before using it there. Done for SBND: data has 1.10 times the charge per mm of simulation (48 events), the cut stays.
- Sources: pr_ml 119_results/d119_farends_RESULT_r1.md, d119_nearends_RESULT_r1.md.

## Which clusters are fitted

| `eg_build.select` | option of TaggerCheckNeutrino | use |
|---|---|---|
| `event` (default) | `pr_external_whole_event`: one fit of all clusters, whatever the flashes say | simulation; ProtoDUNE |
| `flash` | `pr_external_selected_only`: the candidate's own clusters, those of its flash bundle in the beam window | SBND on data. **Not tested yet**, neither with real light matching nor with two bundles in the window |

## Settings that go wrong without an error

| setting | what to do |
|---|---|
| parameters of the track fit | `trackfitting_config` has no default when `eg_build` is used. `*_track_fitting_ext_graph_sim.json`: the reference fits, with the diffusion and widths of our simulation. `*_track_fitting_ext_graph_data.json` (ProtoDUNE-HD, ProtoDUNE-VD, SBND): the same but for the detector's own `DL`, `DT` and three transverse widths. The job refuses the wrong one of the two. **SBND's own widths were never measured on data,** so its fitted charge there is provisional |
| drift speed | as for the network: give it for simulated events of ProtoDUNE-VD (1.48073) and FD-HD (1.60563) |
| places in the fit file | the jobs write `pu`, `pv`, `pw` with `rec_fraction_sense`; a reader looks for the branch `fraction_sense` (root/docs/rec_fraction_sense.md) |

## Known issues

- Charge is lost where the path puts an end farther out (about 0.04 of the measured charge on 519 protons); the cause was not found.
- The places of key points move by up to about 1 mm in rare events when the last digits of the input change. The steady rules cure it.
- `flag_shower` is 0 in every row of the fit file: the external path stops before any particle typing. The type of a segment stands in the graph file.
- The log line `EXTGRAPH` counts the segments of the main cluster only, although all clusters are fitted. Count the lines `EXTSEG` instead, or add `used` of `EXTGRAPH` (main cluster) and `segments_used` of `EXTALL` (all other clusters): the sum is the whole event.
