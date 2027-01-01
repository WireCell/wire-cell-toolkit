# Input points of the neutrino vertex network, with the numbers of the fitted tracks

The neutrino vertex network with track information reads eleven numbers of the fitted tracks for every point. `ClusteringVertexTracks` makes them after the track fit, together with the points themselves, and writes one npz file per event. The network does not run here.

pr_ml doc 121. Status: a new component. No existing pipeline names it, so no output changes.

## Repro

```
# SBND, one event of simulation; <...> are your files.  See external_graph_network.md for the first lines
wcsonnet -A input=<pctree.tar.gz> -A image=<folder> -A model=<e1.ts> -A pairs=<pairs.json> -A reality=sim -A output_dir=. \
  -S run=1 -S subrun=1 -S event=1 --tla-code "eg_build={graph: 'graph.json'}" \
  -A trackfitting_config=pgrapher/experiment/sbnd/sbnd_track_fitting_ext_graph_sim.json \
  --tla-code "vertex_tracks={output: 'vertex_tracks.npz'}" \
  --tla-code "pipeline_names=['no_flash_t0','switch_scope','unmerge_bundle','unmerge_assoc','image_deghost','steiner','mlpr','eg_build','fiducialutils','tagger_check_neutrino','vertex_tracks','tracking_visitor']" \
  -o job.json cfg/pgrapher/experiment/sbnd/wct-ext-graph-perevt.jsonnet
wire-cell -c job.json

build/clus/wcdoctest-clus -tc='vertex tracks*'
```

## Settings

| key | meaning |
|---|---|
| `output` | the npz file; needed |
| `calls` | the neutrinos: `[{"name": "nu0", "clusters": [12, 57]}, ...]`, or the name of a json file with such a list. Default: one call, `all`, with every fitted cluster |
| `touch` | whole image clusters with a point this near to the fit are added; default 1 cm |
| `digits` | significant digits of the image points and their charge; default 6, as in the display file; 0 = not rounded |
| `pcname`, `coords` | the image points; default `3d` with `x_t0cor`, `y`, `z` |

**Which clusters make a neutrino is an input.** This component does not decide it.

`VertexTracks::clusters_of_groups` gives them from groups of points (`InterGroups`): a cluster belongs to a group when more than half of all its image points lie nearest to points of that group. Nothing calls it yet; the component will take its calls from there in the joined job (pr_ml doc 123, O1139).

## The file

For call number i (`names` holds the names, one per line):

| member | content |
|---|---|
| `i/cloud`, `i/cloud_q`, `i/nv` | the vertices of the fit (the first `nv` rows), then the fit points of the segments, cm; charge as 0.1 dQ - 1000 |
| `i/space`, `i/space_q`, `i/space_c` | the image points, cm; their charge; their cluster |
| `i/tracks` | eleven numbers, for the rows of `space`, then of `cloud` |

A call without a fitted vertex has `nv` = 0 and empty arrays.

The network's reader takes `space`, then `cloud`, and does two more things itself: it multiplies the charge dQ of the cloud by a ratio of the detector (a number of the training), and it numbers the clusters anew by size.

## The eleven numbers

A track is a row of segments that go straight on (bend at most 30 degrees) at the vertices. A point takes the values of the nearest fit point closer than 2 cm; otherwise only its distance is given. The order and exact meaning stand in `VertexTracks.h`: near or not, distance, charge per cm (against 47,500 e/cm and against the track's median), distance along the track to both ends, number of other segments at both ends, length, rise of the charge at both ends.

## Rules that look odd and must stay

The network was trained with numbers of a Python program. They have to be the same here.

- **The segments are found from the distances between the points**, although the PR graph knows them: a cut where two neighbours are more than 1 cm apart, or both within 0.8 cm of one vertex.
- **The image points are rounded to six digits**, because the training read them from the display file. This moves them by up to 0.0005 cm.
- The order of the rows is that of the fit file (`T_rec_charge`). `fit_rows()` repeats the order of `SbndPrMagnifyTrackingVisitor` and `PdvdPrMagnifyTrackingVisitor`. **If it changes there, change it here.**
- Of two fit points at the same distance the earlier row is taken. Python left this open.

## Agreement with the Python program

| test | result |
|---|---|
| same input, 902 calls of three detectors, 14.9 million points | 38 points in 2 calls differ: two tracks lie at the same place there, and Python took the other one. All other values within 1e-5 |
| whole jobs, FD-HD, FD-VD and SBND, 118 events, 554 calls, 10.1 million points | points, charge and clusters bit for bit, all numbers within 1e-5; all other files of the jobs have the same content except the version text |
| points of the file against those in the network's stored training input, 902 calls | equal, in the same order |

Time: 0.14 s per event at the median, 1.3 s at most, for six calls.

## Known limits

- The network was trained on simulated SBND and far-detector events, not on ProtoDUNE.
- Jobs: only SBND's have the step `vertex_tracks` in this repository; that job was compiled, not run. The tests put the step into stored jobs by hand. The far-detector jobs with the external graph do not stand here.
