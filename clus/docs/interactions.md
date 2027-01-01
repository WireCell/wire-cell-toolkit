# Which points belong to one interaction, inside the job (ClusteringInteractions)

An event can hold several interactions: a neutrino and cosmic muons. `ClusteringInteractions` runs behind the external graph builder and gives every image point a piece and a group, one group per interaction. It joins the functions of [inter_pieces.md](inter_pieces.md) and [inter_groups.md](inter_groups.md) and asks the link networks in between. What comes after it (the neutrino's start, the particle tree) reads its two results.

pr_ml doc 123, O1139. Status: a new component. No existing pipeline names it, so no output changes.

## Repro

```
# SBND; <...> are your files.  See external_graph_network.md for the first lines
wcsonnet -A input=<pctree.tar.gz> -A image=<folder> -A model=<e1.ts> -A pairs=<pairs.json> -A reality=sim -A output_dir=. \
  -S run=1 -S subrun=1 -S event=1 --tla-code "eg_build={graph: 'graph.json'}" \
  -A trackfitting_config=pgrapher/experiment/sbnd/sbnd_track_fitting_ext_graph_sim.json \
  --tla-code "interactions={links: ['links_1.ts', 'links_2.ts', 'links_3.ts']}" \
  --tla-code "pipeline_names=['no_flash_t0','switch_scope','unmerge_bundle','unmerge_assoc','image_deghost','steiner','mlpr','eg_build','interactions']" \
  -o job.json cfg/pgrapher/experiment/sbnd/wct-ext-graph-perevt.jsonnet
wire-cell -c job.json

build/clus/wcdoctest-clus -tc='clustering interactions*'
```

**`wire-cell` ends without an error when its input file does not exist;** it then does nothing. Check for the file first.

## Settings (`cfg/pgrapher/common/interactions.jsonnet` fills them)

| key | meaning |
|---|---|
| `graph` | the graph file of `ClusteringEgBuild`, with trunks and bodies (its default in the jobs) |
| `volumes`, `past_cathode` | drift volumes with the anode faces that belong to them, and the longest drift beyond the cathode inside the readout window |
| `strictness` | taken off the links' logits: SBND 2, FD-HD 0, FD-VD 0.75. Not settled for ProtoDUNE, which therefore has no entry |
| `links` | the link networks (`ITensorForward`), averaged |
| `cluster_times` | file with the clusters' times, for simulated trees whose clusters carry none; the same as `ClusteringMlpr`'s |
| `points`, `pieces` | names of the results, `ia_points` and `ia_pieces` |
| `dump` | npz file with what went in and came out, for tests |

## Results

Lengths in mm, x in the frame of the graph and the fit. Numbers count within the event, from 0.

| cloud | on | rows | columns |
|---|---|---|---|
| `ia_points` | every cluster with image points | as in `graph_pc`; without one the `3d` rows of its blobs | `x`, `y`, `z`, `piece`, `group` |
| `ia_pieces` | the grouping | a row per piece | `group`, `kind` (0 track, 1 shower, 2 clump), `volume`, `line` (number in the graph, -1 none), `q` |

## Rules that are easy to break

- **The order of the points counts.** Clusters outside the graph come first, then those with `graph_pc`, both in tree order (`InterImage::read`). A point often has two nearest neighbours at the same distance, and then the order decides. Never sort.
- **A cluster without a flash stands alone.** `ClusteringNoFlashT0` puts it at time 0 and marks it `no_flash`; the time 0 is not a known time. Without this mark it would join whatever lies at time 0.
- **The flash is named by `matched_flash_gid`,** not by `get_flash()`, which can give another flash when several inputs were merged. Without a flash number the time itself is the name.
- **`cluster_times` moves no point here.** It moves the input of `ClusteringMlpr` only; the graph is made without it.
- **The drift volumes are not those of `mlpr.jsonnet`:** FD-HD's stand there in the other order, and the order is part of the networks' input.
- **A later component that needs pieces again must read the same points:** use `InterImage::read`, not a reader of its own.

## Known limits

- A wrong time of a cluster cannot be seen: its pieces land in the wrong bundle without a sign.
- The networks were trained on simulated SBND and far-detector events.
