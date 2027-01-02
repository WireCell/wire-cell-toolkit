# What every piece hangs from, inside the job (ClusteringParticleTree)

`ClusteringInteractions` ([interactions.md](interactions.md)) says which points belong to one interaction, `ClusteringVertexFinder` ([vertex_finder.md](vertex_finder.md)) where a neutrino starts. `ClusteringParticleTree` then hangs the pieces of every interaction on each other, so that a particle is a branch of the tree. It joins the functions of [inter_cut.md](inter_cut.md), [fit_values.md](fit_values.md), [particle_net.md](particle_net.md), [particle_tree.md](particle_tree.md) and [second_pass.md](second_pass.md), and asks three networks.

pr_ml doc 123, O1139. Status: a new component. No existing pipeline names it, so no output changes.

## Repro

```
build/clus/wcdoctest-clus -tc='clustering particle tree*'
# in a job: behind 'tagger_check_neutrino' and the vertex finder, before 'tracking_visitor', with
#   particle_tree={ first: 'JS_N25_1.ts', second: 'PB_N25_1.ts', fallback: 'JN_1.ts' }        (pgrapher/common/particle_tree.jsonnet)
```

## Two ways through it

| | interactions with a found start | all others |
|---|---|---|
| pieces | finer: clumps halved to 100 mm, near the start to 25 mm (not with `finer` = 0, below), near a place that the table of starts names (`cut`, [entry_points.md](entry_points.md)) to 25 mm as well | those of `ClusteringInteractions` |
| networks | `first`, then `second` on the parts that the first tree makes | `fallback`, which knows no start, once |
| neighbours that may be a parent | 20 (`near`) | 12 (`near_fallback`) |
| column `chain` of the table | 1 | 0 |

Without `ia_starts` every interaction takes the second way.

## Settings

| key | meaning |
|---|---|
| `graph`, `volumes`, `past_cathode`, `cloud`, `corrected_x` | the same as `ClusteringInteractions`' |
| `first`, `second`, `fallback` | the networks (`ITensorForward`); the first two go together |
| `near`, `near_fallback` | belong to the networks' training |
| `ia_points`, `ia_pieces`, `ia_starts` | what is read |
| `points`, `pieces` | the results, `pf_points` and `pf_pieces` |
| `dump` | npz file with the networks' questions and answers, for tests |

## Results

- `pf_points` on every cluster with `ia_points`, the same rows: `piece`.
- `pf_pieces` on the grouping: [particle_table.md](particle_table.md). First the pieces of `chain` 1, then those of `chain` 0. `old` is the piece of `ClusteringInteractions`.

## What to know

- **Values are made with the whole event, networks are asked for their own interactions only.** A piece's values need all lines and fitted segments of the event, as in the training. Rows never lead from one interaction to another, so an interaction's answer does not depend on which others are asked with it.
- **The pieces are made again here,** from the same points (`InterImage::read`). The component compares them with `ia_points` and refuses the event if one point stands in another piece.
- **Only a found start of a neutrino cuts finer near it** (O1121).  An entry point of a cosmic muon or a beam particle may stand in `ia_starts`, too, if the table has the column `finer` (int) with 0 in its row: the networks are then told the start, and the clumps are halved to 100 mm everywhere.  Without the column every start counts as a neutrino's, as before.  `ClusteringVertexFinder` does not write it; `ClusteringEntryPoints` ([entry_points.md](entry_points.md)) writes 0.
