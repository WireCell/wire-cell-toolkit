# Where the neutrino starts (VertexFinder)

pr_ml doc 123, step 7 of the port (Xin's O1127, O1139).  Header `VertexFinder.h`.  Library functions, and the component `ClusteringVertexFinder`, which asks the networks inside the job.

Two networks look at the points of one neutrino.  This code makes what they read and puts their answers together.  The networks run outside,
as TorchScript files in `TorchTensorSetService`; their files do not stand here.

| function | does |
|---|---|
| `detector` | walls, grid and charge ratio of SBND, FD-HD or FD-VD, as in the training |
| `make_event` | 51 numbers for every point: charge, neighbours within 0.5, 1, 3 and 10 cm, form and size of its cluster, walls, and the eleven numbers of the fitted tracks (`VertexTracks`); 16 numbers of the event |
| `first_samples` | the cells of 1 cm that the first network reads, with four positions of the grid |
| `first_places` | its answers pooled: at most four voted places, 10 cm apart, and two single cells |
| `second_samples` | at most four boxes of 64 cm around them, cells of 3 mm, as they are and mirrored in y, four positions of the grid each |
| `second_places` | its answers pooled: the places, best first |

The image points and the cloud come from step 6 (`VertexTracks`, as in `ClusteringVertexTracks`), which clusters make the neutrino from `VertexTracks::clusters_of_groups`.

## The component

`ClusteringVertexFinder` runs after the track fit and after the component that gives every image point a group (an interaction).  It is new and
off: no existing configuration names it, so no output changes.

| key | default | meaning |
|---|---|---|
| `grouping` | `live` | |
| `detector` | none | `sbnd`, `fdhd` or `fdvd` |
| `first`, `second` | none | type:name of the two networks (`ITensorForward`) |
| `ask` | `candidate` | which groups are asked: the one that holds the main cluster of a neutrino candidate of the track fit; with `bundle` further ones of its flash (below); `none`; or a list of group numbers |
| `min_charge` | none | smallest charge (electrons) of a further group; `bundle` does not run without it |
| `flash_pair_dt` | 0.05 us | two flashes of different drift sides closer than this are one flash; read for `bundle` only; 0: every flash by itself |
| `pieces` | `ia_pieces` | the grouping's table with group and charge of the pieces, read for `bundle` only |
| `points` | `ia_points` | cloud on the clusters: x, y, z (mm, the frame of graph and fit), group |
| `table` | `ia_starts` | the result |
| `touch`, `digits`, `pcname`, `coords` | as `ClusteringVertexTracks` | the networks were trained with these |

`detector`, `first` and `second` are not needed with `ask` = `none`.

The result is a cloud on the grouping, a row per group by rising number: `group`, `neutrino` (1: asked), `found`, `x`, `y`, `z` (mm), `score`,
`nclusters`.  Without a found place x, y, z and score are 0.  An event that the networks cannot take (less than five points, a point outside the
box) gives `found` = 0 and a line in the log.

**`candidate` is a choice, not a part of the Python chain:** there the truth named the neutrino's group.  In the job `TaggerCheckNeutrino` chooses
candidates: of every flash in the beam window the longest main cluster without a cosmic tag.  It fits once per candidate and tells the fit whose it
is (`TrackFitting::get_main_cluster_id`, in memory only).  The group that holds this cluster is asked, with the rows of this fit.  **That a
cluster was fitted is no sign of a neutrino:** with `pr_external_all_clusters` all clusters with lines of the graph are fitted, cosmics too.

**`bundle` (Xin's O1146), for two neutrinos in one flash:** beside the candidate's group every other group is asked that has a cluster of the candidate's
flash (`matched_flash_gid`), no cluster with a cosmic tag (through-going or stopping muon) and at least `min_charge`.  A group can hold two flashes;
one of them is enough.  **Clusters outside the detector volume at their time (not in scope) count for no group here:** a group with no other clusters is never asked, whatever its charge.  That is right for a second neutrino of this flash; after a wrong flash match it would be missed.
**"The same flash" is the same flash group** (Xin's O1196): SBND's two halves number their flashes apart, and two flashes of different halves less than
`flash_pair_dt` apart (default 0.05 us) are one flash (`PR::group_flashes`, as for the candidates).  With two candidates in one group each keeps its own group of points, and a
further one goes with the candidate that has its flash number, else with the first.  0 gives the rule by number back.  A neutrino that crosses the cathode can leave a piece in the other half; if
the grouping has not joined it, it is asked as a further one, with a small `gap`.
On simulated events without light all clusters carry the same flash number, so `bundle` would ask cosmics, too: do not use it there as it is.  The tags exist only if the taggers run in the same job before the fit.  A neutrino split into two groups gets a second,
false start if its smaller part has enough charge: that is what `min_charge` is for.

With `bundle` the table has four more columns, so that an analysis can choose (Xin's O1160, `FurtherMarks.h`): `further` (0 the candidate's group, 1 a
further one that was asked, -1 not asked), `charge` of the group (electrons), and for a further one `gap`, the smallest distance between its cells and those of the candidate's group,
and `miss`, the distance at which its axis passes the candidate's found start (mm; -1: does not apply).  `score` and `found` are there for every asked
group.  On simulated events the gap told a true second neutrino from a false one best, and only just (d123_FURTHER2_RESULT_r1, most of them from the networks' own
training); no cut is made here.  `min_charge`: 1 million electrons is the working value for SBND, under test (O1188).

**Off, by decision (O1150).** Measured on open simulated SBND events without light: with the smallest charge that gives 1 % of the events used in the
training a false second start (4.24 million electrons), 2.5 % of other one-neutrino events got one, and 52 % of the true second neutrinos their start.

## What to know

- **The networks were trained on simulated SBND and far-detector events,** not on ProtoDUNE; `detector` refuses other names.
- **Values are rounded to 16 bits** before they go into the cells, as in the training.
- A network reads one sample per call: cells, grid size, values of the cells, clusters of the cells, values of the points, cell of every point, event numbers.  It answers with eight arrays; five of them are used here.
- An event of less than five points and a point outside the detector's box are refused.
- **The axes of small groups of points** come from `SecondPass::axes_of`, which repeats numpy to the last digit.  Groups without a preferred direction would otherwise get another one.

## Tests

- `doctest_clustering_vertex_finder`: the component with two stand-in networks: who is asked, the table and its units, refusals.
- `doctest_further_marks`: cells, gap and miss by hand.
- `doctest_vertex_finder`: small cases worked out by hand with made-up answers, refusals.
- `check_vertex_finder <first network> <second network> <list>`: whole events with both networks (118 events of pr_ml doc 123): the same cells, and the first place within 0.00001 cm of Python's.
