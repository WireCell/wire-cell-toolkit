# Where the neutrino starts (VertexFinder)

pr_ml doc 123, step 7 of the port (Xin's O1127, O1139).  Header `VertexFinder.h`.  Library functions; no component calls them yet.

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

The image points and the cloud come from step 6 (`ClusteringVertexTracks`), which clusters make the neutrino from `VertexTracks::clusters_of_groups`.

## What to know

- **The networks were trained on simulated SBND and far-detector events,** not on ProtoDUNE; `detector` refuses other names.
- **Values are rounded to 16 bits** before they go into the cells, as in the training.
- A network reads one sample per call: cells, grid size, values of the cells, clusters of the cells, values of the points, cell of every point, event numbers.  It answers with eight arrays; five of them are used here.
- An event of less than five points and a point outside the detector's box are refused.
- **The axes of small groups of points** come from `SecondPass::axes_of`, which repeats numpy to the last digit.  Groups without a preferred direction would otherwise get another one.

## Tests

- `doctest_vertex_finder`: small cases worked out by hand with made-up answers, refusals.
- `check_vertex_finder <first network> <second network> <list>`: whole events with both networks (118 events of pr_ml doc 123): the same cells, and the first place within 0.00001 cm of Python's.
