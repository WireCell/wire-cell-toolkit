# What the track fit says about a piece (FitValues)

pr_ml doc 123, step 9 of the port of Phase IV (Xin's O1139).  Header `FitValues.h`.  Library functions; no component calls them yet.

The network that hangs pieces on each other reads 32 numbers of the fit for every piece that is part of a line of the particle graph:
number of fit points, length, charge per cm (middle value, first and last 30 mm, spread), reduced chi2, distance from the line, the
place in a trunk or body, and the profile of a shower trunk that starts on the piece.  "Not known" is NaN.

| function | does | Python |
|---|---|---|
| `match_lines` | which fitted segment belongs to which line | `join` in d122_fitfeat_r1.py |
| `line_fits` | the fit points along every line | `event` there |
| `piece_values` | 32 numbers per piece, and the piece that holds a trunk's start | d122_piecefeat_r3.py |

The Python programs stand in wcp-porting-validation, pr_ml/docs/122_results/graph_r1.

## Three ways of the Python programs that are kept

- **A segment outside all trunks and bodies is matched by distance.**  The output files do not say which line it follows.  Where the table
  of trunks and bodies says it, the distance finds another line in about 1 of 200 cases.  The networks were trained with this.
- **The candidates of a segment are the lines that hold one of the 12 nearest places of any of its points.**  Lines that meet share a
  point, so the twelfth place is often a tie, and then the order of scipy's search tree decides.  `InterPieces::Tree::nearest(x, k)`
  repeats it: the same places in the same order as `cKDTree.query(x, k)`.  It rests on the order that GNU's `std::nth_element` leaves
  behind.  `doctest_fit_values` holds it against a number made with scipy 1.14.1 and fails if a library changes it.
- **One fit point without a chi2 makes the piece's chi2 "not known".**

## Tests

- `doctest_fit_values`: small cases worked out by hand, refusals, the order of places at equal distance.
- `check_fit_values <list>`: stored events (48 reference events of pr_ml doc 123, on two kinds of pieces).
- `check_tree_near <in> <out>`: the k nearest places against scipy.
