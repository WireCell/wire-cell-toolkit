# The second pass over the particle tree (SecondPass)

pr_ml doc 123, steps 15 and 16 of the port of Phase IV (Xin's O1139).  Header `SecondPass.h`.  Library functions; no component calls them yet.

The first pass hangs pieces on each other (`ParticleTree`).  Pieces joined by "same" make a part, and a part is never taken apart again.
A second network looks at whole parts and chooses a parent for each.

| function | does | Python |
|---|---|---|
| `make_parts` | the parts, 68 numbers for each, and a row of 47 numbers for every possible parent | `make` in d123_parts2_r5.py |
| `question` | the parts as the seven arrays that the second network's file takes | `parts_batch` in d123_ts_files_r2.py (mlpr_r1) |
| `put_back` | the best tree of parts from the second network's scores, written back onto the pieces | `back` there |
| `axes_of` | eigenvalues and vectors of a 3 x 3 matrix, as numpy gives them | `numpy.linalg.eigh` |

The Python program stands in wcp-porting-validation, pr_ml/docs/123_results/graph_r1.  Its branch that reads the truth is not translated.

**Rows of a part:** START; NONE; every part that a row of the first pass leads to; the parent of the first pass; of the parts with more
charge the 4 nearest in angle seen from the start, and the first 2 (by charge) that hold at least half of it in their 10 degree cone.

## Ways of the Python program that are kept

- **The axes to the last digit.**  A part's far end is its last cell along the axis.  In a part with symmetric cells two cells can lie
  equally far, and then the last digit of the axis decides which one is the end.  With another, equally right routine (the upper half of the
  matrix in place of the lower, or the axes in another order) 4 to 14 of 96 events get numbers that differ by more than 1 in 1,000.  So
  `axes_of` repeats the steps of LAPACK's `dsyevd` in OpenBLAS 0.3.27, with `std::fma` where that library has it.  The unit test holds
  five matrices to the last digit.
- **Numbers of rows are rounded to 16 bits**, as the network was trained; the share in the 10 degree cone is rounded to 32 bits before it
  is compared with one half.
- **A part that keeps its parent keeps the very piece it hung from;** one that changes hangs from the first piece of the new parent.
- Of several cells at the same distance the first counts, and among the parent's cells the choice of scipy's search tree
  (`InterPieces::Tree`).

One thing is different: Python stops at 6,000 parts in an event, this code does not.

## Tests

- `doctest_second_pass`: small cases worked out by hand, refusals, the axes.
- `check_second_pass <list>`: stored events (48 reference events of pr_ml doc 123, with two sets of networks).
