# Finer pieces for the network that groups them into particles

`InterPieces` makes the pieces the interaction network reads. The networks after it read finer ones, made by `cut_pieces` (`InterCut.h`, pr_ml doc 123):

- Every clump, also one that goes with a line, is halved in the middle of its longest direction until no part is longer than 100 mm.
- A part with a point within 150 mm of the found start of its interaction is halved on to 25 mm. Only the start of a neutrino does this; the caller gives no start for a cosmic or where no vertex was found.
- Parts below 5 points go back to the line, or to the largest part of the clump. Lines are not cut.
- A point within 1e-6 mm of the middle goes to the first half. Image points stand on a lattice, so a point can lie exactly in the middle; without the rule the last digit of the linear algebra library decides.

`cut_again` does it once more on pieces already cut, near another place: the lower end of a cosmic (O1187; [entry_points.md](entry_points.md)).  Two passes and not one, as it was tested: in one go the parts below five points would go back to other pieces.  `check_entry_cut` compares it with the Python program on stored events.

## The parents a piece may choose

`possible_parents` (`InterPieces.h`) lists for every piece of an interaction the pieces it may hang on: near neighbours by the link rule of `make_values`, the holder of a trunk whose window the piece enters, and for a trunk the lines it points back to. "Start" and "none" are always on the list. Rows, ranks and choices equal the Python programs d122_candidates_r1.py and d123_cand_r2.py; pages d123_PORT_E_RULES_r1.md and d123_PORT_E_RESULT_r1.md.

## What the particle network reads

`particle_input` (`InterPieces.h`) works out 31 values per piece, 46 values per row of `possible_parents` (how the two pieces meet, how the child lies in the window of a trunk the parent holds, whether a trunk of the child points back to the parent), one point per 10 mm cell and the two ends of every line. The rows are rounded to 16 bits, as the network was trained. The caller says which piece holds each trunk. Python: d122_input_r1.py, d123_input_r1.py; page d123_PORT_F_RESULT_r1.md.

Pure functions, not called by any component yet.

```
build/clus/wcdoctest-clus -tc="inter cut*"
# against the Python programs: d123_port_cut_r2.cxx and d123_port_cut_r2.py in pr_ml doc 123 (123_results/mlpr_r1), page d123_PORT_D_RESULT_r1_add1.md
```
