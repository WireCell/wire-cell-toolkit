# One particle tree from the scores of a network: `ParticleTree`

pr_ml doc 123 (O1116), step 14 of the port of Phase IV. Pure functions in `WireCellClus/ParticleTree.h`. **Nothing calls them yet:** there is no
component and no configuration key, so no job changes.

## What it does
Every piece of an interaction has rows. A row names a possible parent (another piece, START or NONE) and comes with two kinds of scores from the
network: one for the parent, nine for the kind of link. `decode` turns them into one tree:

1. Score of a row = log of the parent's share among the rows of its piece + log of the share of its best *allowed* link.
2. `best_tree` takes one row per piece so that no loop arises and the sum is the largest possible (Edmonds' method in Tarjan's form: skew heaps,
   loops contracted into one node and opened again).

| parent | allowed links |
|---|---|
| a piece | same, daughter, delta, Michel, gap, neutron |
| START | primary, primary with a gap, neutron |
| NONE | far |

Every piece needs a START or a NONE row, so a tree always exists. Input that breaks this, or a score that is not finite, throws `ValueError`.

## Rules that look odd and must stay
- **Equal scores:** the row that stands first in the order (child, parent, row number). The heaps compare (cost, place in that order).
- **Shares are taken among the allowed links only,** whatever the other scores are.
- **Exact ties after the logarithms are settled by the last digit,** which depends on the library's `exp` and `log`. The Python program uses numpy's
  versions. Made-up scores that are all whole numbers can therefore give another tree of the same sum in the two programs; scores of the network have
  shown none.

## Repro
The reference files are described in wcp-porting-validation, pr_ml/docs/123_results/graph_r1/d123_PORTREF_r1.md.

```
./build/clus/wcdoctest-clus -tc="particle tree*"
check_particle_tree ref <list of input and output files of step 14>
check_particle_tree cases <made-up rows> <answers>
```

`check_particle_tree` (clus/test) is compiled by hand with the flags of the unit tests. Result on 2026-12-31: 48 of 48 events equal (42,165 pieces);
1.7 ms for a middle event, 48 ms for the largest (5,587 pieces, 319,561 rows).

Prototype: `d122_decode_r2.py` (functions `tree`, `decode`) in wcp-porting-validation, pr_ml/docs/122_results/graph_r1.
