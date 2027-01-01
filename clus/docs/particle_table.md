# The particle tree in the clusters' data and in the ROOT file (ParticleTable, ParticleTrees)

pr_ml doc 123 (Xin's O1133), step 17 of the port.  `WireCellClus/ParticleTable.h`, `WireCellRoot/ParticleTrees.h`.

`ParticleTable::store` puts the tree on the grouping as a cloud, default `pf_pieces`, and `load` reads it back.  A row is a piece of charge, and
row i is piece i.

| column | meaning |
|---|---|
| `piece`, `old` | its number; the piece of step 1 that it was cut from |
| `group` | interaction |
| `kind` | 0 part of a track, 1 part of a shower's line, 2 clump |
| `volume`, `line` | drift volume; number of its line in the graph, -1 none |
| `arc0`, `arc1` | from, to along the line (mm) |
| `q` | charge (electrons) |
| `parent`, `link` | the piece it hangs from (-1 the neutrino's start, -2 nothing that was seen) and how (`ParticleTree::Link`) |
| `parent1`, `link1` | the same in the first tree |
| `chain` | 1: two passes with a found start; 0: the fallback without one |

`store` refuses (`ValueError`) a row out of place, a parent that does not exist or belongs to another interaction, an unknown link and a loop, in
either tree.  Nothing is stored then.

**In the ROOT file:** `write_particle_trees` writes `T_particle_tree` (a row per piece, the columns above) and `T_particle_start` (a row per
interaction, the columns of `ia_starts`, see [vertex_finder.md](vertex_finder.md)), and `T_stopping_muons` if [stopping_muons.md](stopping_muons.md) ran.  The two tracking writers (`SbndPrMagnifyTrackingVisitor`,
`PdvdPrMagnifyTrackingVisitor`) call it at their end.  Without the clouds it writes nothing, so a job without the new components keeps its file.

## Repro

```
./build/clus/wcdoctest-clus -tc="particle table*"
./build/root/wcdoctest-root -tc="particle trees*"
```
