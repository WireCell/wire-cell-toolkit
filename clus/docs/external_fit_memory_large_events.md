# Large far-detector events: the fit with half the memory, same output

*pr_ml doc 92 O936, 2026-12-28. Record: wcp-porting-validation, pr_ml/docs/121_results/fitmem_r1. The round before, on time: external_fit_speed_large_events.md.*

Status: **always on, output byte-identical to 30d9705d in every gate.** No parameter and no setting changes.

## Repro

```bash
./build/clus/wcdoctest-clus -tc="normal matrix*"              # the matrix of the charge fit against Eigen's expression, bit by bit
./build/clus/wcdoctest-clus -tc="fast incomplete cholesky*"   # the factor and the solve against Eigen 3.4.0, bit by bit
./build/clus/wcdoctest-clus -tc="graph store*"                # graphs given and taken against plain copies, in every order
```

## Symptom

A few FD-HD events with one very large cluster need 36 to 43 GB in the fit step (30 of 42,516 events are above 16 GB; none in FD-VD or SBND). A job with 16 GB per event loses them.

## Root cause

One cluster of the largest events has 73,000 fitted points. The matrix of its charge fit holds 295 million entries, 3.4 GB per copy, and several copies stood side by side:

1. **While the matrix is made:** Eigen's expression `L1*R1 + L2*R2 + L3*R3 + F^T*F` keeps the products, their partial sums and the result, four to five times the matrix.
2. **In the solver:** one copy to store missing diagonal entries (none is missing in practice), one more without a word, because Eigen's solver hands over an `Eigen::Ref` and the preconditioner asked for a plain matrix, one for the permuted matrix, two to three for the ordering.
3. **In the graph store:** `boost::adjacency_list` has a copy constructor and no move. `give_graph(name, std::move(g))` and `take_graph` copied the graph, 3 GB for the largest cluster.

## Why it hid

All of it grows with the square of the points in one cluster. An ordinary event needs 1 to 2 GB, most of it for other things. The copies in 2 and 3 are not visible in the code: both places look like a hand-over.

## Fix

| change | where | why the output is the same |
|---|---|---|
| the matrix is made column by column, only the result stands | `NormalMatrix.h` | every product adds its terms in Eigen's order, and the four are added in the same order |
| a copy of the matrix only if a diagonal entry is missing | `TrackFitting::spd_cg_ic_solve` | a stored 0 changes no value |
| preconditioner takes the solver's reference; the ordering sees places only, one byte per value; the lower triangle is made directly | `FastIncompleteCholesky.h` | same ordering routine on the same places; rows of a column sorted as before |
| graphs are moved by swapping boost's two containers | `Facade_Mixins.cxx` | both containers hand over their nodes: every order and every edge iterator stays |
| lists that are not read again are given back | `TrackFitting::dqdx_multi_solve` | |

**Two things to know**

- `give_graph` now leaves the given graph empty. Use the reference it returns (`SteinerGrapher.cxx` did not, in a log line).
- `m_edges` and `m_vertices` of `boost::adjacency_list` are public but not a documented interface; looked at in boost 1.85. After a change of the boost version run the test "graph store*" first. A property of the graph as a whole would not be carried; a `static_assert` refuses such a type.

## Verification

- Unit tests of 16 packages pass.
- 199 reference events of five detectors, whole chain: 276,304 items, 0 events differ from 30d9705d, and 0 from the stored reference fits.
- 101 standard events (uBooNE 35, ProtoDUNE 6, SBND 60) with the detectors' own settings: every output equal.
- Five large far-detector events: 0 differ. Resident memory of FD-VD numu_b50007_e4 7.8 to 4.6 GB, FD-VD nc_b50016_e1 7.5 to 4.7 GB; the other three peak in an earlier step and fall by 0 to 1.1 GB.
- Two largest FD-HD events of the production, with the test build this change was made from: highest in use 32.0 to 15.9 GB and 37.5 to 18.4 GB, output equal. The change of `take_graph` came after that test build; the two were not run again with it.
- Time: unchanged (CPU of the 199 events 3,196 and 3,155 s).
