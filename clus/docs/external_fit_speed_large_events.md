# Large far-detector events: the fit and the steps before it, faster with the same output

*pr_ml doc 92 O851, 2026-12-25. Record: wcp-porting-validation, pr_ml/docs/121_results/d121_fitspeed_RESULT_r1.md. Earlier round: chain_speed_fit.md.*

Status: **always on, output byte-identical to 8f61a715 in every gate.** No parameter and no setting changes. Some log lines change (see the end).

## Repro

```bash
./build/clus/wcdoctest-clus -tc="fast incomplete cholesky*"   # the factor and the solve against Eigen 3.4.0, bit by bit
./build/clus/wcdoctest-clus -tc="short links*"                # the spanning tree against process_mst_deterministically on all pairs
./build/clus/wcdoctest-clus -tc="shortest path*"              # paths against the whole search
```

## Symptom

A few far-detector events need very long. Large electron showers in FD-HD and FD-VD: 24 to more than 70 minutes in the fit on one slow core, where a normal event needs one or two.

## Root cause

1. **Charge fits that nobody reads.** A cluster of an external graph is fitted again after every round of vertex merges and after the vertex fit, in both passes. Every one of these fits ended with a full dQ/dx fit, but only the charges of the last one are read. One solve with 24,000 points has 31 million matrix entries.
2. **A slow factorization.** Eigen's `IncompleteCholesky` looks for the smallest row of a column by a walk over the whole column every time the column is used.
3. **All pairs of pieces.** `connect_graph_with_reference` and `connect_graph_ctpc_with_reference` measured every pair of pieces of a cluster. 1,200 pieces are 740,000 pairs, for about 1,200 links.
4. **The same points again.** Four of five points in a round of the fit are the same as in an earlier round, and their charge cells were looked for again.
5. **Shower bodies** in the graph builder: distances and groups searched for all points after every cut.

## Why it hid

All of it grows faster than the event, so ordinary events do not show it. The earlier round was profiled on events where one solve takes half a second.

## What changed

| change | where | why the output is the same |
|---|---|---|
| charge fits wait, and are dropped when the cluster is fitted again | `TrackFitting::set_defer_dqdx`, callers in `TaggerCheckNeutrino.cxx` | merges in passes and the vertex modes "keep" and "refit" read positions only; every solve starts from the same constant. The update of shared charge cells stays where it was |
| factorization with the rows sorted once | `FastIncompleteCholesky.h` | the entries are met in the same order; the unit test compares the bits |
| links between pieces, shortest first | `ShortLinks.h`, `connect_graph.cxx`, `connect_graph_ctpc.cxx` | a pair joined by strictly shorter links is in no minimum spanning tree. Where equal lengths leave a choice, all pairs are measured as before |
| cells of a point kept for the event | `TrackFitting::PointMemory` | they depend on the point, the cut lengths and the cluster only; the key is compared bit by bit |
| a path search stops at its destination | `Graphs.cxx` | the predecessors on the way are final when the destination leaves the queue |
| shower bodies | `EgJoin.cxx` | see the comments there |

## A finding in Eigen 3.4.0

`IncompleteCholesky::factorize` does not clear its marker (`col_pattern`) of a row that it drops from a column. A later column adds the product for such a row to the entry at the old place. The factor is then not quite the one of the algorithm. The answers are still right to the tolerance (1e-10), because the iteration checks its own error.

`FastIncompleteCholesky` keeps this behaviour, so that the last digits stay as they are. A corrected factor was tried on eight stored systems of two events (12,600 and 23,900 points):

- With Eigen's first shift of the diagonal (0.001), which six of the eight need also when corrected, the number of iterations stays the same (about 70 and 130). The many iterations come from that shift.
- With a small first shift (1e-7) the larger event needs 4 iterations and a third of the time; the smaller one ends at 0.001 again and gets slower.
- Charges move by up to 1e-5 of a typical charge.

**Not bit-identical, no clear gain, not done.**

## Limits

- `set_defer_dqdx` is off in the mode "sequential" of the merges and in the vertex mode "steiner": their code was not checked for readers of the charge.
- `PointMemory` keeps at most 24 million cells, about 0.4 GB. It is thrown away at the end of the external branch.
- Pieces that never link to the rest still cost all their pairs: each has to be refused.

## Log lines that change

Fewer `dQ_dx_multi_fit` and `DQDX_SOLVE` lines, fewer "stopped before it converged" warnings from fits that nobody reads, other counts in `electron_lifetime`; new: `ctpc_with_reference: ... one tree`.
