# From pieces to interactions: links, bundles, grouping search

`InterPieces` makes the pieces of an event and the numbers a network reads; the network gives each link a score. `InterGroups` holds the steps around that network: the links it is given (`nearest_links`), which pieces may share an interaction by their time (`make_bundles`), and the search that makes one group of pieces per interaction (`make_groups`).

pr_ml doc 121 and doc 123. Status: pure functions; `ClusteringInteractions` ([interactions.md](interactions.md)) calls them. No output of any existing job changes.

## Repro

```
build/clus/wcdoctest-clus -tc='inter *'
# against stored events of the Python programs; see the head of clus/test/check_inter_groups.cxx for the files
check_inter_groups <geometry.json> <list>
```

## The steps

1. **Links.** Of each piece the 12 nearest inside its drift volume and the 8 nearest across a cathode or anode, by the `rank` of `make_values`. Links of rank 0 (shared vertex, pointing) always stay. The networks were trained with these numbers.
2. **Bundles.** A piece takes the time that holds most of its charge. Pieces whose times follow each other by at most 1 us are one bundle. Times come from the clusters: matched flashes on data, or known times. All clusters of one flash count together.
3. **A cluster without a time** is a bundle of its own with all its pieces. It joins nothing outside itself.
4. **Search.** The scores of several networks are averaged as logits; a strictness is taken off, fixed for each detector (SBND 2, FD-HD 0, FD-VD 0.75; not settled for the ProtoDUNEs). Each link weighs by the square root of its smaller piece's charge. The best pair of groups joins first, as long as the drift times of both allow a common one within 10 mm on each side. First inside the volumes, then with the links across.

## Agreement with the Python programs

| test | events | result |
|---|---|---|
| SBND with matched flashes | 20 | links, bundles, times and all five groupings equal |
| FD-HD, FD-VD, SBND, one bundle | 32 | links and all five groupings equal |
| hand-made: about 3 of 10 clusters without a flash | 20 | equal |
| hand-made: far detectors with times cut into several bundles | 24 | equal |

Time for five groupings of one event: 1 ms on SBND with real bundles, 0.3 s on average and 3.4 s at most for an event with all pieces in one bundle.

## Known limits

- A wrong time of a cluster cannot be seen here: its pieces land in the wrong bundle without any sign.
- No far-detector event with several real interactions has been tested; the table of times there is made up.
