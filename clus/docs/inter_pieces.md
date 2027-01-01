# Pieces of an event for the interaction network

After the track fit the image points of an event are put into pieces, and a small network says which pieces belong to one interaction. `InterPieces` makes the pieces (`make_pieces`) and the numbers the network reads (`make_values`: 36 per piece, 28 per link). The network does not run here; `ClusteringInteractions` ([interactions.md](interactions.md)) asks it.

pr_ml doc 121 and doc 123. Status: pure functions. No output of any existing job changes.

## Repro

```
build/clus/wcdoctest-clus -tc='inter pieces*'
# against stored events of the Python programs; see the head of clus/test/check_inter_pieces.cxx for the files
check_inter_pieces <geometry.json> <list>
```

## What a piece is

1. A line of the particle graph within one drift volume. A line that crosses a wall gives one piece per volume; of two stretches in one volume the longer one counts.
2. A point that is in no clump of the graph goes to its nearest line, at most 60 mm away.
3. The other points are clumped anew within each volume, 10 mm from point to point. A clump within 10 mm of a line's points joins that line; otherwise it is a piece of its own.
4. The pieces are numbered by the place of their centre (z, then y) and their charge.

Links go to the 24 nearest large pieces of the volume (a line, or at least 1 % of the charge), to the 8 best ones across a shared cathode or anode, to pieces at a shared vertex, and from a shower to what it points back to. `rank` tells how near: a smaller number of links can be taken later without making them again.

## Rules that look odd and must stay

The networks were trained with numbers of Python programs. They have to be the same here.

- **The choice among places at equal distance.** Lines that meet share a point, and image points stand on a lattice, so a point often has two nearest neighbours at exactly the same distance. `Tree` takes the one that `scipy.spatial.cKDTree` takes, by repeating its way of building and searching. With the rule "the first of equal ones" 44 of 48 test events get other pieces.
- This rests on the order that GNU's `std::nth_element` leaves behind. **The C++ standard does not fix it:** with another C++ library the ties can fall otherwise. The unit test "among equally near places the tree takes the one that scipy takes" holds 5,852 such choices of scipy 1.14.1 and fails if the order is another one. Then the pieces can differ from those the networks were trained on: look at `Tree`, do not change the numbers of the test.
- **The sums of charge and place** are added in the order of numpy, because the order of the pieces hangs on their last digit.
- Distances across volumes are taken in y and z only, and no time of a cluster is used: the times are not known at this stage.
- The values `lg_n_*` of kinds that the chain never fills are left out; `leftover_share` is always 0.

## Agreement with the Python programs

| test | result |
|---|---|
| pieces, 48 events of five detectors, 4,975,614 points | every point in the same piece; kind, volume, line, place along the line and charge equal |
| values, 32 events of FD-HD, FD-VD and SBND, 20,549 pieces, 440,141 links | same links and ranks; largest difference of a value 3e-7 |
| the same, 20 more SBND events | equal, largest difference 5e-8 |

Time: 0.01 to 0.14 s for the pieces at the median of a detector, 1 s at most; 0.02 to 0.7 s for the values, 2.7 s at most. Memory of the test program: 0.34 GB at most.

## Known limits

- Graph and image points have to stand in one frame. The Python programs had to find the shift between two files; that is not repeated here.
- The values were not compared for the ProtoDUNEs, only the pieces.
- Speed: two searches ask only for what is needed (is there charge within 6 mm; is there a place nearer than the best one so far). Before that, 74 % of the time went into the first of them.
