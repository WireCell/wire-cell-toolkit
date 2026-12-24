# Smoothing the fitted path: the tie between neighbouring points

*pr_ml doc 110. Design: d110_tie_design_r1.md with its addition. Numbers: records tiestep1_r1c/build, tiestep1_r1d/off, tiestep1_read_r1d.*

Status: **off by default; output equal to the toolkit before when off,** on the 101 standard events (uBooNE 35, SBND 60, ProtoDUNE 6). With it on, results change by design.
In this place of the code 93 stored fits made with it (14 on true tracks, 79 of ProtoDUNE-VD and FD-VD) come back in every branch (record port_tie_r2/gate).

## Repro

```bash
./build/clus/wcdoctest-clus -tc="doc 110 tie*"      # 15 cases
# off = unchanged: wcp-porting-validation, pr_ml/docs/117_results, records port_tie_r1/gate and port_tie_r2/gate (launchers scripts/run_d117_port_tie_r1.sh, _r2.sh)
```

## What it is for

The trajectory fit solves every point of the path alone. Neighbours scatter independently, and the path zig-zags. The option solves the
inner points of one segment together, with a cost for a bend of the path.

## The options (track-fitting parameters)

| option | default | meaning |
|---|---|---|
| `traj_tie_len_2nd` | 0 = off | a length L in mm. Waves of the path shorter than about 6 L are taken out. Our studies use 12 |
| `traj_tie_bend` | 10 degrees | read only when L is above 0. Below this bend of the path (over 30 mm on either side) the tie is full; above twice this it is off, so a real scatter keeps its corner |

No detector's configuration sets them. In a job they stand beside the other parameters of the track fit:

```json
{"traj_tie_len_2nd": 12}
```

## What is solved

    sum over points ( u^T A u - 2 b^T u )   +   L^4 * sum over points ( g * B^T S B )

- u: the shift of a point from its start. A and b: the point's own data, with the weights of `fit_point`.
- B: the bend of the path at a point, from the spacing of the starting path. g: 1 on a straight stretch, 0 at a real bend.
- S: the mean shape of the data matrices along the chain. The data hold a point more tightly along the drift than across the wires. With S
  the length L means the same in every direction, for every charge and on every detector.

**Where it acts:** in the second pass of `multi_trajectory_fit` only. The first pass, the third pass and `fit_point` are not touched.

**What stays as it was:**
- a free vertex and a point outside the detector: the chain ends before it;
- a chain with fewer than 5 points to solve, and one whose system cannot be solved;
- a chain is cut where the face changes and where two neighbours are more than 30 mm apart.

**A held vertex** (`flag_fix`) and a point without data do not move, but they count as neighbours.

Each cell is read with the wires of its own face. A cell of another drift volume is left out.

After the smoothing the usual checks of the path (`examine_segment_trajectory`) run as before and can put a point back.

## Where to look in the code

| file | what |
|---|---|
| `clus/inc/WireCellClus/TrajectoryTie.h`, `clus/src/TrajectoryTie.cxx` | the equations; no detector objects |
| `clus/src/TrackFitting.cxx`, `fit_point_normal` | the rows of `fit_point` as equations. A copy: a change of the weights in `fit_point` has to be made here too |
| `clus/src/TrackFitting.cxx`, `multi_trajectory_fit` | the call |
| `clus/test/doctest_trajectory_tie.cxx` | 15 cases, with numbers worked out by hand |

`TrackFitting.h` changes, and sources of the Root package include it: **build and install Clus and Root together.**

## Log lines

At debug level, with the option on only: `TRAJTIE`, one line per call (how many points were solved, moved and put back), and `TIEDIAG`, one
line for each point that moved by more than 20 mm. They read only.

## Measured with L = 12 mm

199 simulated development events on graphs made by a network; these events also helped to choose L.

| | against no smoothing |
|---|---|
| direction over 20 mm in the middle of a track | 52.0 +- 1.3 % better |
| direction over 20 mm at fitted vertices | 1.08 +- 0.31 degrees better |
| distance at true bends above 10 degrees | -0.11 +- 0.06 mm, no harm seen |
| distance of the charge per length from the true one | +0.008 +- 0.001, a little worse; the limit set before was 0.02 |
| time per event, median | 0.000 +- 0.055, no change seen |

**Not shown:** close parallel tracks and the start of electron trunks. There were too few of them on most detectors to say anything.
