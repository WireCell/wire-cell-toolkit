# SBND effective detector boundary for the taggers (`curved_fv`)

For Haiwang and the SBND Wire-Cell group. ai-helper issue 50; the plan is
`issues/50-sbnd-effective-boundary/plan.md`. The surface was made with
`sbnd-boundary-edgefit/make_boundary_3d.py`. Written 2026-11-17 and checked on 2026-11-18 against the
plan of that day (commit `777b0e3`): see "Differences from the plan". The cushion was chosen from 0,
1 and 2 cm on 2026-11-18 (see "Cushion study").

Changed on 2026-11-29 for the pull request (branch `sbnd-effective-boundary-fv`, on master
`f604f815`):

- The default volume is the AND of two `PolyFiducial` stacks, `curved_fv_form='poly'` (named
  `'slabs'` before). The closed triangle mesh is an option, `curved_fv_form='trianglemesh'`.
- The mesh component is `TriangleMeshFiducial` (named `WallMeshFiducial` before; the code is the
  same).
- The measured tables are in wire-cell-data (`sbnd/sbnd-effective-boundary-d50-v1.json`), not in
  `cfg/`.

Changed on 2026-11-30: `curved_fv` is ON by default, with `curved_fv_profile='d50_intersect'` (the
intersection of the data and the MC surface), the 1 cm cushion and the `'poly'` form.
`curved_fv=false` gives the box, with a compiled configuration byte-identical to master.

The studies below used `d50` (the surface of the job's own sample), not `d50_intersect`. They name
the form they used: G3 "first look", G2 / G3 on the plan's samples, and the
TGM performance used `'poly'`; the cushion study used `'trianglemesh'`.

## What it is

The cosmic taggers test a box, `BoxFiducial:sbnd_pr_fv`. The MicroBooNE cosmic rejection
(arXiv 2101.05076, sec. V.A) tests the **effective boundary** instead: the surface where
reconstructed charge stops. This change adds that option for SBND.

- **On by default** (`d50_intersect`, 1 cm cushion, `'poly'`). With `curved_fv=false`, every
  compiled configuration is byte-identical to master.
- **The surface is 3D.** The y walls depend on (x, z), the z walls on (x, y), the anode walls on
  (y, z), on a 10 cm grid.
- **Two forms of the volume** (`curved_fv_form`):
  - `'poly'` (the default): the prototype's `ToyFiducial` polygons, a `CompositeFiducial{and}` of
    two `PolyFiducial` stacks (50 X-Y slabs along z, 40 Z-X slabs along y). Existing components
    only. Each wall is a step function of 10 cm along its slab axis.
  - `'trianglemesh'`: one closed triangle mesh, made by a new component `TriangleMeshFiducial`
    (`aux/src/TriangleMeshFiducial.cxx`) from the six measured walls. The walls share the vertices
    of their edges and corners, and a y or z wall is one sheet across the cathode, so the surface
    has no hole and no step. Every measured knot is a vertex.
  - The two forms are near: see "The closed mesh".
- **Where the numbers are.** The measured tables are configuration data in wire-cell-data:
  `sbnd/sbnd-effective-boundary-d50-v1.json` (with `.md`: sample and method).
  `curved_fiducial_profiles.jsonnet` gives them their names. Jsonnet reads the file only when a
  measured profile is used. With the knob off, or with `flat` or `wires`, wire-cell-data is not
  needed.
- **The surface is measured, with no space-charge correction**, in the frame the taggers test.
  There is one surface for data (`x_t0cor, y_cor, z_cor`) and one for MC (`x_t0cor, y, z`).

## How to use it

```
# the default: the intersection of the data and the MC surface + 1 cm, as PolyFiducial
# (wire-cell-data with sbnd/sbnd-effective-boundary-d50-v1.json in WIRECELL_PATH)
wire-cell ... -c pgrapher/experiment/sbnd/wct-pr.jsonnet

# the box, as before this option (byte-identical configuration)
wire-cell ... -c pgrapher/experiment/sbnd/wct-pr.jsonnet --tla-code curved_fv=false

# the measured surface of the job's own sample (data surface for data, MC surface for MC)
wire-cell ... -c pgrapher/experiment/sbnd/wct-pr.jsonnet --tla-str curved_fv_profile=d50

# the flat walls = the box (a plumbing test: same results as the box)
wire-cell ... -c pgrapher/experiment/sbnd/wct-pr.jsonnet --tla-str curved_fv_profile=flat

# the default surface as one closed triangle mesh
wire-cell ... -c pgrapher/experiment/sbnd/wct-pr.jsonnet --tla-str curved_fv_form=trianglemesh
```

| knob (`clus.jsonnet` `pr()`) | default | meaning |
|---|---|---|
| `curved_fv` | `true` | `true`: the taggers get the effective volume in place of the box. `false`: the box |
| `curved_fv_profile` | `'d50_intersect'` | `'flat'`: the walls of the box. `'d50'`: the measured surface of the job's reality (data surface for data, MC surface for MC). `'d50_data'`, `'d50_mc'`, `'d50_intersect'`: the data surface, the MC surface, or their intersection, in every job. `'wires'`: the wire bounding box (with the cushion: a box that many cm inside the wires) |
| `curved_fv_cushion` | `null` (= 1 cm) | moves every wall of a measured profile inward |
| `curved_fv_margin_y`, `curved_fv_margin_z` | `null` | the y / z entries of `fv_tolerance` while the knob is on. `null`: the `tgm_fv_*` margins, no change |
| `curved_fv_form` | `'poly'` | `'poly'`: the two `PolyFiducial` stacks, AND-ed. `'trianglemesh'`: one closed triangle mesh (`TriangleMeshFiducial`) |

- The same six arguments are TLAs of `wct-pr.jsonnet` and `wct-pr-perevt.jsonnet`, and function
  arguments of `wcls-img-clus-matching-pr-lib.jsonnet`. They go through `sbnd-pr-stage.jsonnet`.
- A measured profile has one surface per reality. `d50` has a `data` and a `sim` surface, and
  `pr()` takes the one of the job's reality. A profile with no surface for the job's reality stops
  at compile time with a clear error.
- The compiled configuration grows from 0.27 MB to 1.08 MB with `d50` in the `'poly'` form (the
  polygons), to 0.51 MB in the `'trianglemesh'` form (the tables). The step-2 CPU time does not change
  (see the checks).

## What changes when it is on

Every consumer of `sbnd_pr_fv` switches at once. The tolerance vector (`fv_tolerance`, x 2.5 /
y 3 / z 5 downstream, 3 upstream, cm) stays as it is.

| consumer | switches |
|---|---|
| `TaggerCheckTGM` (end points, chord midpoints, neutrino-candidate apex) | yes |
| `TaggerCheckFC` | yes |
| `TaggerCheckSTM` containment gate (`stm_consistent_fv`) | yes |
| `TaggerCheckNeutrino`: `match_isFC`, cosmic tagger, nue / single-photon boundary variables (`*_consistent_fv`) | yes |
| FiducialUtils volume (`fiducial=dv`): STM internal tests, vertex finder, dead-volume and signal-processing walks | no |
| `FV_*` metadata (clustering stages, Q/L matching) | no |
| truth labeler box (`all-overall-fv`) | no |

## The closed mesh (`TriangleMeshFiducial`, `curved_fv_form='trianglemesh'`)

The profile gives each of the six walls on a grid of knots (10 cm): the x walls as x(y, z), the y
walls as y(x, z), the z walls as z(x, y). `TriangleMeshFiducial` makes one closed triangle mesh from them:

1. Take a grid of nodes: the knots on every axis, plus one line beyond each end. The nodes on the
   outside of that grid lie on six faces, and each face is a grid of quads.
2. Move each of these nodes into the volume: put each coordinate in turn between its two walls,
   until nothing moves. A face node goes to its wall at the knots (the measured value), an edge
   node goes to the edge where two walls meet, a corner node to the corner. Between knots a wall
   is bilinear; beyond the last knot it is constant (the rule of the polygon corners before).
3. Two triangles per quad, with the normal out. The faces share the nodes of their edges, so every
   edge of the mesh is in exactly two triangles: no border, no hole.
4. A point is inside if a ray from it along +x crosses the mesh an odd number of times. A point
   exactly on a triangle edge (seen along x) is decided as if moved by (eps, eps^2) in (y, z), and
   the edge function is computed from the lower end of the edge, so a crossing is never counted
   twice or missed. A grid of 5 cm cells in (y, z) gives the triangles to try.

The cushion moves the walls of each axis before step 2. Configuration stops with an error if an
edge is not in two triangles, if a triangle with an area points in (the walls fold over), or if
the two walls of an axis cross (a cushion that is too large).

Checks of the component:

- `aux/test/doctest_trianglemeshfiducial.cxx` (4 cases, 21 assertions, all pass; `-Werror -Wall
  -pedantic`: built and run with gcc 12 against 0.38.0, clang 14 syntax check clean): flat walls with 2 and 7 knots = the box on 20,000 random
  points and on 125 points exactly on the walls, edges, corners and knot lines (a point on a low
  wall is inside, on a high wall outside, as `PolyFiducial`); the per-axis cushion; bumpy walls
  with a 1.3 cm step at x = 0 and an 8 cm dent at a corner = the bilinear walls on 20,000+ points
  away from the surface, and no hole along lines across the cathode; bad input is refused.
- The C++ result equals the Python mirror (`MeshFV` in `sbnd-boundary-edgefit/make_boundary_3d.py`)
  on 202,000 points (near the surface, over the whole detector, and exactly on the knot lines) for
  the data and the MC surface at cushion 0, 1 and 2 cm: 0 differences. The flat mesh = the box
  (`BoxFiducial:sbnd_pr_fv`) on all of them. 202,000 points take 0.45 s, set-up included.
- G1 again: with the knob off the 14 compiled SBND configurations are byte-identical to the release.
- The mesh against the `'poly'` form: within 3 cm of the surface they differ for 0.7 % of points,
  all within 1.4 cm of the surface (the polygons are steps of 10 cm along one axis). Wall by wall
  (1 cm cushion, away from the 10 cm rim): mean difference 0.03 to 0.06 cm, more than 1 cm on at most
  0.4 % of the area of a wall, 2.1 cm at most (data, top wall).
- A local Wire-Cell step 2 (production settings) on 10 MC events: flat mesh = box in 10/10 events;
  the mesh at 1 cm gives the same output as the `'poly'` form at 1 cm on these events.

## Three volumes: data, MC, and their intersection

Besides `d50`, there are three profiles that do not follow the job's reality. Each has a `data` and
a `sim` entry, so it works in both kinds of job:

| `curved_fv_profile` | data job | MC job |
|---|---|---|
| `d50` | data surface | MC surface |
| `d50_data` | data surface | data surface, moved into the MC frame |
| `d50_mc` | MC surface, moved into the data frame | MC surface |
| `d50_intersect` | intersection of the two, data frame | intersection of the two, MC frame |

- **Frames.** The data frame (`y_cor`, `z_cor`) is the MC frame with each TPC moved by its position
  offset (dy, dz): East (-0.11, +0.67), West (+0.11, -0.67) cm. A surface used in the other frame is
  moved by it, each TPC rigidly, and sampled again at the same knots.
- **Intersection.** At every knot, the inner of the two walls (the larger low wall, the smaller high
  wall); then one closed mesh as for any profile. Between knots it is at most 1 cm further inside than
  the exact intersection (where the two surfaces cross between knots), never outside it. The exact
  intersection is also possible with configuration only: a `CompositeFiducial{and}` of the two
  volumes.
- **What the intersection takes** (data frame): the MC wall at most knots of the z walls (the MC dent
  near the cathode) and of the anodes, the data wall at the bottom (99 % of the knots), about half and
  half at the top. Volume with no cushion: data surface 80.22 m3, MC surface 80.03 m3, intersection
  79.74 m3.
- **Storage.** wire-cell-data holds `d50_data`, `d50_mc` and `d50_intersect`. `d50` is not stored:
  `curved_fiducial_profiles.jsonnet` takes `d50_data.data` for data and `d50_mc.sim` for sim (the
  config test checks this).
- **Checks.** G1 (14 configurations) is still byte-identical; the config test checks all eight entries; every profile compiles for data and MC
  jobs; the C++ volume equals the Python mirror on 202,000 points for all six new entries; the
  intersection differs from "inside both surfaces" on 0.12 % of near-surface points, all within 1 cm
  of a surface.
- Made by `sbnd-boundary-edgefit/make_boundary_3d.py` (`profile_set`, written by `wcdata`); picture
  `boundary3d/fv_sets/three_volumes.png`. The tagger runs of the cushion study used `d50` only.

## The measured surface, `d50.data`

It is the 3D form of the black line of the X-Z density maps of the boundary study
(`sbnd-boundary-edgefit` `sce_boundary_hull/density_lowz.png`, row "No correction (apparent)").

- **Sample:** beam-off data, `WCLocal` fg1 `beam-off-train` (odd runs 18253-18591): 27,073 events,
  231,038 clusters, 802 M space points, from the step-1 `qlpctree.tar.gz`.
- **Points:** all 3D points of clusters that are matched to a flash with `lm_flag = 0`, have
  at least 50 points and a bounding-box diagonal of at least 30 cm, and have less than 2 % of their
  points outside the drift range of their TPC. Anode faces use only clusters with T0 >= -175 us
  (the anode end of the drift is in the readout window).
- **Edge:** per 10 cm x 10 cm cell of a face, the profile along the normal in 0.6 cm bins, divided
  by its plateau (mean density 12 to 25 cm inside the wall). The edge is the first 50 % crossing
  from the outside.
- **Noise control:** the point density comes in track clumps, so a cell is used only if its two
  half samples (even / odd events) agree within 1 cm. Else the 20 cm parent cell is used (same
  test), else the median of the cells around it. Single-cell spikes above 1 cm are removed.
  There is no smoothing.

Inset of the surface from the nominal walls (z = 0 / 501, y = -200 / +200, |x| = 202.05), in cm:

| face | cells used as measured | statistical error | mean | min | max |
|---|---|---|---|---|---|
| upstream z | 1360 / 1600 | 0.13 | 0.62 | -0.80 | 5.20 |
| downstream z | 1387 / 1600 | 0.11 | 0.75 | -0.69 | 10.40 |
| low y (bottom) | 1529 / 2000 | 0.17 | 1.37 | 0.39 | 4.67 |
| high y (top) | 1825 / 2000 | 0.11 | 0.44 | -0.19 | 5.65 |
| East anode | 1814 / 2000 | 0.19 | 0.43 | -0.24 | 2.62 |
| West anode | 1817 / 2000 | 0.16 | 0.46 | -0.19 | 1.77 |

What the surface shows:

- **The effect is small in SBND.** On most of each face the charge edge is 0.4 to 1.4 cm inside
  the nominal wall, which is about where the box wall is (the box is 1 cm inside the wire
  bounding box).
- **The two TPCs differ by the data position offset.** In this frame the East TPC is at z + 0.67 cm
  and the West TPC at z - 0.67 cm, so the z walls have a 1.3 cm step at the cathode.
- **The inset grows toward the cathode** on the bottom face (up to 4.7 cm) and on the z faces (up
  to 5 cm upstream).
- **Local features, the same in both half samples and in the held-out sample:**
  - downstream face, East TPC, y > 150 cm, near the cathode: up to 10 cm;
  - top face, East TPC, a narrow band at z = 245 cm (the middle of the detector) and one at
    z = 65 cm: up to 5.6 cm.
- The cathode side of each TPC was measured too (it shows the CPA frame tubes), but it is not in
  the fiducial: the volume is continuous across the cathode, as the box is.

### The MC surface, `d50.sim`

Same method, same code (`make_boundary_3d.py --reality sim`), on MC.

- **Sample:** the official Gen2 BNB CV MC with CORSIKA cosmics (SAM
  `aurora_SBND2026A_gen2_BNBLight_prodgenie_corsika_proton_rockbox0p1_sbnd_CV_v10_14_02_03`), FNAL
  production fg1 `mc-cv`, step-1 `qlpctree.tar.gz` (the chain of the data sample).
  - Build: pairs 0 to 1999 of `fg1/lists/pairs-mc-cv.tsv`: 26,528 events, 227,074 clusters, 739 M
    points. Pairs 0 to 989 are the r7 / r8 files.
  - Held-out: pairs 2000 to 3999: 26,545 events. No file is in the two sets.
  - This sample is the evaluation MC of the production page. The two lists are
    `sbnd-boundary-edgefit/mc_grid/boundary_mc_{train,eval}.txt`.
- **Frame:** `x_t0cor, y, z`. MC has no position offset; its tars have no `y_cor` / `z_cor`.

Inset from the nominal walls, cm:

| face | cells used as measured | statistical error | mean | min | max |
|---|---|---|---|---|---|
| upstream z | 1303 / 1600 | 0.17 | 1.65 | -0.33 | 4.92 |
| downstream z | 1297 / 1600 | 0.11 | 1.51 | -0.29 | 4.87 |
| low y (bottom) | 1622 / 2000 | 0.12 | 0.40 | 0.02 | 1.69 |
| high y (top) | 1772 / 2000 | 0.17 | 0.35 | -0.22 | 3.73 |
| East anode | 1619 / 2000 | 0.19 | 0.76 | -0.21 | 3.13 |
| West anode | 1578 / 2000 | 0.20 | 0.69 | -0.02 | 3.51 |

- **The z walls have a large oval dent near the cathode.** More than 2.5 cm for x = -65 to +105 cm
  and |y| < 175 cm, 4.9 cm at the centre. Away from it (|x| > 100 cm) the inset is 0.4 to 0.7 cm.
- **That dent is the simulated space charge.** The inset of each z-wall cell follows the
  displacement map that the simulation applies (true to apparent, z component at the wall):
  correlation 0.96 to 0.99, slope 0.81 to 1.00, rms of the remainder 0.17 to 0.30 cm. This is the
  cross-check of plan sec. 1.2.
- **The y walls are flat** (0.3 to 0.5 cm). They do not follow the y component of that map, which
  gives 1.3 to 2.0 cm on average (slope -0.02 to 0.08). The cause was not found here.
- **The cathode has no frame and no shift.** The region with no charge is 1.6 cm wide everywhere
  (1.2 to 2.3 cm), centred at x = 0.0 cm.
- The narrow band on the top wall of the East TPC at z = 65 cm is in MC too (2.4 cm; data 2.1 cm).
  So it is not a data defect.

### G5: the data surface against the MC surface

Mean inset from the nominal wall, cm: data | MC | data - MC.

| wall | TPC | anode half (\|x\| > 100 cm) | cathode half (\|x\| < 100 cm) |
|---|---|---|---|
| upstream | East | 1.01 \| 0.68 \| +0.33 | 1.26 \| 2.27 \| -1.01 |
| upstream | West | 0.02 \| 0.74 \| -0.72 | 0.18 \| 2.93 \| -2.75 |
| downstream | East | -0.16 \| 0.43 \| -0.59 | 1.67 \| 2.23 \| -0.56 |
| downstream | West | 0.58 \| 0.48 \| +0.10 | 0.93 \| 2.91 \| -1.98 |
| bottom | East | 0.96 \| 0.35 \| +0.61 | 1.70 \| 0.30 \| +1.39 |
| bottom | West | 1.15 \| 0.39 \| +0.76 | 1.66 \| 0.55 \| +1.12 |
| top | East | 0.56 \| 0.39 \| +0.17 | 0.84 \| 0.38 \| +0.46 |
| top | West | 0.11 \| 0.25 \| -0.14 | 0.25 \| 0.39 \| -0.14 |

Anodes: data 0.43 / 0.46, MC 0.76 / 0.69. Cathode side: data 1.46 / 1.84, MC 0.84 / 0.83.

What the differences are:

- **z walls, cathode half: MC is 1 to 2.8 cm deeper than data.** The MC dent is the simulated
  space charge (above). The data have a dent of the same kind, but it is much smaller (0.2 to
  1.5 cm). So the simulation moves charge at the z walls more than the detector does. This is at
  the upstream wall, where validation level 3 looks.
- **z walls, anode half: the data frame.** The data East TPC is at z + 0.67 cm and the West TPC at
  z - 0.67 cm. That gives +0.33 / -0.72 upstream and -0.59 / +0.10 downstream.
- **Bottom wall: data are 0.6 to 1.4 cm deeper than MC**, most near the cathode (the DENT region).
- **Local data features that MC does not have:** the 10 cm region on the downstream wall (East
  TPC, y > 150 cm), the band on the top wall at z = 245 cm, the cathode frame.
- Not explained here: why the MC y walls are flat, and why the data bottom wall is 0.6 cm deeper
  than MC in the anode half too.

### The cathode DENT region of the data (plan sec. 5.3 level 1, sec. 7)

The plan asks to mark the DENT region on the data plots, so its place and size are on record. The
plot and the numbers are `sbnd-boundary-edgefit` `boundary3d/train/plots_dent/cathode_dent.png`
and `cathode_dent.txt`. "DENT region" is read here as the two things the data show near the cathode:

1. **A region with no reconstructed charge at the cathode.** Per 10 cm (y, z) cell, the East TPC
   charge stops at x = -1.11 cm and the West TPC charge at x = +1.67 cm (medians).
   - Width in x: median 2.8 cm; 5 % to 95 % of the cells: 1.9 to 6.7 cm; maximum 12.3 cm.
   - It is wider on the cathode frame: rows y = -105, 0, +105 cm and columns z = 120, 250, 380 cm
     (median 4 to 8 cm). Away from the frame: 2.6 cm (1.9 to 3.9 cm).
   - Its centre is at x = +0.25 cm (median) and moves with z: -0.1 cm for z < 125 cm, +0.6 cm for
     z > 375 cm.
   - The held-out sample gives the same map (centre within 1 cm in 94 % of the cells).
2. **Deeper outer walls near the cathode.** The mean inset rises toward the cathode: bottom wall
   from 1.0 to 2.7 cm (East) and 1.2 to 2.2 cm (West), for |x| < 50 to 60 cm; downstream wall, East
   TPC, from -0.2 to 3.1 cm, for |x| < 90 cm; upstream wall, East TPC, from 1.0 to 1.7 cm.

`d50` has item 2 (the walls). It does not have item 1: the volume is continuous across the cathode,
which is option (a) of plan sec. 7. In a test of 400,000 points with |x| < 3 cm, all points more
than 15 cm from the y and z walls are inside the volume. If option (b) is wanted later, the x limits
per cell are in `surface.npz` (`cE|final`, `cW|final`).

## Checks

The gate names are those of the plan (sec. 5.2).

| check | result |
|---|---|
| **G1** byte identity | 14 compiled configurations are identical (`cmp`) to master, with the knob absent and with `curved_fv=false`: `wct-pr` sim/data x split/snap/default/original, `wct-pr-perevt` sim/data, the 1-step lib sim/data x reco1/hits |
| **G2** plumbing, `flat` against off | 600 held-out beam-off events (12 tars, 31,235 clusters): **0 events differ** in any branch of any tree of `tracking-pr.root` (15 trees, about 3,760 branches per event). The plan's samples (276 events, data and MC, see "G2 and G3 on the plan's samples"): **0 events differ** |
| doctests | `aux/test/doctest_fiducials.cxx` (4 new cases) and `clus/test/doctest_fiducial_tolerance_polygon.cxx` (2 cases) pass against the 0.38.0 libraries, with the release flags (`-Werror -Wall -pedantic`) |
| jsonnet test | `cfg/test/test-sbnd-curved-fiducial.jsonnet`: `flat` is the box; every profile gives contiguous slabs of simple counter-clockwise polygons near the walls. It fails on a wrong box constant and on knots that are not ascending |
| jsonnet = C++ = Python | The compiled polygons are equal to those of the Python mirror (`make_boundary_3d.CurvedFV`) to 0 cm. `PolyFiducial` + `CompositeFiducial` on the compiled JSON and the mirror agree on all of 600,000 test points, for `flat`, `d50` + 1 cm and `d50` + 0 cm |
| held-out surface | The surface made from `beam-off-eval` (22,894 events) agrees with this one: mean difference 0.00 to 0.05 cm per face, rms 0.26 to 0.39 cm, 97.0 to 99.6 % of the 10 cm cells within 1 cm |
| selection | Cathode-crossing events only: the surface moves by 0.00 to 0.03 cm (median). Clusters fully in the readout window only: 0.06 cm or less |
| MC entry | With `d50.sim` in the profile file: the jsonnet test passes for the two entries; `wct-pr.jsonnet` and `wct-pr-perevt.jsonnet` compile for `reality=sim` with `d50`; G1 was done again (14 configurations identical); the compiled polygons are equal to the Python mirror (6e-14 cm) for `sim` and for `data` |
| held-out MC surface | The surface made from the held-out MC files agrees with `d50.sim`: mean difference -0.02 to +0.01 cm per face, rms 0.23 to 0.38 cm, 98.1 to 99.6 % of the 10 cm cells within 1 cm |
| old plot | The all-y X-Z line at z = 0, moved to the raw frame, agrees with the r7 line of `density_lowz.png`: mean -0.12 cm, rms 0.62 cm |
| this branch (2026-11-29) | G1 against master `f604f815`: 14 configurations identical, with no wire-cell-data in the path. Knob on: 24 compiled configurations (data and sim x `flat`, `wires`, `d50`, `d50_data`, `d50_mc`, `d50_intersect` x both forms) are equal to those of the earlier branch, apart from the component name. C++ on 202,000 points: `TriangleMeshFiducial` = the earlier `WallMeshFiducial` for all 9 measured entries (0 differences); `flat` = the box in both forms. The config test also checks that `'poly'` is the default and that `d50` = `d50_data.data` / `d50_mc.sim` |
| on by default (2026-11-30) | 14 configurations: with `curved_fv=false` identical to master; with no knob given identical to the previous commit with `curved_fv=true curved_fv_profile=d50_intersect` (a `CompositeFiducial` of two `PolyFiducial`). With no wire-cell-data in the path the default stops at compile time; `curved_fv=false` compiles. The G1 row above is from before this change (then the knob was off by default) |

### G4: boundary quality on held-out data

**Where the box is blind.** On each 10 cm cell of the outer faces, compare the charge edge of the
held-out sample with the tagger threshold (wall + margin). If the edge is deeper than the
threshold, a track that leaves there is not seen as leaving.

| | box + margins | `d50` + 1 cm + margins |
|---|---|---|
| blind cells, of 11,200 | 68 (0.61 %): downstream 26, bottom 22, top 18, upstream 2 | 0 |
| depth of real charge that is treated as outside, 5 % to 95 % of the cells | bottom 0.8 to 2.9 cm, downstream 3.0 to 6.2 cm | bottom 3.2 to 4.6 cm, downstream 5.5 to 6.5 cm |

**Track-end census.** 7,665 held-out events (every third `beam-off-eval` tar): the two ends of
14,635 clusters that are longer than 100 cm, matched to a flash, and fully in the readout window.
An exit end is an end whose track direction leaves the wire bounding box within 10 cm (22,536
ends). The miss rate is the fraction of exit ends that the six-probe tagger test calls contained.
It was computed with the Python mirror.

| boundary | miss, all | x walls | y walls | z walls | y, z walls, cathode half | y, z walls, anode half | ends far from an exit that are called outside | clusters >= 2 m with both ends outside |
|---|---|---|---|---|---|---|---|---|
| box | 2.91 % | 3.42 % | 3.09 % | 1.59 % | 4.29 % | 1.11 % | 8.99 % | 7551 |
| `d50` + 0 cm | 2.27 % | 4.52 % | 1.56 % | 1.67 % | 2.01 % | 1.12 % | 9.19 % | 7721 |
| `d50` + 0.5 cm | 1.72 % | 3.37 % | 1.23 % | 1.18 % | 1.56 % | 0.85 % | 10.09 % | 7877 |
| **`d50` + 1 cm** | **1.38 %** | 2.67 % | 0.99 % | 0.95 % | 1.26 % | 0.67 % | 11.03 % | 8010 |
| `d50` + 2 cm | 0.64 % | 1.12 % | 0.48 % | 0.54 % | 0.60 % | 0.37 % | 13.05 % | 8267 |

- The statistical error of a miss rate is 0.1 % (all) to 0.3 % (x walls).
- **The box misses most in the cathode half** (4.29 % against 1.11 %). The surface removes that
  imbalance at every cushion.
- **`d50` + 1 cm passes G4 at every wall.** It recovers 346 exit ends that the box misses (bottom
  188, top 93, anodes 40, z walls 25) and loses none. Long clusters with both ends outside go from
  7551 to 8010 (+460, -1).
- **`d50` + 0 cm is not better at the anodes** (4.52 % against 3.42 %): the measured anode edge is
  0.55 cm outside the box wall. It recovers 238 exit ends and loses 94.
- The price of a cushion is the column "called outside": the volume is smaller, so more ends that
  do not point at a wall are called outside (8.99 % -> 11.03 % at 1 cm).
- So `curved_fv_cushion` defaults to **1 cm**. It is also the inset the box has from the wire
  bounding box. The operating point was chosen with the real taggers: 1 cm (see "Cushion study").
- **Statistics (plan sec. 1.2).** Each (TPC, y or z wall, 50 cm bin of |x|) has 197 to 1045 exit
  ends; each anode has 2600. No bin is below the limit of 20.
- **Long-track TGM count, real tagger.** In the 600-event job below, the 7 clusters that get a TGM
  tag are 213 to 423 cm long. No cluster of any length loses a TGM tag.

**The same census on MC.** 26,546 held-out MC events: 44,090 long clusters, 60,686 exit ends.

| boundary | miss, all | x walls | y walls | z walls | y, z walls, cathode half | y, z walls, anode half | ends far from an exit that are called outside | clusters >= 2 m with both ends outside |
|---|---|---|---|---|---|---|---|---|
| box | 2.57 % | 3.45 % | 1.12 % | 5.43 % | 3.47 % | 0.99 % | 3.81 % | 18887 |
| `d50.sim` + 0 cm | 1.83 % | 3.92 % | 1.24 % | 1.07 % | 1.31 % | 1.07 % | 4.16 % | 19298 |
| `d50.sim` + 0.5 cm | 1.45 % | 3.03 % | 1.01 % | 0.85 % | 1.06 % | 0.86 % | 4.71 % | 19506 |
| **`d50.sim` + 1 cm** | **1.13 %** | 2.29 % | 0.83 % | 0.62 % | 0.85 % | 0.68 % | 5.34 % | 19718 |
| `d50.sim` + 2 cm | 0.67 % | 1.34 % | 0.52 % | 0.34 % | 0.51 % | 0.43 % | 6.50 % | 20062 |

- In MC the box misses most at the z walls (5.43 %), where the simulated dent is. With the surface
  + 1 cm that is 0.62 %.
- The same cushion works for MC: 1 cm is better than the box at every wall.
- These numbers are from the Python mirror.

### G3, first look: the taggers on held-out data

Step 2 (`wct-pr.jsonnet`, production TLAs, pass `split`) on 600 held-out beam-off events with the
0.38.0 build and the `cfg/` of 2026-11-18 (form `'poly'`). Flags of `T_cluster`, matched by `cluster_id`:

| flag | cluster length | off | `flat` | `d50` + 1 cm | `d50` + 0 cm |
|---|---|---|---|---|---|
| TGM | > 100 cm | 157 | 157 | 164 (+7, -0) | 162 (+5, -0) |
| TGM | 10 to 100 cm | 39 | 39 | 39 | 39 |
| TGM | < 10 cm | 50 | 50 | 57 (+7, -0) | 48 (+3, -5) |
| STM | > 100 cm | 28 | 28 | 26 (-2) | 27 (-1) |
| STM | 10 to 100 cm | 15 | 15 | 15 | 15 |
| FC | 10 to 100 cm | 14 | 14 | 13 (-1) | 13 (-1) |
| FC | < 10 cm | 332 | 332 | 316 (-16) | 330 (+2, -4) |

- Only clusters in the beam window get a verdict, so the counts are small.
- With `d50` + 1 cm, 7 more long clusters are tagged through-going and none is lost. Two of the
  seven were tagged stopping before (STM -> TGM).
- 16 short (< 10 cm) clusters near a wall are no longer fully contained, and 7 get a TGM tag. The
  short-cluster TGM path (`TaggerCheckTGM.cxx:1066`, the two-end-group return of CASE A) has no
  length cut. The plan accepts this (sec. 5.4) and asks for the tags under 10 cm separately: they
  are the "< 10 cm" row, 50 -> 57. The 7 new ones are 1.4 to 7.6 cm long.
- With `d50` + 1 cm, 26 of the 600 events differ from off in some branch. In 5 of the 305 events
  that have neutrino-candidate rows (`T_bundle`), the rows differ; the DL-vertex calls, `T_tagger`
  and `T_kine` of those events follow.
- All 48 jobs (12 tars x 4 arms) ended with return code 0. The CPU time is 100 to 102 s for 50
  events in every arm. The peak memory is 1.66 GB (off) and 1.70 GB (`d50`).
- The outputs, the `cfg/` snapshot and the scripts of these checks are in
  `/exp/sbnd/data/users/snehadri/issue50-ab/` (see `scripts/README.md` there).

### G2 and G3 on the plan's samples (data and MC)

The step-1 tars of plan sec. 5.2 (`pr543-review/inputs`, 27 tars, 276 events): the selected data
events nueCC-48 and NCpi0-19, and the #43 MC tars (BNB CV and nueCC). Step 2 with the production
TLAs (pass `dv2_split_move`), three arms: off, `flat`, `d50` (the surface of the job's reality,
+ 1 cm). 27 grid jobs with the WCLocal2026Nov16 code tarball (0.38.0) and the `cfg/` of 2026-11-18
(form `'poly'`). The comparison is on the bytes of every branch of every tree.

| sample | events | differ, `flat` | differ, `d50` | TGM tags | STM tags | FC tags | events with a neutrino candidate | candidate differs |
|---|---|---|---|---|---|---|---|---|
| data, nueCC-48 | 48 | 0 | 31 | 14 -> 14 | 0 -> 0 | 475 -> 449 | 48 -> 48 | 0 |
| data, NCpi0-19 | 19 | 0 | 5 | 6 -> 6 | 0 -> 0 | 177 -> 170 | 19 -> 19 | 0 |
| MC, BNB CV | 100 | 0 | 10 | 19 -> 22 | 12 -> 14 | 170 -> 167 | 53 -> 50 | 4 |
| MC, nueCC | 109 | 0 | 70 | 9 -> 14 | 4 -> 4 | 791 -> 786 | 105 -> 105 | 3 |

- **G2: `flat` = off in 276 of 276 events**, data and MC.
- **No crash:** 81 runs, every return code 0. "DL vertex failed": 0 in every arm. Peak memory
  2.9 GB.
- **What changes most:** `T_tagger.stw_1_dis` (shower to wall) in 101 events, 1 to 5 cm shorter:
  the wall is nearer. `nue_score` changes in 27 events: by 0.20 at most for a positive score; two
  MC events with a score below -6 fall by about 3 (in one, `stw_1_dis` goes from 256 to 1 cm).
- **TGM:** 8 new tags, all in MC (4 on clusters shorter than 10 cm, plan sec. 5.4), 0 lost. No TGM
  or STM change in the data events.
- **Neutrino candidates, with the MC truth (`T_match`):**
  - Data: the same candidate in all 67 events. nueCC MC: no nue candidate is removed.
  - BNB CV MC, 3 of 53 candidates removed. Two are activity from numu interactions outside the
    TPC (vertex at z = -356 and -275 cm): entering particles. One is a true NC interaction with
    its vertex at (1, 133, 2) cm: 20 of its 57 points are 4 to 7 cm from the upstream wall at the
    cathode, inside the simulated dent, so the STM gate sees one end outside.
  - BNB CV MC, 1 event: with the box the candidate is a cosmic muon (229 cm). With the surface the
    muon is TGM, and the candidate is the cluster of the true neutrino.
  - nueCC MC, 2 events: a second candidate is removed (a numu interaction outside the TPC; a numu
    CC with its vertex 4 cm from the upstream wall). The nue candidate stays.
- **`match_isFC`** goes from 1 to 0 in one data nue event and one nueCC MC event (two points 4 cm
  from the top wall). FC flags fall in one more data event (NCpi0). For the two data events the
  fitted points of the candidate give the same answer for box and surface, so the cause is another
  cluster of the bundle; it was not traced.
- **Signal efficiency:** no nue candidate is lost in 109 nueCC MC events and 48 data events. One
  true NC interaction 2 cm from the upstream wall is lost in 100 BNB CV events. The sample is too
  small for a rate.
- Outputs: `/exp/sbnd/data/users/snehadri/issue50-g3/` (`out/<tar>/<arm>/`, `g3_report.txt`,
  `g3_report.json`). Scripts: `sbnd-boundary-edgefit/mc_grid/g3_{submit,worker}.sh`,
  `g3_compare.py`.

### TGM performance on cosmic muons: the surface against the box

The real `TaggerCheckTGM` (0.38.0 build, form `'poly'`) on 600 held-out beam-off events (12 tars of
`beam-off-eval`), with the box and with `d50` + 1 cm.

- **Reference, from the space points only (no boundary).** Long (> 100 cm) clusters that are
  fully in the readout window. *Through-going*: the track direction at each of the two ends
  leaves the wire bounding box within 15 cm. *Stops inside*: an end is more than 25 cm from every
  wall. *Clean straight track*: no hole above 12 cm along it, points within 5 cm rms of a line.
- **Job A, every main cluster gets a verdict.** The production chain up to the cosmic taggers,
  with `beam_window_only=false` (`sbnd-boundary-edgefit`
  `boundary3d_tagger_test/wct-muon-tagger-test.jsonnet`). 1,058 clusters have a verdict.
- **Job B, the production job** (`wct-pr.jsonnet`): only clusters in the beam window have a
  verdict, 200 clusters. These are the runs of the "G3, first look" table.

TGM-tagged fraction:

| reference class | n | box | `d50` + 1 cm | gained, lost |
|---|---|---|---|---|
| **A. through-going** | 646 | 92.1 +- 1.1 % | **94.4 +- 0.9 %** | +16, -1 |
| A. through-going, clean straight tracks | 309 | 95.5 % | 98.4 % | +10, -1 |
| A. through-going, an end where the surface is > 2.5 cm inside the wall | 40 | 67.5 % | 95.0 % | +11, -0 |
| A. through-going, no such end | 606 | 93.7 % | 94.4 % | +5, -1 |
| A. through-going, an end on the bottom | 382 | 91.6 % | 95.0 % | +13, -0 |
| A. through-going, an end on the top | 399 | 91.5 % | 94.2 % | +12, -1 |
| A. through-going, an end in the cathode half | 405 | 91.1 % | 94.6 % | +14, -0 |
| A. stops inside, clean straight tracks | 38 | 0 of 38 | 0 of 38 | 0 |
| A. stops inside, all | 218 | 38.1 % | 39.0 % | +2, -0 |
| A. all long clusters in the readout window | 1058 | 78.4 % | 80.3 % | +22, -1 |
| **B. through-going** | 106 | 93.4 +- 2.4 % | 95.3 +- 2.1 % | +2, -0 |
| B. through-going, clean straight tracks | 42 | 92.9 % | 97.6 % | +2, -0 |
| B. all long clusters in the beam window | 200 | 76.0 % | 79.0 % | +6, -0 |

- **The gain is where the surface is deep.** For through-going muons with an end at such a place
  the efficiency goes from 67.5 % to 95.0 %. Elsewhere it does not change (93.7 % and 94.4 %).
  Most gained muons leave by the bottom near the cathode.
- **No clean stopping track is tagged**, with the box or with the surface (0 of 38).
- **"Stops inside, all" is not a false-tag rate.** The tagged clusters of this class are not
  single tracks (rms from a straight line: median 21.5 cm, against 7.2 cm for the others).
- **The one lost muon** is a 143 cm track that goes along the upstream face near the East anode.
- **`flat` gives the same flags as the box**: TGM, STM and FC on 42 events in job A, and job B.
- Job A in the beam window gives the same tagged counts as job B (99 -> 101).
- The change of the efficiency has a paired error of 0.6 % (job A). The reference is a geometric
  one: 35 of the 646 "through-going" clusters are tagged by neither volume, and most of these
  have an end 10 to 15 cm from the wall, or a hole.

## Cushion study: 0, 1 or 2 cm (2026-11-18 night)

**What runs.** The inputs are the step-1 files (`qlpctree.tar.gz`) of the productions. Step 1 is
not run again (signal processing, imaging, step-1 clustering, charge-light matching, T0): it does
not use the boundary. Wire-Cell step 2 (`wct-pr.jsonnet`) is run again, in full, once per arm, with
the production arguments (`vertex_method=dv2_split_move`, `dv2_bundle=dv2max/sbnd/aurora_space/bundle.json`,
`dl_vtx_dump=true`, `dl_vtx_dump_space=true`, `flat_tree=true`, `truth_match=true` for MC): step-2
clustering, TGM / STM / FC / light-mismatch taggers, the neutrino candidate of each in-window flash
group, its pattern recognition and track fit, the DL vertex, the event cosmic tagger and the BDT
scores, the truth match. Release: WCT 0.38.0, the WCLocal2026Nov16 build
(`wcgrid-wcl1116-53a90eb.tar.gz`); configuration: the earlier branch `sbnd-effective-boundary` at `57766138`, form `'trianglemesh'`
(then `'mesh'`); the component (then `WallMeshFiducial`) built against the release as
`libWireCellAuxMesh.so` (`wire-cell -p WireCellAuxMesh`).
For the cosmic-muon test, `wct-muon-tagger-test.jsonnet` (in `sbnd-boundary-edgefit/boundary3d_tagger_test/`)
runs the same step 2 up to the cosmic taggers with `beam_window_only=false`.

| arm | TLAs | volume |
|---|---|---|
| off | none | the box |
| flat | `curved_fv=true` (form `'trianglemesh'`) | the box as a closed mesh |
| m0 / m1 / m2 | `curved_fv=true`, `curved_fv_profile=d50`, `curved_fv_cushion=0 / 1 / 2` (form `'trianglemesh'`) | the measured surface as a closed mesh, moved 0 / 1 / 2 cm inward |

| sample | events | arms | grid jobs |
|---|---|---|---|
| fg1 beam-off-eval, 12 tars (held out): the cosmic-muon test | 600 | off flat m0 m1 m2 | 60 |
| the plan's G3 samples (48 nu_e CC + 19 NC pi0 selected beam-on data events; #43 MC: 100 BNB CV + 109 nu_e CC) | 276 | off flat m0 m1 m2 | 27 |
| beam-on BNB data, WCLocal2026Nov16 `opendata` (reco1 `data_MCP2025C_Fall25-Run1_BNB_FixedDev_bnblight_v10_14_02`, runs 18255 and 18259; Run 1 like the surface data) | 4,000 | off m0 m1 m2 | 80 |
| fg1 beam-off-eval, 80 other tars (held out) | 4,000 | off m0 m1 m2 | 80 |
| fg1 mc-cv (Gen2 BNB CV + CORSIKA), 300 tars of pairs 2000-3999 (held out from `d50.sim`) | 4,046 | off m0 m1 m2 | 60 |

Lists and scripts: `sbnd-boundary-edgefit/mc_grid/cush_*`. Definitions: a *candidate* is a selected
cluster of `T_bundle`; the *generic selection* is a candidate with `T_tagger.cosmict_flag == 0`; the
*numu CC selection* adds `numu_score > 0.9`. In MC an interaction is "in the TPC" if its vertex is
in |x| < 200, |y| < 200, 0 < z < 500 cm, and its "own cluster" is the reco cluster whose best
level-0 truth match (`T_match`) is that neutrino.

**Results** (all jobs return code 0; no "DL vertex failed"; full tables in
`sbnd-boundary-edgefit/boundary3d/cushion/`):

| measure | box | flat mesh | 0 cm | 1 cm | 2 cm |
|---|---|---|---|---|---|
| cosmic muons, through-going, tagged by TGM (646) | 92.1 % | 92.1 % | 94.1 % | 94.4 % | 94.9 % |
| ... an end where the surface is > 2.5 cm deep (40) | 67.5 % | 67.5 % | 92.5 % | 95.0 % | 95.0 % |
| ... gained / lost against the box | | +0 / -0 | +13 / -0 | +16 / -1 | +18 / -0 |
| cosmic muons that stop inside, tagged by TGM (218; 38 clean: 0 in every arm) | 38.1 % | 38.1 % | 38.5 % | 39.0 % | 39.0 % |
| held-out exits that the tagger test misses, data / MC | 2.91 / 2.57 % | | 2.27 / 1.85 % | 1.38 / 1.13 % | 0.63 / 0.67 % |
| G3 samples: events that differ from the box (276) | | 0 (every branch) | 95 | 116 | 146 |
| beam-off (4,000): events with a generic candidate | 277 | | 275 | 272 | 268 |
| beam-on (4,000): events with a generic candidate | 1,588 | | 1,589 | 1,571 | 1,544 |
| beam-on change minus beam-off change (per 4,000) | | | +3 | -12 | -35 |
| MC (4,046): true numu CC in the TPC (1,444) whose own cluster passes the generic selection | 1,219 | | 1,217 | 1,213 | 1,199 |
| ... lost / gained against the box; McNemar z | | | 6 / 4; 0.6 | 11 / 5; 1.5 | 23 / 3; 3.9 |
| ... vertex < 10 cm from a wall (185) | 109 | | 109 | 104 | 94 |
| MC generic selection: nu in TPC / nu outside TPC / cosmic | 1519 / 181 / 72 | | 1516 / 151 / 71 | 1512 / 145 / 69 | 1496 / 139 / 66 |
| MC numu CC selection: nu in TPC / nu outside TPC / cosmic | 964 / 28 / 11 | | 963 / 5 / 12 | 964 / 4 / 12 | 956 / 4 / 12 |
| MC efficiency x purity, generic / numu CC | 0.857 / 0.961 | | 0.870 / 0.982 | 0.872 / 0.984 | 0.866 / 0.975 |

**Choice: 1 cm** (the default; no configuration change). It has the best efficiency x purity in
MC for both selections, and it tags more cosmic muons than 0 cm. Its loss of true numu CC in the
TPC (0.4 %, z = 1.5) is not significant; 7 of the 11 lost interactions have the vertex less than
5 cm from a wall. 2 cm loses 1.4 % of the true numu CC (z = 3.9). 0 cm is the choice for a
selection that must lose no true numu and has no vertex fiducial cut. 0 and 1 cm are the same
within the statistics on the neutrino measures.

**Are numu events tagged as cosmics?** Only a few, near the walls. MC: see the table; for a vertex
farther than 10 cm from a wall the loss is 2 / 1 / 5 of 1,110 (0 / 1 / 2 cm). Beam-on data with
1 cm: 20 events lose the generic selection and 3 gain it (beam-off: 6 and 1). Of the 20, 9 lose
the candidate because it is now tagged TGM or STM, and 11 keep it but the event cosmic tagger
(`cosmict_flag`) turns to 1. The reconstructed (DL) vertex is less than 5 cm from a wall in 12 of
them and less than 10 cm in 15 (`sbnd-boundary-edgefit/boundary3d/cushion/lost_beamon_m1/`; at 0 cm: 11 events, 7 within
10 cm; at 2 cm: 48 events, 40 within 10 cm). The surface removes most MC neutrinos that interact
outside the TPC (their entering tracks); in beam-on data this effect is smaller, because the data
upstream wall is less deep than the MC one.

**Event displays:** `sbnd-boundary-edgefit/boundary3d/cushion/evd_m1/` (and `evd_m2/`): five held-out cosmic muons that
the real TGM tags with the surface + 1 cm and not with the box. Of the 16 such muons, 12 have an
end inside the box test line and outside the surface test line; the five shown are of this kind.

## Limits and open points

- **The MC surface is from the evaluation MC.** `d50.sim` was built from 2,000 files of the FNAL
  Gen2 BNB CV sample, which the production page keeps for evaluation (990 of them are the r7 / r8
  files). The training MC (Avinay's gen2-wct0319 BNB CV) is at ALCF and could not be read from
  FNAL; `sbnd-boundary-edgefit/mc_alcf/` holds the job to make the surface there, if that sample
  is preferred.
- **Signal near the walls.** Measured in the cushion study with 4,046 MC events: with 1 cm, 0.4 %
  of the true numu CC in the TPC lose the generic selection (not significant), almost all with the
  vertex less than 5 cm from a wall. A larger MC sample would make the near-wall rate sharper.
  Validation level 3 (Prabhjot) is not done.
- **Neutrinos from outside the TPC: data and MC differ.** In MC the surface removes most of them
  from the selections; in beam-on data the change is smaller. The MC upstream wall is deeper.
- **Estimator.** The surface is the 50 % point of the charge density, as the user asked. The PDHD
  and PDVD surfaces come from the track-end distribution (p90). Here the track-end census is the
  grade, not the source. The census supports the 1 cm cushion.
- **Cells with a shelf.** Where the density stays near 50 % for some cm, the first 50 % crossing
  is not stable. 14 of the 11,200 outer cells differ by more than 1.8 cm between the two samples
  for this reason.
- **Local features are not all space charge.** The 10 cm inset on the downstream face of the East
  TPC and the bands on the top face are in the data of runs 18253 to 18591. Their cause is not
  identified here (dead or weak channels, field distortion near a structure). If they change with
  time, the surface must be made again for the new period.
- **Tolerance on a slanted wall.** The margins move the tested point along an axis. Where the
  surface slants, the margin perpendicular to the wall is smaller
  (`clus/test/doctest_fiducial_tolerance_polygon.cxx`). The slopes here are small (some cm in
  10 cm at most, on the local features).
- **The FiducialUtils volume does not change** (plan sec. 4.1). The STM internal tests and the
  dead-volume walks still use the union of the sensitive volumes.
- **Not built with `wcb`.** The new doctests and `TriangleMeshFiducial` were compiled alone against
  the 0.38.0 install, not through `wcb`. The grid jobs of the studies loaded the component from a
  separate plugin library (`libWireCellAuxMesh.so`, `wire-cell -p WireCellAuxMesh`); in a toolkit
  build it is part of `libWireCellAux` and no `-p` is needed.
- **The data file must be deployed.** The default (a measured profile) needs wire-cell-data with
  `sbnd/sbnd-effective-boundary-d50-v1.json` in `WIRECELL_PATH`, in every SBND job. Without it the
  configuration stops at compile time ("couldn't open import"). The SBND set-up also reads wire-cell
  data from the `sbnd_data` product (`WireCell/`); a LArSoft job needs the file in one of these
  places, or `curved_fv=false`.
- **The default surface has fewer tagger studies.** The tagger studies in this document used `d50`;
  `d50_intersect` is inside both surfaces at every knot (at most 1 cm further inside than the exact
  intersection between knots).

## Differences from the plan

The plan (`plan.md`, `777b0e3`) lets Sne choose the method. These points are not as the plan
writes them:

| plan | here | why |
|---|---|---|
| Surface from an exit-end census, a gap quantile (sec. 1.1, a suggestion) | 50 % density of all space points; the census is the grade | Sne's decision. It is also what the paper draws (image points projected on X-Y and X-Z) |
| 8 knot lists `[[\|x\|, inset]]`, keys `_tpc0` / `_tpc1` (sec. 2.1, 1.3) | A grid: walls on 10 cm knots of x, y, z; each TPC measured by itself, no mirror | A 3D surface was asked for. The local features are 10 to 50 cm wide |
| v1: one slab per projection, the inner envelope over z (sec. 2.1) | 50 z slabs (X-Y) and 40 y slabs (Z-X), the plan's v2 form: the default, `curved_fv_form='poly'`. Option: ONE closed triangle mesh of the six walls (`TriangleMeshFiducial`, `curved_fv_form='trianglemesh'`) | A 3D surface was asked for. The mesh gives one continuous surface with no holes: the polygon slabs make the walls steps of 10 cm along one axis |
| No C++ (sec. 2, "only cfg") | The default form is configuration only. The option adds one new component, `aux/src/TriangleMeshFiducial.cxx` (about 370 lines), with its doctest | The closed mesh needs a point-in-mesh test; `IFiducial` is unchanged, and no other C++ changes |
| Inset zero at the anode (sec. 2.1, 5.1) | Measured at the anode end too: -1.1 to +0.6 cm from the box wall; the anode walls are measured | The box wall is not a measured edge, and the data frame moves each TPC by 0.67 cm in z |
| Polygons stay inside the box (sec. 5.1) | With the 1 cm cushion 5.3 % of the knots are outside the box, by 0.65 cm at most (upstream West, downstream East). With no cushion: 69 %, 1.65 cm at most | Same reason. The jsonnet test asks instead: within 2 cm outside and 25 cm inside the wire bounding box |
| Profile header lists starved bins by name (sec. 2.2) | The header gives counts per face of the cells that are not used as measured | The names are in `surface.npz` (`src`) and on `face_maps.png` |
| Knobs `curved_fv`, `curved_fv_profile`, `curved_fv_margin_y/z` (sec. 3) | The same, and `curved_fv_cushion` (1 cm for a measured profile) and `curved_fv_form` (`'poly'`) | The cushion moves the walls before the polygons or the mesh are made (plan sec. 2.3). `flat` has no cushion, so `flat` = box |
| G1: the 1-step lib through its fcl wrapper | Compiled directly with the ext vars of the wrapper | No larsoft job was run |
| G3: "every changed event explained (a Bee scan)" | The candidate changes are explained with the MC truth and with the points; no Bee scan. Two data FC changes are not traced | See "G2 and G3 on the plan's samples" |
| MC sample: "any CV subset" of the Gen2 CV MC (sec. 1.2) | 2,000 + 2,000 files of the FNAL Gen2 CV sample | It is the evaluation MC of the production page; the lists are kept |

## How to make the surface again

```
cd sbnd-boundary-edgefit
python3 make_boundary_3d.py accumulate <list of qlpctree.tar.gz> boundary3d/train --shard i/4   # i = 0..3
python3 make_boundary_3d.py merge   boundary3d/train
python3 make_boundary_3d.py surface boundary3d/train
# the same three steps for MC, with --reality sim, into boundary3d/mc/train
python3 make_boundary_3d.py wcdata boundary3d/train boundary3d/mc/train \
    <wire-cell-data>/sbnd/sbnd-effective-boundary-d50-v1.json
```

The 27,073 events take about 50 CPU minutes: run the `accumulate` shards as grid jobs. For MC add
`--reality sim` (the grid jobs are `sbnd-boundary-edgefit/mc_grid/boundary_mc_submit.sh`, then
`boundary_mc_post.sh`). The wire-cell-data file is generated: do not edit it by hand. From the two
surfaces of this study, `wcdata` gives the committed file again (same md5). A new surface (a new run
period, a new MC) goes in a new file (`-v2`) and a new name in `curved_fiducial_profiles.jsonnet`.
