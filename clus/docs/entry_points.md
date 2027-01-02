# Where a cosmic muon or a beam particle enters (EntryPoints, ClusteringEntryPoints)

pr_ml doc 123 (Xin's O1154, O1166, O1167).  `WireCellClus/EntryPoints.h`.  Status: a new component; no existing pipeline names it, so no output changes.

The networks that build the particle tree are told where an interaction starts.  For a neutrino `ClusteringVertexFinder` finds it.  In a ProtoDUNE the particles come from outside, and there is no vertex network for it.  `ClusteringEntryPoints` takes the start from the image.

## Repro

```
build/clus/wcdoctest-clus -tc='*entry points*'
# in a ProtoDUNE job (wct-ext-graph-perevt.jsonnet): 'entry_points' between 'interactions' and 'particle_tree', with
#   entry_points={}                                          cosmics only, with finer pieces near their lower ends (below)
#   entry_points={ cut_lower_end: false }                    cosmics only, without the finer pieces
#   entry_points={ beam: 'all', beam_entry: 'sim' }          simulated beam events without cosmics, ProtoDUNE-VD     (pgrapher/common/entry_points.jsonnet)
```

## The rule

| | start |
|---|---|
| cosmic | its image's two cells (10 mm) farthest from each other are its ends; the **upper** one is the start.  Up is y in ProtoDUNE-HD, x in ProtoDUNE-VD |
| beam particle | the cell nearest to the nominal beam entry |

Looked at are the pieces with a track's line; without such a piece, all pieces of the interaction.  Cells are kept in 32 bits, as in the trained chain: in tiny interactions two pairs of ends can be equally far apart, and the lower numbers then decide on both sides.

## The table `ia_starts`, in the fit file `T_particle_start`

`group`, `found`, `x`, `y`, `z` (mm, the frame of the graph) as from the vertex finder; `neutrino` = 0; `finer` = 0: the networks are told the start, the image is not cut finer near it (O1121); `by`: 1 upper end, 2 beam entry, 0 no image point; `length` between a cosmic's ends (mm).  There is no `score` and no `nclusters`.

## Finer pieces near a cosmic's lower end (`cut_lower_end`, O1187; on in the cosmic job, O1208)

A muon that stops inside leaves the electron of its decay at its lower end, often in one piece with charge of the muon.  With the setting the table also has `cut` (1 for a cosmic), `cut_x`, `cut_y`, `cut_z`, the lower of its two ends, and `ClusteringParticleTree` cuts every clump of this interaction with a point within 150 mm of it to 25 mm, as near a neutrino's start ([inter_cut.md](inter_cut.md), `cut_again`).  Lines stay whole, the start that the networks are told does not move, and the beam particle's interaction is not cut.

On 80 simulated events with true grouping and true times 84 % of the electrons were found with the cut, 70 % without it, on ProtoDUNE-HD (found: a part 80 % complete and 80 % pure that hangs from the muon's); 86 and 87 % on ProtoDUNE-VD (d123_MICHELCUT_RESULT_r1, arm C).  In that test the ends were looked for among pieces with charge of a simulated particle; here every piece counts.

**On 314 fresh simulated cosmics, as whole jobs with their own groups** (d123_MICHEL315_RESULT_r1), electrons found without and with the cut: ProtoDUNE-HD 68.8 and 77.7 % (+8.9 [+6.0, +11.8] points, 628 electrons), ProtoDUNE-VD 77.0 and 80.6 % (+3.6 [+1.6, +5.7], 392).  Charge that hangs right, over all cosmics: -.07 and -.06 points.  Simulation with true times and without light; most of these events had trained the grouping networks (on the others +6.2 [+1.7, +10.8], 224 electrons, ProtoDUNE-HD).  Nothing is said for real events.

**Default (Xin's O1208): on in the cosmic job of both detectors,** that is without a beam (`beam` absent or 'none').  With a beam it is off unless `cut_lower_end: true` is given.  `cut_lower_end: false` gives the job as it was before.  The default stands in `pgrapher/common/entry_points.jsonnet`; the C++ components keep theirs, off.

## What the count said

Simulated events that the tree networks never trained on, true grouping and true times (pr_ml doc 123, d123_PDENTRY_RESULT_r1.md):

| | ProtoDUNE-HD | ProtoDUNE-VD |
|---|---|---|
| right end, muons of 500 mm or more | 99.5 % | 99.9 % |
| right end, stopping muons of 1 m or more | 100 % | 99 % |
| charge that hangs right, less that with the true start | +0.1 points | -0.04 points |
| beam particle within 50, 100 mm | not released | 94.6 %, 100 % |

**This C++ code was not run on those events.**  The count made its cells from finer pieces; an end can differ by the size of a cell.

## What to know

- **Which interaction is the beam's is not found here**; the setting `beam` says it.  Every other interaction is taken as a cosmic, also a shower or a piece that the light matching left alone.
- **The upper end of a muon that enters from below is its exit.**  Such muons are rare.
- **A muon's image can begin late** (readout window, dead wires).  Its start is then where the image begins.
- The table must not be there yet: a job uses this step or the vertex finder, not both.
