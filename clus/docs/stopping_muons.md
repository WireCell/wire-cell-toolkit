# Stopping muons for the calibration (StoppingMuons, ClusteringStoppingMuons)

pr_ml doc 123 (Xin's O1155, O1158, O1159).  `WireCellClus/StoppingMuons.h`.  Status: a new component; no existing pipeline names it, so no output changes.

A muon that stops in the detector gives the charge per length against the way that is left.  The electron of its decay (Michel electron) marks the stop.  `ClusteringStoppingMuons` reads the particle tree and leaves a table with both samples, muons with the electron and muons without one, **each row marked**.  It removes nothing from the event.

## Repro

```
build/clus/wcdoctest-clus -tc='*stopping muons*,stop marks*,clustering particle tree*'
build/root/wcdoctest-root -tc='particle trees*'
# in a ProtoDUNE job (wct-ext-graph-perevt.jsonnet): 'interactions' after 'eg_build'; 'particle_tree', 'stopping_muons' after 'tagger_check_neutrino'
#   and before 'tracking_visitor', with stopping_muons={ arrivals: 'sim' }                          (pgrapher/common/stopping_muons.jsonnet)
```

## What is a row

| | with the electron | without it |
|---|---|---|
| the muon | a part that hangs from the start | the same, without an electron, 1 m long or more |
| more | another part hangs from it by the link "Michel"; every such part is a row | the stop lies 100 mm or more inside every face, and more than 50 mm from the first and the last arrival of the readout |
| the stop | the end next to the electron | the end farther from the start |
| needs a start | no | yes: an interaction without one gives no row |

A part is a set of pieces joined by "same".  Its ends are its two cells (10 mm) farthest from each other, its length their distance.

**Near a face a pair stays** (O1158); `face` says how far its stop is from the nearest face.  The muon is real, but a part of the electron may have left the detector, so a spectrum may want to leave it out.

## Columns of `stopping_muons`, in the fit file `T_stopping_muons`

| column | meaning |
|---|---|
| `group` | interaction |
| `muon`, `electron` | the pieces that lead the two parts (rows of `pf_pieces`); `electron` -1: the sample without it |
| `strict` | with an electron: the muon is 1 m or longer and the electron at most 50 mm from one of its ends |
| `direct` | the muon hangs from the start by "primary".  Condition P of the counts |
| `along` | its length is divided into equal steps of at most 100 mm; share of the steps that hold a cell of a track's line.  Condition K: .5 or more |
| `stop_by` | 2 the electron, 1 the start |
| `length`, `gap` | of the muon; from the electron to the nearer end, -1 without one (mm) |
| `face`, `edge` | from the stop to the nearest face, negative outside; to the nearer arrival of the readout in raw x, -1 not known (mm) |
| `q`, `q_electron` | charge of all pieces (electrons) |
| `entry_x` ... `stop_z` | the two ends (mm, the frame of the graph) |

The component leaves the choice between P and K to the user.

**With `marks` four further columns** (Xin's O1189, "mark, do not cut"; off unless a job names it; `StopMarks.h`; d123_STOPMARKS_RULES_r2).  No row and no other column changes, and no limit is recommended.

| column | meaning (mm) |
|---|---|
| `seam` | from the stop to the nearest seam between two anodes of its drift volume, in y and z; -1: this side has one anode |
| `dead` | from the stop to the nearest dead area of its drift volume (two or more wire planes dead, whatever the time), in y and z; 0 inside; -1: none there |
| `cathode` | from the stop to the cathode's surface on its side, along x; negative behind it, which a wrong time can do |
| `entry_face` | from the entry to the nearest face of the box; negative outside |

- The seams come from the job's own anodes: ProtoDUNE-HD one per side, 21 mm wide at z = 2313 mm; ProtoDUNE-VD at y = 0 (12 mm) and z = 1496 mm (1 or 2.6 mm).  The dead areas come from the event's "dead" grouping.
- **A small distance to a seam says where the end lies, not that the track does not end there.**
- The two faces of one ProtoDUNE-VD anode meet at y = +-1685 mm (.2 mm).  The imaging treats them by themselves, so a track could break there, too; it is not counted as a seam.

## What the counts said

Simulated cosmics with true times and true starts, networks of the chain before N25 (pr_ml doc 123, d123_HALFA_MUONS_RESULT_r1.md: half A, 60 events per detector, read once):

| | ProtoDUNE-HD: right; found | ProtoDUNE-VD: right; found |
|---|---|---|
| with the electron, `strict` | 93 %; 71 % | 91 %; 65 % |
| without it, `direct` | 75 %; 94 % | 76 %; 98 % |
| without it, `along` .5 or more | 86 %; 94 % | 84 %; 95 % |

"Right" there asks for a true stop 100 mm or more inside (O1085).  **This C++ code was not run on those events:** it is tested on made-up trees only.  Its box is the detector's active volume, the counts' box was taken from the image and differs by up to 18 mm.

## What to know

- **The starts are not made here** but by `ClusteringEntryPoints` ([entry_points.md](entry_points.md)).  Without `ia_starts` only muons with an electron are found.
- **All parts are taken as cosmics.**  A beam particle that hangs from a start can give a row, too.
- **Readout's edges:** `arrivals: 'sim'` are those of our simulation.  For data they must be given; without them no muon is left out for them.
- A charge rise at the stop is not asked; `CheckSTM_Michel` does that on its own clusters.
