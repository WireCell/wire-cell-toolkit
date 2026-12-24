# Places of fitted points in channel numbers (T_rec_charge pu, pv, pw)

Status: **off by default (`rec_fraction_sense`); files byte-identical when off.** With it on, `pu`, `pv`, `pw` change on the planes named
below, and nothing else. The fit does not read these numbers.

## Symptom
On planes of PDHD, PDVD and FD-HD the written place of a fitted point is 0 to 2 channels away from the wire that the fit used.

## Root cause
The fit gives a place as wire number plus fraction, the fraction counted towards the next wire. The writers `PdvdPrMagnifyTrackingVisitor`
and `PdvdMagnifyTrackingVisitor` give it in channel numbers: channel of the wire, **plus** the fraction. Where channel numbers fall as wire
numbers rise, the next wire is the channel below, and the fraction has to be taken off. The error is twice the fraction.

## Why it hid
Whole wires are right, and so are the cells of `T_proj_data`. On average a point is one channel off, less than the size of a display's
marker. SBND's writer gives wire numbers, and FD-VD's channels rise with the wires: both are right as they are.

## Fix
`rec_fraction_sense = true` takes the fraction off on such planes. A plane's sense is the sign that most neighbouring wires have
(`WireCellRoot/ChannelFraction.h`), so a wrapped strip that comes back does not turn it.

**The marker:** the tree then has the branch `fraction_sense` = 1.

| file | what a reader does |
|---|---|
| with the branch `fraction_sense` | takes `pu`, `pv`, `pw` as they are |
| without it | puts them right itself on the planes concerned: `2 * floor(p) - p` |

The option is an argument of `pr.jsonnet` and `wct-pr-perevt.jsonnet` of pdhd, protodunevd and dune10kt-1x2x6.

## Verification
Records port_tie_r1/gate and port_tie_r2/gate in wcp-porting-validation, pr_ml/docs/117_results (launchers scripts/run_d117_port_tie_r1.sh, _r2.sh), 2026-12-24.

- **Option off:** every output of 101 standard events (uBooNE 35, SBND 60, ProtoDUNE 6) equal to the toolkit before.
- **Option on,** 88 fits: only `pu`, `pv`, `pw` change, to the readers' own repair, and the marker is there.

| | fits | points | places changed |
|---|---|---|---|
| ProtoDUNE-HD | 6 | 70,280 | 69,940 |
| ProtoDUNE-VD | 40 | 201,162 | 200,013 |
| FD-HD | 4 | 5,753 | 5,746 |
| FD-VD (control, nothing to repair) | 38 | 43,083 | 0 |

1,769 points lie in no face or in two; each of their places is the old one or its repair.

```bash
./build/root/wcdoctest-root -tc="rec_fraction_sense*"      # 3 cases
```
