// Stopping muons for the calibration, with and without the electron of their decay: the step 'stopping_muons' (ClusteringStoppingMuons; pr_ml doc
// 123, O1155, O1158, O1159).  It stands behind 'particle_tree' and leaves a table that the fit file's writers turn into T_stopping_muons.
// Nothing uses this file unless a job names the step in its pipeline_names => no existing configuration changes.
//
// set (the argument stopping_muons of the jobs; {} is enough):
//   arrivals  where the readout begins and ends, as raw x.  'sim': the numbers below.  For data: [[first, last], ...], one pair per drift volume.
//             Without it the edges are not known: no muon is left out for them, and the rows say edge = -1
//   box       [[low x, y, z], [high x, y, z]], the faces of the active volume; default: below
//   length, face, edge, near   see StoppingMuons.h; the defaults are the values of the counts
//   marks     false (default, and the key then stays out of the compiled job: the same bytes as without it) or true: four further columns, where
//             the stop and the entry lie (O1189; StopMarks.h).  They come from the job's anodes and the event's dead areas; nothing else is needed
// A key that is not known stops the compilation.
//
// box: the active volume; x the anodes of interactions.jsonnet, y and z as named in this detector's clus.jsonnet.  The counts of pr_ml doc 123 had the
// .1 and 99.9 % points of the image instead, at most 11 mm (pdhd) and 18 mm (pdvd) from it.  In data space charge moves the faces.
// arrivals: from the image of 40 simulated cosmic events per detector, to 10 mm (census_fixed_r1.json of doc 123).  In data the readout's window can
// lie elsewhere.
// The drift volumes are those of interactions.jsonnet, in their order.
local wc = import 'wirecell.jsonnet';
local ia = import 'pgrapher/common/interactions.jsonnet';
{
    local mm(a) = [[x * wc.mm for x in row] for row in a],
    detectors: {
        pdhd: {
            box: mm([[-3520.945, 76.1, 2.34345], [3520.945, 6060.0, 4622.97]]),
            arrivals: mm([[-3530, 1180], [3530, -1180]]),
        },
        pdvd: {
            box: mm([[-3399.1, -3364.0, 0.5], [3399.1, 3364.0, 2992.5]]),
            arrivals: mm([[-3420, 1300], [3410, -1300]]),
        },
    },

    checked(set)::
        assert std.isObject(set) : "the step 'stopping_muons' needs stopping_muons={}, with settings or without";
        assert std.length(std.setDiff(std.objectFields(set), ['arrivals', 'box', 'edge', 'face', 'length', 'marks', 'near'])) == 0 : 'stopping_muons: unknown key among ' + std.toString(std.objectFields(set));
        assert !std.objectHas(set, 'arrivals') || set.arrivals == 'sim' || std.isArray(set.arrivals) : "stopping_muons: arrivals is 'sim' or [[first, last], ...]";
        set,

    step(det, set, name='pr'):: {
        local s = $.checked(set),
        type: 'ClusteringStoppingMuons',
        name: name,
        data: {
            box: $.detectors[det].box,
        } + { [k]: s[k] for k in std.objectFields(s) if k != 'arrivals' && !(k == 'marks' && !s.marks) }
          + (if std.objectHas(s, 'arrivals') then { arrivals: if s.arrivals == 'sim' then $.detectors[det].arrivals else s.arrivals } else {})
          + { [k]: ia.detectors[det][k] for k in std.objectFields(ia.detectors[det]) if k != 'strictness' },
    },
}
