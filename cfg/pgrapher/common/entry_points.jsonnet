// Where cosmic muons and the beam particle enter a ProtoDUNE: the step 'entry_points' (ClusteringEntryPoints; pr_ml doc 123, O1154, O1166, O1167).
// It stands behind 'interactions' and before 'particle_tree', which then asks the networks that take a start (particle_tree needs first and second).
// Nothing uses this file unless a job names the step in its pipeline_names => no existing configuration changes.
//
// set (the argument entry_points of the jobs; {} is enough for an event without beam):
//   beam        'none' (default), 'all' (simulated beam events without cosmics) or a list of interaction numbers.  The step that finds the beam's
//               interaction among cosmics is not written yet
//   beam_entry  the nominal entry, needed with beam: 'sim', 'data' (below) or [x, y, z]
//   cut_lower_end   true or false: near the lower end of every cosmic the clumps are cut to 25 mm, as near a neutrino's start, so that the electron of
//               a muon's decay gets pieces of its own (O1187).  Default (Xin's O1208): true in the cosmic job, that is with beam 'none'; false with
//               a beam.  false keeps the key out of the compiled job: the same bytes as before the cut was there.  The C++ default is false.
//               Tested on 314 fresh simulated cosmics (d123_MICHEL315_RESULT_r1: true times, no light); nothing is said for real events
// A key that is not known stops the compilation.
//
// up: a cosmic always starts at the upper of its two ends (O1166).
// beam_entry, protodunevd only (O1157, O1167): sim = the middle of the true starts of 126 simulated beam events (d123_PDENTRY_RESULT_r1 of doc 123);
// data = where the beam enters in run 39279 (pdvd doc 134).
local wc = import 'wirecell.jsonnet';
{
    detectors: {
        pdhd: { up: 'y', beam_entry: {} },
        pdvd: { up: 'x', beam_entry: { sim: [948.25, 1419.90, 14.45], data: [1100, 1590, 6] } },
    },

    checked(det, set)::
        assert std.isObject(set) : "the step 'entry_points' needs entry_points={}, with settings or without";
        assert std.length(std.setDiff(std.objectFields(set), ['beam', 'beam_entry', 'cut_lower_end'])) == 0 : 'entry_points: unknown key among ' + std.toString(std.objectFields(set));
        assert std.get(set, 'beam', 'none') == 'none' || std.objectHas(set, 'beam_entry') : 'entry_points: beam needs beam_entry';
        assert !std.isString(std.get(set, 'beam_entry', [])) || std.objectHas($.detectors[det].beam_entry, set.beam_entry) : 'entry_points: no nominal beam entry of this name for ' + det;
        set,

    step(det, set, name='pr'):: {
        local s = $.checked(det, set),
        type: 'ClusteringEntryPoints',
        name: name,
        data: {
            up: $.detectors[det].up,
            [if std.objectHas(s, 'beam') then 'beam']: s.beam,
            [if std.get(s, 'cut_lower_end', std.get(s, 'beam', 'none') == 'none') then 'cut_lower_end']: true,
            [if std.objectHas(s, 'beam_entry') then 'beam_entry']:
                [x * wc.mm for x in (if std.isString(s.beam_entry) then $.detectors[det].beam_entry[s.beam_entry] else s.beam_entry)],
        },
    },
}
