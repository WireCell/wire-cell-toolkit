// The input points of the neutrino vertex network with the eleven numbers of the fitted tracks: the step 'vertex_tracks'
// (ClusteringVertexTracks; pr_ml doc 121).  It stands behind 'tagger_check_neutrino', reads the finished fit and writes a file; it changes
// nothing in the event.  Nothing uses this file unless a job names the step in its pipeline_names => no existing configuration changes.
//
// set (the argument vertex_tracks of the jobs):
//   output    the npz file to write; needed
//   calls     the neutrinos of the event: [{ name:, clusters: [numbers] }, ...] or the name of a json file with such a list.  Which clusters make
//             a neutrino is not decided here.  Default: one call with every fitted cluster
// The network was trained with the fit of the step 'eg_build' on simulated SBND and far-detector events, not on ProtoDUNE.
// A key that is not known stops the compilation.
{
    step(set, name='pr'):: {
        assert std.isObject(set) && std.objectHas(set, 'output') : "the step 'vertex_tracks' needs vertex_tracks={output:}",
        assert std.length(std.setDiff(std.objectFields(set), ['calls', 'output'])) == 0 : 'vertex_tracks: unknown key among ' + std.toString(std.objectFields(set)),
        type: 'ClusteringVertexTracks',
        name: name,
        data: { output: set.output, [if std.objectHas(set, 'calls') then 'calls']: set.calls },
    },
}
