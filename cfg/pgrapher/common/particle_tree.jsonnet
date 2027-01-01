// What every piece of charge hangs from: the step 'particle_tree' (ClusteringParticleTree; pr_ml doc 123, O1139).  It stands behind
// 'interactions', the track fit and the vertex finder, and leaves the table that the fit file's writers turn into T_particle_tree.  Nothing
// uses this file unless a job names the step in its pipeline_names => no existing configuration changes.
//
// set (the argument particle_tree of the jobs):
//   first, second   the files of the two networks for interactions with a found start; both or none
//   fallback        the file of the network without a start; needed
//   graph     the graph file; default that of eg_build
//   device    'cpu' (default), 'gpu' or 'gpuN'
//   dump      npz file with the networks' questions and answers, for tests
// A key that is not known stops the compilation.
//
// near, near_fallback: so many neighbours the networks were trained with; they belong to the networks (pr_ml doc 92, O1121, O1129, O1130).
// The drift volumes are those of interactions.jsonnet.
local wc = import 'wirecell.jsonnet';
local ia = import 'pgrapher/common/interactions.jsonnet';
{
    near: 20,
    near_fallback: 12,

    checked(set)::
        assert std.isObject(set) && std.objectHas(set, 'fallback') : "the step 'particle_tree' needs particle_tree={fallback:, first:, second:}";
        assert std.objectHas(set, 'first') == std.objectHas(set, 'second') : 'particle_tree: first and second go together';
        assert std.length(std.setDiff(std.objectFields(set), ['device', 'dump', 'fallback', 'first', 'graph', 'second'])) == 0 : 'particle_tree: unknown key among ' + std.toString(std.objectFields(set));
        set,

    step(det, set, graph='', name='pr'):: {
        local s = $.checked(set),
        local net(key) = { type: 'TorchTensorSetService', name: 'tree_' + key, data: { model: s[key], device: std.get(s, 'device', 'cpu') } },
        local keys = [k for k in ['first', 'second', 'fallback'] if std.objectHas(s, k)],
        type: 'ClusteringParticleTree',
        name: name,
        data: {
            graph: std.get(s, 'graph', graph),
            near: $.near,
            near_fallback: $.near_fallback,
            [if std.objectHas(s, 'dump') then 'dump']: s.dump,
        } + { [k]: wc.tn(net(k)) for k in keys }
          + { [k]: ia.detectors[det][k] for k in std.objectFields(ia.detectors[det]) if k != 'strictness' },
        uses: [net(k) for k in keys],
    },
}
