// Which image points belong to one interaction: the step 'interactions' (ClusteringInteractions; pr_ml doc 123, O1139).  It stands behind
// 'eg_build', whose graph file it reads, and writes two clouds into the clusters' data.  Nothing uses this file unless a job names the step
// in its pipeline_names => no existing configuration changes.
//
// set (the argument interactions of the jobs):
//   links     the files of the link networks, a list; needed.  Their logits are averaged.  The choice of pr_ml doc 92, O1129: trainings 1, 2, 3
//   graph     the graph file; default that of eg_build
//   device    'cpu' (default), 'gpu' or 'gpuN'
//   cluster_times   file with the clusters' times, for simulated trees whose clusters carry none: the same as the network step's
//   dump      npz file with what went in and came out, for tests
// A key that is not known stops the compilation.
//
// The numbers belong to the networks' training and are those of its Python chain (geometry.json of pr_ml doc 123); do not take them from elsewhere:
//   volumes       anode, cathode and drift direction (+1: the cathode lies at larger x), and the faces [apa, face] of its anode.  The order counts
//   past_cathode  longest drift beyond the cathode inside the readout window; not given where there is no such end
//   strictness    fixed for each detector.  ProtoDUNE: 0, the value of the stored counts on events these networks did not train on (pr_ml doc 92,
//                 entry R, addition 53); A PROPOSAL, Xin decides with the count of the entry points.  Only simulation with true times was counted
local wc = import 'wirecell.jsonnet';
{
    local both(n, face) = [[a, face] for a in std.range(0, n - 1)],
    detectors: {
        sbnd: {
            strictness: 2.0,
            volumes: [{ anode_x: -2014.5 * wc.mm, cathode_x: -4.5 * wc.mm, drift_sign: 1, faces: [[0, 0]] },
                      { anode_x: 2014.5 * wc.mm, cathode_x: 4.5 * wc.mm, drift_sign: -1, faces: [[1, 0]] }],
            past_cathode: 339.4410095214844 * wc.mm,
        },
        fdhd: {
            strictness: 0.0,
            volumes: [{ anode_x: -39.5355 * wc.mm, cathode_x: -3629.1625 * wc.mm, drift_sign: -1, faces: both(12, 1) },
                      { anode_x: 39.5355 * wc.mm, cathode_x: 3629.1625 * wc.mm, drift_sign: 1, faces: both(12, 0) }],
        },
        fdvd: {
            strictness: 0.75,
            volumes: [{ anode_x: 3234.2999999999997 * wc.mm, cathode_x: -3250.0 * wc.mm, drift_sign: -1, faces: both(112, 0) }],
        },
        pdhd: {
            strictness: 0.0,
            volumes: [{ anode_x: -3520.945 * wc.mm, cathode_x: -1.587500000000091 * wc.mm, drift_sign: 1, faces: [[0, 0], [2, 0]] },
                      { anode_x: 3520.945 * wc.mm, cathode_x: 1.587500000000091 * wc.mm, drift_sign: -1, faces: [[1, 1], [3, 1]] }],
            past_cathode: 1174.3515380859371 * wc.mm,
        },
        pdvd: {
            strictness: 0.0,
            local both_faces(first) = [[a, f] for a in std.range(first, first + 3) for f in [0, 1]],
            volumes: [{ anode_x: -3399.1 * wc.mm, cathode_x: -30.0 * wc.mm, drift_sign: 1, faces: both_faces(0) },
                      { anode_x: 3399.1 * wc.mm, cathode_x: 30.0 * wc.mm, drift_sign: -1, faces: both_faces(4) }],
            past_cathode: 1317.298461914063 * wc.mm,
        },
    },

    checked(set)::
        assert std.isObject(set) && std.objectHas(set, 'links') && std.isArray(set.links) && std.length(set.links) > 0 : "the step 'interactions' needs interactions={links: [files]}";
        assert std.length(std.setDiff(std.objectFields(set), ['cluster_times', 'device', 'dump', 'graph', 'links'])) == 0 : 'interactions: unknown key among ' + std.toString(std.objectFields(set));
        set,

    step(det, set, graph='', name='pr'):: {
        local s = $.checked(set),
        local nets = [{
            type: 'TorchTensorSetService',
            name: 'links%d' % k,
            data: { model: s.links[k], device: std.get(s, 'device', 'cpu') },
        } for k in std.range(0, std.length(s.links) - 1)],
        type: 'ClusteringInteractions',
        name: name,
        data: {
            graph: std.get(s, 'graph', graph),
            links: [wc.tn(n) for n in nets],
            [if std.objectHas(s, 'cluster_times') then 'cluster_times']: s.cluster_times,
            [if std.objectHas(s, 'dump') then 'dump']: s.dump,
        } + $.detectors[det],
        uses: nets,
    },
}
