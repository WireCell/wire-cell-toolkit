// Test job of the port (pr_ml doc 109): load a job's own saved point tree (r_out/pr-pctree.tar.gz) and run ClusteringMlpr alone on it.
// It is the detector's per-event PR job with an empty pipeline and this one visitor put in; nothing is clustered or fitted again.
//
// wcsonnet -A det=pdhd -A input=<tree> -A trigger_offset_us=249.562 -A dump=<npz> [-A model=<e1.ts> -A pairs=<json> -A seed_text=<text>] ...
// (numbers with --tla-code)
local mlpr = import 'pgrapher/common/mlpr.jsonnet';
local wc = import 'wirecell.jsonnet';
local jobs = {
    pdhd: import 'pgrapher/experiment/pdhd/wct-pr-perevt.jsonnet',
    pdvd: import 'pgrapher/experiment/protodunevd/wct-pr-perevt.jsonnet',
    sbnd: import 'pgrapher/experiment/sbnd/wct-pr-perevt.jsonnet',
};
function(det, input, dump='', model='', pairs='', seed_text='', device='cpu', output_dir='.', run=1, subrun=1, event=1, trigger_offset_us=0, job={})
    local parts = jobs[det](input=input, output_dir=output_dir, run=run, subrun=subrun, event=event, trigger_offset_us=trigger_offset_us,
                            pipeline_names=[]);
    local is_mabc(c) = c.type == 'MultiAlgBlobClustering';
    local mabc = [c for c in parts if is_mabc(c)][0];
    local net = if model == '' then null else mlpr.network(model, device);
    local vis = mlpr.points(det, mabc.data.detector_volumes, net, if pairs == '' then null else pairs, seed_text=seed_text, dump=dump);
    // the components in the order in which they are configured: the visitor after the detector volumes, before the clustering node
    std.flattenArrays([
        if c.type == 'wire-cell' then [c { data+: { plugins+: if net == null then [] else ['WireCellPytorch'] } }]
        else if is_mabc(c) then (if net == null then [] else [net]) + [vis { uses:: null }, c { data+: { pipeline: [wc.tn(vis)], bee_zip: '' } }]
        else [c]
        for c in parts
    ])
