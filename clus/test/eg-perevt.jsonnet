// Test job of the port (pr_ml doc 117): ML_PR's test job (mlpr-perevt.jsonnet: the network and the pieces on a saved point tree) with
// ClusteringEgBuild behind it, which writes the graph file.  Arguments as there, and graph = the file to write.
// The network's part needs model and pairs: without them there are no pieces, and the builder refuses.
local job = import 'mlpr-perevt.jsonnet';
local wc = import 'wirecell.jsonnet';
function(det, input, graph, model, pairs, dump='', seed_text='', device='cpu', output_dir='.', run=1, subrun=1, event=1, trigger_offset_us=0, trigger_offset_top_us=null, drift_speed_mmus=null, chain=false, no_flash=true, anode_indices=null)
    local parts = job(det=det, input=input, dump=dump, model=model, pairs=pairs, seed_text=seed_text, device=device, output_dir=output_dir, run=run, subrun=subrun,
                      event=event, trigger_offset_us=trigger_offset_us, trigger_offset_top_us=trigger_offset_top_us, drift_speed_mmus=drift_speed_mmus, chain=chain,
                      no_flash=no_flash, anode_indices=anode_indices);
    local eg = { type: 'ClusteringEgBuild', name: 'eg', data: { output: graph } };
    std.flattenArrays([
        if c.type == 'MultiAlgBlobClustering' then [eg, c { data+: { pipeline+: [wc.tn(eg)] } }] else [c]
        for c in parts
    ])
