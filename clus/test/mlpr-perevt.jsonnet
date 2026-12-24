// Test job of the port (pr_ml doc 109): load a job's own saved point tree (r_out/pr-pctree.tar.gz) and run ClusteringMlpr alone on it.
// It is the detector's per-event PR job with an empty pipeline and this one visitor put in; nothing is clustered or fitted again.
//
// wcsonnet -A det=pdhd -A input=<tree> -A trigger_offset_us=249.562 -A dump=<npz> [-A model=<e1.ts> -A pairs=<json> -A seed_text=<text>] ...
// chain=true: the input is a tree after the light matching (pctree-evt*.tar.gz of run_clus_evt.sh -q -save-pctree); the job then marks the
// clusters without a flash, corrects the positions and builds the graph's clouds before the visitor runs.
// (numbers with --tla-code)
local mlpr = import 'pgrapher/common/mlpr.jsonnet';
local wc = import 'wirecell.jsonnet';
local jobs = {
    pdhd: import 'pgrapher/experiment/pdhd/wct-pr-perevt.jsonnet',
    pdvd: import 'pgrapher/experiment/protodunevd/wct-pr-perevt.jsonnet',
    sbnd: import 'pgrapher/experiment/sbnd/wct-pr-perevt.jsonnet',
};
function(det, input, dump='', model='', pairs='', seed_text='', device='cpu', output_dir='.', run=1, subrun=1, event=1, trigger_offset_us=0, trigger_offset_top_us=null, drift_speed_mmus=null, chain=false, no_flash=true)
    // PD-VD: the job's own default speed is 1.568; our simulation needs 1.48073, or the network's x and lifetime correction are off
    assert det != 'pdvd' || drift_speed_mmus != null : 'PD-VD needs drift_speed_mmus (1.48073 in our simulation)';
    local steps = if chain then ['switch_scope', 'steiner'] else [];
    local parts = if det == 'pdvd'
        then jobs.pdvd(input=input, output_dir=output_dir, run=run, subrun=subrun, event=event, pipeline_names=steps,
                       trigger_offset_bot_us=trigger_offset_us, trigger_offset_top_us=if trigger_offset_top_us == null then trigger_offset_us else trigger_offset_top_us,
                       drift_speed_bot_mmus=drift_speed_mmus, drift_speed_top_mmus=drift_speed_mmus)
        else jobs[det](input=input, output_dir=output_dir, run=run, subrun=subrun, event=event, pipeline_names=steps,
                       trigger_offset_us=trigger_offset_us);
    local is_mabc(c) = c.type == 'MultiAlgBlobClustering';
    local mabc = [c for c in parts if is_mabc(c)][0];
    local net = if model == '' then null else mlpr.network(model, device);
    local vis = mlpr.points(det, mabc.data.detector_volumes, net, if pairs == '' then null else pairs, seed_text=seed_text, dump=dump);
    local nft = mlpr.no_flash_t0();
    local first = if chain && no_flash then [nft] else [];
    // the components in the order in which they are configured: the visitor after the detector volumes, before the clustering node
    std.flattenArrays([
        if c.type == 'wire-cell' then [c { data+: { plugins+: if net == null then [] else ['WireCellPytorch'] } }]
        else if is_mabc(c) then (if net == null then [] else [net]) + first + [vis { uses:: null }, c { data+: { pipeline: [wc.tn(x) for x in first] + (if chain then super.pipeline else []) + [wc.tn(vis)], bee_zip: '' } }]
        else if chain && c.type == 'CreateSteinerGraph' then [c { data+: { graph_export: true } }]
        else [c]
        for c in parts
    ])
