// Test job of the port (pr_ml doc 109): load a job's own saved point tree (r_out/pr-pctree.tar.gz) and run ClusteringMlpr alone on it.
// It is the detector's per-event PR job with an empty pipeline and this one visitor put in; nothing is clustered or fitted again.
//
// wcsonnet -A det=pdhd -A input=<tree> -A trigger_offset_us=249.562 -A dump=<npz> [-A model=<e1.ts> -A pairs=<json> -A seed_text=<text>] ...
// chain=true: the input is a tree after the light matching (pctree-evt*.tar.gz of run_clus_evt.sh -q -save-pctree); the job then marks the
// clusters without a flash, corrects the positions and builds the graph's clouds before the visitor runs.
// image=<folder>, with chain: the network's own image (cluster files of the second imaging, see images in mlpr.jsonnet) takes the place of the
// first one after the light matching.  Without it the network reads images it was not trained on.
// lifetime_correction=false: real data (Xin's O783).
// (numbers with --tla-code)
local mlpr = import 'pgrapher/common/mlpr.jsonnet';
local wc = import 'wirecell.jsonnet';
local jobs = {
    pdhd: import 'pgrapher/experiment/pdhd/wct-pr-perevt.jsonnet',
    pdvd: import 'pgrapher/experiment/protodunevd/wct-pr-perevt.jsonnet',
    sbnd: import 'pgrapher/experiment/sbnd/wct-pr-perevt.jsonnet',
    fdhd: import 'pgrapher/experiment/dune10kt-1x2x6/wct-pr-perevt.jsonnet',
};
// FD-VD has no per-event PR job in the toolkit: the clustering node alone, on the toolkit's FD-VD geometry
local fdvd_job(input, output_dir, run, subrun, event, anode_indices) =
    local g = import 'pgraph.jsonnet';
    local tools = (import 'pgrapher/common/tools.jsonnet')(import 'pgrapher/experiment/fdvd/params.jsonnet');
    local anodes = if anode_indices == null then tools.anodes else [tools.anodes[i] for i in anode_indices];
    local dv = (import 'pgrapher/experiment/fdvd/clus.jsonnet')(import 'pgrapher/experiment/fdvd/params.jsonnet', anodes).dv;
    local graph = g.pipeline([
        g.pnode({ type: 'TensorFileSource', name: 'tree', data: { inname: input, prefix: 'clustering_' } }, nin=0, nout=1),
        g.pnode({
            type: 'MultiAlgBlobClustering',
            name: 'fdvd',
            data: { inpath: 'pointtrees/%d', outpath: 'pointtrees/%d', perf: true, bee_dir: output_dir, bee_zip: '', use_config_rse: true, runNo: run, subRunNo: subrun,
                    eventNo: event, save_deadarea: false, anodes: [wc.tn(a) for a in anodes], detector_volumes: wc.tn(dv), cluster_id_order: 'tree', pipeline: [] },
        }, nin=1, nout=1, uses=anodes + [dv]),
        g.pnode({ type: 'TensorFileSink', name: 'none', data: { outname: output_dir + '/trash.tar.gz', prefix: 'clustering_', dump_mode: true } }, nin=1, nout=0),
    ]);
    [{ type: 'wire-cell', data: { plugins: ['WireCellGen', 'WireCellPgraph', 'WireCellAux', 'WireCellSio', 'WireCellClus'], apps: ['Pgrapher'] } }]
    + g.uses(graph) + [{ type: 'Pgrapher', data: { edges: g.edges(graph) } }];
function(det, input, dump='', model='', pairs='', seed_text='', device='cpu', output_dir='.', run=1, subrun=1, event=1, trigger_offset_us=0, trigger_offset_top_us=null, drift_speed_mmus=null, chain=false, no_flash=true, anode_indices=null,
         image='', lifetime_correction=true, reality='sim')
    // The jobs' own default speeds are 1.568 (PD-VD) and 1.6 (FD-HD); our simulation needs 1.48073 and 1.60563, or the network's x and
    // lifetime correction are off, without any error
    assert (det != 'pdvd' && det != 'fdhd') || drift_speed_mmus != null : 'give drift_speed_mmus (our simulation: PD-VD 1.48073, FD-HD 1.60563)';
    assert !(chain && (det == 'fdhd' || det == 'fdvd')) : 'chain is for ProtoDUNE and SBND data';
    assert image == '' || chain : 'image goes with chain';
    local steps = if !chain then [] else if image == '' then ['switch_scope', 'steiner']
        else (if det == 'sbnd' then ['switch_scope', 'unmerge_bundle'] else ['switch_scope', 'flag_mains']) + ['unmerge_assoc', 'image_deghost', 'steiner'];
    local own = if image == '' then null else mlpr.images[det];    // the training's values for the second image and the gap filling
    local parts = if own != null && det == 'pdhd'
        then jobs.pdhd(input=input, output_dir=output_dir, run=run, subrun=subrun, event=event, pipeline_names=steps, trigger_offset_us=trigger_offset_us,
                       image_deghost_dir=image, image_deghost_select='all', image_deghost_fill_cluster_t0=true, image_deghost_strip_t0cor_leftover=true,
                       image_deghost_harmonize_3d_keys=true, image_deghost_t0_split=true, retile_deghost=true, retile_deghost_writeback=false,
                       retile_deghost_ml_levels=own.retile_levels, retile_deghost_model_dir=own.model_dir,
                       retile_deghost_cut_max_depth=own.cut_max_depth, steiner_path_filter_own_wpid=true)
        else if own != null && det == 'pdvd'
        then jobs.pdvd(input=input, output_dir=output_dir, run=run, subrun=subrun, event=event, pipeline_names=steps,
                       trigger_offset_bot_us=trigger_offset_us, trigger_offset_top_us=if trigger_offset_top_us == null then trigger_offset_us else trigger_offset_top_us,
                       drift_speed_bot_mmus=drift_speed_mmus, drift_speed_top_mmus=drift_speed_mmus, retile_deghost_scope='all', steiner_ctpc_3d_support_cm=0,
                       image_deghost_dir=image, image_deghost_select='all', image_deghost_fill_cluster_t0=true, image_deghost_strip_t0cor_leftover=true,
                       image_deghost_harmonize_3d_keys=true, image_deghost_t0_split=true, retile_deghost=true, retile_deghost_writeback=false,
                       retile_deghost_ml_levels=own.retile_levels, retile_deghost_model_dir=own.model_dir,
                       retile_deghost_cut_max_depth=own.cut_max_depth, steiner_path_filter_own_wpid=true)
        else if own != null
        then jobs.sbnd(input=input, output_dir=output_dir, run=run, subrun=subrun, event=event, pipeline_names=steps, trigger_offset_us=trigger_offset_us, reality=reality,
                       image_deghost_dir=image, image_deghost_select='all', image_deghost_fill_cluster_t0=true, image_deghost_strip_t0cor_leftover=true,
                       image_deghost_harmonize_3d_keys=true, image_deghost_t0_split=true, retile_deghost=true, retile_deghost_writeback=false,
                       retile_deghost_ml_levels=own.retile_levels, retile_deghost_model_dir=own.model_dir,
                       retile_deghost_cut_max_depth=own.cut_max_depth, steiner_path_filter_own_wpid=true)
        else if det == 'pdvd'
        then jobs.pdvd(input=input, output_dir=output_dir, run=run, subrun=subrun, event=event, pipeline_names=steps,
                       trigger_offset_bot_us=trigger_offset_us, trigger_offset_top_us=if trigger_offset_top_us == null then trigger_offset_us else trigger_offset_top_us,
                       drift_speed_bot_mmus=drift_speed_mmus, drift_speed_top_mmus=drift_speed_mmus)
        else if det == 'fdvd' then fdvd_job(input, output_dir, run, subrun, event, anode_indices)
        else if det == 'fdhd' then jobs.fdhd(input=input, output_dir=output_dir, run=run, subrun=subrun, event=event, pipeline_names=[])
        else if det == 'sbnd' then jobs.sbnd(input=input, output_dir=output_dir, run=run, subrun=subrun, event=event, pipeline_names=steps,
                       trigger_offset_us=trigger_offset_us, reality=reality)
        else jobs[det](input=input, output_dir=output_dir, run=run, subrun=subrun, event=event, pipeline_names=steps,
                       trigger_offset_us=trigger_offset_us);
    local is_mabc(c) = c.type == 'MultiAlgBlobClustering';
    local mabc = [c for c in parts if is_mabc(c)][0];
    local net = if model == '' then null else mlpr.network(model, device);
    local vis = mlpr.points(det, mabc.data.detector_volumes, net, if pairs == '' then null else pairs, seed_text=seed_text, dump=dump,
                            extra=if lifetime_correction then {} else { lifetime: mlpr.no_lifetime_correction });
    local nft = mlpr.no_flash_t0();
    local first = if chain && no_flash then [nft] else [];
    // the components in the order in which they are configured: the visitor after the detector volumes, before the clustering node
    std.flattenArrays([
        if c.type == 'wire-cell' then [c { data+: { plugins+: if net == null then [] else ['WireCellPytorch'] } }]
        else if is_mabc(c) then (if net == null then [] else [net]) + first + [vis { uses:: null }, c { data+: { pipeline: [wc.tn(x) for x in first] + (if chain then super.pipeline else []) + [wc.tn(vis)], bee_zip: '' } }]
        else if det == 'fdhd' && c.type == 'DetectorVolumes' then [c { data+: { metadata: {
            [k]: c.data.metadata[k] + (if k == 'overall' then {} else { drift_speed: drift_speed_mmus * wc.mm / wc.us })
            for k in std.objectFields(c.data.metadata)
        } } }]
        else if chain && c.type == 'CreateSteinerGraph' then [c { data+: { graph_export: true } }]
        else [c]
        for c in parts
    ])
