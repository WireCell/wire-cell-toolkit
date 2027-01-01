// The external graph network in the per-event job, one event (pr_ml doc 109).  It is this detector's PR job (wct-pr-perevt.jsonnet) with the
// settings the network was trained with and this order of steps: clusters without a flash to time 0, the corrected positions, unmerge_bundle,
// the second image, the Steiner graph, the network with its pieces.  Later steps go at the end of pipeline_names.
//
// input   the point tree after the light matching (pctree-evt<N>.tar.gz)
// image   folder with the cluster files of the second imaging: learned ghost removal, keep and cut depth from images.sbnd in
//         pgrapher/common/mlpr.jsonnet.  The network reads wrong classes from the first image, so there is no default
// model, pairs   the network's two files, of one training
// reality 'data' or 'sim', no default: data gets no correction for the electron lifetime (Xin's O783)
//
// Graph file and track fit (pr_ml docs 117, 119): pipeline_names = [..., 'mlpr', 'eg_build', 'fiducialutils', 'tagger_check_neutrino',
// 'tracking_visitor'] with eg_build={ graph: '<file to write>' } (more keys in pgrapher/common/eg_build.jsonnet) and trackfitting_config,
// (clusters fitted: all on simulation; on data those with a matched flash in the beam window, Xin's O780, not tested yet: key select)
// sbnd_track_fitting_ext_graph_sim.json of this folder for simulated events, ..._data.json for data (the detector's own diffusion and widths, Xin's
// O787); no default, and the wrong one of the two is refused.
// Free track ends with little charge take a step of their own, on data too: the charge per mm of 48 data events is 1.10 times that of
// simulation, and the cut stays (pr_ml doc 109, d109_sbndscale_RESULT_r1.md; O822).  eg_build={..., ends:''} switches it off.
// steady  true (default): the steady rules of network, graph builder and track fit (Xin's O821).  false: those rules off (the whole state before 24 December 2026 also needs eg_build={..., ends:'', bodies:'', branches:'', core:'', end_charge:''})
// Input points of the vertex network (pr_ml doc 121): 'vertex_tracks' after 'tagger_check_neutrino' in pipeline_names, with
// vertex_tracks={ output: '<npz file to write>' } (pgrapher/common/vertex_tracks.jsonnet).
// Interactions (pr_ml doc 123): 'interactions' after 'eg_build' in pipeline_names, with interactions={ links: ['<network file>', ...] }
// (pgrapher/common/interactions.jsonnet).  Particle tree (pr_ml doc 123): 'particle_tree' after 'tagger_check_neutrino' and before
// 'tracking_visitor', with particle_tree={ fallback:, first:, second: } (pgrapher/common/particle_tree.jsonnet).
// A new file: no existing job changes.
//
// wcsonnet -A input=<tree> -A image=<folder> -A model=<e1.ts> -A pairs=<pairs.json> -A reality=data -A output_dir=<dir> -S run=.. -S subrun=..
//          -S event=.. -o job.json pgrapher/experiment/sbnd/wct-ext-graph-perevt.jsonnet
local mlpr = import 'pgrapher/common/mlpr.jsonnet';
local job = import 'pgrapher/experiment/sbnd/wct-pr-perevt.jsonnet';
local own = mlpr.images.sbnd;
function(input, image, model, pairs, reality, output_dir='.', run=0, subrun=0, event=0, trigger_offset_us=null,
         device='cpu', seed_text='', dump='', save_tensors='', eg_build=null, vertex_tracks=null, interactions=null, particle_tree=null, trackfitting_config='', steady=true,
         pipeline_names=['no_flash_t0', 'switch_scope', 'unmerge_bundle', 'unmerge_assoc', 'image_deghost', 'steiner', 'mlpr'])
    assert reality == 'data' || reality == 'sim' : "reality is 'data' or 'sim'";
    assert !std.member(pipeline_names, 'eg_build') || trackfitting_config != '' : 'eg_build: give trackfitting_config, the settings of the track fit';
    assert !std.endsWith(trackfitting_config, if reality == 'data' then '_ext_graph_sim.json' else '_ext_graph_data.json') : 'trackfitting_config is that of ' + (if reality == 'data' then 'simulation' else 'data');
    assert image != '' : 'image: the folder of the second imaging is needed';
    job(input=input, output_dir=output_dir, run=run, subrun=subrun, event=event, pipeline_names=pipeline_names, save_tensors=save_tensors,
        trigger_offset_us=trigger_offset_us, reality=reality, vertex_tracks=vertex_tracks, interactions=interactions, particle_tree=particle_tree,
        eg_build=if eg_build == null then null else { select: if reality == 'data' then 'flash' else 'event', steady: steady } + eg_build, trackfitting_config=if trackfitting_config == '' then 'pgrapher/experiment/sbnd/sbnd_track_fitting.json' else trackfitting_config,
        mlpr={ model: model, pairs: pairs, device: device, seed_text: seed_text, dump: dump, lifetime_correction: reality == 'sim', fixed_grid: steady, steady_pieces: steady },
        image_deghost_dir=image, image_deghost_select='all', image_deghost_fill_cluster_t0=true, image_deghost_strip_t0cor_leftover=true,
        image_deghost_harmonize_3d_keys=true, image_deghost_t0_split=true, retile_deghost=true, retile_deghost_writeback=false,
        retile_deghost_ml_levels=own.retile_levels, retile_deghost_model_dir=own.model_dir, retile_deghost_cut_max_depth=own.cut_max_depth,
        steiner_path_filter_own_wpid=true)
