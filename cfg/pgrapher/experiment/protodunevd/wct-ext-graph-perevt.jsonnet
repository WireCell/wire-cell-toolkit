// The external graph network in the per-event job, one event (pr_ml doc 109).  It is this detector's PR job (wct-pr-perevt.jsonnet) with the
// settings the network was trained with and this order of steps: clusters without a flash to time 0, the corrected positions, flag_mains,
// the second image, the Steiner graph, the network with its pieces.  Later steps go at the end of pipeline_names.
//
// input   the point tree after the light matching (pctree-evt<N>.tar.gz)
// image   folder with the cluster files of the second imaging: learned ghost removal, keep and cut depth from images.pdvd in
//         pgrapher/common/mlpr.jsonnet.  The network reads wrong classes from the first image, so there is no default
// model, pairs   the network's two files, of one training
// reality 'data' or 'sim', no default: data gets no correction for the electron lifetime (Xin's O783)
// drift_speed_mmus   no default on purpose: that of wct-pr-perevt.jsonnet (1.568) is not our simulation's (1.48073), and a wrong one gives no error
//
// Graph file and track fit (pr_ml docs 117, 119): pipeline_names = [..., 'mlpr', 'eg_build', 'fiducialutils', 'tagger_check_neutrino',
// 'tracking_visitor'] with eg_build={ graph: '<file to write>' } (more keys in pgrapher/common/eg_build.jsonnet) and trackfitting_config,
// pdvd_track_fitting_ext_graph_sim.json of this folder for simulated events, ..._data.json for data (the detector's own diffusion and widths, Xin's
// O787); no default, and the wrong one of the two is refused.
// Interactions, particle tree and stopping muons (pr_ml doc 123): 'interactions' after 'eg_build', 'particle_tree' and then 'stopping_muons' after
// 'tagger_check_neutrino' and before 'tracking_visitor', with interactions={ links: [...] }, particle_tree={ fallback:, first:, second: } and
// stopping_muons={ arrivals: 'sim' } (the files of these names in pgrapher/common).  'entry_points' with entry_points={} between 'interactions' and
// 'particle_tree' gives every interaction a start: a cosmic its upper end; near its lower end the pieces are finer (O1208; off with { cut_lower_end: false }).
// steady  true (default): the steady rules of network, graph builder and track fit (Xin's O821).  false: those rules off (the whole state before 24 December 2026 also needs eg_build={..., ends:'', bodies:'', branches:'', core:'', end_charge:''})
// A new file: no existing job changes.
//
// wcsonnet -A input=<tree> -A image=<folder> -A model=<e1.ts> -A pairs=<pairs.json> -A reality=data -A output_dir=<dir> -S run=.. -S subrun=..
//          -S event=.. -S trigger_offset_bot_us=.. -S trigger_offset_top_us=.. -S drift_speed_mmus=.. -o job.json pgrapher/experiment/protodunevd/wct-ext-graph-perevt.jsonnet
local mlpr = import 'pgrapher/common/mlpr.jsonnet';
local job = import 'pgrapher/experiment/protodunevd/wct-pr-perevt.jsonnet';
local own = mlpr.images.pdvd;
function(input, image, model, pairs, reality, output_dir='.', run=0, subrun=0, event=0, trigger_offset_bot_us, trigger_offset_top_us, drift_speed_mmus,
         readout_window_ticks=10000, stepped_center_fallback=false,
         device='cpu', seed_text='', dump='', save_tensors='', eg_build=null, interactions=null, entry_points=null, particle_tree=null, stopping_muons=null, trackfitting_config='', steady=true,
         pipeline_names=['no_flash_t0', 'switch_scope', 'flag_mains', 'unmerge_assoc', 'image_deghost', 'steiner', 'mlpr'])
    assert reality == 'data' || reality == 'sim' : "reality is 'data' or 'sim'";
    assert !std.member(pipeline_names, 'eg_build') || trackfitting_config != '' : 'eg_build: give trackfitting_config, the settings of the track fit';
    assert !std.endsWith(trackfitting_config, if reality == 'data' then '_ext_graph_sim.json' else '_ext_graph_data.json') : 'trackfitting_config is that of ' + (if reality == 'data' then 'simulation' else 'data');
    assert image != '' : 'image: the folder of the second imaging is needed';
    job(input=input, output_dir=output_dir, run=run, subrun=subrun, event=event, pipeline_names=pipeline_names, save_tensors=save_tensors,
        trigger_offset_bot_us=trigger_offset_bot_us, trigger_offset_top_us=trigger_offset_top_us, drift_speed_bot_mmus=drift_speed_mmus,
        drift_speed_top_mmus=drift_speed_mmus, readout_window_ticks=readout_window_ticks, stepped_center_fallback=stepped_center_fallback,
        retile_deghost_scope='all', steiner_ctpc_3d_support_cm=0,
        interactions=interactions, entry_points=entry_points, particle_tree=particle_tree, stopping_muons=stopping_muons,
        eg_build=if eg_build == null then null else { steady: steady } + eg_build, trackfitting_config=if trackfitting_config == '' then 'pgrapher/experiment/protodunevd/pdvd_track_fitting.json' else trackfitting_config,
        mlpr={ model: model, pairs: pairs, device: device, seed_text: seed_text, dump: dump, lifetime_correction: reality == 'sim', fixed_grid: steady, steady_pieces: steady },
        image_deghost_dir=image, image_deghost_select='all', image_deghost_fill_cluster_t0=true, image_deghost_strip_t0cor_leftover=true,
        image_deghost_harmonize_3d_keys=true, image_deghost_t0_split=true, retile_deghost=true, retile_deghost_writeback=false,
        retile_deghost_ml_levels=own.retile_levels, retile_deghost_model_dir=own.model_dir, retile_deghost_cut_max_depth=own.cut_max_depth,
        steiner_path_filter_own_wpid=true)
