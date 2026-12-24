// dune10kt-1x2x6/wct-pr-perevt.jsonnet -- per-event neutrino pattern-recognition job for DUNE FD-HD
// 1x2x6 (pr.jsonnet; wcp-porting-validation wcfm/docs/25).
//
// Input: the all-TPC pctree that wct-clustering.jsonnet writes (save_tensors, TensorFileSink prefix
// 'clustering_').  Output in output_dir: tracking-pr.root (T_tagger, T_kine, trajectory/dQ/dx trees),
// mabc-pr.zip (Bee: clustering-pr, track_fit, shower_track, vertices, the "mc" particle flow) and
// calib-pr-evt<N>.json (pr_display).
//
//   wcsonnet -A input=work/000001_1311/pctree-evt1311.tar.gz -S 'anode_indices=[0,2]' \
//            -A output_dir=work/000001_1311/pr -S run=1 -S subrun=1 -S event=1311 \
//            -o pr.json pgrapher/experiment/dune10kt-1x2x6/wct-pr-perevt.jsonnet
//   wire-cell -l stderr -c pr.json
//
// anode_indices must be the anodes the clustering ran with (the pctree's ctpc_a<A>f<F> sets).
// Light-less SIMULATION only: the first stage bundles the whole event (ClusteringBundleNoLight).
local g = import 'pgraph.jsonnet';
local wc = import 'wirecell.jsonnet';
local tools_maker = import 'pgrapher/common/tools.jsonnet';
local P = import 'pgrapher/experiment/dune10kt-1x2x6/clus_params.jsonnet';
local tools_all = tools_maker(P.params);

// SBND's production order without the Q/L, cosmic-tagger and BDT stages (pr.jsonnet header):
// bundle_no_light before switch_scope; fiducialutils before any tagger; tagger_output after
// tracking_visitor.  protect_bundle (+ its steiner_refresh) is NOT in the default: on FD it splits
// a muon at the z gap between APA columns and the neutrino tagger then fits only the downstream
// piece -- vertex 128 cm (1311) and 115 cm (1308) from the true vertex, 0.6-0.7 cm without it
// (wcfm/docs/25).  Name 'protect_bundle', 'steiner_refresh' (in that order, after
// tagger_check_fc) to run SBND's full order.
local default_pipeline = [
    'bundle_no_light', 'switch_scope', 'steiner', 'fiducialutils', 'tagger_check_fc',
    'tagger_check_neutrino', 'tracking_visitor', 'tagger_output', 'pr_display',
];

function(
    input = 'pctree.tar.gz',
    anode_indices = std.range(0, std.length(tools_all.anodes) - 1),
    output_dir = '',
    run = 1,
    subrun = 1,
    event = 1,
    pipeline_names = default_pipeline,
    trackfitting_config = 'pgrapher/experiment/dune10kt-1x2x6/dune10kt_track_fitting.json',
    pr_bee = true,
    bee_detector = P.bee_detector,
    // '' keeps the inert dump_mode sink (trash-pr.tar.gz); a path writes the post-PR pctree.
    save_tensors = '',
    // pr_ml doc 26 sec 7.3 -- PR-chain crash guards (toolkit f341b874; PDVD S1
    // cosmic1170 / cosmic1176).  pr_alias_invalidate_old: add_segment()
    // invalidates the previous owner of a taken-over edge (doc pr/31 F9).
    // pr_kine_skip_nonfinite: the dQ/dx kinetic energy skips NaN fit points.
    // C++ defaults false; keys suppressed when off => byte-identical config.
    // FLIPPED ON 2026-10-26 (owner: "flip knob by default for future batches"); -S <key>=false restores legacy.
    pr_alias_invalidate_old = true,
    pr_kine_skip_nonfinite = true,
    // pr_ml doc 110: T_proj_data takes the charge and the prediction of a channel once (see pr.jsonnet).  false => key
    // omitted => byte-identical config.
    proj_channel_once = false,
    // rec_fraction_sense (pr_ml doc 117): T_rec_charge pu/pv/pw take a wire's fraction off where the channel numbers fall as the wire
    // numbers rise, and carry the marker branch fraction_sense.  C++ default false.  Key omitted when off => byte-identical config.
    rec_fraction_sense = false,
    // pr_ml doc 29 sec 6.3 (the ML-PR branch): the Steiner-stage retiler's retile_mode and the gapfill retile
    // (see pr.jsonnet).  null / false => keys omitted, no model service, no WireCellPytorch => byte-identical
    // compiled config.  retile_deghost needs retile_deghost_ml_levels (rows [name, width, superwire, threshold]).
    retile_mode = null,
    retile_deghost = false,
    retile_deghost_ml_levels = null,
    retile_deghost_model_dir = 'fm/dune10kt-1x2x6/deghost',
    retile_deghost_model_suffix = '_v2',
    retile_deghost_device = 'cpu',
    retile_deghost_charge_scale = 0.25,
    retile_deghost_repair_q_floor = null,
    retile_deghost_nthreads = 4,
    retile_deghost_dump_dir = null,
    retile_deghost_residual = true,
    retile_deghost_corridor_wires = 1,
    retile_deghost_bridge_planes = 1,
    retile_deghost_gap_min_slices = 2,
    retile_deghost_gap_max_cm = 20,
    retile_deghost_reach_cm = 20,
    retile_deghost_writeback = null,
    // pr_ml doc 34 sec 8.18: Steiner path filter with the terminal's own wire plane, an empty path tree not close.  C++ default false; key omitted when false => byte-identical config.
    steiner_path_filter_own_wpid = false,
    // pr_ml doc 36 sec 2.2-2.3 (E1; toolkit 53de4bf0).  C++ defaults: false / "" / "".  path_filter_skip skips Phase 3 (filter_by_path_constraints); terminals_inject_file replaces Phase 1 by the file's terminals; terminals_dump_file writes the Steiner-step cluster and each phase's terminals (the refresh pass appends .refresh).  Keys omitted when off => byte-identical config.
    steiner_path_filter_skip = false,
    steiner_terminals_inject_file = "",
    steiner_terminals_dump_file = "",
    // pr_ml doc 32 sec C.3: gapfill skips kept cells inside a base cell (C++ true since doc 32 sec C.4; false = doc 131).  null => key omitted.
    retile_deghost_skip_base_subcells = null,
)

local anodes = [tools_all.anodes[i] for i in anode_indices];

local source = g.pnode({
    type: 'TensorFileSource',
    name: 'clus_pctree',
    data: { inname: input, prefix: 'clustering_' },
}, nin=0, nout=1);

local pds = (import 'pgrapher/experiment/dune10kt-1x2x6/particle_dataset.jsonnet')();
local pr_maker = (import 'pgrapher/experiment/dune10kt-1x2x6/pr.jsonnet')(
    output_dir=output_dir, runNo=run, subRunNo=subrun, eventNo=event);
local pr = pr_maker.pr(anodes, pds, pipeline_names, dump=true, tensor_outname=save_tensors,
                       pr_bee=pr_bee, trackfitting_config_file=trackfitting_config,
                       bee_detector=bee_detector,
                       pr_alias_invalidate_old=pr_alias_invalidate_old,
                       pr_kine_skip_nonfinite=pr_kine_skip_nonfinite,
                       proj_channel_once=proj_channel_once,   // pr_ml doc 110
                       rec_fraction_sense=rec_fraction_sense,   // pr_ml doc 117
                       retile_mode=retile_mode,   // pr_ml doc 29 sec 6.3
                       retile_deghost=retile_deghost,
                       retile_deghost_ml_levels=retile_deghost_ml_levels,
                       retile_deghost_model_dir=retile_deghost_model_dir,
                       retile_deghost_model_suffix=retile_deghost_model_suffix,
                       retile_deghost_device=retile_deghost_device,
                       retile_deghost_charge_scale=retile_deghost_charge_scale,
                       retile_deghost_repair_q_floor=retile_deghost_repair_q_floor,
                       retile_deghost_nthreads=retile_deghost_nthreads,
                       retile_deghost_dump_dir=retile_deghost_dump_dir,
                       retile_deghost_residual=retile_deghost_residual,
                       retile_deghost_corridor_wires=retile_deghost_corridor_wires,
                       retile_deghost_bridge_planes=retile_deghost_bridge_planes,
                       retile_deghost_gap_min_slices=retile_deghost_gap_min_slices,
                       retile_deghost_gap_max_cm=retile_deghost_gap_max_cm,
                       retile_deghost_reach_cm=retile_deghost_reach_cm,
                       retile_deghost_writeback=retile_deghost_writeback,
                       steiner_path_filter_own_wpid=steiner_path_filter_own_wpid,
                       steiner_path_filter_skip=steiner_path_filter_skip,
                       steiner_terminals_inject_file=steiner_terminals_inject_file,
                       steiner_terminals_dump_file=steiner_terminals_dump_file,
                       retile_deghost_skip_base_subcells=retile_deghost_skip_base_subcells);

local graph = g.pipeline([source, pr]);

local app = { type: 'Pgrapher', data: { edges: g.edges(graph) } };
local cmdline = {
    type: 'wire-cell',
    data: {
        plugins: ['WireCellGen', 'WireCellPgraph', 'WireCellAux', 'WireCellSio',
                  'WireCellSigProc', 'WireCellImg', 'WireCellClus', 'WireCellRoot']
                 + (if retile_deghost then ['WireCellPytorch'] else []),   // pr_ml doc 29 sec 6.3
        apps: ['Pgrapher'],
    },
};

[cmdline] + g.uses(graph) + [app]
