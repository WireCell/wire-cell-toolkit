// The external graph network inside the toolkit (pr_ml doc 109, port stages A to C): settings of S12 seed 2 and the component
// ClusteringMlpr.  Nothing imports this file unless a job asks for the network => no existing configuration changes.
//
// The numbers belong to the network (frozen, Xin's O759) or to our simulation:
//   unit             median charge per point in the training, one per detector.  Never compute it again.
//   class_weights    the training log's, the first one replaced by 1
//   lifetime, drift_volumes   pr_ml/s0/lifetime_r3.py and lifetime_xresp.tsv (cdf17bf6)
//   extra_time       FD-HD only: 1.819 us off the network's x (Xin's O718)
// The drift speed and the trigger offset are NOT here: the component takes them from the job's detector volumes.
local wc = import 'wirecell.jsonnet';

{
    detectors: {
        pdhd: { unit: 4175.9404296875, lifetime: 35.0 * wc.ms, drift_volumes: [{ dirx: 1, x_response: -3430.465 * wc.mm, x_anode: -3520.945 * wc.mm, x_cathode: -1.5875 * wc.mm }, { dirx: -1, x_response: -3716.335 * wc.mm, x_anode: -3625.855 * wc.mm, x_cathode: -7145.2125 * wc.mm }, { dirx: 1, x_response: 3716.335 * wc.mm, x_anode: 3625.855 * wc.mm, x_cathode: 7145.2125 * wc.mm }, { dirx: -1, x_response: 3430.465 * wc.mm, x_anode: 3520.945 * wc.mm, x_cathode: 1.5875 * wc.mm }] },
        pdvd: { unit: 8626.2919921875, lifetime: 17.2 * wc.ms, drift_volumes: [{ dirx: 1, x_response: -3234.5 * wc.mm, x_anode: -3399.1 * wc.mm, x_cathode: -30 * wc.mm }, { dirx: -1, x_response: 3234.5 * wc.mm, x_anode: 3399.1 * wc.mm, x_cathode: 30 * wc.mm }] },
        sbnd: { unit: 4521.4755859375, lifetime: 35.0 * wc.ms, drift_volumes: [{ dirx: 1, x_response: -1920.5 * wc.mm, x_anode: -2014.5 * wc.mm, x_cathode: -4.5 * wc.mm }, { dirx: -1, x_response: 1920.5 * wc.mm, x_anode: 2014.5 * wc.mm, x_cathode: 4.5 * wc.mm }] },
        fdhd: { unit: 3333.17529296875, lifetime: 10.4 * wc.ms, drift_volumes: [{ dirx: 1, x_response: 130.0155 * wc.mm, x_anode: 39.5355 * wc.mm, x_cathode: 3629.1625 * wc.mm }, { dirx: -1, x_response: -130.0155 * wc.mm, x_anode: -39.5355 * wc.mm, x_cathode: -3629.1625 * wc.mm }], extra_time: 1.819 * wc.us },
        fdvd: { unit: 6973.53076171875, lifetime: 10.4 * wc.ms, drift_volumes: [{ dirx: -1, x_response: 3069.7 * wc.mm, x_anode: 3234.3 * wc.mm, x_cathode: -3250 * wc.mm }] },
    },
    // Real data: no correction of the charge for the electron lifetime for now (Xin's O783).  Endless => the factor is exactly 1.
    // Give it as lifetime in extra; simulated events keep the detector's value above.
    no_lifetime_correction: 1e18 * wc.ms,

    // The images the network was trained on (ProtoDUNE and SBND): made a second time with the learned ghost removal and put in place of
    // the first ones after the light matching (ClusteringImageDeghost), with gaps filled at the Steiner step.  The far detectors have only
    // the one image.  keep and cut_max_depth: pr_ml doc 53 sec 5.9, STRICTER than the model folders' levels.json.  The imaging job takes
    // them as   deghost_w9ft=true deghost_w9ft_keep=<keep> ml_cut_max_depth=<cut_max_depth>
    // retile_levels: the gap filling keeps the stored values, as in the training.
    images: {
        pdhd: { keep: 3.300338, cut_max_depth: 14, model_dir: 'fm/protodunehd/deghost_w9ft', retile_levels: import 'fm/protodunehd/deghost_w9ft/levels.json' },
        pdvd: { keep: 2.712231, cut_max_depth: 14, model_dir: 'fm/protodunevd/deghost_w9ft', retile_levels: import 'fm/protodunevd/deghost_w9ft/levels.json' },
        sbnd: { keep: 0.806388, cut_max_depth: 14, model_dir: 'fm/sbnd/deghost_w9ft', retile_levels: import 'fm/sbnd/deghost_w9ft/levels.json' },
    },
    class_weights: [1.0, 0.6392187476158142, 50.60921859741211, 1.177954912185669, 3.3925018310546875, 7.972521781921387, 2.6894941329956055],

    // The network's cells at fixed places of the detector (pr_ml doc 109, d109_fixed_grid_REG_r1.md).  Cell and coarsest cell are the
    // network's own (six levels); the offset keeps the cell faces away from the wire lattices.  Used only with the key fixed_grid of step().
    fixed_grid: { cell: 5 * wc.mm, coarsest: 160 * wc.mm, offset: 4.1 * wc.mm },

    // A cluster without a matched flash gets the time 0 and the mark "no_flash".  First in the pipeline, before switch_scope.
    no_flash_t0(name='mlpr', extra={}):: { type: 'ClusteringNoFlashT0', name: name, data: extra },

    // The network as a service.  model: the exported module (e1.ts); device: "cpu", "gpu" or "gpuN".
    network(model, device='cpu', name='mlpr'):: {
        type: 'TorchTensorSetService',
        name: name,
        data: { model: model, device: device },
    },

    // The visitor.  dv: the job's detector volumes object, or its type:name.  forward: the object of network(), or null for the inputs only.
    // pair_weights: file with the pair network, or null for no pieces.
    points(det, dv, forward=null, pair_weights=null, name='mlpr', seed_text='', dump='', extra={}):: {
        type: 'ClusteringMlpr',
        name: name,
        data: {
            detector: det,
            detector_volumes: if std.isString(dv) then dv else wc.tn(dv),
            [if forward != null then 'forward']: wc.tn(forward),
            [if forward != null then 'class_weights']: $.class_weights,
            [if pair_weights != null then 'pair_weights']: pair_weights,
            [if seed_text != '' then 'seed_text']: seed_text,
            [if dump != '' then 'dump']: dump,
        } + $.detectors[det] + extra,
        uses: (if std.isString(dv) then [] else [dv]) + (if forward != null then [forward] else []),
    },

    // The step 'mlpr' of the PR jobs (cm_by_name in pdhd/pr.jsonnet, protodunevd/pr.jsonnet, sbnd/clus.jsonnet).  dv: the job's detector
    // volumes object.  set: model and pairs (files of one training) are needed; device ('cpu'), lifetime_correction (true; false on data,
    // Xin's O783), fixed_grid (false; true: the network's cells fixed to the detector), steady_pieces (false; true: the pieces depend on places only), job_trigger_offset
    // (false; true: the job's detector volumes carry the detector's trigger offset themselves, FD-HD 1.819 us, so extra_time is not taken off again), seed_text and dump are optional.  A key that is not known stops the compilation.
    step(det, dv, set)::
        local known = ['device', 'dump', 'fixed_grid', 'job_trigger_offset', 'lifetime_correction', 'model', 'pairs', 'seed_text', 'steady_pieces'];
        assert std.isObject(set) && std.objectHas(set, 'model') && std.objectHas(set, 'pairs') : "the step 'mlpr' needs mlpr={model:, pairs:}";
        assert std.length(std.setDiff(std.objectFields(set), known)) == 0 : 'mlpr: unknown key among ' + std.toString(std.objectFields(set));
        $.points(det, dv, $.network(set.model, std.get(set, 'device', 'cpu'), 'mlpr'), set.pairs, name='pr', seed_text=std.get(set, 'seed_text', ''),
                 dump=std.get(set, 'dump', ''),
                 extra=(if std.get(set, 'lifetime_correction', true) then {} else { lifetime: $.no_lifetime_correction })
                       + (if std.get(set, 'fixed_grid', false) then { fixed_grid: $.fixed_grid } else {})
                       + (if std.get(set, 'steady_pieces', false) then { steady_pieces: true } else {})
                       + (if std.get(set, 'job_trigger_offset', false) then { extra_time: 0 } else {})),
}
