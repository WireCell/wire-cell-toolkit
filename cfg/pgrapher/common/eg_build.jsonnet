// From the pieces of the external graph network to a track fit (pr_ml docs 117, 110, 119): the step 'eg_build' (ClusteringEgBuild, the graph
// file) and the options of TaggerCheckNeutrino that fit that file.  Nothing uses this file unless a job names the step 'eg_build' in its
// pipeline_names => no existing configuration changes.
//
// set (the argument eg_build of the jobs), all optional but graph:
//   graph        the graph file: written by the step, read by the fit
//   path         where a free track end stands: 'two_passes' (default) or 'extra_round' (ExternalPath.h); '' = at the network's key point
//   select       which clusters are fitted.  'event' (default): all, in one fit.  'flash': those whose matched flash lies in the job's beam
//                window (TaggerCheckNeutrino's own selection), for SBND on data (Xin's O780).  Not tested with two bundles in the window
//   bodies       'all' (default since Xin's O823): a shower part of 1000 points and more gets side branches also when no point of it reached the
//                network's start score (body_any); '' = only parts with a start
//   branches     'line': in shower parts of 1000 points and more the side branches keep nearer to the network's track line (body_follow).
//                Default since Xin's O830; '' = off
//   core         'body': the graph file also names every shower's trunk and describes its dense core as a body, with the charge of the image and
//                the segments in it that are not reliable (EgBody.h); no line changes.  Default since Xin's O832; '' = off
//   ends         'charge': a free end with little charge, not a stopping proton's, takes a step of its own (low_charge, low_step_mm).
//                Default since Xin's O822 for the detectors of low_step_mm (SBND, FD-HD, FD-VD) with path 'two_passes'; '' = every end takes
//                the detector's step, as on ProtoDUNE.  Tested on simulation.  low_charge is an absolute charge: compare it
//                with a detector's data before using it there (done for SBND, data 1.10 times simulation: the cut stays)
//   end_charge   'flat' (default since Xin's O831): the charge of a track's last 20 mm is solved with errors that do not grow with the charge
//                (pr_ml doc 119); '' = with the errors of the rest of the track, the state before 24 December 2026.  Clean tracks do not change;
//                the end of a stopping proton gets its charge
//   steady       true (default since Xin's O821): of equal lengths and ways the builder takes the same one whatever the order of the points and the last digits, and
//                places a key point only where its points can fix it (EgBuild.h, Steady); the track fit chooses between equal cases by a
//                fixed rule (its parameter steady).  false: other graphs and fits; the state before O821 is
//                steady=false, ends='', bodies='', branches='', core='', end_charge=''
// A key that is not known stops the compilation.
local wc = import 'wirecell.jsonnet';
{
    // mm back along the track from the network's key point, one number per detector (Xin's O763; pr_ml doc 119)
    step_mm: { sbnd: 0, pdhd: 3.2, pdvd: 0.5, fdhd: 2.7, fdvd: 0.7 },
    // ends='charge' (pr_ml doc 119, O804; SBND and the far detectors, chosen and tested on simulation; ProtoDUNE has no number and is refused):
    // a free end where the first fit gives less than low_charge electrons per mm over the last 20 mm is not a stopping proton's; it takes this
    // step instead (negative = outward).  C++ default 0 = off; the keys are left out when off, and the configuration is then that of before.
    low_charge: 8000,
    low_step_mm: { sbnd: -3, fdhd: -1, fdvd: -1 },

    // charge at a track's end: default 'flat'; end_err_len in mm.  C++ default 0 = off; the key is left out when off
    end_charge: 'flat',
    end_err_len: 20,

    ends(det, set):: std.get(set, 'ends', if std.objectHas($.low_step_mm, det) && std.get(set, 'path', 'two_passes') == 'two_passes' then 'charge' else ''),

    // core='body' (pr_ml doc 109, O825 to O829): cells of a 5 mm grid with a point within 30 mm, 1.5 times the median round straight tracks of the
    // detector (89, 118, 44, 176, 74; simulation, the training's images).  From there on the lines of a shower move with the time grid.
    core_cells: { sbnd: 134, pdhd: 177, pdvd: 66, fdhd: 264, fdvd: 111 },

    checked(set)::
        assert std.isObject(set) && std.objectHas(set, 'graph') : "the step 'eg_build' needs eg_build={graph:}";
        assert std.length(std.setDiff(std.objectFields(set), ['bodies', 'branches', 'core', 'end_charge', 'ends', 'graph', 'path', 'select', 'steady'])) == 0 : 'eg_build: unknown key among ' + std.toString(std.objectFields(set));
        assert std.member(['event', 'flash'], std.get(set, 'select', 'event')) : "eg_build: select is 'event' or 'flash'";
        assert std.member(['', 'all'], std.get(set, 'bodies', 'all')) : "eg_build: bodies is '' or 'all'";
        assert std.member(['', 'flat'], std.get(set, 'end_charge', $.end_charge)) : "eg_build: end_charge is '' or 'flat'";
        assert std.member(['', 'body'], std.get(set, 'core', 'body')) : "eg_build: core is '' or 'body'";
        assert std.member(['', 'line'], std.get(set, 'branches', 'line')) : "eg_build: branches is '' or 'line'";
        assert std.member(['', 'charge'], std.get(set, 'ends', '')) : "eg_build: ends is '' or 'charge'";
        assert std.get(set, 'ends', '') == '' || std.get(set, 'path', 'two_passes') == 'two_passes' : "eg_build: ends='charge' needs path='two_passes'";
        set,

    // det: the detector, for its number of core='body'.  Without it the default is no core, and core='body' is refused
    step(set, name='pr', det=null):: {
        type: 'ClusteringEgBuild',
        name: name,
        data: { output: $.checked(set).graph, hold_ends: true } + (if std.get(set, 'steady', true) then { tie: 0.001 * wc.mm, spread_places: true } else {})
              + (if std.get(set, 'bodies', 'all') == 'all' then { body_any: 1000 } else {})
              + (if std.get(set, 'core', if det == null then '' else 'body') == 'body' then { core_cells: if det == null then error "eg_build: core='body' needs step(set, det=...)" else $.core_cells[det] } else {})
              + (if std.get(set, 'branches', 'line') == 'line' then { body_follow: 1000 } else {}),
    },

    // added to the data of TaggerCheckNeutrino: the settings of the reference fits (d119_reffit_r3_page.md).  The parameters of the track fit
    // itself (smoothing, faces, widths) stand in the job's trackfitting_config.
    fit(det, set):: {
        pr_fit_only: 'external',
        pr_external_graph: $.checked(set).graph,
        pr_external_max_med_dist: 10,
        pr_external_all_clusters: true,
        pr_external_seg_ids: true,
        pr_external_clustering_points: true,
        pr_external_close_merge: true,
        pr_external_close_merge_mode: 'passes',
        pr_external_vertex_fit: 'keep',
        pr_external_vertex_hold: true,
        [if std.get(set, 'steady', true) then 'pr_external_steady']: true,
        [if std.get(set, 'end_charge', $.end_charge) == 'flat' then 'pr_external_end_err_len']: $.end_err_len,
        [if std.get(set, 'path', 'two_passes') != '' then 'pr_external_path']: std.get(set, 'path', 'two_passes'),
        [if std.get(set, 'path', 'two_passes') != '' then 'pr_external_path_step']: $.step_mm[det],
        [if $.ends(det, set) == 'charge' then 'pr_external_path_low_charge']: $.low_charge,
        [if $.ends(det, set) == 'charge' then 'pr_external_path_low_step']: $.low_step_mm[det],
        [if std.get(set, 'select', 'event') == 'event' then 'pr_external_whole_event' else 'pr_external_selected_only']: true,
        fit_exclusion: false,
        mvfit_robust: false,
    },

    // added to the data of the fit file's writer (step tracking_visitor): segment numbers with room for more than 1000 segments in a cluster;
    // on ProtoDUNE a channel's charge taken once, and places that count the fraction of a wire in the right direction (rec_fraction_sense,
    // the file then has the branch fraction_sense).  SBND's writer needs neither.
    writer(det):: { wide_sid: true } + (if det == 'sbnd' then {} else { proj_channel_once: true, rec_fraction_sense: true }),
}
