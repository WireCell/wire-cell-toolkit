local wc = import "wirecell.jsonnet";
local g = import "pgraph.jsonnet";
local f = import 'pgrapher/common/funcs.jsonnet';
local clus = import "pgrapher/common/clus.jsonnet";


// Top-level function: parameters overridable by the importing entry point.
//   output_dir: directory for mabc-*.zip and trash-*.tar.gz ('' = ./data)
//   time_offset: event-T0 / readout-tick0 compensation applied by the live
//     BlobSampler when converting slice time to drift x
//     (x = xorig + dirx*(t_slice + time_offset)*drift_speed).  Readout tick0
//     sits at -250us relative to the trigger, so -250us would place
//     trigger-time activity at its true x -- but PDVD has no per-event T0
//     determination, so the default is 0: no activity maps behind the anode
//     and live points stay consistent with the (offset-free) dead sampler.
//     Restore a real value once a T0 measurement exists.
//   relax_containment_filter: make the T0Correction scope filter (used by
//     switch_scope in the all-APA stage) accept containment in ANY sensitive
//     volume instead of each point's own (apa,face) volume.  Without a T0,
//     out-of-time activity apparently sits past the cathode in the opposite
//     drift volume; the strict filter would exclude such clusters from ALL
//     all-APA merge passes (see pdvd/docs/clustering-boundary-merge.md).
//   trigger_offset: per-event light-vs-charge time-base offset (the calibrated
//     PDVD analogue of the PDHD opflash offset_us) applied DOWNSTREAM rather
//     than baked into x_raw -- with time_offset=0 the raw imaging x stays
//     offset-free, and T0Correction (x_t0cor scope) adds (cluster_t0 +
//     trigger_offset) so flash-matched charge lands on the light time base.
//     QLMatching folds the same value into its matching geometry.  Default 0
//     => x_t0cor unchanged (bit-identical).
//   trigger_offset_top: optional separate offset for the TOP drift volume
//     (anodes 4-7).  The PDVD TDE/BDE charge-readout crates open their windows
//     up to ~32 us apart, so the light->charge offset is per crate:
//     trigger_offset = bottom (BDE), trigger_offset_top = top (TDE).  null
//     (default) => trigger_offset everywhere (bit-identical).
function (output_dir='', runNo=1, subRunNo=1, eventNo=1, stepped_center_fallback=false,
          time_offset=0 * wc.us, relax_containment_filter=true,
          trigger_offset=0 * wc.us, trigger_offset_top=null,
          drift_speed_b=null, drift_speed_t=null,
          // PDVD PRODUCTION ON, owner flip 2026-09-03 (doc pdvd/31 round 6).
          // See the knob's comment at bs_live_face below.
          wrapped_channel_charge=true,
          // doc pdvd/133 sec 1.5: MultiAlgBlobClustering "cluster_id_order" for
          // every clustering stage of this job (per face, per APA, per group,
          // all TPC).  'tree' => cluster idents are renumbered 1..N after every
          // clustering step, as SBND's clustering job does.  Without it a
          // cluster created mid-job keeps the unset ident (-1) until the next
          // save, clustering_isolated records -1 as the pre-merge id of all
          // such clusters (save_assoc_id), and the PR's unmerge_assoc pools
          // them into ONE associated cluster (39336: three pieces 46 cm apart).
          // C++ default '' (no renumbering).  null => key omitted =>
          // byte-identical compiled config.
          cluster_id_order=null,
          // pr_ml doc 19 (native MC-truth plumbing, T6): per-point truth labels.
          // truth_point_label=true inserts a TruthPointLabeler between every
          // per-face PointTreeBuilding and its MultiAlgBlobClustering (a
          // ClusterFanout gives it the live ICluster, a DepoFileSource reading
          // truth_depos -- the drifted sim-depos of Stage B -- the IDepoSet),
          // which adds the "truth" local point cloud to every live blob node
          // and the blobtruth / truth_nu / truth_pf tensors, forwarded by the
          // per-face MABC (aux_datatypes).  truth_time_offset / truth_speed are
          // the BlobDepoFill association knobs of the detector's truth tier
          // (PDVD: 372 us, the imaging drift speed); truth_table names the
          // Stage A truth file ('' = particle table from the depos).  false =>
          // the graph, every component and the compiled config are the
          // pre-change bytes.
          truth_point_label=false, truth_depos='', truth_time_offset=0 * wc.us,
          truth_speed=null, truth_table='',
          // doc 20 sec 6.1: fold larg4's negative EM-daughter track ids to the ancestor (C++ default false)
          truth_fold_negative_ids=false,
          // pr_ml doc 23 sec 10: TruthPointLabeler trajectories from the face's drift volume only / one per Geant4 particle; ON by default for truth-label jobs (owner 2026-10-22; C++ default false; false => key omitted => the pre-fix labels)
          truth_polyline_drift_volume_only=true, truth_polyline_per_particle=true,
          // pr_ml doc 24 sec 7: TruthPointLabeler / DepoBlobAssoc point_zero_width -- a depo drifted backward from between the response plane and the wires has zero extent and reached no blob (real charge labelled ghost); ON by default for truth-label jobs (owner 2026-10-23, decision 1A; C++ default false; false => key omitted => the pre-fix labels; unused unless truth_point_label)
          truth_point_zero_width=true,
          // pr_ml doc 25 sec 2.8: shared test per PF node / PFMerger em_fold (C++ default false => key omitted)
          truth_shared_by_pf_node=false, truth_em_fold=false,
          // pr_ml doc 25 sec 4: DepoBlobAssoc extra_smear_long (time, added in quadrature) = the SP charge time filter width
          truth_extra_smear_long=0,
          // pr_ml doc 25 sec 3.2: TruthPointLabeler end_by_pf_node / end_radius (C++ default false / 10 mm => keys omitted when false)
          truth_end_by_pf_node=false, truth_end_radius=10 * wc.mm,
          // pr_ml doc 25 sec 3.2: TruthPointLabeler end_distance (C++ default false => key omitted)
          truth_end_distance=false,
          // pr_ml doc 25 sec 4.2: TruthPointLabeler heat_by_pf_node (C++ default false => key omitted)
          truth_heat_by_pf_node=false,
          // pr_ml doc 25 sec 4.2: TruthPointLabeler kink_tracks_only (C++ default false => key omitted)
          truth_kink_tracks_only=false,
          // pr_ml doc 25 sec 4.2: TruthPointLabeler time_tie_order (C++ default false => key omitted)
          truth_time_tie_order=false,
          // pr_ml O301 (O282 test 2, PD-VD): TruthPointLabeler primary_time -- per-point prim_tid / prim_t, read by
          // ClusteringTruthT0 (C++ default false; false => key omitted => byte-identical compiled config)
          truth_primary_time=false,
          // pr_ml doc 25 sec 6: PFMerger michel_capture_ke_min / michel_stopped_only (C++ default 0 / false => keys omitted)
          truth_michel_capture_ke_min=0, truth_michel_stopped_only=false,
          // pr_ml doc 25 sec 7: TruthPointLabeler real_assoc, the per-plane widths for the blobs the time-width run leaves empty
          // (C++ default absent; 0 / 0 => key omitted => byte-identical)
          truth_real_tran_collection=0, truth_real_tran_induction=0,
          // pr_ml doc 25 sec 7.4: refinement only among PF nodes holding >= this share of the blob (C++ default 0 => key omitted)
          truth_refine_min_frac=0)

// Calibrated from PDVD data (anode->cathode crossing tracks: reconstructed drift
// x-span vs the collection-plane->cathode-surface distance 338.55 cm; cathode
// surface corrected 2.54->3.0 cm, so 1.57->1.568, v proportional to D); was 1.6.
// See pdvd/docs/clus-workflow.md (drift-velocity calibration).
local drift_speed = 1.568 * wc.mm / wc.us;
// Optional per-side calibrated speeds (sec 8.12 of
// pdvd-anode-time-consistency.md): bottom volume = anodes 0-3, top = 4-7.
// null => the common legacy value above; compiled config byte-identical when
// both are null.  These feed BOTH the per-face BlobSampler (x_raw) and the
// dvm blocks below (T0Correction / grouping x_t0cor) from the same resolved
// value, so the two coordinates cannot drift apart.
local drift_speed_bot = if drift_speed_b == null then drift_speed else drift_speed_b;
local drift_speed_top = if drift_speed_t == null then drift_speed else drift_speed_t;
// pr_ml doc 19 T6: the truth association drift speed (BlobDepoFill "speed").
local truth = import "pgrapher/common/truth.jsonnet";
local truth_assoc_speed = if truth_speed == null then drift_speed else truth_speed;

local initial_index = "0";
local index = std.parseInt(initial_index);


local common_coords = ["x", "y", "z"];
local common_corr_coords = ["x_t0cor", "y", "z"];

// Drift-side groups: anodes 0-3 (bottom drift, x0=-341.5cm) and anodes 4-7
// (top drift, x0=+341.5cm).  Each anode's two faces fold into its group
// automatically (routing is per-anode via wpid.apa()).  These define both the
// stage-3 per-drift-group clustering scope (clus_per_group) and the Bee
// display groups (clustering points + dead-area output in the all-TPC dump),
// so each drift side shows as a single Bee instance.
local apa_drift_groups = [
    { name: "group0123", apas: [0, 1, 2, 3] },
    { name: "group4567", apas: [4, 5, 6, 7] },
];

// Per-drift-side raw-imaging Bee groups (opt-in bee_img_per_side).  Same anode
// split as apa_drift_groups, but named for the display: bottom drift = anodes
// 0-3 (x0=-341.5cm), top drift = anodes 4-7 (x0=+341.5cm).  Routed by physical
// anode (wpid.apa()), NOT by reconstructed x -- the two volumes overlap in the
// pre-T0 apparent-x frame, so only anode membership separates them.  Emitted as
// a second pre-pipeline "img" set => instances img-side-bot / img-side-top in
// the SAME raw coordinate frame as img-global (they join after T0 in
// clustering-global).
local img_side_groups = [
    { name: "side-bot", apas: [0, 1, 2, 3] },
    { name: "side-top", apas: [4, 5, 6, 7] },
];


// ProtoDUNE-VD geometry parameters
// 8 anodes total: anodes 0-3 are bottom drift (centerline x=-3415.5mm, drift in +x direction)
//                 anodes 4-7 are top    drift (centerline x=+3415.5mm, drift in -x direction)
// apa_plane = 16.4mm (physical CRP shield plane, drift-facing boundary of the
// active LAr; 2026-07-13, supersedes the 2026-07-12 U-plane 0.4mm choice --
// see params.jsonnet and pdvd/docs/qlmatch/pdvd-crp-anode-plane-geometry.md),
// cpa_plane = 3385.5mm
// Bottom drift anode face x ~ -3399.1mm, cathode x ~ -30.0mm
// Top    drift anode face x ~  3399.1mm, cathode x ~   30.0mm
local dvm = {
    overall: {
        FV_xmin: -3415.5 * wc.mm,
        FV_xmax:  3415.5 * wc.mm,
        FV_ymin: -3214.0 * wc.mm,  // active -3364.0 mm + 15 cm inset (see clus/docs/clustering-separate-fv.md)
        FV_ymax:  3214.0 * wc.mm,  // active 3364.0 mm - 15 cm inset
        FV_zmin: 150.5 * wc.mm,    // active 0.5 mm + 15 cm inset
        FV_zmax: 2842.5 * wc.mm,   // active 2992.5 mm - 15 cm inset
        FV_xmin_margin: 2 * wc.cm,
        FV_xmax_margin: 2 * wc.cm,
        FV_ymin_margin: 2.5 * wc.cm,
        FV_ymax_margin: 2.5 * wc.cm,
        FV_zmin_margin: 3 * wc.cm,
        FV_zmax_margin: 3 * wc.cm,
        vertical_dir: [0,1,0],
        beam_dir: [0,0,1]
    },
    // Bottom drift (anodes 0-3): anode face at ~-3399.1mm (shield), cathode at ~-30.0mm
    // Both faces share same x-bounds (2-sided CRP, same drift direction)
    a0f0pA: {
        drift_speed: drift_speed_bot,
        tick: 0.5 * wc.us,  // 0.5 mm per tick
        tick_drift: self.drift_speed * self.tick,
        time_offset: time_offset,
        trigger_offset: trigger_offset,
        nticks_live_slice: 4,
        FV_xmin: -3399.1 * wc.mm,
        FV_xmax: -30.0 * wc.mm,
        FV_xmin_margin: 2 * wc.cm,
        FV_xmax_margin: 2 * wc.cm,
    },
    a0f1pA: $.a0f0pA,
    a1f0pA: $.a0f0pA,
    a1f1pA: $.a0f0pA,
    a2f0pA: $.a0f0pA,
    a2f1pA: $.a0f0pA,
    a3f0pA: $.a0f0pA,
    a3f1pA: $.a0f0pA,
    // Top drift (anodes 4-7): cathode at ~30.0mm, anode face at ~3399.1mm (shield)
    a4f0pA: $.a0f0pA + {
        drift_speed: drift_speed_top,
        FV_xmin: 30.0 * wc.mm,
        FV_xmax: 3399.1 * wc.mm,
        // Top volume charge is read by the TDE crate (its own window start).
        trigger_offset: if trigger_offset_top == null then trigger_offset
                        else trigger_offset_top,
    },
    a4f1pA: $.a4f0pA,
    a5f0pA: $.a4f0pA,
    a5f1pA: $.a4f0pA,
    a6f0pA: $.a4f0pA,
    a6f1pA: $.a4f0pA,
    a7f0pA: $.a4f0pA,
    a7f1pA: $.a4f0pA,
};

local anodes_name(anodes, face="") =
    std.join("-", [std.toString(a.data.ident) for a in anodes]) + if face == "" then "" else "-" + std.toString(face);


local detector_volumes(anodes, face="") = {
    "type": "DetectorVolumes",
    "name": "dv-apa" + anodes_name(anodes, face),
    "data": {
        "anodes": [wc.tn(anode) for anode in anodes],
        metadata:
            {overall: dvm["overall"]} +
            {
                [ "a" + std.toString(a.data.ident) + "f0pA" ]:
                    dvm[ "a" + std.toString(a.data.ident) + "f0pA" ]
                for a in anodes
            } +
            {
                [ "a" + std.toString(a.data.ident) + "f1pA" ]:
                    dvm[ "a" + std.toString(a.data.ident) + "f1pA" ]
                for a in anodes
            }
    },
    uses: anodes
};


local pctransforms(dv) = {
    type: "PCTransformSet",
    name: dv.name,
    data: {
        detector_volumes: wc.tn(dv),
        relax_containment_filter: relax_containment_filter,
    },
    uses: [dv]
};



local bs_live_face(apa, face, center_fallback=false, speed=drift_speed, half_pitch=false, min_step_size=null,
                   strategy_name='stepped', wire_product=null, charge_threshold=null) = {
    assert strategy_name == 'stepped' || strategy_name == 'charge_stepped' :
        "bs_live_face: strategy_name must be 'stepped' or 'charge_stepped'",
    type: "BlobSampler",
    name: "live-%s-%d"%[apa, face],
    data: {
        drift_speed: speed,
        time_offset: time_offset,
        // center_fallback: emit one point at the blob center when the stepped
        // grid yields none (tiny 1-wire blobs); default off -> bit-identical.
        // doc pdvd/101: half_pitch (C++ Stepped default false) adds the half-pitch
        // crossings; min_step_size (C++ default 3 wires) is the stepped spacing.
        // Passed only by the PR job's retile samplers (live_sampler); false / null
        // => keys omitted => byte-identical compiled config.
        // doc pdvd/102 (counterpart of pdhd/clus.jsonnet): strategy_name
        // 'charge_stepped' selects the port of the prototype's RETILE sampler,
        // WCPPID::calc_sampling_points(..., disable_mix_dead_cell=false)
        // (prototype ImprovePR3DCluster.cxx:59, CalcPoints.cxx:75-160): every
        // wire of the min/max views when N_max*N_min <= max_wire_product_threshold
        // (C++ 2500), non-stepped wires kept only above charge_threshold_* (C++
        // 4000).  ChargeStepped has no center_fallback.  Default 'stepped' =>
        // this branch is never taken => byte-identical compiled config.
        strategy: if strategy_name == 'charge_stepped' then
                  [{name: "charge_stepped",
                    disable_mix_dead_cell: false,
                    [if min_step_size != null then 'min_step_size']: min_step_size,
                    [if wire_product != null then 'max_wire_product_threshold']: wire_product,
                    [if charge_threshold != null then 'charge_threshold_max']: charge_threshold,
                    [if charge_threshold != null then 'charge_threshold_min']: charge_threshold,
                    [if charge_threshold != null then 'charge_threshold_other']: charge_threshold}]
                  else
                  [{name: "stepped", center_fallback: center_fallback,
                    [if half_pitch then 'half_pitch']: true,
                    [if min_step_size != null then 'min_step_size']: min_step_size}],
        extra: [".*wire_index", ".*charge_val", ".*charge_unc", "wpid"],
        // wrapped_channel_charge: read a sampled point's induction charge by
        // channel IDENT when its wire is a wrapped strip's continuation.  PDVD
        // wraps 1568 U/V wires (11.3%) at the CRU boundary; a plane's
        // channels() omits their channels (AnodePlane.cxx:244-247), so the
        // legacy operator[] lookup silently read channels[0] and left both
        // charge_val and charge_unc at 0 -- which calc_charge_wcp reads as "no
        // signal".  BUG FIX, C++ DEFAULT TRUE since 2026-09-06 (doc pdhd/04
        // sec 9); PDVD has passed true here since 2026-09-03 anyway, so this
        // detector's compiled value does not move.  Emitted UNCONDITIONALLY:
        // with a true C++ default the old key-suppression idiom would make
        // `false` unreachable.  See pdvd/docs/nf_sp_img_clus/31_*.md.
        wrapped_channel_charge: wrapped_channel_charge,
    }
};
local bs_dead_face(apa, face) = {
    type: "BlobSampler",
    name: "dead-%s-%d"%[apa, face],
    data: {
        strategy: ["center"],
        extra: [".*"] // want all the extra
    }
};
// The factory used to give blob samplers to ClusteringRetile ("rt").
local bs_rt_face = bs_live_face;


local clus_per_face (
    anode,
    face,
    dump = true,
    bee_dir = "data",
    runNo = 1,
    subRunNo = 1,
    eventNo = 1,
    stepped_center_fallback = false,
    ) =
{

    local dv = detector_volumes([anode], face),
    local pcts = pctransforms(dv),


    local cluster_scope_filter_live = g.pnode({
        type: "ClusterScopeFilter",
        name: "csf-live-%s-%d"%[anode.name, face],
        data: {
            face_index: face,
        }
    }, nin=1, nout=1, uses=[]),

    local cluster_scope_filter_dead = g.pnode({
        type: "ClusterScopeFilter",
        name: "csf-dead-%s-%d"%[anode.name, face],
        data: {
            face_index: face,
        }
    }, nin=1, nout=1, uses=[]),

    local bsl = bs_live_face(anode.name, face, center_fallback=stepped_center_fallback,
                             speed=if anode.data.ident < 4 then drift_speed_bot
                                   else drift_speed_top),
    local bsd = bs_dead_face(anode.name, face),

    local ptb = g.pnode({
        type: "PointTreeBuilding",
        name: "%s-%d"%[anode.name, face],
        data:  {
            samplers: {
                "3d": wc.tn(bsl),
                "dead": wc.tn(bsd),
            },
            multiplicity: 2,
            tags: ["live", "dead"],
            anode: wc.tn(anode),
            face: face,
            detector_volumes: wc.tn(dv),
        }
    }, nin=2, nout=1, uses=[bsl, bsd, dv]),

    // pr_ml doc 19 T6: with truth_point_label the live cluster is fanned out
    // to the PointTreeBuilding and to a TruthPointLabeler that joins the
    // point tree, the cluster and the drifted depos.  Off => the legacy
    // two-node intern, byte-identical.
    local truth_cfo = g.pnode({
        type: 'ClusterFanout',
        name: 'truth-cfo-%s-%d'%[anode.name, face],
        data: { multiplicity: 2 },
    }, nin=1, nout=2),
    local truth_depo_src = g.pnode({
        type: 'DepoFileSource',
        name: 'truth-depos-%s-%d'%[anode.name, face],
        data: { inname: truth_depos, scale: 1 },
    }, nin=0, nout=1),
    local truth_tpl = truth.point_labeler('%s-%d'%[anode.name, face], anode, face, dv,
                                          speed=truth_assoc_speed, time_offset=truth_time_offset,
                                          truth_table=truth_table,
                                          // doc 20 sec 6.1: larg4's negative EM-daughter ids folded to the ancestor; C++ default false => key omitted
                                          extra={[if truth_fold_negative_ids then 'fold_negative_ids']: true,
                                                 [if truth_polyline_drift_volume_only then 'polyline_drift_volume_only']: true,
                                                 [if truth_polyline_per_particle then 'polyline_per_particle']: true,
                                                 [if truth_point_zero_width then 'point_zero_width']: true,
                                                 // pr_ml doc 25 sec 2.8: C++ default false => key omitted
                                                 [if truth_shared_by_pf_node then 'shared_by_pf_node']: true,
                                                 [if truth_em_fold || truth_michel_capture_ke_min != 0 || truth_michel_stopped_only then 'pfmerger']: {
                                                     [if truth_em_fold then 'em_fold']: true,
                                                     // pr_ml doc 25 sec 6: Michel knobs (C++ default 0 / false => keys omitted; pfmerger omitted when all off)
                                                     [if truth_michel_capture_ke_min != 0 then 'michel_capture_ke_min']: truth_michel_capture_ke_min,
                                                     [if truth_michel_stopped_only then 'michel_stopped_only']: true},
                                                 // pr_ml doc 25 sec 4: the charge time filter's width (C++ default 0 => key omitted)
                                                 [if truth_extra_smear_long != 0 then 'extra_smear_long']: truth_extra_smear_long,
                                                 // pr_ml doc 25 sec 3.2: the end flag from the point's own PF node (C++ default false => keys omitted)
                                                 [if truth_end_by_pf_node then 'end_by_pf_node']: true,
                                                 [if truth_end_by_pf_node then 'end_radius']: truth_end_radius,
                                                 // pr_ml doc 25 sec 3.2: d_node_start / d_node_end columns (C++ default false => key omitted)
                                                 [if truth_end_distance then 'end_distance']: true,
                                                 // pr_ml doc 25 sec 4.2: heat targets from the PF nodes (C++ default false => key omitted)
                                                 [if truth_heat_by_pf_node then 'heat_by_pf_node']: true,
                                                 // pr_ml doc 25 sec 4.2: kinks from muons / charged hadrons only (C++ default false => key omitted)
                                                 [if truth_kink_tracks_only then 'kink_tracks_only']: true,
                                                 // pr_ml doc 25 sec 4.2: equal-time depos ordered along the track (C++ default false => key omitted)
                                                 [if truth_time_tie_order then 'time_tie_order']: true,
                                                 // pr_ml O301: per-point Geant4 primary + its start time (C++ default false => key omitted)
                                                 [if truth_primary_time then 'primary_time']: true,
                                                 // pr_ml doc 25 sec 7: real_assoc (key omitted when both widths are 0)
                                                 [if truth_real_tran_collection != 0 || truth_real_tran_induction != 0 then 'real_assoc']: {
                                                     extra_smear_tran_collection: truth_real_tran_collection, extra_smear_tran_induction: truth_real_tran_induction},
                                                 // pr_ml doc 25 sec 7.4: refine_min_frac (key omitted when 0 => byte-identical)
                                                 [if truth_refine_min_frac != 0 then 'refine_min_frac']: truth_refine_min_frac}),
    local cluster2pct = if truth_point_label then g.intern(
        innodes = [cluster_scope_filter_live, cluster_scope_filter_dead],
        centernodes = [truth_cfo, ptb, truth_depo_src],
        outnodes = [truth_tpl],
        edges = [
            g.edge(cluster_scope_filter_live, truth_cfo, 0, 0),
            g.edge(truth_cfo, ptb, 0, 0),
            g.edge(cluster_scope_filter_dead, ptb, 0, 1),
            g.edge(ptb, truth_tpl, 0, 0),
            g.edge(truth_cfo, truth_tpl, 1, 1),
            g.edge(truth_depo_src, truth_tpl, 0, 2),
        ]
    ) else g.intern(
        innodes = [cluster_scope_filter_live, cluster_scope_filter_dead],
        centernodes = [],
        outnodes = [ptb],
        edges = [
            g.edge(cluster_scope_filter_live, ptb, 0, 0),
            g.edge(cluster_scope_filter_dead, ptb, 0, 1)
        ]
    ),
    // local cluster2pct = ptb,

    local face_name = "%s-%d"%[anode.name, face],

    local cm = clus.clustering_methods(prefix=face_name,
                                       detector_volumes=dv,
                                       pc_transforms=pcts,
                                       coords=common_coords),
    local cm_pipeline = [
        cm.pointed(),
        // cm.ctpointcloud(),
        cm.live_dead(dead_live_overlap_offset=2),
        cm.extend(flag=4, length_cut=60*wc.cm, num_try=0, length_2_cut=15*wc.cm, num_dead_try=1),
        cm.regular(name="-one", length_cut=60*wc.cm, flag_enable_extend=false),
        cm.regular(name="_two", length_cut=30*wc.cm, flag_enable_extend=true),
        cm.parallel_prolong(length_cut=35*wc.cm),
        cm.close(length_cut=1.2*wc.cm),
        cm.extend_loop(num_try=3),
        // separate moved to the per-drift-group stage (stage 3)
        cm.connect1(),
        // cm.isolated(),
        // cm.retile(cut_time_low=3*wc.us, cut_time_high=5*wc.us, anodes=[anode], samplers=[clus.sampler(bsl, apa=anode.data.ident, face=face)]),
    ],

    local mabc = g.pnode({
        local name = "%s-%d"%[anode.name, face],
        type: "MultiAlgBlobClustering",
        name: name,
        data:  {
            [if cluster_id_order != null then 'cluster_id_order']: cluster_id_order,  // doc pdvd/133; null => omitted
            // pr_ml doc 19 T6: forward the truth tensors of TruthPointLabeler
            // (C++ default: none).  Key omitted when off => byte-identical.
            [if truth_point_label then 'aux_datatypes']: ['truth_nu', 'truth_pf', 'blobtruth'],
            inpath: "pointtrees/%d",
            outpath: "pointtrees/%d",
            // grouping2file_prefix: "grouping%s-%d"%[anode.name, face],
            perf: true,
            bee_dir: bee_dir, // "data/0/0", // not used
            bee_zip: "%s/mabc-%s-face%d.zip"%[bee_dir, anode.name, face],
            bee_detector: "protodunevd",
            initial_index: index,   // New RSE configuration
            use_config_rse: true,  // Enable use of configured RSE
            runNo: runNo,
            subRunNo: subRunNo,
            eventNo: eventNo,
            save_deadarea: true,
            dead_area_version: 2,  // v2 wrapper (tpc=apa) so the dead slab lands on the correct PDVD anode face
            anodes: [wc.tn(anode)],
            face: face,
            detector_volumes: wc.tn(dv),
            bee_points_sets: [  // New configuration for multiple bee points sets
                {
                    name: "clustering",         // Name of the bee points set
                    detector: "protodunevd",         // Detector name
                    algorithm: "clustering",    // Algorithm identifier
                    pcname: "3d",           // Which scope to use
                    coords: ["x", "y", "z"],    // Coordinates to use
                    individual: true            // Output individual APA/Face
                }
            ],
            pipeline: wc.tns(cm_pipeline),
        }
    }, nin=1, nout=1, uses=[dv, anode, pcts]+cm_pipeline),

    local sink = g.pnode({
        type: "TensorFileSink",
        name: "clus_per_face-%s-%d"%[anode.name, face],
        data: {
            outname: "%s/trash-%s-face%d.tar.gz"%[bee_dir, anode.name, face],
            prefix: "clustering_", // json, numpy, dummy
            dump_mode: true,
        }
    }, nin=1, nout=0),

    local end = if dump
    then g.pipeline([mabc, sink])
    else g.pipeline([mabc]),

    ret :: g.pipeline([cluster2pct, end], "clus_per_face-%s-%d"%[anode.name, face])
}.ret;

local clus_per_apa (
    anode,
    dump = true,
    bee_dir = "data",
    runNo = 1,
    subRunNo = 1,
    eventNo = 1,
    stepped_center_fallback = false,
    // doc pdvd/28 round 2: the SBND Q/L-tail fast flavors (sbnd docs 78/79).
    // po_fast: ProtectOverclustering busy_num_threshold=200 (C++ default 0 =
    // off).  dg_fast: Deghost on the 'ctpc_fast' graph flavor (C++ default
    // 'ctpc').  Both false => the keys are omitted => byte-identical compiled
    // config.
    po_fast = false,
    dg_fast = false,
    // pr_ml doc 25 sec 7.5 (owner 2026-10-25): the per-APA Deghost with empty_view_unique (C++ default false): a point whose
    // per-(face, apa) 2-D view holds no other cluster yet counts as unique, not as a bogus overlap at distance -1.  Off, the
    // per-APA stage deletes every cluster of a face that is not yet seeded (PDVD: the anode's two faces are the y-halves of one
    // CRP; R3 cosmics lose >= 80 % of 42 faces in 36 / 50 events).  false => key omitted => byte-identical compiled config.
    dg_empty_view_unique = false,
    ) =
{
    local cfout_live = g.pnode({
        type:'ClusterFanout',
        name: 'clus_per_apa-cfout_live-%s'%anode.name,
        data: {
            multiplicity: 2
        }}, nin=1, nout=2),

    local cfout_dead = g.pnode({
        type:'ClusterFanout',
        name: 'clus_per_apa-cfout_dead-%s'%anode.name,
        data: {
            multiplicity: 2
        }}, nin=1, nout=2),

    local per_face_pipes = [
        clus_per_face(anode, face=0, dump=false, bee_dir=bee_dir, runNo=runNo, subRunNo=subRunNo, eventNo=eventNo, stepped_center_fallback=stepped_center_fallback),
        clus_per_face(anode, face=1, dump=false, bee_dir=bee_dir, runNo=runNo, subRunNo=subRunNo, eventNo=eventNo, stepped_center_fallback=stepped_center_fallback),
    ],

    local pcmerging = g.pnode({
        type: "PointTreeMerging",
        name: "%s"%[anode.name],
        data:  {
            multiplicity: 2,
            inpath: "pointtrees/%d",
            outpath: "pointtrees/%d",
        }
    }, nin=2, nout=1),

    local dv = detector_volumes([anode]),
    local pcts = pctransforms(dv),

    local cm = clus.clustering_methods(prefix=anode.name,
                                       detector_volumes=dv,
                                       pc_transforms=pcts,
                                       coords=common_coords),
    local cm_pipeline = [
        // dg_fast / po_fast: see the clus_per_apa signature (doc pdvd/28 round 2).
        cm.deghost(graph_name=(if dg_fast then 'ctpc_fast' else null),
                   empty_view_unique=(if dg_empty_view_unique then true else null)),
        cm.protect_overclustering(busy_num_threshold=(if po_fast then 200 else null)),
    ],

    local mabc = g.pnode({
        local name = anode.name,
        type: "MultiAlgBlobClustering",
        name: "clus_per_apa-%s"%[name],
        data:  {
            [if cluster_id_order != null then 'cluster_id_order']: cluster_id_order,  // doc pdvd/133; null => omitted
            inpath: "pointtrees/%d",
            outpath: "pointtrees/%d",
            // grouping2file_prefix: "grouping%s-%d"%[anode.name, face],
            perf: true,
            bee_dir: bee_dir, // "data/0/0", // not used
            bee_zip: "%s/mabc-%s.zip"%[bee_dir, anode.name],
            bee_detector: "protodunevd",
            initial_index: index,   // New RSE configuration
            use_config_rse: true,  // Enable use of configured RSE
            runNo: runNo,
            subRunNo: subRunNo,
            eventNo: eventNo,
            save_deadarea: true,
            dead_area_version: 2,  // v2 wrapper (tpc=apa) so the dead slab lands on the correct PDVD anode face
            anodes: [wc.tn(anode)],
            detector_volumes: wc.tn(dv),
            bee_points_sets: [
                {
                    name: "clustering",
                    detector: "protodunevd",
                    algorithm: "clustering",
                    pcname: "3d",
                    coords: ["x", "y", "z"],
                    individual: false,
                }
            ],
            pipeline: wc.tns(cm_pipeline),
        }
    }, nin=1, nout=1, uses=[anode, dv, pcts]+cm_pipeline),

    local sink = g.pnode({
        type: "TensorFileSink",
        name: "clus_per_apa-%s"%[anode.name],
        data: {
            outname: "%s/trash-%s.tar.gz"%[bee_dir, anode.name],
            prefix: "clustering_", // json, numpy, dummy
            dump_mode: true,
        }
    }, nin=1, nout=0),

    local end = if dump
    then g.pipeline([mabc, sink])
    else g.pipeline([mabc]),

    ret :: g.intern(
        innodes = [cfout_live, cfout_dead],
        centernodes = per_face_pipes + [pcmerging],
        outnodes = [end],
        edges = [
            g.edge(cfout_live, per_face_pipes[0], 0, 0),
            g.edge(cfout_dead, per_face_pipes[0], 0, 1),
            g.edge(cfout_live, per_face_pipes[1], 1, 0),
            g.edge(cfout_dead, per_face_pipes[1], 1, 1),
            g.edge(per_face_pipes[0], pcmerging, 0, 0),
            g.edge(per_face_pipes[1], pcmerging, 0, 1),
            g.edge(pcmerging, end, 0, 0),
        ]
    ),
}.ret;

// Stage 3: per drift-side group (anodes 0-3 bottom drift, anodes 4-7 top
// drift), raw x,y,z coordinates.  Runs the long-range merge family across the
// four CRPs of one drift side, then the topology passes (separate moved here
// from the per-face stage; examine_x_boundary requires all wpids in the group
// to share the same FV_x metadata, true within one drift side).
local clus_per_group (
    anodes,
    group_name,
    dump = true,
    bee_dir = "data",
    runNo = 1,
    subRunNo = 1,
    eventNo = 1,
    // doc pdvd/28 round 2: Deghost 'ctpc_fast' flavor at the group stage too
    // (C++ default 'ctpc'; false => key omitted => byte-identical).
    dg_fast = false,
    // doc pdvd/39 round 2: record what clustering_isolated merged, so the PR
    // job can undo it (cm.unmerge_bundle with id_aname='assoc_cluster_id').
    // cm.isolated() MERGES a main cluster with the small clusters that are near
    // it but NOT connected to it -- the prototype only GROUPS them -- so the STM
    // endpoint finder and the Steiner build walk across empty space into a
    // detached clump (measured on PDVD evt 298595: cluster 109 = a 938-pt body
    // plus nine 5-19 pt fragments at 16-76 cm).  SBND already carries this pair
    // (sbnd/clus.jsonnet cm.isolated(save_assoc_id) + unmerge_assoc); PDVD never
    // saved the provenance, so there was nothing to undo.  Writes the
    // isolated/assoc_cluster_id/assoc_cluster_main perblob arrays ONLY --
    // cluster membership is untouched.  false => both keys omitted =>
    // byte-identical compiled config and byte-identical pctree.
    save_assoc_id = false,
    ) = {
    local nanodes = std.length(anodes),
    local pcmerging = g.pnode({
        type: "PointTreeMerging",
        name: "clus_per_group-%s"%group_name,
        data:  {
            multiplicity: nanodes,
            inpath: "pointtrees/%d",
            outpath: "pointtrees/%d",
            tolerate_missing: true,
        }
    }, nin=nanodes, nout=1),

    local dv = detector_volumes(anodes),
    local pcts = pctransforms(dv),

    local cm = clus.clustering_methods(prefix=group_name,
                                       detector_volumes=dv,
                                       pc_transforms=pcts,
                                       coords=common_coords),
    local cm_pipeline = [
        cm.extend(flag=4, length_cut=60*wc.cm, num_try=0, length_2_cut=15*wc.cm, num_dead_try=1),
        cm.regular(name="1", length_cut=60*wc.cm, flag_enable_extend=false),
        cm.regular(name="2", length_cut=30*wc.cm, flag_enable_extend=true),
        cm.parallel_prolong(length_cut=35*wc.cm),
        cm.close(length_cut=1.2*wc.cm),
        cm.extend_loop(num_try=3),
        // max_hull_points raised from the 10k default: get_hull() bailing silently
        // disabled the separation decision on exactly the clusters that need it
        // (a 102k-pt giant in PDVD 39324 evt 339890 slipped past the earlier 100k).
        cm.separate(use_ctpc=true, max_hull_points=1000000, collinear_recover=true, collinear_interior=true,
                    collinear_member_merge=true,
                    track_repartition=true, band_merge_back=true, band_recarve=true, drift_side_fv_x=true,
                    far_point_x_cut=14*wc.cm, far_point_mid_dis=60*wc.cm, track_recarve=true, dec1_guard_main_angle=45,
                    iso_slab_split=true, tag_family=true, collinear_global_merge=true),
        // MicroBooNE order after separate: connect1 (reconnect dashed-line
        // fragments, e.g. drift-direction tracks split across the group) then
        // deghost (remove ghosts that only the group scope can adjudicate).
        // A PDVD drift group mixes faces by construction (an anode's two
        // faces are the y-halves of one CRP, sharing one drift volume and
        // identical FV_x metadata), so waive the same-face check here and in
        // examine_x_boundary below.
        // empty_view_unique: required at group scope -- see common clus.jsonnet.
        cm.connect1(allow_mixed_faces=true, respect_separate_family=true),
        cm.deghost(allow_mixed_faces=true, empty_view_unique=true,
                   graph_name=(if dg_fast then 'ctpc_fast' else null)),
        cm.examine_x_boundary(allow_mixed_faces=true),
        cm.neutrino(protect_iso_band=true),
        // save_assoc_id: see the clus_per_group argument.  false => key omitted.
        cm.isolated(save_assoc_id=save_assoc_id),
        // examine_bundles() DISABLED at the per-drift-group stage (2026-06-14),
        // matching the PDHD chain.  At this stage (use_flash_t0=false) it only
        // rewrites the "isolated"/"perblob" array (main -1 / associated >=0); it
        // never changes cluster membership.  PDVD runs no Q/L matching, so that
        // perblob array is never consumed downstream -- removing this pass leaves
        // the cluster grouping byte-identical (verified A/B on a PDVD event).  On
        // PDHD the same change fixes a boundary-flag bug where QLMatching flagged
        // only the main sub-cluster; see cfg/.../pdhd/clus.jsonnet and
        // pdhd/docs/clustering-algorithm.md.  Re-enable in all-TPC if needed.
        // cm.examine_bundles(),
    ],

    local mabc = g.pnode({
        type: "MultiAlgBlobClustering",
        name: "clus_per_group-%s"%group_name,
        data:  {
            [if cluster_id_order != null then 'cluster_id_order']: cluster_id_order,  // doc pdvd/133; null => omitted
            inpath: "pointtrees/%d",
            outpath: "pointtrees/%d",
            perf: true,
            bee_dir: bee_dir, // "data/0/0", // not used
            bee_zip: "%s/mabc-%s.zip"%[bee_dir, group_name],
            bee_detector: "protodunevd",
            initial_index: index,   // New RSE configuration
            use_config_rse: true,  // Enable use of configured RSE
            runNo: runNo,
            subRunNo: subRunNo,
            eventNo: eventNo,
            save_deadarea: true,
            dead_area_version: 2,  // v2 wrapper (tpc=apa) so the dead slab lands on the correct PDVD anode face
            // doc pdvd/39 round 2: homogenize the perblob key set so the
            // isolated grouping's provenance pair survives Dataset::append into
            // the next stage and, from there, into the saved pctree -- the
            // serializer silently DROPS heterogeneous keys, and clusters that
            // clustering_isolated never touched have no perblob PC at all.
            // C++ default false; key omitted when off => byte-identical.
            [if save_assoc_id then 'save_assoc_cluster_id']: true,
            anodes: [wc.tn(a) for a in anodes],
            detector_volumes: wc.tn(dv),
            bee_points_sets: [
                {
                    name: "clustering",
                    detector: "protodunevd",
                    algorithm: "clustering",
                    pcname: "3d",
                    coords: ["x", "y", "z"],
                    individual: false,
                }
            ],
            pipeline: wc.tns(cm_pipeline),
        }
    }, nin=1, nout=1, uses=anodes+[dv, pcts]+cm_pipeline),

    local sink = g.pnode({
        type: "TensorFileSink",
        name: "clus_per_group-%s"%group_name,
        data: {
            outname: "%s/trash-%s.tar.gz"%[bee_dir, group_name],
            prefix: "clustering_", // json, numpy, dummy
            dump_mode: true,
        }
    }, nin=1, nout=0),

    local end = if dump
    then g.pipeline([mabc, sink])
    else g.pipeline([mabc]),

    ret :: g.intern(
        innodes = [pcmerging],
        centernodes = [],
        outnodes = [end],
        edges = [
            g.edge(pcmerging, end, 0, 0),
        ]
    ),
}.ret;

// Stage 4: all-TPC, merging the two drift-side groups.  switch_scope applies
// the per-cluster T0 correction (x_t0cor; with no flash matching on PDVD this
// is the apparent x) and its containment scope filter.
local clus_all_tpc (
    anodes,
    ngroups = 2,
    dump = true,
    bee_dir = "data",
    runNo = 1,
    subRunNo = 1,
    eventNo = 1,
    save_opflash = false,
    premerged = false,   // skip the input PointTreeMerging (joint QLMatching already merged)
    // doc pdvd/119: [lo, hi] in MICROSECONDS on the Bee op_t axis; the brightest
    // flash inside is labelled the in-beam flash (op_beam array, Bee "/" key).
    // C++ default: no window.  null => key omitted => byte-identical config.
    bee_beam_window_us = null,
    // doc pdvd/119 sec 8: also write each matched cluster's anode into the op
    // dump (op_cluster_anodes) so the Bee side panel puts the cluster in its
    // own drift volume.  C++ default false.  false => key omitted =>
    // byte-identical config.
    bee_flash_cluster_anodes = false,
    // pr_ml O301 (O282 test 2, PD-VD, MC only): a ClusteringTruthT0 visitor FIRST in this stage gives every labelled
    // cluster its dominant Geant4 primary's start time as cluster_t0 and "flash" = 0, so switch_scope's T0 correction
    // (with the job's trigger_offset_bot_us / trigger_offset_top_us = the lane's t_ref) places it at its true x.
    // PD-VD's lane runs cathode_connect with use_flash_t0 = premerged = false, so no flash gate reads it here.
    // Needs truth_point_label with truth_primary_time.  false => no visitor => byte-identical config.
    truth_t0 = false,
    // pr_ml O324 (rev f, MC only; datalane secs 6.134-6.138): with truth_t0, a SECOND ClusteringTruthT0 ("all_final",
    // t0_only) LAST in this stage re-applies the same rule to the clusters' final membership and sets cluster_t0 only
    // (no "flash", no main flag): the first instance's value is computed before cathode_connect's merges and was found
    // carried to clusters of another membership (PD-HD: 69 of 1,612 labelled clusters).  false => no second visitor =>
    // byte-identical compiled config.  Needs truth_t0.
    truth_t0_restage = false,
    // Tip-touch relaxation for the cathode-crossing connector (see the
    // cm.cathode_connect call below).  null => the C++ defaults leave the
    // relaxation OFF, so the compiled config is byte-identical when unset.
    cc_tip_touch_cut = null,
    cc_tip_touch_angle_cut = null,
    // Cathode-crossing connector distance gates (cm.cathode_connect below).
    // PDVD's cathode is ~6 cm thick, so a genuine crosser's two halves stop at
    // their own cathode face (~+-3 cm) and meet 6-9 cm apart in drift-x -- past
    // the SBND-tuned defaults.  These args default to the CURRENT effective PDVD
    // values (cathode_x_cut=5 cm, drift_cut=8 cm, dis_cut=5 cm), so leaving them
    // unset keeps the compiled config byte-identical; the runner supplies an
    // enlarged census operating point.  All three are always-emitted keys in the
    // common cathode_connect() helper, so pass native internal units here.
    cc_cathode_x_cut = 5*wc.cm,
    cc_drift_cut = 8*wc.cm,
    cc_dis_cut = 5*wc.cm,
    // 6cm-cathode crosser relaxation (cm.cathode_connect below): loosen the
    // cc_pca connection-vector bound for a drift-gated crosser (both tips at the
    // cathode, same drift depth, same flash), because the two half-tracks stop at
    // the two faces of the 6 cm cathode so the tip-to-tip connection spans pure
    // cathode geometry (drift gap + SCE transverse shift), not track direction --
    // an SCE-noisy estimate (34-69 deg on confirmed PDVD crossers) while the
    // cluster PCA stays tight (<10 deg).  null => C++ default 0 => relaxation OFF
    // => byte-identical when unset; the runner supplies the census operating point.
    cc_crosser_conn_relax = null,
    // 6cm-cathode crosser tt_pca bound raise (cm.cathode_connect below): admit a bent
    // crosser (delta-ray / SCE curvature) whose two halves' cluster-PCA axes differ by
    // up to ~15 deg while still one track.  QL-pin truth: real crossers reach ttP~18
    // (p90); coincidences sit at ttP p50~24, so a ~15 deg bound recovers bent crossers
    // without admitting coincidences.  null => C++ default 0 => bound stays angle_cut
    // => byte-identical when unset; runner supplies the census operating point.
    cc_crosser_pca_angle = null,
    // 6cm-cathode near-cathode closest-approach retry (cm.cathode_connect below): when
    // the GLOBAL closest 3D point pair hard-gates (a long inclined crosser whose closest
    // approach falls mid-track, tip>=cathode_x_cut or drift>=drift_cut), retry with the
    // closest approach restricted to points within this distance of the cathode, then
    // re-apply the gates to the near-cathode tips.  Additive (only rescues would-be
    // rejects).  null => C++ default 0 => retry OFF => byte-identical; runner supplies
    // the census operating point (~10 cm).
    cc_cathode_band_dis = null,
    // Add a second pre-pipeline raw-imaging Bee set split by drift side
    // (img-side-bot / img-side-top), alongside the whole img-global.  false =>
    // the bee_points_sets list is unchanged => compiled config byte-identical.
    bee_img_per_side = false,
    // Persist the post-Q/L point-cloud tree (doc pdvd/25 M1).  '' (default) keeps
    // the inert dump_mode sink writing trash-all-apa.tar.gz => compiled config
    // byte-identical.  A non-empty path turns the SAME TensorFileSink into a real
    // TensorDM writer (prefix 'clustering_', dump_mode false) so the PR job
    // (pdvd/wct-pr-perevt.jsonnet, TensorFileSource) can load the tree.  Runner
    // flag: run_clus_evt.sh -save-pctree -> work/<RUN6>_<EVT>/pctree-evt<ID>.tar.gz.
    tensor_outname = '',
    // doc pdvd/39 round 2: see clus_per_group's save_assoc_id.  This stage does
    // not run cm.isolated(); it only needs the same key-set homogenization so
    // the group stage's provenance arrays survive into the saved pctree.
    save_assoc_id = false,
    ) = {
    assert !truth_t0_restage || truth_t0 : 'truth_t0_restage needs truth_t0',
    local pcmerging = g.pnode({
        type: "PointTreeMerging",
        name: "clus_all_tpc",
        data:  {
            multiplicity: ngroups,
            inpath: "pointtrees/%d",
            outpath: "pointtrees/%d",
            tolerate_missing: true,
        }
    }, nin=ngroups, nout=1),

    local dv = detector_volumes(anodes),
    local pcts = pctransforms(dv),


    local cm_old = clus.clustering_methods(prefix="all",
                                           detector_volumes=dv,
                                           pc_transforms=pcts,
                                           coords=common_coords),


    local cm = clus.clustering_methods(prefix="all",
                                       detector_volumes=dv,
                                       pc_transforms=pcts,
                                       coords=common_corr_coords),

    local truth_t0_visitor = {type: "ClusteringTruthT0", name: "all", data: {grouping: "live", truth_pc: "truth"}},
    local truth_t0_restage_visitor = {type: "ClusteringTruthT0", name: "all_final",
                                      data: {grouping: "live", truth_pc: "truth", t0_only: true}},
    local cm_pipeline = (if truth_t0 then [truth_t0_visitor] else []) + [
        cm_old.switch_scope(),

        // Cathode-crossing connector (SBND-tuned parameters as placeholder;
        // PDVD central cathode is at x=0, the C++ default cathode_x — the
        // sensitive volumes end at -+30.0mm so cathode_x_cut=5cm spans the
        // |x|<3.0cm gap).  Without Q/L matching (premerged=false)
        // use_flash_t0=false (the flash-coincidence gate would veto every
        // pair).  With Q/L matching upstream (premerged=true) every cluster
        // carries its matched cluster_t0: gate pairs on flash-time coincidence.
        // NB PDVD has ONE all-PD flash, so a genuine crosser's two halves
        // normally share the SAME matched flash — the 1 us window is a
        // formality that also admits a rare split match.
        //
        // cc_tip_touch_cut / cc_tip_touch_angle_cut port the PDHD tip-touch
        // relaxation (pdhd/clus.jsonnet): when the two cathode tips nearly touch
        // (~1cm gap) drop the cc_pca connection-alignment term (tip_touch_cut)
        // and accept on the local charge-weighted Hough within
        // tip_touch_angle_cut even if a curved half inflates the global PCA
        // above angle_cut.  null => C++ defaults tip_touch_cut=0 (OFF) and
        // tip_touch_angle_cut=angle_cut (OFF) => byte-identical when unset.
        // PDVD values are set from the runner (census-tuned operating point).
        cm.cathode_connect(cathode_x_cut=cc_cathode_x_cut, drift_cut=cc_drift_cut,
                           dis_cut=cc_dis_cut,
                           min_length_short=2*wc.cm, short_dir_len=25*wc.cm,
                           conn_short_cut=30.0, use_flash_t0=premerged,
                           flash_t0_window=1*wc.us,
                           tip_touch_cut=cc_tip_touch_cut,
                           tip_touch_angle_cut=cc_tip_touch_angle_cut,
                           crosser_conn_relax=cc_crosser_conn_relax,
                           crosser_pca_angle=cc_crosser_pca_angle,
                           cathode_band_dis=cc_cathode_band_dis),
    ] + (if truth_t0_restage then [truth_t0_restage_visitor] else []),

    local mabc = g.pnode({
        type: "MultiAlgBlobClustering",
        name: "clus_all_tpc",
        data:  {
            [if cluster_id_order != null then 'cluster_id_order']: cluster_id_order,  // doc pdvd/133; null => omitted
            inpath: "pointtrees/%d",
            outpath: "pointtrees/%d",
            // grouping2file_prefix: "grouping%s-%d"%[anode.name, face],
            perf: true,
            bee_dir: bee_dir, // "data/0/0", // not used
            bee_zip: "%s/mabc-all-apa.zip"%[bee_dir],
            bee_detector: "protodunevd",
            initial_index: index,   // New RSE configuration
            use_config_rse: true,  // Enable use of configured RSE
            runNo: runNo,
            subRunNo: subRunNo,
            eventNo: eventNo,
            save_deadarea: true,
            // Dump the optical "op" bee instance (measured flash PE + Q/L
            // predicted PE per matched cluster) at the pre-pipeline point.
            // Needs do_qlmatch (the QLMatching "opflash" root PC); no-op
            // otherwise.  Default false => bit-identical.
            save_opflash: save_opflash,
            // One "op" row per flash carrying ALL its matched cluster ids
            // (summed predicted PE) — with PDVD's single all-PD flash a flash
            // is typically matched to many clusters, so per-flash rows are the
            // only readable display (SBND/PDHD parity).
            bee_flash_per_flash: true,
            // No flash-flash grouping: PDVD has ONE all-PD flash per time (no
            // per-side pair to group).  0 = off (no column).
            flash_group_window: 0,
            [if bee_beam_window_us != null then 'bee_beam_window_us']: bee_beam_window_us,
            [if bee_flash_cluster_anodes then 'bee_flash_cluster_anodes']: true,
            dead_area_version: 2,  // v2 wrapper (tpc=apa) so the dead slab lands on the correct PDVD anode face
            // doc pdvd/39 round 2: see the save_assoc_id argument.  This is the
            // node whose TensorFileSink writes the pctree the PR job reads, so
            // the key must be set HERE for unmerge_assoc to have provenance.
            [if save_assoc_id then 'save_assoc_cluster_id']: true,
            dead_apa_groups: apa_drift_groups,  // group dead area by drift side -> 2 dead instances
            anodes: [wc.tn(a) for a in anodes],
            detector_volumes: wc.tn(dv),
            bee_points_sets: [  // New configuration for multiple bee points sets
            {
                    name: "clustering",         // Name of the bee points set
                    detector: "protodunevd",         // Detector name
                    algorithm: "clustering",    // Algorithm identifier
                    pcname: "3d",           // Which scope to use
                    // With Q/L matching upstream (premerged) draw the
                    // T0-corrected drift coords (x_t0cor = x_raw - dirx*
                    // (cluster_t0 + trigger_offset)*drift_speed, materialised
                    // by switch_scope from the QLMatching cluster_t0; an
                    // unmatched cluster fails the containment filter and is
                    // dropped here — it still appears in the raw "img" set).
                    // Without matching keep the raw coords (bit-identical).
                    coords: if premerged then common_corr_coords else ["x", "y", "z"],
                    individual: false            // Output individual APA/Face
                },
            {
                    // The hard-coded "img" name is MABC's pre-pipeline hook: this
                    // set is dumped from the live grouping BEFORE the all-TPC
                    // clustering pipeline runs -- i.e. the raw imaged charge (the
                    // per-anode matched clusters).  With no apa_groups it is
                    // dumped whole -> img-global (PDHD/SBND parity).  Its cluster
                    // ids are the SAME enumeration the pre-pipeline "op" dump
                    // writes into each flash's op_cluster_ids (fill_bee_flashes
                    // runs at the same point), so the Bee viewer's flash<->cluster
                    // pairing must be checked against THIS instance -- neither the
                    // post-pipeline clustering-global (re-enumerated) nor a
                    // separate bee-blobs imaging pass (own numbering) matches.
                    // The hook can host only one set, so emitting img-global here
                    // replaces the former per-drift-side stage-3
                    // clustering-group0123/4567 dump (cf. PDHD clus.jsonnet).
                    name: "img",
                    detector: "protodunevd",
                    algorithm: "img",           // -> img-global (raw imaged charge)
                    pcname: "3d",
                    coords: ["x", "y", "z"],    // raw drift coords, matching the op dump point
                    individual: false,
                }
            ] + (if bee_img_per_side then [
                {
                    // Opt-in second pre-pipeline raw set, split by drift side via
                    // apa_groups (routed by physical anode).  prepipeline:true lets
                    // it dump at the same pre-clustering point as "img" without the
                    // name=="img" collision.  algorithm "img" + group names =>
                    // instances img-side-bot / img-side-top, in the SAME raw
                    // apparent-x frame as img-global (the two halves overlap here and
                    // join after T0 in clustering-global -- that overlap is intended).
                    name: "imgside",
                    detector: "protodunevd",
                    algorithm: "img",
                    pcname: "3d",
                    coords: ["x", "y", "z"],
                    individual: false,
                    prepipeline: true,
                    apa_groups: img_side_groups,
                },
            ] else []),
            pipeline: wc.tns(cm_pipeline),
        },
    }, nin=1, nout=1, uses=anodes+[dv, pcts]+cm_pipeline),

    local sink = g.pnode({
        type: "TensorFileSink",
        name: "clus_all_tpc",
        data: {
            outname: if tensor_outname == '' then "%s/trash-all-apa.tar.gz"%[bee_dir] else tensor_outname,
            prefix: "clustering_", // json, numpy, dummy
            dump_mode: tensor_outname == '',
        }
    }, nin=1, nout=0),
    local end = if dump
    then g.pipeline([mabc, sink])
    else g.pipeline([mabc]),
    // premerged: the upstream joint QLMatching node already emits ONE merged tree, so
    // feed mabc directly (its single input is the all-TPC stage's input).  Else merge the
    // ngroups per-side outputs through PointTreeMerging first (historical path).
    ret :: if premerged then end else g.intern(
        innodes = [pcmerging],
        centernodes = [],
        outnodes = [end],
        edges = [
            g.edge(pcmerging, end, 0, 0),
        ]
    ),
}.ret;


{
    local bee_dir = if output_dir == '' then 'data' else output_dir,
    per_face(anode, face=0, dump=true) :: clus_per_face(anode, face=face, dump=dump, bee_dir=bee_dir, runNo=runNo, subRunNo=subRunNo, eventNo=eventNo, stepped_center_fallback=stepped_center_fallback),
    per_apa(anode, dump=true, po_fast=false, dg_fast=false, dg_empty_view_unique=false) :: clus_per_apa(anode, dump=dump, bee_dir=bee_dir, runNo=runNo, subRunNo=subRunNo, eventNo=eventNo, stepped_center_fallback=stepped_center_fallback, po_fast=po_fast, dg_fast=dg_fast, dg_empty_view_unique=dg_empty_view_unique),
    per_group(anodes, group_name, dump=true, dg_fast=false, save_assoc_id=false) :: clus_per_group(anodes, group_name, dump=dump, bee_dir=bee_dir, runNo=runNo, subRunNo=subRunNo, eventNo=eventNo, dg_fast=dg_fast, save_assoc_id=save_assoc_id),
    all_tpc(anodes, ngroups=2, dump=true, save_opflash=false, premerged=false, cc_tip_touch_cut=null, cc_tip_touch_angle_cut=null, cc_cathode_x_cut=5*wc.cm, cc_drift_cut=8*wc.cm, cc_dis_cut=5*wc.cm, cc_crosser_conn_relax=null, cc_crosser_pca_angle=null, cc_cathode_band_dis=null, bee_img_per_side=false, tensor_outname='', save_assoc_id=false, bee_beam_window_us=null, bee_flash_cluster_anodes=false, truth_t0=false, truth_t0_restage=false) :: clus_all_tpc(anodes, ngroups=ngroups, dump=dump, bee_dir=bee_dir, runNo=runNo, subRunNo=subRunNo, eventNo=eventNo, save_opflash=save_opflash, premerged=premerged, cc_tip_touch_cut=cc_tip_touch_cut, cc_tip_touch_angle_cut=cc_tip_touch_angle_cut, cc_cathode_x_cut=cc_cathode_x_cut, cc_drift_cut=cc_drift_cut, cc_dis_cut=cc_dis_cut, cc_crosser_conn_relax=cc_crosser_conn_relax, cc_crosser_pca_angle=cc_crosser_pca_angle, cc_cathode_band_dis=cc_cathode_band_dis, bee_img_per_side=bee_img_per_side, tensor_outname=tensor_outname, save_assoc_id=save_assoc_id, bee_beam_window_us=bee_beam_window_us, bee_flash_cluster_anodes=bee_flash_cluster_anodes, truth_t0=truth_t0, truth_t0_restage=truth_t0_restage),
    // Expose the DetectorVolumes node builder so the Q/L matching graph can
    // reference the SAME all-anode DV the clustering uses (deterministic by name).
    detector_volumes(anodes, face="") :: detector_volumes(anodes, face),
    // Primitives the PDVD pattern-recognition builder
    // (pgrapher/experiment/protodunevd/pr.jsonnet, doc pdvd/25) needs to rebuild the
    // SAME geometry objects the clustering used: the PCTransformSet for a DV, the
    // per-(anode,face) 'stepped' live sampler with the per-crate drift speed, and
    // the T0 scope coordinates.  Hidden fields => nothing here reaches a compiled
    // clustering config.
    pc_transforms(dv) :: pctransforms(dv),
    live_sampler(anode, face, center_fallback=stepped_center_fallback, half_pitch=false, min_step_size=null,
                 strategy_name='stepped', wire_product=null, charge_threshold=null) ::
        bs_live_face(anode.name, face, center_fallback=center_fallback,
                     half_pitch=half_pitch, min_step_size=min_step_size,   // doc pdvd/101
                     strategy_name=strategy_name, wire_product=wire_product,   // doc pdvd/102
                     charge_threshold=charge_threshold,
                     speed=if anode.data.ident < 4 then drift_speed_bot else drift_speed_top),
    drift_speed_bot :: drift_speed_bot,
    drift_speed_top :: drift_speed_top,
    time_offset :: time_offset,
    scope_coords :: ["x", "y", "z"],
    t0cor_coords :: ["x_t0cor", "y", "z"],
}
