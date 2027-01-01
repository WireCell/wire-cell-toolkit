// Canonical SBND per-APA and all-APA clustering using MultiAlgBlobClustering.
//
// This is the single source of truth for the SBND clustering graph and fiducial
// volume.  Both callers import it:
//   - cfg/.../sbnd/wcls-img-clus.jsonnet  (LArSoft production) via per_volume()
//   - sbnd_xin/wct-clustering.jsonnet     (standalone dev chain) via per_apa()/all_apa()
// The standalone sbnd_xin/clus.jsonnet is a thin re-export of this file.
//
// Schema: DetectorVolumes + PCTransformSet + pgrapher/common/clus.jsonnet
// clustering_methods() components wired into MABC's "pipeline".  (The older
// SimpleClusGeomHelper + func_cfgs style is dead against current MABC, which
// reads cfg["pipeline"] as a list of component type:name strings and requires
// cfg["detector_volumes"].)

local wc = import 'wirecell.jsonnet';
local g = import 'pgraph.jsonnet';
local f = import 'pgrapher/common/funcs.jsonnet';
local clus = import 'pgrapher/common/clus.jsonnet';
local mlpr_lib = import 'pgrapher/common/mlpr.jsonnet';  // pr_ml doc 109
local eg_lib = import 'pgrapher/common/eg_build.jsonnet';  // pr_ml doc 117
local vt_lib = import 'pgrapher/common/vertex_tracks.jsonnet';  // pr_ml doc 121
local ia_lib = import 'pgrapher/common/interactions.jsonnet';  // pr_ml doc 123
local pt_lib = import 'pgrapher/common/particle_tree.jsonnet';  // pr_ml doc 123
local dead_regions = import 'pgrapher/experiment/sbnd/dead_regions.jsonnet';
local truth = import 'pgrapher/common/truth.jsonnet';  // pr_ml doc 19/20 T6 (per-point truth labels)

local time_offset = -205 * wc.us;  // = -tick0_time (cfg/.../sbnd/params.jsonnet sim.tick0_time)
local drift_speed = 1.563 * wc.mm / wc.us;
local bee_dir = 'data';

local common_coords = ['x', 'y', 'z'];

// SBND top face of the active volume, cm.  Used to re-anchor the PR chain's
// uBooNE-calibrated cosmic_tagger y cuts (docs/pr/2 sec 2e(iv)): the uBooNE
// prototype was written against y in [-116,+117] cm, z in [0,1037] cm
// (prototype_base/pid/apps/wire-cell-prod-nue.cxx:417), while SBND's sensitive
// box is |y| <= 199.965 cm, z in [0,501.0] cm (see the DetectorVolumes note in
// pr() below).  Change THIS number, not the per-cut arithmetic in the
// pr() defaults below.
local sbnd_y_top = 200.0;

// DIAGNOSTIC (default OFF): dump the Bee "clustering" layer once per pipeline
// step, so the step that merged two pieces into one cluster can be named instead
// of guessed.  MABC's bee_points_sets entries accept a "visitor" = the step's
// type:name, and MultiAlgBlobClustering.cxx:2270 dumps that set right after that
// step runs (AFTER the per-step enumerate_idents renumbering, so match pieces by
// point coordinates, never by cluster id -- ids shift between layers).
// Layer names are tr<NN>_<Type>; the index disambiguates a type used twice
// (e.g. the two ClusteringRegular passes).
// Off => bee_points_sets list unchanged => compiled config byte-identical.
local trace_sets(pipeline, coords) = [
    {
        name: 'tr%02d_%s' % [i, std.split(wc.tn(pipeline[i]), ':')[0]],
        detector: 'sbnd',
        algorithm: 'clustering',
        pcname: '3d',
        coords: coords,
        individual: false,
        visitor: wc.tn(pipeline[i]),
    }
    for i in std.range(0, std.length(pipeline) - 1)
];

// SBND Space-Charge-Effect displacement field (per-TPC TH3 maps).  Wired into
// DetectorVolumes per-APA metadata (key "sce_field"); PCTransformSet picks it up
// by TypeName and builds a real (non-no-op) SCECorrection.  Used for sim
// (use_sce=true) so the all-APA clustering + Bee run in SCE true space (x_sce).
local sce_field = {
    type: 'SCEFieldTH3',
    name: 'sbnd_dualmap',
    data: {
        sce_map_file: '/cvmfs/sbnd.opensciencegrid.org/products/sbnd/sbnd_data/v01_42_00/SCEoffsets/SCEoffsets_SBND_E500_dualmap_CV_voxelTH3.root',
        // sign=+1: the map holds the TrueBkwd (reco->true) offset, so
        // SCECorrection::forward (x_t0 + displacement) gives the true position.
        sign: 1,
    },
};
// FORWARD (true->reco) SCE displacement from the same dualmap file: used by the
// truth labeler to shift the priorSCE (true position) SimEnergyDeposits onto the
// spatially-distorted charge the blobs were reconstructed from.
local sce_field_fwd = {
    type: 'SCEFieldTH3',
    name: 'sbnd_dualmap_fwd',
    data: sce_field.data {
        th3_name_E:   'TrueFwd_Displacement_X_E',
        th3_name_W:   'TrueFwd_Displacement_X_W',
        th3_name_E_y: 'TrueFwd_Displacement_Y_E',
        th3_name_W_y: 'TrueFwd_Displacement_Y_W',
        th3_name_E_z: 'TrueFwd_Displacement_Z_E',
        th3_name_W_z: 'TrueFwd_Displacement_Z_W',
        sign: 1,
    },
};

// Per-TPC transverse (Y,Z) position offset, materialized in the post-QLMatching
// scope by T0Correction as y_cor/z_cor (see match/docs/cathode-offset-correction.md).
// One flag drives BOTH the metadata injection (which the C++ keys on for the
// y_cor/z_cor scope) and the corrected-coords names below, so jsonnet and C++ stay
// in lockstep.  pos_offset is a DATA-ONLY calibration: it was measured from data
// cathode-crossers (data transverse ~1.4 cm vs MC ~0, see
// match/docs/cathode-offset-correction.md / project cathode-crossing diagnosis).
// MC has no such misalignment, so applying it to MC would inject a spurious shift.
// Hence pos_offset_on is gated on reality at the function entry below
// (reality='data' -> on, 'sim' -> off).  x component is 0 (drift stays with the
// t0/flash_x_offset term).  Values = symmetric split of the measured
// T_yz=(-0.22,+1.34) cm cathode gap.
local pos_offset_a0 = [0, -0.11 * wc.cm, 0.67 * wc.cm];   // TPC0 (East, x<0)
local pos_offset_a1 = [0, 0.11 * wc.cm, -0.67 * wc.cm];   // TPC1 (West, x>=0)

local common_t0cor_coords(pos_offset_on) =
    if pos_offset_on then ['x_t0cor', 'y_cor', 'z_cor'] else ['x_t0cor', 'y', 'z'];
// SCE-corrected (true) scope, produced by a backward SCECorrection step.
local common_sce_coords = ['x_sce', 'y_sce', 'z_sce'];
// use_sce=true -> SCE true space; false -> the T0-corrected reco scope above.
local common_corr_coords(pos_offset_on, use_sce=false) =
    if use_sce then common_sce_coords else common_t0cor_coords(pos_offset_on);

// SBND cathode-crossing connector: connect the two halves of a cathode-crossing
// cosmic that the generic all-APA merge passes leave unmerged (their closest-point
// distance lands just over the 3 cm lenient-merge cap; see
// clus/docs/cathode-crossing-clustering.md).  Narrow cathode-specific cut set
// (collinear + close + opposite TPCs + both ends at the cathode), so it cannot fire
// within a single TPC.  SBND committed ON; set false to recover the pre-connector
// all-APA pipeline (bit-identical).  Retire (flip false) when the pos_offset / SCE
// transverse calibration tightens enough that the generic 3 cm path catches these.
local cathode_connect_on = true;

// FV = sbnd-wires-geometry-v0206 bbox - 1 cm inset on every face.
// X anode = W (collection) plane; X inner = data CPA face (DENT-gap geometry, ±1.5 cm).
// See wire-cell-bee3/docs/sbnd_geometry.md §8.1 for the source TPC bounding boxes.
local dvm(pos_offset_on, trigger_offset_us=null) = {
    overall: {
        FV_xmin: -201.05  * wc.cm,  // W plane (-202.05) + 1 cm inset
        FV_xmax:  201.05  * wc.cm,  // W plane (+202.05) - 1 cm
        FV_ymin: -199.312 * wc.cm,  // wires Y bbox (-200.312) + 1 cm
        FV_ymax:  199.312 * wc.cm,  // wires Y bbox (+200.312) - 1 cm
        FV_zmin:    0.85  * wc.cm,  // wires Z bbox (-0.15) + 1 cm; legacy 4.05 was stale v02_02 z_J frame
        FV_zmax:  500.15  * wc.cm,  // wires Z bbox (+501.15) - 1 cm
        FV_xmin_margin: 2 * wc.cm,
        FV_xmax_margin: 2 * wc.cm,
        FV_ymin_margin: 2.5 * wc.cm,
        FV_ymax_margin: 2.5 * wc.cm,
        FV_zmin_margin: 3 * wc.cm,
        FV_zmax_margin: 3 * wc.cm,
        vertical_dir: [0, 1, 0],
        beam_dir: [0, 0, 1],
    },
    a0f0pA: {
        drift_speed: drift_speed,
        tick: 0.5 * wc.us,
        tick_drift: self.drift_speed * self.tick,
        time_offset: time_offset,
        nticks_live_slice: 4,
        FV_xmin: -201.05 * wc.cm,  // W plane (-202.05) + 1 cm
        FV_xmax:   -2.5  * wc.cm,  // data CPA face (-1.5) - 1 cm toward TPC0 interior
        FV_xmin_margin: 2 * wc.cm,
        FV_xmax_margin: 2 * wc.cm,
        // y/z fiducial bounds + margins are detector-wide (SBND TPCs span the full
        // height/length), so the per-(APA,face) FV reuses the overall values; only
        // the x-bounds above are genuinely per-TPC.  These complete the per-face FV
        // so the scope-aware select_scope_fv (clustering_separate / clustering_neutrino)
        // has y/z + dirs for a single-APA pass without falling back to "overall".
        FV_ymin: $.overall.FV_ymin,
        FV_ymax: $.overall.FV_ymax,
        FV_zmin: $.overall.FV_zmin,
        FV_zmax: $.overall.FV_zmax,
        FV_ymin_margin: $.overall.FV_ymin_margin,
        FV_ymax_margin: $.overall.FV_ymax_margin,
        FV_zmin_margin: $.overall.FV_zmin_margin,
        FV_zmax_margin: $.overall.FV_zmax_margin,
        // SCE displacement field for this APA (PCTransformSet reads this key to
        // build a real SCECorrection; a1f0pA inherits it via $.a0f0pA below).
        sce_field: wc.tn(sce_field),
    } + (if pos_offset_on then { pos_offset: pos_offset_a0 } else {})
      // pr_ml O305 (SBND MC true t0): the per-face trigger_offset PCTransforms' T0Correction adds to cluster_t0
      // (x_t0cor = x_raw - dir v (cluster_t0 + trigger_offset); PCTransforms.cxx reads 0 when the key is absent).  The
      // MC lane passes the frame's t_ref (-0.980 us, FRAME_TREF_US sbnd) with ClusteringTruthT0.  null (default) =>
      // key omitted => byte-identical compiled config.  a1f0pA inherits it through $.a0f0pA.
      + (if trigger_offset_us != null then { trigger_offset: trigger_offset_us * wc.us } else {}),
    a1f0pA: $.a0f0pA + {
        FV_xmin:    2.5  * wc.cm,  // data CPA face (+1.5) + 1 cm toward TPC1 interior
        FV_xmax:  201.05 * wc.cm,  // W plane (+202.05) - 1 cm
    } + (if pos_offset_on then { pos_offset: pos_offset_a1 } else {}),  // override a0's
};

local anodes_name(anodes, face='') =
    std.join('-', [std.toString(a.data.ident) for a in anodes])
    + if face == '' then '' else '-' + std.toString(face);

local detector_volumes(anodes, face='', pos_offset_on=true, trigger_offset_us=null) = {
    local m = dvm(pos_offset_on, trigger_offset_us),
    type: 'DetectorVolumes',
    name: 'dv-apa' + anodes_name(anodes, face),
    data: {
        anodes: [wc.tn(anode) for anode in anodes],
        metadata:
            { overall: m['overall'] } +
            { a0f0pA: m['a0f0pA'] } +
            { a1f0pA: m['a1f0pA'] },
    },
    uses: anodes,
};

local pctransforms(dv) = {
    type: 'PCTransformSet',
    name: dv.name,
    data: { detector_volumes: wc.tn(dv) },
    uses: [dv, sce_field],
};

// doc sbnd_xin/pr/149: strategy_name 'charge_stepped' selects the port of the
// prototype's RETILE sampler, WCPPID::calc_sampling_points(...,
// disable_mix_dead_cell=false) (prototype ImprovePR3DCluster.cxx:59,
// CalcPoints.cxx:75-160): every wire of the min/max views when
// N_max*N_min <= max_wire_product_threshold (C++ 2500), stepped wires otherwise,
// non-stepped wires kept only when no nonzero charge is below charge_threshold_*
// (C++ 4000).  Same emission as pdhd/clus.jsonnet bs_live_face (doc pdvd/102).
// Passed only by pr()'s retile samplers (improve2); the clustering job's
// PointTreeBuilding sampler below never passes it.  The charge_stepped variant
// carries its OWN name: the LArSoft one-step chain
// (wcls-img-clus-matching-xin.jsonnet) compiles per_apa() and pr() into one
// config, and ConfigManager::add silently lets the last 'BlobSampler:live-*'
// win, which would move stage-A imaging.  wire_product / charge_threshold null
// => the C++ defaults.  Default 'stepped' => today's name and ['stepped'] =>
// byte-identical compiled config.
local bs_live_face(apa, face, strategy_name='stepped', wire_product=null, charge_threshold=null) = {
    assert strategy_name == 'stepped' || strategy_name == 'charge_stepped' :
        "bs_live_face: strategy_name must be 'stepped' or 'charge_stepped'",
    type: 'BlobSampler',
    name: if strategy_name == 'charge_stepped' then 'live-cs-%s-%d' % [apa, face]
          else 'live-%s-%d' % [apa, face],
    data: {
        drift_speed: drift_speed,
        time_offset: time_offset,
        strategy: if strategy_name == 'charge_stepped' then
            [{name: 'charge_stepped',
              disable_mix_dead_cell: false,
              [if wire_product != null then 'max_wire_product_threshold']: wire_product,
              [if charge_threshold != null then 'charge_threshold_max']: charge_threshold,
              [if charge_threshold != null then 'charge_threshold_min']: charge_threshold,
              [if charge_threshold != null then 'charge_threshold_other']: charge_threshold}]
        else ['stepped'],
        extra: ['.*wire_index', '.*charge_val', '.*charge_unc', 'wpid'],
    },
};
// doc sbnd_xin/pr/149 round 2: the sampler of the PR job's RESAMPLE stage
// (ClusteringResampleLive, pr() cm_by_name.resample_live), which replaces every
// live blob's "3d" cloud before any other PR stage, as the prototype's PR
// executables do (wire-cell-prod-nue.cxx:1289-1294: calc_sampling_points +
// Create_point_cloud on every live cluster).  'charge_stepped' => the prototype's
// rule with disable_mix_dead_cell TRUE (pid/inc/WCPPID/CalcPoints.h:9-10; the C++
// default, emitted for the record) -- NOT the retile's false.  'stepped' => the
// clustering job's own sampler settings, for the identity gate (a stepped resample
// must reproduce the saved cloud).  Its own name 'live-rs-<cs|st>-*', distinct from
// both bs_live_face names, because the LArSoft one-step chain resolves same-named
// components last-wins (see bs_live_face).  Built only when pr() is given
// resample_live_strategy.
local bs_live_face_resample(apa, face, strategy_name) = {
    assert strategy_name == 'stepped' || strategy_name == 'charge_stepped' :
        "bs_live_face_resample: strategy_name must be 'stepped' or 'charge_stepped'",
    type: 'BlobSampler',
    name: 'live-rs-%s-%s-%d' % [if strategy_name == 'charge_stepped' then 'cs' else 'st', apa, face],
    data: {
        drift_speed: drift_speed,
        time_offset: time_offset,
        strategy: if strategy_name == 'charge_stepped' then
            [{name: 'charge_stepped', disable_mix_dead_cell: true}]
        else ['stepped'],
        extra: ['.*wire_index', '.*charge_val', '.*charge_unc', 'wpid'],
    },
};
local bs_dead_face(apa, face) = {
    type: 'BlobSampler',
    name: 'dead-%s-%d' % [apa, face],
    data: {
        strategy: ['center'],
        extra: ['.*'],
    },
};

// Per-APA / per-face clustering.  The active pipeline matches the sbnd_xin
// standalone chain (pointed .. connect1).  The original cfg func_cfgs tail
// (deghost -> examine_x_boundary -> isolated) is retained below as commented
// lines so it can be re-enabled without re-deriving it.
// sep_vertex_veto (SBND default TRUE since doc pr/15, owner decision 2026-08-01):
// separate() un-splits a neutrino-vertex "V" whose two dominant pieces both END
// at their mutual closest approach (run 18255 evt 56463: the nu was cut in two
// at its vertex by the top-cosmic angle ladder).  false omits the key => the
// compiled config is byte-identical to before the knob existed.
// nu_iso_band_guard (SBND default TRUE since doc pr/18, owner decision 2026-08-01):
// the neutrino stage may not merge an isochronous band (narrow drift slab,
// large y-z footprint) with a non-band cluster that spans > 20 cm of drift,
// even when they touch (run 18255 evt 10550: separate correctly splits the nu
// candidate off the cosmic band, then neutrino re-merged them at 0.31 cm
// touch).  false omits both keys => byte-identical pre-knob config.
// iso_cathode_guard (SBND default FALSE, doc pr/19 campaign): clustering_isolated
// declines the angle-less 80 cm small->big absorb for a small cluster that
// reaches within 30 cm of the cathode and is farther from every big cluster
// than from the cathode (run 18253 evt 444187: ~560 pts of near-cathode nueCC
// shower fragments absorbed by a cosmic 46-76 cm away; the true parent sat
// 1.9 cm across the cathode, invisible per-APA).  false omits the key =>
// compiled config byte-identical to before the knob existed.
// nu_band_veto (SBND PRODUCTION ON, owner flip 2026-08-12, doc pr/66):
// nu_iso_band_guard above stops the per-APA chain from merging a band with a
// drift-spanning partner, but the SEPARATE all-APA clustering chain
// (clus_all_apa below) has no iso-band guard of its own and can re-merge the
// exact pair per-APA just refused (run 18255 evt 10550: the 1e1p nu candidate
// and a TGM cosmic band are correctly split at img-global, then fused again
// by the time Q/L runs). When true, each per-APA refusal is recorded as a
// per-blob "nu_band_veto_role" provenance array that merge_clusters() (and
// the cathode bundle rescue's candidate selection) honor everywhere
// downstream, including the all-APA chain -- see
// clus/src/ClusteringFuncs.cxx band_veto_forbids(). false (legacy escape via
// SBND_NU_BAND_VETO=0) omits the key => compiled config byte-identical to
// before the knob existed; only meaningful with nu_iso_band_guard on.
// sep_fv_point (SBND PRODUCTION ON, owner flip 2026-09-02 -- doc 97): move the
// per-APA separate() pass to the PDHD/PDVD SEPARATION operating point, and only
// that pass.  Four values move together because doc 96 sec 8.3 measured that
// neither half works alone on the motivating event (105-23-21):
//     fv_inset_yz          = 15 cm   (C++ default 0)
//     far_point_x_cut      = 14 cm   (C++ default 140 cm, effectively dead)
//     far_point_mid_dis    = 60 cm   (C++ default 25 cm)
//     dec1_guard_main_angle= 45 deg  (C++ default -1 = unconditional guard)
// The inset is the reason this is a C++ knob and not a config edit: PDHD/PDVD
// inset the shared DetectorVolumes FV, which also moves clustering_neutrino
// and the containment taggers, while fv_inset_yz is read only inside
// clustering_separate.  Why it is needed on SBND: JudgeSeparateDec_2 counts
// surface contacts against `FV_* +/- margin`, SBND's FV is inset only
// 0.65-2.05 cm, and doc 96 sec 6.1 measured Dec_2 accepting 0 of 74 in-time
// clusters (0 of the 33 longer than 250 cm).  false omits all four keys =>
// compiled config byte-identical to before the knob existed (legacy escape:
// run_ql_evt.sh -no-sep-fv-point, or SBND_SEP_FV_POINT=0).
//
// What the owner approved (doc 97 sec 5, 3067 data + 48 nueCC + 19 NCpi0
// against a fresh knob-off arm): it rescues BOTH doc-95 separation cases --
// 272-2-30 and 105-23-21, each TGM -> nu-candidate -- for 6 in-beam verdict
// flips in 34799 bundles.  Of the 1277 events whose clustering it changes, ten
// show any in-beam movement at all and 38 of the 40 in-beam mains that change
// keep their length to within 0.05 cm: it is re-partition at unchanged extent,
// not splitting or merging.  The owner adjudicated the three flips that looked
// adverse (mcp2k 105074, 162363, 392901) as improvements on 2026-09-02, which
// is what made the flip a net gain.
//
// NOT flipped alongside it: sep_track_recarve stays default false.  It reaches
// 50 events this knob does not, so the two together are a configuration nobody
// has run, and its own two sentinel failures (mcp2k 94392, 53793) are still
// unadjudicated.
// sep_track_recarve (SBND default FALSE, doc 97 campaign): per-APA separate()
// post-pass that k=2 3D-line self-splits a member holding two long crossing
// track arms -- an "X"/"T" whose arms both END inside the volume, which pure
// connectivity cannot hold apart and which neither JudgeSeparateDec_2 nor the
// angle ladders can ever reach (both need surface contacts).  The C++
// `track_recarve` knob is default false and is already production on PDHD and
// PDVD (cfg/.../pdhd/clus.jsonnet:472, protodunevd/clus.jsonnet:514).
// Motivating SBND event: run 272 subrun 2 event 30 (doc 96 sec 8.2) -- a
// 423 cm main that is really a 412 cm through-going cosmic touching a 343 cm
// second track at 0.35 cm.  false omits the key => compiled config
// byte-identical to before the knob existed (runner: -sep-recarve).
local clus_per_face(anode, face, dump, output_dir, runNo, subRunNo, eventNo, per_face_bee=true, bee_sink=null, rse_from_ident=false, rse_from_metadata=false, pre_mabc=null, event_from_ident=false, rse_map={}, pos_offset_on=true, trace_bee=false, save_assoc_id=false, sep_vertex_veto=true, sep_track_recarve=false, sep_fv_point=true, nu_iso_band_guard=true, iso_cathode_guard=false, nu_band_veto=true, eb_fast=false, po_fast=false, dg_fast=false, evt_subdir='', dg_length_cut=0,
                     // pr_ml doc 19/20 T6: per-point truth labels (counterpart of protodunevd/clus.jsonnet).
                     // truth_point_label=true fans the live ICluster out to the PointTreeBuilding and to a
                     // TruthPointLabeler (point tree + cluster + the drifted depos of truth_depos) that adds the
                     // "truth" local point cloud to every live blob node and the blobtruth / truth_nu / truth_pf
                     // tensors, forwarded by this face's MABC (aux_datatypes).  truth_time_offset = the BlobDepoFill
                     // association offset of the SBND truth tier (268 us), speed = drift_speed; truth_table names
                     // the Stage A truth file ('' = particle table from the depos).  false => byte-identical.
                     truth_point_label=false, truth_depos='', truth_time_offset=0, truth_table='', truth_fold_negative_ids=false,
                       // pr_ml doc 23 sec 10: TruthPointLabeler trajectories from the face's drift volume only / one per Geant4 particle; ON by default for truth-label jobs (owner 2026-10-22; C++ default false; false => key omitted => the pre-fix labels)
                       truth_polyline_drift_volume_only=true, truth_polyline_per_particle=true,
                       // pr_ml doc 24 sec 7: TruthPointLabeler / DepoBlobAssoc point_zero_width -- a depo drifted backward from between the response plane and the wires has zero extent and reached no blob (real charge labelled ghost); ON by default for truth-label jobs (owner 2026-10-23, decision 1A; C++ default false; false => key omitted => the pre-fix labels; unused unless truth_point_label)
                       truth_point_zero_width=true,
                       // pr_ml doc 25 sec 2.8: shared test per PF node / PFMerger em_fold (C++ default false => key omitted)
                       truth_shared_by_pf_node=false, truth_em_fold=false,
                       // pr_ml doc 25 sec 4: DepoBlobAssoc extra_smear_long = the SP charge time filter width (C++ default 0 => key omitted)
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
                       // pr_ml O305 (SBND): TruthPointLabeler primary_time -- per-point prim_tid / prim_t, read by
                       // ClusteringTruthT0 (C++ default false; false => key omitted => byte-identical compiled config)
                       truth_primary_time=false,
                       // pr_ml O305: see dvm (null => key omitted)
                       trigger_offset_us=null,
                       // pr_ml doc 25 sec 6: PFMerger michel_capture_ke_min / michel_stopped_only (C++ default 0 / false => keys omitted)
                       truth_michel_capture_ke_min=0, truth_michel_stopped_only=false,
                       // pr_ml doc 25 sec 7: TruthPointLabeler real_assoc, the per-plane widths for the blobs the time-width run leaves empty
                       // (C++ default absent; 0 / 0 => key omitted => byte-identical)
                       truth_real_tran_collection=0, truth_real_tran_induction=0,
                       // pr_ml doc 25 sec 7.4: refinement only among PF nodes holding >= this share of the blob (C++ default 0 => key omitted)
                       truth_refine_min_frac=0) = {
    local dv = detector_volumes([anode], face, pos_offset_on, trigger_offset_us),
    local pcts = pctransforms(dv),
    local bsl = bs_live_face(anode.name, face),
    local bsd = bs_dead_face(anode.name, face),
    local ptb = g.pnode({
        type: 'PointTreeBuilding',
        name: '%s-%d' % [anode.name, face],
        data: {
            samplers: { '3d': wc.tn(bsl), dead: wc.tn(bsd) },
            multiplicity: 2,
            tags: ['live', 'dead'],
            anode: wc.tn(anode),
            face: face,
            detector_volumes: wc.tn(dv),
            // Hand-declared dead winds at the known-bad Y-Z region (W dead + U/V
            // distorted) so examine_bundles' relaxed-graph bridge crosses it
            // instead of fragmenting a single track.  Per-anode (TPC0/TPC1).
            inject_dead_winds: [dead_regions.region(anode.data.ident)],
        },
    }, nin=2, nout=1, uses=[bsl, bsd, dv]),
    // pr_ml doc 19 T6: with truth_point_label the live cluster is fanned out to the
    // PointTreeBuilding and to a TruthPointLabeler that joins the point tree, the
    // cluster and the drifted depos; the intern keeps PTB's two input ports (live
    // through the fanout, dead direct).  Off => the bare ptb, byte-identical.
    local truth_cfo = g.pnode({
        type: 'ClusterFanout',
        name: 'truth-cfo-%s-%d' % [anode.name, face],
        data: { multiplicity: 2 },
    }, nin=1, nout=2),
    local truth_depo_src = g.pnode({
        type: 'DepoFileSource',
        name: 'truth-depos-%s-%d' % [anode.name, face],
        data: { inname: truth_depos, scale: 1 },
    }, nin=0, nout=1),
    local truth_tpl = truth.point_labeler('%s-%d' % [anode.name, face], anode, face, dv,
                                          speed=drift_speed, time_offset=truth_time_offset,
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
                                                 // pr_ml O305: per-point Geant4 primary + its start time (C++ default false => key omitted)
                                                 [if truth_primary_time then 'primary_time']: true,
                                                 // pr_ml doc 25 sec 7: real_assoc (key omitted when both widths are 0)
                                                 [if truth_real_tran_collection != 0 || truth_real_tran_induction != 0 then 'real_assoc']: {
                                                     extra_smear_tran_collection: truth_real_tran_collection, extra_smear_tran_induction: truth_real_tran_induction},
                                                 // pr_ml doc 25 sec 7.4: refine_min_frac (key omitted when 0 => byte-identical)
                                                 [if truth_refine_min_frac != 0 then 'refine_min_frac']: truth_refine_min_frac}),
    local cluster2pct = if truth_point_label then g.intern(
        innodes=[truth_cfo, ptb],
        centernodes=[truth_depo_src],
        outnodes=[truth_tpl],
        iports=[truth_cfo.iports[0], ptb.iports[1]],
        edges=[
            g.edge(truth_cfo, ptb, 0, 0),
            g.edge(ptb, truth_tpl, 0, 0),
            g.edge(truth_cfo, truth_tpl, 1, 1),
            g.edge(truth_depo_src, truth_tpl, 0, 2),
        ]
    ) else ptb,
    local face_name = '%s-%d' % [anode.name, face],
    local cm = clus.clustering_methods(
        prefix=face_name,
        detector_volumes=dv,
        pc_transforms=pcts,
        coords=common_coords),
    local cm_pipeline = [
        cm.pointed(),
        cm.live_dead(dead_live_overlap_offset=2),
        cm.extend(flag=4, length_cut=60 * wc.cm, num_try=0, length_2_cut=15 * wc.cm, num_dead_try=1),
        cm.regular(name='-one', length_cut=60 * wc.cm, flag_enable_extend=false),
        cm.regular(name='_two', length_cut=30 * wc.cm, flag_enable_extend=true),
        cm.parallel_prolong(length_cut=35 * wc.cm),
        cm.close(length_cut=1.2 * wc.cm),
        cm.extend_loop(num_try=3),
        // Raise the convex-hull point cap (default 10000) so full-detector
        // multi-track overclusters (>10k points) are still considered for
        // separation; otherwise get_hull returns empty and separation is skipped.
        // vertex_veto: un-split a neutrino-vertex "V" (both dominant pieces END
        // at their mutual closest approach) that the top-cosmic angle ladders
        // mistook for a cosmic -- doc pr/15, run 18255 evt 56463 nu cut in two
        // at its vertex.  C++ default false; SBND ON via sep_vertex_veto.
        // track_recarve: post-separation k=2 3D-line self-split of a member
        // holding two long crossing track arms ("X"/"T" whose arms both end
        // inside the volume).  C++ default false; SBND via sep_track_recarve
        // (doc 97).  Key omitted when off => byte-identical compiled config.
        // sep_fv_point: the PDHD/PDVD separation operating point, scoped to
        // this pass.  All four keys are omitted when false => byte-identical.
        cm.separate(use_ctpc=true, max_hull_points=100000, sbnd_boundary_tag=true,
                    vertex_veto=sep_vertex_veto, track_recarve=sep_track_recarve,
                    fv_inset_yz=if sep_fv_point then 15 * wc.cm else null,
                    far_point_x_cut=if sep_fv_point then 14 * wc.cm else null,
                    far_point_mid_dis=if sep_fv_point then 60 * wc.cm else null,
                    dec1_guard_main_angle=if sep_fv_point then 45 else null),
        // SBND: cap the isochronous-relaxed connection on the real closest-point
        // distance.  Without it, connect1 merges two genuinely-separate isochronous
        // cosmics (e.g. evt 183888, ~7.3 cm apart in drift) on the misleadingly small
        // infinite-line distance.  5 cm < the 7.3 cm real gap, above SBND broken-track
        // gaps.  Default OFF (-1) elsewhere keeps production bit-identical.
        cm.connect1(iso_max_dis=5 * wc.cm),
        // MicroBooNE-style clustering tail: produce cluster groups (one main +
        // associated small clusters) carried as the "isolated"/"perblob" per-blob
        // array (main blobs tagged -1). examine_bundles MUST follow neutrino/isolated,
        // which produce the perblob it consumes. Group-aware QLMatching downstream
        // decomposes these groups into main+others for prototype-style bundle building.
        // dg_fast (C++ side: doc 79 round 2): selects the "ctpc_fast" graph
        // flavor (busy-cluster lazy walk of the skeleton shortest-path build).
        // Default false => the graph_name key is omitted and the compiled
        // config is byte-identical to the pre-knob config.
        // dg_length_cut (doc sbnd_xin/113; default 0 = the legacy value ClusteringDeghost always received, so the
        // compiled config is byte-identical): clusters longer than this are never deletion candidates.
        cm.deghost(length_cut=dg_length_cut, graph_name=(if dg_fast then 'ctpc_fast' else null)),
        cm.examine_x_boundary(),
        // po_fast: doc 78 round 3 (C++ default 0 = off; false => key omitted
        // => byte-identical compiled config).
        cm.protect_overclustering(busy_num_threshold=(if po_fast then 200 else null)),
        // nu_iso_band_guard: see the clus_per_face header comment (doc pr/18).
        // nu_band_veto: see the clus_per_face header comment (doc pr/66).
        cm.neutrino(protect_iso_band=nu_iso_band_guard,
                    protect_iso_band_xext=(if nu_iso_band_guard then 20 * wc.cm else null),
                    record_band_veto=nu_band_veto),
        // SBND: tighten the isolated small/big length_cut from the 20 cm default
        // to 15 cm so a ~16 cm EM (gamma) blob is no longer auto-classified
        // "small" and absorbed into a nearby long cosmic track by the
        // angle-less 80 cm small->big merge.  See sbnd_xin/docs/
        // overclustering-evt11-gamma.md.  range_cut left at its 150 default.
        // save_assoc_id: record the main + associated partition this pass creates
        // into "assoc_cluster_id"/"assoc_cluster_main" so it can be undone before
        // the taggers (doc 52).  C++ default false; key omitted when off =>
        // byte-identical compiled config.
        // iso_cathode_guard: see the clus_per_face header comment (doc pr/19).
        // C++ default 0 (guard off); 30 cm covers the 444187 fragment family
        // (cathode reach 0.3-24 cm) while leaving delta rays untouched (they
        // hug their track: big-gap < cathode-distance fails the guard test).
        // dis_floor 40 cm: a small cluster whose big absorber is within 40 cm
        // keeps the legacy absorb (nu-vertex fragments, nearby debris); only
        // DISTANT angle-less absorbs are declined (444187 family: 46-76 cm).
        cm.isolated(length_cut=15 * wc.cm, save_assoc_id=save_assoc_id,
                    cathode_guard_xcut=(if iso_cathode_guard then 30 * wc.cm else null),
                    cathode_guard_dis_floor=(if iso_cathode_guard then 40 * wc.cm else null)),
        // eb_fast (C++ side: doc 78 round 2): selects the "relaxed_fast"
        // graph flavor (busy-cluster lazy walk).  Default false => the
        // graph_name value stays 'relaxed' and the compiled config is
        // byte-identical to the pre-knob config.
        cm.examine_bundles(graph_name=(if eb_fast then 'relaxed_fast' else 'relaxed')),
    ],
    // A group running in ONE process writes each event's Bee zip into
    // output_dir/<evt_subdir>/ -- exactly the path a per-event job writes
    // (doc 81 round 1).  Empty evt_subdir => byte-identical to before.
    local bee_zip_path = (if output_dir == '' then '' else output_dir + '/')
                         + (if evt_subdir == '' then '' else evt_subdir + '/')
                         + 'mabc-%s-face%d.zip' % [anode.name, face],
    local mabc = g.pnode({
        local name = '%s-%d' % [anode.name, face],
        type: 'MultiAlgBlobClustering',
        name: name,
        data: {
            // pr_ml doc 19 T6: forward the truth tensors of TruthPointLabeler
            // (C++ default: none).  Key omitted when off => byte-identical.
            [if truth_point_label then 'aux_datatypes']: ['truth_nu', 'truth_pf', 'blobtruth'],
            inpath: 'pointtrees/%d',
            outpath: 'pointtrees/%d',
            perf: true,
            bee_dir: bee_dir,
            // doc 87: '' => MultiAlgBlobClustering writes no Bee zip at all.
            // DEFAULT true = today's behaviour, byte-identical.
            bee_zip: if per_face_bee then bee_zip_path else '',
            // When a shared Bee sink is supplied, all Bee writes go to that one
            // zip (bee_zip is then ignored) and the per-APA dead-area is dropped
            // to avoid a duplicate channel-deadarea-* entry (the all-APA node
            // writes byte-identical dead-area for both APAs into the same zip).
            [if bee_sink != null then 'bee_sink']: wc.tn(bee_sink),
            bee_detector: 'sbnd',
            initial_index: 0,
            use_config_rse: true,
            runNo: runNo,
            subRunNo: subRunNo,
            eventNo: eventNo,
            // Take the Bee event number from each event's tensor ident (run/subrun
            // = 0).  Conditional key: omitted when off, so production stays
            // byte-identical (mirrors the bee_sink conditional above).
            [if rse_from_ident then 'rse_from_ident']: true,
            [if event_from_ident then 'event_from_ident']: true,
            [if event_from_ident && std.length(rse_map) > 0 then 'rse_map']: rse_map,
            // Prefer the RSE carried in the input tensor-set metadata (put
            // there by larwirecell's wclsTensorSetMetadataAttacher).  It is the
            // ONLY route by which the true art run/subrun can reach a WCT
            // component -- the ident carries the event number alone, which is
            // why rse_from_ident writes run=subrun=0.  C++ precedence is
            // metadata > ident > config, and an absent key in the metadata
            // falls back, so this is safe to leave on.  Key omitted when off
            // => compiled config byte-identical.
            [if rse_from_metadata then 'rse_from_metadata']: true,
            save_deadarea: bee_sink == null,
            // The isolated grouping's provenance pair is written HERE, at per-APA
            // scope, so it must be homogenized on THIS node's tensor output too:
            // TensorDM concatenates same-named local PCs across cluster nodes and
            // silently drops a key that is absent from the first-seen node (doc
            // 38's gotcha).  clustering_isolated marks only the clusters it
            // merged, so without this the arrays never reach the all-APA stage and
            // the all-APA save-time fill-in makes every blob look like a main --
            // measured: assoc_cluster_main all 1, the un-merge splits nothing.
            // Same flag as ClusteringIsolated's save_assoc_id: the two are only
            // ever wanted together.  C++ default false; key omitted when off.
            [if save_assoc_id then 'save_assoc_cluster_id']: true,
            dead_area_version: 2,
            anodes: [wc.tn(anode)],
            face: face,
            detector_volumes: wc.tn(dv),
            // Renumber cluster idents (insertion order, 1..N) after every
            // clustering step.  Without this, clusters created mid-pipeline keep
            // the unset-ident sentinel (-1) and collapse together in the Bee
            // display.  See clustering.md "Cluster id numbering".
            cluster_id_order: 'tree',
            bee_points_sets: [{
                name: 'clustering',
                detector: 'sbnd',
                algorithm: 'clustering',
                pcname: '3d',
                coords: ['x', 'y', 'z'],
                individual: true,
            }] + (if trace_bee then trace_sets(cm_pipeline, ['x', 'y', 'z']) else []),
            pipeline: wc.tns(cm_pipeline),
        },
    }, nin=1, nout=1, uses=[dv, anode, pcts] + cm_pipeline
              + (if bee_sink != null then [bee_sink] else [])),
    local sink = g.pnode({
        type: 'TensorFileSink',
        name: 'clus_per_face-%s-%d' % [anode.name, face],
        data: {
            outname: 'trash-%s-face%d.tar.gz' % [anode.name, face],
            prefix: 'clustering_',
            dump_mode: true,
        },
    }, nin=1, nout=0),
    local end = if dump then g.pipeline([mabc, sink]) else g.pipeline([mabc]),
    // pre_mabc (default null): an optional ITensorSetFilter spliced between
    // PointTreeBuilding and the MultiAlgBlobClustering.  PTB's output is the
    // FIRST ITensorSet in the chain, so this is the earliest point at which an
    // art-aware node (wclsTensorSetMetadataAttacher) can stamp the true RSE --
    // and it is inside this pipeline, hence unreachable from the entry config
    // without this hook.  null => the list is unchanged => byte-identical.
    ret:: g.pipeline([cluster2pct]
                     + (if pre_mabc != null then [pre_mabc] else [])
                     + [end], 'clus_per_face-%s-%d' % [anode.name, face]),
}.ret;

// premerged=true: the upstream node (joint QLMatching) has already merged the
// per-APA cluster trees into one, so skip the PointTreeMerging fanin and feed the
// single pre-merged input straight to the all-APA MABC.  Default false = the
// historical per-APA path (two QLMatching nodes -> PointTreeMerging -> MABC).
// tensor_outname (default ''): when set, the terminal TensorFileSink becomes a
// REAL sink writing the post-QL point-cloud tree tensors (live+dead, prefix
// 'clustering_') to that file -- the persistent intermediate format consumed by
// the downstream pattern-recognition job (see sbnd/docs/sbnd-pattern-recognition.md).
// Default '' keeps the historical dump_mode no-op sink (byte-identical).
// cathode_rescue_on (SBND default TRUE since doc pr/14 §7.4 validation, owner
// decision 2026-08-01): the cathode BUNDLE rescue -- the isolated patch for
// the flash-reco absorbing-window defect (sbnd_xin/docs/pr/14).  false restores
// the pre-pr/14 pipeline (compiled config byte-identical to before the knob
// existed).  Retire the knob (and its pipeline entry below) when the light
// reconstruction is fixed.
// cathode_rescue_unmatched (SBND default TRUE since doc pr/17, needs
// cathode_rescue_on): second rescue pass adopting NON-MATCHED clusters into
// the beam bundle when they geometrically continue a beam-window cluster
// across the cathode (the 56463 veto-ON mode: the whole far half is
// flashless; sbnd_xin/docs/pr/17; fires 1/1000 mcp1k, 0/48 nueCC48).
// false => rescue_unmatched key suppressed => compiled config byte-identical
// to pre-knob.
// adopt_nu_fragments (SBND default FALSE, doc pr/19 campaign): after the
// cathode rescue passes, adopt small flashless near-cathode fragments (the
// population iso_cathode_guard leaves unabsorbed) into a beam-window cluster
// on raw proximity under the beam-T0 hypothesis.  false omits the keys =>
// compiled config byte-identical to before the knob existed.
// use_sce / reality (from master, merged 2026-08-03): use_sce=true runs the
// all-APA clustering + Bee in SCE true space (x_sce) instead of the T0-corrected
// reco scope (x_t0cor).  Both SBND realities currently set use_sce=false (see
// the reco table in the tail function), so this is a no-op for our chain.
local clus_all_apa(anodes, dump, output_dir, runNo, subRunNo, eventNo, all_apa_bee=true, bee_sink=null, premerged=false, rse_from_ident=false, rse_from_metadata=false, event_from_ident=false, rse_map={}, pos_offset_on=true, tensor_outname='', save_real_cluster_id=false, trace_bee=false, save_assoc_cluster_id=false, real_cluster_id_global=null, cathode_rescue_on=true, cathode_rescue_unmatched=true, adopt_nu_fragments=false, save_bundle_main_provenance=false, rescue_allow_in_beam_far=true, rescue_geom_first=true, rescue_pierce_test=true, rescue_pierce_cut=null, rescue_dest_beam_for_new=true, rescue_beam_main_only=true, bee_flash_pred_min=null, use_sce=false, reality='data', eb_fast=false, evt_subdir='', fill_isolated=false, trigger_offset_us=null, truth_t0=false, truth_t0_main_flag=false, truth_t0_restage=false) = {
    assert !truth_t0_restage || truth_t0 : 'truth_t0_restage needs truth_t0',
    local nanodes = std.length(anodes),
    local pcmerging = g.pnode({
        type: 'PointTreeMerging',
        name: 'clus_all_apa',
        data: {
            multiplicity: nanodes,
            inpath: 'pointtrees/%d',
            outpath: 'pointtrees/%d',
            // Carry the per-APA self-contained optical flash display PC
            // (written by QLMatching, keyed by global flash id) into the merged
            // all-APA grouping so the all-APA MABC can dump the op/flash Bee
            // display. Other per-anode root PCs are intentionally not merged.
            root_pcs_to_merge: ['opflash'],
        },
    }, nin=nanodes, nout=1),
    local dv = detector_volumes(anodes, '', pos_offset_on, trigger_offset_us),
    local pcts = pctransforms(dv),
    local cm_old = clus.clustering_methods(
        prefix='all', detector_volumes=dv, pc_transforms=pcts, coords=common_coords),
    local cm = clus.clustering_methods(
        prefix='all', detector_volumes=dv, pc_transforms=pcts, coords=common_corr_coords(pos_offset_on, use_sce)),
    // Combined (all-APA) clustering runs AFTER QL charge-light matching, so every
    // cluster carries a matched flash time (cluster_t0).  switch_scope applies the
    // per-cluster T0 correction (x_t0cor scope) and drops any stale per-APA
    // "isolated"/"perblob" array (it destroys+recreates every cluster).  The
    // merging steps below set use_flash_t0=true so they only merge clusters
    // coincident in flash time, and examine_bundles collapses each flash group into
    // one cluster carrying a fresh "isolated"/"perblob" array (main sub-component
    // = -1), like clustering_isolated but grouped by flash time instead of geometry.
    // pr_ml O305 / O307 (SBND MC only): with truth_t0, a ClusteringTruthT0 visitor FIRST in this stage gives every labelled
    // cluster its dominant Geant4 primary's start time as cluster_t0 and "flash" = 0 (matched_flash_gid -1 on every
    // cluster), the stand-in for QLMatching's flash t0, so the use_flash_t0 merge passes, cathode_connect and
    // examine_bundles group clusters by true time as data groups them by flash time; with truth_t0_main_flag the
    // labelled clusters are also flag_main_cluster (data's matched bundle mains), which the PR job's unmerge_bundle needs
    // to undo examine_bundles' collapse.  Needs truth_point_label + truth_primary_time, trigger_offset_us = the frame's
    // t_ref, and (for the un-merge) save_real_cluster_id + save_bundle_main_provenance.  false => no visitor =>
    // byte-identical config.
    local truth_t0_visitor = {type: "ClusteringTruthT0", name: "all",
                              data: {grouping: "live", truth_pc: "truth", [if truth_t0_main_flag then 'main_flag']: true}},
    // pr_ml O324 (rev f, MC only; datalane sec 6.138): with truth_t0_restage, a SECOND ClusteringTruthT0 ("all_final",
    // t0_only: cluster_t0 only, no "flash", no main flag) after the last join (cathode_connect / cathode_bundle_rescue)
    // and BEFORE examine_bundles, which collapses each true-t0 group into one cluster by design (O307; the PR job's
    // unmerge_bundle splits it again).  The PD-HD read found the first instance's t0 carried to clusters of another
    // membership; SBND's placement is from the pipeline only and waits for its own stage read.  false => no second
    // visitor => byte-identical compiled config.  Needs truth_t0.
    local truth_t0_restage_visitor = {type: "ClusteringTruthT0", name: "all_final",
                                      data: {grouping: "live", truth_pc: "truth", t0_only: true}},
    local cm_pipeline = (if truth_t0 then [truth_t0_visitor] else []) + [
        // Scope step: use_sce=true -> SCECorrection (x_sce = reco->true, so the whole
        // downstream pipeline + Bee run in SCE true space); false -> T0Correction (x_t0cor).
        if use_sce then cm_old.switch_scope(correction_name='SCECorrection') else cm_old.switch_scope(),
        cm.extend(flag=4, length_cut=60 * wc.cm, num_try=0, length_2_cut=15 * wc.cm, num_dead_try=1, use_flash_t0=true),
        cm.regular(name='1', length_cut=60 * wc.cm, flag_enable_extend=false, use_flash_t0=true),
        cm.regular(name='2', length_cut=30 * wc.cm, flag_enable_extend=true, use_flash_t0=true),
        cm.parallel_prolong(length_cut=35 * wc.cm, use_flash_t0=true),
        cm.close(length_cut=1.2 * wc.cm, use_flash_t0=true),
        cm.extend_loop(num_try=3, use_flash_t0=true),
    ]
    // Cathode-crossing connector: after the generic merge passes (so it only ADDS
    // merges they missed) and before examine_bundles (so a connected crosser is one
    // cluster before the flash-bundle collapse).  SBND-on; off => list unchanged.
    //
    // tip_touch_cut / crosser_pca_angle (doc pr/20 Part II, A1 + A2).  Both are
    // C++ default 0 = OFF; with the keys omitted the compiled config is what
    // SBND shipped before pr/20.  They relax the two direction terms that were
    // rejecting genuine cathode crossers:
    //   tip_touch_cut=4cm -- when the two tips approach within 4 cm, drop the
    //     cc_pca (connection-vector) term and accept on cluster-PCA collinearity
    //     alone.  cc_pca measures the cathode gap, not the track, at that
    //     separation: of the 183 pairs already accepted by the primary Hough
    //     test 123 (67%) violate the 30 deg conn_far_cut bound.  PDHD ships the
    //     same knob at 3 cm.  +10 edges / 500 SBND data events (evt 315497).
    //   crosser_pca_angle=20 -- raise the tt_pca (cluster-PCA agreement) bound
    //     from angle_cut=10 to 20 deg inside the near-cathode branch, for a
    //     gently curving crosser whose two halves' global PCA axes differ.
    //     +3 edges on the same sample (evt 406796 at 18.3 deg).
    // NOT bit-identical for SBND -- this is a behaviour change delivered as
    // config; gates in sbnd_xin/docs/pr/20.
    + (if cathode_connect_on then [cm.cathode_connect(cathode_x_cut=5*wc.cm, drift_cut=8*wc.cm, min_length_short=2*wc.cm, short_dir_len=25*wc.cm, conn_short_cut=30.0, tip_touch_cut=4*wc.cm, crosser_pca_angle=20.0, flash_t0_window=800*wc.ns)] else [])
    // Cathode BUNDLE rescue (default OFF => list unchanged => byte-identical):
    // joins a crosser whose two halves are in DIFFERENT flash bundles because
    // the flash reco's absorbing window hid the true flash on one side --
    // exactly the pairs cathode_connect's flash gate refuses (doc pr/14).
    // After cathode_connect (only acts on cross-bundle leftovers, with each
    // half maximally assembled) and before examine_bundles (the merged crosser
    // must be ONE flash-collapse member so the PR unmerge keeps it whole).
    // Geometry mirrors the cathode_connect operating point above; the beam
    // window mirrors pr()'s beam_window / qlmatching's beam_pref_tlow/thigh
    // (keep the three in sync).  Asymmetric search window = owner decision,
    // doc pr/14 sec 3 (hand-scan dt0 spans -7.2 .. +12.1 us).
    + (if cathode_rescue_on then [cm.cathode_bundle_rescue(
        beam_window_low=0.2*wc.us, beam_window_high=2.2*wc.us,
        rescue_t0_early=8*wc.us, rescue_t0_late=13*wc.us,
        cathode_x_cut=5*wc.cm, drift_cut=8*wc.cm,
        min_length_short=2*wc.cm, short_dir_len=25*wc.cm, conn_short_cut=30.0,
        // false => key suppressed => byte-identical (doc pr/17); floors stay
        // at the C++ defaults (30 cm / 200 pts).
        rescue_unmatched=cathode_rescue_unmatched,
        // Fragment adoption (doc pr/19).  false => keys suppressed =>
        // byte-identical.  adopt_dis 13 cm covers the observed 444187 family
        // hop spacing (up to 12.1 cm); other floors stay at the C++ defaults
        // (adopt_xcut 30 cm, frag_max_length 60 cm, min 5 pts, beam >= 10 cm).
        adopt_nu_fragments=adopt_nu_fragments,
        adopt_dis=(if adopt_nu_fragments then 13*wc.cm else null),
        // Rounds 2+3 (sbnd_xin/docs/73).  ALL FIVE SBND PRODUCTION ON since
        // 2026-08-17 (owner flip on the sec-12 round-3 validation: 3-sample
        // valfast clean, 3000-event census PR-examined, hand scan "clearly
        // improvements"; the round-2 knobs alone were adverse -- sec 11 --
        // and ship only together with rescue_beam_main_only + the PR-side
        // round-3 fixes).  NOT bit-identical -- a behaviour change delivered
        // as config; false on all knobs omits every key and restores the
        // byte-identical pre-round-2 compiled config.  C++ defaults for the
        // companion cuts are 8 cm (geom_first_dis) / 8 cm (pierce_cut) / 0.8
        // / 8 cm; only pierce_cut is exposed here, because it is the one the
        // docs/73 sec 6 sweep tunes.
        rescue_allow_in_beam_far=rescue_allow_in_beam_far,
        rescue_geom_first=rescue_geom_first,
        rescue_pierce_test=rescue_pierce_test,
        pierce_cut=rescue_pierce_cut,
        rescue_dest_beam_for_new=rescue_dest_beam_for_new,
        // Round 3 (docs/73 sec 12): the beam-side donor must be its bundle's
        // matched main (evt 51128: a 3.8 cm associated fragment displaced the
        // real 57.7 cm main).  false => key suppressed => byte-identical.
        rescue_beam_main_only=rescue_beam_main_only)] else [])
    + (if truth_t0_restage then [truth_t0_restage_visitor] else [])
    + [
        // flags_from_longest: the flash-time merge here collapses a bundle's
        // clusters into one; without this the merged cluster inherits its flags
        // from an arbitrary member, so a matched main that absorbs a tiny
        // co-merged fragment loses flag_main_cluster to it (SBND evt284349:
        // the 2173-pt beam track lost it to a 3-pt TPC1 speck, leaving the flag
        // only on its own out-of-volume shard).  The taggers key on that flag.
        // save_bundle_main_provenance (doc pr/20 Part I P1; C++ default false,
        // key omitted when off => byte-identical pre-knob config): also record,
        // per blob, which members were matched bundle MAINS before this merge
        // demoted them.  Only this merge destroys that fact, and only the
        // all-APA instance runs it, so per-APA output cannot move.
        // eb_fast: see the per-face site -- same knob, C++ default 'relaxed'.
        cm.examine_bundles(graph_name=(if eb_fast then 'relaxed_fast' else 'relaxed'),
                           use_flash_t0=true, flags_from_longest=true,
                           save_bundle_main_provenance=save_bundle_main_provenance),
    ],
    // See the per-face site above (doc 81 round 1).
    local bee_zip_path = (if output_dir == '' then '' else output_dir + '/')
                         + (if evt_subdir == '' then '' else evt_subdir + '/')
                         + 'mabc-all-apa.zip',
    local mabc = g.pnode({
        type: 'MultiAlgBlobClustering',
        name: 'clus_all_apa',
        data: {
            inpath: 'pointtrees/%d',
            outpath: 'pointtrees/%d',
            perf: true,
            bee_dir: bee_dir,
            // doc 87: '' => MultiAlgBlobClustering writes no Bee zip at all.
            // DEFAULT true = today's behaviour, byte-identical.
            bee_zip: if all_apa_bee then bee_zip_path else '',
            // When a shared Bee sink is supplied, the all-APA views (img/
            // clustering/op + dead-area for both APAs) are written into that one
            // shared zip together with the per-APA views; bee_zip is ignored.
            [if bee_sink != null then 'bee_sink']: wc.tn(bee_sink),
            bee_detector: 'sbnd',
            initial_index: 0,
            use_config_rse: true,
            runNo: runNo,
            subRunNo: subRunNo,
            eventNo: eventNo,
            // Take the Bee event number from each event's tensor ident (run/subrun
            // = 0).  Conditional key: omitted when off, so production stays
            // byte-identical (mirrors the bee_sink conditional above).
            [if rse_from_ident then 'rse_from_ident']: true,
            [if event_from_ident then 'event_from_ident']: true,
            [if event_from_ident && std.length(rse_map) > 0 then 'rse_map']: rse_map,
            // Prefer the RSE carried in the input tensor-set metadata (put
            // there by larwirecell's wclsTensorSetMetadataAttacher).  It is the
            // ONLY route by which the true art run/subrun can reach a WCT
            // component -- the ident carries the event number alone, which is
            // why rse_from_ident writes run=subrun=0.  C++ precedence is
            // metadata > ident > config, and an absent key in the metadata
            // falls back, so this is safe to leave on.  Key omitted when off
            // => compiled config byte-identical.
            [if rse_from_metadata then 'rse_from_metadata']: true,
            save_deadarea: true,
            dead_area_version: 2,
            // Homogenize the perblob PC key set at tensor-save time so the
            // flash-merge per-blob provenance (real_cluster_id /
            // real_cluster_main) survives into the saved pctree tarball --
            // the serializer silently drops heterogeneous keys.  C++ default
            // false.  Key omitted when off => byte-identical pre-fix tarball.
            [if save_real_cluster_id then 'save_real_cluster_id']: true,
            // Same homogenization for the isolated grouping's provenance pair, so
            // assoc_cluster_id/assoc_cluster_main survive into the PR job's
            // pctree tarball.  C++ default false; key omitted when off.
            [if save_assoc_cluster_id then 'save_assoc_cluster_id']: true,
            // Before the pctree dump, a cluster with a per-blob PC but no 'isolated' gets all -1 (ExamineBundles writes it
            // on in-scope clusters only, which threw 'missing keys in append: isolated' on SBND MPV/MPR; pr_ml doc 26 sec 6).
            // C++ default false.  Key omitted when off => byte-identical pre-fix config and tarball.
            [if fill_isolated then 'fill_isolated']: true,
            // Re-stamp real_cluster_id at save time into ONE globally unique
            // ident epoch (doc 53).  Without it the array mixes the numbering
            // examine_bundles recorded with the numbering enumerate_idents has
            // installed since, so 31% of values name two clusters -- fine for
            // the within-cluster consumers, wrong for anything that joins on it.
            // Group membership is unchanged either way, so the un-merge and TGM
            // are verdict-neutral.  Applies to BOTH the saved pctree and this
            // node's Bee per-blob labels: the re-stamp runs right after the
            // clustering pipeline, before the Bee fills.  Per-step trace_bee
            // layers are mid-pipeline snapshots and keep their own ids.
            // TRISTATE: C++ default TRUE (doc 53, owner decision); null here =
            // inherit, key omitted.  Pass false ONLY to reproduce the two-epoch
            // values for A/B archaeology.  Gated by save_real_cluster_id, so it
            // is a structural no-op wherever that is off.
            [if real_cluster_id_global != null then 'real_cluster_id_global']: real_cluster_id_global,
            // Dump the optical flash / charge-light "op" display into this same
            // mabc-all-apa.zip (reads the merged-root "opflash" PC + per-cluster
            // matched-flash association written by QLMatching). bee_detector
            // above supplies the Bee geom.
            save_opflash: true,
            // Emit one "op" row per flash carrying ALL matched cluster ids
            // (op_cluster_ids array) with summed predicted PE, so a flash matched
            // to several clusters shows them together (MicroBooNE-style).
            bee_flash_per_flash: true,
            // doc pr/94 round 3.  Minimum total predicted light (PE) for a
            // matched cluster to appear in op_cluster_ids.  C++ default 100
            // (the legacy dump_light filter): a genuine match below it is drawn
            // as "matched to no flash", which is what made SBND 18255/73038's
            // 26.5 cm beam-flash-matched activity (3.6 PE predicted of the
            // flash's 602.6 PE) look unmatched while the PR chain reconstructed
            // it.  null => key omitted => byte-identical display; 0 shows every
            // genuine match.
            [if bee_flash_pred_min != null then 'bee_flash_pred_min']: bee_flash_pred_min,
            // Group flashes from the two TPC sides by this ±time window and stash
            // a per-flash "group" array on the root opflash PC (pre-pipeline, so
            // the op dump and every later step can read it).  0 = off.
            flash_group_window: 80 * wc.ns,
            anodes: [wc.tn(a) for a in anodes],
            detector_volumes: wc.tn(dv),
            // Renumber cluster idents (insertion order, 1..N) after every step;
            // see clus_per_face above and clustering.md "Cluster id numbering".
            cluster_id_order: 'tree',
            bee_points_sets: [
                {
                    name: 'img',
                    detector: 'sbnd',
                    algorithm: 'img',
                    pcname: '3d',
                    coords: ['x', 'y', 'z'],
                    individual: false,
                },
                {
                    name: 'clustering',
                    detector: 'sbnd',
                    algorithm: 'clustering',
                    pcname: '3d',
                    // Same corrected coords as the clustering scope, so the Bee
                    // display reflects the transverse shift when it is on (makes the
                    // separate Bee-zip transverse shift redundant -- pick one).
                    coords: common_corr_coords(pos_offset_on, use_sce),
                    individual: false,
                    // Add a per-point "opflash_time" column (cluster matched flash
                    // time in us; -999999 if unmatched).  Bee ignores the unknown
                    // column; downstream analysis can read it.
                    opflash_time: true,
                },
            ] + (if trace_bee then trace_sets(cm_pipeline, common_corr_coords(pos_offset_on, use_sce)) else []),
            pipeline: wc.tns(cm_pipeline),
        },
    }, nin=1, nout=1, uses=anodes + [dv, pcts] + cm_pipeline
              + (if bee_sink != null then [bee_sink] else [])),
    local sink = g.pnode({
        type: 'TensorFileSink',
        name: 'clus_all_apa',
        data: {
            outname: if tensor_outname == '' then 'trash-all-apa.tar.gz' else tensor_outname,
            prefix: 'clustering_',
            // Write a real tensor output when a tensor_outname is set; otherwise
            // keep the historical discard.
            dump_mode: tensor_outname == '',
        },
    }, nin=1, nout=0),
    // This maker produces ONLY the clustering + matching all-APA MABC (optionally
    // terminated by its own TensorFileSink when dump=true).  The follow-up PR
    // tagger pass (the maker's pr() method) and the larwirecell
    // wclsTensorSetLabeler are NOT wired here: the entry configuration
    // (e.g. sbnd/wcls-img-clus-matching-xin.jsonnet) assembles
    //   MABC -> pr() -> wclsTensorSetLabeler -> dump
    // itself, so clus.jsonnet stays clustering+matching only.
    local end = if dump then g.pipeline([mabc, sink]) else g.pipeline([mabc]),
    // premerged: input is already one merged tree (joint QLMatching) -> feed MABC
    // directly, no PointTreeMerging.  Else: fan the per-APA inputs into pcmerging.
    ret:: if premerged then end else g.intern(
        innodes=[pcmerging],
        centernodes=[],
        outnodes=[end],
        edges=[g.edge(pcmerging, end, 0, 0)]
    ),
}.ret;


// evt_subdir (default ''): a per-event output directory TEMPLATE for the
// components that write one file per event (the PR Bee zip, tracking-pr.root,
// the PrDisplayDump json).  When a group of events runs in one process every
// one of those would otherwise overwrite one fixed path; setting
// evt_subdir='pr_evt%1%' makes each event write into output_dir/pr_evt<ID>/,
// i.e. exactly the layout the one-event-per-process job produces, so every
// downstream gate and viewer keeps working unchanged.  The per-event
// writers (the tracking visitors, PrDisplayDump, the MABC's own per-event Bee
// zip) create that directory themselves (PR 535 review).  The conversion is boost::format, so
// use %1% (not %d) when the id appears more than once in one name.  Empty by
// default => the names are literal and production is byte-identical.
//
// event_from_ident (default false) / rse_map (default {}): the multi-event
// counterpart of rse_from_ident that KEEPS the real run and subrun.  When a
// single wire-cell process streams a group of events, the configured eventNo is
// one number for the whole process and its auto-increment counts archive order,
// not event ids -- so every Bee layer and every per-event output name would be
// mislabelled.  event_from_ident takes the event number from each tensor set's
// ident; rse_map is { "<ident>": [run, subrun] } for the events whose run/subrun
// differ from the configured pair (an SBND group can span a dozen runs -- the
// nueCC48 sample does).  An ident absent from the map keeps the configured pair.
// Both default off/empty and are emitted as keys only when set, so the
// one-event-per-process production config is byte-identical.
//
// rse_from_ident (default false): when true, the MultiAlgBlobClustering nodes take
// the Bee event number from each event's tensor ident (run/subrun = 0) instead of
// the configured runNo/eventNo auto-increment.  Used by the bundled standalone chain
// (one wire-cell call over many events) whose ident already carries the real event
// id.  Default false keeps production byte-identical (the key is omitted).
// truth_point_label / truth_depos / truth_time_offset / truth_table (pr_ml doc
// 19/20 T6): per-point truth labels in the per-face stage, see clus_per_face.
// Defaults off => every call site passes the pre-change defaults => byte-identical.
function(output_dir='.', runNo=0, subRunNo=0, eventNo=0,
         // pr_ml doc 26 sec 7.3: PR crash guards (toolkit f341b874), C++ default false, keys omitted when off.
         // FLIPPED ON 2026-10-26 (owner); =false restores legacy.
         pr_alias_invalidate_old=true, pr_kine_skip_nonfinite=true,
         rse_from_ident=false, rse_from_metadata=false, pre_mabc=null, event_from_ident=false, rse_map={}, evt_subdir='', reality='data',
         truth_point_label=false, truth_depos='', truth_time_offset=0, truth_table='', truth_fold_negative_ids=false,
           // pr_ml doc 23 sec 10: TruthPointLabeler trajectories from the face's drift volume only / one per Geant4 particle; ON by default for truth-label jobs (owner 2026-10-22; C++ default false; false => key omitted => the pre-fix labels)
           truth_polyline_drift_volume_only=true, truth_polyline_per_particle=true,
           // pr_ml doc 24 sec 7: TruthPointLabeler / DepoBlobAssoc point_zero_width -- a depo drifted backward from between the response plane and the wires has zero extent and reached no blob (real charge labelled ghost); ON by default for truth-label jobs (owner 2026-10-23, decision 1A; C++ default false; false => key omitted => the pre-fix labels; unused unless truth_point_label)
           truth_point_zero_width=true,
           // pr_ml doc 25 sec 2.8: shared test per PF node / PFMerger em_fold (C++ default false => key omitted)
           truth_shared_by_pf_node=false, truth_em_fold=false,
           // pr_ml doc 25 sec 4: DepoBlobAssoc extra_smear_long = the SP charge time filter width (C++ default 0 => key omitted)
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
           // pr_ml O305 (SBND MC true t0): TruthPointLabeler primary_time and the per-face trigger_offset (see dvm).
           // false / null => keys omitted => byte-identical compiled config.
           truth_primary_time=false, trigger_offset_us=null,
           // pr_ml doc 25 sec 6: PFMerger michel_capture_ke_min / michel_stopped_only (C++ default 0 / false => keys omitted)
           truth_michel_capture_ke_min=0, truth_michel_stopped_only=false,
           // pr_ml doc 25 sec 7: TruthPointLabeler real_assoc, the per-plane widths for the blobs the time-width run leaves empty
           // (C++ default absent; 0 / 0 => key omitted => byte-identical)
           truth_real_tran_collection=0, truth_real_tran_induction=0,
           // pr_ml doc 25 sec 7.4: refinement only among PF nodes holding >= this share of the blob (C++ default 0 => key omitted)
           truth_refine_min_frac=0) {
    // Output prefix for the per-event writers: output_dir/ normally, and
    // output_dir/<evt_subdir>/ when a group runs in one process (see the
    // evt_subdir doc above).
    local evt_out_prefix =
        // evt_subdir and event_from_ident are a PAIR.  The tensor sink resolves
        // its %-conversion from each tensor set's ident; MultiAlgBlobClustering's
        // own Bee zip and the ROOT writers resolve theirs from the event number
        // it published -- which is the configured constant unless
        // event_from_ident is on.  Setting one without the other would send the
        // two halves of one event's output to two different paths, so refuse.
        assert (evt_subdir == '') || event_from_ident :
            'clus.jsonnet: evt_subdir needs event_from_ident (see doc 76 round 2)';
        (if output_dir == '' then '' else output_dir + '/')
        + (if evt_subdir == '' then '' else evt_subdir + '/'),

    // Reco-chain reality config -- ONE place grouping every reality-dependent
    // toggle.  use_sce: run the all-APA clustering + Bee in SCE true space
    // (x_sce) vs the T0-corrected reco scope (x_t0cor).  pos_offset_on: per-TPC
    // transverse (y,z) calibration, data-only (see the pos_offset_a0/a1 comment
    // above).
    // NOTE: sim use_sce set to false to match sbnd_xin's MC chain (Xin runs MC
    // in the T0-corrected reco scope, not SCE true space).  Both realities now
    // cluster in x_t0cor; sim differs only by pos_offset_on=false (MC has no
    // per-TPC transverse misalignment).
    local reco = {
        sim:  { use_sce: false, pos_offset_on: false },
        data: { use_sce: false, pos_offset_on: true },
    }[reality],
    local use_sce = reco.use_sce,
    local pos_offset_on = reco.pos_offset_on,
    // bee_sink (default null): when set to a shared IBeeSink node, all Bee
    // output for this node goes into that single shared zip instead of this
    // node's own bee_zip.  Default null -> own zip (production byte-identical).
    per_face(anode, face=0, dump=true, bee_sink=null)::
        clus_per_face(anode, face=face, dump=dump, evt_subdir=evt_subdir,
                      output_dir=output_dir, runNo=runNo, subRunNo=subRunNo, eventNo=eventNo,
                      bee_sink=bee_sink, pre_mabc=pre_mabc, rse_from_ident=rse_from_ident, rse_from_metadata=rse_from_metadata, event_from_ident=event_from_ident, rse_map=rse_map, pos_offset_on=pos_offset_on,
                      truth_point_label=truth_point_label, truth_depos=truth_depos, truth_time_offset=truth_time_offset, truth_table=truth_table, truth_fold_negative_ids=truth_fold_negative_ids,
                      truth_polyline_drift_volume_only=truth_polyline_drift_volume_only, truth_polyline_per_particle=truth_polyline_per_particle, truth_point_zero_width=truth_point_zero_width,
                      truth_shared_by_pf_node=truth_shared_by_pf_node, truth_em_fold=truth_em_fold, truth_extra_smear_long=truth_extra_smear_long,
                      truth_end_by_pf_node=truth_end_by_pf_node, truth_end_radius=truth_end_radius, truth_end_distance=truth_end_distance, truth_heat_by_pf_node=truth_heat_by_pf_node, truth_kink_tracks_only=truth_kink_tracks_only, truth_time_tie_order=truth_time_tie_order, truth_primary_time=truth_primary_time, trigger_offset_us=trigger_offset_us, truth_michel_capture_ke_min=truth_michel_capture_ke_min, truth_michel_stopped_only=truth_michel_stopped_only, truth_real_tran_collection=truth_real_tran_collection, truth_real_tran_induction=truth_real_tran_induction, truth_refine_min_frac=truth_refine_min_frac),
    // trace_bee (default false): per-step Bee layers for merge attribution; see
    // trace_sets above.  Diagnostic only, off => byte-identical compiled config.
    per_apa(anode, dump=true, per_face_bee=true, bee_sink=null, pre_mabc=null, trace_bee=false, save_assoc_id=false, sep_vertex_veto=true, sep_track_recarve=false, sep_fv_point=true, nu_iso_band_guard=true, iso_cathode_guard=false, nu_band_veto=true, eb_fast=false, po_fast=false, dg_fast=false, dg_length_cut=0)::
        clus_per_face(anode, face=0, dump=dump, evt_subdir=evt_subdir, per_face_bee=per_face_bee,
                      output_dir=output_dir, runNo=runNo, subRunNo=subRunNo, eventNo=eventNo,
                      bee_sink=bee_sink, pre_mabc=pre_mabc, rse_from_ident=rse_from_ident, rse_from_metadata=rse_from_metadata, event_from_ident=event_from_ident, rse_map=rse_map, pos_offset_on=pos_offset_on,
                      trace_bee=trace_bee, save_assoc_id=save_assoc_id, sep_vertex_veto=sep_vertex_veto,
                      sep_track_recarve=sep_track_recarve, sep_fv_point=sep_fv_point,
                      nu_iso_band_guard=nu_iso_band_guard, iso_cathode_guard=iso_cathode_guard,
                      nu_band_veto=nu_band_veto, eb_fast=eb_fast, po_fast=po_fast, dg_fast=dg_fast, dg_length_cut=dg_length_cut,
                      truth_point_label=truth_point_label, truth_depos=truth_depos, truth_time_offset=truth_time_offset, truth_table=truth_table, truth_fold_negative_ids=truth_fold_negative_ids,
                      truth_polyline_drift_volume_only=truth_polyline_drift_volume_only, truth_polyline_per_particle=truth_polyline_per_particle, truth_point_zero_width=truth_point_zero_width,
                      truth_shared_by_pf_node=truth_shared_by_pf_node, truth_em_fold=truth_em_fold, truth_extra_smear_long=truth_extra_smear_long,
                      truth_end_by_pf_node=truth_end_by_pf_node, truth_end_radius=truth_end_radius, truth_end_distance=truth_end_distance, truth_heat_by_pf_node=truth_heat_by_pf_node, truth_kink_tracks_only=truth_kink_tracks_only, truth_time_tie_order=truth_time_tie_order, truth_primary_time=truth_primary_time, trigger_offset_us=trigger_offset_us, truth_michel_capture_ke_min=truth_michel_capture_ke_min, truth_michel_stopped_only=truth_michel_stopped_only, truth_real_tran_collection=truth_real_tran_collection, truth_real_tran_induction=truth_real_tran_induction, truth_refine_min_frac=truth_refine_min_frac),
    // Production (LArSoft) entry point used by wcls-img-clus.jsonnet.
    per_volume(anode, face=0, dump=true, bee_sink=null)::
        clus_per_face(anode, face=face, dump=dump, evt_subdir=evt_subdir,
                      output_dir=output_dir, runNo=runNo, subRunNo=subRunNo, eventNo=eventNo,
                      bee_sink=bee_sink, rse_from_ident=rse_from_ident, rse_from_metadata=rse_from_metadata, event_from_ident=event_from_ident, rse_map=rse_map, pos_offset_on=pos_offset_on),
    all_apa(anodes, dump=true, all_apa_bee=true, bee_sink=null, premerged=false, tensor_outname='', save_real_cluster_id=false, save_assoc_cluster_id=false,
            trace_bee=false, real_cluster_id_global=null, cathode_rescue_on=true, cathode_rescue_unmatched=true, adopt_nu_fragments=false,
            save_bundle_main_provenance=false,
            rescue_allow_in_beam_far=true, rescue_geom_first=true,
            rescue_pierce_test=true, rescue_pierce_cut=null,
            rescue_dest_beam_for_new=true, rescue_beam_main_only=true,
            bee_flash_pred_min=null, eb_fast=false, fill_isolated=false, truth_t0=false, truth_t0_main_flag=false, truth_t0_restage=false)::
        // Clustering + matching ONLY (all-APA MABC).  The follow-up PR tagger
        // pass (pr() below) and the wclsTensorSetLabeler are wired by the entry
        // configuration, not here -- see the note in clus_all_apa.
        clus_all_apa(anodes, dump=dump, evt_subdir=evt_subdir, all_apa_bee=all_apa_bee,
                     output_dir=output_dir, runNo=runNo, subRunNo=subRunNo, eventNo=eventNo,
                     bee_sink=bee_sink, premerged=premerged, rse_from_ident=rse_from_ident, rse_from_metadata=rse_from_metadata, event_from_ident=event_from_ident, rse_map=rse_map, pos_offset_on=pos_offset_on,
                     tensor_outname=tensor_outname, save_real_cluster_id=save_real_cluster_id,
                     save_assoc_cluster_id=save_assoc_cluster_id,
                     fill_isolated=fill_isolated,
                     real_cluster_id_global=real_cluster_id_global,
                     trace_bee=trace_bee, cathode_rescue_on=cathode_rescue_on,
                     cathode_rescue_unmatched=cathode_rescue_unmatched,
                     adopt_nu_fragments=adopt_nu_fragments,
                     save_bundle_main_provenance=save_bundle_main_provenance,
                     rescue_allow_in_beam_far=rescue_allow_in_beam_far,
                     rescue_geom_first=rescue_geom_first,
                     rescue_pierce_test=rescue_pierce_test,
                     rescue_pierce_cut=rescue_pierce_cut,
                     rescue_dest_beam_for_new=rescue_dest_beam_for_new,
                     rescue_beam_main_only=rescue_beam_main_only,
                     bee_flash_pred_min=bee_flash_pred_min,
                     use_sce=use_sce, reality=reality, eb_fast=eb_fast,
                     trigger_offset_us=trigger_offset_us, truth_t0=truth_t0, truth_t0_main_flag=truth_t0_main_flag, truth_t0_restage=truth_t0_restage),
    // PR job: input is the reloaded post-QL tarball.  The TGM/FC and
    // beam-window defaults below are the SBND production operating point;
    // what production actually runs is the TLA set of
    // wct-pr-perevt.jsonnet (doc 68), which passes every one of them.
    // Pattern-recognition (PR) stage: consume the persisted post-QL point-cloud tree
    // (the tensor_outname tarball written by clus_all_apa, reloaded through a
    // TensorFileSource) and run the PR-tail visitors on it.  See
    // sbnd/docs/sbnd-pattern-recognition.md.  pipeline_names selects the visitors by
    // name from the map below (empty = pass-through, used by the round-trip identity
    // gate).  The Bee config mirrors clus_all_apa so the 'clustering' layer of the
    // PR job's zip is directly comparable to mabc-all-apa.zip, except save_opflash
    // is off: the op display needs the per-cluster flashpred pcarray, which is
    // consumed by the Q/L job's pre-pipeline op dump and is not in the tarball.
    pr(anodes, dump=true, bee_sink=null, pipeline_names=[], tensor_outname='',
              // reset_shower_ids_per_event (sbnd_xin/docs/110; PR 535 review): restart
              // the process-wide PR::Shower id counter at the start of every event, so
              // every event's shower ids equal a one-event process's whether the job
              // runs one event (the LArSoft 1-step, per-event PR jobs) or many (the
              // 2-step wct-pr.jsonnet, group mode).  In a one-event process it resets a
              // counter that is already 0, so outputs do not change.  The ids label
              // showers (logs, the PrDisplayDump json) and order ties within an event,
              // which a per-process offset cannot change.  Default ON so every PR job
              // built from pr() -- both chains -- is configured the same.
              reset_shower_ids_per_event=true,
              // dl_vtx_dump (ai-helper issue 35): record every DL-vertex network call
              // (dual-chain OFF + production pass: exact input cloud, payload, decision)
              // and write T_dlvtx_call / T_dlvtx_cloud into tracking-pr.root, with the
              // MC truth vertex shifted into the cloud frame by the TrueFwd SCE map.
              // Recording only.  Default false => every key omitted => byte-identical.
              dl_vtx_dump=false,
              // tcn_overrides (ai-helper issue 35): TaggerCheckNeutrino keys merged LAST,
              // over the tcn_knobs bag AND the named keys pr() sets itself, for
              // experiments from a top-level job (e.g. {dl_vtx_dual_chain: false}).
              // Default {} => byte-identical.  NOTE: {dl_vtx_dump: true} here records
              // but does not configure the writer's sce_field / dl_vtx_dump (the
              // dl_vtx_dump argument does both); T_dlvtx_call.truth_sce_applied says which.
              tcn_overrides={},
              // save_in_scope (doc 87): add the per-cluster T_cluster tree to
              // tracking-pr.root -- the in-scope set (switch_scope's scope_filter,
              // the SAME predicate the Bee clustering layer is gated on) plus the
              // per-bundle summary.  It is what lets an arm run with mabc-pr.zip
              // and the pctree suppressed and still produce a full nusel table.
              // C++ default false.  Key omitted when off => byte-identical config.
              save_in_scope=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              // flash_by_gid (doc 99): resolve T_cluster's flash columns through
              // Cluster::get_matched_flash() (the globally-unique
              // matched_flash_gid against the merge-safe "opflash" PC) instead of
              // Cluster::get_flash() (the per-input "flash" row index, which the
              // multi-APA merge invalidates for every cluster not matched on the
              // primary input -- 49.4% of production rows name the wrong real
              // flash).  C++ default false, so PDVD's own fork
              // (PdvdPrMagnifyTrackingVisitor) does not move -- its gid-uniqueness
              // precondition is still unchecked and its doctest pins it off.
              // FLIPPED TRUE for SBND production 2026-09-03 on the owner's word
              // (doc 99 sec 10); ref/prod-2026-09-05.  The default lives here and
              // not only on the per-event job's TLA because
              // wcls-img-clus-matching-xin.jsonnet -- the SBND LArSoft chain --
              // calls pr() without passing it (pr-operating-point.jsonnet does not
              // carry the key), so a TLA-only flip would have left LArSoft on the
              // defect.  Diagnostic columns only: no archive byte moves.
              flash_by_gid=true,
              // pr_bee (doc 87): write pr_evt<ID>/mabc-pr.zip.  false => bee_zip is the
              // empty string, which MultiAlgBlobClustering reads as "write no Bee
              // zip at all" (an empty name used to raise IOError, so it was never
              // a legal value).  DEFAULT TRUE = today's behaviour, byte-identical.
              pr_bee=true,
              // retile_sampler_strategy (doc sbnd_xin/pr/149): the strategy of the
              // RETILE samplers only (improve2 -> steiner / steiner_refresh, i.e. the
              // Steiner cloud every PR stage reads); the clustering job's 3d PC keeps
              // 'stepped'.  'charge_stepped' => the prototype's retile rule
              // (bs_live_face above; PDHD/PDVD production since docs pdvd/108 / 103).
              // FLIPPED FOR SBND by doc sbnd_xin/118 on the owner's go 2026-09-20:
              // null => 'charge_stepped' at the improve2 call site below (was
              // 'stepped').  It is one third of the PDHD/PDVD trajectory package and
              // was NOT separable on its own -- doc 116 sec 16.3 measures the vertex
              // gain as super-additive (cs alone +0.8 pt at 1 cm, p 0.52; with the
              // Steiner pricing +2.5; with the fit keys +4.3, p 0.00027), so the three
              // are flipped together and no subset of them was ever graded.  It is
              // also the whole CPU cost: it triples both Steiner graph builds
              // (doc 116 sec 14, x2.9 and x3.4).  Escape hatch:
              // -S retile_sampler_strategy='stepped' restores the pre-flip sampler.
              // retile_sampler_wire_product / retile_sampler_charge_threshold
              // override the C++ 2500 / 4000 and are read only under
              // 'charge_stepped'.  null => keys omitted (untuned on SBND; doc pr/150
              // level R2 tried 6000 and it did not pass).
              retile_sampler_strategy=null,
              retile_sampler_wire_product=null,
              retile_sampler_charge_threshold=null,
              // resample_live_strategy (doc sbnd_xin/pr/149 round 2): the strategy of
              // the 'resample_live' stage (ClusteringResampleLive), which re-samples
              // every live blob's "3d" cloud -- the cloud switch_scope, the taggers,
              // basic_pid and TrackFitting's main association read -- before any other
              // stage, as the prototype's PR executables do.  The stage runs only when
              // named in pipeline_names (wct-pr-perevt.jsonnet prepends it when its TLA
              // is set); null here => cm_by_name.resample_live is never evaluated =>
              // compiled config byte-identical.  'charge_stepped' / 'stepped' (the
              // latter = the identity gate).
              resample_live_strategy=null,
              // bundle_truth_iids (pr_ml doc 23 sec 11.9): truth_nu rows whose clusters form the
              // bundle_no_light bundle (light-less simulation with CORSIKA cosmics: the "perfect Q/L"
              // stand-in; needs the per-point truth cloud).  C++ default empty = every cluster.  Key
              // omitted when empty => byte-identical compiled config.
              bundle_truth_iids=[],
              // steiner_terminal_min_separation (doc sbnd_xin/pr/149 amendment 1; cm,
              // default 0): Grapher::Config::terminal_min_separation (doc pdvd/37
              // round 2) on BOTH CreateSteinerGraph instances (steiner,
              // steiner_refresh), as PDHD/PDVD pr.jsonnet pass it.  A kept terminal
              // suppresses every lower-charge terminal strictly within this 3-D
              // distance.  0 => key omitted => byte-identical.
              steiner_terminal_min_separation=0,
              // pr_ml doc 34 sec 8.18: Steiner path filter with the terminal's own wire plane, an empty path tree not close.  C++ default false; key omitted when false => byte-identical config.
              steiner_path_filter_own_wpid=false,
              // pr_ml doc 36 sec 2.2-2.3 (E1; toolkit 53de4bf0).  C++ defaults: false / "" / "".  path_filter_skip skips Phase 3 (filter_by_path_constraints); terminals_inject_file replaces Phase 1 by the file's terminals; terminals_dump_file writes the Steiner-step cluster and each phase's terminals (the refresh pass appends .refresh).  Keys omitted when off => byte-identical config.
              steiner_path_filter_skip=false,
              steiner_terminals_inject_file="",
              steiner_terminals_dump_file="",
              // doc sbnd_xin/pr/150: the PDHD/PDVD Steiner seed knobs, threaded into
              // BOTH CreateSteinerGraph instances (steiner, steiner_refresh) exactly
              // as pdhd/pr.jsonnet and protodunevd/pr.jsonnet pass them.
              //   steiner_blank_plane_mode   (doc pdvd/114) blank-plane admission
              //     policy for the terminal candidates: 'wcp' (C++ default,
              //     SteinerGrapher.h:136) | 'prefer3' | 'nearby' | 'prefer3+nearby';
              //     steiner_blank_plane_radius is the nearby radius (a LENGTH, C++ 0).
              //   steiner_base_weight_blank_alpha / steiner_base_weight_scope
              //     (doc pdvd/115) price the Steiner BASE graph by zero-charge planes
              //     before the Voronoi step: alpha per blank plane (C++ 0,
              //     SteinerGrapher.h:150), scope 'tree' (C++ default, :156) |
              //     'tree+path'.
              // PDHD/PDVD production = 'prefer3' / 0.5 / 'tree+path' (doc pdvd/116).
              // FLIPPED FOR SBND by doc sbnd_xin/118 on the owner's go 2026-09-20:
              // null => 'prefer3' / 0.5 / 'tree+path' at BOTH call sites below (was
              // the C++ defaults 'wcp' / 0 / 'tree' = keys omitted).  Graded on the
              // round-3 SBND MC with truth (docs 115/116/117): no primary metric
              // moves, and the true vertex gets closer -- nuecc within 1 cm
              // 599 -> 669 of 1626 (+4.31 pt, p 0.00027), within 2 cm +2.8 pt
              // (p 0.023), median nearest-candidate distance 0.960 -> 0.840 cm
              // (p 0.00026), and the SELECTED signal's own vertex 0.850 -> 0.780 cm
              // on nuecc>4 (p 0.00026) and 0.830 -> 0.760 cm on cv numu (p 0.017);
              // trajectory closure R2D_W 2.13 -> 1.44 % nuecc, 0.81 -> 0.54 % cv.
              // This flip OVERRIDES the recommendations of doc 116 sec 15.4 and the
              // frozen HOLD of doc 117 sec 11: those rules had the vertex metric
              // pre-registered as SECONDARY.  The owner overrode that explicitly --
              // see doc 118 sec 1, and the pdhd_track_fitting.json _comment_d108
              // precedent, before assuming the frozen table was satisfied.
              // Flipped as a package with retile_sampler_strategy='charge_stepped'
              // and the two fit keys in sbnd_track_fitting.json; the gain is
              // super-additive, so no partial adoption is graded.  MUST stay paired
              // with dl_vtx_dual_chain=true (doc 117 sec 10.2: the trajectory with
              // fit_exclusion=false is the worst cell of that grid).
              // Escape hatch: -S steiner_blank_plane_mode='wcp'
              // -S steiner_base_weight_blank_alpha=0 -S steiner_base_weight_scope='tree'
              // emits the C++ defaults.  The radius stays null = C++ 0, key omitted.
              steiner_blank_plane_mode=null,
              steiner_blank_plane_radius=null,
              steiner_base_weight_blank_alpha=null,
              steiner_base_weight_scope=null,
              // trackfitting_config_file: the SBND TrackFitting parameter JSON.
              // DEFAULT = the canonical in-tree file, resolved through
              // WIRECELL_PATH by TaggerCheckSTM/TaggerCheckNeutrino
              // (Persist::resolve; an absolute path is passed through unchanged).
              // '' selects the C++ preset defaults, which are uBooNE-hard-coded --
              // never right for SBND, which is why this no longer defaults to ''.
              trackfitting_config_file='pgrapher/experiment/sbnd/sbnd_track_fitting.json',
              particle_dataset=null, extra_uses=[],
              // dl_weights: SCN (DL) neutrino-vertex weights, WIRECELL_PATH-resolved.
              // DEFAULT = the uBooNE-trained net, i.e. the DL vertex is ON for SBND
              // (owner adopted 2026-07-30 on nueCC48 evt 18253/1/172230, where the
              // geometric vertex sat at the far end of a proton track and the DL
              // vertex moved it 9.7 cm onto the true interaction point -- docs/pr/4).
              // '' restores the geometric-only vertex (still what every identity
              // gate must pass, CLAUDE.md M4).  The weights remain uBooNE-TRAINED:
              // SBND retraining is docs/pr/2 gap G3 and stays open.
              // REQUIRES libpython preloaded in the job (LD_PRELOAD=libpython3.11.so.1.0);
              // without it the SCN module import fails and the code falls back to the
              // geometric vertex with a single WARN line -- grep the log for
              // "DL vertex failed" (expect none).
              dl_weights='uboone/scn_vtx/t48k-m16-l5-lr5d-res0.5-CP24.pth',
              // DL re-rank operating point, threaded for A/B runs (doc pr/79).
              // min_accept: rerank-total acceptance threshold for the DL route
              // (TaggerCheckNeutrino); top_k: DL voxel candidates admitted to
              // the reranker.
              // min_accept 4.0 -> 10.0 adopted 2026-08-15 (owner, doc pr/79):
              // live A/B on the 473-label hand-scan measured +36/473 correct
              // (322 -> 358; 51 fixed / 15 regressed, every regression's
              // baseline DL total in [4,10)).  Pass 4.0 for the pre-flip arm.
              dl_vtx_min_accept_score=10.0,
              dl_vtx_top_k=5,
              // doc pr/105: dl_vtx_rerank=false selects the legacy single-argmax
              // DL branch (top voxel snapped, dl_vtx_cut gate, else the
              // traditional vertex) -- strategy 3.1 of the vertex-selection
              // comparison.  Default true = the pinned production value, so the
              // compiled JSON is byte-identical when unset.
              dl_vtx_rerank=true,
              // beam_window: internal-unit [low, high] on the matched flash time
              // (cluster_t0).  DEFAULT = the SBND BNB gate after the
              // frame_apply_at_caf correction, which is what production passes
              // (run_nusel_evt.sh BEAM_WINDOW="0.2,2.2").  [0,0] disables it and
              // makes beam_window_only inert.
              beam_window=[0.2 * wc.us, 2.2 * wc.us],
              // --- TGM/FC knobs.  Every default below is the SBND PRODUCTION
              // operating point (run_full1k_nusel.sh's flag set: -chord -rescue
              // -rescue-chord -fvz 5 -fvzi 3 -main-pair-real -fvx 2.5 -fvy 3,
              // plus NUCAND/CHORD_MODE defaults), adopted as the module defaults
              // 2026-07-27 (owner; sbnd_xin/docs/64_cfg-sync.md).  They used to
              // sit at the pre-adoption values here and were reached only via
              // runner flags, so cfg/ advertised a configuration nobody ran.
              // Each C++ knob still defaults off/legacy, so other detectors are
              // unaffected; pass the old value here for a pre-adoption A/B:
              //   tgm_neutrino_candidate false, tgm_chord_charge false,
              //   tgm_chord_mode 'chord', tgm_component_extremes false,
              //   tgm_component_rescue false, tgm_rescue_chord false,
              //   tgm_main_pair false, tgm_main_pair_mode 'path',
              //   tgm_fv_zmax_margin 3, tgm_fv_zmax_margin_interior 0,
              //   tgm_fv_x_margin 2, tgm_fv_y_margin 2.5. ---
              tgm_neutrino_candidate=true, tgm_chord_charge=true,
              tgm_chord_mode='path', tgm_component_extremes=true,
              tgm_component_rescue=true, tgm_rescue_chord=true,
              tgm_main_pair=true, tgm_main_pair_mode='real',
              tgm_fv_zmax_margin=5, tgm_fv_zmax_margin_interior=3,
              tgm_fv_x_margin=2.5, tgm_fv_y_margin=3,
              save_stm_fit=false, unmerge_bundle_mode='real',
              // doc pr/34 §10 particle-flow (Bee mc tree) port-fidelity knobs.
              // C++ defaults false; keys omitted when off => byte-identical
              // pre-knob config.  Display-only stage: mc.json is the artifact.
              pf_track_main_cluster_only=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              pf_track_bridged_clusters=true,  // doc pr/40 round 9 B2; C++ default false. SBND PRODUCTION -- doc sbnd_xin/120 sec 4.
              pf_shower_vertex_barrier=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              pf_shower_parent_precedence=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              pf_pi0_node_per_id=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              pf_pdg_name_prototype_fallback=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              // doc pr/38 Round 4: graph-faithful parentage for barrier-orphaned
              // PF track segments.  C++ default false; key omitted when off =>
              // byte-identical pre-knob config.  Display-only (mc.json).
              pf_orphan_track_parentage=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              // doc pr/65 round 3: audit-only orphan net -- log unclaimed
              // segments, fabricate no PF-root node.  C++ default false; key
              // omitted when off => byte-identical.  Display-only (mc.json).
              pf_orphan_audit_only=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              // doc pr/84 round 2 (F1/F2): vertex-touching pseudo-parent
              // suppression + remote-gap anchor.  C++ defaults false/3cm/8cm;
              // keys omitted when off/null => byte-identical pre-knob config.
              // Display-only (mc.json).  Scalar params are in cm.
              pf_direct_when_touching=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              pf_touch_max=null,
              // doc 77 round 1 (2026-08-24): pf_touch_cross_main/_max
              // removed -- zero movers, F1.0 probe failure (pr/84:607/622).
              pf_pseudo_gap_from_main=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              // doc pr/84 round 3 (G1): guarantee unique jsTree node ids in
              // mc.json.  C++ default false; key omitted when off =>
              // byte-identical pre-fix config.
              pf_unique_node_ids=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              // pf_drop_stray_satellites (doc pr/92): skip showers the kine
              // side's kine_drop_stray_satellites gate dropped from Enu, so
              // the PF tree and Enu describe the same particle set.  Inert
              // unless that kine knob is also on.  C++ default false; key
              // omitted when off => byte-identical pre-pr/92 config.
              pf_drop_stray_satellites=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              // pf_orphan_confident_track (doc pr/93 round 4): emit a root PF
              // node for an unclaimed main-cluster segment with a confident
              // non-electron template PID, length > pf_orphan_track_min_cm
              // (null => C++ 50cm), and straight-long (SBND 18255-315167's
              // freed 150.7cm proton).  C++ default false; keys omitted when
              // off => byte-identical.
              pf_orphan_confident_track=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              pf_orphan_track_min_cm=null,
              // pf_orphan_guard_freed (doc pr/123 round 2): root PF node
              // for a pass4-track-guard-freed segment (kPass4GuardFreed);
              // C++ default false. Key omitted when off => byte-identical.
              pf_orphan_guard_freed=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              // pf_orphan_near_cross_cluster (doc pr/128): PF node for an
              // unclaimed CROSS-CLUSTER track segment whose fit points come
              // within pf_orphan_near_gap_cm (null => C++ 5cm) of the emitted
              // candidate and which is longer than pf_orphan_near_min_len_cm
              // (null => C++ 30cm).  Every orphan pool is same_cluster gated,
              // so this class reaches no output (SBND 18255-137238's muon).
              // C++ default false; keys omitted when off => byte-identical.
              pf_orphan_near_cross_cluster=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              pf_orphan_near_gap_cm=null,
              pf_orphan_near_min_len_cm=null,
              // Continuation terms (doc pr/128 §3.1): the touch must be
              // END-to-END and run STRAIGHT ON.  Proximity alone admitted two
              // cosmics on SBND 18255-72786 (+1151 MeV on a 701 MeV
              // candidate).  null => C++ 10cm / 30deg.
              pf_orphan_near_end_tol_cm=null,
              pf_orphan_near_kink_deg=null,
              // pf_conn4_near_candidate (doc pr/128): stop skipping a conn-4
              // shower whose closest approach to the main cluster is within
              // pf_conn4_near_gap_cm (null => C++ 20cm) -- the candidate's own
              // material that pr/74 conn3_unreachable or the pr/123+pr/124
              // prune re-seeds stamped conn-4 (SBND 18255-105074, 377 MeV).
              // Far conn-4 (490 of 514 showers, >=50cm) stays skipped.
              // C++ default false; keys omitted when off => byte-identical.
              pf_conn4_near_candidate=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              pf_conn4_near_gap_cm=null,
              // pf_track_owns_loose_vertex (doc pr/93 round 4): a vertex the
              // track BFS reached via a real segment is not claimable by a
              // root shower whose only tie to it is the loose fill_sets view
              // (SBND 18264-69314's 67 MeV daughter stolen from its muon).
              // C++ default false; key omitted when off => byte-identical.
              pf_track_owns_loose_vertex=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              // restore_demoted_mains (doc pr/20 Part I P2; C++ default false,
              // key omitted when null => byte-identical pre-knob config): tag a
              // split-off part that was ITSELF a matched bundle main before the
              // flash-time merge with flag_demoted_main.  Requires the Q/L stage
              // to have run with save_bundle_main_provenance, else the visitor
              // warns and flags nothing.  Only the OUTER (flash) un-merge takes
              // it -- unmerge_assoc undoes the isolated grouping, a different
              // question.
              restore_demoted_mains=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              // require_provenance (doc pr/23 sec 4.2; C++ default false, key
              // omitted when null => byte-identical pre-knob config): with
              // restore_demoted_mains on, ABORT on a pctree with no wasmain
              // array (a legacy pre-pr/20 tree) instead of warn-and-skip.
              // Legacy-tree runs opt out with false explicitly.
              require_provenance=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              // evaluate_demoted_mains (doc pr/20 Part I P3; C++ default false,
              // key omitted when false => byte-identical pre-knob config): let
              // TaggerCheckTGM / STM / FC evaluate a cluster carrying
              // flag_demoted_main.  Inert unless restore_demoted_mains above put
              // the flag there.
              evaluate_demoted_mains=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              // tgm_exempt_demoted_main (doc pr/25, SBND evt 320029; C++ default
              // false, key omitted when false => byte-identical pre-knob
              // config): with tgm_main_pair on, TaggerCheckTGM's
              // main_pair_rejects vetoes EVERY demoted-main pair
              // unconditionally (its own real_cluster_main/path-component
              // provenance is all-zero by construction post-carve) -- this
              // exempts flag_demoted_main clusters from that veto so the
              // usual CASE-A/CASE-B boundary geometry actually runs on them.
              // DESIGNED, NOT the SBND default -- changes cosmic verdicts,
              // owner sign-off pending (escalation rule 1).
              tgm_exempt_demoted_main=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              // skip_cosmic_companions / cosmic_companion_min_length (doc pr/20
              // Part I P4; C++ defaults false / 0, keys omitted when off =>
              // byte-identical): act on the verdict P3 produced -- drop a TGM/
              // STM-tagged companion from the neutrino's other_clusters, unless
              // it is shorter than the floor (cm).  Inert without P3.
              // nu_fallback_demoted_mains (docs/73 sec 12, round 3): when NO
              // candidate survives the primary loop, consider demoted mains
              // (same gates).  Inert without restore_demoted_mains upstream;
              // pairs with evaluate_demoted_mains (P3) so the candidates carry
              // tagger verdicts.  SBND PRODUCTION ON since 2026-08-17
              // (docs/73 sec 12 owner flip).
              // sp_photon_flag: store the single-photon tagger's verdict in
              // TaggerInfo::photon_flag, as prototype NeutrinoID.cxx:271 does.
              // The port ran singlephoton_tagger() and filled its shw_sp_*
              // features but discarded the verdict (docs/pr/26 sec. 8.2).
              // C++ default false = that gap; key omitted when off =>
              // byte-identical.  Only the uBooNE tagger ntuple's photon_flag
              // branch changes when on -- nothing in the chain reads it.
              // mip_dqdx: SBND MIP dQ/dx scale in e/cm handed to
              // TaggerCheckSTM AND (since docs pr/7-pr/8) to
              // tagger_check_neutrino as the PR chain's flat-template/cal_4mom
              // amplitude (C++ default 50000 = MicroBooNE).  56000 is the
              // SBND value derived in sbnd_xin/docs/48; pass 50000 to isolate
              // the reference-table change from the MIP-scale change in an A/B.
              mip_dqdx=56000,
              // stm_consistent_fv: TaggerCheckSTM's containment gate uses the
              // same fiducial + margins as tagger_check_tgm / tagger_check_fc.
              // Default TRUE = SBND production; pass false to restore the
              // pre-doc-49 FiducialUtils fallback for an A/B.  Details at the
              // tagger_check_stm call below.
              stm_consistent_fv=true,
              // stm_accept_guards: the doc-63 round-1 STM acceptance guards
              // (charge-desert one-objectness veto, spike-not-ramp nu-vertex
              // veto, eval ratio2 normalization cap).  C++ default false.
              // DEFAULT TRUE = SBND production as of doc 63 (owner
              // 2026-07-26); pass false for a pre-campaign A/B (key then
              // omitted => byte-identical pre-knob config).
              stm_accept_guards=true,
              // stm_proton_muon_guard: the doc-63 round-2 muon-consistency
              // guard on detect_proton (C++ default false; key omitted when
              // off => byte-identical).  DEFAULT TRUE = SBND production as
              // of doc 63 (owner 2026-07-26).
              stm_proton_muon_guard=true,
              // stm_cathode_guard: the doc-63 round-3 cathode-truncation veto
              // (C++ default false; key omitted when off => byte-identical).
              // DEFAULT TRUE = SBND production as of doc 63 (owner
              // 2026-07-26).
              stm_cathode_guard=true,
              // stm_anode_dist_fix: the doc-63 round-4a fix of the inverted
              // face selection in check_stm_conditions' dist_to_anode helper
              // (the anode-clipped-TGM catch fired at the SBND cathode).
              // C++ default false; key omitted when off => byte-identical.
              // DEFAULT TRUE = SBND production as of doc 63 (owner
              // 2026-07-26, after validation).
              stm_anode_dist_fix=true,
              // stm_second_track_guard: the doc-63 round-4b/4c second-track
              // vetoes (long straight leftover past the kink; long MIP-like
              // other-track segment).  C++ default false; key omitted when
              // off => byte-identical.  DEFAULT TRUE = SBND production as of
              // doc 63 (owner 2026-07-26, after validation).
              stm_second_track_guard=true,
              // stm_deficit_guard / stm_vertex_kink_guard: the doc-63
              // round-5 stop-region vetoes (charge-deficient end with no
              // Bragg = truncation; sharp end turn into a hot prong =
              // vertex).  C++ defaults false; keys omitted when off =>
              // byte-identical.  DEFAULT TRUE = SBND production as of doc 63
              // (owner 2026-07-26, after validation).
              stm_deficit_guard=true,
              stm_vertex_kink_guard=true,
              // stm_kink_asym_enable: doc pdvd/56 T1b -- a third, additive
              // OR-clause in find_first_kink's charge gate, admitting an
              // ASYMMETRIC kink (Bragg into a cold Michel) that the existing
              // "both arms hot" clauses never accept.  C++ defaults
              // false/1.2/0.5; keys omitted when off => byte-identical.
              // DEFAULT FALSE: out of scope this round (doc pdvd/56 T1b is
              // scored on PDVD's hand-scan record only; no SBND validation
              // has run).
              stm_kink_asym_enable=false,
              stm_kink_asym_entry_mip=1.2,
              stm_kink_asym_far_mip=0.5,
              // stm_descent_guard: doc-94 round-1 veto on a stop reached
              // travelling UPWARD or near-horizontally.  A cosmic stopping
              // muon arrived from the sky, so it entered a boundary face
              // ABOVE the point where it stopped.  DEFAULT FALSE -- the cut
              // is set from the measured population, and stm_descent_cos_y
              // +1.01 is above the feature's range, so turning the boolean on
              // WITHOUT lowering the cut is a pure probe that changes no
              // verdict.  C++ defaults false/+1.01/10; keys omitted when off
              // => byte-identical.  See sbnd_xin/docs/94.
              stm_descent_guard=false,
              stm_descent_cos_y=1.01,
              stm_descent_min_cm=10.0,
              // stm_vertex_hadron_guard: doc-94 veto on a LONG, HEAVILY
              // IONIZING prong off the fitted main -- a proton from a neutrino
              // vertex, which check_other_tracks (a second-MUON predicate)
              // lets through because protons scatter and every clause there
              // wants straightness > 0.975 or MIP-band charge.
              // DEFAULT TRUE = SBND production as of doc 94 (owner
              // 2026-09-02, after the validation below).  NOT byte-identical.
              //   - recovers 3 of the 4 events the owner adjudicated as
              //     neutrinos: 966-2-22, 304-6-28, 146-60-31 all flip
              //     STM -> nu-candidate.  (707-18-12 was adjudicated a
              //     genuine STM on 2026-09-02 then re-adjudicated a NEUTRINO
              //     the same day, the owner having re-read the truth; it is
              //     the one of the five that no guard recovers -- docs/94.)
              //   - measured A/B over all 3067 SBND data events: 1 bundle
              //     flips of 34,827, and the owner adjudicated that bundle
              //     (64475:23) a NEUTRINO, so the measured cost is zero;
              //   - breaks 0 of the 36 owner-adjudicated correct STMs
              //     (doc 62, scan-d59k/stm-baseline.tsv);
              //   - causal negative control: len bar raised to 30 cm => 0
              //     fires and every verdict returns to baseline.
              // C++ defaults stay false/12/1.5, so every other detector is
              // untouched; set false for the A/B.
              stm_vertex_hadron_guard=true,
              stm_hadron_len_cm=12.0,
              stm_hadron_mip=1.5,
              // stm_entry_rise_guard: doc-94 round-2 veto on a CONTIGUOUS
              // elevated dQ/dx run ANCHORED at the boundary end of the fit
              // that then DECAYS to the body level -- two particles sharing
              // that stretch, one of which left the detector, so the boundary
              // point is an EXIT and the vertex sits a few tens of cm inside.
              // Every other predicate in TaggerCheckSTM reads the STOP end;
              // this is the only one that reads where the fit starts.
              // Round 3 (owner hand-scan, 2026-09-02) adds stm_entry_kink_deg:
              // the fitted path must also TURN somewhere along the muon.  Two
              // particles meeting at a vertex turn; a single muon carrying a
              // delta-ray fluctuation at the boundary does not.  The AND is
              // what works -- the kink is worthless alone (104 of the 246
              // evaluated STM bundles, 42.3%, clear 22 deg).
              // stm_entry_max_cm 30 -> 60 in the same round: the owner
              // adjudicated 350099 (shoulder 48.8 cm) a NEUTRINO, so the
              // "no decay above 30 cm" premise was wrong, and the kink now
              // carries what that bound was there for.
              //
              // DEFAULT TRUE = SBND production as of doc 94 round 3 (owner
              // 2026-09-02, after hand-adjudicating every bundle it moves).
              // NOT byte-identical.  Validation:
              //   - recovers 827-27-4, the one of the owner's five that the
              //     round-1 vertex_hadron_guard could not: STM -> nu-candidate;
              //   - all 3067 SBND data events: 34,825 bundles identical, 2
              //     flipped, 0 one-arm-only, 0 bundles gain a cosmic tag, 414
              //     of 416 STM bundles keep their tag, and BOTH flips
              //     (164466:7, 350099:15) are bundles the owner adjudicated
              //     NEUTRINOS -- measured contamination ZERO;
              //   - right on 10 of the 11 hand-adjudicated bundles; the one
              //     error is a MISS (707-18-12, docs/94 sec 14), not a false
              //     release;
              //   - probe arm with the cut disabled reproduces the baseline on
              //     3067 of 3067 events;
              //   - causal negative control: frac 1.3 -> 5.0 so no elevated
              //     run can form => 0 fires, every verdict back to baseline.
              // C++ defaults stay false/1.3/5/60/70/22, so every other
              // detector is untouched; set false for the A/B.
              stm_entry_rise_guard=true,
              stm_entry_frac=1.3,
              stm_entry_min_cm=5.0,
              stm_entry_max_cm=60.0,
              stm_entry_min_len_cm=70.0,
              stm_entry_kink_deg=22.0,
              // stm_d66_cuts: the doc-66 sec 12 diffusion-margin cut package
              // (Michel-veto res_length floor 6 -> 6.5 cm, detect_proton
              // track_medium gate 1.0 -> 1.05, block-B ks2 entry 0.05 ->
              // 0.055, C1 peak clause 4.3 -> 4.1).  The 4.0/8.8 diffusion
              // revert moved four owner-adjudicated bundles across the
              // prototype constants by hairline margins; these values were
              // chosen from a full-1000-event margin sweep with zero measured
              // collateral (sbnd_xin/docs/66 sec 12.2).  C++ defaults are the
              // prototype constants; false omits the keys => byte-identical
              // pre-package config.  DEFAULT TRUE = SBND production as of doc
              // 66 (owner 2026-07-27).
              stm_d66_cuts=true,
              stm_michel_res_cm=6.5,
              stm_proton_tm_max=1.05,
              stm_proton_b_ks2_max=0.055,
              stm_proton_c_peak_max=4.1,
              // beam_window_only: run the PR tail (steiner + TGM + STM + FC)
              // ONLY on the beam-coincident bundle -- the main clusters whose
              // matched flash time (cluster_t0) falls in beam_window, plus (for
              // steiner) the companions sharing their matched_flash_gid.
              // DEFAULT TRUE = SBND production as of doc 56: the taggers are
              // validated cosmic/containment verdicts for the beam bundle, and
              // the out-of-time bundles they used to be run on are cosmics by
              // construction (~11 bundles/event, 1 in window).  Pass false to
              // restore the evaluate-every-bundle behavior (C++ knobs default
              // off, keys omitted => compiled config byte-identical to the
              // pre-doc-56 one).  Inert if beam_window is empty.
              beam_window_only=true,
              // nu_skip_cosmic: tagger_check_neutrino skips in-window mains
              // already tagged cosmic upstream (flag_TGM, flag_STM, or Q/L
              // lm_flag>0), so neutrino PR runs only on untagged nu candidates.
              // Per-main: a cosmic-tagged longest bundle does not veto a clean
              // runner-up.  C++ default false (key omitted when off =>
              // byte-identical uBooNE config).  DEFAULT TRUE for SBND (owner
              // 2026-07-30, sbnd_xin/docs/pr/3); zero production impact while
              // tagger_check_neutrino is not in pipeline_names.
              // nu_skip_cosmic_bundle: lift that verdict from the main to the
              // whole flash bundle -- if ANY in-window main sharing a
              // matched_flash_gid is cosmic-tagged, no main of that bundle is
              // eligible, so neutrino PR does not run on the bundle at all.
              // Needed because a bundle can hold a second main: SBND evt
              // 18255/52195 gid 6 holds the TGM-tagged 513 cm cathode-crosser
              // AND a 5-point 1.7 cm shard, and under the per-main rule the
              // shard became the nu candidate and pulled the bundle's untagged
              // 400 cm associated muon through a full PR + track fit.
              // C++ default false (key omitted when off => byte-identical
              // uBooNE config).  DEFAULT TRUE for SBND (owner 2026-08-01,
              // sbnd_xin/docs/pr/3 sec. 8).  NOT bit-identical: it removes PR
              // output on cosmic bundles that previously produced it.
              // nu_skip_cosmic_bundle_min_length (cm): design-A guard on the
              // bundle veto (docs/pr/16 sec. 7).  An UNTAGGED in-window main at
              // least this long survives the veto: the TGM/STM taggers examined
              // it and declined to tag it, and the cosmic-tagged bundle-mate
              // stays out of the PR ensemble regardless (companions are
              // associated-only).  Unexamined shards (out-of-scope mains carry
              // no verdict; evt 52195's 1.3 cm shard) stay vetoed.  C++ default
              // 0 = veto every bundle-mate (key omitted => byte-identical).
              // DEFAULT 15 for SBND (owner 2026-08-01): restores evt 10550's
              // 18.5 cm candidate, keeps 13 cm and below vetoed.
              nu_skip_cosmic_bundle_min_length=15,
              // dir_weak_use_score: route the PR chain's direction-weakness
              // reads through segment_is_dir_weak() -- the faithful port of the
              // prototype's ONLY public accessor ProtoSegment::is_dir_weak()
              // (score>0.07/0.13 thresholds; sentinel score 100 = weak).  The
              // original port read the raw flag at all ~83 sites (docs/pr/6).
              // C++ default false (key omitted => byte-identical uBooNE
              // config).  DEFAULT TRUE for SBND (owner 2026-07-30); zero
              // production impact while tagger_check_neutrino is not in
              // pipeline_names.
              dir_weak_use_score=true,
              // mip_dqdx_median: the PR chain's median-dQ/dx threshold scale in
              // e/cm (C++ default 43000 = uBooNE; every x1.2/1.3/1.4/1.75...
              // ratio cut is quoted against it -- docs pr/7 sec 5, pr/8).  The
              // 50k-role flat-template amplitude reuses the existing mip_dqdx
              // arg above (56000).  48000 keeps the uBooNE 43/50 internal ratio
              // (owner 2026-07-30, placeholder pending an SBND median-MIP
              // measurement).  null falls back to the uBooNE default.
              mip_dqdx_median=48000,
              // Proton-template direction vote (doc pr/8): when the muon-vs-flat
              // direction gate abstains both ways, a proton-consistent, clearly
              // asymmetric template fit toward a free end declares the direction
              // (guards G1-G4).  C++ default false (key omitted => byte-identical
              // uBooNE config).  DEFAULT TRUE for SBND (owner 2026-07-30);
              // score/asym thresholds stay at the C++ defaults 0.25/1.3 pending
              // the pr/8 sec 6 calibration.
              proton_dir_vote=true,
              // Endpoint-trim retry (doc pr/9 sec 6 F1): on double abstention,
              // retry the dQ/dx PID once with exactly 1 sample excluded at the
              // hypothesized stopping end -- an ill-defined endpoint dilutes or
              // inflates the tip dQ/dx, which is compared against the template's
              // Bragg maximum (evt 172230: tip -37% vetoed a clean proton;
              // trimmed retry passes at score 0.077).  Dynamic: trims 0 samples
              // when the untrimmed comparison already decides, never more than
              // 1.  Runs before the proton_dir_vote fallback.  C++ default
              // false (key omitted => byte-identical uBooNE config).  DEFAULT
              // TRUE for SBND (owner 2026-07-30).
              endpoint_trim_retry=true,
              // fit_vertex short-segment exclusion (doc pr/9 sec 11 F3c), cm.
              // Segments with wcpt-path length below the cut do not count as
              // vertex-fit legs (they stay in the graph/particle flow): a
              // 0.62 cm drift-blur vertex-activity stub dragged the evt 172230
              // main vertex 2.4 cm via the post-stub refit.  >=3 surviving legs
              // => fit on the survivors; <=2 => skip the fit (the two-leg
              // position was already fit).  null = C++ default 0 = legacy
              // include-all (key omitted => byte-identical uBooNE config).
              // DEFAULT 1.0 cm for SBND (owner 2026-07-30, deliberate
              // prototype divergence).
              fit_vertex_min_seg_length=1.0,
              // cathode_x / cathode_kink_xcut (cm): the cathode kink veto,
              // doc pr/20 Part II B0.  segment_search_kink's four accept
              // criteria are each guarded by para_angle > 7.5-15 deg, a guard
              // against isochronous imaging artifacts that is INVERTED at the
              // cathode -- the crossing is drift-x dominated (para_angle
              // 61-78 deg, wide open) while the ~2 cm transverse mismatch
              // across the gap supplies the turn, so one cosmic leaves the PR
              // graph as two segments.  cathode_kink_xcut suppresses kink
              // ACCEPT candidates within that distance of x = cathode_x; the
              // angle arithmetic itself is untouched.
              // null = C++ default 0 = OFF (key omitted => byte-identical).
              cathode_x=0,
              // cathode_wide_kink_angle (deg) / _skirt / _baseline (cm): the
              // wide-baseline cathode kink ACCEPT, doc pr/47 sec 8 (O1) --
              // the converse of the veto above.  At a cathode-crossing fit
              // index the shipped index-windowed refl_angle statistic is
              // suppressed by the gap/distortion (52085: a genuine 33-38 deg
              // two-prong junction measures only ~23 deg locally), so a fifth
              // accept path fires when the skirt-excluded PCA turn angle
              // across the crossing exceeds the angle cut.  null = C++
              // default 0 = OFF (key omitted => byte-identical).
              // shower_topo_demote_len (cm, doc pr/25 sec 3): demote any
              // kShowerTopology segment longer than this to a track.  Owner
              // hand-scan 2026-08-03: 10/10 long shower-topology segments on
              // a selected nu-candidate main cluster are tracks, none showers.
              // null = C++ default 0 = OFF (key omitted => byte-identical).
              // ---- doc sbnd_xin/docs/pr/30 §11 port-fidelity knobs ------------
              // All five default to the pre-pr/30 behaviour, so the compiled JSON is
              // byte-identical until one is set.  See cfg/pgrapher/common/clus.jsonnet
              // for what each does.  fit_exclusion (P1) and oov_prototype_parity (F2)
              // turn NEW behaviour on (default off); first_seg_local_pca (P2) and
              // other_seg_relaxed_accept (P4) gate behaviour that is ALREADY production,
              // so null = on = legacy and false restores the prototype's narrower
              // version.  doc 77 round 1 (2026-08-24): graph_endpoint_strict (P8)
              // removed -- "must stay OFF" (pr/30 P8; pr/86:450).
              // shower_topo_proto_dir (doc pr/31 sec 11, F2 was P2): true skips the
              // stage-3 segment_determine_shower_direction call, leaving the topology
              // shower with the direction segment_is_shower_topology set -- the
              // prototype's state.  C++ default false = today's path = byte-identical.
              // doc pr/32 sec 11: the four stage-4 vertex-ID port fixes.  C++
              // default false = today's path; keys omitted => byte-identical.
              // The SBND operating point lives in wct-pr-perevt.jsonnet.
              // doc pr/31 sec 12: the sec 10.12 topology/PID/direction port
              // fixes (F5 cont-muon 30cm dir3, F6 empty-window abstain, F3
              // shower-topo reset, F1 preserve-4mom, F4 local median, F7
              // vertex-by-index -- F7 deliberately dormant pending pr/30 F4).
              // C++ default false = today's path; keys omitted =>
              // byte-identical.  The SBND operating point lives in
              // wct-pr-perevt.jsonnet.
              // Steiner TERMINAL filter fidelity (doc pr/29 D1 and D12).  Both
              // OFF here = the historical toolkit behaviour, keys omitted =>
              // byte-identical config.  Turning either on can only ADD Steiner
              // terminals, never remove them, because both restore a way for a
              // terminal to PASS the reference-containment test:
              //   steiner_terminal_wire_tol=1     the prototype's one wire of
              //     slack on both sides of all three planes.  Applies ONLY to
              //     the terminal filter; get_extreme_wcps shares the C++ helper
              //     and correctly keeps the exact test the prototype gives it.
              //   steiner_terminal_adjacent_slice=true   makes the t+-1 slice
              //     fallback actually resolve.  The time_blob_map key is in
              //     TICKS, so the historical step of 1 matches nothing on SBND
              //     (4 ticks per slice) and the whole branch is dead.
              // NOT flipped on by default: that is an unconditional production
              // output change (CLAUDE.md sec.5 rule 1) and is the owner's call.
              steiner_terminal_wire_tol=1,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              steiner_terminal_adjacent_slice=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              // Steiner EDGE-WEIGHT charge fidelity (doc pr/29 D2).  OFF here =
              // the historical toolkit behaviour, key omitted => byte-identical.
              //   steiner_edge_charge_forward_dead_mix=true   weights steiner
              //     edges with charges computed under the disable_dead_mix_cell
              //     this chain actually passes (false), as the prototype does;
              //     the toolkit dropped the argument at the call and always
              //     took the true branch of calc_charge_wcp.
              // Unlike the two above this can move a weight in EITHER
              // direction, so it can add or drop tree edges.
              steiner_edge_charge_forward_dead_mix=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              // Isochronous first-segment endpoint finding (doc pr/24 round 2,
              // SBND evt 271851): principal-axis endpoints for filled 2-D
              // sheet clusters instead of the wire-footprint boundary metric.
              // false/nulls = C++ defaults (false / 40 cm / 25 cm / 0.35 /
              // 0.02) = OFF (keys omitted => byte-identical).
              // examine_vertices_3 extension-retraction guard (doc pr/24
              // round 5).  false/null = C++ defaults (false / -1.0 cm) = OFF
              // (keys omitted => byte-identical).
              // doc pr/67: log-only trajectory-coverage probe + the
              // counterfactual override for find_proto_vertex's hardcoded
              // main-cluster branch-search round budget.  false/null =
              // C++ defaults = OFF (keys omitted => byte-identical).
              // protect_bundle stage knobs (doc pr/23): the PR-stage
              // overclustering protection (uboone's second graph examination,
              // ProtectOverClustering.cxx).  The stage only acts when
              // 'protect_bundle' is named in pipeline_names -- which the
              // production jobs do by DEFAULT since the doc pr/23 sec 9 flip
              // (owner 2026-08-02).  protect_graph_name: connected_blobs flavor
              // (null => 'relaxed').  protect_cathode_*: the SBND cathode
              // re-join divergence -- INTERNAL units (unlike cathode_kink_xcut
              // one block up, which is cm); nulls => C++ defaults, i.e. the
              // re-join pass disabled (prototype-faithful).
              protect_graph_name="relaxed_strict_img_2d_rescue_long_wtrack",  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              // C++ default true (doc pr/23 ordering): convicted in-window
              // mains (TGM/STM/lm) do not open their bundle.  null => key
              // omitted => C++ default.
              protect_skip_convicted=null,
              // doc pr/94 round 3: let a convicted main open its bundle so the
              // bundle's unconvicted members are graph-examined.  C++ default
              // false; key omitted when null.
              protect_open_convicted_bundles=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              protect_cathode_x=0,
              protect_cathode_rejoin_xcut=5 * wc.cm,
              protect_cathode_rejoin_dyz=4 * wc.cm,
              protect_cathode_rejoin_dis=8 * wc.cm,
              // Direction-agreement fallback for a pair that fails ONLY
              // cathode_rejoin_dyz (doc pr/25, SBND evt 489327): dyz is a
              // frame-aligned transverse-offset bound and rejects an OBLIQUE
              // crosser by construction (the offset across the cathode gap is
              // real track travel, not misalignment).  nulls => C++ default
              // 0 = fallback disabled => byte-identical to the block above.
              // INTERNAL units except protect_cathode_rejoin_angle (degrees).
              protect_cathode_rejoin_perp=30,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              protect_cathode_rejoin_angle=20,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              protect_cathode_rejoin_dir_radius=150,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              protect_cathode_rejoin_dir_npts=20,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              // cosmic_y_* (cm): cosmic_tagger()'s four "reaches the top of the
              // detector" tests, re-anchored from uBooNE's top face (y = +117 cm)
              // to SBND's (y = +200 cm, sbnd_y_top above).  The uBooNE literals
              // 100 / 102 / 80 / 50 cm are 17 / 15 / 37 / 67 cm below its top --
              // an entry-point tolerance for a downward cosmic, which does not
              // scale with detector height -- so SBND keeps the same offsets and
              // gets 183 / 185 / 163 / 133 cm.  At the uBooNE values these cuts
              // are near-meaningless on SBND (100 cm is mid-detector), which is
              // what docs/pr/2 sec 2e(iv) flagged.  DEFAULT ON for SBND (owner
              // 2026-07-30); null on any one of them restores that cut's uBooNE
              // value.  NOT bit-identical: cosmic_tagger verdicts can change.
              // vertex_z_prior_scale (cm): denominator of the upstream-z penalty
              // (z - min_z)/scale that ranks main-vertex candidates against the
              // +0.25-per-track bonuses.  uBooNE's 200 cm spans ~5.2 penalty
              // units over its 1037 cm detector; SBND is 501 cm long, so the
              // same 200 cm halves the prior's dynamic range -- most visible in
              // compare_main_vertices_global, which ranks candidates from
              // DIFFERENT clusters of the beam bundle, where separations do run
              // toward the full detector length.  DEFAULT = the length-scaled
              // 200 x 501/1037 = 96.6 -> 100 cm (owner 2026-07-30).  The
              // alternative reading -- that the prior is a per-cm trade-off
              // against track bonuses and transfers unchanged -- keeps 200;
              // pass null for that (docs/pr/2 sec 2e(iv)).
              // NOT bit-identical: vertex ranking can change.
              // ssm_target_dir / ssm_absorber_dir: the SSM tagger's beam-line
              // reference directions [x,y,z] in the detector frame (docs/pr/2
              // sec 2e(i)).  null = the C++ defaults = the prototype's uBooNE
              // BNB-target / NuMI-absorber vectors, so the compiled config is
              // unchanged.  SBND HAS NO VALUE FOR EITHER YET: the BNB-target
              // direction must be re-derived in the SBND frame, and the
              // NuMI-absorber features have no obvious SBND meaning.  Until
              // then the 8 ssm_*_angle_{target,absorber} features carry uBooNE
              // geometry -- they are only reachable now, not fixed.
              // kine_*: the charge -> kinetic-energy calibration constants of
              // NeutrinoEnergyReco (docs/pr/2 sec 2e(iii)).  null = the C++
              // defaults = the uBooNE-tuned literals they replaced.
              // The three RECOMBINATION survival factors carry SBND values
              // since 2026-07-30 (docs/pr/10 sec 6): the uBooNE empirical
              // 0.7 / 0.5 / 0.35 scaled by the table-integrated survival
              // ratio between the official uBooNE Box at 0.273 kV/cm and the
              // doc-55 free-power SBND fit (C excluded -- degenerate with
              // the fudge factors, which deliberately STAY uBooNE: they
              // absorb gain/lifetime normalization, not field physics).
              // NOT bit-identical: kine-derived BDT features move; the
              // T_kine tree of the pr/3-style tracking-pr.root shows the
              // effect (Enu -12..-14% on nuecc48 172230/235435/444187).
              // null on any one restores that factor's uBooNE value.
              // The plane weights [0.25,0.25,1.0], the 0.04 asymmetry
              // switch and kine_w_value (23.6 eV) still have NO SBND value.
              // doc pr/35 sec 10.2 (F1 = P1+P8): live start-segment PDG at the
              // four fill_kine_tree sites (prototype parity).  C++ default
              // false; key omitted when off => byte-identical pre-knob config.
              // ---- doc sbnd_xin/docs/pr/36 sec 10 tagger-stage knobs -------
              // F1 (= P1): give the match_isFC recompute the SAME fiducial +
              // margins tagger_check_{stm,tgm,fc} use (sbnd_pr_fv +
              // sbnd_pr_fv_margins), mirroring stm_consistent_fv above.
              // false => keys omitted => the historical FiducialUtils
              // fallback, byte-identical pre-knob config.
              neutrino_consistent_fv=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              // sbnd_xin/docs/74 G1/G2: give cosmic_tagger()'s containment
              // tests (its inside_fv lambda + the flag-1 vertex test) the
              // SAME sbnd_pr_fv + sbnd_pr_fv_margins as TGM/STM/FC, instead
              // of the FiducialUtils zero-margin sensitive union (which has
              // no wall inset and excludes the CPA slab |x| < 0.45 cm).
              // C++ default false; key omitted when off => byte-identical.
              cosmic_consistent_fv=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              // sbnd_xin/docs/75: give the nue/single-photon taggers'
              // containment tests (angular_cut, shower_to_wall,
              // bad_reconstruction_2/_2_sp) the SAME sbnd_pr_fv +
              // sbnd_pr_fv_margins as cosmic_consistent_fv above -- same
              // zero-margin FiducialUtils inconsistency, same fix pattern.
              // C++ default false; key omitted when off => byte-identical.
              nue_sp_consistent_fv=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              // F3 (= P2): single-photon SCE correction gate.  Vacuous on
              // SBND today (clus_geom_helper is ''); kept OFF by owner
              // decision 2026-08-04 so a future SBND SCE helper enables it
              // as its own explicit step.  C++ default false.
              // F4 (= P3+P5): graph-index-ordered tagger accumulation sets
              // (M4 house-rule determinism fix).  C++ default false.
              // F5 (= P6): prototype wcpt-identity stem-endpoint rule at the
              // 18 seg_endpoint_near sites.  C++ default false.
              // F6 (= P8): broken_muon_id counts distinct cluster ids.  C++
              // default false.
              // F7 (= P4): neutrino_type verdict bitmask + its T_tagger
              // branch (threaded to BOTH tagger_check_neutrino and
              // tagger_output).  C++ default false.
              neutrino_type_bitmask=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              // doc pr/94 Phase 1: per-bundle identity + per-activity
              // cosmic-flag T_tagger branches (tagger_output only, plumbing
              // only -- nothing populates them yet).  C++ default false.
              nu_per_bundle=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              nu_per_bundle_min_length=15,  // doc pr/94 Phase 5b; cm; null => C++ default 0. SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              // doc 80: MCS muon momentum.  ONE argument derives both the
              // TaggerCheckNeutrino computation key (mcs_enable, via the knob
              // bag) and the UbooneTaggerOutputVisitor T_kine branch key
              // (mcs_output), so the two gates can never disagree.  C++
              // default false on both; keys omitted when off =>
              // byte-identical pre-MCS config AND schema.
              mcs_enable=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              // doc pr/94 round 3: the selected candidate gets the main-cluster
              // PR treatment for its own pass even when it is a demoted main.
              // C++ default false; key omitted when off.  NOT gated on
              // nu_per_bundle -- the legacy demoted-main fallback needs it too.
              // doc 75: closes the DL-swap flag leak nu_selected_as_main's
              // own guard leaves open (see common/clus.jsonnet comment).
              // C++ default false; key omitted when off.
              // ---- doc sbnd_xin/docs/pr/33 §10 EM-shower-clustering knobs.
              // All C++ default false = keys omitted = byte-identical
              // pre-knob config.
              // F1 (= P1): prototype calculate_num_daughter_tracks callee at
              // the main-vertex proton-skip site / the examine_showers
              // daughter_length site.
              // F2 (= P2): read the PDG off the object the prototype reads
              // (4 sites start-segment; 1 inverted site shower-type; 2 sites
              // exact ==13 muon test).  Parity at the :170 site needs
              // from_start_segment AND exact_muon_test together.
              // F3 (= P3): shared pi0-id allocation stream across the two
              // pi0 finders (prevents pio_id collision in the nue tagger
              // pi0 block and the Bee mc.json grouping).
              // F4 (= P6): is_shower gains the prototype's abs(pdg)==11
              // disjunct at the cluster-center-point site.
              // F5 (= P12): shower_less same-index tie-break by stable
              // shower id (house-rule determinism fix, prototype n/a).
              // doc pr/39: exclude a shower's own start vertex from the
              // end_point farthest-vertex search (prototype map_vtx_segs
              // parity).  Ships OFF pending owner gate review.
              // doc pr/91 round 3: flood-fill frontier = visited, not merely
              // present in the view.  Ships OFF pending owner gate review.
              // doc sbnd_xin/docs/pr/40 -- track (proton/pion/muon)
              // mis-identified as electron.  F1 (persistence), F2/F3 (dQ/dx
              // guards on wholesale track-to-electron conversion).  All
              // default false = legacy = byte-identical.
              // doc sbnd_xin/docs/pr/40 round 2 -- two follow-on defects from the
              // pr/40 round: F1 zero-KE persistence stub, F2 proton-
              // daughter -> pion, F3 reclass_pinfo negative-KE stub.  All
              // default false = legacy = byte-identical.
              // doc sbnd_xin/docs/pr/40 round 4 -- two follow-on defects from
              // round 2/3's F5: F7 clears the shower flags a relabelled pion
              // still carried (it was still being wrapped as a Shower); F8
              // relabels a muon segment at a multi-proton (>=2, charge-
              // confirmed) non-neutrino-vertex hadronic vertex to pion.  Both
              // default false = legacy = byte-identical.
              // doc sbnd_xin/docs/pr/40 round 5 -- muon mis-identified as
              // electron, three independent mechanisms.  F9 narrows F1 so it
              // no longer rescues an undirected electron guess; F10 excludes
              // a long, straight candidate from the main-vertex EM-shower
              // selection; F11 gives segment_is_shower_trajectory the same
              // straightness veto F3 gave segment_is_shower_topology's
              // dQ/dx.  All three default false = legacy = byte-identical.
              // doc sbnd_xin/docs/pr/40 round 6 -- boundary-level fixes the
              // round-5 measurement demanded.  F12 keeps the shower flood-
              // fill from absorbing a confident straight non-electron track;
              // F13 keeps connecting_to_main_vertex from force-setting a
              // proton-daughter pion to electron; F14 widens the Michel
              // stopping-muon rescue past its weak-dir degree-2 limits.
              // All three default false = legacy = byte-identical.
              // doc 77 round 1 (2026-08-24): shower_connect_protected_pion_
              // guard removed -- measured dead, never flipped (pr/40:1459).
              // doc sbnd_xin/docs/pr/74 round 2 -- P1 cascade guard + P2
              // Michel-terminal check.  C++ defaults false/40cm/1.3/40cm.
              // Keys omitted when off/null => byte-identical pre-pr/74.
              // doc sbnd_xin/docs/pr/40 round 9 -- straight-track PID guard
              // family + B2 cross-cluster bridge.  C++ defaults false
              // (scalars 25 deg / 1.8 cm live in C++).  Keys omitted when
              // off/null => byte-identical pre-round-9 config.
              // doc pr/97 D1; C++ default false => legacy indeterminate main_pi read.
              // doc pr/92 -- stray-satellite drop from kine/PF.  false/null =
              // C++ defaults = OFF (20 MeV / 8 cm / 60 deg / 45 deg / 90 cm /
              // 30 cm / 25 deg); keys omitted => byte-identical pre-pr/92.
              // doc pr/84 round 2 (F3): stitch radius in cm; null = C++
              // default 0 = OFF, key omitted => byte-identical.
              // doc pr/84 round 3 (S1): collapse showers that share a start
              // segment.  C++ default false = OFF, key omitted when off =>
              // byte-identical pre-fix config.
              // doc pr/44: a multi-segment long-muon pseudo-shower keeps its
              // muon start segment (prototype parity; the update_particle_type
              // majority vote at the in_main_cluster seeding site is a
              // toolkit-only addition).  C++ default false; key omitted when
              // off => byte-identical pre-fix config.
              // doc pr/40 round 10; false = C++ default = OFF, key omitted =>
              // byte-identical.
              // doc pr/93 round 3 -- C++ defaults false; key-suppressed when off.
              // doc pr/93 round 4 -- C++ defaults false / null = C++ defaults
              // (orphan floor 50cm; sccc 5cm/15deg base + 12cm/7.5deg aligned).
              // Keys suppressed when off => byte-identical.
              // doc pr/99 round 3; C++ defaults; keys suppressed when off.
              // doc pr/101 Enu accounting round; C++ defaults; keys suppressed when off.
              // doc pr/43 round 2 -- C++ defaults false; keys suppressed when off.
              // doc pr/45 -- find_other_segments empty-2D-tree sentinel guard
              // (SBND 18255-56463 isochronous tail).  C++ default false; key
              // suppressed when off => byte-identical.
              // doc pr/46 -- long-muon stub bridge in find_cont_muon_segment
              // (18255-55595 broken muon behind a 2.4 cm vertex stub).  C++
              // default false; key suppressed when off => byte-identical.
              // doc pr/48 -- back-to-back track fixes
              // (18255-51513/56211/57903/59335/57485: nu vertex mid-segment
              // on one unbroken track, dQ/dx rising at BOTH ends, no angular
              // kink).  two_end_break = the two-end residual-range break
              // pass; kink_walk_dqdx_stop / kink_break_protect = the 59335
              // walk-overshoot + EV4-absorption fixes.  C++ defaults false;
              // keys suppressed when off => byte-identical.  teb_* numerics:
              // null = C++ defaults (doc pr/48 sec 9 operating point), inert
              // while two_end_break is off.
              teb_min_len=null,
              teb_min_arm=null,
              teb_min_arm_pts=null,
              teb_stub_max=null,
              teb_accept_range=null,
              teb_rise_r1=null,
              teb_rise_r2=null,
              teb_abs_end_min=null,
              teb_dip_floor=null,
              teb_score_cap_r1=null,
              teb_score_cap_r2=null,
              teb_turn_angle=null,
              teb_turn_baseline=null,
              teb_turn_skirt=null,
              // doc pr/90 round 2: R2 argmax arm-fill guard.  null = C++
              // default 0 = legacy, key suppressed.  doc 77 round 1
              // (2026-08-24): teb_second_max removed -- negative on its own
              // motivating events (pr/90 sec 8.5).
              // doc pr/90 round 4: chain-topology admission (D1), route R3
              // turn/activity (D3), R2 bragg veto (D4).  false/null = C++
              // default = legacy, key suppressed.
              kink_dqdx_hot_ratio=null,
              // doc pr/49 -- cross-cluster projection-ghost deweighting in
              // the trajectory fit's 2D charge association (18255-57441
              // V-plane ghost: an unrelated cluster's charge aliases with
              // the fitted track in one view and detours the fit; live cells
              // outside the fitted cluster's own blob coverage that sit
              // inside a 3D-distant foreign cluster's keep their measurement
              // at reduced weight -- cells covered by nobody, or claimed by
              // a genuinely touching neighbor, keep full weight, so
              // no-ghost events are untouched).  C++ default -1 = off; null
              // omits the key => byte-identical.  >= 0 = on, value =
              // wire/slice tolerance in cells (0 = strict; the 57441
              // contamination is ONE cell away, so >= 1 re-admits it).
              // doc pr/50 -- suspend the pr/49 deweighting during
              // find_proto_vertex (the partition-forming stage; its recursive
              // kink walk is globally sensitive to fit perturbations --
              // 18255-172230 lost its true-kink main vertex to a 2.7 cm
              // neighbor).  All later fitting stages keep the deweighting.
              // C++ default false = pr/49 behavior; false omits the key =>
              // byte-identical.
              // doc pr/50 -- main-vertex kink-consistency snap (172230-class
              // near-vertex robustness; C++ defaults in TaggerCheckNeutrino.h).
              // false/null omit the keys => byte-identical.
              // doc pr/85 -- carry the old vertex's arms through the snap
              // residual below this arc (cm).  C++ default 0 = off; null
              // omits the key => byte-identical.
              // doc pr/104 -- main-vertex junction snap (C++ defaults in
              // TaggerCheckNeutrino.h).  false/null omit the keys => byte-identical.
              // doc pr/51 -- main-vertex graph audit (near-vertex graph-shape
              // repair: dup-corridor merge / charge-less-bridge removal /
              // micro-stub absorb + re-seat / one refit; C++ defaults in
              // TaggerCheckNeutrino.h).  false/null omit the keys =>
              // byte-identical.
              // esva_ignore_empty_2d (docs/73 sec 12, round 3, evt 78242):
              // eliminate_short_vertex_activities case 5 must not read the
              // empty-2D-index sentinel (-1) as "covered" on cathode-crossing
              // clusters.  SBND PRODUCTION ON since 2026-08-17 (docs/73
              // sec 12 owner flip).
              // doc pr/51 round 3 -- op3 satellite-anchor radius (cm).
              // C++ default 0 (main-vertex-only, round 2); null omits the
              // key => byte-identical.
              // doc pr/85 -- op3 interposed-stub absorb at the main-vertex
              // anchor (angle in deg, C++ default 150).  false/null omit
              // the keys => byte-identical.
              // doc pr/86: interposed-splice candidate ceiling, cm (C++
              // default 0 = use mvga_stub).  null omits the key =>
              // byte-identical.
              // doc pr/86 P4: satellite-anchor op3 overlap threshold (C++
              // default 0 = use mvga_dup_frac).  null omits the key =>
              // byte-identical.
              // doc pr/86 P1b: interposed splice at degree-1 main anchors
              // (C++ default false).  false omits the key => byte-identical.
              // doc pr/86 round 2: op3 post-carry straighten reach (cm) and
              // op3.5 junction-collapse radius (cm).  C++ defaults 0 (off).
              // Keys omitted when null => byte-identical.
              // doc pr/83 r3: op1 scope/threshold decouple (cm / fraction;
              // radius -1 = unscoped), post-op3 dup pass, carry cap,
              // abandoned-cluster dup audit.  C++ defaults 0/0/false/0/false
              // (all legacy).  Keys omitted when null/false =>
              // byte-identical.
              // doc 77 round 1 (2026-08-24): mvga_carry_max removed -- not
              // needed, class A cleared 8/8 with it OFF (pr/83 r3 sec 8.5).
              // doc pr/83 r4 -- projective dup collapse; null omits => byte-identical.
              // doc 77 round 1 (2026-08-24): dl_vtx_swap_guard removed --
              // live A/B -36/1014 (pr/89 round 5).
              // doc pr/106 sec 10: exclusion-free charge cloud for the DL vertex net. C++ default false.
              // doc pr/112 sec 11: dual chain. C++ defaults false/"snap"/false/2.0/true/0; null/false => key omitted.
              // doc pr/107: dQ/dx fit keeps every trajectory point (prototype parity). C++ default false.
              // doc 77 round 1 (2026-08-24): dl_vtx_topo_weight/_center
              // (pr/89 Arm C2 rule-1 topology term) removed -- live A/B
              // -8/1014.
              // doc pr/51 round 3 -- apply the traditional-path swap
              // decision instead of discarding it.  C++ default false;
              // false omits the key => byte-identical.
              // doc pr/51 round 4 -- diagnostic-only rough-path probe.
              // C++ default false; false omits the key => byte-identical.
              // doc pr/51 round 5 -- steiner gap penalty (H1 short-cut fix):
              // do_rough_path routes on the support-penalized
              // "steiner_graph_gap" flavor when scale > 0.  C++ defaults:
              // scale 0 (off), dead_alpha 0.25, min_edge 0.5 cm,
              // sample_step 0.3 cm, point_radius 0.2 cm.  null omits the
              // keys => byte-identical.
              // doc pr/73: per-edge DEBUG sentinel for the steiner_graph_gap
              // scan (endpoints, midpoint, w, bad, both vertex charges,
              // deficit).  Log-only diagnostic.  C++ default false; false
              // omits the key => byte-identical compiled config.
              // doc pr/51 round 6 -- weak-charge deficit term on the same
              // gap flavor.  C++ defaults: weak_scale 0 (off), weak_qref
              // 2000 (charge units).  null omits the keys => byte-identical.
              // doc pr/73 round 2 F3a -- do_rough_path route excursion cap,
              // cm.  C++ default -1 = off; null omits the key.
              // doc pr/83 -- oriented break_segment splits (find_vertices, not
              // boost source/target).  C++ default false; key omitted when
              // off => byte-identical pre-fix config.
              // doc pr/51 round 7 -- robust vertex fit (dynamic per-leg
              // direction windows for MyFCN).  C++ defaults: robust false,
              // main_only true, min_len 10, rin_margin 2, rout_frac 0.5,
              // rout_min 9, rout_max 18, angle 20, min_pts 5, min_aniso 3,
              // prior_range 1 (lengths cm, angle deg).  false/null omit the
              // keys => byte-identical.
              // doc pr/54 -- keep well-supported isolated residual segments
              // in find_other_segments (18255-142421 separated EM shower with
              // no fitted trajectory).  C++ defaults: keep false, floors
              // 25 points / 3 cm.  false/null omit the keys => byte-identical.
              // doc pr/102 P1 -- OR-disjuncts on the pr/54 keep: min_nnf
              // (terminal not-faked floor) and len_admit (cm).  C++ defaults
              // 0 = off.  null omits the keys => byte-identical.
              // doc 77 round 1 (2026-08-24): other_seg_uncover_3d (pr/102
              // P2, 3-D uncovered-charge radius) removed -- 23 ADVERSE
              // movers, stays OFF.
              // doc pr/67 round 3 (S2) -- isochronous-snap size gate, cm.
              // C++ default 10.0 = legacy.  null omits the key.
              // doc pr/65 round 3 -- offer graph-unreachable main-cluster
              // segments (kept-isolated pr/54 residuals) to the shower
              // absorbers (reachability-relaxed guards).  C++ default false;
              // false omits the key => byte-identical.
              // doc pr/59 round 2 -- per-cluster orphaned-associate_points
              // rescue.  C++ default false; false omits the key =>
              // byte-identical.
              // doc pr/64 round 7 -- reassign same-cluster association
              // orphans that Stage C of clustering_points_segments would
              // otherwise drop (18259-18625: 12-18 pt blob at PF segment
              // 126042's own fit endpoint, in img charge but absent from
              // shower_track/associate_points).  C++ default false; false
              // omits the key => byte-identical.
              // doc pr/64 round 8 -- clear a merge survivor's
              // associate_points when examine_structure_final_1/_1p/_3
              // deletes a segment that had non-empty associate_points, so
              // pr/59's reassociate_cluster_orphans any_orphan trigger
              // correctly re-fires.  C++ default false; false omits the key
              // => byte-identical.
              // doc pr/72 round 2 -- guard examine_structure_3 against
              // merging a genuine near-vertex track stub into an unrelated
              // shower/track trunk (18255-196649).  C++ default false;
              // false/null omits the key => byte-identical.  Numeric
              // defaults null = component keeps its own C++ default
              // (fitted from a 117-event census).
              // doc pr/45 -- paint muon-typed (+-13) pseudo-showers as track in
              // the Bee shower_track layer + PrDisplayDump (18255-56463: 411 cm
              // muon painted red).  C++ default false; key suppressed when off
              // => byte-identical.
              pseudo_shower_track_paint=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
              // muon_dqdx_curve [c0, c1, pivot_cm, power]: the muon
              // median-dQ/dx-vs-length envelope used by nine tagger cuts, as a
              // multiple of mip_dqdx_median.  DEFAULT = the SBND fit
              // (2026-07-30, docs/pr/10 sec 4): the SBND stopping-muon table
              // median (0.5 kV/cm, /48000) times the uBooNE empirical/table
              // margin g(L), refit with the prototype's functional form.
              // NOT bit-identical: nine tagger cuts move (looser at short L
              // -- the higher field keeps more of the Bragg rise in dQ/dx).
              // Scales as 1/mip_dqdx_median: re-derive when the 48000
              // placeholder becomes a measurement.  null restores the uBooNE
              // refit [0.8866, 0.9533, 18, 0.4234] (byte-identical pre-knob).
              // use_power_recomb: hand the taggers (STM + neutrino PR) the
              // free-power Modified-Box recombination fitted to SBND stopping
              // tracks (docs/55 sec 7g canonical, PowerBoxRecombination
              // defaults) instead of the plain sbnd_box_recomb above.
              // DEFAULT ON for SBND (owner 2026-07-30, docs/pr/10 sec 7):
              // every model-driven dQ/dx -> dE/dx conversion now uses the
              // measured SBND recombination.  false restores sbnd_box_recomb,
              // which is byte-identical to the pre-pr/10 config AND (since
              // doc 88 re-typed it to PracticalBoxRecombination) computes the
              // same numbers it did then -- upstream e6fb7ef3 changed what
              // Gen::BoxRecombination does with practical-unit parameters.
              use_power_recomb=true,
              // sp_dedx_use_recomb_model: route the single-photon stem dE/dx
              // through the configured recombination model instead of the
              // inline uBooNE-field (0.273 kV/cm) inverse Box.  DEFAULT ON
              // for SBND (owner 2026-07-30) with sp_mean_dedx_cut=2.23, the
              // physical-scale transfer of the legacy 2.3 (docs/pr/10 sec 5).
              // false/null restore the inline formula and the 2.3 literal.
              // dl_vtx_cut: max distance (mm; C++ default 25.0 = 2.5 cm) from
              // the DL SCN prediction to accept a candidate vertex.  Threaded
              // for configurability (docs/pr/2 sec 7.4); null keeps the C++
              // default, which is coupled to the uBooNE-trained net (gap G3).
              // fast_xgb_forest: book the two XGB BDT combiners with
              // TmvaGradForest instead of TMVA::Reader -- same scores, ~4 s
              // and ~0.9 GB less per PR job (sbnd_xin/docs/76 round 2).
              // C++ default false.  Key omitted when off => byte-identical
              // pre-knob config.
              fast_xgb_forest=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
       // doc 77 round 2: the pattern-recognition knob bag, built once by the
       // job (wct-pr-perevt.jsonnet) from its TLAs and handed to
       // TaggerCheckNeutrino as-is.  An absent key is that knob's C++ default,
       // exactly as the per-knob `+ (if x then {x: ...})` clauses it replaces.
       // doc sbnd_xin/120 sec 4: the bag's DEFAULT is now the SBND production
       // operating point, so a caller that names no knobs -- the LArSoft 1-step
       // chain, sbnd/wcls-img-clus-matching-xin.jsonnet -- gets production by
       // construction instead of from a hand-regenerated mirror that could omit a
       // knob (sec 2: it omitted 25).  A caller that passes its own bag REPLACES
       // this one wholesale (jsonnet argument semantics, not a merge), which is
       // what keeps wct-pr-perevt.jsonnet's compiled config byte-identical: it
       // builds the bag from its own TLAs and hands it over complete.
       // Gate: doc 120 sec 5 -- prod_prjob.json unchanged against
       // ref/prod-2026-09-21c AND two_chain_gate.py PASS.
       tcn_knobs={
           assoc_clear_on_merge: true,
           assoc_full_recluster: true,
           assoc_reassign_orphans: true,
           break_seg_orient: true,
           broken_muon_cluster_id_count: true,
           cathode_kink_xcut: 5,
           cathode_wide_kink_angle: 25,
           conn3_stitch_max: 1,
           cont_muon_dir3_30cm: true,
           cosmic_companion_min_length: 15,
           cosmic_y_small_piece: 133,
           cosmic_y_top_loose: 163,
           cosmic_y_top_main: 183,
           cosmic_y_top_strict: 185,
           daughter_count_proto_examine_showers: true,
           daughter_count_proto_main_vertex: true,
           daughter_shower_angle_reclass_straight_guard: true,
           dir_track_median_local: true,
           dl_vtx_dual_chain: true,
           dual_chain_mode: "snap",
           dual_chain_transfer: true,
           dual_chain_transfer_max: 2,
           es3_stub_guard: true,
           esva_ignore_empty_2d: true,
           examine_direction_dirsign_shower_in_guard: true,
           excl_t0_frame: true,
           fit_blob_coverage: 0,
           fit_exclusion: true,
           iso_endpoint: true,
           iso_snap_min_dir_mag: 4,
           kine_charge_dedup: true,
           kine_charge_rebuild: true,
           kine_charge_track_ctx: true,
           kine_count_conn4_near: true,
           kine_count_guard_freed: true,
           kine_count_near_cross_cluster: true,
           kine_count_orphan_tracks: true,
           kine_dqdx_skip_zero_dx: true,
           kine_drop_stray_satellites: true,
           kine_guard_freed_impact: 20,
           kine_guard_freed_miss_deg: 30,
           kine_hadronic_dqdx: true,
           kine_long_muon_mode: 2,
           kine_mainvtx_used_guard: true,
           kine_mass_rules: true,
           kine_near_pointing_impact: 200,
           kine_near_pointing_miss_deg: 30,
           kine_proton_recom_factor: 0.51,
           kine_recom_factor: 0.87,
           kine_shower_fudge_factor: 0.86,
           kine_shower_pdg_live: true,
           kine_shower_recom_factor: 0.58,
           kink_break_protect: true,
           kink_walk_dqdx_stop: true,
           long_muon_angle_relax_long: true,
           long_muon_cathode_bridge: true,
           long_muon_cathode_bridge_lever: 15,
           long_muon_cathode_bridge_short_gap: 8,
           long_muon_cathode_bridge_tail_min_len: 20,
           long_muon_cathode_bridge_track_partner: true,
           long_muon_cathode_bridge_track_types: true,
           long_muon_members_geometry: true,
           long_muon_range_empty_chain_fallback: true,
           long_muon_stub_bridge: true,
           long_muon_stub_bridge_len: 7.5,
           main_vertex_candidate_flag: true,
           main_vertex_graph_audit: true,
           // sbnd_xin/docs/128 sec 10.5: SBND PRODUCTION ON 2026-09-29 (owner
           // chose option A, apply the traditional path's swap, over the
           // clean discard).
           main_vertex_swap_apply: true,
           main_vertex_require_descriptor: true,
           mcs_bridged_members: true,
           mcs_cathode_x: 0,
           mcs_cathode_xcut: 5,
           mcs_muon_source: "long_muon_else_pf",
           mcs_point_source: "muon_segments",
           mcs_range_comparator_chain: true,
           michel_stem_michel_check: true,
           michel_stem_muon_rescue: true,
           muon_dqdx_curve: [0.8826, 1.0587, 18, 0.4745],
           muon_multi_proton_pion: true,
           mvfit_robust: true,
           mvga_ac_chord_max: 30,
           mvga_ac_no_cascade: true,
           mvga_approach_collapse: 15,
           mvga_dup_frac: 0.8,
           mvga_dup_starved_asym: 0.55,
           mvga_dup_starved_mip: 0.8,
           mvga_dup_starved_span: 0.5,
           mvga_interposed: true,
           mvga_interposed_angle: 130,
           mvga_interposed_deg1: true,
           mvga_interposed_fallback: true,
           mvga_interposed_fallback_min_angle: 45,
           mvga_interposed_len: 10,
           mvga_op1_dup_frac: 0.7,
           mvga_op1_post: true,
           mvga_op1_radius: -1,
           mvga_passthru: 4,
           mvga_proj_angle: 25,
           mvga_proj_dqdx_ratio: 0.55,
           mvga_proj_dup_frac: 0.7,
           mvga_reseat_angle: 0,
           mvga_sat_dup_frac: 0.7,
           mvga_satellite: 3,
           mvga_splice_straighten: 5,
           mvga_straighten_radius: 1,
           mvga_stub: 2.5,
           mvga_stub_pts: 3,
           // doc sbnd_xin/109 rev 4, owner-directed 2026-09-18 (b93673ef).  PHYSICS:
           // merges the two neutrino bundles one physical flash makes when their
           // charge touches.  C++ default false (TaggerCheckNeutrino.h:813).  The
           // mirror never carried it, so the LArSoft chain ran it OFF while the
           // local chain ran it ON -- doc 120 sec 2.
           nu_bundle_flash_group: true,
           nu_fallback_demoted_mains: true,
           nu_selected_as_main: true,
           nu_selected_as_main_snapshot_all: true,
           nu_skip_cosmic: true,
           nu_skip_cosmic_bundle: true,
           oov_prototype_parity: true,
           other_seg_empty_2d_guard: true,
           other_seg_keep_isolated: true,
           other_seg_keep_isolated_len_admit: 30,
           pi0_admit_muon_showers: true,
           pi0_admit_type3: true,
           pi0_attached_partner_min_mev: 29,
           pi0_bp_vertex_miss_cm: 8,
           pi0_id_shared_allocator: true,
           pi0_nc_floor_mev: 5,
           pi0_nc_frag_merge: true,
           pi0_nc_pf_assoc_deg: 20,
           pi0_nc_sig_angle_deg: 15,
           pi0_prefer_main_vertex: true,
           pi0_readmit_retyped: true,
           pid_flag_reconcile: true,
           reclass_never_computed_ke_floor: true,
           reclass_preserve_4mom: true,
           sccc_bridge_body: true,
           sccc_kink_max: 18,
           sccc_max_gap: 10,
           sgp_max_sep: 3,
           sgp_weak_qref: 6000,
           sgp_weak_scale: 5,
           shower_absorb_track_guard: true,
           shower_absorb_unreachable_main: true,
           shower_accept_pid_guard: true,
           shower_bragg_protect_start_segment: true,
           shower_cone_absorb_guard: true,
           shower_conn3_unreachable: true,
           shower_connect_from_vertices_straight_guard: true,
           shower_connect_main_vertex_straight_guard: true,
           shower_connect_start_seg_straight_guard: true,
           shower_dedup_start_seg: true,
           shower_detach_track_stem: true,
           shower_em_collinear_deg: 10,
           shower_em_collinear_dis_cm: 120,
           shower_endpoint_exclude_start_vertex: true,
           shower_endpoint_skip_orphan_vtx: true,
           shower_ex1_dedup_rehome: true,
           shower_flag_pdg_electron: true,
           shower_ghost_member_drop: true,
           shower_hadronic_growth_max: 0.7,
           shower_hadronic_stem_ratio: 2.8,
           shower_hadronic_tag: true,
           shower_in_cascade_guard: true,
           shower_less_id_tiebreak: true,
           shower_long_muon_keep_type: true,
           shower_merge_relax: true,
           shower_merge_relax_continuity: true,
           shower_nv_bridge_track: true,
           shower_pass3_backfill_guard_len: 15,
           shower_pass3_cone_guard_len: 15,
           shower_pass4_best_owner: true,
           shower_pass4_prefilter_v1_escape: true,
           shower_pass4_prefilter_v1_max_v2: 90,
           shower_pass4_prox_guard_len: 50,
           shower_pass4_prune_detached: true,
           shower_pass4_prune_gap2: 25,
           shower_pass4_track_guard_len: 50,
           shower_pdg_exact_muon_test: true,
           shower_pdg_from_shower_type: true,
           shower_pdg_from_start_segment: true,
           shower_proton_daughter_pion: true,
           shower_proton_daughter_pion_dissolve: true,
           shower_reclass_case_b_dqdx_guard: true,
           shower_reclass_dqdx_guard: true,
           shower_samevtx_track_absorb: true,
           shower_satellite_absorb: true,
           shower_split: true,
           shower_split_em_start: true,
           shower_stem_backfill: true,
           shower_topo_demote_len: 50,
           shower_topo_dqdx_guard: true,
           shower_topo_reexam_straight_guard: true,
           shower_topo_reset: true,
           shower_traj_michel_stem: true,
           shower_traj_recheck_parity: true,
           shower_traj_straight_guard: true,
           shower_vote_track_pid_counts: true,
           shower_walk_visited_parity: true,
           single_muon_long_muon_claim: true,
           single_muon_proton_chain_veto: true,
           skip_cosmic_companions: true,
           sp_dedx_use_recomb_model: true,
           sp_mean_dedx_cut: 2.23,
           sp_photon_flag: true,
           steiner_gap_penalty: 2,
           stem_backfill_back_dvtx: 45,
           stem_backfill_back_guard: true,
           stem_endpoint_wcpt_parity: true,
           straight_cont_cross_cluster: true,
           swap_orphan_dup_audit: true,
           tagger_ordered_segment_sets: true,
           teb_bragg_veto_turn: 30,
           teb_turn_min_arm_frac: 0.4,
           track_comp_empty_abstain: true,
           track_pid_persist_4mom: true,
           track_pid_persist_dqdx: true,
           track_pid_persist_dqdx_electron_guard: true,
           two_end_break: true,
           v3_extension_guard: true,
           vertex_dir_use_fit_point: true,
           vertex_junction_snap: true,
           vertex_kink_snap: true,
           vertex_z_prior_scale: 100,
           vjs_override_kink_snap: true,
       },
       // ---- sbnd_xin/docs/109: self-describing tracking-pr.root -------- //
       // root_nu_record: record what the neutrino selection did.  ONE switch
       // for the computing key (TaggerCheckNeutrino nu_provenance, which
       // fills the fields and publishes the census) and both writers' booking
       // keys (tagger_output and tracking_visitor nu_provenance), so the
       // computation and the schema can never disagree.  Adds T_bundle,
       // T_flash, Trun census branches and the T_tagger/T_kine provenance
       // branches; appends the companions to act_* (act_role 2/3).
       // flash_pair_dt_us: null => C++ default 0.05 us.
       // root_cluster_flags: T_cluster tgm/stm/fc/lm read the flags SBND's
       // taggers set, beam_flash is derived, matched_flash_gid/flash_tpc added.
       // root_provenance: Trun wct_version + the BDT weight files, DL weights
       // and TrackFitting file this job configured, merged with
       // provenance_extra (the runner's operating-point hash, git revisions).
       // All C++ default false/empty; keys omitted when off => byte-identical
       // pre-knob config AND tracking-pr.root.
       root_nu_record=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
       flash_pair_dt_us=null,
       root_cluster_flags=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
       root_provenance=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
       // sbnd_xin/docs/109 rev 3: root_point_ids -- make T_rec_charge joinable
       // to the candidate that owns its points.  cluster_id is taken from the
       // candidate's own TaggerInfo (what T_tagger/T_kine carry) instead of a
       // Flags::main_cluster scan that returns -1 on a demoted-main candidate
       // and the pre-swap cluster on a vertex-moved row; adds nu_index and
       // point_cluster_id; and books T_rec_charge / T_proj_data even when they
       // are empty so the file's tree set stops varying with the event.
       // C++ default false; key omitted when off => byte-identical pre-knob
       // config AND tracking-pr.root.
       root_point_ids=true,  // SBND PRODUCTION -- doc sbnd_xin/120 sec 4
       // sbnd_xin/docs/128-129: root_particle_links -- which segments and
       // clusters make kine_reco_Enu.  T_kine gains per-row identity
       // (kine_particle_id/_is_shower/_cluster_id/_nseg/_pool,
       // kine_main_vertex_id), a new T_segment tree has one row per PR-graph
       // segment per candidate (segment_id, in_enu, kine_index, shower_id,
       // ...), and T_tagger gains act_n_seg/act_n_seg_in_enu/act_in_enu.
       // Observation only: fill_kine_tree records the links in memory either
       // way; this only books them.  C++ default false; key omitted when off
       // => byte-identical pre-knob config AND tracking-pr.root.
       root_particle_links=true,  // SBND PRODUCTION -- doc sbnd_xin/128 sec 10.1
       // pr_ml doc 28: ImproveCluster_2 retile_mode of the Steiner-stage retiler (improve2), as the PDHD / PDVD
       // pr() (doc pdvd/113; C++ default "full"; "none" re-samples the cluster's own blobs in place).  null =>
       // key omitted => byte-identical compiled config.  R&D knob: SBND production keeps the full retile.
       retile_mode=null,
       // pr_ml doc 28 ("combination 3": traditional imaging + clustering, then the deghosting cascade's cells
       // replace the blobs of every live cluster before steiner): the MABC reads a third grouping 'deghost'
       // (the caller joins the cascade image to the pctree, deghost_tree() below) and 'image_deghost' becomes
       // a pipeline name (ClusteringImageDeghost; place it after unmerge_assoc, before steiner).  false =>
       // keys omitted => byte-identical compiled config.  R&D knob, not for production.
       image_deghost=false, image_deghost_select='all',
       image_deghost_fill_cluster_t0=false, image_deghost_strip_t0cor_leftover=false, image_deghost_harmonize_3d_keys=false,
       // pr_ml doc 32: ClusteringImageDeghost dump_dir (the hand-over diagnostic); null => key omitted.
       image_deghost_dump_dir=null,
       // pr_ml doc 32 sec B.4: ClusteringImageDeghost t0_split (cells a t0 conflict leaves behind are taken with their
       // owner's t0).  C++ default TRUE (flipped); null => key omitted, false restores the one-t0 rule.
       image_deghost_t0_split=null,
       // pr_ml doc 109: settings of the step "mlpr" (the external graph network), see step() in pgrapher/common/mlpr.jsonnet.  Used only when
       // pipeline_names holds "mlpr"; "no_flash_t0" is the step for clusters without a flash.  Neither named => byte-identical config.
       mlpr=null,
       // pr_ml doc 117: settings of the step "eg_build" (graph file from the network's pieces) and of the fit of that graph, see
       // pgrapher/common/eg_build.jsonnet.  Used only when pipeline_names holds "eg_build" => byte-identical config otherwise.
       eg_build=null,
       // pr_ml doc 121: settings of the step "vertex_tracks" (input points of the vertex network, after tagger_check_neutrino), see
       // pgrapher/common/vertex_tracks.jsonnet.  Used only when pipeline_names holds "vertex_tracks" => byte-identical config otherwise.
       vertex_tracks=null,
       // pr_ml doc 123: settings of the step "interactions" (a group per interaction for every image point, after eg_build), see
       // pgrapher/common/interactions.jsonnet.  Used only when pipeline_names holds "interactions" => byte-identical config otherwise.
       interactions=null,
       // pr_ml doc 123: settings of the step "particle_tree" (what every piece hangs from, after the track fit), see
       // pgrapher/common/particle_tree.jsonnet.  Used only when pipeline_names holds "particle_tree" => byte-identical config otherwise.
       particle_tree=null,
       // pr_ml doc 28 step 2 (owner 2026-10-27, gap-fill arm): the Steiner-stage retile in the doc pdvd/131 GAPFILL
       // mode (ImproveCluster_2 "retile_deghost", C++ absent = off), as protodunevd/pr.jsonnet: the cluster's blobs
       // are the fixed base, gaps along its path are bridged by one-wire corridors at cell resolution, and the
       // cascade model (retile_deghost_ml_levels = rows [name, width, superwire, threshold] of the imaging job's
       // ml_levels, models e2c_<name><suffix>.ts in retile_deghost_model_dir) decides the corridor cells on the
       // residual charge.  Scope 'all' (every retiled cluster; SBND has no beam bundle).  charge_scale and
       // repair_q_floor default to the SBND imaging cascade's (0.25, 6300).  false => key omitted, no model
       // service, no WireCellPytorch => byte-identical compiled config.  R&D knob, not for production.
       retile_deghost=false, retile_deghost_ml_levels=null, retile_deghost_model_dir='fm/sbnd/deghost_w9ft',
       retile_deghost_model_suffix='', retile_deghost_device='cpu', retile_deghost_charge_scale=0.25,
       retile_deghost_repair_q_floor=6300, retile_deghost_nthreads=4, retile_deghost_dump_dir=null,
       retile_deghost_residual=true, retile_deghost_corridor_wires=1, retile_deghost_bridge_planes=1,
       retile_deghost_cut_max_depth=10, retile_deghost_gap_min_slices=2, retile_deghost_gap_max_cm=20, retile_deghost_reach_cm=20,
       // writeback: C++ true (CreateSteinerGraph replaces the cluster's blobs by the gapfill cells); false = the gapfill
       // cloud feeds the Steiner graph only, as the full / none retiles do.  null => key omitted.
       retile_deghost_writeback=null,
       // pr_ml doc 32 sec C.3: skip_base_subcells, C++ true since doc 32 sec C.4 (a kept cell inside a base cell is skipped); false adds it (doc 131).  null => key omitted.
       retile_deghost_skip_base_subcells=null,
       provenance_extra={}):: {
        // Only gate when the caller actually supplied a window; beam_window=[0,0]
        // (the arg default, i.e. "no beam window") must not silently drop every
        // cluster's tagger evaluation.
        local beam_gate = beam_window_only && beam_window[1] > beam_window[0],
        local dv = detector_volumes(anodes, '', pos_offset_on, trigger_offset_us),
        local pcts = pctransforms(dv),
        // DetectorVolumes implements IFiducial -- used by MakeFiducialUtils / the
        // taggers' inside_fiducial_volume().  NOT the FV_* metadata below:
        // DetectorVolumes::contained() is contained_by(p).valid(), i.e. the union of
        // the per-face IAnodeFace::sensitive() boxes, which AnodePlane builds as
        // x in [anode_x, cathode_x] and so run to the W plane with no margin
        // (SBND |x| <= 201.45, |y| <= 199.965, z in [0, 501.0]; |x| < 0.45 is a hole).
        // Any tagger given no explicit fiducial therefore tests a volume ~3 cm more
        // permissive at every wall than sbnd_pr_fv + sbnd_pr_fv_margins below --
        // TaggerCheckSTM and TaggerCheckNeutrino's match_isFC still do; see
        // sbnd_xin/docs/49_stm-containment-fv-inconsistency.md.
        local cm_old = clus.clustering_methods(
            prefix='pr', detector_volumes=dv, pc_transforms=pcts, fiducial=dv, coords=common_coords),
        local cm = clus.clustering_methods(
            prefix='pr', detector_volumes=dv, pc_transforms=pcts, fiducial=dv, coords=common_corr_coords(pos_offset_on)),
        // Box-model recombination at the SBND drift field (uBooNE used 0.273 kV/cm).
        // doc 88: PracticalBoxRecombination, NOT BoxRecombination -- the
        // numbers below are in practical units (kV/cm, (kV/cm)(g/cm^2)/MeV,
        // g/cm^3).  Upstream e6fb7ef3 made Gen::BoxRecombination consistently
        // WCT-unit, so handing it these numbers is wrong by a factor
        // units::cm/units::MeV = 10 in the quenching term.  The Practical
        // class carries the pre-e6fb7ef3 arithmetic verbatim, so this path is
        // bit-identical to what it computed before that merge.
        local sbnd_box_recomb = {
            type: 'PracticalBoxRecombination',
            name: 'sbnd_box_recomb',
            data: { A: 1.0, B: 0.255, Efield: 0.5, rho: 1.38, Wi: 23.6e-6 },
        },
        // Free-power Modified Box fitted to SBND stopping-track dQ/dx vs residual
        // range (docs/55 sec 7g; canonical parameters in stm_ref_dqdx.json:
        // R = ln(A+u)/u, u = k*(dEdx/2.1)^p, times normalization C).  The data
        // block restates the C++ defaults so the operating point is visible here;
        // selected via use_power_recomb (docs/pr/10).
        local sbnd_power_recomb = {
            type: 'PowerBoxRecombination',
            name: 'sbnd_power_recomb',
            data: { A: 0.93, k: 0.282371, p: 1.362179, C: 0.855175, pivot: 2.1, Wi: 23.6e-6, dedx_max: 77.0 },
        },
        // The recombination model the taggers actually receive.  With
        // use_power_recomb=false this compiles to exactly the pre-knob config.
        local sbnd_recomb = if use_power_recomb then sbnd_power_recomb else sbnd_box_recomb,
        // TGM fiducial: ONE box spanning BOTH TPCs (the overall FV bounds of
        // dvm above), so a cathode-crossing track is not an "exiter" at x=0.
        // The default fiducial=dv cannot serve here: DetectorVolumes::contained()
        // is the union of per-face sensitive volumes, which excludes the CPA slab
        // (|x| < 0.45 cm).  Margins go in via the tagger's fv_tolerance instead
        // of the box, mirroring the metadata *_margin values.
        local sbnd_pr_fv = {
            type: 'BoxFiducial',
            name: 'sbnd_pr_fv',
            data: {
                bounds: {
                    tail: { x: -201.05 * wc.cm, y: -199.312 * wc.cm, z: 0.85 * wc.cm },
                    head: { x: 201.05 * wc.cm, y: 199.312 * wc.cm, z: 500.15 * wc.cm },
                },
            },
        },
        // Margin vector convention (inside_fv / Clustering_Util fc_check): index 4
        // is applied as contained(z - tv[4]), so with a NEGATIVE entry it insets
        // the DOWNSTREAM (z ~ 500 cm) face; index 5 insets the upstream face.
        // tgm_fv_zmax_margin (cm; default 3 = byte-identical legacy value)
        // parametrizes only the downstream inset -- shared by tagger_check_tgm AND
        // tagger_check_fc below, so "contained" keeps one meaning across both
        // verdicts (docs/27_fc-tgm-consistent-fv.md).
        // tgm_fv_x_margin / tgm_fv_y_margin (cm; defaults 2 / 2.5 = byte-identical
        // legacy values) parametrize the drift-x and vertical-y insets, both faces
        // symmetric.  Shared by tagger_check_tgm AND tagger_check_fc, same as the
        // downstream-z knob, so "contained" keeps one meaning across both verdicts.
        local sbnd_pr_fv_margins = [-tgm_fv_x_margin * wc.cm, -tgm_fv_x_margin * wc.cm, -tgm_fv_y_margin * wc.cm, -tgm_fv_y_margin * wc.cm, -tgm_fv_zmax_margin * wc.cm, -3 * wc.cm],
        // tgm_fv_zmax_margin_interior (cm; default 0 = OFF, key omitted =>
        // byte-identical): when > 0, check_tgm's CASE-A interior-support tests
        // (chord midpoints + waypoint re-check) use THIS downstream-z inset
        // instead of tgm_fv_zmax_margin, i.e. the doc-32 widening becomes
        // endpoint-only.  Rationale (doc 32 caveat, doc 35): a corner clipper
        // running ALONG the downstream wall inside the widened 3->5 cm band
        // (evt287517 cluster 16, evt289805 cluster 9) keeps its midpoint support
        // at the legacy 3 cm interior.  TGM only -- tagger_check_fc containment
        // and the ENDPOINT exit tests keep sbnd_pr_fv_margins unchanged.
        // x/y track the endpoint vector above: the doc-35 endpoint-only widening
        // applies to the downstream-z inset only.
        local sbnd_pr_fv_margins_interior = [-tgm_fv_x_margin * wc.cm, -tgm_fv_x_margin * wc.cm, -tgm_fv_y_margin * wc.cm, -tgm_fv_y_margin * wc.cm, -tgm_fv_zmax_margin_interior * wc.cm, -3 * wc.cm],
        // Retiler for the steiner stage: same 'stepped' samplers that built the 3d
        // PC (PointTreeBuilding), one per (APA, face 0) -- unless
        // retile_sampler_strategy selects 'charge_stepped' (doc sbnd_xin/pr/149),
        // which moves ONLY these retile samplers.
        local improve2 = cm.improve_cluster_2(
            anodes=anodes,
            samplers=[clus.sampler(bs_live_face(a.name, 0,
                                                strategy_name=if retile_sampler_strategy == null then 'charge_stepped' else retile_sampler_strategy,   // doc sbnd_xin/pr/149; FLIPPED by doc sbnd_xin/118 (owner 2026-09-20)
                                                wire_product=retile_sampler_wire_product,
                                                charge_threshold=retile_sampler_charge_threshold),
                                   apa=a.data.ident, face=0) for a in anodes])
            // pr_ml doc 28: key omitted when null => byte-identical (as pdhd / protodunevd pr.jsonnet).
            + { data+: { [if retile_mode != null then 'retile_mode']: retile_mode,
                         [if retile_deghost then 'retile_deghost']: retile_deghost_data },
                uses+: retile_deghost_services },
        // pr_ml doc 28 step 2: the gapfill retile's model services and step config (protodunevd/pr.jsonnet's,
        // scope 'all', no beam window).  Empty / omitted when retile_deghost is false.
        local retile_deghost_services = if retile_deghost then [{
            type: "TorchTensorSetService",
            name: "rd-e2c-%s" % lv[0],
            data: { model: "%s/e2c_%s%s.ts" % [retile_deghost_model_dir, lv[0], retile_deghost_model_suffix],
                    device: retile_deghost_device },
        } for lv in retile_deghost_ml_levels] else [],
        local retile_deghost_data = if retile_deghost then {
            levels: [{ width: lv[1], superwire: lv[2], forward: "TorchTensorSetService:rd-e2c-%s" % lv[0], threshold: lv[3] }
                     for lv in retile_deghost_ml_levels],
            scope: 'all',
            cut_max_depth: retile_deghost_cut_max_depth,   // pr_ml doc 53: was the literal 10 (= the default)
            cut_min_length: 2,
            repair: true,
            repair_q_floor: retile_deghost_repair_q_floor,
            policy: "uboone",
            charge_scale: retile_deghost_charge_scale,
            nthreads: retile_deghost_nthreads,
            [if retile_deghost_dump_dir != null then 'dump_dir']: retile_deghost_dump_dir,
            residual: retile_deghost_residual,
            corridor_wires: retile_deghost_corridor_wires,
            bridge_planes: retile_deghost_bridge_planes,
            gap_min_slices: retile_deghost_gap_min_slices,
            gap_max: retile_deghost_gap_max_cm * wc.cm,
            reach: retile_deghost_reach_cm * wc.cm,
            // pr_ml doc 28 step 2: null => key omitted (C++ true: CreateSteinerGraph writes the cells back)
            [if retile_deghost_writeback != null then 'writeback']: retile_deghost_writeback,
            [if retile_deghost_skip_base_subcells != null then 'skip_base_subcells']: retile_deghost_skip_base_subcells,   // pr_ml doc 32
        } else null,
        // Visitors available to the PR pipeline, by name.  switch_scope re-applies
        // the per-cluster T0 correction on the loaded tree (the corrected scope is
        // runtime state and does not persist through the tarball); it recomputes
        // deterministically from cluster_t0.  fiducialutils MUST precede any
        // tagger (they silently no-op without it).
        local cm_by_name = {
            // pr_ml doc 23 sec 11 (R labels on light-less simulation, as dune10kt-1x2x6/pr.jsonnet):
            // the whole event becomes one main + associated bundle, gid 0, cluster_t0 0.  MUST be
            // first when named (switch_scope reads cluster_t0).  Not for data.  Absent from
            // pipeline_names => absent from the compiled config.
            bundle_no_light: {
                type: 'ClusteringBundleNoLight',
                name: 'pr',
                data: { grouping: 'live', bundle_gid: 0, cluster_t0: 0.0,
                        [if bundle_truth_iids != [] then 'truth_iids']: bundle_truth_iids },
            },
            // doc sbnd_xin/pr/149 round 2.  MUST be first when named: switch_scope
            // rebuilds x_t0cor and the in-volume split from the "3d" points.  One
            // sampler per (APA, face 0), as improve2 below.  Not in pipeline_names
            // => absent from the compiled config.
            resample_live: {
                local samplers = [bs_live_face_resample(a.name, 0, resample_live_strategy) for a in anodes],
                type: 'ClusteringResampleLive',
                name: 'pr',
                data: {
                    grouping: 'live',
                    anodes: [wc.tn(a) for a in anodes],
                    detector_volumes: wc.tn(dv),
                    samplers: [{name: wc.tn(samplers[i]), apa: anodes[i].data.ident, face: 0}
                               for i in std.range(0, std.length(anodes) - 1)],
                },
                uses: anodes + [dv] + samplers,
            },
            // pr_ml doc 109: clusters without a matched flash at time 0, marked; first in the pipeline.  Absent from pipeline_names => absent
            // from the compiled config, as the step 'mlpr' (after steiner, which then writes its graph clouds).
            no_flash_t0: mlpr_lib.no_flash_t0('pr'),
            mlpr: mlpr_lib.step('sbnd', dv, mlpr),
            vertex_tracks: vt_lib.step(vertex_tracks),   // pr_ml doc 121: after 'tagger_check_neutrino'
            interactions: ia_lib.step('sbnd', interactions, graph=if eg_build == null then '' else std.get(eg_build, 'graph', '')),   // pr_ml doc 123: after 'eg_build'
            particle_tree: pt_lib.step('sbnd', particle_tree, graph=if eg_build == null then '' else std.get(eg_build, 'graph', '')),   // pr_ml doc 123: after the track fit, before its writer
            eg_build: eg_lib.step(eg_build, det='sbnd'),   // pr_ml doc 117: after 'mlpr'; tagger_check_neutrino then fits its file
            switch_scope: cm_old.switch_scope(),
            // pr_ml doc 28 ("combination 3"): replace the blobs of every live cluster (image_deghost_select
            // 'all'; 'main' = main clusters) by the overlapping cells of the deghost grouping.  Needs
            // image_deghost (the grouping).  Absent from pipeline_names => absent from the compiled config.
            image_deghost: (assert image_deghost : "pipeline name 'image_deghost' needs image_deghost=true"; {
                type: 'ClusteringImageDeghost',
                name: 'pr',
                data: {
                    grouping: 'live',
                    deghost_grouping: 'deghost',
                    pc_transforms: wc.tn(pcts),
                    select: image_deghost_select,
                    [if image_deghost_fill_cluster_t0 then 'fill_cluster_t0']: true,
                    [if image_deghost_strip_t0cor_leftover then 'strip_t0cor_leftover']: true,
                    [if image_deghost_harmonize_3d_keys then 'harmonize_3d_keys']: true,
                    [if image_deghost_dump_dir != null then 'dump_dir']: image_deghost_dump_dir,   // pr_ml doc 32
                    [if image_deghost_t0_split != null then 't0_split']: image_deghost_t0_split,   // pr_ml doc 32 sec B.4
                },
            }),
            // Restore the prototype main+associated data product before anything
            // fits or walks a "main cluster".  The Q/L stage's flash-time merge
            // (examine_bundles use_flash_t0) collapses every member of a matched
            // bundle into ONE flag_main_cluster cluster; uBooNE hands the PR chain
            // a single connected main plus a vector of companions
            // (wire-cell-prod-stm.cxx: main_cluster + additional_clusters).  Until
            // this split runs, TaggerCheckSTM fits a bundle of detached cosmics as
            // one track, check_other_clusters() has no companions to count, and
            // TaggerCheckNeutrino's matched_flash_gid companion list is empty.
            // Placed between switch_scope and steiner ON PURPOSE: separate() does
            // not carry node-local PCs, so the split must precede steiner_pc
            // creation (the visitor erases a stale steiner_pc and warns if not).
            // Not in pipeline_names => absent from the compiled config => no
            // behavior change.  Runner flag: -unmerge / -unmerge-comp.
            unmerge_bundle: cm.unmerge_bundle(mode=unmerge_bundle_mode,
                                              restore_demoted_mains=restore_demoted_mains,
                                              require_provenance=require_provenance),
            // Second, INNER un-merge: undo the per-APA isolated GROUPING
            // (clustering_isolated save_assoc_id), which merges a main cluster with
            // the small clusters that are near it but NOT connected to it.  The
            // prototype only groups these (Clustering_isolated returns
            // main -> [(assoc, dis)] and leaves live_clusters untouched); the toolkit
            // physically merges them, so the STM/PR endpoint finder walks into a
            // detached clump across empty space (docs 50, 51).
            //
            // Order matters: this runs AFTER unmerge_bundle so the flash grouping is
            // undone first (outer) and the isolated grouping second (inner) --
            // together they reproduce the prototype's main_cluster +
            // additional_clusters exactly.  Both must precede steiner.
            //
            // A cathode crosser survives both: its two halves are each the MAIN of
            // their own per-APA isolated group (cm.isolated() is per-APA only), and
            // the visitor retains the union of every main-marked member, splitting
            // off only assoc_cluster_main == 0.  Doc 52 4a/4b.
            //
            // Not in pipeline_names => absent from the compiled config.
            unmerge_assoc: cm.unmerge_bundle(name='assoc', mode=unmerge_bundle_mode,
                                             id_aname='assoc_cluster_id',
                                             main_aname='assoc_cluster_main'),
            // PR-stage overclustering protection (doc pr/23): uboone's SECOND
            // graph-examination round (WCPPID::Protect_Over_Clustering ->
            // Examine_graph, run after Q/L matching and before NeutrinoID) --
            // split each beam-bundle cluster at graph-component boundaries so
            // vertex-proximate photon fragments merged by Clustering_neutrino are
            // fit as separate clusters instead of one MST-bridged trajectory
            // (doc pr/22 sec 8, evt 386948).  Position (doc pr/23 ordering
            // decision): AFTER the cosmic taggers (tagger_check_tgm/stm/fc) and
            // BEFORE tagger_check_neutrino, with 'steiner' named a second time
            // right after it so the split clusters' steiner products are rebuilt
            // (the visitor drops the pre-split ones; CreateSteinerGraph
            // replace=false touches nothing else).  This matches uboone -- cosmic
            // verdicts on unsplit clusters (wire-cell-prod-stm.cxx:806-810),
            // Protect_Over_Clustering only in the nue executable
            // (wire-cell-prod-nue.cxx:1322).  The cathode re-join
            // knobs keep it from splitting cathode crossers, an SBND geometry
            // uboone did not have (doc pr/20).  In the production pipeline_names
            // by DEFAULT since doc pr/23 sec 9; dropped from the list => absent
            // from the compiled config => the pre-pr/23 chain.
            protect_bundle: cm.protect_bundle(
                graph_name=if protect_graph_name == null then 'relaxed' else protect_graph_name,
                beam_window_only=beam_gate,
                beam_window_low=beam_window[0],
                beam_window_high=beam_window[1],
                skip_convicted=protect_skip_convicted,
                open_convicted_bundles=protect_open_convicted_bundles,
                cathode_x=protect_cathode_x,
                cathode_rejoin_xcut=protect_cathode_rejoin_xcut,
                cathode_rejoin_dyz=protect_cathode_rejoin_dyz,
                cathode_rejoin_dis=protect_cathode_rejoin_dis,
                cathode_rejoin_perp=protect_cathode_rejoin_perp,
                cathode_rejoin_angle=protect_cathode_rejoin_angle,
                cathode_rejoin_dir_radius=protect_cathode_rejoin_dir_radius,
                cathode_rejoin_dir_npts=protect_cathode_rejoin_dir_npts),
            // SBND has no beam_flash flag (QLMatching sets main/associated_cluster
            // instead) -- process every scope-passing cluster, narrowed to the
            // beam-coincident bundle when beam_window_only is on (the default; see
            // the pr() argument).  Keys omitted when off => byte-identical.
            // pr_ml doc 23 (WP0.2 G labels): truth labels on the Steiner graph; needs the per-point
            // truth cloud (truth_point_label in the clustering job).  Name it after the last Steiner
            // stage.  Absent from pipeline_names => absent from the compiled config.
            steiner_truth: cm.steiner_truth(),
            // pr_ml doc 23 sec 11 (WP0.2 R labels): the PR point assignment of every segment; after
            // tagger_check_neutrino.  Absent from pipeline_names => absent from the compiled config.
            pr_truth: cm.pr_truth(),
            steiner: cm.steiner(retiler=improve2, perf=true, require_beam_flash=false,
                                beam_window_only=beam_gate,
                                beam_window_low=beam_window[0],
                                beam_window_high=beam_window[1],
                                terminal_wire_tol=steiner_terminal_wire_tol,
                                terminal_adjacent_slice=steiner_terminal_adjacent_slice,
                                edge_charge_forward_dead_mix=steiner_edge_charge_forward_dead_mix,
                                terminal_min_separation=steiner_terminal_min_separation * wc.cm,   // doc sbnd_xin/pr/149 amendment 1
                                path_filter_own_wpid=steiner_path_filter_own_wpid,
                                path_filter_skip=steiner_path_filter_skip,
                                terminals_inject_file=steiner_terminals_inject_file,
                                terminals_dump_file=steiner_terminals_dump_file,
                                // doc sbnd_xin/pr/150 study knobs; FLIPPED by doc sbnd_xin/118 (owner 2026-09-20).
                                terminal_blank_plane_mode=if steiner_blank_plane_mode == null then 'prefer3' else steiner_blank_plane_mode,
                                terminal_blank_plane_radius=steiner_blank_plane_radius,
                                base_weight_blank_alpha=if steiner_base_weight_blank_alpha == null then 0.5 else steiner_base_weight_blank_alpha,
                                base_weight_scope=if steiner_base_weight_scope == null then 'tree+path' else steiner_base_weight_scope)
              + (if std.member(pipeline_names, 'mlpr') then { data+: { graph_export: true } } else {}),   // pr_ml doc 109
            // The doc pr/23 second steiner pass, named right after protect_bundle:
            // replace=false rebuilds ONLY the clusters protect_bundle purged
            // (split retained + fragments).  A replace=true second pass would
            // erase+emplace every in-window cluster's steiner_graph and dangle
            // the GraphAlgorithms the STM fit cached in the tagger stage
            // (bad_alloc from garbage num_vertices, SBND evt 54095).  Distinct
            // component name => distinct instance; in the production
            // pipeline_names by DEFAULT since doc pr/23 sec 9, always paired
            // with protect_bundle.
            steiner_refresh: cm.steiner(name='refresh',
                                retiler=improve2, perf=true, require_beam_flash=false,
                                beam_window_only=beam_gate,
                                beam_window_low=beam_window[0],
                                beam_window_high=beam_window[1],
                                // Same terminal-filter settings as the first pass:
                                // the refresh rebuilds only the clusters
                                // protect_bundle purged, and they must be built the
                                // same way as their peers (doc pr/29 D1, D12).
                                terminal_wire_tol=steiner_terminal_wire_tol,
                                terminal_adjacent_slice=steiner_terminal_adjacent_slice,
                                edge_charge_forward_dead_mix=steiner_edge_charge_forward_dead_mix,
                                terminal_min_separation=steiner_terminal_min_separation * wc.cm,   // doc sbnd_xin/pr/149 amendment 1
                                path_filter_own_wpid=steiner_path_filter_own_wpid,
                                path_filter_skip=steiner_path_filter_skip,
                                terminals_inject_file=steiner_terminals_inject_file,
                                terminals_dump_file=(if steiner_terminals_dump_file == "" then "" else steiner_terminals_dump_file + ".refresh"),
                                // doc sbnd_xin/pr/150: the same seed knobs as the first pass,
                                // and the same doc sbnd_xin/118 flip (owner 2026-09-20).
                                terminal_blank_plane_mode=if steiner_blank_plane_mode == null then 'prefer3' else steiner_blank_plane_mode,
                                terminal_blank_plane_radius=steiner_blank_plane_radius,
                                base_weight_blank_alpha=if steiner_base_weight_blank_alpha == null then 0.5 else steiner_base_weight_blank_alpha,
                                base_weight_scope=if steiner_base_weight_scope == null then 'tree+path' else steiner_base_weight_scope,
                                replace=false),
            fiducialutils: cm.fiducialutils(),
            tagger_check_stm: cm.tagger_check_stm(
                evaluate_demoted_mains=evaluate_demoted_mains,
                trackfitting_config_file=trackfitting_config_file,
                particle_dataset=wc.tn(particle_dataset),
                recombination_model=wc.tn(sbnd_recomb),
                require_in_scope=true,
                // save_stm_fit (C++ default false; key omitted when off =>
                // byte-identical): persist per-pass STM fits as cluster PCs +
                // grouping slot "stm" for the Bee stm_fit layer and the
                // stm_magnify ROOT dump below.  Runner flag: -stm-fit.
                save_stm_fit=save_stm_fit,
                // mip_dqdx: SBND MIP dQ/dx scale in e/cm, replacing the inherited
                // MicroBooNE 50000.  Anchored to the muon reference table the same
                // way 50000 was anchored to MicroBooNE's: the uBooNE table plateau
                // (rr = 59.5 cm) is 48879.4 e/cm and 50000/48879.4 = 1.02293; the
                // SBND table regenerated at 0.5 kV/cm plateaus at 54657.7 e/cm and
                // 56000/54657.7 = 1.02456, so the same 2.3-2.5% headroom is kept
                // and 56000 is as round a number as 50000 was.
                // NOT byte-identical -- see sbnd_xin/docs/48.
                mip_dqdx=mip_dqdx,
                // accept_guards (C++ default false; key omitted when off =>
                // byte-identical): doc-63 round-1 acceptance guards.
                accept_guards=stm_accept_guards,
                // proton_muon_guard (C++ default false; key omitted when off =>
                // byte-identical): doc-63 round-2 muon-consistency guard.
                proton_muon_guard=stm_proton_muon_guard,
                // cathode_guard (C++ default false; key omitted when off =>
                // byte-identical): doc-63 round-3 cathode-truncation veto.
                cathode_guard=stm_cathode_guard,
                // anode_dist_fix (C++ default false; key omitted when off =>
                // byte-identical): doc-63 round-4a dist_to_anode face fix.
                anode_dist_fix=stm_anode_dist_fix,
                // second_track_guard (C++ default false; key omitted when off =>
                // byte-identical): doc-63 round-4b/4c second-track vetoes.
                second_track_guard=stm_second_track_guard,
                // deficit_guard / vertex_kink_guard (C++ defaults false; keys
                // omitted when off => byte-identical): doc-63 round-5 vetoes.
                deficit_guard=stm_deficit_guard,
                vertex_kink_guard=stm_vertex_kink_guard,
                // kink_asym_enable (C++ default false; keys omitted when off
                // => byte-identical): doc pdvd/56 T1b asymmetric kink clause.
                kink_asym_enable=stm_kink_asym_enable,
                kink_asym_entry_mip=(if stm_kink_asym_enable then stm_kink_asym_entry_mip else null),
                kink_asym_far_mip=(if stm_kink_asym_enable then stm_kink_asym_far_mip else null),
                // descent_guard (C++ default false; keys omitted when off =>
                // byte-identical): doc-94 round-1 travel-direction veto.
                descent_guard=stm_descent_guard,
                guard_descent_cos_y=(if stm_descent_guard then stm_descent_cos_y else null),
                guard_descent_min_cm=(if stm_descent_guard then stm_descent_min_cm else null),
                // vertex_hadron_guard (C++ default false; keys omitted when off
                // => byte-identical): doc-94 round-1 vertex-hadron veto.
                vertex_hadron_guard=stm_vertex_hadron_guard,
                guard_hadron_len_cm=(if stm_vertex_hadron_guard then stm_hadron_len_cm else null),
                guard_hadron_mip=(if stm_vertex_hadron_guard then stm_hadron_mip else null),
                // entry_rise_guard (C++ default false; keys omitted when off
                // => byte-identical): doc-94 round-2 entry-rise veto.
                entry_rise_guard=stm_entry_rise_guard,
                guard_entry_frac=(if stm_entry_rise_guard then stm_entry_frac else null),
                guard_entry_min_cm=(if stm_entry_rise_guard then stm_entry_min_cm else null),
                guard_entry_max_cm=(if stm_entry_rise_guard then stm_entry_max_cm else null),
                guard_entry_min_len_cm=(if stm_entry_rise_guard then stm_entry_min_len_cm else null),
                guard_entry_kink_deg=(if stm_entry_rise_guard then stm_entry_kink_deg else null),
                // doc-66 sec 12 cut package (C++ defaults = prototype constants;
                // keys omitted when stm_d66_cuts=false => byte-identical).
                michel_res_length_cut=(if stm_d66_cuts then stm_michel_res_cm * wc.cm else null),
                proton_tm_max=(if stm_d66_cuts then stm_proton_tm_max else null),
                proton_b_ks2_max=(if stm_d66_cuts then stm_proton_b_ks2_max else null),
                proton_c_peak_max=(if stm_d66_cuts then stm_proton_c_peak_max else null),
                // stm_consistent_fv (default TRUE = SBND production): give the
                // containment gate the SAME fiducial + margins tagger_check_tgm and
                // tagger_check_fc get, so "contained" means one thing across all
                // three verdicts.  Without it cluster_fc_check falls back to
                // FiducialUtils -> the union of per-face SENSITIVE volumes, which
                // exceeds this box at every wall even before the margins (SBND 0.40
                // cm x / 0.65 y / 0.85 z) and is holed at the CPA slab: on a
                // 30-event sample 96 of the 147 clusters the STM tagger skipped as
                // "fully contained" were called exiters by tagger_check_fc, so no
                // dQ/dx fit was ever attempted for them.  The prototype has no such
                // split -- check_stm and check_tgm are members of ONE ToyFiducial
                // and share its boundaries, inset once by boundary_dis_cut = 3 cm --
                // so this restores parity rather than inventing a volume.
                // NOT byte-identical.  Set false for the A/B (runner: -no-stm-fv).
                // See sbnd_xin/docs/49_stm-containment-fv-inconsistency.md.
                // Only the ENDPOINT tests exist in cluster_fc_check, so the
                // interior_fv_tolerance vector tagger_check_tgm needs has no
                // counterpart here.
                fiducial=(if stm_consistent_fv then wc.tn(sbnd_pr_fv) else null),
                fv_tolerance=(if stm_consistent_fv then sbnd_pr_fv_margins else []),
                // Beam-window gate on the main-cluster loop; see the pr()
                // beam_window_only argument.  Keys omitted when off =>
                // byte-identical.
                beam_window_only=beam_gate,
                beam_window_low=beam_window[0],
                beam_window_high=beam_window[1]),
            // STM-stage Magnify-tracking ROOT dump (doc sbnd_xin/docs/40): reads
            // the stm_fit/stm_pass cluster PCs and the "stm" TrackFitting slot,
            // writes tracking-stm.root (T_rec_charge/T_proj_data/T_bad_ch/Trun)
            // with the two-TPC concatenated-per-plane channel convention.  Only
            // active when named in pipeline_names (needs -stm-fit; the WireCellRoot
            // plugin must be loaded by the job).
            stm_magnify: {
                type: 'SbndMagnifyTrackingVisitor',
                name: 'pr',
                data: {
                    grouping: 'live',
                    track_fitting_name: 'stm',
                    output_filename: evt_out_prefix + 'tracking-stm.root',
                    runNo: runNo,
                    subRunNo: subRunNo,
                    eventNo: eventNo,
                    anodes: [wc.tn(a) for a in anodes],
                    detector_volumes: wc.tn(dv),
                    dQdx_scale: 0.1,
                    dQdx_offset: -1000.0,
                    // Readout length in ticks; only used to clamp T_bad_ch time
                    // ranges (a dead region with unbounded x converts to +-1e9
                    // ticks and makes the Magnify projection pads unreadable).
                    // C++ default 3427 -- same value, stated here for the record.
                    nticks: 3427,
                },
            },
            // Through-going-muon tagger (prototype check_tgm port).  Runs on every
            // matched main cluster.  tgm_neutrino_candidate (C++ default false;
            // key omitted when off => byte-identical): enable the ported
            // check_neutrino_candidate veto so in-beam-window bundles may be
            // tagged; when off in-beam bundles are never tagged (conservative v1
            // behavior).  Must run after fiducialutils (dead-region /
            // signal-processing checks) and before tagger_check_stm (which skips
            // TGM-flagged mains).
            // require_in_scope: evaluate only clusters that pass switch_scope's
            // active-volume filter.  Without it the tagger also sees the
            // out-of-volume shards switch_scope splits off (which keep an inherited
            // flag_main_cluster) -- on the SBND 10-event reco1 sample those were 43%
            // of all evaluated mains and tagged TGM at 85% vs 44% for real clusters.
            tagger_check_tgm: cm.tagger_check_tgm(
                evaluate_demoted_mains=evaluate_demoted_mains,
                fiducial=wc.tn(sbnd_pr_fv),
                fv_tolerance=sbnd_pr_fv_margins,
                // Key omitted when the knob is 0 (empty list) => byte-identical.
                interior_fv_tolerance=(if tgm_fv_zmax_margin_interior > 0
                                       then sbnd_pr_fv_margins_interior else []),
                beam_window_low=beam_window[0],
                beam_window_high=beam_window[1],
                // Beam-window gate on the main-cluster loop -- the SAME window the
                // in-beam protection above uses; see the pr() beam_window_only
                // argument.  Key omitted when off => byte-identical.
                beam_window_only=beam_gate,
                require_in_scope=true,
                check_neutrino_candidate=tgm_neutrino_candidate,
                require_chord_charge=tgm_chord_charge,
                // C++ default "chord". Key omitted then => byte-identical.
                chord_charge_mode=tgm_chord_mode,
                component_extremes=tgm_component_extremes,
                // C++ default false. Key omitted when off => byte-identical.
                component_rescue=tgm_component_rescue,
                // C++ default false. Key omitted when off => byte-identical
                // doc-32 rescue behavior.  Rescued-end pairs must also pass the
                // straight-chord test (evt288727 two-cosmic composite).
                rescue_chord_check=tgm_rescue_chord,
                // C++ default false. Key omitted when off => byte-identical.
                // A pair may tag only when an end lies in the main cluster --
                // the TGM verdict follows the main cluster, not a merged-in
                // through-going fragment (evt289343 cluster 9).
                main_component_pairs=tgm_main_pair,
                // C++ default "path" (largest-path-component proxy). Key omitted
                // then => byte-identical.  "real" = per-blob flash-merge
                // provenance (needs a save_real_cluster_id pctree; falls back to
                // the proxy on old tarballs).
                main_component_mode=tgm_main_pair_mode,
                // C++ default false. Key omitted when off => byte-identical.
                // See the pr() arg comment (doc pr/25, SBND evt 320029).
                exempt_demoted_main_pairs=tgm_exempt_demoted_main),
            // Fully-contained tagger.  Independent of TGM/STM: it evaluates every
            // in-scope main cluster and only records a containment verdict (flag
            // "FC"), so it neither vetoes nor is vetoed by them.  Placed LAST in
            // the pipeline on purpose -- cluster_fc_check lazily populates
            // PCA/hough/steiner-boundary caches, so running it after the other
            // taggers leaves their inputs pristine rather than relying on those
            // caches being order-independent.  Coverage is unaffected by position.
            // fiducial/fv_tolerance are the SAME objects tagger_check_tgm gets, so
            // "contained" means one thing across both verdicts.  Without them FC
            // fell back to FiducialUtils (per-face sensitive volumes, no margin),
            // which is both more permissive at every wall than TGM's inset box and
            // holed at the CPA slab -- see docs/27_fc-tgm-consistent-fv.md.
            tagger_check_fc: cm.tagger_check_fc(
                evaluate_demoted_mains=evaluate_demoted_mains,
                fiducial=wc.tn(sbnd_pr_fv),
                fv_tolerance=sbnd_pr_fv_margins,
                require_in_scope=true,
                // Beam-window gate on the main-cluster loop; see the pr()
                // beam_window_only argument.  Keys omitted when off =>
                // byte-identical.
                beam_window_only=beam_gate,
                beam_window_low=beam_window[0],
                beam_window_high=beam_window[1]),
            // Neutrino pattern recognition on the beam-coincident bundle.  The
            // beam_window gate (on cluster_t0 = matched flash time) replaces
            // uBooNE's single-main + beam_flash selection; companions are the
            // associated clusters sharing the main's matched_flash_gid.
            // dl_weights defaults to the uBooNE-trained SCN net = DL vertex ON
            // (docs/pr/4); '' falls back to the geometric vertex.
            tagger_check_neutrino: cm.tagger_check_neutrino(
                trackfitting_config_file=trackfitting_config_file,
                particle_dataset=wc.tn(particle_dataset),
                recombination_model=wc.tn(sbnd_recomb),
                perf=true,
                dl_weights=dl_weights,
                // The DL re-rank sub-knobs, pinned here rather than inherited: they
                // were inert while dl_weights was '' and went LIVE with the doc-pr/4
                // adoption, so SBND records the operating point it was validated at
                // (= the common/clus.jsonnet defaults as of 2026-07-30, hence the
                // compiled JSON is unchanged by this pinning).  min_accept and top_k
                // are threaded from the pr() args (defaults identical to the old
                // pinned literals => byte-identical when unset; doc pr/79).
                dl_vtx_rerank=dl_vtx_rerank,
                dl_vtx_top_k=dl_vtx_top_k,
                dl_vtx_min_accept_score=dl_vtx_min_accept_score,
                dl_vtx_score_scale=1000.0,
                beam_window_low=beam_window[0],
                beam_window_high=beam_window[1],
                nu_skip_cosmic_bundle_min_length=nu_skip_cosmic_bundle_min_length,
                // doc pr/94 Phase 2: the SAME switch that books the per-bundle
                // T_tagger/T_kine branches on tagger_output below also turns on the
                // per-bundle candidate loop here -- one row per in-beam-window
                // bundle needs both halves or the extra rows have nothing to carry.
                // nu_per_bundle_demoted_acts is wired straight from
                // evaluate_demoted_mains (not from its own TLA) so the
                // act_evaluated column can never drift from the admission gate the
                // cosmic taggers actually used.
                nu_per_bundle=nu_per_bundle,
                nu_per_bundle_demoted_acts=evaluate_demoted_mains,
                nu_per_bundle_min_length=nu_per_bundle_min_length,
                dir_weak_use_score=dir_weak_use_score,
                mip_dqdx_median=mip_dqdx_median,
                proton_dir_vote=proton_dir_vote,
                endpoint_trim_retry=endpoint_trim_retry,
                fit_vertex_min_seg_length=fit_vertex_min_seg_length,
                // doc pr/36 sec 10 (F1): same fiducial + margins as
                // tagger_check_{stm,tgm,fc} above -- one containment definition
                // across the stage.  Keys omitted when off.
                fiducial=(if neutrino_consistent_fv || cosmic_consistent_fv || nue_sp_consistent_fv then wc.tn(sbnd_pr_fv) else null),
                fv_tolerance=(if neutrino_consistent_fv || cosmic_consistent_fv || nue_sp_consistent_fv then sbnd_pr_fv_margins else []),
                // sbnd_xin/docs/74 G1/G2: cosmic_tagger() containment on the same
                // fiducial + margins.  Key omitted when off => byte-identical.
                // sbnd_xin/docs/75: nue/single-photon tagger containment on the
                // same fiducial (each site's own hardcoded tolerance -- see
                // NeutrinoTaggerNuE.cxx).  Key omitted when off => byte-identical.
                teb_min_len=teb_min_len,
                teb_min_arm=teb_min_arm,
                teb_min_arm_pts=teb_min_arm_pts,
                teb_stub_max=teb_stub_max,
                teb_accept_range=teb_accept_range,
                teb_rise_r1=teb_rise_r1,
                teb_rise_r2=teb_rise_r2,
                teb_abs_end_min=teb_abs_end_min,
                teb_dip_floor=teb_dip_floor,
                teb_score_cap_r1=teb_score_cap_r1,
                teb_score_cap_r2=teb_score_cap_r2,
                teb_turn_angle=teb_turn_angle,
                teb_turn_baseline=teb_turn_baseline,
                teb_turn_skirt=teb_turn_skirt,
                kink_dqdx_hot_ratio=kink_dqdx_hot_ratio,
              // doc 77 round 2: these five are read elsewhere in pr() too, so they stay
              // named parameters and join the knob bag here rather than at the job.
              knobs=tcn_knobs + {
                  [if dl_vtx_dump then 'dl_vtx_dump']: true,   // ai-helper issue 35
                  [if cathode_x != null then 'cathode_x']: cathode_x,
                  [if cosmic_consistent_fv then 'cosmic_consistent_fv']: true,
                  [if mcs_enable then 'mcs_enable']: true,  // doc 80; sub-knobs arrive via tcn_knobs
                  [if root_nu_record then 'nu_provenance']: true,  // sbnd_xin/docs/109
                  [if root_nu_record && flash_pair_dt_us != null then 'flash_pair_dt_us']: flash_pair_dt_us,
                  [if mip_dqdx != null then 'mip_dqdx']: mip_dqdx,
                  [if neutrino_type_bitmask then 'neutrino_type_bitmask']: true,
                  [if nue_sp_consistent_fv then 'nue_sp_consistent_fv']: true,
                  [if pr_alias_invalidate_old then 'pr_alias_invalidate_old']: true,   // pr_ml doc 26 sec 7.3
                  [if pr_kine_skip_nonfinite then 'pr_kine_skip_nonfinite']: true,
              } + tcn_overrides)   // ai-helper issue 35: LAST, so an override wins over every named key above
              + (if std.member(pipeline_names, 'eg_build') then { data+: eg_lib.fit('sbnd', eg_build) } else {}),   // pr_ml doc 117: but for this one
            // NuMu / nue BDT scorers (UbooneNumuBDTScorer / UbooneNueBDTScorer,
            // geometry-free TaggerInfo consumers).  The weights are the
            // uBooNE-TRAINED XMLs from wire-cell-data uboone/weights/ -- the same
            // 35 files the qlport gate job books -- so on SBND the scores are
            // UNCALIBRATED (availability + relative ranking only; SBND retraining
            // is docs/pr/2 gap G1).  Must run after tagger_check_neutrino, nue
            // after numu.  Only compiled in when named in pipeline_names.
            local bdt_weights_dir = 'uboone/weights',
            // Named once so the scorers and the doc-109 provenance strings
            // below read the same value (compiled strings unchanged).
            local numu_xgboost_xml = bdt_weights_dir + '/numu_scalars_scores_0923.xml',
            local nue_xgboost_xml = bdt_weights_dir + '/XGB_nue_seed2_0923.xml',
            numu_bdt_scorer: cm.numu_bdt_scorer(
                numu1_weights_xml=     bdt_weights_dir + '/numu_tagger1.weights.xml',
                numu2_weights_xml=     bdt_weights_dir + '/numu_tagger2.weights.xml',
                numu3_weights_xml=     bdt_weights_dir + '/numu_tagger3.weights.xml',
                cosmict10_weights_xml= bdt_weights_dir + '/cos_tagger_10.weights.xml',
                numu_xgboost_xml=      numu_xgboost_xml,
                fast_xgb_forest=fast_xgb_forest),
            nue_bdt_scorer: cm.nue_bdt_scorer(
                mipid_weights_xml=       bdt_weights_dir + '/mipid_BDT.weights.xml',
                gap_weights_xml=         bdt_weights_dir + '/gap_BDT.weights.xml',
                hol_lol_weights_xml=     bdt_weights_dir + '/hol_lol_BDT.weights.xml',
                cme_anc_weights_xml=     bdt_weights_dir + '/cme_anc_BDT.weights.xml',
                mgo_mgt_weights_xml=     bdt_weights_dir + '/mgo_mgt_BDT.weights.xml',
                br1_weights_xml=         bdt_weights_dir + '/br1_BDT.weights.xml',
                br3_weights_xml=         bdt_weights_dir + '/br3_BDT.weights.xml',
                br3_3_weights_xml=       bdt_weights_dir + '/br3_3_BDT.weights.xml',
                br3_5_weights_xml=       bdt_weights_dir + '/br3_5_BDT.weights.xml',
                br3_6_weights_xml=       bdt_weights_dir + '/br3_6_BDT.weights.xml',
                stemdir_br2_weights_xml= bdt_weights_dir + '/stem_dir_br2_BDT.weights.xml',
                trimuon_weights_xml=     bdt_weights_dir + '/stl_lem_brm_BDT.weights.xml',
                br4_tro_weights_xml=     bdt_weights_dir + '/br4_tro_BDT.weights.xml',
                mipquality_weights_xml=  bdt_weights_dir + '/mipquality_BDT.weights.xml',
                pio_1_weights_xml=       bdt_weights_dir + '/pio_1_BDT.weights.xml',
                pio_2_weights_xml=       bdt_weights_dir + '/pio_2_BDT.weights.xml',
                stw_spt_weights_xml=     bdt_weights_dir + '/stw_spt_BDT.weights.xml',
                vis_1_weights_xml=       bdt_weights_dir + '/vis_1_BDT.weights.xml',
                vis_2_weights_xml=       bdt_weights_dir + '/vis_2_BDT.weights.xml',
                stw_2_weights_xml=       bdt_weights_dir + '/stw_2_BDT.weights.xml',
                stw_3_weights_xml=       bdt_weights_dir + '/stw_3_BDT.weights.xml',
                stw_4_weights_xml=       bdt_weights_dir + '/stw_4_BDT.weights.xml',
                sig_1_weights_xml=       bdt_weights_dir + '/sig_1_BDT.weights.xml',
                sig_2_weights_xml=       bdt_weights_dir + '/sig_2_BDT.weights.xml',
                lol_1_weights_xml=       bdt_weights_dir + '/lol_1_BDT.weights.xml',
                lol_2_weights_xml=       bdt_weights_dir + '/lol_2_BDT.weights.xml',
                tro_1_weights_xml=       bdt_weights_dir + '/tro_1_BDT.weights.xml',
                tro_2_weights_xml=       bdt_weights_dir + '/tro_2_BDT.weights.xml',
                tro_4_weights_xml=       bdt_weights_dir + '/tro_4_BDT.weights.xml',
                tro_5_weights_xml=       bdt_weights_dir + '/tro_5_BDT.weights.xml',
                nue_xgboost_xml=         nue_xgboost_xml,
                fast_xgb_forest=fast_xgb_forest),
            // PR-stage Magnify-tracking ROOT dump (docs/pr/3): fork of the uBooNE
            // writer reading the unnamed TrackFitting slot + PRGraph filled by
            // tagger_check_neutrino, with the two-TPC channel convention and
            // per-point APA from PR::Fit::paf.  Only active when named in
            // pipeline_names (the WireCellRoot plugin must be loaded by the job).
            // evt_out_prefix, not output_dir: a group running in one process
            // writes output_dir/pr_evt<ID>/tracking-pr.root, the same path the
            // per-event job writes.  Empty evt_subdir => unchanged.
            local tracking_pr_root = evt_out_prefix + 'tracking-pr.root',
            tracking_visitor: {
                type: 'SbndPrMagnifyTrackingVisitor',
                name: 'pr',
                data: {
                    grouping: 'live',
                    output_filename: tracking_pr_root,
                    [if dl_vtx_dump then 'sce_field']: wc.tn(sce_field_fwd),   // ai-helper issue 35
                    [if dl_vtx_dump then 'dl_vtx_dump']: true,   // ai-helper issue 35: the two trees on every event
                    runNo: runNo,
                    subRunNo: subRunNo,
                    eventNo: eventNo,
                    anodes: [wc.tn(a) for a in anodes],
                    detector_volumes: wc.tn(dv),
                    dQdx_scale: 0.1,
                    dQdx_offset: -1000.0,
                    flag_skip_vertex: false,
                    // Readout length in ticks; only clamps T_bad_ch time ranges.
                    nticks: 3427,
                    // doc 87.  Key omitted when off => byte-identical config.
                    [if save_in_scope then 'save_in_scope']: true,
                    // doc 99.  Key omitted when off => byte-identical config.
                    [if flash_by_gid then 'flash_by_gid']: true,
                    // sbnd_xin/docs/109.  Keys omitted when off => byte-identical config.
                    [if root_nu_record then 'nu_provenance']: true,
                    [if root_cluster_flags then 'fix_cluster_flags']: true,
                    // sbnd_xin/docs/109 rev 3.  Key omitted when off => byte-identical config.
                    [if root_point_ids then 'rec_charge_provenance']: true,
                    [if root_provenance then 'provenance']: {
                        bdt_weights_dir: bdt_weights_dir,
                        numu_xgboost_xml: numu_xgboost_xml,
                        nue_xgboost_xml: nue_xgboost_xml,
                        dl_weights: dl_weights,
                        trackfitting_config: trackfitting_config_file,
                    } + provenance_extra,
                },
            } + (if std.member(pipeline_names, 'eg_build') then { data+: eg_lib.writer('sbnd') } else {}),   // pr_ml doc 117
            // T_tagger/T_kine writer (UbooneTaggerOutputVisitor, reused as-is: it
            // is a pure TaggerInfo/KineInfo dump with no geometry).  Opens the
            // tracking file in UPDATE mode, so it must be named AFTER
            // tracking_visitor (and after both BDT scorers so the scores are set).
            // doc pr/36 sec 10.8 (F7): neutrino_type_bitmask books the
            // neutrino_type/I branch; key omitted when off => schema-identical.
            // doc pr/94 Phase 1: nu_per_bundle books the per-bundle identity +
            // per-activity cosmic-flag branches; key omitted when off =>
            // schema-identical.  Plumbing only -- nothing populates them yet.
            // doc 80: mcs_output derives from the SAME mcs_enable argument as
            // TaggerCheckNeutrino's computation key -- independent knobs would
            // allow branches full of -1 or computed-and-discarded results.
            tagger_output: cm.tagger_output(output_filename=tracking_pr_root,
                                            neutrino_type_bitmask=neutrino_type_bitmask,
                                            nu_per_bundle=nu_per_bundle,
                                            mcs_output=mcs_enable,
                                            nu_provenance=root_nu_record,
                                            nu_particle_links=root_particle_links),  // sbnd_xin/docs/128-129
            // PR event-display calib dump (docs/pr/26): ONE self-contained JSON per
            // event carrying the PR-graph segments as polylines, the associated
            // track/shower points, the Steiner skeleton with its terminal flag, the
            // fitted 2-D charge per (apa,face,plane) and the dead regions -- i.e.
            // the union of what the Bee PR layers and the Magnify tracking file
            // carry, in one file the Bokeh viewer can read with the stdlib alone.
            // Read-only; mutates nothing.  Only active when named in
            // pipeline_names => compiled config byte-identical otherwise.
            // Must run AFTER tagger_check_neutrino (it reads the TrackFitting slot
            // and the PR graph that stage fills).
            pr_display: {
                type: 'PrDisplayDump',
                name: 'pr',
                data: {
                    grouping: 'live',
                    // The event id is in the NAME here, so a group run needs a
                    // conversion rather than the configured (constant) eventNo.
                    output_filename: evt_out_prefix
                                     + (if evt_subdir == ''
                                        then 'calib-pr-evt' + std.toString(eventNo)
                                        else 'calib-pr-evt%1%') + '.json',
                    runNo: runNo,
                    subRunNo: subRunNo,
                    eventNo: eventNo,
                    anodes: [wc.tn(a) for a in anodes],
                    detector_volumes: wc.tn(dv),
                    // Same convention as the Bee track_fit layer and the Magnify
                    // writer; the dump stores RAW dQ and records these so the
                    // viewer can reproduce the Bee colouring if it wants to.
                    dQdx_scale: 0.1,
                    dQdx_offset: -1000.0,
                    nticks: 3427,
                    // doc pr/45.  C++ default false; mirrors the Bee shower_track
                    // layer knob.  Key omitted when off => byte-identical.
                    [if pseudo_shower_track_paint
                     then 'pseudo_shower_track_paint']: true,
                    // sbnd_xin/docs/110 (owner: ON for SBND group mode).  C++
                    // default false.  A group run (event_from_ident) stamps meta
                    // run/subrun/event from the RSE the PR MABC publishes, not the
                    // job's leader-event constants.  Key omitted when
                    // event_from_ident is off => the per-event job is byte-identical.
                    [if event_from_ident then 'rse_from_ensemble']: true,
                },
            },
            // ai-helper issue 33: the tagger verdict Bee sets (tagger_stm / _tgm /
            // _fc / _lm) from INSIDE the PR MABC -- the toolkit port of the
            // larwirecell labeler_tagger's tagger branch, so a standalone PR job
            // (wct-pr.jsonnet) writes them.  Same content: the beam-window main
            // candidates, the clustering Bee coordinates the labeler is handed
            // (bee_coords), cluster_id = verdict.  Needs the shared bee_sink.  Run
            // it after the taggers.  Only active when named in pipeline_names, so
            // the 1-step chain (whose labeler_tagger writes these) is unchanged.
            tagger_bee: {
                type: 'TaggerBeeVisitor',
                name: 'pr',
                data: {
                    grouping: 'live',
                    bee_sink: (assert bee_sink != null : 'tagger_bee needs a bee_sink'; wc.tn(bee_sink)),
                    detector: 'sbnd',
                    beam_window: beam_window,
                    coords: common_corr_coords(pos_offset_on, use_sce),
                },
            },
        },
        local cm_pipeline = [cm_by_name[n] for n in pipeline_names],
        // The taggers' configs only name the recombination/particle-dataset
        // components; emit them (and the caller's LinterpFunctions etc. via
        // extra_uses) when a tagger is in the pipeline.
        local tagger_uses = (if std.member(pipeline_names, 'tagger_check_stm')
                             || std.member(pipeline_names, 'tagger_check_neutrino')
                             then [sbnd_recomb] + extra_uses else [])
                            + (if std.member(pipeline_names, 'tagger_check_tgm')
                               || std.member(pipeline_names, 'tagger_check_fc')
                               || (stm_consistent_fv
                                   && std.member(pipeline_names, 'tagger_check_stm'))
                               // doc pr/36 sec 10 (F1): the neutrino tagger also
                               // names sbnd_pr_fv when its consistent-FV knob is
                               // on.  Redundant in the default pipeline (TGM/FC
                               // already pull it in) => compiled config unchanged
                               // there; load-bearing only for a reduced pipeline.
                               || ((neutrino_consistent_fv || cosmic_consistent_fv || nue_sp_consistent_fv)
                                   && std.member(pipeline_names, 'tagger_check_neutrino'))
                               then [sbnd_pr_fv] else []),
        local bee_zip_path = evt_out_prefix + 'mabc-pr.zip',
        local mabc = g.pnode({
            type: 'MultiAlgBlobClustering',
            name: 'clus_pr',
            data: {
                inpath: 'pointtrees/%d',
                outpath: 'pointtrees/%d',
                // pr_ml doc 28 (image_deghost).  C++ default groupings ['live', 'dead'].  Keys omitted when
                // off => byte-identical (as the protodunevd pr() beam_deghost).
                [if image_deghost then 'groupings']: ['live', 'dead', 'deghost'],
                [if image_deghost then 'insubpaths']: [{ name: 'deghost', subpath: '/dg/live' }],
                perf: true,
                bee_dir: bee_dir,
                bee_zip: if pr_bee then bee_zip_path else '',  // doc 87
                // Shared Bee zip (issue 13 G4): when set, this node writes into
                // another node's sink instead of its own file, so one event is one
                // zip across all MABCs.  Same idiom clus_per_face/clus_all_apa use.
                [if bee_sink != null then 'bee_sink']: wc.tn(bee_sink),
                bee_detector: 'sbnd',
                initial_index: 0,
                use_config_rse: true,
                runNo: runNo,
                subRunNo: subRunNo,
                eventNo: eventNo,
                [if rse_from_ident then 'rse_from_ident']: true,
                [if event_from_ident then 'event_from_ident']: true,
                [if event_from_ident && std.length(rse_map) > 0 then 'rse_map']: rse_map,
                // sbnd_xin/docs/110; see the pr() parameter.  C++ default false.
                // Group mode (event_from_ident) always needs it.
                [if reset_shower_ids_per_event || event_from_ident then 'reset_shower_ids_per_event']: true,
                // rse_from_metadata MUST be here: this is the PR-stage MABC, the node that
                // stamps tracking-pr.root's Trun in the 1-step LArSoft chain.  With only
                // rse_from_ident the ident carries the EVENT but run/subrun stay 0, so Trun
                // reports 0/0/<evt> -- the issue-13 G3 bug.  Measured on all 19 ncpi0
                // events before this line was restored.
                [if rse_from_metadata then 'rse_from_metadata']: true,
                save_deadarea: bee_sink == null,   // only ONE node may write dead area into a shared zip
                dead_area_version: 2,
                save_opflash: false,
                anodes: [wc.tn(a) for a in anodes],
                detector_volumes: wc.tn(dv),
                cluster_id_order: 'tree',
                bee_points_sets: [
                    {
                        name: if bee_sink == null then 'clustering' else 'clustering-pr',
                        detector: 'sbnd',
                        algorithm: 'clustering',
                        pcname: '3d',
                        coords: common_corr_coords(pos_offset_on),
                        individual: false,
                        // Same filter semantics as clus_all_apa (default 1): the dump
                        // keys on the per-cluster runtime scope-filter flag, which is
                        // NOT persisted through the tarball -- it is re-established by
                        // running switch_scope at the head of the PR pipeline.  A
                        // pass-through job (pipeline_names=[]) therefore dumps
                        // nothing; the round-trip identity gate runs
                        // pipeline_names=['switch_scope'].
                    },
                    // Neutrino-PR layers, dumped after TaggerCheckNeutrino runs (the
                    // visitor key is the full type:name; prefix='pr').  Inert unless
                    // tagger_check_neutrino is in pipeline_names.  PRGraph fit points
                    // are already T0-corrected, hence plain x/y/z.
                    {
                        name: 'track_fit',
                        visitor: 'TaggerCheckNeutrino:pr',
                        grouping: 'live',
                        detector: 'sbnd',
                        algorithm: 'track_fit',
                        pcname: '3d',            // not used for PRGraph dumps, but required
                        coords: ['x', 'y', 'z'],
                        individual: false,
                        dQdx_scale: 0.1,
                        dQdx_offset: -1000.0,
                        // C++ default false.  Append the PR-graph vertex fit points
                        // (real_cluster_id=-1) like the prototype's
                        // fill_skeleton_info_magnify rows (docs/pr/3).  Key present
                        // only when the PR visitor is in the pipeline => default
                        // production compiled config stays byte-identical.
                        [if std.member(pipeline_names, 'tagger_check_neutrino')
                         then 'include_vertex_points']: true,
                        // require_pr_graph: this layer is PR output.  Without it,
                        // an event where TaggerCheckNeutrino selects no candidate
                        // gets the WHOLE clustering dumped here in raw (un-T0-cor)
                        // coordinates -- see docs/pr/3 sec. 9.  C++ default false
                        // (the uBooNE steiner-bound sets rely on that fallback);
                        // key present only when the PR visitor is in the pipeline
                        // => default compiled config byte-identical.
                        [if std.member(pipeline_names, 'tagger_check_neutrino')
                         then 'require_pr_graph']: true,
                    },
                    {
                        name: 'shower_track',    // associated points: q=15000 shower, q=0 track
                        visitor: 'TaggerCheckNeutrino:pr',
                        grouping: 'live',
                        detector: 'sbnd',
                        algorithm: 'shower_track',
                        pcname: '3d',
                        coords: ['x', 'y', 'z'],
                        individual: false,
                        use_associate_points: true,
                        // C++ default false.  Prototype per-particle sub-clustering:
                        // non-shower segments get real_cluster_id = cluster*1000+seg
                        // (NeutrinoID::fill_point_info) so Bee can color by particle
                        // (docs/pr/3).  Key present only when the PR visitor is in
                        // the pipeline => default compiled config byte-identical.
                        [if std.member(pipeline_names, 'tagger_check_neutrino')
                         then 'particle_ids']: true,
                        // doc pr/45.  C++ default false.  Muon-typed (+-13)
                        // pseudo-showers paint as track (q=0), matching the PF
                        // tree's "mu-" verdict from the same cached type.  Key
                        // omitted when off => byte-identical.
                        [if pseudo_shower_track_paint
                         then 'pseudo_shower_track_paint']: true,
                        // require_pr_graph: this layer is PR output.  Without it,
                        // an event where TaggerCheckNeutrino selects no candidate
                        // gets the WHOLE clustering dumped here in raw (un-T0-cor)
                        // coordinates -- see docs/pr/3 sec. 9.  C++ default false
                        // (the uBooNE steiner-bound sets rely on that fallback);
                        // key present only when the PR visitor is in the pipeline
                        // => default compiled config byte-identical.
                        [if std.member(pipeline_names, 'tagger_check_neutrino')
                         then 'require_pr_graph']: true,
                    },
                    {
                        name: 'vertices',        // PR graph vertices; main vertex q=15000
                        visitor: 'TaggerCheckNeutrino:pr',
                        grouping: 'live',
                        detector: 'sbnd',
                        algorithm: 'vertices',
                        pcname: '3d',
                        coords: ['x', 'y', 'z'],
                        individual: false,
                        use_graph_vertices: true,
                        // require_pr_graph: this layer is PR output.  Without it,
                        // an event where TaggerCheckNeutrino selects no candidate
                        // gets the WHOLE clustering dumped here in raw (un-T0-cor)
                        // coordinates -- see docs/pr/3 sec. 9.  C++ default false
                        // (the uBooNE steiner-bound sets rely on that fallback);
                        // key present only when the PR visitor is in the pipeline
                        // => default compiled config byte-identical.
                        [if std.member(pipeline_names, 'tagger_check_neutrino')
                         then 'require_pr_graph']: true,
                    },
                ]
                // STM fit-trajectory layer, dumped after TaggerCheckSTM runs (doc
                // sbnd_xin/docs/40).  q = dQ*0.1 - 1000, same convention as the
                // PR track_fit layer.  Entry present only when save_stm_fit is on
                // => compiled config byte-identical otherwise.  Name must avoid
                // the substring '-track' (bee3 models.py filters such files).
                + (if save_stm_fit then [{
                    name: 'stm_fit',
                    visitor: 'TaggerCheckSTM:pr',
                    grouping: 'live',
                    detector: 'sbnd',
                    algorithm: 'stm_fit',
                    pcname: 'stm_fit',
                    coords: ['x', 'y', 'z'],
                    individual: false,
                    dQdx_scale: 0.1,
                    dQdx_offset: -1000.0,
                }] else []),
                // Particle-flow Bee output ("mc" jsTree JSON), emitted once after
                // TaggerCheckNeutrino runs; inert when the visitor is not in the pipeline.
                bee_pf: [
                    {
                        name: 'mc',
                        // Dump on the LAST stage that touches what the node text
                        // reports -- but ONLY in our shared-sink mode.  The node
                        // text itself is gated on bee_sink, so without a shared
                        // sink there is nothing later to wait for, and switching
                        // the visitor would change Xin's compiled config (his
                        // production pipeline does contain nue_bdt_scorer).
                        visitor: if bee_sink != null && std.member(pipeline_names, 'nue_bdt_scorer')
                                 then 'UbooneNueBDTScorer:pr'
                                 else 'TaggerCheckNeutrino:pr',
                        // Graft this reco flow onto the labeler's truth tree; Bee renders one
                        // particle tree per event, so a second file would never display.
                        [if bee_sink != null then 'merge_metadata_key']: 'bee_pf_truth',
                        [if bee_sink != null then 'merge_node_text']: 'reco nu',
                        // Always emit: without this mc.json vanishes on every event
                        // the neutrino tagger declines, taking the TRUTH tree with
                        // it.  Gated on bee_sink so the key is absent -- and the
                        // compiled config byte-identical -- for Xin's chain.
                        [if bee_sink != null then 'emit_empty']: true,
                        grouping: 'live',
                        // C++ defaults false/0 (legacy).  Prototype mc.json parity
                        // (docs/pr/3): TDatabasePDG-style names + integer MeV, and
                        // the WCReader::KeepMC display floors (5 MeV em, 10 MeV
                        // nucleon).  Keys present only when the PR visitor is in
                        // the pipeline => default compiled config byte-identical.
                        [if std.member(pipeline_names, 'tagger_check_neutrino')
                         then 'prototype_names']: true,
                        [if std.member(pipeline_names, 'tagger_check_neutrino')
                         then 'em_ke_min']: 5 * wc.MeV,
                        // doc pr/38: nucleon floor lowered from the prototype's
                        // 10 MeV (WCReader::KeepMC) to 3 MeV, owner decision
                        // 2026-08-05 -- sub-10-MeV protons attached at the
                        // neutrino vertex (18255-447477 3.2 MeV, 18255-52657
                        // 8 MeV) must show in the particle flow.
                        [if std.member(pipeline_names, 'tagger_check_neutrino')
                         then 'np_ke_min']: 3 * wc.MeV,
                        // doc pr/34 §10 port-fidelity knobs.  C++ defaults false;
                        // key omitted when off => byte-identical pre-knob config.
                        [if pf_track_main_cluster_only then 'pf_track_main_cluster_only']: true,
                        [if pf_track_bridged_clusters then 'pf_track_bridged_clusters']: true,   // doc pr/40 round 9 B2
                        [if pf_shower_vertex_barrier then 'pf_shower_vertex_barrier']: true,
                        [if pf_shower_parent_precedence then 'pf_shower_parent_precedence']: true,
                        [if pf_pi0_node_per_id then 'pf_pi0_node_per_id']: true,
                        [if pf_pdg_name_prototype_fallback then 'pf_pdg_name_prototype_fallback']: true,
                        // doc pr/38 Round 4.  C++ default false; key omitted when
                        // off => byte-identical pre-knob config.
                        [if pf_orphan_track_parentage then 'pf_orphan_track_parentage']: true,
                        // doc pr/65 round 3.  C++ default false; key omitted when
                        // off => byte-identical pre-knob config.
                        [if pf_orphan_audit_only then 'pf_orphan_audit_only']: true,
                        // doc pr/84 round 2 (F1/F2).  C++ defaults false (scalars
                        // 3 cm / 8 cm); keys omitted when off/null =>
                        // byte-identical pre-knob config.  Params in cm.
                        [if pf_direct_when_touching then 'pf_direct_when_touching']: true,
                        [if pf_touch_max != null then 'pf_touch_max']: pf_touch_max * wc.cm,
                        [if pf_pseudo_gap_from_main then 'pf_pseudo_gap_from_main']: true,
                        [if pf_unique_node_ids then 'pf_unique_node_ids']: true,
                        [if pf_drop_stray_satellites then 'pf_drop_stray_satellites']: true,
                        // doc pr/93 round 4; params in cm.
                        [if pf_orphan_confident_track then 'pf_orphan_confident_track']: true,
                        [if pf_orphan_track_min_cm != null then 'pf_orphan_track_min']: pf_orphan_track_min_cm * wc.cm,
                        [if pf_orphan_guard_freed then 'pf_orphan_guard_freed']: true,  // doc pr/123 r2
                        // doc pr/128; params in cm.
                        [if pf_orphan_near_cross_cluster then 'pf_orphan_near_cross_cluster']: true,
                        [if pf_orphan_near_gap_cm != null then 'pf_orphan_near_gap']: pf_orphan_near_gap_cm * wc.cm,
                        [if pf_orphan_near_min_len_cm != null then 'pf_orphan_near_min_len']: pf_orphan_near_min_len_cm * wc.cm,
                        [if pf_orphan_near_end_tol_cm != null then 'pf_orphan_near_end_tol']: pf_orphan_near_end_tol_cm * wc.cm,
                        [if pf_orphan_near_kink_deg != null then 'pf_orphan_near_kink_deg']: pf_orphan_near_kink_deg,
                        [if pf_conn4_near_candidate then 'pf_conn4_near_candidate']: true,
                        [if pf_conn4_near_gap_cm != null then 'pf_conn4_near_gap']: pf_conn4_near_gap_cm * wc.cm,
                        [if pf_track_owns_loose_vertex then 'pf_track_owns_loose_vertex']: true,
                    },
                ],
                pipeline: wc.tns(cm_pipeline),
            },
        }, nin=1, nout=1, uses=anodes + [dv, pcts] + cm_pipeline + tagger_uses
                               + (if dl_vtx_dump then [sce_field_fwd] else [])),   // ai-helper issue 35
        local sink = g.pnode({
            type: 'TensorFileSink',
            name: 'clus_pr',
            data: {
                outname: if tensor_outname == '' then 'trash-pr.tar.gz' else tensor_outname,
                prefix: 'clustering_',
                dump_mode: tensor_outname == '',
            },
        }, nin=1, nout=0),
        ret:: if dump then g.pipeline([mabc, sink]) else g.pipeline([mabc]),
    }.ret,
    detector_volumes(anodes, face=0):: detector_volumes(anodes=anodes, face=face, pos_offset_on=pos_offset_on, trigger_offset_us=trigger_offset_us),
    // pr_ml doc 28 ("combination 3"): the deghosting cascade's image of each anode as a point tree for the PR
    // job's 'deghost' grouping -- the SBND counterpart of protodunevd/pr.jsonnet deghost_tree (doc pdvd/125):
    // ClusterFileSource (<dir>/icluster-apa<N>-active.npz, the d53 imaging fork's archive) -> ClusterScopeFilter
    // (face 0, as per_apa) -> PointTreeBuilding with the clustering job's live sampler (renamed 'dg-live-*')
    // -> [TruthPointLabeler] -> PointTreeMerging at 'pointtrees/%d/dg'.  truth: null => no labeler; an object
    // {depos, time_offset, speed, truth_table, extra} => the labeler with the clustering job's settings, so the
    // cells keep the per-point "truth" cloud of the blobs they replace.  Nothing reaches a compiled config unless
    // the caller builds it.
    deghost_tree(anodes, dir, truth=null)::
        local truthlib = import 'pgrapher/common/truth.jsonnet';
        local n = std.length(anodes);
        local face(a) =
            local src = g.pnode({
                type: 'ClusterFileSource',
                name: 'dg-src-%d' % a.data.ident,
                data: {
                    inname: '%s/icluster-apa%d-active.npz' % [dir, a.data.ident],
                    anodes: [wc.tn(x) for x in anodes],
                },
            }, nin=0, nout=1, uses=anodes);
            local dvf = detector_volumes([a], 0, pos_offset_on, trigger_offset_us) + { name: 'dg-dv-apa%d-0' % a.data.ident };
            local bs = bs_live_face(a.name, 0) + { name: 'dg-live-%s-0' % a.name };
            local csf = g.pnode({
                type: 'ClusterScopeFilter',
                name: 'dg-csf-%s-0' % a.name,
                data: { face_index: 0 },
            }, nin=1, nout=1);
            local ptb = g.pnode({
                type: 'PointTreeBuilding',
                name: 'dg-%s-0' % a.name,
                data: {
                    samplers: { '3d': wc.tn(bs) },
                    multiplicity: 1,
                    tags: ['live'],
                    datapath: 'pointtrees/%d/dg',
                    anode: wc.tn(a),
                    face: 0,
                    detector_volumes: wc.tn(dvf),
                },
            }, nin=1, nout=1, uses=[bs, dvf]);
            if truth == null then g.pipeline([src, csf, ptb], 'dg-face-%s-0' % a.name)
            else
                local cfo = g.pnode({
                    type: 'ClusterFanout',
                    name: 'dg-truth-cfo-%s-0' % a.name,
                    data: { multiplicity: 2 },
                }, nin=1, nout=2);
                local dsrc = g.pnode({
                    type: 'DepoFileSource',
                    name: 'dg-truth-depos-%s-0' % a.name,
                    data: { inname: truth.depos, scale: 1 },
                }, nin=0, nout=1);
                local tpl = truthlib.point_labeler('dg-%s-0' % a.name, a, 0, dvf,
                                                   speed=truth.speed, time_offset=truth.time_offset,
                                                   inpath='pointtrees/%d/dg/live', truth_table=truth.truth_table,
                                                   extra=truth.extra);
                g.intern(
                    innodes=[src],
                    centernodes=[csf, cfo, ptb, dsrc],
                    outnodes=[tpl],
                    edges=[
                        g.edge(src, csf, 0, 0),
                        g.edge(csf, cfo, 0, 0),
                        g.edge(cfo, ptb, 0, 0),
                        g.edge(ptb, tpl, 0, 0),
                        g.edge(cfo, tpl, 1, 1),
                        g.edge(dsrc, tpl, 0, 2),
                    ],
                    name='dg-face-%s-0' % a.name);
        local faces = [face(a) for a in anodes];
        local merge = g.pnode({
            type: 'PointTreeMerging',
            name: 'dg-merge',
            data: {
                multiplicity: n,
                inpath: 'pointtrees/%d/dg',
                outpath: 'pointtrees/%d/dg',
                tolerate_missing: true,
            },
        }, nin=n, nout=1);
        g.intern(
            innodes=faces,
            outnodes=[merge],
            edges=[g.edge(faces[i], merge, 0, i) for i in std.range(0, n - 1)],
        ),
    // Primitives the entry configuration needs to build the wclsTensorSetLabeler
    // node itself (it is no longer wired inside clus_all_apa).  All are the exact
    // objects the labeler used to receive, with the reality-correct pos_offset_on.
    pc_transforms(dv):: pctransforms(dv),
    // The corrected coordinate-array names the all-APA MABC uses for its Bee
    // (clustering_global): data ['x_t0cor','y_cor'/'y','z_cor'/'z'], sim
    // ['x_sce','y_sce','z_sce'].  The entry hands these to the labeler so the
    // tagger_stm/tgm/fc sets overlay clustering_global.
    bee_coords:: common_corr_coords(pos_offset_on, use_sce),
    sce_field_fwd:: sce_field_fwd,
    drift_speed:: drift_speed,
    time_offset:: time_offset,
    // FV box (spans both TPCs) for the labeler's particle-flow fiducial cut.
    fiducial_box()::
        local fvm = dvm(pos_offset_on).overall;
        {
            type: 'BoxFiducial',
            name: 'all-overall-fv',
            data: { bounds: {
                tail: { x: fvm.FV_xmin + fvm.FV_xmin_margin,
                        y: fvm.FV_ymin + fvm.FV_ymin_margin,
                        z: fvm.FV_zmin + fvm.FV_zmin_margin },
                head: { x: fvm.FV_xmax - fvm.FV_xmax_margin,
                        y: fvm.FV_ymax - fvm.FV_ymax_margin,
                        z: fvm.FV_zmax - fvm.FV_zmax_margin },
            } },
        },
}
