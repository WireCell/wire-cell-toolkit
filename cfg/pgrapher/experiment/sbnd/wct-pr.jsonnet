// STEP 2 of the SBND 2-step chain (ai-helper issue 33): pattern recognition,
// standalone (no art), re-runnable on the step-1 tar written by the LArSoft job
// wcls-img-clus-matching.jsonnet:
//
//   TensorFileSource(qlpctree.tar.gz) -> clus_pr MABC (sbnd-pr-stage.jsonnet) -> sink
//
// The PR MABC is built by the SAME definition the LArSoft 1-step chain uses
// (sbnd-pr-stage.jsonnet: pr() defaults = the SBND production operating point,
// the 15-visitor pipeline, the beam gate), so its compiled config equals the
// 1-step's clus_pr up to output file names.
//
//   wire-cell -l stdout -L debug -c pgrapher/experiment/sbnd/wct-pr.jsonnet \
//       --tla-str input=qlpctree.tar.gz --tla-str reality=data
//
// Multi-event: the tar holds every event of the step-1 lar job.  The per-event
// outputs (tracking-pr.root) go to output_dir/<evt_subdir>/ with evt_subdir a
// boost::format template of the set ident (the art event number), default
// 'pr_evt%1%' -- the writers create those directories themselves.  The tokens
// {run}, {subrun}, {event} (Clus::per_event_name) name it by the resolved RSE
// instead: 'pr_evt{run}_{subrun}_{event}' for a tar whose subruns' event
// numbers collide (the gen2 BNB multi-reco1 units).
// evt_subdir='' writes ./tracking-pr.root, correct only for a one-event tar.
// RSE: every MABC takes run/subrun/event from the set metadata stamped in step 1
// (rse_from_metadata; rse_from_ident is the fallback), exactly as in the 1-step.
// Bee: all events into one zip (bee_outname), layers named as in the 1-step's
// mabc.zip (clustering-pr, track_fit, shower_track, vertices, mc, tagger_*).
// Truth: on MC the step-1 truth_nu / truth_pf tables ride in the tar; the PR MABC
// publishes them and tracking-pr.root gets T_truth_nu / T_truth_pf.
function(input='qlpctree.tar.gz',
         output_dir='.',
         reality='data',
         evt_subdir='pr_evt%1%',
         enable_tracking_root=true,
         bee_outname='mabc-pr.zip',
         // '' => the terminal sink is a dump_mode no-op; a path => write the
         // post-PR point-cloud tree there.
         pr_tensor_outname='',
         // ai-helper issue 35: record every DL-vertex network call (exact input,
         // payload, decision, MC truth vertex) as T_dlvtx_call / T_dlvtx_cloud.
         dl_vtx_dump=false,
         // ai-helper issue 44: with dl_vtx_dump, also T_dlvtx_space -- the Bee
         // clustering-layer points of the clusters within 1 cm of a call's cloud
         // (Sne's r7_space input), once per event.  Default off.
         dl_vtx_dump_space=false,
         // ai-helper issue 35: TaggerCheckNeutrino keys merged over the production
         // operating point, for experiments, e.g. --tla-code 'pr_knobs={dl_vtx_dual_chain: false}'.
         pr_knobs={},
         // ai-helper issue 39: also write recTreeWireCell into every
         // pr_evt<E>/tracking-pr.root -- all its trees as ONE flat, CAF-style
         // entry, for merging into the flat CAF.  Default off.
         flat_tree=false,
         // ai-helper issue 41: the reco<->truth matching trees (T_truth_track,
         // T_overlap, T_match, T_pf) in every tracking-pr.root; MC only (they
         // need the step-1 labeler's truth_track table).  blob_truth adds
         // T_blob_truth (one row per blob).  Default off.
         truth_match=false,
         blob_truth=false,
         // Neutrino vertexing method (clus.jsonnet pr()): 'dv2_split_move' (default),
         // 'dv2_snap', 'dv2_split', or 'original' (the pre-DV2-MAX production chain),
         // e.g. --tla-str vertex_method=original.  dv2_bundle: the DV2-MAX model.
         vertex_method='dv2_split_move',
         dv2_bundle='dv2max/sbnd/aurora_space/bundle.json',
         // ai-helper issue 50: the effective (non-box) detector boundary for the
         // taggers (clus.jsonnet pr()).  Default ON: the intersection of the measured data
         // and MC surfaces + 1 cm (needs wire-cell-data sbnd/sbnd-effective-boundary-d50-v1.json).
         //   --tla-code curved_fv=false                    the box (byte-identical to before the knob)
         //   --tla-str curved_fv_profile=d50               the measured surface of the job's own reality
         //   --tla-str curved_fv_profile=flat              the flat walls = the box (plumbing test)
         // curved_fv_cushion / curved_fv_margin_y / curved_fv_margin_z: cm; null => the pr() default.
         // curved_fv_form: 'poly' (two PolyFiducial stacks, the default) or 'trianglemesh'
         //   (one closed triangle mesh, TriangleMeshFiducial), e.g. --tla-str curved_fv_form=trianglemesh
         curved_fv=true,
         curved_fv_profile='d50_intersect',
         curved_fv_cushion=null,
         curved_fv_margin_y=null,
         curved_fv_margin_z=null, curved_fv_form='poly')

local g = import 'pgraph.jsonnet';
local wc = import 'wirecell.jsonnet';
local tools_maker = import 'pgrapher/common/tools.jsonnet';
local params = import 'pgrapher/experiment/sbnd/simparams.jsonnet';
local tools_all = tools_maker(params);
local tools = tools_all {anodes: [tools_all.anodes[n] for n in [0, 1]]};

local clus = import 'pgrapher/experiment/sbnd/clus.jsonnet';
// event_from_ident is clus.jsonnet's required partner of evt_subdir (the per-event
// file names).  It never decides the RSE here: the step-1 metadata carries it, and
// MABC's precedence is metadata > ident > config.
local clus_maker = clus(output_dir=output_dir, rse_from_ident=true, rse_from_metadata=true,
                        event_from_ident=evt_subdir != '',
                        reality=reality, evt_subdir=evt_subdir);
local pr_stage = import 'pgrapher/experiment/sbnd/sbnd-pr-stage.jsonnet';

local source = g.pnode({
    type: 'TensorFileSource',
    name: 'ql_pctree',
    data: { inname: input, prefix: 'clustering_' },
}, nin=0, nout=1);

local bee = {
    type: 'BeeSink',
    name: 'mabc_pr',
    data: { outname: bee_outname, initial_index: 0 },
};

// tagger_bee: the tagger verdict Bee sets (tagger_stm/_tgm/_fc/_lm), which the
// 1-step's art-side labeler_tagger writes, come from TaggerBeeVisitor here.
local pr_node = pr_stage.node(clus_maker, tools.anodes, bee, enable_tracking_root, tagger_bee=true,
                              dl_vtx_dump=dl_vtx_dump, dl_vtx_dump_space=dl_vtx_dump_space, pr_knobs=pr_knobs, flat_tree=flat_tree,
                              truth_match=truth_match, blob_truth=blob_truth,
                              vertex_method=vertex_method, dv2_bundle=dv2_bundle,
                              curved_fv=curved_fv, curved_fv_profile=curved_fv_profile, curved_fv_cushion=curved_fv_cushion,
                              curved_fv_margin_y=curved_fv_margin_y, curved_fv_margin_z=curved_fv_margin_z,
                              curved_fv_form=curved_fv_form);

local sink = g.pnode({
    type: 'TensorFileSink',
    name: 'pr',
    data: {
        outname: if pr_tensor_outname == '' then 'trash-pr.tar.gz' else pr_tensor_outname,
        prefix: 'clustering_',
        dump_mode: pr_tensor_outname == '',
    },
}, nin=1, nout=0);

local graph = g.intern(
    innodes=[source],
    centernodes=[pr_node],
    outnodes=[sink],
    edges=[g.edge(source, pr_node, 0, 0), g.edge(pr_node, sink, 0, 0)],
);

local app = {
    type: 'Pgrapher',
    data: { edges: g.edges(graph) },
};

// WireCellRoot: the PR output visitors, the BDT scorers and SCEFieldTH3 (in the
// DetectorVolumes uses of clus.jsonnet, see wct-pr-perevt.jsonnet).
local cmdline = {
    type: 'wire-cell',
    data: {
        plugins: ['WireCellGen', 'WireCellPgraph', 'WireCellAux', 'WireCellSio',
                  'WireCellSigProc', 'WireCellImg', 'WireCellClus', 'WireCellRoot'],
        apps: ['Pgrapher'],
    },
};

// The Bee sink is named by the PR MABC (and TaggerBeeVisitor) but pr() does not list
// it in its uses -- in the 1-step chain the per-APA MABCs bring the shared sink in --
// so it is configured explicitly here, ahead of its users.
[cmdline, bee] + g.uses(graph) + [app]
