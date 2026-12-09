// A wire-cell job simulating one anode from a depo file with simng (or gen).
//
//   wire-cell -A name=pdhd -A anodeid=3 -A input=depos.npz -A output=out.pkl \
//             -A strategy=dense test-simng.jsonnet
//
// strategy: "dense" or "block" (simng), "splat" (simng truth frame), or "gen"
// (OG gen nodes for comparison).
// fluctuate: "yes" applies charge fluctuation in drift (and gen's DepoTransform).
// recycle: "yes" uses recycled normals for simng noise (as gen), "no" fresh ones.
// anodeid: one anode index, a comma list ("0,1,2,3") or "all".  With more
// than one anode, simng "dense" runs all anodes in one tensor set with
// batched convolution (simng.batched_sim) and gen fans out per anode; either
// writes one frame holding all anodes.
// nbatch: (anode, face) members per batched DFT for the multi-anode dense
// path (0: one at a time).  dftshape: "snap", "plane" or "auto"
// (plane on GPU, snap on CPU) DFT sizes for dense convolution.
// gen output is a frame file.  simng output is an SPNG tensor set pickle if
// output ends in .pkl, else (via SPNGSimFrame + SPNGTdmToFrame) a frame file
// with the same layout as gen's.

local wc = import "wirecell.jsonnet";
local pg = import "pgraph.jsonnet";
local omnimap = import "omni/all.jsonnet";
local io = import "fileio.jsonnet";
local simng = import "spng/simng.jsonnet";

function(name="pdhd", input="test/data/muon-depos.npz", output="test-simng.pkl",
         anodeid="3", strategy="dense", noise="yes", device="cpu", seed="1",
         fluctuate="no", recycle="yes", nbatch="0", dftshape="auto")
    local omni = omnimap[name];
    local anodes = if anodeid == "all" then omni.anodes
                   else [omni.anodes[std.parseInt(a)] for a in std.split(anodeid, ",")];
    local anode = anodes[0];
    local multi = std.length(anodes) > 1;
    local control = {device: device, verbosity: 0};
    local source = io.depo_file_source(input);
    // omni.signal() with DepoTransform's charge fluctuation under our control
    // (omni hard-codes fluctuate: true).
    local gen_signal(anode, fluct) =
        local binning = omni.binning.sim;
        local pirs = omni.pirs(anode, binning);
        pg.pnode({
            type: 'DepoTransform',
            name: anode.name,
            data: {
                rng: wc.tn(omni.random),
                dft: wc.tn(omni.dft),
                anode: wc.tn(anode),
                pirs: [wc.tn(p) for p in pirs],
                fluctuate: fluct,
                drift_speed: omni.lar.drift_speed,
                first_frame_number: 0,
                readout_time: binning.spacing * binning.number,
                start_time: binning.start,
                tick: binning.spacing,
                nsigma: 3,
            },
        }, nin=1, nout=1, uses=pirs + [anode, omni.random, omni.dft]);
    local gen_one(anode) =
        pg.pipeline([omni.drift(anode, fluctuate=(fluctuate == "yes")),
                     gen_signal(anode, fluctuate == "yes"),
                     pg.pnode({
                         type: 'Reframer',
                         name: anode.name,
                         data: {
                             anode: wc.tn(anode),
                             tags: [],
                             fill: 0.0,
                             tbin: 0,
                             toffset: 0,
                             nticks: omni.binning.sim.number,
                         },
                     }, nin=1, nout=1, uses=[anode])]
                    + (if noise == "yes" then [omni.noise(anode)] else [])
                    + [omni.digitize(anode)]);
    local body =
        if multi && strategy == "gen"
        then pg.pipeline([pg.fan.pipe('DepoSetFanout', [gen_one(a) for a in anodes],
                                      'FrameFanin', "gen-anodes"),
                          io.frame_file_sink(output)])
        else if multi && strategy == "dense"
        then pg.pipeline([simng.batched_sim(omni, anodes, nbatch=std.parseInt(nbatch), dft_shape=dftshape,
                                            noise=(noise == "yes"),
                                            seed=std.parseInt(seed), fluctuate=(fluctuate == "yes"),
                                            recycle=(recycle == "yes"), control=control),
                          simng.batched_to_frame(anodes, control=control),
                          io.frame_file_sink(output)])
        else if multi
        then error "multiple anodes need strategy dense or gen"
        else if strategy == "gen"
        then pg.pipeline([omni.drift(anode, fluctuate=(fluctuate == "yes")),
                          gen_signal(anode, fluctuate == "yes"),
                          // fill all channels, as detector sim jobs do
                          pg.pnode({
                              type: 'Reframer',
                              name: anode.name,
                              data: {
                                  anode: wc.tn(anode),
                                  tags: [],
                                  fill: 0.0,
                                  tbin: 0,
                                  toffset: 0,
                                  nticks: omni.binning.sim.number,
                              },
                          }, nin=1, nout=1, uses=[anode])]
                         + (if noise == "yes" then [omni.noise(anode)] else [])
                         + [omni.digitize(anode),
                            io.frame_file_sink(output)])
        else if strategy == "splat"
        then pg.pipeline([simng.truth(omni, anode, seed=std.parseInt(seed),
                                      fluctuate=(fluctuate == "yes"), control=control),
                          io.frame_file_sink(output)])
        else pg.pipeline([simng.sim(omni, anode, strategy=strategy, noise=(noise == "yes"),
                                    seed=std.parseInt(seed), fluctuate=(fluctuate == "yes"),
                                    recycle=(recycle == "yes"),
                                    control=control)]
                         + (if std.endsWith(output, ".pkl")
                            then [pg.pnode({
                                type: 'SPNGTensorSetPickleSink',
                                name: output,
                                data: { filename: output },
                            }, nin=1, nout=0)]
                            else [simng.to_frame(anode, control=control),
                                  io.frame_file_sink(output)]));
    local graph = pg.pipeline([source, body]);
    local app = {
        type: 'Pgrapher',
        data: { edges: pg.edges(graph) },
    };
    local plugins = ["WireCellSio", "WireCellAux", "WireCellGen", "WireCellSigProc",
                     "WireCellPgraph", "WireCellSpng"];
    local cmdline = {
        type: "wire-cell",
        data: { plugins: plugins, apps: ["Pgrapher"] },
    };
    [cmdline] + pg.uses(graph) + [app]
