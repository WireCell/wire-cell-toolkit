// A wire-cell job simulating one anode from a depo file with simng (or gen).
//
//   wire-cell -A name=pdhd -A anodeid=3 -A input=depos.npz -A output=out.pkl \
//             -A strategy=dense test-simng.jsonnet
//
// strategy: "dense" or "block" (simng), or "gen" (OG gen nodes for comparison).
// simng output is an SPNG tensor set pickle; gen output is a frame file.

local wc = import "wirecell.jsonnet";
local pg = import "pgraph.jsonnet";
local omnimap = import "omni/all.jsonnet";
local io = import "fileio.jsonnet";
local simng = import "spng/simng.jsonnet";

function(name="pdhd", input="test/data/muon-depos.npz", output="test-simng.pkl",
         anodeid="3", strategy="dense", noise="yes", device="cpu", seed="1")
    local omni = omnimap[name];
    local anode = omni.anodes[std.parseInt(anodeid)];
    local control = {device: device, verbosity: 0};
    local source = io.depo_file_source(input);
    local body =
        if strategy == "gen"
        then pg.pipeline([omni.drift(anode, fluctuate=false), omni.signal(anode)]
                         + (if noise == "yes" then [omni.noise(anode)] else [])
                         + [omni.digitize(anode),
                            io.frame_file_sink(output)])
        else pg.pipeline([simng.sim(omni, anode, strategy=strategy, noise=(noise == "yes"),
                                    seed=std.parseInt(seed), control=control),
                          pg.pnode({
                              type: 'SPNGTensorSetPickleSink',
                              name: output,
                              data: { filename: output },
                          }, nin=1, nout=0)]);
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
