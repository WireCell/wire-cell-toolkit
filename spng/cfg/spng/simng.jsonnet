// simng: node factory and subgraph functions for the SPNG libtorch simulation.
//
// See spng/docs/simng.org.  Detector parameters come from an "omni" object
// (cfg/omni.jsonnet API), so these work for any detector with an omni.
//
// Node factory functions return one pnode.  Subgraph functions assemble
// pipelines.  All simng nodes pass through tensors they do not consume, so a
// whole anode may be simulated by a single linear pipeline.
//
// The "control" object may supply "device" and "verbosity".

local wc = import "wirecell.jsonnet";
local pg = import "pgraph.jsonnet";

local ctl(control) = wc.object_with(control, ["verbosity", "device"]);

// The faces of an anode that are sensitive, as [index, ...].
local sensitive_faces(anode) =
    [i for i in std.range(0, std.length(anode.data.faces)-1)
     if std.type(anode.data.faces[i]) != "null"];

local readout(binning) = binning.spacing * binning.number;

{
    /// IDepoSet -> tensor set with a "depos" tensor.
    depos_to_tdm(name="", control={})::
        pg.pnode({
            type: 'SPNGDepoSetToTdm',
            name: name,
            data: ctl(control),
        }, nin=1, nout=1),

    /// Drift depos/segments to the response planes of all omni volumes.
    drifter(omni, name="", fluctuate=true, time_offset=0.0, seed=-1, control={})::
        pg.pnode({
            type: 'SPNGSimDrifter',
            name: name,
            data: {
                DL: omni.lar.DL,
                DT: omni.lar.DT,
                lifetime: omni.lar.lifetime,
                drift_speed: omni.lar.drift_speed,
                fluctuate: fluctuate,
                time_offset: time_offset,
                seed: seed,
                xregions: std.set(std.prune(std.flattenArrays([v.faces for v in omni.volumes])),
                                  std.toString),
            } + ctl(control),
        }, nin=1, nout=1),

    /// Dense, gen-exact charge grid of one plane.
    charge(omni, anode, face, plane, binning=omni.binning.sim,
           fluctuate=false, batch_size=0, control={})::
        pg.pnode({
            type: 'SPNGSimCharge',
            name: '%s-f%d-p%d' % [anode.name, face, plane],
            data: {
                anode: wc.tn(anode),
                face: face,
                plane: plane,
                tick: binning.spacing,
                start_time: binning.start,
                readout_time: readout(binning),
                drift_speed: omni.lar.drift_speed,
                nsigma: 3,
                fluctuate: fluctuate,
                batch_size: batch_size,
            } + ctl(control),
        }, nin=1, nout=1, uses=[anode]),

    /// Dense laced convolution of one plane's charge to traces.
    convolve(omni, anode, face, plane, binning=omni.binning.sim, control={})::
        local res = omni.responses(anode, "sim", binning);
        pg.pnode({
            type: 'SPNGSimConvolve',
            name: '%s-f%d-p%d' % [anode.name, face, plane],
            data: {
                anode: wc.tn(anode),
                face: face,
                plane: plane,
                field_response: wc.tn(res.fr[0]),
                short_responses: [wc.tn(er) for er in res.er],
                overall_short_padding: 200 * wc.us,
                long_responses: [wc.tn(rc) for rc in res.rc],
                long_padding: 1.5 * wc.ms,
                tick: binning.spacing,
            } + ctl(control),
        }, nin=1, nout=1, uses=[anode] + res.fr + res.er + res.rc),

    /// Block-sparse charge of one plane from depos or segments.
    block_charge(omni, anode, face, plane, binning=omni.binning.sim,
                 chunk=[2, 256], batch_size=0, control={})::
        pg.pnode({
            type: 'SPNGSimBlockCharge',
            name: '%s-f%d-p%d' % [anode.name, face, plane],
            data: {
                geometry: "plane",
                anode: wc.tn(anode),
                face: face,
                plane: plane,
                tick: binning.spacing,
                start_time: binning.start,
                readout_time: readout(binning),
                drift_speed: omni.lar.drift_speed,
                chunk: chunk,
                batch_size: batch_size,
            } + ctl(control),
        }, nin=1, nout=1, uses=[anode]),

    /// Laced block convolution of one plane.
    block_convolve(omni, anode, face, plane, binning=omni.binning.sim,
                   batch_size=0, control={})::
        local res = omni.responses(anode, "sim", binning);
        pg.pnode({
            type: 'SPNGSimBlockConvolve',
            name: '%s-f%d-p%d' % [anode.name, face, plane],
            data: {
                geometry: "plane",
                field_response: wc.tn(res.fr[0]),
                plane: plane,
                anode: anode.data.ident,
                face: face,
                short_responses: [wc.tn(er) for er in res.er],
                overall_short_padding: 200 * wc.us,
                tick: binning.spacing,
                batch_size: batch_size,
            } + ctl(control),
        }, nin=1, nout=1, uses=res.fr + res.er),

    /// Plane signal block to per-channel traces, with the long (RC)
    /// electronics responses applied.
    block_to_traces(omni, anode, face, plane, binning=omni.binning.sim, control={})::
        local res = omni.responses(anode, "sim", binning);
        pg.pnode({
            type: 'SPNGSimBlockToTraces',
            name: '%s-f%d-p%d' % [anode.name, face, plane],
            data: {
                anode: wc.tn(anode),
                face: face,
                plane: plane,
                long_responses: [wc.tn(rc) for rc in res.rc],
                long_padding: 1.5 * wc.ms,
                tick: binning.spacing,
            } + ctl(control),
        }, nin=1, nout=1, uses=[anode] + res.rc),

    /// Incoherent noise from the omni's EmpiricalNoiseModel spectra.
    noise(omni, anode, binning=omni.binning.sim, recycle=true, seed=-1, control={})::
        local model = {
            type: 'EmpiricalNoiseModel',
            name: anode.name,
            data: {
                anode: wc.tn(anode),
                dft: wc.tn(omni.dft),
                chanstat: "",
                spectra_file: omni.detdata.noise,
                nsamples: binning.number,
                period: binning.spacing,
                wire_length_scale: 1.0 * wc.cm,
            },
            uses: [anode, omni.dft],
        };
        pg.pnode({
            type: 'SPNGSimNoise',
            name: anode.name,
            data: {
                mode: "incoherent",
                models: [wc.tn(model)],
                nsamples: binning.number,
                recycle: recycle,
                seed: seed,
            } + ctl(control),
        }, nin=1, nout=1, uses=[model]),

    /// Digitize with the omni's ADC parameters.
    digitizer(omni, name="", control={})::
        pg.pnode({
            type: 'SPNGSimDigitizer',
            name: name,
            data: {
                resolution: omni.adc.resolution,
                gain: omni.adc.gain,
                fullscale: omni.adc.fullscale,
                baselines: omni.adc.baselines,
            } + ctl(control),
        }, nin=1, nout=1),

    /// Sum the per-face "signal" traces of each plane of an anode into
    /// per-channel traces (wrapped channels span both faces).  Must precede
    /// noise and digitization.
    merge_faces(anode, control={})::
        pg.pnode({
            type: 'SPNGSimMergeFaces',
            name: anode.name,
            data: ctl(control),
        }, nin=1, nout=1),

    /// Add the TDM "frame" tensor (ident, time, period taken from the
    /// "traces" of the given tag) needed by SPNGTdmToFrame.
    frame(name="", tag="adc", control={})::
        pg.pnode({
            type: 'SPNGSimFrame',
            name: name,
            data: { tag: tag } + ctl(control),
        }, nin=1, nout=1),

    /// Convert simng "traces" of one anode (and their "chids") to an IFrame
    /// whose traces carry frame tag "outtag" ("" for untagged traces, as
    /// gen's Digitizer makes).
    to_frame(anode, tag="adc", outtag="", control={})::
        pg.pipeline([
            $.frame(anode.name, tag, control),
            pg.pnode({
                type: 'SPNGTdmToFrame',
                name: anode.name,
                data: {
                    frame: { datatype: "frame" },
                    tagged_traces: [{
                        tag: outtag,
                        traces: { datatype: "traces", tag: tag, anode: anode.data.ident },
                        chids: { datatype: "chids", anode: anode.data.ident },
                    }],
                } + ctl(control),
            }, nin=1, nout=1)], "simng-to-frame-" + anode.name),

    /// Signal (no noise) of all planes of all sensitive faces of an anode,
    /// ending with per-plane, per-channel traces (face-merged).
    /// strategy: "dense" (gen-exact) or "block" (block sparse).
    signal(omni, anode, binning=omni.binning.sim, strategy="dense", control={})::
        local planes = [[f, p] for f in sensitive_faces(anode) for p in [0, 1, 2]];
        local one(fp) =
            if strategy == "dense"
            then [$.charge(omni, anode, fp[0], fp[1], binning, control=control),
                  $.convolve(omni, anode, fp[0], fp[1], binning, control=control)]
            else [$.block_charge(omni, anode, fp[0], fp[1], binning, control=control),
                  $.block_convolve(omni, anode, fp[0], fp[1], binning, control=control),
                  $.block_to_traces(omni, anode, fp[0], fp[1], binning, control=control)];
        pg.pipeline(std.flattenArrays([one(fp) for fp in planes])
                    + [$.merge_faces(anode, control)],
                    "simng-signal-" + anode.name),

    /// Full simulation of one anode from an IDepoSet: depos -> TDM -> drift
    /// -> signal -> (noise) -> (digitize).
    sim(omni, anode, binning=omni.binning.sim, strategy="dense",
        noise=true, digitize=true, seed=-1, fluctuate=true, control={})::
        pg.pipeline([$.depos_to_tdm(anode.name, control),
                     $.drifter(omni, anode.name, fluctuate=fluctuate, seed=seed, control=control),
                     $.signal(omni, anode, binning, strategy, control)]
                    + (if noise then [$.noise(omni, anode, binning, seed=seed, control=control)] else [])
                    + (if digitize then [$.digitizer(omni, anode.name, control)] else []),
                    "simng-" + anode.name),
}
