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

// SPNGSimConvolve dft_shape for null ("auto"): whole-plane DFT sizes on a
// GPU (one cuFFT plan and kernel spectrum; plan creation dominates small
// events), snapped sizes on a CPU (less work for small events).
local auto_shape(shape, control) =
    if std.type(shape) != "null" && shape != "auto" then shape
    else local dev = wc.get(control, "device", "cpu");
    if std.startsWith(dev, "gpu") || std.startsWith(dev, "cuda") then "plane" else "snap";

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
    /// dft_shape: "snap", "plane" or null for the device default.
    ///
    /// Batching: "members" lists the [anode, face] pairs this one node
    /// convolves (default: just [anode, face]); they must share anode's
    /// response.  Up to "nbatch" members are stacked along a batch
    /// dimension per DFT (0: one at a time).  See batched_signal().
    convolve(omni, anode, face, plane, binning=omni.binning.sim, control={},
             members=[], nbatch=0, dft_shape=null, name=null)::
        local res = omni.responses(anode, "sim", binning);
        local mems = if std.length(members) == 0 then [[anode, face]] else members;
        pg.pnode({
            type: 'SPNGSimConvolve',
            name: if std.type(name) == "null" then '%s-f%d-p%d' % [anode.name, face, plane] else name,
            data: {
                anode: wc.tn(anode),
                face: face,
                plane: plane,
                members: [{anode: wc.tn(m[0]), face: m[1]} for m in mems],
                nbatch: nbatch,
                dft_shape: auto_shape(dft_shape, control),
                field_response: wc.tn(res.fr[0]),
                short_responses: [wc.tn(er) for er in res.er],
                overall_short_padding: 200 * wc.us,
                long_responses: [wc.tn(rc) for rc in res.rc],
                long_padding: 1.5 * wc.ms,
                tick: binning.spacing,
            } + ctl(control),
        }, nin=1, nout=1, uses=std.set([m[0] for m in mems] + [anode], function(a) a.name)
                                + res.fr + res.er + res.rc),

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
                anode: anode.data.ident,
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
    merge_faces(anode, tag="signal", control={})::
        pg.pnode({
            type: 'SPNGSimMergeFaces',
            name: anode.name + "-" + tag,
            data: { tag: tag } + ctl(control),
        }, nin=1, nout=1),

    /// "True signal" splat of one plane (the DepoFluxSplat analog): drifted
    /// depos binned with Gaussian extent and no response.  smear_long is in
    /// ticks, smear_tran in pitches.
    splat(omni, anode, face, plane, binning=omni.binning.sim,
          smear_long=0.0, smear_tran=0.0, control={})::
        local res = omni.responses(anode, "sim", binning);
        pg.pnode({
            type: 'SPNGSimSplat',
            name: '%s-f%d-p%d' % [anode.name, face, plane],
            data: {
                anode: wc.tn(anode),
                face: face,
                plane: plane,
                field_response: wc.tn(res.fr[0]),
                tick: binning.spacing,
                window_start: binning.start,
                window_duration: readout(binning),
                nsigma: 3,
                smear_long: smear_long,
                smear_tran: smear_tran,
            } + ctl(control),
        }, nin=1, nout=1, uses=[anode] + res.fr),

    /// Splat of all planes of an anode, face-merged, as an IFrame with
    /// untagged traces: depos -> TDM -> drift -> splat -> frame.
    truth(omni, anode, binning=omni.binning.sim, smear_long=0.0, smear_tran=0.0,
          seed=-1, fluctuate=true, control={})::
        local planes = [[f, p] for f in sensitive_faces(anode) for p in [0, 1, 2]];
        pg.pipeline([$.depos_to_tdm(anode.name + "-truth", control),
                     $.drifter(omni, anode.name + "-truth", fluctuate=fluctuate, seed=seed, control=control)]
                    + [$.splat(omni, anode, fp[0], fp[1], binning, smear_long, smear_tran, control)
                       for fp in planes]
                    + [$.merge_faces(anode, "splat", control),
                       $.to_frame(anode, tag="splat", control=control)],
                    "simng-truth-" + anode.name),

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
            $.frame(anode.name + "-" + tag, tag, control),
            pg.pnode({
                type: 'SPNGTdmToFrame',
                name: anode.name + "-" + tag,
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
                    + [$.merge_faces(anode, "signal", control)],
                    "simng-signal-" + anode.name),

    /// Full simulation of one anode from an IDepoSet: depos -> TDM -> drift
    /// -> signal -> (noise) -> (digitize).
    sim(omni, anode, binning=omni.binning.sim, strategy="dense",
        noise=true, digitize=true, seed=-1, fluctuate=true, recycle=true, control={})::
        pg.pipeline([$.depos_to_tdm(anode.name, control),
                     $.drifter(omni, anode.name, fluctuate=fluctuate, seed=seed, control=control),
                     $.signal(omni, anode, binning, strategy, control)]
                    + (if noise then [$.noise(omni, anode, binning, recycle=recycle, seed=seed, control=control)] else [])
                    + (if digitize then [$.digitizer(omni, anode.name, control)] else []),
                    "simng-" + anode.name),

    /// Group anodes by the identity of their "sim" responses, as a list of
    /// lists of anodes (in input order of first appearance).  Anodes of one
    /// group may share a batched convolution.
    response_groups(omni, anodes, binning=omni.binning.sim)::
        local key(a) = std.manifestJsonEx(omni.responses(a, "sim", binning), "");
        local keys = std.uniq(std.sort([key(a) for a in anodes]));
        local firsts = std.sort([std.find(k, [key(a) for a in anodes])[0] for k in keys]);
        [[a for a in anodes if key(a) == key(anodes[i])] for i in firsts],

    /// Signal of all planes of all sensitive faces of several anodes (one
    /// tensor set), with batched dense convolution: per response group
    /// and plane, one SPNGSimConvolve whose members are all the group's
    /// (anode, face) pairs, nbatch of them per DFT.  nbatch=0 (or 1)
    /// gives one convolution per (anode, face, plane), as signal().
    /// Ends face-merged, per anode and plane.
    /// dft_shape: "snap", "plane" (see SPNGSimConvolve) or null for the
    /// device's default (plane on GPU, snap on CPU).
    batched_signal(omni, anodes, binning=omni.binning.sim, nbatch=0, dft_shape=null, control={})::
        local charges = [$.charge(omni, a, f, p, binning, control=control)
                         for a in anodes for f in sensitive_faces(a) for p in [0, 1, 2]];
        local groups = $.response_groups(omni, anodes, binning);
        local convs = [
            local g = groups[gi];
            local mems = [[a, f] for a in g for f in sensitive_faces(a)];
            $.convolve(omni, g[0], mems[0][1], p, binning, control,
                       members=mems, nbatch=nbatch, dft_shape=dft_shape,
                       name='%s-g%d-p%d-b%d' % [g[0].name, gi, p, nbatch])
            for gi in std.range(0, std.length(groups) - 1) for p in [0, 1, 2]];
        pg.pipeline(charges + convs + [$.merge_faces(anodes[0], "signal", control)],
                    "simng-batched-signal"),

    /// Full simulation of several anodes in one tensor set with batched
    /// dense convolution (see batched_signal()), noise per anode.
    batched_sim(omni, anodes, binning=omni.binning.sim, nbatch=0, dft_shape=null,
                noise=true, digitize=true, seed=-1, fluctuate=true, recycle=true, control={})::
        pg.pipeline([$.depos_to_tdm("batched", control),
                     $.drifter(omni, "batched", fluctuate=fluctuate, seed=seed, control=control),
                     $.batched_signal(omni, anodes, binning, nbatch, dft_shape, control)]
                    + (if noise then [$.noise(omni, a, binning, recycle=recycle,
                                              seed=(if seed < 0 then seed else 100 * seed + a.data.ident),
                                              control=control)
                                      for a in anodes] else [])
                    + (if digitize then [$.digitizer(omni, "batched", control)] else []),
                    "simng-batched"),

    /// One IFrame holding the traces of several anodes from one tensor set
    /// (per anode to_frame(), then a FrameFanin).
    batched_to_frame(anodes, tag="adc", outtag="", control={})::
        pg.fan.pipe('SPNGFanoutTensorSets',
                    [$.to_frame(a, tag, outtag, control) for a in anodes],
                    'FrameFanin', "simng-batched-to-frame-" + tag),
}
