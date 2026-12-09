// Construct ROI related subgraphs including running dnnroi

local wc = import "wirecell.jsonnet";
local real_pg = import "pgraph.jsonnet";
local util = import "util.jsonnet";

function(control, pg)
{
    /// 3->1 overall, but returns an object with various sinks and one source
    /// that bracket a DNNROI-like ROI finding sugraph.
    ///
    /// It produces an object with attributes giving pnodes that need to be
    /// connected to inputs/output by the caller:
    ///
    /// - crossviews :: a 1 port sink accepting a crossviews image for the view
    ///
    /// - gauss :: a 1 port sink accepting "gauss" filtered full image for the
    /// view.  This is assumed to be at original sampling and not "rebinned".
    ///
    /// - dense :: a 1 port sink accepting "dense" full image which is typically
    /// loose LF filtered decon.  It must match what the forward model was
    /// trained with.  This is assumed to be at original sampling and not
    /// "rebinned".
    ///
    /// - signals :: a 1 port source producing final signals for the view.  This
    /// is a full image at original sampling and not "rebinned".
    ///
    /// Caller should connect the "sinks" and "source".
    ///
    /// Arguments
    /// @param name A name unique to the view.
    /// @param forward The configuration object for the DNNROI ITensorForward.
    /// @param mps A list of MPn types.
    /// @param rebin The downsample factor to apply prior to forward inference.
    /// @param scale The multiplicative scale applied to all inputs to DNNROI forward.
    ///
    /// The subgraph is very DNNROI specific and bakes in pre/post processing
    /// around the "forward" node.  It is assumed the source to be connected to
    /// rebaseline: null for the legacy SPNGReduce(mul) + SPNGRebaseliner
    /// (baseline anchored on the ROI edge samples), else an object like
    /// subgraphs.rebaseline_default for SPNGMaskRebaseliner (anchors outside
    /// the ROI).  rebaseline_enabled false gives gauss*roi, no rebaseline.
    dnnroi_subgraph(name, forward, mps=["mp2", "mp3"], rebin=4, scale=1.0/4000.0,
                    rebaseline=null, rebaseline_enabled=true)::
        local this_name = name;
        local nmps = std.length(mps);

        // 1->nmps.
        local ex = pg.pnode({
            type: 'SPNGCrossViewsExtract',
            name: this_name,
            data: {
                extraction: mps
            } + control
        }, nin=1, nout=nmps);

        /// 1->1 rebin the "dense" image
        local rebinner = pg.pnode({
            type: "SPNGRebinner",
            name: this_name+"_rebin",
            data: {
                norm: "interpolation",
                factor: rebin,
            } + control
        }, nin=1, nout=1);

        /// DNNROI traditionally scales all three images down by the arbitrary
        /// value of 4000.  This seems weird to do to "boolean" mp3/mp2 image
        /// but in reality DNNROI tasks OSP to define these images NOT as
        /// boolean but with pixel values 0 or 4000.  Instead of this silliness,
        /// we keep mp2/mp3 as boolean but we still must scale down the "dense"
        /// input by the magic 4000.
        local scaler = pg.pnode({
            type:'SPNGTransform',
            name: this_name+'_dnnroi_scale',
            data: {
                operations: [
                    { operation: "scale", scalar: scale },
                ],                
            } + control,
        }, nin=1, nout=1);

        /// nmps+1 -> 1
        /// Stack dense + mps.  An iport will be exposed to connect to "dense".
        /// FIXME: batching may be a problem.  dim:-3 stacks along the dimension
        /// prior to (chan,tick) which would make (nbatch, 3, nchan, ntick).
        /// But, what does DNNROI ingest expect?
        local stack = pg.pnode({
            type:'SPNGReduce',
            name: this_name+"_stack",
            data: {
                operation: "stack",
                dim: -3,
                multiplicity: nmps+1,
            } + control
        }, nin=nmps+1, nout=1);

        /// 1 -> 1.  DNNROI model requires (ntick,nchan) while WCT convention is
        /// (nchan,ntick) so we must bookend the forward with a transpose.
        local pre = pg.pnode({
            type: 'SPNGTransform',
            name: this_name+'_pre',
            data: {
                operations: [
                    { operation: "transpose", dims: [-2,-1] }
                ]
            } + control
        }, nin=1, nout=1);

        /// Do inference (eg, DNNROI) or other type of "forward"
        local fwd = pg.pnode({
            type: 'SPNGTensorForward',
            name: this_name,
            data: {
                forward: wc.tn(forward),
                nbatch: 1,
            } + control
        }, nin=1, nout=1, uses=[forward]);

        local post = pg.pnode({
            type: 'SPNGTransform',
            name: this_name+'_post',
            data: {
                operations: [
                    /// DNNROI traditionally works in (ntick,nchan) for last two
                    /// dims while WCT works in (nchan,ntick) so we must bookend
                    /// the forward with a transpose.
                    { operation: "transpose", dims: [-2,-1] },
                    // in principle could threshold here but see comments, next.

                    // We have to force nbatch=1 on TensorForward because DNNROI
                    // expects a batch dim.  But we don't actually want it on
                    // output so remove it now.  Also, DNNROI keeps the "feature
                    // dimension".
                    { operation: "squeeze", dims: [1, 0] },
                ],
            } + control
        }, nin=1, nout=1);

        // Convert DNNROI output to Boolean mask.  Note, this can be done in a
        // Transform but we break it out specific as we may want to
        // resample prior to threshold for more precision.
        // https://github.com/WireCell/spng/issues/32
        local thresh = pg.pnode({
            type: 'SPNGThreshold',
            name: this_name+'_roi',
            data: {
                nominal: 0.5,   // FIXME: a study is needed to best set this
                tag: "roi",
                datapath_format: "/traces/Threshold/" + this_name+'_roi'
            } + control
        }, nin=1, nout=1);
        // We use rebinner following threshold.  However, we may want to reverse
        // the order in which case we would use resample instead.  
        local unbinner = pg.pnode({
            type: "SPNGRebinner",
            name: this_name+"_unbin",
            data: {
                norm: "maximum",
                factor: -rebin,     // FIXME: must match upstream resampler.
                tag: "roi",
                datapath_format: "/traces/Rebinner/" + this_name+'_unbin'
            } + control
        }, nin=1, nout=1);
        // ApplyROI: gauss (iport 0) + roi (iport 1) in, signals out.
        local apply = $.apply_roi(this_name, rebaseline, rebaseline_enabled);
        local pipe = pg.pipeline([rebinner, scaler, stack, pre, fwd, post, thresh, unbinner]);
        {
            /// This pnode will hold all the nodes we made here, exposing only
            /// the final output.
            signals: pg.intern(centernodes=[pipe], outnodes=[apply],
                               edges=[pg.edge(pipe, apply, 0, 1)]),

            /// A "sink" pnode that exposes the iport of the extract node.  This
            /// connects to stack, avoiding iport[0] which will have the input
            /// rebin connected below.
            crossviews: pg.intern(centernodes=[ex, stack],
                                  iports=[ex.iports[0]],
                                  edges=[
                                      pg.edge(ex, stack, mpind, mpind+1)
                                      for mpind in wc.iota(nmps)
                                  ]),

            /// A "sink" pnode that exposes the iport of the apply ROI multiply that was left open.
            gauss: pg.intern(iports=[apply.iports[0]]),

            /// A "sink" pnode that exposes the  0th iport of the stack op.
            dense: pg.intern(innodes=[rebinner],
                             centernodes=[scaler, stack],
                             edges=[
                                 pg.edge(rebinner, scaler),
                                 pg.edge(scaler, stack)
                             ]),
            // The other top-level attributes work together.  If you need
            // individual nodes, they are under this attribute
            nodes: {
                extract:ex,
                rebinner:rebinner, scaler:scaler, stack:stack, // prep
                pre:pre, fwd:fwd, post:post,                   // dnnroi
                thresh:thresh, unbinner:unbinner, apply:apply // apply
            }
        },
    
    /// A 1-port source of signal tensors.
    ///
    /// This constructs inputs to forward_subgraph().
    ///
    /// The first three objects are assumed to be 1-node sources.
    ///
    /// For views that get ROIs with simple thresholds see connect_threshold().
    ///
    /// The name must be unique to the view.
    ///
    /// Note, the input "sources" are not exposed in the returned pnode as
    /// innodes.  Typically, they do actually have their own inputs and it is
    /// assumed the caller connects them in some way.
    connect_dnnroi(name, forward,
                    crossviews, gauss, dense, forward,
                    mps=["mp2", "mp3"], rebaseline=null, rebaseline_enabled=true)::
        local guts = $.dnnroi_subgraph(name, forward, mps=mps, rebaseline=rebaseline,
                                       rebaseline_enabled=rebaseline_enabled);
        pg.intern(centernodes=[crossviews, dense, gauss,
                               guts.crossviews, guts.dense, guts.gauss],
                  outnodes=[guts.signals],
                  edges=[
                      pg.edge(crossviews, guts.crossviews),
                      pg.edge(gauss,      guts.gauss),
                      pg.edge(dense,      guts.dense),
                  ]),
        

    /// A 1-port source of signal tensors.
    ///
    /// This connects inputs to a Rebaseline.
    ///
    /// For connection using a DNNROI-like "forward", see connect_forward().
    ///
    /// Name must be unique to the view.
    connect_threshold(name, threshold, gauss, rebaseline=null, rebaseline_enabled=true)::
        // gauss+roi in, signals out.  this provides the oport.
        local apply = $.apply_roi(name, rebaseline, rebaseline_enabled);
        pg.intern(centernodes=[threshold, gauss],
                  outnodes=[apply],
                  edges=[
                      pg.edge(gauss,     apply, 0, 0),
                      pg.edge(threshold, apply, 0, 1),
                  ]),

    /// A 2->1 pnode applying an ROI mask: waveform on iport 0, mask on iport
    /// 1, signal out.  See dnnroi_subgraph() for rebaseline and
    /// rebaseline_enabled.
    apply_roi(name, rebaseline=null, rebaseline_enabled=true)::
        if rebaseline == null then
            local mul = pg.pnode({
                type: 'SPNGReduce',
                name: name,
                data: {
                    operation: 'mul',
                } + control,
            }, nin=2, nout=1);
            if ! rebaseline_enabled then mul
            else
                local rbl = pg.pnode({
                    type: 'SPNGRebaseliner',
                    name: name,
                    data: {
                        tag: "signal",
                        datapath_format: "/traces/Rebaseliner/" + name
                    } + control
                }, nin=1, nout=1);
                pg.intern(innodes=[mul], outnodes=[rbl], edges=[pg.edge(mul, rbl)])
        else
            pg.pnode({
                type: 'SPNGMaskRebaseliner',
                name: name,
                data: {
                    anchor_pad: rebaseline.anchor_pad,
                    anchor_width: rebaseline.anchor_width,
                    min_roi_size: rebaseline.min_roi_size,
                    keep_pad: rebaseline.keep_pad,
                    remove_negative: rebaseline.remove_negative,
                    enabled: rebaseline_enabled,
                    tag: "signal",
                    datapath_format: "/traces/MaskRebaseliner/" + name,
                } + control
            }, nin=2, nout=1),
}
