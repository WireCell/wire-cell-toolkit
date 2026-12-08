/** @file SimBlockCharge.cxx
    @brief See SimBlockCharge.h.
 */
#include "WireCellSpng/SimBlockCharge.h"
#include "WireCellSpng/SimTools.h"
#include "WireCellSpng/Sim/Raster.h"
#include "WireCellSpng/Sim/Segment.h"
#include "WireCellSpng/Sim/Block.h"
#include "WireCellSpng/TdmTools.h"
#include "WireCellSpng/Util.h"
#include "WireCellUtil/NamedFactory.h"

WIRECELL_FACTORY(SPNGSimBlockCharge,
                 WireCell::SPNG::SimBlockCharge,
                 WireCell::SPNG::ITorchTensorSetFilter,
                 WireCell::IConfigurable,
                 WireCell::INamed);

using namespace WireCell::HanaJsonCPP;
using torch::indexing::Slice;

namespace WireCell::SPNG {

    SimBlockCharge::SimBlockCharge() : TorchFunctionNode("SimBlockCharge")
    {
        register_input("depos", "");
    }

    WireCell::Configuration SimBlockCharge::default_configuration() const
    {
        auto cfg = TorchFunctionNode::default_configuration();
        update(cfg, to_json(m_cfg));
        return cfg;
    }

    void SimBlockCharge::configure(const WireCell::Configuration& cfg)
    {
        TorchFunctionNode::configure(cfg);
        from_json(m_cfg, cfg);
        m_nticks = (int64_t)(m_cfg.readout_time / m_cfg.tick);
        m_tick = m_cfg.readout_time / m_nticks;
        const bool plane = m_cfg.geometry == "plane";
        if (!plane && m_cfg.geometry != "pixel") {
            raise<ValueError>("SimBlockCharge: unknown geometry \"%s\"", m_cfg.geometry);
        }
        const size_t D = plane ? 2 : 3;
        if (m_cfg.chunk.size() != D) {
            raise<ValueError>("SimBlockCharge: chunk needs %d values", D);
        }
        if (plane) {
            auto anode = Factory::find_tn<IAnodePlane>(m_cfg.anode);
            m_anode_ident = anode->ident();
            m_face = SimTools::find_face(anode, m_cfg.face);
            m_geom = SimTools::plane_geom(SimTools::find_plane(m_face, m_cfg.plane));
            m_nimp = m_cfg.nimp > 0 ? m_cfg.nimp : m_geom.nimp;
        }
        else {
            if (m_cfg.pixel_origin.size() != 2 || m_cfg.pixel_pitch.size() != 2) {
                raise<ValueError>("SimBlockCharge: pixel origin/pitch need 2 values");
            }
            m_nimp = m_cfg.nimp > 0 ? m_cfg.nimp : 10;
        }
    }

    TensorIndex SimBlockCharge::transform_tensors(TensorIndex ti) const
    {
        TensorIndex out;
        auto ins = SimTools::select_inputs(ti, input_datapath("depos"), {"depos", "segments"});
        if (ins.empty()) {
            log->warn("call={} no depos or segments tensor", get_count());
            return out;
        }
        const bool plane = m_cfg.geometry == "plane";
        const int64_t D = plane ? 2 : 3;
        std::vector<double> origin, spacing, nsigma(D, m_cfg.nsigma);
        std::vector<int64_t> steps, chunk;
        Configuration axes = Json::arrayValue;
        if (plane) {
            origin = {m_geom.pmin, m_cfg.start_time};
            spacing = {m_geom.pitch / m_nimp, m_tick};
            steps = {m_nimp};
            chunk = {m_cfg.chunk[0] * m_nimp, m_cfg.chunk[1]};
            axes.append("pitch");
        }
        else {
            origin = {m_cfg.pixel_origin[0], m_cfg.pixel_origin[1], m_cfg.start_time};
            spacing = {m_cfg.pixel_pitch[0] / m_nimp, m_cfg.pixel_pitch[1] / m_nimp, m_tick};
            steps = {m_nimp, m_nimp};
            chunk = {m_cfg.chunk[0] * m_nimp, m_cfg.chunk[1] * m_nimp, m_cfg.chunk[2]};
            axes.append("y");
            axes.append("z");
        }
        axes.append("time");
        std::vector<int> npts(m_cfg.npoints.begin(), m_cfg.npoints.end());
        npts.resize(D, 2);

        auto in = ins[0];
        const bool segs = in->metadata()["datatype"].asString() == "segments";
        auto all = in->tensor().to(torch::kFloat64);

        // Spatial coordinates of a set of positions (N,3).
        auto spatial = [&](const torch::Tensor& pos) {
            if (plane) {
                return Sim::pitch_coordinate(pos, m_geom).unsqueeze(1);
            }
            return pos.index({Slice(), Slice(1, 3)});
        };

        if (plane) {
            const int64_t c0 = segs ? Sim::SegCol::x0 : Sim::DepoCol::x;
            auto keep = SimTools::sensitive_mask(all.index({Slice(), Slice(c0, c0 + 3)}), m_face);
            all = all.index({keep});
        }
        const int64_t N = all.size(0);
        const int64_t bs = m_cfg.batch_size > 0 ? m_cfg.batch_size : std::max<int64_t>(N, 1);

        std::vector<Sim::Block> parts;
        for (int64_t start = 0; start < N; start += bs) {
            auto d = all.narrow(0, start, std::min(bs, N - start));
            Sim::Block blk;
            if (segs) {
                namespace C = Sim::SegCol;
                auto s0 = spatial(d.index({Slice(), Slice(C::x0, C::x0 + 3)}));
                auto s1 = spatial(d.index({Slice(), Slice(C::x1, C::x1 + 3)}));
                auto X0 = torch::cat({s0, d.index({Slice(), Slice(C::t0, C::t0 + 1)})}, 1);
                auto X1 = torch::cat({s1, d.index({Slice(), Slice(C::t1, C::t1 + 1)})}, 1);
                auto sT = d.index({Slice(), Slice(C::T, C::T + 1)});
                auto sL = d.index({Slice(), Slice(C::L, C::L + 1)}) / m_cfg.drift_speed;
                auto sig = torch::cat({sT.expand({-1, D - 1}), sL}, 1);
                blk = Sim::raster_segments(d.index({Slice(), C::q}), X0, X1, sig, origin, spacing,
                                           nsigma, npts, 0.1, m_cfg.normalize);
            }
            else {
                namespace C = Sim::DepoCol;
                auto sp = spatial(d.index({Slice(), Slice(C::x, C::x + 3)}));
                auto c = torch::cat({sp, d.index({Slice(), Slice(C::t, C::t + 1)})}, 1);
                auto sT = d.index({Slice(), Slice(C::T, C::T + 1)});
                auto sL = d.index({Slice(), Slice(C::L, C::L + 1)}) / m_cfg.drift_speed;
                auto sig = torch::cat({sT.expand({-1, D - 1}), sL}, 1);
                blk = Sim::raster_depos(c, sig, d.index({Slice(), C::q}), origin, spacing,
                                        nsigma, m_cfg.normalize);
            }
            if (m_cfg.precision == "float") {
                blk = Sim::Block(blk.location, blk.data.to(torch::kFloat32));
            }
            parts.push_back(Sim::chunksum(blk, chunk, m_cfg.threshold));
        }
        Sim::Block qb;
        if (parts.empty()) {
            std::vector<int64_t> dshape(chunk);
            dshape.insert(dshape.begin(), 0);
            qb = Sim::Block(torch::zeros({0, D}, torch::kInt64),
                            torch::zeros(dshape, m_cfg.precision == "float" ? torch::kFloat32 : torch::kFloat64));
        }
        else if (parts.size() == 1) {
            qb = parts[0];
        }
        else {
            qb = Sim::accumulate(Sim::concat(parts), m_cfg.threshold);
        }

        Configuration md;
        md["anode"] = m_anode_ident;
        md["face"] = plane ? m_face->ident() : m_cfg.face;
        md["plane"] = m_cfg.plane;
        md["geometry"] = m_cfg.geometry;
        md["axes"] = axes;
        for (int64_t d = 0; d < D; ++d) {
            md["origin"][(int)d] = origin[d];
            md["spacing"][(int)d] = spacing[d];
        }
        for (size_t d = 0; d < steps.size(); ++d) {
            md["steps"][(int)d] = (Json::Int64)steps[d];
        }
        if (plane) {
            md["ncells"][0] = (Json::Int64)m_geom.nwires;
        }
        else {
            md["ncells"][0] = m_cfg.npixels[0];
            md["ncells"][1] = m_cfg.npixels[1];
        }
        md["nticks"] = (Json::Int64)m_nticks;
        md["tick"] = m_tick;
        md["time"] = m_cfg.start_time;
        md["datatype"] = "block";
        md = SimTools::derive(md, in->metadata(), m_cfg.datapath_format, m_cfg.tag);
        for (auto& t : SimTools::block_tensors(qb, md)) {
            out.add(t);
        }
        log->debug("call={} {} {} -> {} chunks of {}", get_count(), N, segs ? "segments" : "depos",
                   qb.nbatches(), to_string(qb.data.sizes()));
        return out;
    }
}
