// ClusteringMlpr -- the external graph network's points inside the toolkit (pr_ml doc 109, port stages A, B, C).
//
// What it does, per event, on one grouping:
//   A  reads the points: the "graph_pc" / "graph_blobs" clouds that CreateSteinerGraph writes (graph_export) for clusters in the graph,
//      and the blobs' "3d" clouds of all other clusters, and makes the network's two inputs (MlprInput.h);
//   B  runs the network, an ITensorForward (TorchTensorSetService with the exported module), when "forward" is given;
//   C  cuts the points of the graph into pieces (MlprPieces.h), when "pair_weights" is given as well.
// Result: on every cluster with a graph_pc a local cloud (default "mlpr"), rows as in graph_pc: piece, cls, kp_score, kp_dist (min(d, 40 mm) / 40)
// and q (total charge of the point).  "dump" writes
// inputs, network output and pieces to an npz file, for the comparison with the Python reference.
//
// The rules: pr_ml/docs/109_results/d109_port_stages_ABC_r3.md with additions 1 to 3.
//
// A NEW component: absent from every existing pipeline => no output changes unless a config names it.  Deterministic: clusters, blobs
// and points in tree order; no pointer is compared or iterated by value.

#include "WireCellClus/ClusteringFuncs.h"
#include "WireCellClus/ClusteringFuncsMixins.h"
#include "WireCellClus/Facade_Blob.h"
#include "WireCellClus/Facade_Cluster.h"
#include "WireCellClus/Facade_Grouping.h"
#include "WireCellClus/IEnsembleVisitor.h"
#include "WireCellClus/MlprInput.h"
#include "WireCellClus/MlprPieces.h"

#include "WireCellAux/Logger.h"
#include "WireCellAux/SimpleTensor.h"
#include "WireCellAux/SimpleTensorSet.h"
#include "WireCellIface/IConfigurable.h"
#include "WireCellIface/ITensorForward.h"

#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/Persist.h"
#include "WireCellUtil/Units.h"
#include "WireCellUtil/cnpy.h"

#include <array>
#include <map>
#include <optional>
#include <string>
#include <vector>

class ClusteringMlpr;
WIRECELL_FACTORY(ClusteringMlpr, ClusteringMlpr, WireCell::INamed, WireCell::IConfigurable, WireCell::Clus::IEnsembleVisitor)

using namespace WireCell;
using namespace WireCell::Clus;
using namespace WireCell::Clus::Facade;

namespace {
    const std::array<std::string, 3> uvw{"u", "v", "w"};
    const std::vector<std::string> detectors{"pdhd", "pdvd", "sbnd", "fdhd", "fdvd"};    // the order of Mlpr::Detector

    template <class T>
    std::vector<T> column(const PointCloud::Dataset& ds, const std::string& name, const char* cloud, int cluster)
    {
        auto arr = ds.get(name);
        if (!arr) raise<ValueError>("ClusteringMlpr: cloud %s of cluster %d has no column %s", cloud, cluster, name);
        const auto v = arr->elements<T>();
        return std::vector<T>(v.begin(), v.end());
    }

    // The nine integers that name a cell: wpid, first and last slice, first and last wire on U, V, W
    using Cell = std::array<int, 9>;
    Cell cell_of(const Blob& b)
    {
        return {b.wpid().ident(),      b.slice_index_min(),  b.slice_index_max(),  b.u_wire_index_min(), b.u_wire_index_max(),
                b.v_wire_index_min(), b.v_wire_index_max(), b.w_wire_index_min(), b.w_wire_index_max()};
    }
}  // namespace

class ClusteringMlpr : public Aux::Logger, public IConfigurable, public Clus::IEnsembleVisitor, private NeedDV {
  public:
    ClusteringMlpr()
      : Aux::Logger("ClusteringMlpr", "clus")
    {
    }
    virtual ~ClusteringMlpr() {}

    virtual Configuration default_configuration() const
    {
        Configuration cfg;
        cfg["grouping"] = m_grouping;
        cfg["cloud"] = m_cloud;
        cfg["corrected_x"] = m_corrected_x;
        cfg["seed_text"] = m_seed_text;
        cfg["dump"] = m_dump;
        cfg["cluster_times"] = "";
        return cfg;
    }

    // detector_volumes  the job's own; gives direction, drift speed and trigger offset
    // detector          pdhd, pdvd, sbnd, fdhd or fdvd: a column of the network's input
    // unit              median charge per point in the training; belongs to the network
    // lifetime          electron lifetime
    // extra_time        taken off x as well (FD-HD 1.819 us, Xin's O718); default 0
    // fixed_grid        {cell, coarsest, offset}: the network's cells at fixed places of the detector (Mlpr::FixedGrid) instead of at places
    //                   that depend on the event's median and lowest points; absent = off
    // steady_pieces     true: the pieces depend on the places of the points, not on their order, and a point more or less at the event's edge
    //                   changes no other draw of a far link (Mlpr::PieceInput::steady); default false
    // drift_volumes     [{dirx, x_response, x_anode, x_cathode}, ...]
    // forward           type:name of an ITensorForward; absent = the inputs are made, nothing else
    // class_weights     seven numbers, the first one 1; needed with forward
    // pair_weights      file with the pair network; absent = no pieces
    // corrected_x       the "3d" column with the corrected x, for clusters outside the graph
    // seed_text         text whose CRC-32 seeds the far links; empty = "run/subrun/event"
    // cloud             name of the cluster cloud with the result
    // dump              npz file; empty = none
    // cluster_times     file {"<ident of a cluster>": time in us}: these clusters stand at that time in the network's input, as after a
    //                   perfect light matching; nothing else is moved.  For simulated trees whose clusters carry no time; every cluster
    //                   with points must be named; a tree whose clusters carry times is refused; empty = none
    virtual void configure(const Configuration& cfg)
    {
        NeedDV::configure(cfg);
        m_grouping = get(cfg, "grouping", m_grouping);
        m_cloud = get(cfg, "cloud", m_cloud);
        m_corrected_x = get(cfg, "corrected_x", m_corrected_x);
        m_seed_text = get(cfg, "seed_text", m_seed_text);
        m_dump = get(cfg, "dump", m_dump);
        m_times.clear();
        const auto times = get<std::string>(cfg, "cluster_times", "");
        if (!times.empty()) {
            const auto jt = Persist::load(times);
            for (const auto& name : jt.getMemberNames()) m_times[std::stoi(name)] = jt[name].asDouble();
            log->debug("cluster_times: {} clusters of {}", m_times.size(), times);
        }

        const auto det = get<std::string>(cfg, "detector", "");
        const auto it = std::find(detectors.begin(), detectors.end(), det);
        if (it == detectors.end()) raise<ValueError>("ClusteringMlpr: unknown detector \"%s\"", det);
        m_set.detector = static_cast<Mlpr::Detector>(it - detectors.begin());
        m_set.unit = get(cfg, "unit", 0.0);
        m_set.lifetime = get(cfg, "lifetime", 0.0) / units::ms;
        m_set.extra_time = get(cfg, "extra_time", 0.0) / units::us;
        const auto& jg = cfg["fixed_grid"];
        m_set.grid = {get(jg, "cell", 0.0) / units::mm, get(jg, "coarsest", 0.0) / units::mm, get(jg, "offset", 0.0) / units::mm};
        if (!jg.isNull() && !m_set.grid.on()) raise<ValueError>("ClusteringMlpr: fixed_grid needs cell and coarsest");
        m_steady = get(cfg, "steady_pieces", false);
        m_set.volumes.clear();
        for (const auto& j : cfg["drift_volumes"]) {
            m_set.volumes.push_back({get(j, "dirx", 0), get(j, "x_response", 0.0) / units::mm, get(j, "x_anode", 0.0) / units::mm,
                                     get(j, "x_cathode", 0.0) / units::mm});
        }

        // the drift speed and the trigger offset of each face, as the T0 correction takes them; equal ones once.  The reference has one pair
        // for a detector; ProtoDUNE-VD data can have one for the bottom and one for the top.
        m_set.frames.clear();
        m_frame.clear();
        for (const auto& [id, _] : m_dv->wpident_faces()) {
            const auto md = m_dv->metadata(WirePlaneId(id));
            const Mlpr::Frame f{md["drift_speed"].asDouble() / (units::mm / units::us),
                                (md.isMember("trigger_offset") ? md["trigger_offset"].asDouble() : 0.0) / units::us};
            if (!(f.speed > 0)) {
                raise<ValueError>("ClusteringMlpr: the detector volumes give no drift speed; they must be configured before this component");
            }
            auto it2 = std::find(m_set.frames.begin(), m_set.frames.end(), f);
            const WirePlaneId w(id);
            m_frame[{w.apa(), w.face()}] = it2 - m_set.frames.begin();
            if (it2 == m_set.frames.end()) m_set.frames.push_back(f);
        }
        if (m_set.frames.empty()) raise<ValueError>("ClusteringMlpr: the detector volumes hold no face");
        std::string moves;
        for (const auto& f : m_set.frames) moves += fmt::format("{}{} mm/us, trigger offset {} us", moves.empty() ? "" : " and ", f.speed, f.trigger_offset);

        m_forward = nullptr;
        const auto fwd = get<std::string>(cfg, "forward", "");
        if (!fwd.empty()) {
            m_forward = Factory::find_tn<ITensorForward>(fwd);
            if (cfg["class_weights"].size() != 7) raise<ValueError>("ClusteringMlpr: seven class_weights are needed");
            for (int k = 0; k < 7; ++k) m_class_weights[k] = cfg["class_weights"][k].asDouble();
        }
        m_pairs.reset();
        const auto pairs = get<std::string>(cfg, "pair_weights", "");
        if (!pairs.empty()) {
            if (!m_forward) raise<ValueError>("ClusteringMlpr: pair_weights without forward");
            m_pairs = load_pairs(pairs);
        }
        log->debug("detector {}: speed {}, lifetime {} ms, unit {}, extra time {} us, {} drift volumes; network \"{}\", "
                   "pair network \"{}\"; cells {}",
                   det, moves, m_set.lifetime, m_set.unit, m_set.extra_time, m_set.volumes.size(), fwd, pairs,
                   m_set.grid.on() ? fmt::format("fixed, {} to {} mm, offset {} mm", m_set.grid.cell, m_set.grid.coarsest, m_set.grid.offset)
                                   : std::string("on the event's median"));
    }

    virtual void visit(Ensemble& ensemble) const
    {
        auto vec = ensemble.with_name(m_grouping);
        if (vec.empty()) {
            log->warn("no '{}' grouping, skipping", m_grouping);
            return;
        }
        Event ev;
        read(*vec.at(0), ev);
        const size_t n = ev.pts.size();
        const auto in = Mlpr::network_input(ev.pts, m_set);
        log->debug("{} points, {} outside the graph, {} clusters in the graph; cells: {} with one saved blob, {} with none, {} with more; cleared "
                   "{} {} {}; {} points in no drift volume",
                   n, ev.nout, ev.clusters.size(), ev.cells[1], ev.cells[0], ev.cells[2], in.cleared[0], in.cleared[1], in.cleared[2],
                   in.in_no_volume);
        save("F", in.f, {n, Mlpr::n_columns}, true);
        save("X", in.x, {n, 3});
        save("median", std::vector<double>(in.median.begin(), in.median.end()), {3});    // mm
        save("cluster", ev.cluster, {n});
        save("wpid", ev.wpid, {n});
        if (!m_dump.empty()) {
            std::vector<double> raw;
            for (const auto& p : ev.xraw) raw.insert(raw.end(), p.begin(), p.end());
            save("xraw", raw, {n, 3});
        }
        if (!m_forward || n == 0) return;

        const auto out = run(in, ensemble);
        const std::vector<float>&logit = out[0], &emb = out[1], &term = out[2], &pp = out[3];
        save("logit", logit, {n, 7});
        save("emb", emb, {n, 8});
        save("term", term, {n, 2});
        save("pp", pp, {n, pp.size() / n});
        std::vector<uint16_t> cols(n * 17);
        std::vector<int> cls(n);
        for (size_t i = 0; i < n; ++i) {
            const auto c = Mlpr::point_columns(&logit[7 * i], &emb[8 * i], &term[2 * i], m_class_weights);
            std::copy(c.begin(), c.end(), &cols[17 * i]);
            cls[i] = Mlpr::class_of(c.data());
        }
        save("e1", cols, {n, 17});

        std::vector<int> piece(n, -1);
        if (m_pairs) {
            const size_t dim = m_pairs->dim(), m = n - ev.nout;
            if (pp.size() != n * dim) raise<RuntimeError>("ClusteringMlpr: %d pair numbers for %d points", pp.size(), n);
            Mlpr::PieceInput pin;
            const auto text = seed_text(ensemble);
            pin.seed = Mlpr::text_seed(text);
            pin.steady = m_steady;
            pin.pp.reserve(m * dim);
            for (size_t i = ev.nout; i < n; ++i) {    // the points outside the graph come first
                pin.xraw.push_back(ev.xraw[i]);
                const float* at = &in.f[Mlpr::n_columns * i];
                pin.xnet.push_back({at[0] * 1000.0f, at[1] * 1000.0f, at[2] * 1000.0f});    // mm, in float32
                for (size_t k = 0; k < dim; ++k) pin.pp.push_back(Mlpr::as_half(pp[dim * i + k]));
                pin.cls.push_back(cls[i]);
                pin.cluster.push_back(ev.cluster[i]);
            }
            Mlpr::PieceCounts c;
            const auto got = Mlpr::cut_pieces(pin, *m_pairs, &c);
            std::copy(got.begin(), got.end(), piece.begin() + ev.nout);
            log->debug("pieces{}: seed text \"{}\", seed {}; links near {} far {} long {}; {} pieces on {} points", m_steady ? " by places" : "", text, pin.seed, c.near, c.far, c.lng,
                       got.empty() ? 0 : 1 + *std::max_element(got.begin(), got.end()), m);
            save("piece", piece, {n});
        }

        size_t at = ev.nout;
        for (const auto& [cluster, rows] : ev.clusters) {
            PointCloud::Dataset ds;
            ds.add("cls", PointCloud::Array(std::vector<int>(cls.begin() + at, cls.begin() + at + rows)));
            // for the places (stage D): the key-point score and distance, values of float16; the total charge as the records hold it
            // (float32, before the lifetime correction), not below 0
            std::vector<double> score(rows), dist(rows), q(rows);
            for (size_t r = 0; r < rows; ++r) {
                score[r] = Mlpr::half_value(cols[17 * (at + r) + 15]);
                dist[r] = Mlpr::half_value(cols[17 * (at + r) + 16]);
                q[r] = std::max(Mlpr::through_float(ev.pts.charge[0][at + r]), 0.0);
            }
            ds.add("kp_score", PointCloud::Array(score));
            ds.add("kp_dist", PointCloud::Array(dist));
            ds.add("q", PointCloud::Array(q));
            if (m_pairs) ds.add("piece", PointCloud::Array(std::vector<int>(piece.begin() + at, piece.begin() + at + rows)));
            auto& lpcs = cluster->local_pcs();
            lpcs.erase(m_cloud);
            lpcs.emplace(m_cloud, std::move(ds));
            at += rows;
        }
    }

  private:
    struct Event {
        Mlpr::InputPoints pts;
        std::vector<Mlpr::Point3> xraw;    // as the reference's records hold them
        std::vector<int> cluster, wpid;    // number of the cluster among its siblings; wire plane id
        size_t nout{0};                    // points outside the graph; they come first
        std::vector<std::pair<Cluster*, size_t>> clusters;    // those with graph_pc, and their points
        std::array<size_t, 3> cells{{0, 0, 0}};               // cells of the graph with no, one, more saved blobs
    };

    // x, y, z in mm; the toolkit's unit of length is the mm
    void add(Event& ev, double x, const Mlpr::Point3& raw, int dirx, double q, const std::array<double, 6>& qe, bool none, int cluster,
             int wpid, double time) const
    {
        auto& p = ev.pts;
        p.y.push_back(raw[1] / units::mm);
        p.z.push_back(raw[2] / units::mm);
        p.dirx.push_back(dirx);
        const WirePlaneId w(wpid);
        p.frame.push_back(m_frame.at({w.apa(), w.face()}));    // direction() has refused an unknown face before
        p.x.push_back(time == 0.0 ? x / units::mm : x / units::mm - dirx * m_set.frames[p.frame.back()].speed * time);    // cluster_times
        p.charge[0].push_back(q);
        for (int k = 0; k < 3; ++k) p.charge[1 + k].push_back(qe[k]);
        for (int k = 0; k < 3; ++k) p.error[k].push_back(qe[3 + k]);
        p.no_single_blob.push_back(none);
        ev.xraw.push_back({Mlpr::as_recorded(raw[0] / units::mm), Mlpr::as_recorded(raw[1] / units::mm), Mlpr::as_recorded(raw[2] / units::mm)});
        ev.cluster.push_back(cluster);
        ev.wpid.push_back(wpid);
    }

    double time_of(const Cluster& cluster) const
    {
        if (m_times.empty()) return 0.0;
        const auto it = m_times.find(cluster.get_cluster_id());
        if (it == m_times.end()) raise<ValueError>("ClusteringMlpr: cluster %d is not in cluster_times; event refused", cluster.get_cluster_id());
        return it->second;
    }

    // A cluster with a time of its own stands at its corrected place already; the file would move it a second time (Xin's O881)
    void refuse_doubled_times(const Grouping& grouping) const
    {
        if (m_times.empty()) return;
        for (const Cluster* cluster : grouping.children()) {
            const double own = cluster->get_cluster_t0();
            if (own == 0.0) continue;
            const int id = cluster->get_cluster_id();
            const auto it = m_times.find(id);
            raise<ValueError>("ClusteringMlpr: cluster_times is given (%s us for cluster %d), but the cluster carries a time of its own, %s us; "
                              "event refused: the tree's times are used without a file",
                              it == m_times.end() ? std::string("no time") : fmt::format("{}", it->second), id, fmt::format("{}", own / units::us));
        }
    }

    void read(Grouping& grouping, Event& ev) const
    {
        refuse_doubled_times(grouping);
        std::map<int, int> directions;    // wpid -> dirx
        const auto direction = [&](int ident) {
            auto it = directions.find(ident);
            if (it != directions.end()) return it->second;
            const WirePlaneId w(ident);
            const int d = m_dv->face_dirx(WirePlaneId(kAllLayers, w.face(), w.apa()));
            // Xin's O734: refuse the event and name the id.  A silent default would shift points without anyone noticing.
            if (d != 1 && d != -1) raise<ValueError>("ClusteringMlpr: wire plane id %d is in no detector volume; event refused", ident);
            return directions[ident] = d;
        };
        const auto charges = [&](const PointCloud::Dataset& ds, const char* cloud, int c) {
            std::array<std::vector<double>, 6> v;
            for (int p = 0; p < 3; ++p) {
                v[p] = column<double>(ds, uvw[p] + "charge_val", cloud, c);
                v[3 + p] = column<double>(ds, uvw[p] + "charge_unc", cloud, c);
            }
            return v;
        };

        // 1. the points outside the graph: the saved "3d" rows of the clusters without graph_pc
        const auto& clusters = grouping.children();
        for (size_t c = 0; c < clusters.size(); ++c) {
            if (clusters[c]->local_pcs().count("graph_pc")) continue;
            for (Blob* blob : clusters[c]->children()) {
                const auto& lpcs = blob->value().local_pcs();
                const auto it = lpcs.find("3d");
                if (it == lpcs.end() || it->second.size_major() == 0) continue;
                const auto& ds = it->second;
                // SBND data shifts each drift volume in y and z (pos_offset); the correction then keeps its own columns
                const bool shifted = ds.has("y_cor") && ds.has("z_cor");
                const auto xc = column<double>(ds, m_corrected_x, "3d", c), x = column<double>(ds, "x", "3d", c),
                           y = column<double>(ds, shifted ? "y_cor" : "y", "3d", c), z = column<double>(ds, shifted ? "z_cor" : "z", "3d", c);
                const auto qe = charges(ds, "3d", c);
                const int ident = blob->wpid().ident(), dir = direction(ident);
                const double q = blob->charge() / std::max<int>(blob->npoints(), 1);
                for (size_t i = 0; i < x.size(); ++i) {
                    add(ev, xc[i], {x[i], y[i], z[i]}, dir, q, {qe[0][i], qe[1][i], qe[2][i], qe[3][i], qe[4][i], qe[5][i]}, false, c, ident,
                        time_of(*clusters[c]));
                }
            }
        }
        ev.nout = ev.pts.size();

        // 2. the points of the graph: rows of graph_pc.  Their total charge is that of the one saved blob that is the same cell.
        for (size_t c = 0; c < clusters.size(); ++c) {
            Cluster* cluster = clusters[c];
            const auto& lpcs = cluster->local_pcs();
            const auto ig = lpcs.find("graph_pc"), ib = lpcs.find("graph_blobs");
            if (ig == lpcs.end()) continue;
            if (ib == lpcs.end()) raise<ValueError>("ClusteringMlpr: cluster %d has graph_pc but no graph_blobs", c);

            std::map<Cell, std::vector<const Blob*>> saved;
            for (const Blob* blob : cluster->children()) saved[cell_of(*blob)].push_back(blob);

            const auto& bl = ib->second;
            const auto np = column<int>(bl, "npoints", "graph_blobs", c);
            std::array<std::vector<int>, 9> key;
            const std::array<std::string, 9> names{"wpid",             "slice_index_min",  "slice_index_max",  "u_wire_index_min", "u_wire_index_max",
                                                   "v_wire_index_min", "v_wire_index_max", "w_wire_index_min", "w_wire_index_max"};
            for (int k = 0; k < 9; ++k) key[k] = column<int>(bl, names[k], "graph_blobs", c);
            std::vector<double> total(np.size(), 0.0);
            std::vector<char> single(np.size(), 0);
            for (size_t b = 0; b < np.size(); ++b) {
                if (np[b] == 0) continue;
                Cell cell;
                for (int k = 0; k < 9; ++k) cell[k] = key[k][b];
                const auto it = saved.find(cell);
                const size_t found = it == saved.end() ? 0 : it->second.size();
                ++ev.cells[std::min<size_t>(found, 2)];
                if (found != 1) continue;
                single[b] = 1;
                total[b] = it->second[0]->charge() / std::max(np[b], 1);
            }

            const auto& ds = ig->second;
            // y and z of the corrected frame: the raw ones, but for the shift of SBND data
            const auto x = column<double>(ds, "x", "graph_pc", c), xr = column<double>(ds, "x_raw", "graph_pc", c),
                       yr = column<double>(ds, "y", "graph_pc", c), zr = column<double>(ds, "z", "graph_pc", c);
            const auto wpid = column<int>(ds, "wpid", "graph_pc", c), blob = column<int>(ds, "blob", "graph_pc", c);
            const auto qe = charges(ds, "graph_pc", c);
            for (size_t i = 0; i < x.size(); ++i) {
                if (blob[i] < 0 || size_t(blob[i]) >= np.size()) raise<ValueError>("ClusteringMlpr: cluster %d, point %d names no cell", c, i);
                add(ev, x[i], {xr[i], yr[i], zr[i]}, direction(wpid[i]), total[blob[i]],
                    {qe[0][i], qe[1][i], qe[2][i], qe[3][i], qe[4][i], qe[5][i]}, !single[blob[i]], c, wpid[i], time_of(*cluster));
            }
            ev.clusters.emplace_back(cluster, x.size());
        }
    }

    std::array<std::vector<float>, 4> run(const Mlpr::NetworkInput& in, const Ensemble& ensemble) const
    {
        const size_t n = in.size(), rows = n + in.extra;    // the rows behind the points are dropped from the output
        // the module takes metres; coordinates in mm would give wrong voxels without any error
        for (float v : in.x) {
            if (!(std::abs(v) < 100.0f)) raise<ValueError>("ClusteringMlpr: a position of %f m from the event's centre", v);
        }
        auto tens = std::make_shared<ITensor::vector>();
        tens->push_back(std::make_shared<Aux::SimpleTensor>(ITensor::shape_t{rows, size_t(Mlpr::n_columns)}, in.f.data()));
        tens->push_back(std::make_shared<Aux::SimpleTensor>(ITensor::shape_t{rows, size_t(3)}, in.x.data()));
        const auto got = m_forward->forward(std::make_shared<Aux::SimpleTensorSet>(ensemble.get_scalar<int>("eventNo", 0), Configuration(), tens));
        Mlpr::clear_wide_registers();    // for this component and all steps behind it
        if (!got) raise<RuntimeError>("ClusteringMlpr: the network failed (see the log of the forward service)");
        const auto& ot = *got->tensors();
        if (ot.size() != 4) raise<RuntimeError>("ClusteringMlpr: the network gave %d tensors, not 4", ot.size());
        std::array<std::vector<float>, 4> out;
        const std::array<size_t, 4> width{7, 8, 2, 0};
        for (int k = 0; k < 4; ++k) {
            const auto s = ot[k]->shape();
            if (s.size() != 2 || s[0] != rows || (width[k] && s[1] != width[k]) || ot[k]->element_type() != typeid(float)) {
                raise<RuntimeError>("ClusteringMlpr: output %d of the network has another shape or type", k);
            }
            const float* p = reinterpret_cast<const float*>(ot[k]->data());
            out[k].assign(p, p + n * s[1]);
        }
        return out;
    }

    // not through rse_valid(), which stays false in the PD-HD and PD-VD jobs
    std::string seed_text(const Ensemble& e) const
    {
        if (!m_seed_text.empty()) return m_seed_text;
        return std::to_string(e.get_scalar<int>("runNo", 0)) + "/" + std::to_string(e.get_scalar<int>("subRunNo", 0)) + "/" +
               std::to_string(e.get_scalar<int>("eventNo", 0));
    }

    // {"dim": 32, "layers": [{"nout", "nin", "weight": [row by row], "bias"}, x 3]}
    static Mlpr::PairNet load_pairs(const std::string& file)
    {
        const auto cfg = Persist::load(file);
        const auto& jl = cfg["layers"];
        if (jl.size() != 3) raise<ValueError>("ClusteringMlpr: %s does not hold three layers", file);
        std::array<Mlpr::PairNet::Layer, 3> layers;
        for (int k = 0; k < 3; ++k) {
            layers[k].nout = jl[k]["nout"].asInt();
            layers[k].nin = jl[k]["nin"].asInt();
            for (const auto& v : jl[k]["weight"]) layers[k].weight.push_back(v.asDouble());
            for (const auto& v : jl[k]["bias"]) layers[k].bias.push_back(v.asDouble());
        }
        return Mlpr::PairNet(layers, cfg["dim"].asInt());
    }

    template <class T>
    void save(const std::string& name, const std::vector<T>& v, const std::vector<size_t>& shape, bool first = false) const
    {
        if (m_dump.empty()) return;
        cnpy::npz_save(m_dump, name, v.data(), shape, first ? "w" : "a");
    }

    std::string m_grouping{"live"};
    std::string m_cloud{"mlpr"};
    std::string m_corrected_x{"x_t0cor"};
    std::string m_seed_text;
    std::string m_dump;
    std::map<int, double> m_times;    // cluster_times: ident -> us
    Mlpr::InputSettings m_set;
    bool m_steady{false};
    std::map<std::pair<int, int>, int> m_frame;    // APA and face -> entry of m_set.frames
    std::array<double, 7> m_class_weights{};
    ITensorForward::pointer m_forward;
    std::optional<Mlpr::PairNet> m_pairs;
};
