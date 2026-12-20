// pr_ml doc 110: T_proj_data and the wires of one channel.
//
// TrackFitting::fill_fitted_charge_2d stores a channel's measured and predicted charge once for every wire of
// the channel.  The two PDVD writers (also used for PDHD, FD-HD and FD-VD) add up all entries of one
// (channel, time slice): a wrapped U/V channel with three wires gets three times its charge and its prediction.
// The knob proj_channel_once (default false) takes each (channel, tick) once and still adds the ticks of a slice.
//
// The cases run the whole writer, visit() and the ROOT file, on an artificial detector: one anode, two
// faces, U channel 100 on three wires (face 0 wires 0 and 2, face 1 wire 0), every other channel on one wire, four
// ticks per slice.  Without the knob's code the "on" cases fail.
#include "WireCellUtil/doctest.h"

#include "WireCellAux/SimpleWire.h"
#include "WireCellClus/Facade_Cluster.h"
#include "WireCellClus/Facade_Ensemble.h"
#include "WireCellClus/Facade_Grouping.h"
#include "WireCellClus/IEnsembleVisitor.h"
#include "WireCellClus/TrackFitting.h"
#include "WireCellIface/IAnodePlane.h"
#include "WireCellIface/IConfigurable.h"
#include "WireCellIface/IDetectorVolumes.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/PluginManager.h"

#include "TFile.h"
#include "TTree.h"

#include <Eigen/Dense>
#include <unistd.h>

#include <cmath>
#include <filesystem>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

using namespace WireCell;
using WireCell::Clus::TrackFitting;

namespace projonce {

    const std::vector<WirePlaneLayer_t> LAYERS{kUlayer, kVlayer, kWlayer};
    // channel of wire i, per face and plane
    const std::vector<std::vector<std::vector<int>>> CHANNELS{{{100, 101, 100}, {200}, {300}}, {{100}, {201}, {301}}};

    class Plane : public IWirePlane {
        int m_face, m_plane;
        IWire::vector m_wires;
        IChannel::vector m_channels;

       public:
        Plane(int face, int plane) : m_face(face), m_plane(plane)
        {
            const auto& chs = CHANNELS[face][plane];
            for (int i = 0; i < (int) chs.size(); ++i) {
                const Ray ray(Point(0, 0, i), Point(0, 1, i));
                m_wires.push_back(std::make_shared<Aux::SimpleWire>(
                    WirePlaneId(LAYERS[plane], face, 0), 100 * face + 10 * plane + i, i, chs[i], ray));
            }
        }
        int ident() const override { return m_plane; }
        const Pimpos* pimpos() const override { return nullptr; }
        const IWire::vector& wires() const override { return m_wires; }
        const IChannel::vector& channels() const override { return m_channels; }
    };

    class Face : public IAnodeFace {
        int m_face;
        IWirePlane::vector m_planes;
        RayGrid::Coordinates m_coords;   // no layers: the writers do not use them

       public:
        explicit Face(int face) : m_face(face)
        {
            for (int p = 0; p < 3; ++p) m_planes.push_back(std::make_shared<Plane>(face, p));
        }
        int ident() const override { return m_face; }
        int which() const override { return m_face; }
        int dirx() const override { return m_face ? -1 : 1; }
        int anode() const override { return 0; }
        int nplanes() const override { return 3; }
        IWirePlane::pointer plane(int i) const override { return m_planes.at(i); }
        IWirePlane::vector planes() const override { return m_planes; }
        BoundingBox sensitive() const override { return BoundingBox(); }
        const RayGrid::Coordinates& raygrid() const override { return m_coords; }
    };

    class Anode : public IAnodePlane {
        IAnodeFace::vector m_faces{std::make_shared<Face>(0), std::make_shared<Face>(1)};

       public:
        int ident() const override { return 0; }
        int nfaces() const override { return 2; }
        IAnodeFace::pointer face(int i) const override { return m_faces.at(i); }
        IAnodeFace::vector faces() const override { return m_faces; }
        WirePlaneId resolve(int) const override { return WirePlaneId(0); }
        std::vector<int> channels() const override { return {}; }
        IChannel::pointer channel(int) const override { return nullptr; }
        IWire::vector wires(int) const override { return {}; }
    };

    class Volumes : public IDetectorVolumes {
        std::map<int, IAnodeFace::pointer> m_faces;

       public:
        Volumes()
        {
            for (int f = 0; f < 2; ++f) m_faces[WirePlaneId(kAllLayers, f, 0).ident()] = std::make_shared<Face>(f);
        }
        WirePlaneId contained_by(const Point&) const override { return WirePlaneId(0); }
        int face_dirx(WirePlaneId w) const override { return w.face() ? -1 : 1; }
        Vector wire_direction(WirePlaneId) const override { return Vector(0, 1, 0); }
        Vector pitch_vector(WirePlaneId) const override { return Vector(0, 0, 1); }
        BoundingBox inner_bounds(WirePlaneId) const override { return BoundingBox(); }
        Configuration metadata(WirePlaneId) const override
        {
            Configuration md;
            md["time_offset"] = 0.0;
            md["drift_speed"] = 1.0;
            md["tick"] = 500.0;
            md["nticks_live_slice"] = 4;
            return md;
        }
        const std::map<int, IAnodeFace::pointer>& wpident_faces() const override { return m_faces; }
    };

}  // namespace projonce

WIRECELL_FACTORY(ProjOnceAnode, projonce::Anode, WireCell::IAnodePlane)
WIRECELL_FACTORY(ProjOnceVolumes, projonce::Volumes, WireCell::IDetectorVolumes)

namespace {

    using Clus::Facade::Cluster;
    using Clus::Facade::Ensemble;
    using Clus::Facade::Grouping;
    using ChargeMap = std::map<TrackFitting::CoordReadout,
                               std::pair<TrackFitting::ChargeMeasurement, std::set<TrackFitting::Coord2D>>>;
    using Cells = std::map<TrackFitting::APAFacePlane, std::map<TrackFitting::WireTime, TrackFitting::FittedCharge2D>>;

    // (cluster_id of the tree, channel coordinate, time slice) -> charge, error, prediction
    struct Row { int q, err, pred; };
    using Rows = std::map<std::tuple<int, int, int>, Row>;
    struct Table {
        Rows rows;
        bool marked{false};    // the branches channel_once and wire_mismatch are there
        int mismatch{-1};
    };

    // channel coordinates of the writers' scheme: U 100, 101 -> 0, 1; V 200, 201 -> 2, 3; W 300, 301 -> 4, 5
    constexpr int U100 = 0, U101 = 1, W300 = 4;
    constexpr double REL = 0.075, ADD = 0.0;

    // one row of the fit's table: all wires of the channel, as build_dqdx_rows makes it
    void add_row(ChargeMap& m, int plane, int channel, int tick, double q, double err, int flag)
    {
        std::set<TrackFitting::Coord2D> coords;
        for (int face = 0; face < 2; ++face) {
            const auto& chs = projonce::CHANNELS[face][plane];
            for (int w = 0; w < (int) chs.size(); ++w) {
                if (chs[w] == channel) coords.emplace(0, face, tick, w, channel, projonce::LAYERS[plane]);
            }
        }
        m[TrackFitting::CoordReadout(0, tick, channel)] = {TrackFitting::ChargeMeasurement(q, err, flag), coords};
    }

    // fill_fitted_charge_2d multiplies by this error
    double whiten(double pred, double q, double err, double rel, double add)
    {
        return pred / std::sqrt(err * err + (q * rel) * (q * rel) + add * add);
    }

    // run one writer on this fitter and read T_proj_data back; a new file in a new folder, removed at the end
    Table write_and_read(const std::string& type, bool once, Ensemble& ens)
    {
        PluginManager::instance().add("WireCellRoot");
        make_ProjOnceAnode_factory();     // the two factories live in this program, not in a plugin (doctest_tagger_bee_visitor.cxx:73)
        make_ProjOnceVolumes_factory();
        Factory::lookup<IAnodePlane>("ProjOnceAnode");
        Factory::lookup<IDetectorVolumes>("ProjOnceVolumes");
        const std::string inst = std::string("projonce_") + (once ? "on" : "off");
        const auto dir = std::filesystem::temp_directory_path() /
            ("wct_projonce_" + std::to_string(::getpid()) + "_" + type + (once ? "_on" : "_off"));
        std::filesystem::create_directories(dir);
        const auto file = dir / "t.root";

        auto icfg = Factory::lookup<IConfigurable>(type, inst);
        auto cfg = icfg->default_configuration();
        cfg["output_filename"] = file.string();
        cfg["anodes"][0] = "ProjOnceAnode";
        cfg["detector_volumes"] = "ProjOnceVolumes";
        if (once) cfg["proj_channel_once"] = true;
        icfg->configure(cfg);
        Factory::find_tn<Clus::IEnsembleVisitor>(type + ":" + inst)->visit(ens);

        Table out;
        {
            std::unique_ptr<TFile> tf(TFile::Open(file.string().c_str()));
            REQUIRE(tf);
            auto* tree = dynamic_cast<TTree*>(tf->Get("T_proj_data"));
            REQUIRE(tree);
            REQUIRE(tree->GetEntries() == 1);
            std::vector<int>* cid = nullptr;
            std::vector<std::vector<int>>*ch = nullptr, *ts = nullptr, *q = nullptr, *qe = nullptr, *qp = nullptr;
            tree->SetBranchAddress("cluster_id", &cid);
            tree->SetBranchAddress("channel", &ch);
            tree->SetBranchAddress("time_slice", &ts);
            tree->SetBranchAddress("charge", &q);
            tree->SetBranchAddress("charge_err", &qe);
            tree->SetBranchAddress("charge_pred", &qp);
            int once_mark = 0, mismatch = -1;
            out.marked = tree->GetBranch("channel_once") && tree->GetBranch("wire_mismatch");
            if (out.marked) {
                tree->SetBranchAddress("channel_once", &once_mark);
                tree->SetBranchAddress("wire_mismatch", &mismatch);
            }
            tree->GetEntry(0);
            CHECK(out.marked == once);   // how a reader tells the two kinds of file apart
            if (out.marked) CHECK(once_mark == 1);
            out.mismatch = mismatch;
            for (size_t i = 0; i < cid->size(); ++i) {
                for (size_t j = 0; j < ch->at(i).size(); ++j) {
                    const auto key = std::make_tuple(cid->at(i), ch->at(i)[j], ts->at(i)[j]);
                    CHECK(out.rows.count(key) == 0);   // one row per cell
                    out.rows[key] = {q->at(i)[j], qe->at(i)[j], qp->at(i)[j]};
                }
            }
            tree->ResetBranchAddresses();
            delete cid; delete ch; delete ts; delete q; delete qe; delete qp;
        }
        std::filesystem::remove(file);
        std::filesystem::remove(dir);
        return out;
    }

    void check_row(const Table& t, int block, int channel, int slice, double q, double err, double pred)
    {
        CAPTURE(block); CAPTURE(channel); CAPTURE(slice);
        auto it = t.rows.find({block, channel, slice});
        REQUIRE(it != t.rows.end());
        // the writers cut to whole electrons
        CHECK(std::abs(it->second.q - q) <= 1.0);
        CHECK(std::abs(it->second.err - err) <= 1.0);
        CHECK(std::abs(it->second.pred - pred) <= 1.0);
    }

    const std::vector<std::pair<std::string, int>> WRITERS{{"PdvdPrMagnifyTrackingVisitor", 7},
                                                           {"PdvdMagnifyTrackingVisitor", 70}};   // type, block of cluster 7
}  // namespace

TEST_CASE("proj_channel_once: both writers default false, round trip")
{
    PluginManager::instance().add("WireCellRoot");
    for (const auto& [type, block] : WRITERS) {
        CAPTURE(type);
        auto cfg = Factory::lookup<IConfigurable>(type, "projonce_default")->default_configuration();
        REQUIRE_MESSAGE(cfg.isMember("proj_channel_once"), "missing knob: proj_channel_once");
        CHECK(cfg["proj_channel_once"].asBool() == false);
    }
}

TEST_CASE("proj_channel_once: a channel on three wires, live cells, dead fillers, and a slice with both")
{
    Clus::Facade::Points::node_t root;
    auto& ens = *root.value.facade<Ensemble>();
    Grouping& g = ens.make_grouping("live");
    Cluster& cl = g.make_child();
    cl.set_cluster_id(7);

    // the fit's own rows, one per (channel, tick); four ticks are one slice
    ChargeMap mu, mv, mw;
    add_row(mu, 0, 100, 8, 6000, 100, 1);    // slice 2: live
    add_row(mu, 0, 100, 12, 1000, 300, 0);   // slice 3: two ticks of a dead region ...
    add_row(mu, 0, 100, 13, 500, 400, 0);    // ... add up
    add_row(mu, 0, 100, 16, 2000, 50, 1);    // slice 4: a live tick ...
    add_row(mu, 0, 100, 17, 900, 80, 0);     // ... and a filler, which the writer leaves out
    add_row(mu, 0, 101, 8, 3000, 100, 1);    // a channel with one wire
    add_row(mw, 2, 300, 8, 7000, 100, 1);    // the collection plane
    // predictions in the order of the rows: (tick, channel)
    Eigen::VectorXd pu(6), pv(0), pw(1);
    pu << whiten(5000, 6000, 100, REL, ADD), whiten(2500, 3000, 100, REL, ADD), 0, 0, whiten(1500, 2000, 50, REL, ADD), 0;
    pw << whiten(6500, 7000, 100, 0.05, 300.0);

    auto tf = std::make_shared<TrackFitting>();
    tf->set_cluster_filter(&cl);
    tf->fill_fitted_charge_2d(mu, mv, mw, pu, pv, pw, REL, 0.05, ADD, 300.0);
    // the copies of one row are equal on all wires of the channel
    const auto& snap = tf->get_cluster_fitted_charge_2d().at(0).cells;
    for (int tick : {8, 12, 13, 16, 17}) {
        const auto& w0 = snap.at({0, 0, 0}).at({0, tick});
        for (const auto* w : {&snap.at({0, 0, 0}).at({2, tick}), &snap.at({0, 1, 0}).at({0, tick})}) {
            CHECK(w->charge == w0.charge);
            CHECK(w->charge_err == w0.charge_err);
            CHECK(w->pred_charge == w0.pred_charge);
            CHECK(w->flag == w0.flag);
        }
    }
    g.set_track_fitting(tf);
    g.set_track_fitting("stm", tf);

    for (const auto& [type, block] : WRITERS) {
        CAPTURE(type);
        const auto on = write_and_read(type, true, ens);
        CHECK(on.rows.size() == 5);
        CHECK(on.mismatch == 0);
        check_row(on, block, U100, 2, 6000, 100, 5000);
        check_row(on, block, U100, 3, 1500, 500, 0);
        check_row(on, block, U100, 4, 2000, 50, 1500);
        check_row(on, block, U101, 2, 3000, 100, 2500);
        check_row(on, block, W300, 2, 7000, 100, 6500);

        // off: the legacy numbers, three times the charge and the prediction of the wrapped channel, errors by sqrt(3)
        const auto off = write_and_read(type, false, ens);
        CHECK(off.rows.size() == 5);
        check_row(off, block, U100, 2, 18000, 100 * std::sqrt(3.0), 15000);
        check_row(off, block, U100, 3, 4500, 500 * std::sqrt(3.0), 0);
        check_row(off, block, U100, 4, 6000, 50 * std::sqrt(3.0), 4500);
        check_row(off, block, U101, 2, 3000, 100, 2500);
        check_row(off, block, W300, 2, 7000, 100, 6500);
    }
}

TEST_CASE("proj_channel_once: wires of one channel that keep different ticks (proj_pad_wire)")
{
    Clus::Facade::Points::node_t root;
    auto& ens = *root.value.facade<Ensemble>();
    Grouping& g = ens.make_grouping("live");
    Cluster& cl = g.make_child();
    cl.set_cluster_id(7);

    // Slice 3 of channel 100: face 0 wire 0 kept ticks 12 and 13, face 0 wire 2 ticks 13 and 14, face 1 wire 0 tick 14.
    auto cell = [](double q) {
        TrackFitting::FittedCharge2D fc{};
        fc.charge = q;
        fc.charge_err = 10;
        fc.pred_charge = 0;
        fc.flag = 0;
        return fc;
    };
    Cells cells;
    cells[{0, 0, 0}][{0, 12}] = cell(1000);
    cells[{0, 0, 0}][{0, 13}] = cell(500);
    cells[{0, 0, 0}][{2, 13}] = cell(500);
    cells[{0, 0, 0}][{2, 14}] = cell(200);
    cells[{0, 1, 0}][{0, 14}] = cell(200);

    auto tf = std::make_shared<TrackFitting>();
    tf->add_fitted_charge_2d_snapshot(&cl, 7, 0, cells);
    g.set_track_fitting(tf);
    g.set_track_fitting("stm", tf);

    for (const auto& [type, block] : WRITERS) {
        CAPTURE(type);
        // each tick once; any single wire would give 1500, 700 or 200
        check_row(write_and_read(type, true, ens), block, U100, 3, 1700, 10 * std::sqrt(3.0), 0);
        check_row(write_and_read(type, false, ens), block, U100, 3, 2400, 10 * std::sqrt(5.0), 0);
    }
}

TEST_CASE("proj_channel_once: copies that differ are counted, not chosen silently")
{
    Clus::Facade::Points::node_t root;
    auto& ens = *root.value.facade<Ensemble>();
    Grouping& g = ens.make_grouping("live");
    Cluster& cl = g.make_child();
    cl.set_cluster_id(7);

    auto cell = [](double q, double pred) {
        TrackFitting::FittedCharge2D fc{};
        fc.charge = q;
        fc.charge_err = 10;
        fc.pred_charge = pred;
        fc.flag = 1;
        return fc;
    };
    Cells cells;   // this does not happen in a fit: one copy with another prediction, one with another charge
    cells[{0, 0, 0}][{0, 8}] = cell(1000, 900);
    cells[{0, 0, 0}][{2, 8}] = cell(1000, 800);
    cells[{0, 1, 0}][{0, 8}] = cell(1100, 900);

    auto tf = std::make_shared<TrackFitting>();
    tf->add_fitted_charge_2d_snapshot(&cl, 7, 0, cells);
    g.set_track_fitting(tf);
    g.set_track_fitting("stm", tf);

    for (const auto& [type, block] : WRITERS) {
        CAPTURE(type);
        const auto on = write_and_read(type, true, ens);
        CHECK(on.mismatch == 2);
        check_row(on, block, U100, 2, 1000, 10, 900);   // the first wire's
    }
}
