// pr_ml doc 117: T_rec_charge pu/pv/pw on planes whose channel numbers fall as the wire numbers rise.
//
// The two PDVD writers (also used for PDHD, FD-HD and FD-VD) give a fitted point's place on a plane in channel numbers.  They add the
// fraction of the wire also where the next wire is the channel below, so the place is off by twice the fraction.  The knob
// rec_fraction_sense (default false) takes it off there, and the tree gets the marker branch fraction_sense.
//
// One anode, one face: U channels fall (103 102 101 100), V rise (200 201 202), W fall with a strip that comes back
// (301 300 303 302).  The STM writer is run whole, on a cluster with a hand-made "stm_fit" cloud; both writers share the header's code.
#include "WireCellUtil/doctest.h"

#include "WireCellRoot/ChannelFraction.h"
#include "WireCellRoot/PdvdMagnifyTrackingVisitor.h"
#include "WireCellRoot/PdvdPrMagnifyTrackingVisitor.h"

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
#include "WireCellUtil/PointCloudDataset.h"

#include "TFile.h"
#include "TTree.h"

#include <unistd.h>

#include <cmath>
#include <filesystem>
#include <map>
#include <memory>
#include <string>
#include <vector>

using namespace WireCell;

namespace fracsense {

    const std::vector<WirePlaneLayer_t> LAYERS{kUlayer, kVlayer, kWlayer};
    const std::vector<std::vector<int>> CHANNELS{{103, 102, 101, 100}, {200, 201, 202}, {301, 300, 303, 302}};   // by wire

    class Plane : public IWirePlane {
        int m_plane;
        IWire::vector m_wires;
        IChannel::vector m_channels;

       public:
        explicit Plane(int plane) : m_plane(plane)
        {
            const auto& chs = CHANNELS[plane];
            for (int i = 0; i < (int) chs.size(); ++i) {
                const Ray ray(Point(0, 0, i), Point(0, 1, i));
                m_wires.push_back(std::make_shared<Aux::SimpleWire>(WirePlaneId(LAYERS[plane], 0, 0), 10 * plane + i, i, chs[i], ray));
            }
        }
        int ident() const override { return m_plane; }
        const Pimpos* pimpos() const override { return nullptr; }
        const IWire::vector& wires() const override { return m_wires; }
        const IChannel::vector& channels() const override { return m_channels; }
    };

    class Face : public IAnodeFace {
        IWirePlane::vector m_planes;
        RayGrid::Coordinates m_coords;

       public:
        Face()
        {
            for (int p = 0; p < 3; ++p) m_planes.push_back(std::make_shared<Plane>(p));
        }
        int ident() const override { return 0; }
        int which() const override { return 0; }
        int dirx() const override { return 1; }
        int anode() const override { return 0; }
        int nplanes() const override { return 3; }
        IWirePlane::pointer plane(int i) const override { return m_planes.at(i); }
        IWirePlane::vector planes() const override { return m_planes; }
        BoundingBox sensitive() const override { return BoundingBox(); }
        const RayGrid::Coordinates& raygrid() const override { return m_coords; }
    };

    class Anode : public IAnodePlane {
        IAnodeFace::vector m_faces{std::make_shared<Face>()};

       public:
        int ident() const override { return 0; }
        int nfaces() const override { return 1; }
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
        Volumes() { m_faces[WirePlaneId(kAllLayers, 0, 0).ident()] = std::make_shared<Face>(); }
        WirePlaneId contained_by(const Point&) const override { return WirePlaneId(0); }
        int face_dirx(WirePlaneId) const override { return 1; }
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

}  // namespace fracsense

WIRECELL_FACTORY(FracSenseAnode, fracsense::Anode, WireCell::IAnodePlane)
WIRECELL_FACTORY(FracSenseVolumes, fracsense::Volumes, WireCell::IDetectorVolumes)

namespace {

    struct Out {
        std::vector<std::vector<double>> p;   // per row pu, pv, pw
        bool marked{false};
        int mark{0};
    };

    // a cluster with one fitted point per row of `wires` (u, v, w), through the whole STM writer
    Out write_and_read(const std::vector<std::vector<double>>& wires, bool on)
    {
        PluginManager::instance().add("WireCellRoot");
        make_FracSenseAnode_factory();
        make_FracSenseVolumes_factory();
        Factory::lookup<IAnodePlane>("FracSenseAnode");
        Factory::lookup<IDetectorVolumes>("FracSenseVolumes");

        Clus::Facade::Points::node_t root;
        auto& ens = *root.value.facade<Clus::Facade::Ensemble>();
        auto& cl = ens.make_grouping("live").make_child();
        cl.set_cluster_id(7);
        const size_t n = wires.size();
        std::vector<double> zero(n, 0.0), u(n), v(n), w(n);
        std::vector<int> izero(n, 0);
        for (size_t i = 0; i < n; ++i) { u[i] = wires[i][0]; v[i] = wires[i][1]; w[i] = wires[i][2]; }
        std::map<std::string, PointCloud::Array> arrays;
        for (const char* k : {"x", "y", "z", "dQ", "dx", "rr", "pt", "reduced_chi2"}) arrays.emplace(k, PointCloud::Array(zero));
        for (const char* k : {"apa", "face", "pass", "status", "reg_flag_u", "reg_flag_v", "reg_flag_w"}) arrays.emplace(k, PointCloud::Array(izero));
        arrays.emplace("pu", PointCloud::Array(u));
        arrays.emplace("pv", PointCloud::Array(v));
        arrays.emplace("pw", PointCloud::Array(w));
        cl.local_pcs()["stm_fit"] = PointCloud::Dataset(arrays);

        const std::string type = "PdvdMagnifyTrackingVisitor", inst = on ? "fracsense_on" : "fracsense_off";
        const auto dir = std::filesystem::temp_directory_path() / ("wct_fracsense_" + std::to_string(::getpid()) + (on ? "_on" : "_off"));
        std::filesystem::create_directories(dir);
        const auto file = dir / "t.root";
        auto icfg = Factory::lookup<IConfigurable>(type, inst);
        auto cfg = icfg->default_configuration();
        cfg["output_filename"] = file.string();
        cfg["anodes"][0] = "FracSenseAnode";
        cfg["detector_volumes"] = "FracSenseVolumes";
        if (on) cfg["rec_fraction_sense"] = true;
        icfg->configure(cfg);
        Factory::find_tn<Clus::IEnsembleVisitor>(type + ":" + inst)->visit(ens);

        Out out;
        {
            std::unique_ptr<TFile> tf(TFile::Open(file.string().c_str()));
            REQUIRE(tf);
            auto* tree = dynamic_cast<TTree*>(tf->Get("T_rec_charge"));
            REQUIRE(tree);
            double p[3];
            tree->SetBranchAddress("pu", &p[0]);
            tree->SetBranchAddress("pv", &p[1]);
            tree->SetBranchAddress("pw", &p[2]);
            out.marked = tree->GetBranch("fraction_sense") != nullptr;
            if (out.marked) tree->SetBranchAddress("fraction_sense", &out.mark);
            for (Long64_t i = 0; i < tree->GetEntries(); ++i) {
                tree->GetEntry(i);
                out.p.push_back({p[0], p[1], p[2]});
            }
            tree->ResetBranchAddresses();
        }
        std::filesystem::remove(file);
        std::filesystem::remove(dir);
        return out;
    }

}  // namespace

TEST_CASE("rec_fraction_sense: the sense of a plane")
{
    using Root::channel_sense;
    CHECK(channel_sense({3, 2, 1, 0}) == -1);
    CHECK(channel_sense({0, 1, 2}) == 1);
    CHECK(channel_sense({1, 0, 3, 2}) == -1);         // two falls, one jump up where the strips come back
    CHECK(channel_sense({0, 1, 2, 0, 1}) == 1);
    CHECK(channel_sense({}) == 1);
    CHECK(channel_sense({5}) == 1);
    CHECK(channel_sense({0, 1, 0}) == 1);             // a tie: as before
}

TEST_CASE("rec_fraction_sense: both writers default false, round trip")
{
    PluginManager::instance().add("WireCellRoot");
    for (const std::string type : {"PdvdPrMagnifyTrackingVisitor", "PdvdMagnifyTrackingVisitor"}) {
        CAPTURE(type);
        auto cfg = Factory::lookup<IConfigurable>(type, "fracsense_default")->default_configuration();
        REQUIRE_MESSAGE(cfg.isMember("rec_fraction_sense"), "missing knob: rec_fraction_sense");
        CHECK(cfg["rec_fraction_sense"].asBool() == false);
    }
}

TEST_CASE("rec_fraction_sense: places in the file, off and on")
{
    // coordinates: U 100..103 -> 0..3, V 200..202 -> 4..6, W 300..303 -> 7..10
    const std::vector<std::vector<double>> wires{{1.25, 1.25, 0.25}, {2.0, 0.0, 1.0}, {0.75, 0.5, 2.75}};
    const Out off = write_and_read(wires, false), on = write_and_read(wires, true);
    REQUIRE(off.p.size() == 3);
    REQUIRE(on.p.size() == 3);
    CHECK_FALSE(off.marked);
    CHECK(on.marked);
    CHECK(on.mark == 1);

    // off, by hand: channel of the wire below, plus the fraction.  U wire 1 = channel 102 = 2
    const std::vector<std::vector<double>> legacy{{2.25, 5.25, 8.25}, {1.0, 4.0, 7.0}, {3.75, 4.5, 10.75}};
    // on: U and W take the fraction off; V as before; a whole wire is the same in both
    const std::vector<std::vector<double>> right{{1.75, 5.25, 7.75}, {1.0, 4.0, 7.0}, {2.25, 4.5, 9.25}};
    for (size_t i = 0; i < 3; ++i) {
        for (size_t k = 0; k < 3; ++k) {
            CAPTURE(i); CAPTURE(k);
            CHECK(off.p[i][k] == doctest::Approx(legacy[i][k]));
            CHECK(on.p[i][k] == doctest::Approx(right[i][k]));
            if (k != 1) CHECK(on.p[i][k] == doctest::Approx(2 * std::floor(off.p[i][k]) - off.p[i][k]));   // the readers' repair of an old file
        }
    }
}
