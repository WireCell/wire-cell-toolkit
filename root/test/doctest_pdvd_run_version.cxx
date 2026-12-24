// pr_ml doc 92 O796: every file of the two PDVD writers (also used for PDHD, FD-HD and FD-VD) names the version of the toolkit
// that wrote it, in the branch Trun/wct_version, as the SBND PR writer's files do.  There is no switch for it.
//
// Both writers are run whole on an event without clusters.
#include "WireCellUtil/doctest.h"

#include "WireCellAux/SimpleWire.h"
#include "WireCellClus/Facade_Ensemble.h"
#include "WireCellClus/Facade_Grouping.h"
#include "WireCellClus/IEnsembleVisitor.h"
#include "WireCellIface/IAnodePlane.h"
#include "WireCellIface/IConfigurable.h"
#include "WireCellIface/IDetectorVolumes.h"
#include "WireCellUtil/BuildConfig.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/PluginManager.h"
#include "WireCellUtil/PointTree.h"

#include "TFile.h"
#include "TTree.h"

#include <unistd.h>

#include <filesystem>
#include <map>
#include <memory>
#include <string>
#include <vector>

using namespace WireCell;

namespace runversion {

    // one anode, one face, two wires per plane (as in doctest_rec_fraction_sense.cxx)
    const std::vector<WirePlaneLayer_t> LAYERS{kUlayer, kVlayer, kWlayer};
    const std::vector<std::vector<int>> CHANNELS{{100, 101}, {200, 201}, {300, 301}};   // by wire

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

}  // namespace runversion

WIRECELL_FACTORY(RunVersionAnode, runversion::Anode, WireCell::IAnodePlane)
WIRECELL_FACTORY(RunVersionVolumes, runversion::Volumes, WireCell::IDetectorVolumes)

static void check_version(const std::string& type)
{
    PluginManager::instance().add("WireCellRoot");
    make_RunVersionAnode_factory();
    make_RunVersionVolumes_factory();
    Factory::lookup<IAnodePlane>("RunVersionAnode");
    Factory::lookup<IDetectorVolumes>("RunVersionVolumes");

    PointCloud::Tree::Points::node_t root;
    auto& ens = *root.value.facade<Clus::Facade::Ensemble>();
    ens.make_grouping("live");

    const auto file = std::filesystem::temp_directory_path() / ("wct_runversion_" + type + "_" + std::to_string(::getpid()) + ".root");
    auto icfg = Factory::lookup<IConfigurable>(type, "runversion");
    auto cfg = icfg->default_configuration();
    cfg["output_filename"] = file.string();
    cfg["anodes"][0] = "RunVersionAnode";
    cfg["detector_volumes"] = "RunVersionVolumes";
    cfg["runNo"] = 5;
    icfg->configure(cfg);
    Factory::find_tn<Clus::IEnsembleVisitor>(type + ":runversion")->visit(ens);

    {
        std::unique_ptr<TFile> tf(TFile::Open(file.string().c_str()));
        REQUIRE(tf);
        auto* tree = dynamic_cast<TTree*>(tf->Get("Trun"));
        REQUIRE(tree);
        CHECK(tree->GetEntries() == 1);
        CHECK(tree->GetNbranches() == 6);
        // written after the five older branches, whose order stays
        CHECK(std::string(tree->GetListOfBranches()->At(4)->GetName()) == "dQdx_offset");
        REQUIRE(tree->GetBranch("wct_version"));
        std::string* version = nullptr;
        int runNo = 0;
        tree->SetBranchAddress("wct_version", &version);
        tree->SetBranchAddress("runNo", &runNo);
        tree->GetEntry(0);
        REQUIRE(version);
        CHECK(*version == WIRECELL_VERSION);
        CHECK(!version->empty());
        CHECK(runNo == 5);
        tree->ResetBranchAddresses();
        delete version;
    }
    std::filesystem::remove(file);
}

TEST_CASE("run version in the file: PdvdMagnifyTrackingVisitor (STM stage)") { check_version("PdvdMagnifyTrackingVisitor"); }

TEST_CASE("run version in the file: PdvdPrMagnifyTrackingVisitor (PR stage)") { check_version("PdvdPrMagnifyTrackingVisitor"); }
