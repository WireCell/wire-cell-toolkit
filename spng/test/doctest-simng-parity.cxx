/** @file doctest-simng-parity.cxx
    @brief Parity of the simng dense chain with gen's DepoTransform (and
    Digitizer) on the ProtoDUNE-SP geometry.

    gen and sigproc components are created through the plugin factory at
    run time (spng does not link to them).  Requires WIRECELL_PATH to provide
    wire-cell-data and the toolkit cfg/.
 */
#include "WireCellSpng/SimTools.h"
#include "WireCellSpng/SimpleTorchTensorSet.h"
#include "WireCellSpng/SimpleTorchTensor.h"
#include "WireCellSpng/ITorchTensorSetFilter.h"
#include "WireCellSpng/Sim/Digitize.h"
#include "WireCellSpng/Testing.h"

#include "WireCellUtil/PluginManager.h"
#include "WireCellUtil/Persist.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/Units.h"
#include "WireCellIface/IConfigurable.h"
#include "WireCellIface/IAnodePlane.h"
#include "WireCellIface/IDepoFramer.h"
#include "WireCellIface/IFrameFilter.h"
#include "WireCellIface/IDepoSetFilter.h"
#include "WireCellIface/IDFT.h"
#include "WireCellAux/SimpleDepo.h"
#include "WireCellAux/SimpleDepoSet.h"
#include "WireCellAux/SimpleFrame.h"
#include "WireCellAux/SimpleTrace.h"
#include "WireCellUtil/cnpy.h"
#include "WireCellSpng/Sim/Depos.h"

#include <map>
#include <random>

using namespace WireCell;
using namespace WireCell::SPNG;
using torch::indexing::Slice;

namespace {

    const double tick = 0.5 * units::us;
    const int nticks = 2000;
    const double readout = nticks * tick;
    const double drift_speed = 1.6 * units::mm / units::us;

    void cfgit(const std::string& tn, std::function<void(Configuration&)> mod)
    {
        auto icfg = Factory::lookup_tn<IConfigurable>(tn);
        auto cfg = icfg->default_configuration();
        mod(cfg);
        icfg->configure(cfg);
    }

    bool g_configured = false;

    /// Configure shared gen/sigproc/simng components once.
    void setup()
    {
        if (g_configured) return;
        g_configured = true;
        auto& pm = PluginManager::instance();
        pm.add("WireCellAux");
        pm.add("WireCellGen");
        pm.add("WireCellSigProc");
        pm.add("WireCellSpng");
        auto params = Persist::load("pgrapher/experiment/pdsp/params.jsonnet");

        // gen finds (does not create) its DFT
        Factory::lookup_tn<IDFT>("FftwDFT");

        cfgit("WireSchemaFile", [&](Configuration& c) {
            c["filename"] = "protodune-wires-larsoft-v4.json.bz2"; });
        cfgit("AnodePlane", [&](Configuration& c) {
            c["ident"] = 0;
            c["wire_schema"] = "WireSchemaFile";
            c["faces"] = params["det"]["volumes"][0]["faces"]; });
        cfgit("FieldResponse", [&](Configuration& c) {
            c["filename"] = params["files"]["fields"][0]; });
        cfgit("ColdElecResponse", [&](Configuration& c) {
            c["gain"] = params["elec"]["gain"];
            c["shaping"] = params["elec"]["shaping"];
            c["postgain"] = params["elec"]["postgain"];
            c["nticks"] = nticks;
            c["tick"] = tick; });
        // Long electronics response, as detectors configure (eg omni rc).
        cfgit("RCResponse", [&](Configuration& c) {
            c["width"] = 1.0 * units::ms;
            c["nticks"] = nticks;
            c["tick"] = tick; });
        Configuration pirs = Json::arrayValue;
        for (int p = 0; p < 3; ++p) {
            const std::string tn = "PlaneImpactResponse:p" + std::to_string(p);
            cfgit(tn, [&](Configuration& c) {
                c["field_response"] = "FieldResponse";
                c["plane"] = p;
                c["short_responses"][0] = "ColdElecResponse";
                c["overall_short_padding"] = 100 * units::us;
                c["long_responses"][0] = "RCResponse";
                c["long_padding"] = 1.5 * units::ms;
                c["nticks"] = nticks;
                c["tick"] = tick; });
            pirs.append(tn);
        }
        cfgit("DepoTransform", [&](Configuration& c) {
            c["anode"] = "AnodePlane";
            c["pirs"] = pirs;
            c["drift_speed"] = drift_speed;
            c["nsigma"] = 3.0;
            c["tick"] = tick;
            c["start_time"] = 0.0;
            c["readout_time"] = readout;
            c["fluctuate"] = false;
            c["first_frame_number"] = 0; });
        for (int p = 0; p < 3; ++p) {
            cfgit("SPNGSimCharge:p" + std::to_string(p), [&](Configuration& c) {
                c["anode"] = "AnodePlane";
                c["face"] = 0;
                c["plane"] = p;
                c["tick"] = tick;
                c["start_time"] = 0.0;
                c["readout_time"] = readout;
                c["drift_speed"] = drift_speed; });
            cfgit("SPNGSimConvolve:p" + std::to_string(p), [&](Configuration& c) {
                c["anode"] = "AnodePlane";
                c["face"] = 0;
                c["plane"] = p;
                c["field_response"] = "FieldResponse";
                c["short_responses"][0] = "ColdElecResponse";
                c["overall_short_padding"] = 100 * units::us;
                c["long_responses"][0] = "RCResponse";
                c["long_padding"] = 1.5 * units::ms;
                c["tick"] = tick; });
        }
    }

    /// Depos at the face-0 response plane, as if already drifted.
    IDepo::vector make_depos(int n, unsigned seed)
    {
        auto params = Persist::load("pgrapher/experiment/pdsp/params.jsonnet");
        const double respx = params["det"]["volumes"][0]["faces"][0]["response"].asDouble();
        std::mt19937 rng(seed);
        std::uniform_real_distribution<double> uy(100*units::mm, 5900*units::mm);
        std::uniform_real_distribution<double> uz(50*units::mm, 2250*units::mm);
        std::uniform_real_distribution<double> ut(50*units::us, 900*units::us);
        std::uniform_real_distribution<double> us(0.0, 2.0*units::mm);
        IDepo::vector depos;
        for (int i = 0; i < n; ++i) {
            // a short track-like cluster per seed point
            const double y = uy(rng), z = uz(rng), t = ut(rng);
            for (int j = 0; j < 20; ++j) {
                Point pos(respx, y + j*1.0*units::mm, z + j*1.5*units::mm);
                depos.push_back(std::make_shared<Aux::SimpleDepo>(
                                    t + j*0.3*units::us, pos, -5000.0, nullptr,
                                    us(rng), us(rng)));
            }
        }
        // include a point source and an edge-of-readout depo
        depos.push_back(std::make_shared<Aux::SimpleDepo>(
                            300*units::us, Point(respx, 3000., 1000.), -1000.0, nullptr, 0.0, 0.0));
        depos.push_back(std::make_shared<Aux::SimpleDepo>(
                            readout - 1*units::us, Point(respx, 3100., 1100.), -1000.0, nullptr,
                            1*units::mm, 1*units::mm));
        return depos;
    }

    /// Dense (nchannels, nticks) of one plane from a gen frame, rows as the
    /// given chids, summing traces of the same channel.
    torch::Tensor gen_dense(const IFrame::pointer& frame, const torch::Tensor& chids)
    {
        std::map<int, int64_t> row;
        for (int64_t i = 0; i < chids.size(0); ++i) {
            row[chids[i].item<int>()] = i;
        }
        auto out = torch::zeros({chids.size(0), (int64_t)nticks}, torch::kFloat64);
        for (const auto& tr : *frame->traces()) {
            auto it = row.find(tr->channel());
            if (it == row.end()) continue;
            const auto& q = tr->charge();
            for (size_t k = 0; k < q.size(); ++k) {
                const int64_t t = tr->tbin() + k;
                if (t < nticks) {
                    out.index_put_({it->second, t}, out.index({it->second, t}).item<double>() + q[k]);
                }
            }
        }
        return out;
    }
}

TEST_SUITE("spng simng parity") {

    TEST_CASE("dense chain reproduces gen DepoTransform") {
        setup();
        auto depos = make_depos(15, 1234);
        auto ds = std::make_shared<Aux::SimpleDepoSet>(0, depos);

        auto dt = Factory::find_tn<IDepoFramer>("DepoTransform");
        IFrame::pointer gframe;
        REQUIRE((*dt)(ds, gframe));
        REQUIRE(gframe);

        auto anode = Factory::find_tn<IAnodePlane>("AnodePlane");
        auto face = SimTools::find_face(anode, 0);

        Configuration md;
        md["datatype"] = "depos";
        md["datapath"] = "/depos/0";
        auto dten = std::make_shared<SimpleTorchTensor>(SimTools::depos_tensor(depos), md);
        auto inset = std::make_shared<SimpleTorchTensorSet>(0, Configuration(),
                                                            ITorchTensor::vector{dten});
        for (int p = 0; p < 3; ++p) {
            CAPTURE(p);
            auto chg = Factory::find_tn<ITorchTensorSetFilter>("SPNGSimCharge:p" + std::to_string(p));
            auto cnv = Factory::find_tn<ITorchTensorSetFilter>("SPNGSimConvolve:p" + std::to_string(p));
            ITorchTensorSet::pointer s1, s2;
            REQUIRE((*chg)(inset, s1));
            REQUIRE((*cnv)(s1, s2));
            ITorchTensor::pointer traces, chids;
            for (const auto& t : *s2->tensors()) {
                auto dtype = t->metadata()["datatype"].asString();
                if (dtype == "traces") traces = t;
                if (dtype == "chids") chids = t;
            }
            REQUIRE(traces);
            REQUIRE(chids);
            auto mine = traces->tensor().to(torch::kFloat64);
            auto ref = gen_dense(gframe, chids->tensor());
            REQUIRE(mine.sizes() == ref.sizes());
            const double scale = ref.abs().max().item<double>();
            const double diff = (mine - ref).abs().max().item<double>();
            MESSAGE("plane " << p << " max|gen| = " << scale << " max|diff| = " << diff
                    << " sum gen " << ref.sum().item<double>()
                    << " sum simng " << mine.sum().item<double>());
            CHECK(scale > 0);
            CHECK(diff < 1e-4 * scale);
        }
    }

    TEST_CASE("digitize reproduces gen Digitizer") {
        setup();
        auto params = Persist::load("pgrapher/experiment/pdsp/params.jsonnet");
        cfgit("Digitizer", [&](Configuration& c) {
            c["anode"] = "AnodePlane";
            c["gain"] = 1.0;
            c["resolution"] = 12;
            c["round"] = true;
            c["fullscale"][0] = 0.2 * units::volt;
            c["fullscale"][1] = 1.6 * units::volt;
            c["baselines"][0] = 1.0 * units::volt;
            c["baselines"][1] = 1.0 * units::volt;
            c["baselines"][2] = 0.5 * units::volt; });
        auto digi = Factory::find_tn<IFrameFilter>("Digitizer");
        auto anode = Factory::find_tn<IAnodePlane>("AnodePlane");
        auto face = SimTools::find_face(anode, 0);
        auto plane = SimTools::find_plane(face, 2);
        auto chids = SimTools::plane_chids(plane);
        const int64_t R = 10, T = 300;
        auto gen = torch::make_generator<torch::CPUGeneratorImpl>(5);
        auto volts = torch::randn({R, T}, gen, torch::kFloat64) * 0.3 * units::volt;
        ITrace::vector traces;
        for (int64_t r = 0; r < R; ++r) {
            std::vector<float> v(T);
            for (int64_t t = 0; t < T; ++t) v[t] = volts.index({r, t}).item<double>();
            traces.push_back(std::make_shared<Aux::SimpleTrace>(chids[r].item<int>(), 0, v));
        }
        IFrame::pointer in = std::make_shared<Aux::SimpleFrame>(0, 0.0, traces, tick), out;
        REQUIRE((*digi)(in, out));
        Sim::DigitizeParams dp;
        dp.gain = 1.0; dp.resolution = 12;
        dp.fs_lo = 0.2 * units::volt; dp.fs_hi = 1.6 * units::volt;
        dp.round = true;
        // use the float32 values gen saw
        auto mine = Sim::digitize(volts.to(torch::kFloat32).to(torch::kFloat64),
                                  torch::tensor(0.5 * units::volt, torch::kFloat64), dp);
        std::map<int, int64_t> row;
        for (int64_t r = 0; r < R; ++r) row[chids[r].item<int>()] = r;
        int64_t ndiff = 0;
        for (const auto& tr : *out->traces()) {
            const auto r = row[tr->channel()];
            const auto& q = tr->charge();
            for (int64_t t = 0; t < T; ++t) {
                if (q[t] != mine.index({r, t}).item<double>()) {
                    if (ndiff < 5) {
                        MESSAGE("ch " << tr->channel() << " t " << t << " v " << volts.index({r,t}).item<double>()
                                << " gen " << q[t] << " simng " << mine.index({r, t}).item<double>());
                    }
                    ++ndiff;
                }
            }
        }
        CHECK(ndiff == 0);
    }

    /// Run noise generation for both and compare statistics.
    TEST_CASE("noise matches gen IncoherentAddNoise statistically") {
        setup();
        auto params = Persist::load("pgrapher/experiment/pdsp/params.jsonnet");
        cfgit("Random", [&](Configuration& c) { c["seeds"][0] = 1; c["seeds"][1] = 2; });
        cfgit("EmpiricalNoiseModel", [&](Configuration& c) {
            c["anode"] = "AnodePlane";
            c["spectra_file"] = params["files"]["noise"];
            c["chanstat"] = "";
            c["nsamples"] = nticks;
            c["period"] = tick; });
        cfgit("IncoherentAddNoise", [&](Configuration& c) {
            c["model"] = "EmpiricalNoiseModel";
            c["nsamples"] = nticks;
            c["rng"] = "Random";
            c["dft"] = "FftwDFT"; });
        for (bool recycle : {true, false}) {
            const std::string tn = recycle ? "SPNGSimNoise:recycled" : "SPNGSimNoise:fresh";
            cfgit(tn, [&](Configuration& c) {
                c["models"][0] = "EmpiricalNoiseModel";
                c["nsamples"] = nticks;
                c["recycle"] = recycle;
                c["seed"] = 42; });
        }
        auto anode = Factory::find_tn<IAnodePlane>("AnodePlane");
        auto face = SimTools::find_face(anode, 0);
        auto gadd = Factory::find_tn<IFrameFilter>("IncoherentAddNoise");

        for (int p : {0, 2}) {
            CAPTURE(p);
            auto [chids, w2r] = SimTools::channel_rows(
                SimTools::plane_chids(SimTools::find_plane(face, p)));
            const int64_t R = chids.size(0);
            ITrace::vector traces;
            for (int64_t r = 0; r < R; ++r) {
                traces.push_back(std::make_shared<Aux::SimpleTrace>(
                                     chids[r].item<int>(), 0, std::vector<float>(nticks, 0.0f)));
            }
            IFrame::pointer in = std::make_shared<Aux::SimpleFrame>(0, 0.0, traces, tick), gout;
            REQUIRE((*gadd)(in, gout));
            auto gen = gen_dense(gout, chids);

            Configuration tmd, cmd;
            tmd["datatype"] = "traces";
            tmd["datapath"] = "/x/traces";
            tmd["plane"] = p;
            cmd["datatype"] = "chids";
            cmd["datapath"] = "/x/chids";
            ITorchTensor::vector tens{
                std::make_shared<SimpleTorchTensor>(torch::zeros({R, (int64_t)nticks}, torch::kFloat32), tmd),
                std::make_shared<SimpleTorchTensor>(chids, cmd)};
            auto inset = std::make_shared<SimpleTorchTensorSet>(0, Configuration(), tens);

            // mean amplitude spectrum in 40 frequency bands below Nyquist
            auto bands = [](const torch::Tensor& w) {
                auto amp = torch::fft::rfft(w.to(torch::kFloat64), {}, 1).abs().mean(0);
                const int64_t nb = 40, n = amp.size(0) - 1;
                return amp.narrow(0, 1, (n / nb) * nb).view({nb, -1}).mean(1);
            };
            auto gb = bands(gen);
            const double grms = gen.pow(2).mean().sqrt().item<double>();
            for (const std::string tn : {"SPNGSimNoise:recycled", "SPNGSimNoise:fresh"}) {
                CAPTURE(tn);
                auto node = Factory::find_tn<ITorchTensorSetFilter>(tn);
                ITorchTensorSet::pointer out;
                REQUIRE((*node)(inset, out));
                torch::Tensor mine;
                for (const auto& t : *out->tensors()) {
                    if (t->metadata()["datatype"].asString() == "traces") mine = t->tensor();
                }
                REQUIRE(mine.defined());
                const double mrms = mine.to(torch::kFloat64).pow(2).mean().sqrt().item<double>();
                auto mb = bands(mine);
                const double worst = (mb / gb - 1.0).abs().max().item<double>();
                MESSAGE("plane " << p << " " << tn << " rms gen " << grms << " simng " << mrms
                        << " worst band ratio dev " << worst);
                // Recycled normals correlate channels, so one realization
                // fluctuates at the percent level.
                CHECK(std::abs(mrms / grms - 1.0) < 0.03);
                CHECK(worst < 0.05);
            }
        }
    }

    /// Run a chain of tensor set filters.
    ITorchTensorSet::pointer run_chain(ITorchTensorSet::pointer in, const std::vector<std::string>& tns)
    {
        for (const auto& tn : tns) {
            auto node = Factory::find_tn<ITorchTensorSetFilter>(tn);
            ITorchTensorSet::pointer out;
            REQUIRE((*node)(in, out));
            in = out;
        }
        return in;
    }

    torch::Tensor of_type(const ITorchTensorSet::pointer& ts, const std::string& dt)
    {
        for (const auto& t : *ts->tensors()) {
            if (t->metadata()["datatype"].asString() == dt) return t->tensor();
        }
        return torch::Tensor();
    }

    TEST_CASE("noise with an anode applies only to that anode's traces") {
        setup();
        auto params = Persist::load("pgrapher/experiment/pdsp/params.jsonnet");
        cfgit("EmpiricalNoiseModel:anodesel", [&](Configuration& c) {
            c["anode"] = "AnodePlane";
            c["spectra_file"] = params["files"]["noise"];
            c["chanstat"] = "";
            c["nsamples"] = nticks;
            c["period"] = tick; });
        cfgit("SPNGSimNoise:anodesel", [&](Configuration& c) {
            c["models"][0] = "EmpiricalNoiseModel:anodesel";
            c["nsamples"] = nticks;
            c["anode"] = 0;
            c["seed"] = 7; });
        auto anode = Factory::find_tn<IAnodePlane>("AnodePlane");
        auto [chids, w2r] = SimTools::channel_rows(
            SimTools::plane_chids(SimTools::find_plane(SimTools::find_face(anode, 0), 2)));
        const int64_t R = chids.size(0);
        ITorchTensor::vector tens;
        for (int a : {0, 1}) {
            const std::string base = "/sim/" + std::to_string(a) + "/-1/2/signal/";
            Configuration tmd, cmd;
            tmd["datatype"] = "traces";
            tmd["datapath"] = base + "traces";
            tmd["anode"] = a;
            tmd["plane"] = 2;
            cmd["datatype"] = "chids";
            cmd["datapath"] = base + "chids";
            cmd["anode"] = a;
            tens.push_back(std::make_shared<SimpleTorchTensor>(
                               torch::zeros({R, (int64_t)nticks}, torch::kFloat32), tmd));
            tens.push_back(std::make_shared<SimpleTorchTensor>(chids, cmd));
        }
        auto inset = std::make_shared<SimpleTorchTensorSet>(0, Configuration(), tens);
        auto out = run_chain(inset, {"SPNGSimNoise:anodesel"});
        int ntraces = 0;
        for (const auto& t : *out->tensors()) {
            const auto& md = t->metadata();
            if (md["datatype"].asString() != "traces") continue;
            ++ntraces;
            const double rms = t->tensor().to(torch::kFloat64).pow(2).mean().sqrt().item<double>();
            CAPTURE(md["datapath"].asString());
            if (md["anode"].asInt() == 0) CHECK(rms > 0);
            else CHECK(rms == 0);
        }
        CHECK(ntraces == 2);
    }

    TEST_CASE("splat reproduces gen DepoFluxSplat") {
        setup();
        auto depos = make_depos(15, 4321);
        auto ds = std::make_shared<Aux::SimpleDepoSet>(0, depos);
        Configuration md;
        md["datatype"] = "depos";
        md["datapath"] = "/depos/0";
        auto dten = std::make_shared<SimpleTorchTensor>(SimTools::depos_tensor(depos), md);
        auto inset = std::make_shared<SimpleTorchTensorSet>(0, Configuration(),
                                                            ITorchTensor::vector{dten});
        // without and with extra smearing
        for (auto [sl, st] : std::vector<std::pair<double, double>>{{0.0, 0.0}, {2.0, 0.5}}) {
            CAPTURE(sl);
            const std::string sfx = sl > 0 ? "smear" : "plain";
            // sparse: one trace per depo and wire, summed below (gen's dense
            // accumulator drops patches inside a channel's existing range)
            cfgit("DepoFluxSplat:" + sfx, [&](Configuration& c) {
                c["anode"] = "AnodePlane";
                c["field_response"] = "FieldResponse";
                c["tick"] = tick;
                c["window_start"] = 0.0;
                c["window_duration"] = readout;
                c["sparse"] = true;
                c["nsigma"] = 3.0;
                c["smear_long"] = sl;
                c["smear_tran"] = st; });
            auto dfs = Factory::find_tn<IDepoFramer>("DepoFluxSplat:" + sfx);
            IFrame::pointer gframe;
            REQUIRE((*dfs)(ds, gframe));
            REQUIRE(gframe);
            for (int p = 0; p < 3; ++p) {
                CAPTURE(p);
                const std::string tn = "SPNGSimSplat:" + sfx + std::to_string(p);
                cfgit(tn, [&](Configuration& c) {
                    c["anode"] = "AnodePlane";
                    c["face"] = 0;
                    c["plane"] = p;
                    c["field_response"] = "FieldResponse";
                    c["tick"] = tick;
                    c["window_start"] = 0.0;
                    c["window_duration"] = readout;
                    c["smear_long"] = sl;
                    c["smear_tran"] = st; });
                auto out = run_chain(inset, {tn});
                auto mine = of_type(out, "traces").to(torch::kFloat64);
                auto chids = of_type(out, "chids");
                REQUIRE(mine.defined());
                auto ref = gen_dense(gframe, chids);
                REQUIRE(mine.sizes() == ref.sizes());
                const double scale = ref.abs().max().item<double>();
                const double diff = (mine - ref).abs().max().item<double>();
                MESSAGE(sfx << " plane " << p << " max|gen| = " << scale << " max|diff| = " << diff
                        << " sum gen " << ref.sum().item<double>()
                        << " sum simng " << mine.sum().item<double>());
                CHECK(scale > 0);
                CHECK(diff < 1e-5 * scale);  // gen patches are float
            }
        }
    }

    TEST_CASE("block chain agrees with dense chain") {
        setup();
        auto depos = make_depos(15, 1234);
        Configuration md;
        md["datatype"] = "depos";
        md["datapath"] = "/depos/0";
        auto dten = std::make_shared<SimpleTorchTensor>(SimTools::depos_tensor(depos), md);
        auto inset = std::make_shared<SimpleTorchTensorSet>(0, Configuration(),
                                                            ITorchTensor::vector{dten});
        // the same depos as zero-length segments
        auto dt = dten->tensor();
        namespace DC = Sim::DepoCol;
        auto seg = torch::stack({dt.select(1, DC::q),
                                 dt.select(1, DC::t), dt.select(1, DC::x), dt.select(1, DC::y), dt.select(1, DC::z),
                                 dt.select(1, DC::t), dt.select(1, DC::x), dt.select(1, DC::y), dt.select(1, DC::z),
                                 dt.select(1, DC::L), dt.select(1, DC::T)}, 1);
        Configuration smd;
        smd["datatype"] = "segments";
        smd["datapath"] = "/segments/0";
        auto segset = std::make_shared<SimpleTorchTensorSet>(
            0, Configuration(), ITorchTensor::vector{std::make_shared<SimpleTorchTensor>(seg, smd)});

        for (int p = 0; p < 3; ++p) {
            CAPTURE(p);
            const std::string ps = std::to_string(p);
            for (int bs : {0, 7}) {
                cfgit("SPNGSimBlockCharge:p" + ps + "b" + std::to_string(bs), [&](Configuration& c) {
                    c["anode"] = "AnodePlane";
                    c["plane"] = p;
                    c["tick"] = tick;
                    c["readout_time"] = readout;
                    c["drift_speed"] = drift_speed;
                    c["batch_size"] = bs; });
            }
            cfgit("SPNGSimBlockConvolve:p" + ps, [&](Configuration& c) {
                c["plane"] = p;
                c["short_responses"][0] = "ColdElecResponse";
                c["tick"] = tick;
                c["batch_size"] = 5; });
            cfgit("SPNGSimBlockToTraces:p" + ps, [&](Configuration& c) {
                c["anode"] = "AnodePlane";
                c["plane"] = p;
                c["long_responses"][0] = "RCResponse";
                c["long_padding"] = 1.5 * units::ms;
                c["tick"] = tick; });

            auto dense = of_type(run_chain(inset, {"SPNGSimCharge:p" + ps, "SPNGSimConvolve:p" + ps}),
                                 "traces").to(torch::kFloat64);
            auto blk0set = run_chain(inset, {"SPNGSimBlockCharge:p" + ps + "b0",
                                             "SPNGSimBlockConvolve:p" + ps,
                                             "SPNGSimBlockToTraces:p" + ps});
            // consumed intermediates (charge and signal blocks) are dropped
            CHECK(!of_type(blk0set, "block").defined());
            CHECK(!of_type(blk0set, "location").defined());
            CHECK(of_type(blk0set, "depos").defined());
            auto blk0 = of_type(blk0set, "traces");
            auto blk7 = of_type(run_chain(inset, {"SPNGSimBlockCharge:p" + ps + "b7",
                                                  "SPNGSimBlockConvolve:p" + ps,
                                                  "SPNGSimBlockToTraces:p" + ps}), "traces");
            auto blks = of_type(run_chain(segset, {"SPNGSimBlockCharge:p" + ps + "b0",
                                                   "SPNGSimBlockConvolve:p" + ps,
                                                   "SPNGSimBlockToTraces:p" + ps}), "traces");
            REQUIRE(blk0.sizes() == dense.sizes());
            const double scale = dense.abs().max().item<double>();
            const double dbatch = (blk0 - blk7).abs().max().item<double>();
            const double ddense = (blk0 - dense).abs().max().item<double>();
            const double dseg = (blks - blk0).abs().max().item<double>();
            const double sd = dense.sum().item<double>(), sb = blk0.sum().item<double>();
            MESSAGE("plane " << p << " block vs dense max|diff|/max " << ddense/scale
                    << " batch " << dbatch/scale << " segments vs depos " << dseg/scale
                    << " sums " << sd << " " << sb);
            // Batching changes box sizes (set by the widest depo of a batch)
            // and so the 3-sigma truncation, a 1e-3 level effect.
            CHECK(dbatch < 2e-3 * scale);
            // impact-bin centered charge with bin-averaged response vs gen's
            // linear split between impact positions: a sub-impact difference
            CHECK(ddense < 0.05 * scale);
            // 2-point Gauss-Legendre on Gaussians narrower than a bin is
            // coarse (as in tred): percent-level local differences.
            CHECK(dseg < 0.1 * scale);
            if (p == 2) {
                CHECK(std::abs(sb / sd - 1.0) < 1e-3);
            }
        }
    }

    TEST_CASE("pixel block chain conserves response integral") {
        setup();
        // Synthetic ND-LAr-like quadrant: (h, h, nt) with all response at t=0.
        const int h = 15, nt = 5, nimp = 10;  // full 30x30: 3x3 pixels (odd)
        std::vector<float> raw(h * h * nt, 0.0f);
        for (int i = 0; i < h; ++i)
            for (int j = 0; j < h; ++j)
                raw[(i * h + j) * nt] = 1.0f;
        const std::string fname = "/tmp/simng-pixel-quadrant.npy";
        cnpy::npy_save(fname, raw.data(), {(size_t)h, (size_t)h, (size_t)nt}, "w");
        cfgit("SPNGSimBlockCharge:pix", [&](Configuration& c) {
            c["geometry"] = "pixel";
            c["pixel_origin"][0] = 0.0; c["pixel_origin"][1] = 0.0;
            c["npixels"][0] = 100; c["npixels"][1] = 100;
            c["nimp"] = nimp;
            c["tick"] = 50 * units::ns;
            c["readout_time"] = 100 * units::us;
            c["chunk"][0] = 2; c["chunk"][1] = 2; c["chunk"][2] = 32; });
        cfgit("SPNGSimBlockConvolve:pix", [&](Configuration& c) {
            c["geometry"] = "pixel";
            c["response_file"] = fname;
            c["nimp"] = nimp; });
        // two segments and a depo-like point segment, already at the anode
        auto seg = torch::tensor({{1000., 10e3, 0., 50., 60., 12e3, 0., 58., 61., 0.5, 0.4},
                                  {500., 30e3, 0., 120., 100., 30.5e3, 0., 121., 103., 0.3, 0.3},
                                  {100., 50e3, 0., 200., 200., 50e3, 0., 200., 200., 0.2, 0.2}},
                                 torch::kFloat64);
        Configuration smd;
        smd["datatype"] = "segments";
        smd["datapath"] = "/segments/0";
        auto segset = std::make_shared<SimpleTorchTensorSet>(
            0, Configuration(), ITorchTensor::vector{std::make_shared<SimpleTorchTensor>(seg, smd)});
        auto qout = run_chain(segset, {"SPNGSimBlockCharge:pix"});
        auto q = of_type(qout, "block");
        REQUIRE(q.defined());
        CHECK(q.dim() == 4);
        CHECK(q.sum().item<double>() == doctest::Approx(1600.0).epsilon(1e-3));
        auto iout = run_chain(qout, {"SPNGSimBlockConvolve:pix"});
        auto cur = of_type(iout, "block");
        REQUIRE(cur.defined());
        // each lace kernel sums to npx^2 = 9
        CHECK(cur.sum().item<double>() == doctest::Approx(9 * 1600.0).epsilon(1e-3));
        std::remove(fname.c_str());
    }

    TEST_CASE("drift reproduces gen Drifter") {
        setup();
        auto params = Persist::load("pgrapher/experiment/pdsp/params.jsonnet");
        auto faces = params["det"]["volumes"][0]["faces"];
        Configuration xregions = Json::arrayValue;
        xregions.append(faces[0]);
        const double DL = 7.2 * units::centimeter2 / units::second;
        const double DT = 12.0 * units::centimeter2 / units::second;
        const double lifetime = 8 * units::ms;
        cfgit("Drifter", [&](Configuration& c) {
            c["xregions"] = xregions;
            c["DL"] = DL; c["DT"] = DT; c["lifetime"] = lifetime;
            c["drift_speed"] = drift_speed;
            c["fluctuate"] = false; });
        cfgit("DepoSetDrifter", [&](Configuration& c) { c["drifter"] = "Drifter"; });
        cfgit("SPNGSimDrifter", [&](Configuration& c) {
            c["xregions"] = xregions;
            c["DL"] = DL; c["DT"] = DT; c["lifetime"] = lifetime;
            c["drift_speed"] = drift_speed;
            c["fluctuate"] = false; });

        // depos spread over the drift volume, the near region and outside
        const double ax = faces[0]["anode"].asDouble();
        const double cx = faces[0]["cathode"].asDouble();
        std::mt19937 rng(7);
        std::uniform_real_distribution<double> ux(ax - 100, cx + 100), uy(0, 6000), ut(0, 1000*units::us);
        IDepo::vector depos;
        for (int i = 0; i < 500; ++i) {
            depos.push_back(std::make_shared<Aux::SimpleDepo>(
                                ut(rng), Point(ux(rng), uy(rng), uy(rng)/3), -1000.0 - i, nullptr, 0.1, 0.2));
        }
        auto gdrift = Factory::find_tn<IDepoSetFilter>("DepoSetDrifter");
        IDepoSet::pointer gout;
        REQUIRE((*gdrift)(std::make_shared<Aux::SimpleDepoSet>(0, depos), gout));

        Configuration md;
        md["datatype"] = "depos";
        md["datapath"] = "/depos/0";
        auto inset = std::make_shared<SimpleTorchTensorSet>(
            0, Configuration(),
            ITorchTensor::vector{std::make_shared<SimpleTorchTensor>(SimTools::depos_tensor(depos), md)});
        auto out = run_chain(inset, {"SPNGSimDrifter"});
        auto mine = of_type(out, "depos");
        auto index = of_type(out, "index");
        REQUIRE(mine.defined());
        REQUIRE(index.defined());
        REQUIRE(mine.size(0) == (int64_t)gout->depos()->size());
        CHECK(mine.size(0) > 100);
        CHECK(mine.size(0) < 500);
        // match gen output to its input via the prior depo
        std::map<const IDepo*, int64_t> in_row;
        for (size_t i = 0; i < depos.size(); ++i) in_row[depos[i].get()] = i;
        std::map<int64_t, int64_t> out_row;
        for (int64_t r = 0; r < index.size(0); ++r) out_row[index[r].item<int64_t>()] = r;
        double worst = 0;
        for (const auto& gd : *gout->depos()) {
            auto it = in_row.find(gd->prior().get());
            REQUIRE(it != in_row.end());
            auto ot = out_row.find(it->second);
            REQUIRE(ot != out_row.end());
            auto row = mine[ot->second];
            namespace C = Sim::DepoCol;
            worst = std::max(worst, std::abs(row[C::t].item<double>() - gd->time()) / units::ns);
            worst = std::max(worst, std::abs(row[C::q].item<double>() - gd->charge()));
            worst = std::max(worst, std::abs(row[C::x].item<double>() - gd->pos().x()));
            worst = std::max(worst, std::abs(row[C::L].item<double>() - gd->extent_long()));
            worst = std::max(worst, std::abs(row[C::T].item<double>() - gd->extent_tran()));
        }
        MESSAGE("drift: " << mine.size(0) << " depos, worst abs diff " << worst);
        CHECK(worst < 1e-6);
    }

    TEST_CASE("simng chains agree on CPU and GPU") {
        if (! torch::cuda::is_available()) {
            MESSAGE("no CUDA, skipping");
            return;
        }
        setup();
        auto depos = make_depos(15, 99);
        Configuration md;
        md["datatype"] = "depos";
        md["datapath"] = "/depos/0";
        auto inset = std::make_shared<SimpleTorchTensorSet>(
            0, Configuration(),
            ITorchTensor::vector{std::make_shared<SimpleTorchTensor>(SimTools::depos_tensor(depos), md)});
        // float (default, gen's precision): rounding-level agreement;
        // double: CPU and GPU agree to ~1e-15.
        for (const std::string prec : {"float", "double"}) {
            CAPTURE(prec);
            for (const std::string dev : {"cpu", "gpu"}) {
                const std::string sfx = prec + dev;
                cfgit("SPNGSimCharge:" + sfx, [&](Configuration& c) {
                    c["anode"] = "AnodePlane"; c["plane"] = 1; c["tick"] = tick; c["precision"] = prec;
                    c["readout_time"] = readout; c["drift_speed"] = drift_speed; c["device"] = dev; });
                cfgit("SPNGSimConvolve:" + sfx, [&](Configuration& c) {
                    c["anode"] = "AnodePlane"; c["plane"] = 1; c["precision"] = prec;
                    c["short_responses"][0] = "ColdElecResponse"; c["tick"] = tick; c["device"] = dev; });
                cfgit("SPNGSimBlockCharge:" + sfx, [&](Configuration& c) {
                    c["anode"] = "AnodePlane"; c["plane"] = 1; c["tick"] = tick; c["precision"] = prec;
                    c["readout_time"] = readout; c["drift_speed"] = drift_speed; c["device"] = dev; });
                cfgit("SPNGSimBlockConvolve:" + sfx, [&](Configuration& c) {
                    c["plane"] = 1; c["short_responses"][0] = "ColdElecResponse"; c["tick"] = tick;
                    c["precision"] = prec; c["device"] = dev; });
                cfgit("SPNGSimBlockToTraces:" + sfx, [&](Configuration& c) {
                    c["anode"] = "AnodePlane"; c["plane"] = 1; c["device"] = dev; });
            }
            auto chain = [&](const std::vector<std::string>& types, const std::string& dev) {
                std::vector<std::string> tns;
                for (const auto& t : types) tns.push_back(t + ":" + prec + dev);
                return of_type(run_chain(inset, tns), "traces").to(torch::kFloat64);
            };
            const std::vector<std::string> dense{"SPNGSimCharge", "SPNGSimConvolve"};
            const std::vector<std::string> block{"SPNGSimBlockCharge", "SPNGSimBlockConvolve",
                                                 "SPNGSimBlockToTraces"};
            auto dc = chain(dense, "cpu"), dg = chain(dense, "gpu");
            auto bc = chain(block, "cpu"), bg = chain(block, "gpu");
            CHECK(dg.device().is_cuda());
            CHECK(bg.device().is_cuda());
            const double sd = dc.abs().max().item<double>();
            const double sb = bc.abs().max().item<double>();
            const double ed = (dc - dg.cpu()).abs().max().item<double>();
            const double eb = (bc - bg.cpu()).abs().max().item<double>();
            MESSAGE(prec << " cpu vs gpu: dense " << ed/sd << " block " << eb/sb);
            const double tol = prec == "float" ? 1e-5 : 1e-9;
            CHECK(ed < tol * sd);
            CHECK(eb < tol * sb);
        }
    }

    TEST_CASE("batched dense convolution equals per-member convolution") {
        setup();
        // PDSP anodes are single-faced: batch APA0's face 0 with APA1's
        // face 1 (the same response, as for faces of one anode).
        // make_depos() puts depos at APA0's response plane; mirror a second
        // set to APA1's.
        auto params = Persist::load("pgrapher/experiment/pdsp/params.jsonnet");
        const double respx1 = params["det"]["volumes"][1]["faces"][1]["response"].asDouble();
        static bool a1 = false;
        if (! a1) {
            a1 = true;
            cfgit("AnodePlane:a1", [&](Configuration& c) {
                c["ident"] = 1;
                c["wire_schema"] = "WireSchemaFile";
                c["faces"] = params["det"]["volumes"][1]["faces"]; });
        }
        const std::vector<std::string> anodes{"AnodePlane", "AnodePlane:a1"};
        auto depos = make_depos(10, 4321);
        for (const auto& d : make_depos(8, 8765)) {
            const auto p = d->pos();
            depos.push_back(std::make_shared<Aux::SimpleDepo>(
                                d->time(), Point(respx1, p.y(), p.z()), d->charge(), nullptr,
                                d->extent_long(), d->extent_tran()));
        }
        Configuration md;
        md["datatype"] = "depos";
        md["datapath"] = "/depos/0";
        auto inset = std::make_shared<SimpleTorchTensorSet>(
            0, Configuration(),
            ITorchTensor::vector{std::make_shared<SimpleTorchTensor>(SimTools::depos_tensor(depos), md)});

        for (const std::string prec : {"float", "double"}) {
            CAPTURE(prec);
            auto common = [&](Configuration& c) {
                c["anode"] = "AnodePlane"; c["plane"] = 1; c["precision"] = prec;
                c["field_response"] = "FieldResponse";
                c["short_responses"][0] = "ColdElecResponse";
                c["long_responses"][0] = "RCResponse";
                c["tick"] = tick; };
            for (int f = 0; f < 2; ++f) {
                const std::string sfx = "bf" + std::to_string(f) + prec;
                cfgit("SPNGSimCharge:" + sfx, [&](Configuration& c) {
                    c["anode"] = anodes[f]; c["face"] = f; c["plane"] = 1; c["tick"] = tick;
                    c["precision"] = prec; c["readout_time"] = readout;
                    c["drift_speed"] = drift_speed; });
                cfgit("SPNGSimConvolve:" + sfx, [&](Configuration& c) {
                    common(c); c["anode"] = anodes[f]; c["face"] = f; });
            }
            // One node for both members: one at a time (nbatch 0, the
            // TensorForward meaning), batched (nbatch 2), and batched with
            // whole-plane DFT sizes.
            const std::vector<std::pair<int, std::string>> variants{{0, "snap"}, {2, "snap"}, {2, "plane"}};
            for (const auto& [nb, shape] : variants) {
                cfgit("SPNGSimConvolve:bb" + std::to_string(nb) + shape + prec, [&](Configuration& c) {
                    common(c);
                    for (int f = 0; f < 2; ++f) {
                        c["members"][f]["anode"] = anodes[f];
                        c["members"][f]["face"] = f;
                    }
                    c["nbatch"] = nb;
                    c["dft_shape"] = shape; });
            }
            auto charged = run_chain(inset, {"SPNGSimCharge:bf0" + prec, "SPNGSimCharge:bf1" + prec});
            auto ref = run_chain(charged, {"SPNGSimConvolve:bf0" + prec, "SPNGSimConvolve:bf1" + prec});
            auto traces_by_path = [](const ITorchTensorSet::pointer& ts) {
                std::map<std::string, torch::Tensor> m;
                for (const auto& t : *ts->tensors()) {
                    const auto& tmd = t->metadata();
                    const auto dt = tmd["datatype"].asString();
                    CHECK(dt != "charge");  // consumed inputs are dropped
                    if (dt == "traces" || dt == "chids") m[tmd["datapath"].asString()] = t->tensor();
                }
                return m;
            };
            auto want = traces_by_path(ref);
            REQUIRE(want.size() == 4);  // traces + chids per face
            for (const auto& [nb, shape] : variants) {
                CAPTURE(nb);
                CAPTURE(shape);
                auto got = traces_by_path(run_chain(charged, {"SPNGSimConvolve:bb" + std::to_string(nb) + shape + prec}));
                REQUIRE(got.size() == want.size());
                for (const auto& [path, w] : want) {
                    CAPTURE(path);
                    REQUIRE(got.count(path));
                    const auto& g = got[path];
                    REQUIRE(g.sizes() == w.sizes());
                    if (! w.is_floating_point()) {
                        CHECK(torch::equal(g, w));
                        continue;
                    }
                    const double scale = w.abs().max().item<double>();
                    const double diff = (g.to(torch::kFloat64) - w.to(torch::kFloat64)).abs().max().item<double>();
                    MESSAGE(prec << " nbatch " << nb << " " << shape << " " << path << " peak " << scale
                            << " rel diff " << diff / scale);
                    CHECK(scale > 0);
                    CHECK(diff <= (prec == "float" ? 1e-5 : 1e-9) * scale);
                }
            }
        }
    }
}
