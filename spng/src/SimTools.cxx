/** @file SimTools.cxx
    @brief simng node-side helpers.  See SimTools.h.
 */
#include <set>
#include "WireCellSpng/SimTools.h"

#include "WireCellIface/IFieldResponse.h"
#include "WireCellIface/IWaveform.h"
#include "WireCellIface/IWire.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/FFTBestLength.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/Units.h"
#include "WireCellUtil/Persist.h"
#include "WireCellUtil/cnpy.h"
#include "WireCellSpng/SimpleTorchTensor.h"
#include "WireCellSpng/TdmTools.h"
#include "WireCellUtil/Fmt.h"

#include <cmath>
#include <random>
#include <map>

namespace WireCell::SPNG::SimTools {

    torch::Generator make_generator(torch::Device device, int64_t seed)
    {
        auto gen = at::globalContext().defaultGenerator(device).clone();
        uint64_t s = seed;
        if (seed < 0) {
            std::random_device rd;
            s = ((uint64_t)rd() << 32) ^ rd();
        }
        gen.set_current_seed(s);
        return gen;
    }

    ITorchTensor::vector select_inputs(const TensorIndex& ti, const std::string& datapath,
                                       const std::vector<std::string>& datatypes)
    {
        ITorchTensor::vector ret;
        if (! datapath.empty()) {
            auto ten = ti.at_path(datapath);
            if (ten) ret.push_back(ten);
            return ret;
        }
        for (const auto& ten : ti.tensors()) {
            const auto dt = ten->metadata()["datatype"].asString();
            for (const auto& want : datatypes) {
                if (dt == want) {
                    ret.push_back(ten);
                    break;
                }
            }
        }
        return ret;
    }

    Sim::LacedConvolver::Options conv_options(const std::string& precision,
                                              double cache_mb, double lace_mb)
    {
        Sim::LacedConvolver::Options opt;
        if (precision == "float") opt.dtype = torch::kFloat32;
        else if (precision == "double") opt.dtype = torch::kFloat64;
        else raise<ValueError>("precision must be \"float\" or \"double\", got \"%s\"", precision);
        opt.cache_bytes = (int64_t)(cache_mb * (1 << 20));
        opt.lace_bytes = (int64_t)(lace_mb * (1 << 20));
        return opt;
    }

    TensorIndex without(const TensorIndex& ti, const ITorchTensor::vector& drop)
    {
        std::set<std::string> gone;
        for (const auto& t : drop) {
            gone.insert(t->metadata()["datapath"].asString());
        }
        auto all = ti.tensors();
        bool grew = true;
        while (grew) {          // propagate to descendants
            grew = false;
            for (const auto& t : all) {
                const auto& md = t->metadata();
                const auto dp = md["datapath"].asString();
                if (gone.count(dp)) continue;
                const auto pp = md["parent"].asString();
                if (!pp.empty() && gone.count(pp)) {
                    gone.insert(dp);
                    grew = true;
                }
            }
        }
        ITorchTensor::vector keep;
        for (const auto& t : all) {
            if (!gone.count(t->metadata()["datapath"].asString())) keep.push_back(t);
        }
        return TensorIndex(ti.ident(), ti.metadata(), keep);
    }

    ITorchTensor::pointer find_chids(const TensorIndex& ti, const ITorchTensor::pointer& traces)
    {
        std::string dp = traces->metadata()["datapath"].asString();
        auto slash = dp.rfind('/');
        if (slash != std::string::npos) {
            auto ten = ti.at_path(dp.substr(0, slash) + "/chids");
            if (ten) return ten;
        }
        auto all = ti.of_type("chids");
        if (all.size() == 1) return all[0];
        return nullptr;
    }

    Configuration derive(Configuration md, const Configuration& from,
                         const std::string& datapath_format, const std::string& tag)
    {
        md = TDM::derive_metadata(md, from, "", tag);
        if (! datapath_format.empty()) {
            Configuration scalars;
            for (const auto& key : md.getMemberNames()) {
                const auto& v = md[key];
                if (v.isString() || v.isNumeric() || v.isBool()) {
                    scalars[key] = v;
                }
            }
            md["datapath"] = Fmt::format(datapath_format, scalars);
        }
        return md;
    }

    torch::Tensor load_npy(const std::string& filename)
    {
        const std::string path = Persist::resolve(filename);
        if (path.empty()) {
            raise<IOError>("no such npy file: %s", filename);
        }
        auto arr = cnpy::npy_load(path);
        std::vector<int64_t> shape(arr.shape.begin(), arr.shape.end());
        torch::Tensor t;
        if (arr.word_size == 4) {
            t = torch::from_blob(arr.data<float>(), shape, torch::kFloat32).clone();
        }
        else if (arr.word_size == 8) {
            t = torch::from_blob(arr.data<double>(), shape, torch::kFloat64).clone();
        }
        else {
            raise<ValueError>("unsupported npy word size %d in %s", arr.word_size, path);
        }
        if (arr.fortran_order) {
            std::vector<int64_t> rev(shape.rbegin(), shape.rend());
            std::vector<int64_t> perm;
            for (int64_t d = shape.size() - 1; d >= 0; --d) perm.push_back(d);
            t = t.view(rev).permute(perm).contiguous();
        }
        return t.to(torch::kFloat64);
    }

    ITorchTensor::vector block_tensors(const Sim::Block& block, Configuration md)
    {
        md["datatype"] = "block";
        const std::string dp = md["datapath"].asString();
        Configuration lmd;
        lmd["datatype"] = "location";
        lmd["parent"] = dp;
        lmd["datapath"] = dp + "/location";
        return {std::make_shared<SimpleTorchTensor>(block.data, md),
                std::make_shared<SimpleTorchTensor>(block.location, lmd)};
    }

    Sim::Block tensors_block(const TensorIndex& ti, const ITorchTensor::pointer& block)
    {
        for (const auto& child : ti.children(block)) {
            if (child->metadata()["datatype"].asString() == "location") {
                return Sim::Block(child->tensor(), block->tensor());
            }
        }
        raise<ValueError>("block %s has no location child",
                          block->metadata()["datapath"].asString());
        return Sim::Block();
    }

    ITorchTensor::vector match_plane(const ITorchTensor::vector& tens,
                                     int anode, int face, int plane)
    {
        ITorchTensor::vector ret;
        for (const auto& t : tens) {
            const auto& md = t->metadata();
            auto ok = [&](const char* key, int want) {
                return want < 0 || !md.isMember(key) || md[key].asInt() == want;
            };
            if (ok("anode", anode) && ok("face", face) && ok("plane", plane)) {
                ret.push_back(t);
            }
        }
        return ret;
    }

    IAnodeFace::pointer find_face(const IAnodePlane::pointer& anode, int face)
    {
        auto faces = anode->faces();
        for (const auto& f : faces) {
            if (f && f->ident() == face) return f;
        }
        if (face >= 0 && face < (int)faces.size() && faces[face]) {
            return faces[face];
        }
        raise<ValueError>("anode %d has no face %d", anode->ident(), face);
        return nullptr;
    }

    IWirePlane::pointer find_plane(const IAnodeFace::pointer& face, int plane_index)
    {
        for (const auto& p : face->planes()) {
            if (p->planeid().index() == plane_index) return p;
        }
        raise<ValueError>("face %d has no plane index %d", face->ident(), plane_index);
        return nullptr;
    }

    Sim::PlaneGeom plane_geom(const IWirePlane::pointer& plane)
    {
        const Pimpos* pimpos = plane->pimpos();
        Sim::PlaneGeom g;
        const auto& pd = pimpos->axis(2);
        const auto& org = pimpos->origin();
        for (int i = 0; i < 3; ++i) {
            g.pitch_dir[i] = pd[i];
            g.origin[i] = org[i];
        }
        const auto rb = pimpos->region_binning();
        const auto ib = pimpos->impact_binning();
        g.pmin = rb.min();
        g.pitch = rb.binsize();
        g.nwires = rb.nbins();
        g.nimp = ib.nbins() / rb.nbins();
        return g;
    }

    torch::Tensor plane_chids(const IWirePlane::pointer& plane)
    {
        const auto& wires = plane->wires();
        std::vector<int> chids;
        chids.reserve(wires.size());
        for (const auto& w : wires) {
            chids.push_back(w->channel());
        }
        return torch::tensor(chids, torch::kInt32);
    }

    std::pair<torch::Tensor, torch::Tensor> channel_rows(const torch::Tensor& wire_chids)
    {
        auto wc = wire_chids.to(torch::kCPU).to(torch::kInt64).contiguous();
        const int64_t nw = wc.size(0);
        const int64_t* p = wc.data_ptr<int64_t>();
        std::map<int64_t, int64_t> row;
        std::vector<int> uniq;
        std::vector<int64_t> w2r(nw);
        for (int64_t i = 0; i < nw; ++i) {
            auto it = row.find(p[i]);
            if (it == row.end()) {
                it = row.emplace(p[i], (int64_t)uniq.size()).first;
                uniq.push_back(p[i]);
            }
            w2r[i] = it->second;
        }
        return {torch::tensor(uniq, torch::kInt32), torch::tensor(w2r, torch::kInt64)};
    }

    torch::Tensor sensitive_mask(const torch::Tensor& pos, const IAnodeFace::pointer& face)
    {
        const int64_t N = pos.size(0);
        auto opts = torch::TensorOptions().dtype(torch::kBool).device(pos.device());
        auto bb = face->sensitive();
        if (bb.empty()) {
            return torch::zeros({N}, opts);
        }
        auto ray = bb.bounds();
        auto mask = torch::ones({N}, opts);
        for (int i = 0; i < 3; ++i) {
            const double lo = std::min(ray.first[i], ray.second[i]);
            const double hi = std::max(ray.first[i], ray.second[i]);
            if (lo == hi) continue;
            auto p = pos.select(1, i);
            mask = mask & (p >= lo) & (p <= hi);
        }
        return mask;
    }

    torch::Tensor depos_tensor(const IDepo::vector& depos)
    {
        const int64_t N = depos.size();
        std::vector<double> buf(N * Sim::DepoCol::ncols);
        for (int64_t i = 0; i < N; ++i) {
            const auto& d = depos[i];
            double* row = buf.data() + i * Sim::DepoCol::ncols;
            const auto p = d->pos();
            row[Sim::DepoCol::q] = d->charge();
            row[Sim::DepoCol::t] = d->time();
            row[Sim::DepoCol::x] = p.x();
            row[Sim::DepoCol::y] = p.y();
            row[Sim::DepoCol::z] = p.z();
            row[Sim::DepoCol::L] = d->extent_long();
            row[Sim::DepoCol::T] = d->extent_tran();
        }
        return torch::from_blob(buf.data(), {N, Sim::DepoCol::ncols}, torch::kFloat64).clone();
    }

    std::vector<Sim::DriftRegion> parse_xregions(const Configuration& jxregions)
    {
        auto num = [](const Configuration& j, const char* what) -> double {
            if (j.isNumeric()) return j.asDouble();
            if (j.isObject() && j["x"].isNumeric()) return j["x"].asDouble();
            raise<ValueError>("xregion %s must be a number or {x:...}", what);
            return 0;
        };
        std::vector<Sim::DriftRegion> ret;
        for (const auto& jr : jxregions) {
            if (jr.isNull()) continue;
            ret.push_back(Sim::DriftRegion{num(jr["anode"], "anode"),
                                           num(jr["response"], "response"),
                                           num(jr["cathode"], "cathode")});
        }
        return ret;
    }

    Sim::ImpactTable impact_table(const std::string& field_response, int plane_ident,
                                  const std::vector<std::string>& short_responses,
                                  double overall_short_padding, double tick)
    {
        auto ifr = Factory::find_tn<IFieldResponse>(field_response);
        const auto& fr = ifr->field_response();
        const auto* pr = fr.plane(plane_ident);
        if (!pr) {
            raise<ValueError>("field response %s has no plane %d", field_response, plane_ident);
        }
        const int64_t npaths = pr->paths.size();
        const int64_t nfine = pr->paths[0].current.size();
        auto cur = torch::zeros({npaths, nfine}, torch::kFloat64);
        std::vector<double> pitchpos;
        for (int64_t ip = 0; ip < npaths; ++ip) {
            const auto& path = pr->paths[ip];
            std::vector<double> c(path.current.begin(), path.current.end());
            c.resize(nfine, 0);
            cur[ip] = torch::tensor(c, torch::kFloat64);
            pitchpos.push_back(path.pitchpos);
        }
        // gen rounds the FR period to an integer number of ns
        const double fr_period = std::round(fr.period / units::ns) * units::ns;
        const int64_t n_short = fft_best_length(overall_short_padding / tick);
        std::vector<torch::Tensor> shorts;
        for (const auto& name : short_responses) {
            auto iw = Factory::find_tn<IWaveform>(name);
            if (std::abs(iw->waveform_period() - tick) > 1 * units::ns) {
                raise<ValueError>("short response %s period mismatch", name);
            }
            const auto& w = iw->waveform_samples();
            std::vector<double> v(w.begin(), w.end());
            shorts.push_back(torch::tensor(v, torch::kFloat64));
        }
        auto wf = Sim::gen_path_waveforms(cur, fr_period, tick, shorts, n_short, n_short);
        return Sim::gen_impact_table(wf, pitchpos, pr->pitch);
    }

    torch::Tensor long_response(const std::vector<std::string>& long_responses,
                                int nticks, double tick)
    {
        if (long_responses.empty()) {
            return torch::Tensor();
        }
        const int64_t n_long = fft_best_length(nticks);
        torch::Tensor spec;
        for (const auto& name : long_responses) {
            auto iw = Factory::find_tn<IWaveform>(name);
            if (std::abs(iw->waveform_period() - tick) > 1 * units::ns) {
                raise<ValueError>("long response %s period mismatch", name);
            }
            const auto& w = iw->waveform_samples();
            std::vector<double> v(w.begin(), w.end());
            auto s = torch::fft::rfft(torch::tensor(v, torch::kFloat64), n_long);
            spec = spec.defined() ? spec * s : s;
        }
        return torch::fft::irfft(spec, n_long);
    }

}
