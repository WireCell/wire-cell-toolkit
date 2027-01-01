// Run VertexFinder with both networks on stored events (pr_ml doc 123, O1139), for the comparison with the Python program.  Not a unit test: it needs files.
//
//   check_vertex_finder <first network .ts> <second network .ts> <list> [look] [plain | plain2]      a line of the list: input .npz, output .bin (new)
//
// in:  det (number), nv, cloud, cloud_q, space, space_q, space_c, tracks
// out: doubles, one block after the other, each with its length first: clusters, charges, values of the points, event numbers; cells, values and clusters of the
//      first network's samples; its places (x, y, z, score, 0 voted or 1 single); boxes; the second network's cells per sample; its places.  With "look" also
//      the values of the second network's cells.  plain: both networks without the graph optimisation; plain2: the second one only
#include "WireCellAux/SimpleTensor.h"
#include "WireCellAux/SimpleTensorSet.h"
#include "WireCellClus/VertexFinder.h"
#include "WireCellIface/IConfigurable.h"
#include "WireCellIface/ITensorForward.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/PluginManager.h"
#include "mlpr_npz.h"

#include <sys/resource.h>

#include <chrono>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>

using namespace WireCell;
using namespace WireCell::Clus;

namespace {
    using V = std::vector<double>;
    void put(std::ofstream& o, const V& v)
    {
        const double n = v.size();
        o.write(reinterpret_cast<const char*>(&n), sizeof n);
        o.write(reinterpret_cast<const char*>(v.data()), v.size() * sizeof(double));
    }
    template <typename T>
    void add(V& v, const T& a)
    {
        v.insert(v.end(), a.begin(), a.end());
    }
    double ms(std::chrono::steady_clock::time_point t) { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t).count(); }

    template <typename T>
    ITensor::pointer tensor(const ITensor::shape_t& shape, const std::vector<T>& v)
    {
        static const T none{};
        return std::make_shared<Aux::SimpleTensor>(shape, v.empty() ? &none : v.data());
    }
    ITensorForward::pointer network(const std::string& name, const std::string& file, bool optimize)
    {
        auto net = Factory::lookup<ITensorForward>("TorchTensorSetService", name);
        auto icfg = Factory::find<IConfigurable>("TorchTensorSetService", name);
        auto cfg = icfg->default_configuration();
        cfg["model"] = file;
        cfg["device"] = "cpu";
        if (!optimize) cfg["optimize"] = false;
        icfg->configure(cfg);
        return net;
    }
    std::vector<float> floats(const ITensor::pointer& t)
    {
        if (t->element_type() != typeid(float)) throw std::runtime_error("an answer that is not float32");
        const auto* p = reinterpret_cast<const float*>(t->data());
        return {p, p + t->size() / sizeof(float)};
    }
    std::vector<VertexFinder::Answer> ask(const ITensorForward::pointer& net, const std::vector<VertexFinder::Sample>& samples)
    {
        std::vector<VertexFinder::Answer> out;
        for (const auto& s : samples) {
            const size_t n = s.cells.size(), m = s.point_cell.size();
            std::vector<int64_t> cells;
            for (const auto& c : s.cells) cells.insert(cells.end(), c.begin(), c.end());
            auto in = std::make_shared<ITensor::vector>();
            in->push_back(tensor<int64_t>({n, 3}, cells));
            in->push_back(tensor<int64_t>({3}, {s.shape.begin(), s.shape.end()}));
            in->push_back(tensor<float>({n, s.ncell_values}, s.cell_values));
            in->push_back(tensor<int64_t>({n}, s.cell_cluster));
            in->push_back(tensor<float>({m, VertexFinder::kPointValues + 3}, s.point_values));
            in->push_back(tensor<int64_t>({m}, s.point_cell));
            in->push_back(tensor<float>({1, VertexFinder::kEventValues}, {s.summary.begin(), s.summary.end()}));
            const auto y = net->forward(std::make_shared<Aux::SimpleTensorSet>(0, Configuration(), in));
            if (!y || y->tensors()->size() != 8) throw std::runtime_error("no answer of eight arrays");
            const auto& t = *y->tensors();
            VertexFinder::Answer a;
            a.start = floats(t[0]);
            a.any = floats(t[1]);
            a.offset = floats(t[2]);
            a.event = floats(t[4]).at(0);
            for (float c : floats(t[6])) a.cluster.push_back(std::lround(c));
            a.cluster_start = floats(t[7]);
            out.push_back(std::move(a));
        }
        return out;
    }
    void places(std::ofstream& o, const std::vector<VertexFinder::Place>& places)
    {
        V v;
        for (const auto& p : places) {
            add(v, p.at);
            v.push_back(p.score);
            v.push_back(p.voted ? 0 : 1);
        }
        put(o, v);
    }
    std::vector<VertexFinder::Point3f> points(const std::vector<float>& p)
    {
        std::vector<VertexFinder::Point3f> r;
        for (size_t i = 0; i + 3 <= p.size(); i += 3) r.push_back({p[i], p[i + 1], p[i + 2]});
        return r;
    }
}  // namespace

int main(int argc, char* argv[])
try {
    if (argc < 4) {
        std::cerr << "usage: check_vertex_finder <first network> <second network> <list> [look] [plain | plain2]\n";
        return 2;
    }
    PluginManager::instance().add("WireCellAux");
    PluginManager::instance().add("WireCellPytorch");
    const std::set<std::string> words(argv + 4, argv + argc);
    const auto net1 = network("first", argv[1], !words.count("plain")), net2 = network("second", argv[2], !words.count("plain") && !words.count("plain2"));
    std::ifstream l(argv[3]);
    std::string line, in, out;
    while (std::getline(l, line)) {
        std::istringstream s(line);
        if (!(s >> in >> out)) continue;
        const mlpr_npz::File f(in);
        const auto det = VertexFinder::detector(std::vector<std::string>{"sbnd", "fdhd", "fdvd"}.at(f.ints("det").at(0)));
        VertexTracks::Cloud cloud;
        cloud.points = points(f.get<float>("cloud"));
        cloud.q = f.get<float>("cloud_q");
        cloud.nvertex = f.ints("nv").at(0);
        const auto t = f.get<float>("tracks");
        std::vector<VertexTracks::Row> tracks(t.size() / VertexTracks::kColumns);
        for (size_t i = 0; i < t.size(); ++i) tracks[i / VertexTracks::kColumns][i % VertexTracks::kColumns] = t[i];
        const auto sc = f.ints("space_c");

        auto t0 = std::chrono::steady_clock::now();
        const auto event = VertexFinder::make_event(det, points(f.get<float>("space")), f.get<float>("space_q"), {sc.begin(), sc.end()}, cloud, tracks);
        const double ms_event = ms(t0);
        t0 = std::chrono::steady_clock::now();
        const auto samples1 = VertexFinder::first_samples(det, event);
        const double ms_cells1 = ms(t0);
        t0 = std::chrono::steady_clock::now();
        const auto answers1 = ask(net1, samples1);
        const double ms_net1 = ms(t0);
        t0 = std::chrono::steady_clock::now();
        const auto first = VertexFinder::first_places(samples1, answers1);
        const double ms_places1 = ms(t0);
        t0 = std::chrono::steady_clock::now();
        const auto second = VertexFinder::second_samples(event, first);
        const double ms_cells2 = ms(t0);
        t0 = std::chrono::steady_clock::now();
        const auto answers2 = ask(net2, second.samples);
        const double ms_net2 = ms(t0);
        t0 = std::chrono::steady_clock::now();
        const auto found = VertexFinder::second_places(second, answers2);
        const double ms_places2 = ms(t0);

        std::ofstream o(out, std::ios::binary);
        V v(event.cluster.begin(), event.cluster.end());
        put(o, v);
        put(o, {event.charge.begin(), event.charge.end()});
        v.clear();
        for (const auto& r : event.values) add(v, r);
        put(o, v);
        put(o, {event.summary.begin(), event.summary.end()});
        v.clear();
        for (size_t i = 0; i < samples1.size(); ++i) {
            for (const auto& c : samples1[i].cells) {
                v.push_back(i);
                add(v, c);
            }
        }
        put(o, v);
        put(o, {samples1[0].shape.begin(), samples1[0].shape.end()});
        v.clear();
        for (const auto& x : samples1) add(v, x.cell_values);
        put(o, v);
        v.clear();
        for (const auto& x : samples1) add(v, x.cell_cluster);
        put(o, v);
        places(o, first.places);
        v.clear();
        for (const auto& b : second.boxes) {
            add(v, b.at);
            add(v, b.low);
            add(v, b.high);
        }
        put(o, v);
        v.clear();
        for (const auto& x : second.samples) v.push_back(x.cells.size());
        put(o, v);
        places(o, found);
        if (words.count("look")) {
            v.clear();
            for (const auto& x : second.samples) add(v, x.cell_values);
            put(o, v);
        }
        if (!o.flush()) throw std::runtime_error("cannot write " + out);
        rusage u;
        getrusage(RUSAGE_SELF, &u);
        std::printf("%s points %zu ms: event %.0f cells %.0f net %.0f places %.0f cells %.0f net %.0f places %.0f  %.0f MB\n", in.c_str(), event.points.size(), ms_event, ms_cells1, ms_net1, ms_places1, ms_cells2, ms_net2, ms_places2, u.ru_maxrss / 1024.);
        std::fflush(stdout);
    }
}
catch (const std::exception& e) {
    std::cerr << "STOP: " << e.what() << "\n";
    return 1;
}
