// Run SecondPass on stored events (pr_ml doc 123, O1139), for the comparison with the Python program.  Not a unit test: it needs files.
//
//   check_second_pass <list> [second network .ts]      a line of the list: pack with scores (input of step 15), parts file, scores of the second network (input of step 16), output .bin (new)
//
// out: doubles, one block after the other, each with its length first: first piece, interaction, kind, charge, values of the parts; child, parent, why, numbers
//      of the rows; parent and link of the pieces after put_back with the parts made here; the same with the stored parts file.  With a network: its two scores
//      on the parts made here, and parent and link of the pieces from them
#include "WireCellAux/SimpleTensor.h"
#include "WireCellAux/SimpleTensorSet.h"
#include "WireCellClus/SecondPass.h"
#include "WireCellIface/IConfigurable.h"
#include "WireCellIface/ITensorForward.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/PluginManager.h"
#include "mlpr_npz.h"

#include <chrono>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <sstream>

using namespace WireCell;
using namespace WireCell::Clus;

namespace {
    template <typename C>
    void put(std::ofstream& o, const C& c)
    {
        const std::vector<double> v(c.begin(), c.end());
        const double n = v.size();
        o.write(reinterpret_cast<const char*>(&n), sizeof n);
        o.write(reinterpret_cast<const char*>(v.data()), v.size() * sizeof(double));
    }
    template <typename A>
    std::vector<double> flat(const std::vector<A>& a)
    {
        std::vector<double> v;
        for (const auto& x : a) v.insert(v.end(), x.begin(), x.end());
        return v;
    }
    std::vector<int> whole(const mlpr_npz::File& f, const char* k)
    {
        const auto v = f.ints(k);
        return {v.begin(), v.end()};
    }
    std::vector<InterPieces::Point3> points(const std::vector<float>& p)
    {
        std::vector<InterPieces::Point3> r;
        for (size_t i = 0; i + 3 <= p.size(); i += 3) r.push_back({p[i], p[i + 1], p[i + 2]});
        return r;
    }
    template <typename T>
    ITensor::pointer tensor(const ITensor::shape_t& shape, const std::vector<T>& v)
    {
        return std::make_shared<Aux::SimpleTensor>(shape, v.data());
    }
    std::vector<float> floats(const ITensor::pointer& t)
    {
        if (t->element_type() != typeid(float)) throw std::runtime_error("an answer that is not float32");
        const auto* p = reinterpret_cast<const float*>(t->data());
        return {p, p + t->size() / sizeof(float)};
    }
    void run(const ITensorForward::pointer& net, const std::string& pack, const std::string& stored, const std::string& scores, const std::string& out)
    {
        const mlpr_npz::File f(pack), g(stored), h(scores);
        SecondPass::Pieces p;
        p.kind = whole(f, "pc_kind");
        p.volume = whole(f, "pc_dv");
        p.interaction = whole(f, "pc_ia");
        p.charge = f.get<float>("pc_q");
        const auto pf = f.get<float>("pf");
        p.fit.resize(p.kind.size());
        for (size_t i = 0; i < pf.size(); ++i) p.fit.at(i / FitValues::kFitValues)[i % FitValues::kFitValues] = pf[i];
        p.cell_piece = whole(f, "vx_piece");
        p.cells = points(f.get<float>("vx"));
        p.starts = points(f.get<float>("st"));
        const SecondPass::Rows rows{whole(f, "cd_piece"), whole(f, "cd_parent"), f.get<float>("sp"), f.get<float>("sl")};
        const auto t0 = std::chrono::steady_clock::now();
        const auto tree = ParticleTree::decode(p.kind.size(), rows.child, rows.parent, rows.parent_score, rows.link_score);
        const auto t1 = std::chrono::steady_clock::now();
        const auto parts = SecondPass::make_parts(p, rows, tree);
        const auto t2 = std::chrono::steady_clock::now();
        const auto sp = h.get<float>("sp"), sl = h.get<float>("sl");
        std::ofstream o(out, std::ios::binary);
        for (const auto* v : {&parts.first_piece, &parts.interaction, &parts.kind}) put(o, *v);
        put(o, parts.charge);
        put(o, flat(parts.values));
        for (const auto* v : {&parts.child, &parts.parent, &parts.why}) put(o, *v);
        put(o, flat(parts.numbers));
        SecondPass::Parts other;
        other.first_piece = whole(g, "pt_root");
        other.child = whole(g, "cd_piece");
        other.parent = whole(g, "cd_parent");
        for (const SecondPass::Parts* x : {&parts, static_cast<const SecondPass::Parts*>(&other)}) {
            const auto t = SecondPass::put_back(*x, tree, sp, sl);
            put(o, t.parent);
            put(o, t.link);
        }
        double ms_net = 0;
        if (net) {
            const auto q = SecondPass::question(parts);
            auto in = std::make_shared<ITensor::vector>(ITensor::vector{
                tensor<float>({q.parts, SecondPass::kPartValues}, q.xn), tensor<int64_t>({q.parts}, q.kind), tensor<float>({q.rows, SecondPass::kRowValues}, q.xe),
                tensor<int64_t>({q.rows}, q.c), tensor<int64_t>({q.rows}, q.p), tensor<int64_t>({q.rows}, q.ck), tensor<int64_t>({1}, {q.interactions})});
            const auto t3 = std::chrono::steady_clock::now();
            const auto y = net->forward(std::make_shared<Aux::SimpleTensorSet>(0, Configuration(), in));
            ms_net = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t3).count();
            if (!y || y->tensors()->size() != 2) throw std::runtime_error("no answer of two arrays");
            const auto np = floats(y->tensors()->at(0)), nl = floats(y->tensors()->at(1));
            put(o, np);
            put(o, nl);
            const auto t = SecondPass::put_back(parts, tree, np, nl);
            put(o, t.parent);
            put(o, t.link);
        }
        if (!o.flush()) throw std::runtime_error("cannot write " + out);
        const auto ms = [](auto a, auto b) { return std::chrono::duration<double, std::milli>(b - a).count(); };
        std::printf("%s %zu pieces %zu parts %zu rows tree %.1f ms parts %.1f ms network %.0f ms\n", pack.c_str(), p.kind.size(), parts.first_piece.size(), parts.child.size(), ms(t0, t1), ms(t1, t2), ms_net);
    }
}  // namespace

int main(int argc, char* argv[])
try {
    if (argc != 2 && argc != 3) {
        std::cerr << "usage: check_second_pass <list> [second network]\n";
        return 2;
    }
    ITensorForward::pointer net;
    if (argc == 3) {
        PluginManager::instance().add("WireCellAux");
        PluginManager::instance().add("WireCellPytorch");
        net = Factory::lookup<ITensorForward>("TorchTensorSetService", "second");
        auto icfg = Factory::find<IConfigurable>("TorchTensorSetService", "second");
        auto cfg = icfg->default_configuration();
        cfg["model"] = argv[2];
        cfg["device"] = "cpu";
        icfg->configure(cfg);
    }
    std::ifstream l(argv[1]);
    std::string line, a, b, c, d;
    while (std::getline(l, line)) {
        std::istringstream s(line);
        if (s >> a >> b >> c >> d) run(net, a, b, c, d);
    }
}
catch (const std::exception& e) {
    std::cerr << "STOP: " << e.what() << "\n";
    return 1;
}
