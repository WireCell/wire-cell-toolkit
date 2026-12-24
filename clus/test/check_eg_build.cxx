// Compare port stages D and E (EgBuild.h) with the frozen Python builder (pr_ml doc 117, flat_core.py).
// Not a unit test: it needs files that the Python side writes (117_results/scripts/d117_egcmp_r1.py), which also judges what comes out.
//
//   check_eg_build <list>         a line of the list: input.npz output.txt
//
// The input holds the event and, stage by stage, the reference's own results.  So every stage is run twice: alone, on the reference's
// result of the stage before (P, C, G0, G, W, F), and as a chain (cG0, cG, cW), on our own.

#include "WireCellClus/EgBuild.h"
#include "mlpr_npz.h"

#include <chrono>
#include <cstdio>
#include <iostream>
#include <memory>
#include <sstream>

using namespace WireCell::Clus;

namespace {
    using Clock = std::chrono::steady_clock;
    double since(Clock::time_point t) { return std::chrono::duration<double>(Clock::now() - t).count(); }

    std::vector<int> ints(const mlpr_npz::File& f, const std::string& k)
    {
        const auto v = f.get<int64_t>(k);
        return {v.begin(), v.end()};
    }
    Eg::Line line(const mlpr_npz::File& f, const std::string& k)
    {
        const auto v = f.get<double>(k);
        Eg::Line p(v.size() / 3);
        for (size_t i = 0; i < p.size(); ++i) p[i] = {v[3 * i], v[3 * i + 1], v[3 * i + 2]};
        return p;
    }
    Eg::Event event(const mlpr_npz::File& f)
    {
        Eg::Event e;
        e.X = line(f, "X");
        const auto in = ints(f, "in");
        e.in.assign(in.begin(), in.end());
        e.a = ints(f, "a");
        e.b = ints(f, "b");
        e.cluster = ints(f, "cluster");
        e.cls = ints(f, "cls");
        e.piece = ints(f, "piece");
        e.score = f.get<float>("score");
        e.away = f.get<float>("away");
        e.q = f.get<double>("q");
        e.wpid = ints(f, "wpid");
        for (int k = 0; k < 3; ++k) e.wire[k] = ints(f, "wire" + std::to_string(k));
        return e;
    }
    // <s>_seg: rows of (points, track, kind, piece, v0, v1); <s>_pts: all points; <s>_clumps
    Eg::Graph graph(const mlpr_npz::File& f, const std::string& s)
    {
        Eg::Graph g;
        const auto h = ints(f, s + "_seg");
        const auto p = line(f, s + "_pts");
        size_t at = 0;
        for (size_t i = 0; i + 5 < h.size(); i += 6) {
            Eg::Segment x;
            x.P.assign(p.begin() + at, p.begin() + at + h[i]);
            at += h[i];
            x.track = h[i + 1];
            x.kind = static_cast<Eg::Type>(h[i + 2]);
            x.piece = h[i + 3];
            x.v0 = h[i + 4];
            x.v1 = h[i + 5];
            g.segs.push_back(std::move(x));
        }
        g.clumps = line(f, s + "_clumps");
        return g;
    }

    struct Out {
        FILE* f;
        explicit Out(const std::string& name)
          : f(std::fopen(name.c_str(), "wx"))   // never over an old file
        {
            if (!f) throw std::runtime_error("cannot write " + name);
        }
        ~Out() { std::fclose(f); }
        Out(const Out&) = delete;
        Out& operator=(const Out&) = delete;
        void pts(const Eg::Line& p)
        {
            for (const auto& x : p) std::fprintf(f, " %.17g %.17g %.17g", x.x, x.y, x.z);
            std::fputc('\n', f);
        }
        void graph(const char* s, const Eg::Graph& g)
        {
            for (const auto& x : g.segs) {
                std::fprintf(f, "%s seg %d %d %d %d %d", s, x.track, static_cast<int>(x.kind), x.piece, x.v0, x.v1);
                pts(x.P);
            }
            std::fprintf(f, "%s clumps", s);
            pts(g.clumps);
        }
        void file(const char* s, const Eg::File& w)
        {
            for (const auto& v : w.vertices) {
                std::fprintf(f, "%s vertex %zu", s, v.fit.size());
                for (int i : v.fit) std::fprintf(f, " %d", i);
                pts({v.p});
            }
            for (const auto& x : w.segments) {
                std::fprintf(f, "%s seg %d %d %d", s, x.track, x.v0, x.v1);
                pts(x.pts);
            }
            for (const auto& c : w.clumps) {
                std::fprintf(f, "%s clump", s);
                pts(c);
            }
        }
    };

    void one(const std::string& in, const std::string& name)
    {
        const mlpr_npz::File f(in);
        const auto ev = event(f);
        Out o(name);
        // each stage alone
        const auto pl = Eg::places(ev);
        std::fprintf(o.f, "P score");
        for (double s : pl.score) std::fprintf(o.f, " %.17g", s);
        std::fprintf(o.f, "\nP places");
        o.pts(pl.p);
        const auto pc = Eg::pieces(ev);
        std::fprintf(o.f, "C type");
        for (auto t : pc.type) std::fprintf(o.f, " %d", static_cast<int>(t));
        std::fprintf(o.f, "\nC of");
        for (int i : pc.of) std::fprintf(o.f, " %d", i);
        std::fputc('\n', o.f);
        Eg::Places rpl{line(f, "places"), f.get<double>("place_score")};
        Eg::Pieces rpc{ints(f, "piece_of"), {}};
        for (int t : ints(f, "piece_type")) rpc.type.push_back(static_cast<Eg::Type>(t));
        o.graph("G0", Eg::first_graph(ev, rpl, rpc));
        o.graph("G", Eg::joined(graph(f, "G0"), ev, rpl, rpc));
        auto w = Eg::write(graph(f, "G"), ev);
        Eg::mark_fit(w);
        o.file("W", w);
        // the chain
        const auto t0 = Clock::now();
        const auto g0 = Eg::first_graph(ev, pl, pc);
        const double s0 = since(t0);
        const auto t1 = Clock::now();
        const auto g = Eg::joined(g0, ev, pl, pc);
        const double s1 = since(t1);
        const auto t2 = Clock::now();
        const auto c = Eg::build(ev);
        const double s2 = since(t2);
        o.graph("cG0", g0);
        o.graph("cG", g);
        o.file("cW", c);
        std::fprintf(o.f, "T seconds %.4f %.4f %.4f\nEND\n", s0, s1, s2);
    }
}  // namespace

int main(int argc, char* argv[])
{
    if (argc != 2) {
        std::cerr << "usage: check_eg_build <list>\n";
        return 2;
    }
    std::ifstream fl(argv[1]);
    std::string row;
    int bad = 0, n = 0;
    while (std::getline(fl, row)) {
        std::istringstream ss(row);
        std::string in, out;
        if (!(ss >> in >> out)) continue;
        ++n;
        try {
            one(in, out);
        }
        catch (const std::exception& e) {
            ++bad;
            std::cout << "FAILED " << in << ": " << e.what() << std::endl;
        }
    }
    std::cout << "EGCHECK " << n << " events, " << bad << " failed" << std::endl;
    return bad || !n ? 1 : 0;
}
