// Compare port stage C (MlprPieces) with the Python reference's stored numbers (pr_ml doc 109, page sec 2 and 5).  Not a unit test:
// it needs the reference's files.
//
//   check_mlpr_pieces vectors <folder> [det/event ...]     tests 1 to 5 on the test files (half.npz, generator.npz, pair.npz, <det>/<event>.npz)
//   check_mlpr_pieces whole <pairm.npz> <list>             test 6 on whole events.  A line of the list: det event, then five files:
//                                                          record, graph side, 17 columns (e1), pair vectors, stored pieces
//
// Prints one line per test or event.  The exit code is 0 unless a file cannot be used; the numbers are judged by the reader.

#include "WireCellClus/MlprPieces.h"
#include "mlpr_npz.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

using namespace WireCell::Clus;

namespace {

    Mlpr::PairNet pair_net(const std::string& file)
    {
        auto z = mlpr_npz::File(file);
        std::array<Mlpr::PairNet::Layer, 3> layers;
        for (int k = 0; k < 3; ++k) {
            const std::string n = "pairm." + std::to_string(2 * k);
            const auto w = z.get<float>(n + ".weight"), b = z.get<float>(n + ".bias");
            layers[k] = {int(b.size()), int(w.size() / b.size()), {w.begin(), w.end()}, {b.begin(), b.end()}};
        }
        return Mlpr::PairNet(layers, (layers[0].nin - 3) / 4);
    }

    std::vector<Mlpr::Point3> points(const std::vector<double>& v)
    {
        std::vector<Mlpr::Point3> x(v.size() / 3);
        for (size_t i = 0; i < x.size(); ++i) x[i] = {v[3 * i], v[3 * i + 1], v[3 * i + 2]};
        return x;
    }

    template <class A, class B>
    double largest(const std::vector<A>& a, const std::vector<B>& b)
    {
        if (a.size() != b.size()) return INFINITY;
        double m = 0;
        for (size_t i = 0; i < a.size(); ++i) m = std::max(m, std::abs(double(a[i]) - double(b[i])));
        return m;
    }

    // points outside the greedy one-to-one match of two groupings, the largest overlap first; ties: lower labels first (the reference's moved())
    size_t moved(const std::vector<int>& a, const std::vector<int>& b)
    {
        std::map<std::pair<int, int>, size_t> c;
        for (size_t i = 0; i < a.size(); ++i) ++c[{a[i], b[i]}];
        std::vector<std::pair<std::pair<int, int>, size_t>> v(c.begin(), c.end());
        std::stable_sort(v.begin(), v.end(), [](const auto& p, const auto& q) { return p.second > q.second; });
        std::set<int> ua, ub;
        size_t kept = 0;
        for (const auto& [k, m] : v) {
            if (ua.count(k.first) || ub.count(k.second)) continue;
            ua.insert(k.first);
            ub.insert(k.second);
            kept += m;
        }
        return a.size() - kept;
    }

    using Pairs = std::vector<std::pair<int, int>>;
    Pairs sorted_pairs(const std::vector<int>& i, const std::vector<int>& j)
    {
        Pairs p(i.size());
        for (size_t e = 0; e < i.size(); ++e) p[e] = {i[e], j[e]};
        std::sort(p.begin(), p.end());
        return p;
    }
    size_t differing(const Pairs& a, const Pairs& b)
    {
        Pairs d;
        std::set_symmetric_difference(a.begin(), a.end(), b.begin(), b.end(), std::back_inserter(d));
        return d.size();
    }

    int vectors(const std::string& dir, std::vector<std::string> events)
    {
        {
            auto z = mlpr_npz::File(dir + "/half.npz");
            const auto x = z.get<double>("x");
            const auto bits = z.get<uint16_t>("bits"), bits32 = z.get<uint16_t>("bits32");
            const auto x32 = z.get<float>("x32");
            const auto via = z.get<char>("via32");
            size_t bad = 0, bad32 = 0, trap = 0, fell = 0;
            for (size_t i = 0; i < x.size(); ++i) {
                bad += Mlpr::half_bits(x[i]) != bits[i];
                bad32 += Mlpr::half_bits(x32[i]) != bits32[i];
                trap += bool(via[i]);
                fell += via[i] && Mlpr::half_bits(static_cast<double>(static_cast<float>(x[i]))) != bits[i];
            }
            printf("T1 rounding: %zu numbers, %zu wrong; from float32 %zu wrong; of %zu trap numbers %zu fail through float32\n", x.size(), bad,
                   bad32, trap, fell);
        }
        {
            auto z = mlpr_npz::File(dir + "/generator.npz");
            const auto seed = z.get<uint32_t>("seed");
            const auto raw = z.get<uint64_t>("raw");
            const auto unit = z.get<double>("unit"), box = z.get<double>("box");
            size_t bad = 0;
            for (size_t s = 0; s < seed.size(); ++s) {
                Mlpr::Draws a(seed[s]), b(seed[s]), c(seed[s]);
                for (int k = 0; k < 16; ++k) {
                    bad += a.raw() != raw[16 * s + k];
                    bad += b.unit() != unit[16 * s + k];
                }
                for (int k = 0; k < 3; ++k) bad += 100.0 * c.unit() != box[3 * s + k];
            }
            printf("T2 generator: %zu seeds, %zu numbers wrong; crc %08X\n", seed.size(), bad, Mlpr::text_seed("123456789"));
        }
        const auto net = pair_net(dir + "/pair.npz");
        for (const auto& ev : events) {
            auto z = mlpr_npz::File(dir + "/" + ev + ".npz");
            const auto x = points(z.get<double>("Xraw"));
            const auto xn = z.get<float>("Xnet"), ppf = z.get<float>("pp"), prob = z.get<float>("prob");
            const auto xnet = points({xn.begin(), xn.end()});
            const std::vector<double> pp(ppf.begin(), ppf.end());
            const auto gcl = z.get<int64_t>("gcl"), group = z.get<int64_t>("group");
            const auto cls = z.get<int32_t>("cls"), piece = z.get<int32_t>("piece");
            const int n = x.size();
            const auto same_seed = z.get<uint32_t>("far_seed")[0] == Mlpr::text_seed(ev);
            size_t badcls = 0, badgrp = 0;
            Mlpr::PieceInput in{x, xnet, pp, {}, {gcl.begin(), gcl.end()}, Mlpr::text_seed(ev)};
            const int64_t low = n ? *std::min_element(gcl.begin(), gcl.end()) : 0;
            std::vector<char> takes(n);
            for (int i = 0; i < n; ++i) {
                uint16_t h[7];
                for (int k = 0; k < 7; ++k) h[k] = Mlpr::half_bits(prob[7 * i + k]);
                in.cls.push_back(Mlpr::class_of(h));
                badcls += in.cls[i] != cls[i];
                badgrp += (gcl[i] - low) * 8 + Mlpr::class_group(in.cls[i]) != group[i];
                takes[i] = Mlpr::takes_long_links(in.cls[i]);
            }
            // near links: per point as a set
            const auto near = Mlpr::near_links(x, 8, 20.0);
            const auto ni = z.get<int32_t>("near_i"), nj = z.get<int32_t>("near_j");
            const auto dn = differing(sorted_pairs(near.i, near.j), sorted_pairs(ni, nj));
            auto da = near.d;
            auto db = z.get<double>("near_d");    // the same list of distances, whichever equals were taken
            std::sort(da.begin(), da.end());
            std::sort(db.begin(), db.end());
            const auto far = Mlpr::far_links(x, group, in.seed);
            const auto fi = z.get<int32_t>("far_i"), fj = z.get<int32_t>("far_j");
            const auto lng = Mlpr::long_links(x, group, takes);
            const auto li = z.get<int32_t>("long_i"), lj = z.get<int32_t>("long_j");
            printf("T3 links %s: %d points, class %zu group %zu wrong, seed %s; near %zu / %zu, %zu differ, distances to %.2g mm; far %zu / %zu, %s; "
                   "long %zu / %zu, %zu differ\n",
                   ev.c_str(), n, badcls, badgrp, same_seed ? "ok" : "WRONG", near.size(), ni.size(), dn, largest(da, db), far.size(), fi.size(),
                   far.i == fi && far.j == fj ? "equal" : "DIFFERENT", lng.size(), li.size(), differing(sorted_pairs(lng.i, lng.j), sorted_pairs(li, lj)));
            // P(cut) of the stored links
            const auto keep = z.get<char>("near_keep");
            Mlpr::Links kn, kf{fi, fj, std::vector<double>(fi.size())}, kl{li, lj, std::vector<double>(li.size())};
            for (size_t e = 0; e < ni.size(); ++e) {
                if (keep[e]) kn.add(ni[e], nj[e], 0);
            }
            const auto pn = net.p_cut(pp, xnet, kn), pf = net.p_cut(pp, xnet, kf), pl = net.p_cut(pp, xnet, kl);
            const auto rn = z.get<double>("near_p"), rf = z.get<double>("far_p"), rl = z.get<double>("long_p");
            printf("T4 P(cut) %s: largest difference near %.2g far %.2g long %.2g\n", ev.c_str(), largest(pn, rn), largest(pf, rf), largest(pl, rl));
            // the watershed on the stored list, and the list from the stored links
            const auto ei = z.get<int32_t>("e_i"), ej = z.get<int32_t>("e_j");
            const auto ew = z.get<double>("e_w");
            const auto er = z.get<char>("e_rep");
            std::vector<Mlpr::Bond> stored;
            for (size_t e = 0; e < ei.size(); ++e) stored.push_back({ei[e], ej[e], ew[e], bool(er[e]), int64_t(e)});
            const auto mine = Mlpr::bonds(kn, rn, kl, rl, kf, rf);
            size_t bo = mine.size() == stored.size() ? 0 : 1;
            for (size_t e = 0; !bo && e < mine.size(); ++e) {
                bo = mine[e].i != stored[e].i || mine[e].j != stored[e].j || mine[e].weight != stored[e].weight || mine[e].repulsive != stored[e].repulsive;
            }
            printf("T5 watershed %s: %zu points moved; order of the list %s\n", ev.c_str(), moved(piece, Mlpr::watershed(n, stored)), bo ? "DIFFERENT" : "equal");
            Mlpr::PieceCounts c;
            const auto all = Mlpr::cut_pieces(in, net, &c);
            printf("T5b all steps %s: %zu of %d points moved; links near %zu far %zu long %zu\n", ev.c_str(), moved(piece, all), n, c.near, c.far, c.lng);
            std::fflush(stdout);
        }
        return 0;
    }

    int whole(const std::string& pairs, const std::string& list)
    {
        const auto net = pair_net(pairs);
        std::ifstream fl(list);
        std::string line;
        size_t events = 0, npts = 0, nmoved = 0;
        while (std::getline(fl, line)) {
            std::istringstream ss(line);
            std::string det, ev, rec, side, e1, ppf, stored;
            if (!(ss >> det >> ev >> rec >> side >> e1 >> ppf >> stored)) throw std::runtime_error("bad line: " + line);
            const auto t0 = std::chrono::steady_clock::now();
            auto r = mlpr_npz::File(rec), g = mlpr_npz::File(side), c = mlpr_npz::File(e1), p = mlpr_npz::File(ppf), s = mlpr_npz::File(stored);
            const auto x = r.get<float>("pt_xraw"), y = r.get<float>("pt_y"), zz = r.get<float>("pt_z"), xn = p.get<float>("X");
            const auto cols = c.get<uint16_t>("e1"), pp = p.get<uint16_t>("pp");
            const auto piece = s.get<int32_t>("piece");
            const size_t n = x.size();
            const auto ints = [&g](const std::string& name) {
                const auto q = g.ints(name);
                return std::vector<int>(q.begin(), q.end());
            };
            const auto pop = ints("pop"), gcl = ints("gcl");
            if (y.size() != n || zz.size() != n || cols.size() != 17 * n || pp.size() != 32 * n || piece.size() != n || pop.size() != n || gcl.size() != n) {
                throw std::runtime_error(ev + ": point counts differ");
            }
            Mlpr::PieceInput in;
            in.seed = Mlpr::text_seed(det + "/" + ev);
            std::vector<int> want;
            size_t off = 0;
            for (size_t i = 0; i < n; ++i) {
                if (pop[i] == 3) {
                    off += piece[i] != -1;
                    continue;
                }
                in.xraw.push_back({x[i], y[i], zz[i]});
                in.xnet.push_back({xn[3 * i], xn[3 * i + 1], xn[3 * i + 2]});
                for (int k = 0; k < 32; ++k) in.pp.push_back(Mlpr::half_value(pp[32 * i + k]));
                in.cls.push_back(Mlpr::class_of(&cols[17 * i]));
                in.cluster.push_back(gcl[i]);
                want.push_back(piece[i]);
            }
            Mlpr::PieceCounts k;
            const auto mine = Mlpr::cut_pieces(in, net, &k);
            const size_t m = moved(want, mine);
            const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            printf("T6 %s %s points %zu moved %zu share %.6f off-graph-wrong %zu near %zu far %zu long %zu sec %.2f\n", det.c_str(), ev.c_str(), want.size(),
                   m, want.empty() ? 0.0 : double(m) / want.size(), off, k.near, k.far, k.lng, sec);
            std::fflush(stdout);
            ++events;
            npts += want.size();
            nmoved += m;
        }
        printf("T6 END %zu events, %zu points, %zu moved\n", events, npts, nmoved);
        return 0;
    }
}  // namespace

int main(int argc, char* argv[])
{
    const std::vector<std::string> a(argv + 1, argv + argc);
    try {
        if (a.size() >= 2 && a[0] == "vectors") return vectors(a[1], {a.begin() + 2, a.end()});
        if (a.size() == 3 && a[0] == "whole") return whole(a[1], a[2]);
    }
    catch (const std::exception& e) {
        std::cerr << "check_mlpr_pieces: " << e.what() << "\n";
        return 1;
    }
    std::cerr << "usage: check_mlpr_pieces vectors <folder> [det/event ...] | whole <pairm.npz> <list>\n";
    return 2;
}
