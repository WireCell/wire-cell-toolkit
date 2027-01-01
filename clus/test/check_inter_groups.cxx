// Run InterGroups on stored events (pr_ml doc 123, O1139), for the comparison with the Python programs.  Not a unit test: it needs those files.
//
//   check_inter_groups <geometry.json> <list>     a line of the list, words separated by blanks, "-" where there is none:
//       detector  values.npz (step 2)  links.npz (step 3, in)  scores.npz (step 3, out)  pieces.npz (step 1)  points.npz (pt_q, pt_cl)  light.npz (step 4, in)  output
// light.npz: cluster, cluster_flash (-1 none), flash, flash_time.  Without it every piece is in one bundle.
// output: text, a line per array: name, number of values, the values.  No label is read.

#include "WireCellClus/InterGroups.h"
#include "WireCellUtil/Persist.h"
#include "mlpr_npz.h"

#include <chrono>
#include <iomanip>
#include <iostream>
#include <sstream>

using namespace WireCell;
using namespace WireCell::Clus;
using namespace WireCell::Clus::InterGroups;

namespace {
    template <class T>
    void put(std::ofstream& f, const std::string& name, const std::vector<T>& v)
    {
        f << name << " " << v.size();
        for (const auto& x : v) f << " " << +x;
        f << "\n";
    }
}  // namespace

int main(int argc, char* argv[])
{
    if (argc != 3) {
        std::cerr << "usage: check_inter_groups <geometry.json> <list>\n";
        return 2;
    }
    try {
        const auto J = Persist::load(argv[1]);
        const std::map<std::string, double> strict{{"sbnd", 2.0}, {"fdhd", 0.0}, {"fdvd", 0.75}};
        std::ifstream list(argv[2]);
        std::string row;
        size_t events = 0;
        double seconds = 0, slowest = 0;
        while (std::getline(list, row)) {
            std::istringstream ss(row);
            std::string det, fv, fl, fs, fp, fq, ft, out;
            if (!(ss >> det >> fv >> fl >> fs >> fp >> fq >> ft >> out)) continue;
            InterPieces::Geometry geo;
            for (const auto& v : J[det]["volumes"]) geo.volumes.push_back({v["anode_x"].asDouble(), v["cathode_x"].asDouble(), v["drift_sign"].asDouble()});
            const mlpr_npz::File V(fv), S(fs), P(fp);
            InterPieces::Values v;
            const auto xn = V.get<float>("xn"), xe = V.get<float>("xe");
            const auto ei = V.ints("ei"), rank = V.ints("rank"), vol = V.ints("node_dv");
            const auto q = V.get<double>("node_q");
            InterPieces::Pieces p;
            p.pieces.resize(q.size());
            v.pieces.resize(q.size());
            for (size_t i = 0; i < q.size(); ++i) {
                p.pieces[i].volume = vol[i];
                std::copy_n(&xn[i * InterPieces::kPieceValues], InterPieces::kPieceValues, v.pieces[i].begin());
            }
            for (size_t j = 0; j < rank.size(); ++j) {
                v.links.push_back({static_cast<int>(ei[2 * j]), static_cast<int>(ei[2 * j + 1])});
                v.rank.push_back(rank[j]);
                v.link_values.emplace_back();
                std::copy_n(&xe[j * InterPieces::kLinkValues], InterPieces::kLinkValues, v.link_values.back().begin());
            }
            for (auto i : P.ints("pt_piece")) p.point_piece.push_back(i);
            std::vector<std::vector<float>> score;
            for (int k = 1; k <= 5; ++k) score.push_back(S.get<float>("p" + std::to_string(k)));
            std::vector<int> cluster;
            std::vector<double> charge;
            std::map<int, Label> light;
            if (ft != "-") {
                const mlpr_npz::File Q(fq), L(ft);
                for (auto c : Q.ints("pt_cl")) cluster.push_back(c);
                for (float x : Q.get<float>("pt_q")) charge.push_back(std::max(static_cast<double>(x), 0.0));
                const auto c = L.ints("cluster"), f = L.ints("cluster_flash"), n = L.ints("flash");
                const auto t = L.get<double>("flash_time");
                std::map<int64_t, double> time;
                for (size_t i = 0; i < n.size(); ++i) time[n[i]] = t[i];
                for (size_t i = 0; i < c.size(); ++i) {
                    if (f[i] >= 0) light[c[i]] = {time.at(f[i]), static_cast<double>(f[i])};
                }
            }

            const auto t0 = std::chrono::steady_clock::now();
            const Links l = nearest_links(v);
            Bundles b;
            if (ft != "-") b = make_bundles(p, cluster, charge, light);
            else b.bundle.assign(q.size(), 0);
            const auto r = drift_ranges(p, v, geo);
            std::vector<std::vector<int>> g;
            for (int s = 0; s < 5; ++s) g.push_back(make_groups(q, l.links, l.across, {score[s], score[(s + 1) % 5], score[(s + 2) % 5]}, strict.at(det), b.bundle, r));
            const double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            seconds += dt;
            slowest = std::max(slowest, dt);

            std::ofstream o(out);
            o << std::setprecision(17);
            std::vector<int> a;
            std::vector<float> w;
            for (size_t j = 0; j < l.links.size(); ++j) {
                a.insert(a.end(), {l.links[j][0], l.links[j][1]});
                w.insert(w.end(), l.values[j].begin(), l.values[j].end());
            }
            put(o, "ei", a);
            put(o, "cross", l.across);
            put(o, "xe", w);
            put(o, "bundle", b.bundle);
            put(o, "time", b.time);
            put(o, "id", b.id);
            put(o, "cluster", b.cluster);
            for (int s = 0; s < 5; ++s) put(o, "g" + std::to_string(s + 1), g[s]);
            ++events;
        }
        std::cout << "events " << events << ", mean " << seconds / std::max<size_t>(events, 1) << " s, slowest " << slowest << " s (five groupings each)\n";
    }
    catch (const std::exception& e) {
        std::cerr << "check_inter_groups: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
