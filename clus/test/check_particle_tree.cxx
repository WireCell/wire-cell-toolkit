// Run ParticleTree on stored or made-up rows (pr_ml doc 123, O1116), for the comparison with the Python program.  Not a unit test: it needs files.
//
//   check_particle_tree ref <list>             a line of the list: input .npz, output .npz of step 14; every parent, link and row is compared
//   check_particle_tree cases <in> <out>       made-up rows, one case after the other
//
// in:  int32 kind (0 best_tree, 1 decode), pieces, rows; int32 child[rows], parent[rows]; kind 0: double score[rows]; kind 1: float parent score[rows], link score[rows * 9]
// out: int32 1 (0 if it was refused); then int32 row[pieces]; kind 1: parent[pieces] and link[pieces] before it

#include "WireCellClus/ParticleTree.h"
#include "WireCellUtil/Exceptions.h"
#include "mlpr_npz.h"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <sstream>

using namespace WireCell::Clus;

namespace {
    double ms_since(std::chrono::steady_clock::time_point t) { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t).count(); }

    int reference(const std::string& list)
    {
        std::ifstream l(list);
        std::string line;
        long events = 0, pieces = 0, other_parent = 0, other_link = 0, other_row = 0, equal = 0;
        while (std::getline(l, line)) {
            std::istringstream s(line);
            std::string in, out;
            if (!(s >> in >> out)) continue;
            const mlpr_npz::File a(in), b(out);
            const auto child = a.get<int>("cd_piece"), parent = a.get<int>("cd_parent");
            const auto sp = a.get<float>("sp"), sl = a.get<float>("sl");
            const auto want_parent = b.get<int>("pc_parent"), want_link = b.get<int>("pc_link");
            const auto want_row = b.get<int64_t>("row");
            const int n = want_parent.size();
            const auto t0 = std::chrono::steady_clock::now();
            const auto t = ParticleTree::decode(n, child, parent, sp, sl);
            const double ms = ms_since(t0);
            long bad = 0;
            for (int i = 0; i < n; ++i) {
                const bool p = t.parent[i] != want_parent[i], k = t.link[i] != want_link[i], r = t.row[i] != want_row[i];
                other_parent += p;
                other_link += k;
                other_row += r;
                bad += p || k || r;
            }
            ++events;
            pieces += n;
            equal += bad == 0;
            std::printf("%s %d pieces %zu rows %.2f ms%s\n", in.c_str(), n, child.size(), ms, bad ? " DIFFERENT" : "");
        }
        std::printf("REFERENCE %ld events, %ld equal; %ld pieces, other parent %ld, link %ld, row %ld\n", events, equal, pieces, other_parent, other_link, other_row);
        return events > 0 && equal == events ? 0 : 1;
    }

    template <typename T>
    std::vector<T> take(std::istream& f, size_t n)
    {
        std::vector<T> v(n);
        if (n && !f.read(reinterpret_cast<char*>(v.data()), n * sizeof(T))) throw std::runtime_error("short file");
        return v;
    }
    void put(std::ostream& f, const std::vector<int>& v) { f.write(reinterpret_cast<const char*>(v.data()), v.size() * sizeof(int)); }

    int cases(const std::string& in, const std::string& out)
    {
        std::ifstream f(in, std::ios::binary);
        std::ofstream o(out, std::ios::binary);
        if (!f || !o) throw std::runtime_error("no file");
        long n = 0, refused = 0;
        double ms = 0;
        while (f.peek() != EOF) {
            const auto h = take<int>(f, 3);
            const auto child = take<int>(f, h[2]), parent = take<int>(f, h[2]);
            std::vector<double> score;
            std::vector<float> sp, sl;
            if (h[0] == 0) score = take<double>(f, h[2]);
            else {
                sp = take<float>(f, h[2]);
                sl = take<float>(f, static_cast<size_t>(h[2]) * ParticleTree::kNumLinks);
            }
            ++n;
            try {
                const auto t0 = std::chrono::steady_clock::now();
                ParticleTree::Tree t;
                if (h[0] == 0) t.row = ParticleTree::best_tree(h[1], child, parent, score);
                else t = ParticleTree::decode(h[1], child, parent, sp, sl);
                ms += ms_since(t0);
                put(o, {1});
                put(o, t.parent);
                put(o, t.link);
                put(o, t.row);
            }
            catch (const WireCell::ValueError&) {
                put(o, {0});
                ++refused;
            }
        }
        std::printf("CASES %ld, refused %ld, %.1f ms\n", n, refused, ms);
        return 0;
    }
}  // namespace

int main(int argc, char* argv[])
try {
    const std::string what = argc > 1 ? argv[1] : "";
    if (what == "ref" && argc == 3) return reference(argv[2]);
    if (what == "cases" && argc == 4) return cases(argv[2], argv[3]);
    std::cerr << "usage: check_particle_tree ref <list> | cases <in> <out>\n";
    return 2;
}
catch (const std::exception& e) {
    std::cerr << "STOP: " << e.what() << "\n";
    return 1;
}
