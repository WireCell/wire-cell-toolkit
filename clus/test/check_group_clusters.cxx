// Run VertexTracks::clusters_of_groups on stored events (pr_ml doc 123, O1139), for the comparison with the Python program.  Not a unit test: it needs files.
//
//   check_group_clusters <list>      a line of the list: input .npz (image, cluster, points, group), output text (new): a line per group: group, its clusters
#include "WireCellClus/VertexTracks.h"
#include "mlpr_npz.h"

#include <chrono>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <sstream>

using namespace WireCell::Clus;

namespace {
    std::vector<VertexTracks::Point3> points(const std::vector<double>& p)
    {
        std::vector<VertexTracks::Point3> r;
        for (size_t i = 0; i + 3 <= p.size(); i += 3) r.push_back({p[i], p[i + 1], p[i + 2]});
        return r;
    }
}  // namespace

int main(int argc, char* argv[])
try {
    if (argc != 2) {
        std::cerr << "usage: check_group_clusters <list>\n";
        return 2;
    }
    std::ifstream l(argv[1]);
    std::string line, in, out;
    while (std::getline(l, line)) {
        std::istringstream s(line);
        if (!(s >> in >> out)) continue;
        const mlpr_npz::File f(in);
        const auto image = points(f.get<double>("image")), grouped = points(f.get<double>("points"));
        const auto cluster = f.get<int>("cluster"), group = f.get<int>("group");
        const auto t0 = std::chrono::steady_clock::now();
        const auto r = VertexTracks::clusters_of_groups(image, cluster, grouped, group);
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        std::ofstream o(out);
        for (const auto& [g, c] : r) {
            o << g;
            for (int i : c) o << ' ' << i;
            o << '\n';
        }
        if (!o.flush()) throw std::runtime_error("cannot write " + out);
        std::printf("%s %zu image points %zu groups %.1f ms\n", in.c_str(), image.size(), r.size(), ms);
    }
}
catch (const std::exception& e) {
    std::cerr << "STOP: " << e.what() << "\n";
    return 1;
}
