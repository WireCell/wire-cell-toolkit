// Run VertexTracks::columns on the calls of the Python converter's files (pr_ml doc 121, O1010), for the comparison with the Python program.
// Not a unit test: it needs those files.
//
//   check_vertex_tracks <list> <output>     a line of the list: converted .npz, number of the call in it
//
// output: the rows for space, then cloud, of every call after the other, eleven 32-bit numbers each.  No label is read.

#include "WireCellClus/VertexTracks.h"
#include "mlpr_npz.h"

#include <chrono>
#include <iostream>
#include <memory>
#include <sstream>

using namespace WireCell::Clus;

namespace {
    std::vector<VertexTracks::Point3f> points(const mlpr_npz::File& f, const std::string& name)
    {
        const auto v = f.get<float>(name);
        std::vector<VertexTracks::Point3f> p(v.size() / 3);
        for (size_t i = 0; i < p.size(); ++i) p[i] = {v[3 * i], v[3 * i + 1], v[3 * i + 2]};
        return p;
    }
}  // namespace

int main(int argc, char* argv[])
{
    if (argc != 3) {
        std::cerr << "usage: check_vertex_tracks <list> <output>\n";
        return 2;
    }
    try {
        std::ifstream list(argv[1]);
        std::ofstream out(argv[2], std::ios::binary);
        std::unique_ptr<mlpr_npz::File> f;
        std::string row, open;
        size_t calls = 0, n = 0;
        double sec = 0;
        while (std::getline(list, row)) {
            std::istringstream ss(row);
            std::string file, i;
            if (!(ss >> file >> i)) continue;
            if (file != open) f = std::make_unique<mlpr_npz::File>(open = file);
            VertexTracks::Cloud cloud;
            cloud.points = points(*f, i + "/cloud");
            cloud.q = f->get<float>(i + "/cloud_q");
            cloud.nvertex = f->ints(i + "/nv").at(0);
            auto x = points(*f, i + "/space");
            x.insert(x.end(), cloud.points.begin(), cloud.points.end());
            const auto t0 = std::chrono::steady_clock::now();
            const auto c = VertexTracks::columns(cloud, x);
            sec += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            for (const auto& r : c) out.write(reinterpret_cast<const char*>(r.data()), sizeof r);
            ++calls;
            n += c.size();
        }
        if (!out.flush()) throw std::runtime_error("cannot write the output");
        std::cout << "VTCHECK " << calls << " calls, " << n << " points, " << sec << " s in columns()" << std::endl;
        return calls ? 0 : 1;
    }
    catch (const std::exception& e) {
        std::cerr << "FAILED " << e.what() << std::endl;
        return 1;
    }
}
