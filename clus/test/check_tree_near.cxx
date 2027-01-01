// The k nearest places of InterPieces::Tree against scipy.spatial.cKDTree (pr_ml doc 123, O1134, O1139).  Not a unit test: it needs a file.
//   check_tree_near <in> <out>     in: int64 points, questions, k; double points[3 n], questions[3 m];  out: per question k times (double row, distance)
#include "WireCellClus/InterPieces.h"
#include <fstream>
#include <iostream>
using namespace WireCell::Clus::InterPieces;
int main(int argc, char* argv[])
{
    if (argc != 3) return 2;
    std::ifstream f(argv[1], std::ios::binary);
    std::ofstream o(argv[2], std::ios::binary);
    int64_t h[3];
    while (f.read(reinterpret_cast<char*>(h), sizeof h)) {
        std::vector<Point3> p(h[0]), q(h[1]);
        f.read(reinterpret_cast<char*>(p.data()), p.size() * sizeof(Point3));
        f.read(reinterpret_cast<char*>(q.data()), q.size() * sizeof(Point3));
        if (!f) return 1;
        const Tree t(p);
        for (const auto& x : q)
            for (const auto& [i, d] : t.nearest(x, h[2])) {
                const double v[2] = {double(i), d};
                o.write(reinterpret_cast<const char*>(v), sizeof v);
            }
    }
    return o.flush() ? 0 : 1;
}
