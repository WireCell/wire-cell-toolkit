// Compare the places of held track ends (ExternalPath.h) and the marks (Eg::mark_hold) with the Python reference (pr_ml doc 119).
// Not a unit test: it needs files that the Python side writes (119_results/scripts/d119_pathcheck_r1.py), which also judges.
//   check_external_path <list>      a line of the list: graph with holds, fitted lines, step in mm, output
#include "WireCellClus/NeutrinoPatternBase.h"   // first: it has no include guard
#include "WireCellClus/EgBuild.h"
#include "WireCellClus/ExternalPath.h"
#include "WireCellUtil/Units.h"

#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>

using namespace WireCell;
using namespace WireCell::Clus;

int main(int argc, char* argv[])
{
    if (argc != 2) {
        std::cerr << "usage: check_external_path <list>\n";
        return 2;
    }
    std::ifstream list(argv[1]);
    std::string row;
    int n = 0;
    while (std::getline(list, row)) {
        std::istringstream ss(row);
        std::string graph, lines, out;
        double step = 0;
        if (!(ss >> graph >> lines >> step >> out)) continue;
        const auto eg = PR::read_external_graph(graph);
        std::map<int, std::vector<Point>> fitted;    // a line of the file: segment id, then x y z (mm) of every point
        std::ifstream fl(lines);
        while (std::getline(fl, row)) {
            std::istringstream sl(row);
            int id = 0;
            double x, y, z;
            sl >> id;
            while (sl >> x >> y >> z) fitted[id].push_back(Point(x, y, z) * units::mm);
        }
        PR::ExternalPathStats st;
        const auto g = PR::place_held_ends(eg, step * units::mm, [&](int id) { return fitted.count(id) ? fitted.at(id) : std::vector<Point>(); }, st);

        Eg::File e;    // the marks on the same graph
        std::map<int, int> index;
        for (const auto& v : eg.vertices) {
            index[v.id] = e.vertices.size();
            e.vertices.push_back({{v.p.x() / units::mm, v.p.y() / units::mm, v.p.z() / units::mm}, v.fit, false});
        }
        for (const auto& s : eg.segments) {
            Eg::File::Seg q{index.at(s.v0), index.at(s.v1), {}, s.type == "track"};
            for (const auto& p : s.pts) q.pts.push_back({p.x() / units::mm, p.y() / units::mm, p.z() / units::mm});
            e.segments.push_back(q);
        }
        Eg::mark_hold(e);

        FILE* f = std::fopen(out.c_str(), "wx");
        if (!f) throw std::runtime_error("cannot write " + out);
        for (size_t i = 0; i < g.vertices.size(); ++i) {
            const auto& p = g.vertices[i].p;
            std::fprintf(f, "v %d %d %.17g %.17g %.17g\n", g.vertices[i].id, e.vertices[i].hold ? 1 : 0, p.x() / units::mm, p.y() / units::mm, p.z() / units::mm);
        }
        for (const auto& s : g.segments) {
            std::fprintf(f, "s %d", s.id);
            for (const auto& p : s.pts) std::fprintf(f, " %.17g %.17g %.17g", p.x() / units::mm, p.y() / units::mm, p.z() / units::mm);
            std::fputc('\n', f);
        }
        std::fprintf(f, "n %d %d %d %d %d %d %d\n", st.stepped, st.across, st.no_fit, st.no_line, st.turned, st.far, st.short_);
        std::fclose(f);
        ++n;
    }
    std::cout << "PATHCHECK " << n << " graphs" << std::endl;
    return n ? 0 : 1;
}
