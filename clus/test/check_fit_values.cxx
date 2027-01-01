// Run FitValues on stored events (pr_ml doc 123, O1139), for the comparison with the Python programs.  Not a unit test: it needs files.
//
//   check_fit_values <list>      a line of the list: input .npz, output .bin (new)
//
// in:  lines: ln_id, ln_from (rows of ln_pts, one more than lines), ln_pts;  fit: sg_id, sg_from, sg_pts, sg_dqdx, sg_chi2;
//      table: tb (segment, line, reliable, trunk, order, body);  trunks of the graph: tk_id, tk_from, tk_lines, tk_num (found, length, core, axis, start);
//      trunks of the fit: pr_id, pr_num (found, length, core, axis, start, ten charges);  pieces: pc_seg, pc_arc.  Whole numbers int64, others double
// out: doubles, one block after the other, each with its length first: match (segment, how) per line; per line 6 numbers; number of points per line;
//      arc, dqdx, chi2, distance of all points; values of the pieces; piece of every trunk
#include "WireCellClus/FitValues.h"
#include "mlpr_npz.h"

#include <chrono>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <sstream>

using namespace WireCell::Clus;

namespace {
    using V = std::vector<double>;
    void put(std::ofstream& o, const V& v)
    {
        const double n = v.size();
        o.write(reinterpret_cast<const char*>(&n), sizeof n);
        o.write(reinterpret_cast<const char*>(v.data()), v.size() * sizeof(double));
    }
    std::vector<FitValues::Point3> points(const V& p, int64_t from, int64_t to)
    {
        std::vector<FitValues::Point3> r;
        for (int64_t i = from; i < to; ++i) r.push_back({p.at(3 * i), p.at(3 * i + 1), p.at(3 * i + 2)});
        return r;
    }
    double run(const std::string& in, const std::string& out)
    {
        const mlpr_npz::File f(in);
        const auto I = [&](const char* k) { return f.get<int64_t>(k); };
        const auto D = [&](const char* k) { return f.get<double>(k); };
        std::vector<FitValues::Line> lines;
        {
            const auto id = I("ln_id"), from = I("ln_from");
            const auto p = D("ln_pts");
            for (size_t i = 0; i < id.size(); ++i) {
                FitValues::Line l;
                l.id = id[i];
                l.ends = {0, 0};
                l.points = points(p, from[i], from[i + 1]);
                lines.push_back(l);
            }
        }
        std::vector<FitValues::Segment> segments;
        {
            const auto id = I("sg_id"), from = I("sg_from");
            const auto p = D("sg_pts"), q = D("sg_dqdx"), c = D("sg_chi2");
            for (size_t i = 0; i < id.size(); ++i)
                segments.push_back({id[i], points(p, from[i], from[i + 1]), V(q.begin() + from[i], q.begin() + from[i + 1]), V(c.begin() + from[i], c.begin() + from[i + 1])});
        }
        std::vector<FitValues::Member> members;
        const auto tb = I("tb");
        for (size_t i = 0; i + 6 <= tb.size(); i += 6) members.push_back({tb[i], int(tb[i + 1]), int(tb[i + 2]), int(tb[i + 3]), int(tb[i + 4]), int(tb[i + 5])});
        std::vector<FitValues::Trunk> trunks;
        {
            const auto id = I("tk_id"), from = I("tk_from"), l = I("tk_lines");
            const auto x = D("tk_num");
            for (size_t i = 0; i < id.size(); ++i) {
                FitValues::Trunk t;
                const double* v = &x.at(9 * i);
                t.id = id[i];
                t.lines.assign(l.begin() + from[i], l.begin() + from[i + 1]);
                t.found = v[0] != 0;
                t.length = v[1];
                t.to_core = v[2];
                t.axis = {v[3], v[4], v[5]};
                t.start = {v[6], v[7], v[8]};
                trunks.push_back(t);
            }
        }
        std::vector<FitValues::Profile> profiles;
        {
            const auto id = I("pr_id");
            const auto x = D("pr_num");
            for (size_t i = 0; i < id.size(); ++i) {
                FitValues::Profile t;
                const double* v = &x.at(19 * i);
                t.trunk = id[i];
                t.found = v[0] != 0;
                t.length = v[1];
                t.to_core = v[2];
                t.axis = {v[3], v[4], v[5]};
                t.start = {v[6], v[7], v[8]};
                std::copy(v + 9, v + 19, t.dqdx.begin());
                profiles.push_back(t);
            }
        }
        std::vector<FitValues::Part> parts;
        {
            const auto s = I("pc_seg");
            const auto a = D("pc_arc");
            for (size_t i = 0; i < s.size(); ++i) parts.push_back({int(s[i]), {a.at(2 * i), a.at(2 * i + 1)}});
        }
        const auto t0 = std::chrono::steady_clock::now();
        const auto fits = FitValues::line_fits(segments, members, lines);
        const auto values = FitValues::piece_values(parts, fits, profiles, lines, trunks);
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();

        std::ofstream o(out, std::ios::binary);
        V b;
        for (const auto& m : FitValues::match_lines(segments, members, lines)) b.insert(b.end(), {double(m.segment), double(m.how)});
        put(o, b);
        b.clear();
        for (const auto& l : fits) b.insert(b.end(), {double(l.how), l.length, double(l.reliable), double(l.trunk), double(l.order), double(l.body)});
        put(o, b);
        b.clear();
        for (const auto& l : fits) b.push_back(l.arc.size());
        put(o, b);
        for (auto m : {&FitValues::LineFit::arc, &FitValues::LineFit::dqdx, &FitValues::LineFit::chi2, &FitValues::LineFit::distance}) {
            b.clear();
            for (const auto& l : fits) b.insert(b.end(), (l.*m).begin(), (l.*m).end());
            put(o, b);
        }
        b.clear();
        for (const auto& p : values.pieces) b.insert(b.end(), p.begin(), p.end());
        put(o, b);
        put(o, V(values.trunk_piece.begin(), values.trunk_piece.end()));
        if (!o.flush()) throw std::runtime_error("cannot write " + out);
        return ms;
    }
}  // namespace

int main(int argc, char* argv[])
try {
    if (argc != 2) {
        std::cerr << "usage: check_fit_values <list>\n";
        return 2;
    }
    std::ifstream l(argv[1]);
    std::string line, in, out;
    while (std::getline(l, line)) {
        std::istringstream s(line);
        if (s >> in >> out) std::printf("%s %.2f ms\n", in.c_str(), run(in, out));
    }
}
catch (const std::exception& e) {
    std::cerr << "STOP: " << e.what() << "\n";
    return 1;
}
