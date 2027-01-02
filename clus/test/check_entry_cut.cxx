// Run the finer cut near the lower end of a cosmic (EntryPoints::find, InterPieces::cut_again; pr_ml doc 123, O1187) on stored events, for the
// comparison with the Python program.  Not a unit test: it needs those files.
//
//   check_entry_cut <list>     a line of the list: "x" or "y" (the coordinate that grows upwards), input .npz, output
//
// input: x (float64, in the frame of the graph), yzq (float32, three columns), piece, unit (of every point), unit_kind, unit_piece, piece_kind,
// group (the interaction of every piece, -1: none), ends_group (the same for the search of the ends alone: -1 for a piece that the Python test
// left out there).  Every interaction is taken as a cosmic.
// output: the new piece of every point (int64), one number per new piece: the old one (int64), and per interaction its number, found, the lower
// end (float64, five columns); each with a head: number of values (int64).

#include "WireCellClus/EntryPoints.h"
#include "WireCellClus/InterCut.h"
#include "mlpr_npz.h"

#include <fstream>
#include <iostream>
#include <numeric>
#include <sstream>

using namespace WireCell::Clus;
using namespace WireCell::Clus::InterPieces;

namespace {
    template <class T>
    void put(std::ofstream& f, const std::vector<T>& v)
    {
        const int64_t n = v.size();
        f.write(reinterpret_cast<const char*>(&n), 8);
        f.write(reinterpret_cast<const char*>(v.data()), sizeof(T) * v.size());
    }
}  // namespace

int main(int argc, char* argv[])
{
    if (argc != 2) {
        std::cerr << "usage: check_entry_cut <list>\n";
        return 2;
    }
    try {
        std::ifstream list(argv[1]);
        std::string row;
        size_t events = 0;
        while (std::getline(list, row)) {
            std::istringstream ss(row);
            std::string up, input, output;
            if (!(ss >> up >> input >> output)) continue;
            const mlpr_npz::File f(input);
            const auto x = f.get<double>("x");
            const auto yzq = f.get<float>("yzq");
            const auto piece = f.ints("piece"), unit = f.ints("unit"), unit_kind = f.ints("unit_kind"), unit_piece = f.ints("unit_piece"), piece_kind = f.ints("piece_kind"), group = f.ints("group"), ends_group = f.ints("ends_group");
            Image im;
            EntryPoints::Image seen;
            FinerPieces first;
            first.pieces.pieces.resize(piece_kind.size());
            first.pieces.units.resize(unit_kind.size());
            for (size_t i = 0; i < piece_kind.size(); ++i) first.pieces.pieces[i].kind = piece_kind[i];
            for (size_t u = 0; u < unit_kind.size(); ++u) {
                first.pieces.units[u].kind = unit_kind[u];
                first.pieces.units[u].piece = unit_piece[u];
                first.pieces.pieces.at(unit_piece[u]).units.push_back(u);
            }
            for (size_t i = 0; i < x.size(); ++i) {
                im.points.push_back({x[i], yzq[3 * i], yzq[3 * i + 1]});
                im.q.push_back(yzq[3 * i + 2]);
                first.pieces.pieces.at(piece[i]).points.push_back(i);
                first.pieces.pieces[piece[i]].q += im.q.back();
                first.pieces.units.at(unit[i]).points.push_back(i);
            }
            im.x = x;
            im.volume.assign(x.size(), 0);
            first.pieces.point_piece.assign(piece.begin(), piece.end());
            first.pieces.point_unit.assign(unit.begin(), unit.end());
            first.old.resize(piece_kind.size());
            std::iota(first.old.begin(), first.old.end(), 0);

            seen.points = im.points;
            seen.piece.assign(piece.begin(), piece.end());
            seen.kind.assign(piece_kind.begin(), piece_kind.end());
            seen.group.assign(ends_group.begin(), ends_group.end());
            EntryPoints::Settings set;
            set.up = up == "x" ? 0 : 1;
            std::map<int, Point3> lower;
            std::vector<double> ends;
            for (const auto& r : EntryPoints::find(seen, {}, set)) {
                const bool found = r.by == EntryPoints::kUpperEnd;
                if (found) lower[r.group] = r.other;
                ends.insert(ends.end(), {double(r.group), double(found), r.other[0], r.other[1], r.other[2]});
            }
            std::vector<std::optional<Point3>> place(piece_kind.size());
            for (size_t i = 0; i < place.size(); ++i) {
                const auto it = lower.find(group[i]);
                if (it != lower.end()) place[i] = it->second;
            }
            const auto out = cut_again(first, im, place);
            std::ofstream o(output, std::ios::binary);
            put(o, std::vector<int64_t>(out.pieces.point_piece.begin(), out.pieces.point_piece.end()));
            put(o, std::vector<int64_t>(out.old.begin(), out.old.end()));
            put(o, ends);
            if (!o.flush()) throw std::runtime_error("cannot write " + output);
            ++events;
        }
        std::cout << "ENTRYCUT END " << events << " events" << std::endl;
        return events ? 0 : 1;
    }
    catch (const std::exception& e) {
        std::cerr << "FAILED " << e.what() << std::endl;
        return 1;
    }
}
