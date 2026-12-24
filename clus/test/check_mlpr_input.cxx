// Compare port stage A's columns (MlprInput) with the network input that the Python reference stored (pr_ml doc 109, page sec 3.6).
// Not a unit test: it needs the reference's files.
//
//   check_mlpr_input <drift volumes tsv> <list>     a line of the list: det event record graph-side reference (members F, X)
//
// The points and charges come from the record.  The toolkit's corrected x is made from the record's x (time taken off, trigger offset not).
// One line per event; the numbers are judged by the reader.  Points whose cluster has no known time in the record (tgt_frame_valid 0) and
// points near the edge of a drift volume are counted apart (page sec 3.4, 3.6).

#include "WireCellClus/MlprInput.h"
#include "mlpr_npz.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <set>
#include <sstream>
#include <tuple>

using namespace WireCell::Clus;

namespace {
    const std::vector<std::string> dets{"pdhd", "pdvd", "sbnd", "fdhd", "fdvd"};

    Mlpr::InputSettings settings(int det, const std::string& tsv)
    {
        const double speed[] = {1.576, 1.48073, 1.563, 1.60563, 1.60563}, offset[] = {249.562, 249.763, -0.980, 0, 0};
        const double life[] = {35.0, 17.2, 35.0, 10.4, 10.4};
        const double unit[] = {4175.9404296875, 8626.2919921875, 4521.4755859375, 3333.17529296875, 6973.53076171875};
        Mlpr::InputSettings s;
        s.detector = static_cast<Mlpr::Detector>(det);
        s.speed = speed[det];
        s.trigger_offset = offset[det];
        s.lifetime = life[det];
        s.unit = unit[det];
        s.extra_time = det == 3 ? 1.819 : 0.0;
        std::ifstream f(tsv);
        if (!f) throw std::runtime_error("cannot open " + tsv);
        std::set<std::tuple<int, double, double, double>> seen;
        std::string line;
        while (std::getline(f, line)) {
            std::istringstream ss(line);
            std::string d, anode, face;
            double r, a, c;
            int dirx;
            if (line.empty() || line[0] == '#' || !(ss >> d >> anode >> face >> r >> a >> c >> dirx) || d != dets[det]) continue;
            if (seen.insert({dirx, r, a, c}).second) s.volumes.push_back({dirx, r, a, c});
        }
        return s;
    }
}  // namespace

int main(int argc, char* argv[])
{
    if (argc != 3) {
        std::cerr << "usage: check_mlpr_input <drift volumes tsv> <list>\n";
        return 2;
    }
    try {
        std::ifstream fl(argv[2]);
        std::string line;
        size_t events = 0, all = 0;
        while (std::getline(fl, line)) {
            std::istringstream ss(line);
            std::string det, ev, rec, side, ref;
            if (!(ss >> det >> ev >> rec >> side >> ref)) throw std::runtime_error("bad line: " + line);
            const int d = std::find(dets.begin(), dets.end(), det) - dets.begin();
            if (d == 5) throw std::runtime_error("detector " + det);
            const auto cfg = settings(d, argv[1]);
            mlpr_npz::File r(rec), g(side), want(ref);
            Mlpr::InputPoints p;
            const auto wide = [&r](const char* k) {
                const auto v = r.get<float>(k);
                return std::vector<double>(v.begin(), v.end());
            };
            const auto dir = r.ints("pt_dir"), pop = g.ints("pop"), valid = r.ints("tgt_frame_valid");
            p.dirx.assign(dir.begin(), dir.end());
            p.x = wide("pt_x");
            for (size_t i = 0; i < p.x.size(); ++i) p.x[i] -= p.dirx[i] * cfg.speed * cfg.trigger_offset;
            p.y = wide("pt_y");
            p.z = wide("pt_z");
            p.charge = {wide("pt_q"), wide("pt_uq"), wide("pt_vq"), wide("pt_wq")};
            p.error = {wide("pt_uqe"), wide("pt_vqe"), wide("pt_wqe")};
            for (auto q : pop) p.no_single_blob.push_back(q == 2);
            const auto got = Mlpr::network_input(p, cfg);
            const auto F = want.get<float>("F"), X = want.get<float>("X");
            const size_t n = p.size();
            if (F.size() != n * 19 || X.size() != n * 3 || valid.size() != n) throw std::runtime_error(ev + ": point counts differ");
            size_t posbits = 0, bits = 0, over = 0, flags = 0, apart = 0;
            double big = 0, bigpos = 0;
            for (size_t i = 0; i < n; ++i) {
                const float *a = &got.f[19 * i], *b = &F[19 * i];
                posbits += std::memcmp(a, b, 12) != 0 || std::memcmp(&got.x[3 * i], &X[3 * i], 12) != 0;
                bits += std::memcmp(a, b, 19 * sizeof(float)) != 0;
                for (int k = 0; k < 3; ++k) bigpos = std::max(bigpos, 1000.0 * std::abs(double(a[k]) - b[k]));
                for (int k = 10; k < 19; ++k) {
                    if (a[k] != b[k]) {
                        ++flags;
                        break;
                    }
                }
                const bool out = got.near_edge[i] || !valid[i];
                apart += out;
                double m = 0;
                for (int k = 3; k < 10; ++k) m = std::max(m, std::abs(double(a[k]) - b[k]));
                if (out) continue;
                big = std::max(big, m);
                over += !(m <= 1e-5);
            }
            printf("A %s %s points %zu position-bits %zu position-mm %.3g logs %.3g logs-over %zu flags %zu cleared %zu %zu %zu apart %zu any-bit %zu no-volume %zu\n",
                   det.c_str(), ev.c_str(), n, posbits, bigpos, big, over, flags, got.cleared[0], got.cleared[1], got.cleared[2], apart, bits, got.in_no_volume);
            ++events;
            all += n;
        }
        printf("A END %zu events, %zu points\n", events, all);
        return 0;
    }
    catch (const std::exception& e) {
        std::cerr << "check_mlpr_input: " << e.what() << "\n";
        return 1;
    }
}
