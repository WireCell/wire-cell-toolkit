// Run InterPieces::make_pieces and make_values on stored events (pr_ml doc 123, O1116), for the comparison with the Python programs.
// Not a unit test: it needs those files.
//
//   check_inter_pieces <geometry.json> <list>     a line of the list: detector, points .npz, file of 64-bit x, graph.json, output
//
// points .npz: pt_xraw pt_y pt_z pt_q pt_wpid.  The file of x: one 64-bit number per point, x in the frame of the graph.
// output: arrays one after the other, each: type (4 bytes: 0 float32, 1 int64, 2 float64), number of dimensions (4), sizes (8 each), values.
// No label is read.

#include "WireCellClus/InterPieces.h"
#include "WireCellUtil/Persist.h"
#include "mlpr_npz.h"

#include <sys/resource.h>

#include <chrono>
#include <iostream>
#include <sstream>

using namespace WireCell;
using namespace WireCell::Clus::InterPieces;

namespace {
    struct Writer {
        std::ofstream f;
        template <class T>
        void put(int type, const std::vector<int64_t>& shape, const std::vector<T>& v)
        {
            const int32_t head[2] = {type, static_cast<int32_t>(shape.size())};
            f.write(reinterpret_cast<const char*>(head), sizeof head);
            f.write(reinterpret_cast<const char*>(shape.data()), 8 * shape.size());
            f.write(reinterpret_cast<const char*>(v.data()), sizeof(T) * v.size());
        }
        void ints(const std::vector<int64_t>& v, int64_t columns = 0)
        {
            const int64_t n = v.size();
            put(1, columns ? std::vector<int64_t>{n / columns, columns} : std::vector<int64_t>{n}, v);
        }
    };
    Point3 point(const Json::Value& v) { return {v[0].asDouble(), v[1].asDouble(), v[2].asDouble()}; }
    std::vector<int> numbers(const Json::Value& v)
    {
        std::vector<int> o;
        for (const auto& x : v) o.push_back(x.asInt());
        return o;
    }
    Graph graph(const std::string& file)
    {
        const auto J = Persist::load(file);
        Graph g;
        for (const auto& c : J["clumps"]) {
            for (const auto& p : c["pts"]) g.clumps.push_back(point(p));
        }
        for (const auto& s : J["segments"]) {
            Line l;
            l.id = s["id"].asInt();
            l.track = s["type"].asString() == "track";
            l.ends = {s["v"][0].asInt(), s["v"][1].asInt()};
            for (const auto& p : s["pts"]) l.points.push_back(point(p));
            g.lines.push_back(std::move(l));
        }
        for (const auto& t : J["trunks"]) g.trunks.push_back({t["id"].asInt(), numbers(t["segments"]), point(t["start"]), point(t["axis"]), t["found"].asBool(), t["length"].asDouble(), t["to_core"].asDouble()});
        for (const auto& b : J["bodies"]) g.bodies.push_back({b["id"].asInt(), numbers(b["segments"]), point(b["start"]), point(b["axis"]), b["trunk"].asInt(), b["length"].asDouble(), b["width"].asDouble()});
        return g;
    }
}  // namespace

int main(int argc, char* argv[])
{
    if (argc != 3) {
        std::cerr << "usage: check_inter_pieces <geometry.json> <list>\n";
        return 2;
    }
    try {
        const auto J = Persist::load(argv[1]);
        std::ifstream list(argv[2]);
        std::string row;
        size_t events = 0;
        while (std::getline(list, row)) {
            std::istringstream ss(row);
            std::string det, points, frame, graph_file, output;
            if (!(ss >> det >> points >> frame >> graph_file >> output)) continue;
            Geometry geo;
            for (const auto& v : J[det]["volumes"]) geo.volumes.push_back({v["anode_x"].asDouble(), v["cathode_x"].asDouble(), v["drift_sign"].asDouble()});
            if (!J[det]["longest_drift_past_cathode"].isNull()) geo.past_cathode = J[det]["longest_drift_past_cathode"].asDouble();
            const mlpr_npz::File f(points);
            const auto x = f.get<float>("pt_xraw"), y = f.get<float>("pt_y"), z = f.get<float>("pt_z"), q = f.get<float>("pt_q");
            const auto w = f.ints("pt_wpid");
            Image im;
            im.x.resize(x.size());
            std::ifstream fx(frame, std::ios::binary);
            if (!fx.read(reinterpret_cast<char*>(im.x.data()), 8 * x.size()) || fx.peek() != EOF) throw std::runtime_error("the file of x has another length");
            for (size_t i = 0; i < x.size(); ++i) {
                im.points.push_back({x[i], y[i], z[i]});
                im.q.push_back(std::max(static_cast<double>(q[i]), 0.0));
                im.volume.push_back(J[det]["volume_of_anode_face"][std::to_string(w[i] >> 4) + "," + std::to_string((w[i] >> 3) & 1)].asInt());
            }
            const Graph g = graph(graph_file);
            const auto t0 = std::chrono::steady_clock::now();
            const Pieces p = make_pieces(im, geo, g);
            const auto t1 = std::chrono::steady_clock::now();
            const Values v = make_values(p, im, geo, g);
            const auto t2 = std::chrono::steady_clock::now();

            Writer o{std::ofstream(output, std::ios::binary)};
            const int64_t n = p.pieces.size(), m = v.links.size();
            o.ints({p.point_piece.begin(), p.point_piece.end()});
            o.ints({p.point_unit.begin(), p.point_unit.end()});
            std::vector<int64_t> a, b;
            for (const auto& u : p.units) {
                a.push_back(u.kind);
                b.push_back(u.piece);
            }
            o.ints(a);
            o.ints(b);
            a.clear();
            std::vector<double> arc;
            for (size_t i = 0; i < p.pieces.size(); ++i) {
                const auto& e = p.pieces[i];
                a.insert(a.end(), {e.kind, e.volume, e.line, static_cast<int64_t>(e.points.size()), v.large[i]});
                arc.insert(arc.end(), {e.arc[0], e.arc[1], e.q});
            }
            o.ints(a, 5);
            o.put(2, {n, 3}, arc);
            std::vector<float> h;
            for (const auto& r : v.pieces) h.insert(h.end(), r.begin(), r.end());
            o.put(0, {n, static_cast<int64_t>(kPieceValues)}, h);
            a.clear();
            for (size_t i = 0; i < v.links.size(); ++i) a.insert(a.end(), {v.links[i][0], v.links[i][1], v.rank[i]});
            o.ints(a, 3);
            h.clear();
            for (const auto& r : v.link_values) h.insert(h.end(), r.begin(), r.end());
            o.put(0, {m, static_cast<int64_t>(kLinkValues)}, h);
            if (!o.f.flush()) throw std::runtime_error("cannot write " + output);
            rusage u;
            getrusage(RUSAGE_SELF, &u);
            auto sec = [](auto d) { return std::chrono::duration<double>(d).count(); };
            std::cout << "IPCHECK " << output << " " << x.size() << " points " << n << " pieces " << m << " links " << sec(t1 - t0) << " s step 1 " << sec(t2 - t1) << " s step 2 " << u.ru_maxrss / 1024 << " MB" << std::endl;
            ++events;
        }
        std::cout << "IPCHECK END " << events << " events" << std::endl;
        return events ? 0 : 1;
    }
    catch (const std::exception& e) {
        std::cerr << "FAILED " << e.what() << std::endl;
        return 1;
    }
}
