// Steps of pr_ml/docs/121_results/scripts/d121_ql_test_r1.py (piece_light, chain, ids), 123_results/mlpr_r1/d123_ct_groups_r1.py (decode) and
// 121_results/scripts/d121_decode_r1.cxx; their names stand at each part.
#include "WireCellClus/InterGroups.h"
#include "WireCellUtil/Exceptions.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <tuple>
#include <unordered_map>

using namespace WireCell;
using namespace WireCell::Clus;
using namespace WireCell::Clus::InterGroups;

namespace {
    void need(bool ok, const char* what)
    {
        if (!ok) raise<ValueError>("InterGroups: %s", what);
    }

    double logit(double p)
    {
        p = std::min(std::max(p, 1e-4), 1 - 1e-4);
        return std::log(p / (1 - p));
    }

    struct Candidate {
        double score;    ///< the sum with its sign turned, as in Python's heap
        int a, b, version_a, version_b;
    };
    // order of Python's tuples (-v, a, b, version a, version b): the smallest comes first
    bool later(const Candidate& x, const Candidate& y)
    {
        return std::tie(x.score, x.a, x.b, x.version_a, x.version_b) > std::tie(y.score, y.a, y.b, y.version_a, y.version_b);
    }

    // d121_decode_r1.cxx
    std::vector<int> search(size_t n, const std::vector<Link>& links, const std::vector<double>& s, const std::vector<char>& across, std::vector<Range> r, double tol)
    {
        std::vector<int> parent(n), version(n, 0);
        std::iota(parent.begin(), parent.end(), 0);
        auto root = [&](int a) {
            while (parent[a] != a) {
                parent[a] = parent[parent[a]];
                a = parent[a];
            }
            return a;
        };
        for (int step = 0; step < 2; ++step) {    // first inside the volumes, then with the links across
            std::vector<std::unordered_map<int, double>> nb(n);
            for (size_t j = 0; j < links.size(); ++j) {
                if (step == 0 && across[j]) continue;
                const int a = root(links[j][0]), b = root(links[j][1]);
                if (a != b) {
                    nb[a][b] += s[j];
                    nb[b][a] += s[j];
                }
            }
            std::vector<Candidate> heap;
            for (size_t i = 0; i < n; ++i) {
                const int a = i;
                for (const auto& [b, v] : nb[a]) {
                    if (a < b && v > 0) heap.push_back({-v, a, b, version[a], version[b]});
                }
            }
            std::make_heap(heap.begin(), heap.end(), later);
            while (!heap.empty()) {
                std::pop_heap(heap.begin(), heap.end(), later);
                const Candidate t = heap.back();
                heap.pop_back();
                const int a = t.a, b = t.b;
                if (parent[a] != a || parent[b] != b || t.version_a != version[a] || t.version_b != version[b]) continue;
                const Range both{std::max(r[a].low, r[b].low), std::min(r[a].high, r[b].high)};
                if (both.low - tol > both.high + tol) continue;
                parent[b] = a;
                r[a] = both;
                ++version[a];
                ++version[b];
                std::unordered_map<int, double> old;
                old.swap(nb[b]);
                for (const auto& [k, v] : old) {
                    if (k == a) continue;
                    nb[a][k] += v;
                    nb[k][a] += v;
                    nb[k].erase(b);
                }
                nb[a].erase(b);
                for (const auto& [k, v] : nb[a]) {
                    if (v > 0 && parent[k] == k) {
                        const int x = std::min(a, k), y = std::max(a, k);
                        heap.push_back({-v, x, y, version[x], version[y]});
                        std::push_heap(heap.begin(), heap.end(), later);
                    }
                }
            }
        }
        std::vector<int> number(n, -1), out(n);
        int c = 0;
        for (size_t i = 0; i < n; ++i) {
            const int k = root(i);
            if (number[k] < 0) number[k] = c++;
            out[i] = number[k];
        }
        return out;
    }
}  // namespace

// the cut of d121_net_r1.load / d123_ts_linkflat_r1.py
InterGroups::Links InterGroups::nearest_links(const InterPieces::Values& v, int near, int across)
{
    need(v.rank.size() == v.links.size() && v.link_values.size() == v.links.size(), "links, ranks and values of another number");
    static const size_t same = std::find(InterPieces::link_names().begin(), InterPieces::link_names().end(), "same_dv") - InterPieces::link_names().begin();
    Links o;
    for (size_t j = 0; j < v.links.size(); ++j) {
        const bool x = v.link_values[j].at(same) == 0;
        if (v.rank[j] > (x ? across : near)) continue;
        o.links.push_back(v.links[j]);
        o.across.push_back(x);
        o.values.push_back(v.link_values[j]);
    }
    return o;
}

Bundles InterGroups::make_bundles(const InterPieces::Pieces& pieces, const std::vector<int>& point_cluster, const std::vector<double>& charge, const std::map<int, Label>& labels, double gap)
{
    const size_t n = pieces.pieces.size(), m = pieces.point_piece.size();
    need(point_cluster.size() == m && charge.size() == m, "cluster and charge for each point");
    struct Part {
        double q{0};
        int64_t points{0};
    };
    std::vector<std::map<int, Part>> parts(n);    // charge of each piece by cluster, added in the order of the points
    for (size_t i = 0; i < m; ++i) {
        need(pieces.point_piece[i] >= 0 && static_cast<size_t>(pieces.point_piece[i]) < n, "a point without a piece");
        auto& p = parts[pieces.point_piece[i]][point_cluster[i]];
        p.q += charge[i];
        ++p.points;
    }
    const double none = std::numeric_limits<double>::quiet_NaN();
    Bundles o{std::vector<double>(n, none), std::vector<double>(n, none), std::vector<int>(n, -1), std::vector<int64_t>(n, -1)};
    // piece_light: most charge, then most points, then one with a time, then the lower number
    for (size_t i = 0; i < n; ++i) {
        need(!parts[i].empty(), "a piece without a point");
        struct Sum {
            Part all;
            bool labelled{false};
            double id{0};
            int cluster{0};
            Part best;
        };
        std::map<std::pair<bool, double>, Sum> sums;
        for (const auto& [c, p] : parts[i]) {
            const auto it = labels.find(c);
            const bool has = it != labels.end();
            auto [at, fresh] = sums.try_emplace({has, has ? it->second.id : 0.0});
            Sum& s = at->second;
            s.all.q += p.q;
            s.all.points += p.points;
            s.labelled = has;
            s.id = at->first.second;
            if (fresh || p.q > s.best.q || (p.q == s.best.q && p.points > s.best.points)) {    // clusters come in rising order: the lower one stays
                s.cluster = c;
                s.best = p;
            }
        }
        const Sum* top = nullptr;
        for (const auto& [_, s] : sums) {
            if (!top || std::make_tuple(s.all.q, s.all.points, s.labelled, -s.id) > std::make_tuple(top->all.q, top->all.points, top->labelled, -top->id)) top = &s;
        }
        if (top->labelled) {
            o.time[i] = labels.at(top->cluster).time;
            o.id[i] = top->id;
        }
        else {
            o.cluster[i] = top->cluster;
        }
    }
    // chain, ids
    std::vector<size_t> order;
    for (size_t i = 0; i < n; ++i) {
        if (o.cluster[i] >= 0) o.bundle[i] = kAlone + o.cluster[i];
        else order.push_back(i);
    }
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return o.time[a] < o.time[b]; });
    int64_t g = 0;
    for (size_t k = 0; k < order.size(); ++k) {
        if (k && o.time[order[k]] - o.time[order[k - 1]] > gap) ++g;
        o.bundle[order[k]] = g;
    }
    return o;
}

std::vector<Range> InterGroups::drift_ranges(const InterPieces::Pieces& pieces, const InterPieces::Values& values, const InterPieces::Geometry& geometry)
{
    need(values.pieces.size() == pieces.pieces.size(), "values for each piece");
    const auto& N = InterPieces::piece_names();
    static const size_t lo = std::find(N.begin(), N.end(), "tlo") - N.begin(), hi = std::find(N.begin(), N.end(), "thi") - N.begin();
    std::vector<Range> o;
    for (size_t i = 0; i < pieces.pieces.size(); ++i) {
        const auto& w = geometry.volumes.at(pieces.pieces[i].volume);
        const double length = std::abs(w.cathode_x - w.anode_x);
        o.push_back({values.pieces[i].at(lo) * length, values.pieces[i].at(hi) * length});
    }
    return o;
}

// d123_ct_groups_r1.decode, d121_net_read_r3.decode
std::vector<int> InterGroups::make_groups(const std::vector<double>& q, const std::vector<Link>& links, const std::vector<char>& across, const std::vector<std::vector<float>>& scores, double strictness,
                                          const std::vector<int64_t>& bundle, const std::vector<Range>& ranges, double tolerance)
{
    const size_t n = q.size();
    need(across.size() == links.size() && bundle.size() == n && ranges.size() == n && !scores.empty(), "sizes do not fit");
    for (const auto& s : scores) need(s.size() == links.size(), "a score for each link");
    std::vector<Link> in;
    std::vector<char> x;
    std::vector<double> s;
    for (size_t j = 0; j < links.size(); ++j) {
        const auto [a, b] = links[j];
        need(a >= 0 && b >= 0 && static_cast<size_t>(std::max(a, b)) < n, "a link to a piece that is not there");
        if (bundle[a] != bundle[b]) continue;
        double sum = 0;
        for (const auto& p : scores) sum += std::min(std::max(logit(p[j]), -12.0), 12.0);
        const double p = 1 / (1 + std::exp(-(sum / scores.size() - strictness)));
        in.push_back(links[j]);
        x.push_back(across[j]);
        s.push_back(std::sqrt(std::min(q[a], q[b])) * logit(p));
    }
    return search(n, in, s, x, ranges, tolerance);
}
