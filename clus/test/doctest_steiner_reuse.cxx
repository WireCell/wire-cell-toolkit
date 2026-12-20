// pr_ml doc 87b O180: CreateSteinerGraph reuse_steiner rebuilds steiner_graph from the steiner_edges cloud SteinerTruthLabeler
// writes (src / dst / weight in boost::edges order, SteinerTruthLabeler.cxx:221-230).  These cases test that premise on the
// toolkit's own graph type: replaying add_edge row by row on graph_type(n) reproduces the edge sequence, every vertex's
// out-edge order (what BFS and Dijkstra tie-breaks see), the orientation and the bit-exact weights of a graph built the way
// Grapher builds steiner_graph (tree edges added only when absent, then same-blob edges).  The component path itself (carry,
// reuse, fallback, clean-up) needs an event and is gated by the SDCC A/B in the patch's note.

#include "WireCellClus/Graphs.h"
#include "WireCellUtil/doctest.h"

#include <algorithm>
#include <cstring>
#include <random>
#include <tuple>
#include <vector>

using namespace WireCell::Clus::Graphs;
using G = Weighted::graph_type;

namespace {
    struct Rows { std::vector<int> s, d; std::vector<double> w; };

    // The labeler's export (SteinerTruthLabeler.cxx:221-230).
    Rows export_edges(const G& g) {
        Rows r;
        const auto wm = boost::get(boost::edge_weight, g);
        for (auto [it, end] = boost::edges(g); it != end; ++it) {
            r.s.push_back(boost::source(*it, g));
            r.d.push_back(boost::target(*it, g));
            r.w.push_back(wm[*it]);
        }
        return r;
    }

    // The reuse_steiner rebuild.
    G rebuild(size_t n, const Rows& r) {
        G g(n);
        for (size_t i = 0; i < r.s.size(); ++i) boost::add_edge(size_t(r.s[i]), size_t(r.d[i]), r.w[i], g);
        return g;
    }

    // Per vertex, its out-edges in adjacency order as (target, weight bits).
    std::vector<std::vector<std::pair<size_t, uint64_t>>> adjacency(const G& g) {
        std::vector<std::vector<std::pair<size_t, uint64_t>>> a(boost::num_vertices(g));
        const auto wm = boost::get(boost::edge_weight, g);
        for (size_t v = 0; v < a.size(); ++v) {
            for (auto [it, end] = boost::out_edges(v, g); it != end; ++it) {
                double w = wm[*it]; uint64_t b; std::memcpy(&b, &w, sizeof b);
                a[v].emplace_back(boost::target(*it, g), b);
            }
        }
        return a;
    }

    // A graph built like Grapher's steiner_graph: tree edges sorted and deduplicated, each added if absent with an
    // orientation that varies, then "same-blob" edges between some vertex pairs, again only if absent.
    G grapher_like(size_t n, unsigned seed) {
        std::mt19937 rng(seed);
        std::uniform_real_distribution<double> uw(0.1, 50.0);
        G g(n);
        for (size_t v = 1; v < n; ++v) {
            const size_t u = rng() % v;
            const bool flip = rng() & 1;
            const size_t a = flip ? v : u, b = flip ? u : v;
            if (!boost::edge(a, b, g).second) boost::add_edge(a, b, uw(rng) * (0.8 + 0.4 * (rng() % 1000) / 1000.0), g);
        }
        for (int k = 0; k < int(n); ++k) {
            const size_t a = rng() % n, b = rng() % n;
            if (a != b && !boost::edge(a, b, g).second) boost::add_edge(a, b, uw(rng), g);
        }
        return g;
    }
}

TEST_CASE("steiner reuse: the row-order rebuild reproduces edges, adjacency order, orientation and weights")
{
    for (unsigned seed : {1u, 2u, 3u, 87u}) {
        const size_t n = 200 + 37 * seed;
        const G g0 = grapher_like(n, seed);
        const Rows r = export_edges(g0);
        const G g1 = rebuild(n, r);
        CHECK(boost::num_vertices(g1) == n);
        CHECK(boost::num_edges(g1) == boost::num_edges(g0));
        const Rows r1 = export_edges(g1);
        CHECK(r1.s == r.s);
        CHECK(r1.d == r.d);
        CHECK(std::memcmp(r1.w.data(), r.w.data(), r.w.size() * sizeof(double)) == 0);
        CHECK(adjacency(g1) == adjacency(g0));
    }
}

TEST_CASE("steiner reuse: a shuffled row order is caught (negative control)")
{
    const size_t n = 300;
    const G g0 = grapher_like(n, 7);
    Rows r = export_edges(g0);
    std::vector<size_t> idx(r.s.size());
    for (size_t i = 0; i < idx.size(); ++i) idx[i] = i;
    std::mt19937 rng(11);
    std::shuffle(idx.begin(), idx.end(), rng);
    Rows sh;
    for (size_t i : idx) { sh.s.push_back(r.s[i]); sh.d.push_back(r.d[i]); sh.w.push_back(r.w[i]); }
    const G g1 = rebuild(n, sh);
    CHECK(boost::num_edges(g1) == boost::num_edges(g0));     // the same edge set ...
    CHECK(adjacency(g1) != adjacency(g0));                   // ... but not the same adjacency order
}

TEST_CASE("steiner reuse: swapping one edge's orientation is caught (negative control)")
{
    const size_t n = 120;
    const G g0 = grapher_like(n, 5);
    Rows r = export_edges(g0);
    std::swap(r.s[0], r.d[0]);
    const G g1 = rebuild(n, r);
    const Rows r1 = export_edges(g1);
    CHECK((r1.s != export_edges(g0).s || r1.d != export_edges(g0).d));
}
