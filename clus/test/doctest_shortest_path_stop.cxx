// pr_ml doc 92 O851 -- GraphAlgorithms::shortest_path stops its search at the destination: the same path as from the whole search, for
// every order of questions, with ties and zero weights, for destinations that are not connected, and after entries left the cache.

#include "WireCellClus/Graphs.h"
#include "WireCellUtil/doctest.h"

#include <boost/graph/dijkstra_shortest_paths.hpp>
#include <random>

using namespace WireCell::Clus::Graphs;

TEST_CASE("shortest path: the search that stops gives the path of the whole search")
{
    std::mt19937 gen(7);
    size_t asked = 0;
    for (int round = 0; round < 12; ++round) {
        const size_t n = 60 + 20 * round;
        Weighted::Graph graph(n + 5);   // the last five stay alone
        std::uniform_int_distribution<size_t> vertex(0, n - 1);
        std::uniform_int_distribution<int> weight(0, round % 2 ? 3 : 1000);   // odd rounds: many ties and zeros
        for (size_t e = 0; e < 3 * n; ++e) {
            const size_t a = vertex(gen), b = vertex(gen);
            if (a != b && !boost::edge(a, b, graph).second) add_edge(a, b, 0.25 * weight(gen), graph);
        }
        Weighted::GraphAlgorithms stops(graph, 8);
        std::uniform_int_distribution<size_t> any(0, n + 4);
        for (int q = 0; q < 400; ++q) {
            const size_t from = q % 3 ? vertex(gen) % 12 : any(gen), to = any(gen);   // few sources: asked again, also after they left the cache
            Weighted::GraphAlgorithms whole(graph, 1);
            const auto expected = whole.shortest_paths(from).path(to);
            if (q % 50 == 17) (void) stops.shortest_paths(from);   // the whole search in between
            const auto& got = stops.shortest_path(from, to);
            REQUIRE(got == expected);
            const auto& again = stops.shortest_path(from, any(gen));
            (void) again;
            REQUIRE(got == expected);   // still in its place
            ++asked;
        }
    }
    MESSAGE("paths compared: " << asked);
}
