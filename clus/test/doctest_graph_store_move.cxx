// pr_ml doc 92 O936 -- give_graph / take_graph move a graph by swapping boost's two containers (Facade_Mixins.cxx).  The stored graph must be
// the given one in every order that a program can walk: the edges, the edges of each vertex, the weights; also after edges are removed.
// A plain copy of the graph, which is what the store held before, is the reference.

#include "WireCellClus/Facade_Cluster.h"
#include "WireCellUtil/doctest.h"

#include <boost/graph/dijkstra_shortest_paths.hpp>

#include <random>
#include <tuple>
#include <vector>

using namespace WireCell::Clus;
using Graph = Facade::Mixins::Graphs::graph_type;
using Points = WireCell::PointCloud::Tree::Points;

namespace {
using Row = std::tuple<size_t, size_t, double>;

std::vector<Row> all_edges(const Graph& g)
{
    std::vector<Row> r;
    for (auto [e, end] = boost::edges(g); e != end; ++e) r.emplace_back(boost::source(*e, g), boost::target(*e, g), boost::get(boost::edge_weight, g, *e));
    return r;
}

std::vector<std::vector<Row>> edges_of_vertices(const Graph& g)
{
    std::vector<std::vector<Row>> r(boost::num_vertices(g));
    for (size_t v = 0; v < r.size(); ++v)
        for (auto [e, end] = boost::out_edges(v, g); e != end; ++e) r[v].emplace_back(boost::source(*e, g), boost::target(*e, g), boost::get(boost::edge_weight, g, *e));
    return r;
}

std::vector<size_t> indices(const Graph& g)
{
    std::vector<size_t> r;
    for (size_t v = 0; v < boost::num_vertices(g); ++v) r.push_back(boost::get(boost::vertex_index, g, v));
    return r;
}

std::vector<size_t> tree_from(const Graph& g, size_t v)
{
    std::vector<size_t> p(boost::num_vertices(g));
    if (!p.empty()) boost::dijkstra_shortest_paths(g, v, boost::predecessor_map(p.data()));
    return p;
}

void same(const Graph& a, const Graph& b)
{
    REQUIRE(boost::num_vertices(a) == boost::num_vertices(b));
    REQUIRE(boost::num_edges(a) == boost::num_edges(b));
    CHECK(all_edges(a) == all_edges(b));
    CHECK(edges_of_vertices(a) == edges_of_vertices(b));
    CHECK(indices(a) == indices(b));
    CHECK(tree_from(a, 0) == tree_from(b, 0));   // equal weights stand in it: the tree depends on the order
}

Graph some_graph(unsigned seed)
{
    std::mt19937 gen(seed);
    const size_t n = 2 + gen() % 300, m = gen() % (4 * n);
    Graph g(n);
    for (size_t k = 0; k < m; ++k) boost::add_edge(gen() % n, gen() % n, 1.0 + gen() % 5, g);   // loops, double edges and equal weights too
    for (size_t k = 0; k < m / 5; ++k) boost::remove_edge(gen() % n, gen() % n, g);
    return g;
}
}  // namespace

TEST_CASE("graph store: a graph given and taken keeps every order")
{
    Points::node_t node;
    auto* cluster = node.value.facade<Facade::Cluster>();
    for (unsigned seed = 1; seed <= 60; ++seed) {
        CAPTURE(seed);
        Graph g = some_graph(seed), reference = g;
        auto& kept = cluster->give_graph("a", std::move(g));   // replaces the one of the last round
        CHECK(boost::num_vertices(g) == 0);
        CHECK(boost::num_edges(g) == 0);
        CHECK(&kept == &cluster->get_graph("a"));
        same(kept, reference);

        // the kept graph can be changed: the same edges removed and added on both sides
        std::mt19937 gen(1000 + seed);
        const size_t n = boost::num_vertices(kept);
        for (int k = 0; k < 40; ++k) {
            const size_t a = gen() % n, b = gen() % n;
            if (gen() % 2) { boost::remove_edge(a, b, kept); boost::remove_edge(a, b, reference); }
            else { boost::add_edge(a, b, 2.5, kept); boost::add_edge(a, b, 2.5, reference); }
        }
        if (boost::num_edges(kept)) {   // by iterator, as from a walk over the edges
            boost::remove_edge(*boost::edges(kept).first, kept);
            boost::remove_edge(*boost::edges(reference).first, reference);
        }
        same(kept, reference);

        Graph taken = cluster->take_graph("a");
        CHECK(!cluster->has_graph("a"));
        same(taken, reference);
        boost::add_edge(0, n - 1, 0.5, taken);
        boost::add_edge(0, n - 1, 0.5, reference);
        same(taken, reference);

        boost::add_edge(boost::add_vertex(g), boost::add_vertex(g), 1.0, g);   // the emptied graph can be used again
        CHECK(boost::num_edges(g) == 1);
        cluster->give_graph("a", std::move(taken));
    }
    CHECK(boost::num_vertices(cluster->take_graph("not there")) == 0);
}

TEST_CASE("graph store: a given graph is moved and not copied")
{
    Points::node_t node;
    auto* cluster = node.value.facade<Facade::Cluster>();
    Graph g(10);
    for (size_t v = 1; v < 10; ++v) boost::add_edge(v - 1, v, 1.0 * v, g);
    const double* weight = &boost::get(boost::edge_weight, g)[*boost::edges(g).first];
    auto& kept = cluster->give_graph("a", std::move(g));
    CHECK(&boost::get(boost::edge_weight, kept)[*boost::edges(kept).first] == weight);
    Graph taken = cluster->take_graph("a");
    CHECK(&boost::get(boost::edge_weight, taken)[*boost::edges(taken).first] == weight);
}
