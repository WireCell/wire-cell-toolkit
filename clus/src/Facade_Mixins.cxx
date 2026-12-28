#include "WireCellClus/Facade_Mixins.h"

#include <type_traits>

using namespace WireCell::Clus::Facade;

bool Mixins::Graphs::has_graph(const std::string& name) const
{
    return m_graph_store.find(name) != m_graph_store.end();
}

Mixins::Graphs::graph_type& Mixins::Graphs::make_graph(const std::string& name, size_t nvertices)
{
    m_graph_store[name] = graph_type(nvertices);
    return m_graph_store[name];
}

// pr_ml doc 92 O936.  boost::adjacency_list has a copy constructor and no move (looked at in 1.85): std::move of a graph COPIES it, and the
// graphs of a large far-detector cluster are gigabytes.  Its swap() is a copy as well.  The two members that hold the graph, the list of
// edges and the vector of vertices, can be swapped: both containers hand over their nodes, so the edge iterators kept with the vertices
// stay valid and every order stays the same.  m_edges and m_vertices are public in boost but not a documented interface; after a change
// of the boost version see doctest_graph_store_move.cxx, which compares the orders with a plain copy.
// adjacency_list holds a third member, the property of the graph as a whole.  Ours has none:
static_assert(std::is_same_v<boost::graph_property_type<Mixins::Graphs::graph_type>::type, boost::no_property>,
              "swap_graphs does not carry a property of the graph as a whole");
static void swap_graphs(Mixins::Graphs::graph_type& a, Mixins::Graphs::graph_type& b)
{
    a.m_edges.swap(b.m_edges);
    a.m_vertices.swap(b.m_vertices);
}

Mixins::Graphs::graph_type& Mixins::Graphs::give_graph(const std::string& name, Mixins::Graphs::graph_type&& gr)
{
    auto it = m_graph_store.find(name);
    if (it != m_graph_store.end()) {
        m_graph_store.erase(it);
    }
    auto& kept = m_graph_store[name];
    swap_graphs(kept, gr);   // gr is empty now
    return kept;
}

Mixins::Graphs::graph_type& Mixins::Graphs::get_graph(const std::string& name)
{
    auto it = m_graph_store.find(name);
    if (it == m_graph_store.end()) {
        return make_graph(name);
    }
    return it->second;
}

const Mixins::Graphs::graph_type& Mixins::Graphs::get_graph(const std::string& name) const
{
    auto it = m_graph_store.find(name);
    if (it == m_graph_store.end()) {
        raise<ValueError>("no graph with name " + name);
    }
    return it->second;
}

Mixins::Graphs::graph_type Mixins::Graphs::take_graph(const std::string& name)
{
    // not actually in C++17 for GCC at least?
    // auto entry = m_graph_store.extract(name);
    // if (entry) {
    //     return std::move(entry.value());
    // }
    graph_type g;            // the one thing returned on every path: with a second return statement the compiler would copy it
    auto it = m_graph_store.find(name);
    if (it != m_graph_store.end()) {
        swap_graphs(g, it->second);
        m_graph_store.erase(it);
    }
    return g;
}


