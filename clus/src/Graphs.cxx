#include "WireCellUtil/GraphTools.h"
#include "WireCellClus/Graphs.h"
#include "PAAL.h"
#include <queue>


using namespace WireCell;
using namespace WireCell::Clus;
using namespace WireCell::Clus::Graphs;
using WireCell::GraphTools::edge_range;

Weighted::ShortestPaths::ShortestPaths(size_t source, const std::vector<size_t> predecessors)
    : m_source(source)
    , m_predecessors(predecessors)
{
}

const std::vector<size_t>&
Weighted::ShortestPaths::path(size_t destination) const
{
    auto& path = m_paths[destination]; // construct and hold
    if (path.size()) {
        return path;
    }    

    path.push_back(destination);
    size_t prev = destination;
    for (size_t vertex = m_predecessors[destination]; vertex != m_source; vertex = m_predecessors[vertex]) 
    {
        path.push_back(vertex);
        if (vertex == prev) {
            break;
        }
        prev = vertex;
    }
    path.push_back(m_source);
    std::reverse(path.begin(), path.end());

    return path;
}

std::vector<Weighted::vertex_type> Weighted::terminal_path(
    const Weighted::graph_type& graph,
    const Weighted::Voronoi& vor,
    Weighted::vertex_type vtx)
{
    std::vector<Weighted::vertex_type> ret;
    const vertex_type myterm = vor.terminal[vtx];
    while (true) {
        ret.push_back(vtx);
        if (myterm == vtx) {
            break;
        }
        vtx = boost::source(vor.last_edge[vtx], graph);
    }
    return ret;
}

Weighted::vertex_pair Weighted::make_vertex_pair(Weighted::vertex_type a, Weighted::vertex_type b)
{
    if (a<b) {
        return std::make_pair(a,b);
    }
    return std::make_pair(b,a);
}


Weighted::graph_type Weighted::steiner_graph(const graph_type& graph, const Voronoi& vor)
{
    struct TerminalPath {
        double path_distance;
        vertex_pair seed_vp;
    };
    auto edge_weight = get(boost::edge_weight, graph);
    std::map<vertex_pair, double> fine_distances;

    // Find the shortest path between terminals along graph paths.
    std::map<vertex_pair, TerminalPath> shortest_paths;
    for (auto fine_edge : edge_range(graph)) {
        const vertex_type fine_tail = boost::source(fine_edge, graph);
        const vertex_type fine_head = boost::target(fine_edge, graph);

        const vertex_pair fine_vp = make_vertex_pair(fine_tail, fine_head);

        const double fine_distance = edge_weight[fine_edge];
        fine_distances[fine_vp] = fine_distance; // for later by vertex pair

        const vertex_type term_tail = vor.terminal[fine_tail];
        const vertex_type term_head = vor.terminal[fine_head];
        if (term_tail == term_head) {
            continue;
        }

        const vertex_pair term_vp = make_vertex_pair(term_tail, term_head);
        const double term_distance = vor.distance[fine_tail] + fine_distance + vor.distance[fine_head];

        auto it = shortest_paths.find(term_vp);
        if (it == shortest_paths.end()) {
            shortest_paths.emplace(term_vp, TerminalPath{term_distance, fine_vp});
            continue;
        }
        if (it->second.path_distance <= term_distance) {
            continue;
        }
        it->second.seed_vp = fine_vp;
        it->second.path_distance = term_distance;
    }

    // Find unique edges on all voronoi paths from the vertices of the seed edge
    // to each of their nearest terminals.
    std::set<vertex_pair> fine_edges;
    for (const auto& [term_vp, term_path] : shortest_paths) {
        const auto& vp = term_path.seed_vp;
        fine_edges.insert(vp);
        auto [tail, head] = vp;
        for (auto vtx : {tail, head}) {
            auto p = terminal_path(graph, vor, vtx);
            for (size_t step = 1; step<p.size(); ++step) {
                fine_edges.insert(make_vertex_pair(vtx, p[step]));
                vtx = p[step];
            }
        }
    }

    // Bundle results in graph and return
    graph_type sg(boost::num_vertices(graph));
    for (const auto& vp : fine_edges) {
        double distance = fine_distances[vp];
        auto [tail, head] = vp;
        boost::add_edge(tail, head, distance, sg);
    }
    return sg;
}








Weighted::Voronoi Weighted::voronoi(const Weighted::graph_type& graph,
                                    const std::vector<Weighted::vertex_type>& terminals)
{
    Voronoi result;
    const size_t npoints = boost::num_vertices(graph);
    auto index = get(boost::vertex_index, graph);

    result.terminal.resize(npoints); // nearest_terminal
    auto nearest_terminal_map = boost::make_iterator_property_map(result.terminal.begin(), index);
    for (auto terminal : terminals) {
        nearest_terminal_map[terminal] = terminal;
    }

    auto edge_weight = get(boost::edge_weight, graph);

    result.distance.resize(npoints);
    auto distance_map = boost::make_iterator_property_map(result.distance.begin(), index);

    result.last_edge.resize(npoints);
    auto last_edge = boost::make_iterator_property_map(result.last_edge.begin(), index);

    boost::dijkstra_shortest_paths(
        graph, terminals.begin(), terminals.end(),
        boost::dummy_property_map(),
        distance_map,
        edge_weight,
        index,
        PAAL::less(),
        boost::closed_plus<edge_weight_type>(),
        std::numeric_limits<edge_weight_type>::max(), 0,
        boost::make_dijkstra_visitor(
            PAAL::make_nearest_recorder(
                nearest_terminal_map, last_edge, boost::on_edge_relaxed{})));
    return result;
}

Weighted::GraphAlgorithms::GraphAlgorithms(const Graph& graph, size_t max_cache_size) 
    : m_graph(graph), m_max_cache_size(max_cache_size) 
{
    if (m_max_cache_size == 0) {
        m_max_cache_size = 1; // Ensure at least 1 entry can be cached
    }
}

void Weighted::GraphAlgorithms::update_cache_access(size_t source) const
{
    auto it = m_sps.find(source);
    if (it != m_sps.end()) {
        // Move to front of access order list (most recently used)
        m_access_order.erase(it->second.first);
        m_access_order.push_front(source);
        it->second.first = m_access_order.begin();
    }
}

void Weighted::GraphAlgorithms::evict_oldest_if_needed() const
{
    while (m_sps.size() >= m_max_cache_size) {
        // Remove least recently used (back of list)
        size_t oldest = m_access_order.back();
        m_access_order.pop_back();
        m_sps.erase(oldest);
    }
}

namespace {
    // pr_ml doc 92 O851: ends a Dijkstra search when the vertex `until` leaves the queue: its predecessor, and those of all vertices
    // on the way to it, do not change any more (no weight is negative; a tie does not replace a predecessor).
    struct Reached {};
    struct StopAt {
        typedef boost::on_examine_vertex event_filter;
        size_t until;
        std::vector<char>* finished;
        template <class Vertex, class Graph>
        void operator()(Vertex v, const Graph&) const
        {
            (*finished)[v] = 1;
            if (v == until) throw Reached{};
        }
    };
}

void Weighted::GraphAlgorithms::search(size_t source, std::vector<size_t>& predecessors, std::vector<char>& finished, const size_t* until) const
{
    const size_t nvtx = boost::num_vertices(m_graph);
    predecessors.assign(nvtx, 0);
    finished.clear();
    std::vector<Weighted::dijkstra_distance_type> distances(nvtx);

    const auto& param = weight_map(get(boost::edge_weight, m_graph))
                       .predecessor_map(&predecessors[0])
                       .distance_map(&distances[0]);
    if (!until || *until >= nvtx) {
        boost::dijkstra_shortest_paths(m_graph, source, param);
        return;
    }
    finished.assign(nvtx, 0);
    try {
        boost::dijkstra_shortest_paths(m_graph, source, param.visitor(boost::make_dijkstra_visitor(StopAt{*until, &finished})));
        finished.clear();   // never met: the whole search was done
    }
    catch (const Reached&) {
    }
}

const Weighted::ShortestPaths&
Weighted::GraphAlgorithms::shortest_paths(size_t source) const
{
    auto it = m_sps.find(source);
    if (it != m_sps.end()) {
        // Cache hit - update access order
        update_cache_access(source);
        auto& known = it->second.second;
        if (!known.m_finished.empty()) search(source, known.m_predecessors, known.m_finished, nullptr);   // paths given out stay in place
        return known;
    }

    // Cache miss - need to evict if cache is full
    evict_oldest_if_needed();

    // Calculate shortest paths using Dijkstra
    std::vector<size_t> predecessors;
    std::vector<char> finished;
    search(source, predecessors, finished, nullptr);

    // Add to front of access order list
    m_access_order.push_front(source);
    
    // Insert into cache with iterator to list position
    auto result = m_sps.emplace(source, 
        std::make_pair(m_access_order.begin(), 
                      Weighted::ShortestPaths(source, predecessors)));

    return result.first->second.second;
}

const std::vector<size_t>&
Weighted::GraphAlgorithms::shortest_path(size_t source, size_t destination) const
{
    auto it = m_sps.find(source);
    if (it == m_sps.end()) {
        // the first question for this source: the search may stop at the destination
        evict_oldest_if_needed();
        std::vector<size_t> predecessors;
        std::vector<char> finished;
        search(source, predecessors, finished, &destination);
        m_access_order.push_front(source);
        it = m_sps.emplace(source, std::make_pair(m_access_order.begin(), Weighted::ShortestPaths(source, predecessors))).first;
        it->second.second.m_finished = std::move(finished);
        return it->second.second.path(destination);
    }
    const auto& finished = it->second.second.m_finished;
    if (!finished.empty() && destination < finished.size() && finished[destination]) {
        update_cache_access(source);
        return it->second.second.path(destination);
    }
    return shortest_paths(source).path(destination);
}

const std::vector<size_t>&
Weighted::GraphAlgorithms::connected_components() const
{
    if (m_cc.empty()) {
        m_cc.resize(boost::num_vertices(m_graph));
        boost::connected_components(m_graph, &m_cc[0]);
    }
    return m_cc;
}


void Weighted::GraphAlgorithms::clear_cache() const
{
    m_sps.clear();
    m_access_order.clear();
}


Weighted::filtered_graph_type Weighted::GraphAlgorithms::reduce(const vertex_set& vertices, bool accept) const
{
    auto filter = [&](vertex_type vtx) {
        return accept == (vertices.find(vtx) != vertices.end());
    };
    return Weighted::filtered_graph_type(m_graph, boost::keep_all(), filter);
}

Weighted::filtered_graph_type Weighted::GraphAlgorithms::reduce(const edge_set& edges, bool accept) const
{
    auto filter = [&](edge_type edge) {
        return accept == (edges.find(edge) != edges.end());
    };
    return Weighted::filtered_graph_type(m_graph, filter, boost::keep_all());
}
Weighted::filtered_graph_type Weighted::GraphAlgorithms::weight_threshold(double threshold, bool accept) const
{
    auto weight_map = get(boost::edge_weight, m_graph);
    auto filter = [&](edge_type edge) {
        return accept == (get(weight_map, edge) >= threshold);
    };
    return Weighted::filtered_graph_type(m_graph, filter, boost::keep_all());
}

// doc sbnd_xin/119 round 3: returns an ASCENDING, unique vector where this returned a std::set.
// Every `result.insert(...)` below is now a push_back into a container the BFS already knows is
// duplicate-free (the `visited` array), and the single std::sort at the end restores exactly the
// order std::set was providing.  See the declaration in Graphs.h for why order is load-bearing.
std::vector<Weighted::vertex_type>
Weighted::GraphAlgorithms::find_neighbors_nlevel(size_t index, int nlevel, bool include_self) const
{
    std::vector<vertex_type> result;

    // Input validation
    if (nlevel < 0) {
        return result; // Return empty set for invalid nlevel
    }
    
    // Check if the vertex index is valid
    if (index >= boost::num_vertices(m_graph)) {
        return result; // Return empty set for invalid vertex index
    }
    
    // Convert size_t to vertex_type
    vertex_type start_vertex = boost::vertex(index, m_graph);
    
    // Special case: if nlevel is 0, only return the original vertex if include_self is true
    if (nlevel == 0) {
        if (include_self) {
            result.push_back(start_vertex);
        }
        return result;
    }
    
    // std::cout << "Level " << 0 << " " << start_vertex << std::endl;

    // Use BFS to find neighbors level by level.  Visited marks are a flat
    // flag array (vertex descriptors are vecS indices) — result content is
    // unchanged, only the bookkeeping is O(1) per neighbor probe.
    std::queue<vertex_type> current_level;
    std::queue<vertex_type> next_level;
    std::vector<char> visited(boost::num_vertices(m_graph), 0);

    // Initialize with the starting vertex
    current_level.push(start_vertex);
    if (include_self) {
        result.push_back(start_vertex);
    }
    visited[start_vertex] = 1;
    
    // Process each level
    for (int level = 1; level <= nlevel; ++level) {
        // Process all vertices at the current level
        while (!current_level.empty()) {
            vertex_type current_vertex = current_level.front();
            current_level.pop();

            // std::cout << "Level " << level-1 << " " << current_vertex << std::endl;

            // Examine all adjacent vertices
            auto adjacent_vertices = boost::adjacent_vertices(current_vertex, m_graph);
            for (auto vi = adjacent_vertices.first; vi != adjacent_vertices.second; ++vi) {
                vertex_type neighbor = *vi;
                
                // If we haven't visited this neighbor yet
                if (!visited[neighbor]) {
                    visited[neighbor] = 1;
                    result.push_back(neighbor);
                    next_level.push(neighbor);
                }
            }
        }
        
        // Move to the next level
        current_level = std::move(next_level);
        next_level = std::queue<vertex_type>(); // Clear next_level
    }
    
    // doc sbnd_xin/119 round 3: restore the std::set's ascending order.  `visited` already
    // guarantees uniqueness, so no std::unique is needed.
    std::sort(result.begin(), result.end());
    return result;
}