#ifndef WIRECELLCLUS_SHORTLINKS_H
#define WIRECELLCLUS_SHORTLINKS_H

// pr_ml doc 92 O851: the minimum spanning tree over the pieces of a cluster without measuring every pair of pieces.
//
// connect_graph_with_reference and connect_graph_ctpc_with_reference measured the closest points of every pair (and walked along the line
// between them through the charge), to keep the edges of a minimum spanning tree and the pairs closer than 3 cm.  With several hundred
// pieces that is some hundred thousand pairs for some hundred edges.
//
// Here the pairs come in the order of their distance (Kruskal).  A pair is measured only when nothing shorter is left that is not yet
// measured: the distance between the boxes of two pieces is a lower limit of what a measurement can give.  A pair whose two pieces are
// already joined by valid links that are all strictly shorter is in no minimum spanning tree, however ties are broken; it is left out.
// Where links of the same length leave a choice, the tree is not unique: then nothing is decided here (the return value is false), and
// the caller measures all pairs as before.  With one tree only, the order of work cannot matter: it is the tree that Prim's algorithm
// finds on the whole graph.

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <numeric>
#include <queue>
#include <utility>
#include <vector>

namespace WireCell::Clus::Graphs {

    /// Where the points of a piece are: one box around all, and up to 16 small ones that hold all points between them.
    class PieceBox {
        struct Box {
            double lo[3] = {std::numeric_limits<double>::max(), std::numeric_limits<double>::max(), std::numeric_limits<double>::max()};
            double hi[3] = {std::numeric_limits<double>::lowest(), std::numeric_limits<double>::lowest(), std::numeric_limits<double>::lowest()};
            void add(const std::array<double, 3>& p)
            {
                for (int q = 0; q < 3; ++q) {
                    lo[q] = std::min(lo[q], p[q]);
                    hi[q] = std::max(hi[q], p[q]);
                }
            }
            double gap2(const Box& o) const
            {
                double s = 0;
                for (int q = 0; q < 3; ++q) {
                    const double gap = std::max(0.0, std::max(lo[q] - o.hi[q], o.lo[q] - hi[q]));
                    s += gap * gap;
                }
                return s;
            }
        };
        using Points3 = std::vector<std::array<double, 3>>;
        Box m_all;
        std::vector<Box> m_parts;

        // halves the points along the longest side, `depth` times
        void split(Points3::iterator first, Points3::iterator last, int depth)
        {
            Box b;
            for (auto p = first; p != last; ++p) b.add(*p);
            if (depth == 0 || last - first < 2) {
                m_parts.push_back(b);
                return;
            }
            int q = 0;
            for (int r = 1; r < 3; ++r) if (b.hi[r] - b.lo[r] > b.hi[q] - b.lo[q]) q = r;
            const auto middle = first + (last - first) / 2;
            std::nth_element(first, middle, last, [q](const auto& x, const auto& y) { return x[q] < y[q]; });
            split(first, middle, depth - 1);
            split(middle, last, depth - 1);
        }

       public:
        // points: three arrays of coordinates, at least one point
        template <class Points>
        explicit PieceBox(const Points& points)
        {
            Points3 all(points[0].size());
            for (size_t i = 0; i < all.size(); ++i) {
                all[i] = {points[0][i], points[1][i], points[2][i]};
                m_all.add(all[i]);
            }
            split(all.begin(), all.end(), 4);
        }
        /// Not more than the distance of any point of one to any point of the other, as it comes out of a calculation in double.
        /// The small boxes are asked only for pieces nearer than `fine`.
        double least_distance(const PieceBox& o, double fine = 200) const
        {
            double s = m_all.gap2(o.m_all);
            if (s < fine * fine) {
                double best = std::numeric_limits<double>::max();
                for (const auto& a : m_parts) {
                    if (a.gap2(o.m_all) >= best) continue;
                    for (const auto& b : o.m_parts) best = std::min(best, a.gap2(b));
                }
                s = std::max(s, best);
            }
            return std::sqrt(s) * (1 - 1e-12);
        }
    };

    /// measure(j, k), j < k: the distance of the pair.  valid(j, k): may the pair be linked?  Asked at most once per pair, after measure.
    /// true: `edges` (j < k, sorted) are the minimum spanning tree (or trees) of all valid pairs.  false: a tie, nothing decided.
    inline bool short_links(const std::vector<PieceBox>& boxes, const std::function<double(size_t, size_t)>& measure,
                            const std::function<bool(size_t, size_t)>& valid, std::vector<std::pair<size_t, size_t>>& edges)
    {
        edges.clear();
        const size_t n = boxes.size();
        if (n < 2) return true;
        struct Pair {
            double d;
            unsigned j, k;
            bool operator>(const Pair& o) const { return d > o.d; }
        };
        std::vector<Pair> limits;
        limits.reserve(n * (n - 1) / 2);
        for (size_t j = 0; j < n; ++j) {
            for (size_t k = j + 1; k < n; ++k) {
                limits.push_back({boxes[j].least_distance(boxes[k]), static_cast<unsigned>(j), static_cast<unsigned>(k)});
            }
        }
        std::sort(limits.begin(), limits.end(), [](const Pair& a, const Pair& b) {
            if (a.d != b.d) return a.d < b.d;
            return a.j != b.j ? a.j < b.j : a.k < b.k;
        });
        std::priority_queue<Pair, std::vector<Pair>, std::greater<Pair>> measured;

        std::vector<unsigned> parent(n);
        std::iota(parent.begin(), parent.end(), 0u);
        auto root = [&](unsigned x) {
            while (parent[x] != x) x = parent[x] = parent[parent[x]];
            return x;
        };
        size_t left = n;                                                // trees so far
        double longest = -1;                                            // the longest link taken
        size_t next = 0;
        std::vector<Pair> same;
        while (left > 1) {
            // measure whatever could be as short as the shortest measured pair
            while (next < limits.size() && (measured.empty() || limits[next].d <= measured.top().d)) {
                const Pair p = limits[next++];
                if (longest < p.d && root(p.j) == root(p.k)) continue;  // joined by strictly shorter links
                measured.push({measure(p.j, p.k), p.j, p.k});
            }
            if (measured.empty()) break;
            // all pairs of the next length
            same.clear();
            const double d = measured.top().d;
            while (!measured.empty() && measured.top().d == d) {
                if (root(measured.top().j) != root(measured.top().k)) same.push_back(measured.top());
                measured.pop();
            }
            for (const auto& p : same) {
                if (!valid(p.j, p.k)) continue;
                const unsigned a = root(p.j), b = root(p.k);
                if (a == b) return false;                               // joined just now by another one of this length: a choice
                parent[a] = b;
                --left;
                longest = d;
                edges.emplace_back(p.j, p.k);
            }
        }
        std::sort(edges.begin(), edges.end());
        return true;
    }

}  // namespace WireCell::Clus::Graphs

#endif
