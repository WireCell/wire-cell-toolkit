// See ParticleTree.h.  Line by line after d122_decode_r2.py, so that equal scores are settled in the same way.
#include "WireCellClus/ParticleTree.h"

#include "WireCellUtil/Exceptions.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <tuple>

using namespace WireCell;

namespace {

    // Skew heap over the rows, the smallest cost on top; a cost can be added to a whole heap at once.
    // Equal costs: the row with the smaller number.
    class RowHeap {
       public:
        explicit RowHeap(std::vector<double> cost)
          : m_key(std::move(cost))
          , m_lazy(m_key.size(), 0.0)
          , m_left(m_key.size(), -1)
          , m_right(m_key.size(), -1)
        {
        }

        double cost(int top) const { return m_key[top]; }

        void add(int top, double c)
        {
            m_key[top] += c;
            m_lazy[top] += c;
        }

        int merge(int a, int b)
        {
            if (a < 0) return b;
            if (b < 0) return a;
            m_path.clear();
            while (a >= 0 && b >= 0) {
                if (std::tie(m_key[b], b) < std::tie(m_key[a], a)) std::swap(a, b);
                push(a);
                m_path.push_back(a);
                const int next = m_right[a];
                m_right[a] = -1;
                a = next;
            }
            int rest = a >= 0 ? a : b;
            for (auto it = m_path.rbegin(); it != m_path.rend(); ++it) {
                m_right[*it] = m_left[*it];
                m_left[*it] = rest;
                rest = *it;
            }
            return rest;
        }

        int pop(int top)
        {
            push(top);
            return merge(m_left[top], m_right[top]);
        }

       private:
        // hand the added cost on to the two heaps below
        void push(int a)
        {
            const double c = m_lazy[a];
            if (c == 0) return;
            for (int below : {m_left[a], m_right[a]}) {
                if (below >= 0) add(below, c);
            }
            m_lazy[a] = 0;
        }

        std::vector<double> m_key, m_lazy;
        std::vector<int> m_left, m_right, m_path;
    };

    // Which contracted node a node belongs to.
    class Groups {
       public:
        explicit Groups(int n)
          : m_up(n)
        {
            std::iota(m_up.begin(), m_up.end(), 0);
        }
        int find(int x)
        {
            int r = x;
            while (m_up[r] != r) r = m_up[r];
            while (m_up[x] != r) {
                const int next = m_up[x];
                m_up[x] = r;
                x = next;
            }
            return r;
        }
        void put_under(int x, int node) { m_up[x] = node; }

       private:
        std::vector<int> m_up;
    };

    void check_rows(int npieces, const std::vector<int>& child, const std::vector<int>& parent)
    {
        if (child.size() != parent.size()) raise<ValueError>("ParticleTree: %d children, %d parents", child.size(), parent.size());
        std::vector<char> rooted(std::max(npieces, 0), 0);
        for (size_t i = 0; i < child.size(); ++i) {
            const int c = child[i], p = parent[i];
            if (c < 0 || c >= npieces || p >= npieces || p < Clus::ParticleTree::kNone || p == c) {
                raise<ValueError>("ParticleTree: row %d: piece %d, parent %d, of %d pieces", i, c, p, npieces);
            }
            if (p < 0) rooted[c] = 1;
        }
        for (int c = 0; c < npieces; ++c) {
            if (!rooted[c]) raise<ValueError>("ParticleTree: piece %d has neither START nor NONE", c);
        }
    }

}  // namespace

bool Clus::ParticleTree::allowed(int parent, int link)
{
    if (parent == kStart) return link == kPrimary || link == kPrimaryGap || link == kNeutron;
    if (parent == kNone) return link == kFar;
    return (link >= kSame && link <= kGap) || link == kNeutron;
}

std::vector<int> Clus::ParticleTree::best_tree(int npieces, const std::vector<int>& child, const std::vector<int>& parent,
                                               const std::vector<double>& score)
{
    const int nrows = child.size();
    if (score.size() != child.size()) raise<ValueError>("ParticleTree: %d rows, %d scores", nrows, score.size());
    for (double s : score) {
        if (!std::isfinite(s)) raise<ValueError>("ParticleTree: a score that is not finite");
    }
    check_rows(npieces, child, parent);

    // rows in the order (child, parent, row number); from here on a row is its place in this order
    std::vector<int> order(nrows);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int a, int b) { return std::tie(child[a], parent[a], a) < std::tie(child[b], parent[b], b); });
    const int root = npieces;    // START and NONE
    std::vector<int> to(nrows), from(nrows);
    std::vector<double> cost(nrows);
    for (int i = 0; i < nrows; ++i) {
        to[i] = child[order[i]];
        from[i] = parent[order[i]] < 0 ? root : parent[order[i]];
        cost[i] = -score[order[i]];
    }
    RowHeap rows(std::move(cost));

    // nodes: the pieces, the root, then the contracted loops
    const int nnodes = 2 * npieces + 1;
    Groups group(nnodes);
    std::vector<int> heap(nnodes, -1);      // the rows that lead into a node
    std::vector<int> taken(nnodes, -1);     // the row chosen for it
    std::vector<int> holder(nnodes, -1);    // the contracted loop that holds it
    for (int i = 0; i < nrows;) {           // one heap per piece, merged in pairs
        std::vector<int> tops;
        const int c = to[i];
        for (; i < nrows && to[i] == c; ++i) tops.push_back(i);
        while (tops.size() > 1) {
            std::vector<int> half;
            for (size_t k = 0; k < tops.size(); k += 2) half.push_back(k + 1 < tops.size() ? rows.merge(tops[k], tops[k + 1]) : tops[k]);
            tops.swap(half);
        }
        heap[c] = tops[0];
    }

    int next_node = npieces + 1;
    std::vector<char> done(nnodes, 0), on_path(nnodes, 0);
    done[root] = 1;
    for (int piece = 0; piece < npieces; ++piece) {
        const int first = group.find(piece);
        if (done[first]) continue;
        std::vector<int> path{first};
        on_path[first] = 1;
        while (true) {
            const int u = path.back();
            int v = u;
            while (true) {    // the cheapest row that comes from outside the node
                v = group.find(from[heap[u]]);
                if (v != u) break;
                heap[u] = rows.pop(heap[u]);
            }
            taken[u] = heap[u];
            if (done[v]) break;
            if (!on_path[v]) {
                path.push_back(v);
                on_path[v] = 1;
                continue;
            }
            // a loop: one node in its place.  A row into the loop costs what it has more than the row it would replace
            const int node = next_node++;
            std::vector<int> loop;
            do {
                loop.push_back(path.back());
                on_path[path.back()] = 0;
                path.pop_back();
            } while (loop.back() != v);
            int all = -1;
            for (int x : loop) {
                rows.add(heap[x], -rows.cost(taken[x]));
                group.put_under(x, node);
                holder[x] = node;
                all = rows.merge(all, heap[x]);
            }
            heap[node] = all;
            path.push_back(node);
            on_path[node] = 1;
        }
        for (int x : path) done[x] = 1;
    }

    // open the loops from the outside in: the row into a loop settles the piece it enters, and every loop around that piece
    std::vector<char> settled(nnodes, 0);
    for (int node = next_node - 1; node >= 0; --node) {
        if (node == root || settled[node] || taken[node] < 0) continue;
        const int e = taken[node];
        for (int x = to[e]; x != node; x = holder[x]) {
            settled[x] = 1;
            taken[x] = e;
        }
    }
    std::vector<int> out(npieces);
    for (int c = 0; c < npieces; ++c) out[c] = order[taken[c]];
    return out;
}

Clus::ParticleTree::Tree Clus::ParticleTree::decode(int npieces, const std::vector<int>& child, const std::vector<int>& parent,
                                                    const std::vector<float>& parent_score, const std::vector<float>& link_score)
{
    const size_t nrows = child.size();
    if (parent_score.size() != nrows || link_score.size() != nrows * kNumLinks) {
        raise<ValueError>("ParticleTree: %d rows, %d scores of parents, %d of links", nrows, parent_score.size(), link_score.size());
    }
    for (const auto* scores : {&parent_score, &link_score}) {
        for (float s : *scores) {
            if (!std::isfinite(s)) raise<ValueError>("ParticleTree: a score that is not finite");
        }
    }
    check_rows(npieces, child, parent);

    // log of the parent's share among the rows of its piece
    std::vector<double> top(npieces, -std::numeric_limits<double>::infinity()), sum(npieces, 0.0), score(nrows);
    for (size_t i = 0; i < nrows; ++i) top[child[i]] = std::max(top[child[i]], static_cast<double>(parent_score[i]));
    for (size_t i = 0; i < nrows; ++i) {
        score[i] = parent_score[i] - top[child[i]];
        sum[child[i]] += std::exp(score[i]);
    }
    // and of its best allowed link; equal scores: the first
    std::vector<int> link(nrows, -1);
    for (size_t i = 0; i < nrows; ++i) {
        const float* s = link_score.data() + i * kNumLinks;
        for (int k = 0; k < kNumLinks; ++k) {
            if (allowed(parent[i], k) && (link[i] < 0 || s[k] > s[link[i]])) link[i] = k;
        }
        double all = 0;
        for (int k = 0; k < kNumLinks; ++k) {
            if (allowed(parent[i], k)) all += std::exp(static_cast<double>(s[k]) - s[link[i]]);
        }
        score[i] = (score[i] - std::log(sum[child[i]])) - std::log(all);
    }

    Tree t;
    t.row = best_tree(npieces, child, parent, score);
    for (int r : t.row) {
        t.parent.push_back(parent[r]);
        t.link.push_back(link[r]);
    }
    return t;
}
