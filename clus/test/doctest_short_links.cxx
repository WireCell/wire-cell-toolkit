// pr_ml doc 92 O851 -- short_links finds the minimum spanning tree that process_mst_deterministically finds on all pairs, with fewer
// measurements, also where pairs are refused; where links of equal length leave a choice it says so and decides nothing.

#include "WireCellClus/Facade_Util.h"
#include "WireCellClus/ShortLinks.h"
#include "WireCellUtil/doctest.h"

#include <random>
#include <set>

using namespace WireCell::Clus;
using namespace WireCell::Clus::Graphs;

TEST_CASE("short links: the tree of all pairs")
{
    std::mt19937 gen(11);
    size_t trees = 0, ties = 0, pairs = 0, measured = 0;
    for (int round = 0; round < 60; ++round) {
        const size_t n = 2 + 3 * (round % 20);
        const bool lattice = round % 3 == 2;   // places on a coarse lattice: many equal distances
        const double refuse = 0.15 * (round % 4);
        std::uniform_real_distribution<double> u(0, 1);
        std::vector<std::vector<std::vector<double>>> pieces;
        std::vector<PieceBox> boxes;
        for (size_t i = 0; i < n; ++i) {
            std::vector<std::vector<double>> p(3);
            const double c[3] = {100 * u(gen), 100 * u(gen), 100 * u(gen)};
            const int m = 1 + static_cast<int>(12 * u(gen));
            for (int a = 0; a < m; ++a) for (int q = 0; q < 3; ++q) p[q].push_back(lattice ? 10 * std::round((c[q] + 20 * u(gen)) / 10) : c[q] + 20 * u(gen));
            boxes.emplace_back(p);
            pieces.push_back(p);
        }
        std::vector<std::vector<std::tuple<int, int, double>>> all(n, std::vector<std::tuple<int, int, double>>(n, {-1, -1, 1e9})), mst = all;
        std::vector<std::vector<double>> dis(n, std::vector<double>(n, 0));
        std::vector<std::vector<char>> good(n, std::vector<char>(n, 1));
        Weighted::Graph graph(n);
        for (size_t j = 0; j < n; ++j) {
            for (size_t k = j + 1; k < n; ++k) {
                double best = 1e9;
                for (size_t a = 0; a < pieces[j][0].size(); ++a) {
                    for (size_t b = 0; b < pieces[k][0].size(); ++b) {
                        double s = 0;
                        for (int q = 0; q < 3; ++q) s += std::pow(pieces[j][q][a] - pieces[k][q][b], 2);
                        best = std::min(best, std::sqrt(s));
                    }
                }
                CHECK(boxes[j].least_distance(boxes[k]) <= best);
                dis[j][k] = best;
                good[j][k] = u(gen) >= refuse;
                if (!good[j][k]) continue;
                all[j][k] = {1, 1, best};
                add_edge(j, k, best, graph);
            }
        }
        Facade::process_mst_deterministically(graph, all, mst);
        std::set<std::pair<size_t, size_t>> expected, asked;
        for (size_t j = 0; j < n; ++j) for (size_t k = j + 1; k < n; ++k) if (std::get<0>(mst[j][k]) >= 0) expected.insert({j, k});

        std::vector<std::pair<size_t, size_t>> got;
        const bool one = short_links(boxes, [&](size_t j, size_t k) { CHECK(asked.insert({j, k}).second); return dis[j][k]; },
                                     [&](size_t j, size_t k) { return good[j][k] != 0; }, got);
        pairs += n * (n - 1) / 2;
        measured += asked.size();
        if (!one) { ++ties; CHECK(lattice); continue; }
        ++trees;
        CHECK(std::set<std::pair<size_t, size_t>>(got.begin(), got.end()) == expected);
        CHECK(std::is_sorted(got.begin(), got.end()));
    }
    CHECK(trees >= 40);
    CHECK(ties > 0);
    CHECK(measured < pairs);
    MESSAGE("one tree " << trees << ", ties " << ties << ", pairs " << pairs << ", measured " << measured);
}
