// pr_ml doc 117: shared by the sources of the external graph builder (EgBuild.h); not installed.
#ifndef WIRECELLCLUS_EGPRIVATE_H
#define WIRECELLCLUS_EGPRIVATE_H

#include "WireCellClus/EgBuild.h"

#include <map>
#include <set>

namespace WireCell::Clus::Eg {

    // the reference's constants (bd_, gk_, fx_ of flat_core.py), mm
    constexpr int NMIN = 5;
    constexpr double R_EXP = 15, R_ATT = 15, L_SEG = 12, TRUNK = 100, GRID = 12, R_OWN = 8, R_CORE = 25, R_2D = 12, R_2DCAP = 40;
    constexpr double R_NODE = 1, R_PASS = 2.5, BS_GUARD = 50, SMOOTH = 25;
    constexpr int BS_MINPTS = 20;

    /// The number of a cell of the grid along one axis; a point on the border belongs to the cell above it
    inline long cell_number(double x, double size) { return std::lround(std::floor((x + tie()) / size)); }

    /// per point: which face, and its place across the wires of each plane
    struct View {
        std::vector<int> af;
        std::array<std::vector<double>, 3> c;
        std::array<std::vector<char>, 3> ok;
    };
    View view_of(const Event& ev);

    /// the edges inside the graph with their cost: length x (1 + distance to the track line / 5 mm)
    struct Cost {
        std::vector<int> a, b;
        std::vector<double> w;
    };
    Cost edge_cost(const Event& ev);

    /// the type of every point's piece
    std::vector<Type> point_types(const Pieces& pc);
    /// connected parts of the points with these types, each inside one piece; rising numbers
    std::vector<std::vector<int>> units(const Event& ev, const Pieces& pc, const std::vector<Type>& tp);

    /// charge-weighted centres of the cells of a 12 mm grid, in the order of the cells
    std::vector<Vec3> clump_centres(const std::vector<Vec3>& X, const std::vector<double>& q);
    /// mean with the weights max(q, 1)
    Vec3 weighted_mean(const std::vector<Vec3>& X, const std::vector<double>& q, const std::vector<char>& use);
    /// centres of 6 mm slabs from `start` towards `target`; max_gap > 0: stops at the first empty stretch longer than that.  Empty = none
    Line slab_path(const std::vector<Vec3>& X, const std::vector<double>& q, const Vec3& start, const Vec3& target, double lmax, double max_gap);
    /// a shower's trunk from the place `pl` through the points near it; empty = none
    Line trunk_path(const std::vector<Vec3>& X, const std::vector<double>& q, const Vec3& pl);
    /// the line made to start exactly at x
    Line with_start(const Line& p, const Vec3& x);
    /// a way over points, smoothed; its ends set to x0, x1 where given
    Line poly(const std::vector<Vec3>& X, const std::vector<int>& nodes, const Vec3* x0, const Vec3* x1);

    template <typename T>
    std::vector<T> take(const std::vector<T>& v, const std::vector<int>& rows)
    {
        std::vector<T> out;
        out.reserve(rows.size());
        for (int r : rows) out.push_back(v[r]);
        return out;
    }
    template <typename T>
    void append(std::vector<T>& v, const std::vector<T>& w)
    {
        v.insert(v.end(), w.begin(), w.end());
    }
    /// first place of the largest value
    template <typename T>
    size_t argmax(const std::vector<T>& v)
    {
        size_t k = 0;
        for (size_t i = 1; i < v.size(); ++i) {
            if (above(v[i], v[k])) k = i;
        }
        return k;
    }

}  // namespace WireCell::Clus::Eg

#endif
