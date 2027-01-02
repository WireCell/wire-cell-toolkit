// See FurtherMarks.h.
#include "WireCellClus/FurtherMarks.h"
#include "WireCellClus/MlprInput.h"
#include "WireCellUtil/Exceptions.h"

#include <Eigen/Core>
#include <Eigen/Eigenvalues>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <set>

using namespace WireCell;
using namespace WireCell::Clus;
using InterPieces::Point3;

namespace {
    constexpr double kCell = 10;    // mm
}

std::map<int, std::vector<Point3>> FurtherMarks::cells(const std::vector<Point3>& points, const std::vector<int>& piece, const std::vector<int>& group)
{
    if (piece.size() != points.size() || group.size() != points.size()) raise<ValueError>("FurtherMarks: point arrays of different length");
    std::set<std::array<int64_t, 4>> seen;
    std::map<std::pair<int, int>, std::vector<Point3>> by_piece;
    for (size_t i = 0; i < points.size(); ++i) {
        if (piece[i] < 0 || group[i] < 0) continue;
        const auto& x = points[i];
        if (!seen.insert({piece[i], static_cast<int64_t>(std::floor(x[0] / kCell)), static_cast<int64_t>(std::floor(x[1] / kCell)), static_cast<int64_t>(std::floor(x[2] / kCell))}).second) continue;
        by_piece[{group[i], piece[i]}].push_back({Mlpr::through_float(x[0]), Mlpr::through_float(x[1]), Mlpr::through_float(x[2])});
    }
    std::map<int, std::vector<Point3>> out;
    for (const auto& [key, own] : by_piece) out[key.first].insert(out[key.first].end(), own.begin(), own.end());
    return out;
}

double FurtherMarks::gap(const std::vector<Point3>& first, const std::vector<Point3>& further)
{
    if (first.empty() || further.empty()) raise<ValueError>("FurtherMarks: an interaction without cells");
    // along z in order, so that far cells need not be looked at
    std::vector<Point3> a = first;
    std::sort(a.begin(), a.end(), [](const Point3& p, const Point3& q) { return p[2] < q[2]; });
    double best = HUGE_VAL;    // squared
    for (const auto& p : further) {
        const auto from = std::lower_bound(a.begin(), a.end(), p[2], [](const Point3& q, double z) { return q[2] < z; });
        const auto look = [&](const Point3& q) {
            const double dz = q[2] - p[2];
            if (dz * dz >= best) return false;
            best = std::min(best, (q[0] - p[0]) * (q[0] - p[0]) + (q[1] - p[1]) * (q[1] - p[1]) + dz * dz);
            return true;
        };
        for (auto it = from; it != a.end() && look(*it); ++it) {}
        for (auto it = from; it != a.begin() && look(*std::prev(it)); --it) {}
    }
    return std::sqrt(best);
}

double FurtherMarks::miss(const std::vector<Point3>& further, const Point3& start)
{
    if (further.empty()) raise<ValueError>("FurtherMarks: an interaction without cells");
    Eigen::Vector3d mean = Eigen::Vector3d::Zero();
    for (const auto& p : further) mean += Eigen::Vector3d(p.data());
    mean /= static_cast<double>(further.size());
    const Eigen::Vector3d d = Eigen::Vector3d(start.data()) - mean;
    if (further.size() < 2) return d.norm();
    Eigen::Matrix3d C = Eigen::Matrix3d::Zero();
    for (const auto& p : further) {
        const Eigen::Vector3d y = Eigen::Vector3d(p.data()) - mean;
        C += y * y.transpose();
    }
    const Eigen::Vector3d u = Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d>(C).eigenvectors().col(2);    // ascending values
    return (d - d.dot(u) * u).norm();
}
