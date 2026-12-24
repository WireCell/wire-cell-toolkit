// pr_ml doc 110: see WireCellClus/TrajectoryTie.h.  New file; used by TrackFitting::multi_trajectory_fit only when traj_tie_len_2nd > 0.
#include "WireCellClus/TrajectoryTie.h"

#include <Eigen/Sparse>
#include <Eigen/SparseCholesky>

#include <algorithm>
#include <cmath>
#include <limits>
#include <set>

using namespace WireCell;
using namespace WireCell::Clus;

namespace {
    /// The direction of the straight line through path[lo..hi], pointing along the path.
    Eigen::Vector3d line_direction(const std::vector<Point>& path, size_t lo, size_t hi)
    {
        Eigen::Vector3d mean = Eigen::Vector3d::Zero();
        for (size_t i = lo; i <= hi; ++i) mean += Eigen::Vector3d(path[i].x(), path[i].y(), path[i].z());
        mean /= static_cast<double>(hi - lo + 1);
        Eigen::Matrix3d C = Eigen::Matrix3d::Zero();
        for (size_t i = lo; i <= hi; ++i) {
            const Eigen::Vector3d d = Eigen::Vector3d(path[i].x(), path[i].y(), path[i].z()) - mean;
            C += d * d.transpose();
        }
        const Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> es(C);
        Eigen::Vector3d dir = es.eigenvectors().col(2);   // eigenvalues ascend
        const Point along = path[hi] - path[lo];
        if (dir.dot(Eigen::Vector3d(along.x(), along.y(), along.z())) < 0) dir = -dir;
        return dir;
    }

    /// The chain points[lo..hi] solved together; false if the system has no finite solution (nothing is written then).
    bool solve_chain(const std::vector<PR::TiePoint>& points, const std::vector<double>& spacing, const std::vector<double>& weight,
                     const PR::TieOptions& opt, size_t lo, size_t hi, PR::TieResult& out)
    {
        const size_t n = hi - lo + 1;
        std::vector<int> unknown(n, -1);
        std::vector<double> sizes;
        int nfree = 0;
        for (size_t i = 0; i < n; ++i) {
            const auto& p = points[lo + i];
            if (p.kind != PR::TiePoint::kFree) continue;
            unknown[i] = nfree++;
            const double t = p.A.trace();
            if (t > 0) sizes.push_back(t);
        }
        if (sizes.empty()) return false;

        // S = the mean SHAPE of the points' data matrices (trace 1); everything is divided by their median size
        std::nth_element(sizes.begin(), sizes.begin() + sizes.size() / 2, sizes.end());
        const double size = sizes[sizes.size() / 2];
        Eigen::Matrix3d S = Eigen::Matrix3d::Zero();
        for (size_t i = 0; i < n; ++i) {
            const auto& p = points[lo + i];
            if (p.kind == PR::TiePoint::kFree && p.A.trace() > 0) S += p.A / p.A.trace();
        }
        S /= static_cast<double>(sizes.size());

        std::vector<Eigen::Triplet<double>> triplets;
        triplets.reserve(static_cast<size_t>(nfree) * 45);
        Eigen::VectorXd rhs = Eigen::VectorXd::Zero(3 * nfree);
        auto add = [&](int row, int col, const Eigen::Matrix3d& m) {
            for (int a = 0; a < 3; ++a)
                for (int c = 0; c < 3; ++c) triplets.emplace_back(3 * row + a, 3 * col + c, m(a, c));
        };
        // the last term only keeps the system regular in a direction that no point of the chain measures
        const Eigen::Matrix3d keep = opt.memory * S + 1e-9 * Eigen::Matrix3d::Identity();
        for (size_t i = 0; i < n; ++i) {
            if (unknown[i] < 0) continue;
            const auto& p = points[lo + i];
            add(unknown[i], unknown[i], p.A / size + keep);
            rhs.segment<3>(3 * unknown[i]) += p.b / size;
        }

        const double L4 = std::pow(opt.length, 4);
        for (size_t c = 1; c + 1 < n; ++c) {
            const double g = L4 * weight[lo + c];
            if (!(g > 0)) continue;
            // two points closer than 1 mm count as 1 mm apart, or their bend would outweigh everything else
            const double h0 = std::max(spacing[lo + c - 1], 1.0), h1 = std::max(spacing[lo + c], 1.0);
            const double k[3] = {2 / (h0 + h1) / h0, -2 / (h0 * h1), 2 / (h0 + h1) / h1};
            // the bend of the starting path, from differences: raw coordinates are metres
            const Eigen::Vector3d bend = k[0] * (points[lo + c - 1].start - points[lo + c].start) +
                                         k[2] * (points[lo + c + 1].start - points[lo + c].start);
            for (int x = 0; x < 3; ++x) {
                const int ux = unknown[c - 1 + x];
                if (ux < 0) continue;
                rhs.segment<3>(3 * ux) -= g * k[x] * (S * bend);
                for (int y = 0; y < 3; ++y) {
                    const int uy = unknown[c - 1 + y];
                    if (uy >= 0) add(ux, uy, g * k[x] * k[y] * S);
                }
            }
        }

        Eigen::SparseMatrix<double> N(3 * nfree, 3 * nfree);
        N.setFromTriplets(triplets.begin(), triplets.end());
        Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>, Eigen::Lower, Eigen::NaturalOrdering<int>> solver(N);   // N is banded
        if (solver.info() != Eigen::Success) return false;
        const Eigen::VectorXd u = solver.solve(rhs);
        if (solver.info() != Eigen::Success || !u.allFinite()) return false;
        for (size_t i = 0; i < n; ++i) {
            if (unknown[i] < 0) continue;
            out.solved[lo + i] = 1;
            out.shift[lo + i] = u.segment<3>(3 * unknown[i]);
        }
        return true;
    }
}

PR::TieResult PR::tie_path(const std::vector<TiePoint>& points, const std::vector<double>& spacing, const std::vector<double>& weight,
                           const TieOptions& opt)
{
    TieResult out;
    out.solved.assign(points.size(), 0);
    out.shift.assign(points.size(), Eigen::Vector3d::Zero());
    if (!(opt.length > 0) || points.empty() || spacing.size() + 1 != points.size() || weight.size() != points.size()) return out;

    size_t lo = 0;
    while (lo < points.size()) {
        if (points[lo].kind == TiePoint::kOut) { ++lo; continue; }
        size_t hi = lo;
        while (hi + 1 < points.size() && points[hi + 1].kind != TiePoint::kOut && points[hi + 1].face == points[lo].face &&
               spacing[hi] <= opt.max_gap) ++hi;
        size_t nfree = 0;
        for (size_t i = lo; i <= hi; ++i) nfree += points[i].kind == TiePoint::kFree;
        if (nfree >= std::max<size_t>(opt.min_free, 1)) {
            if (solve_chain(points, spacing, weight, opt, lo, hi, out)) ++out.chains;
            else ++out.failed;
        }
        else if (nfree > 0) ++out.short_chains;
        lo = hi + 1;
    }
    return out;
}

std::vector<double> PR::bend_angles(const std::vector<Point>& path, double arm)
{
    const size_t n = path.size();
    std::vector<double> angle(n, std::numeric_limits<double>::quiet_NaN());
    std::vector<double> s(n, 0);
    for (size_t i = 1; i < n; ++i) s[i] = s[i - 1] + (path[i] - path[i - 1]).magnitude();
    size_t lo = 0, hi = 0;   // the window of point i; both only move forward
    for (size_t i = 0; i < n; ++i) {
        while (s[lo] < s[i] - arm) ++lo;
        hi = std::max(hi, i);
        while (hi + 1 < n && s[hi + 1] <= s[i] + arm) ++hi;
        if (i - lo < 2 || hi - i < 2) continue;
        const double c = line_direction(path, lo, i).dot(line_direction(path, i, hi));
        angle[i] = std::acos(std::max(-1.0, std::min(1.0, c))) * 180.0 / M_PI;
    }
    return angle;
}

double PR::bend_weight(double angle, double limit)
{
    if (std::isnan(angle)) return 1;
    if (!(limit > 0)) return 0;
    return std::max(0.0, std::min(1.0, (2 * limit - angle) / limit));
}

size_t PR::tie_normal_rows(const std::vector<TieCell>& cells, const std::map<std::pair<int, int>, TieGeom>& geoms,
                           const std::pair<int, int>& solve_face, const Eigen::Vector3d& start, Eigen::Matrix3d& A, Eigen::Vector3d& b,
                           size_t* faces_used)
{
    A.setZero();
    b.setZero();
    std::set<std::pair<int, int>> used_faces;
    size_t used = 0;
    const auto sit = geoms.find(solve_face);
    if (sit != geoms.end()) {
        const TieGeom& own = sit->second;
        for (const auto& c : cells) {
            if (c.scaling == 0 || c.plane < 0 || c.plane > 2) continue;
            const auto git = geoms.find(c.face);
            if (git == geoms.end()) continue;
            const TieGeom& g = git->second;
            if (g.slope_x != own.slope_x || g.offset_t != own.offset_t) continue;   // another drift volume: not this frame
            const Eigen::Vector3d wire_row(0, c.scaling * g.slope_y[c.plane], c.scaling * g.slope_z[c.plane]);
            const Eigen::Vector3d time_row(c.scaling * g.slope_x, 0, 0);
            A += wire_row * wire_row.transpose() + time_row * time_row.transpose();
            b += wire_row * (c.scaling * (c.wire - g.offset[c.plane]) - wire_row.dot(start));
            b += time_row * (c.scaling * (c.time - g.offset_t) - time_row.dot(start));
            used_faces.insert(c.face);
            ++used;
        }
    }
    if (faces_used) *faces_used = used_faces.size();
    return used;
}
