// Finer pieces near the found start of a neutrino; see InterCut.h.  Python: d123_cuts_r2.py (cut, divide), d123_halve_r2.py, d123_variants_r5.py (renew).

#include "WireCellClus/InterCut.h"
#include "WireCellUtil/Exceptions.h"

#include <Eigen/Core>
#include <Eigen/Eigenvalues>

#include <algorithm>
#include <cmath>
#include <map>
#include <utility>

using namespace WireCell;
using namespace WireCell::Clus::InterPieces;

namespace {
    using Rows = std::vector<size_t>;
    constexpr double kTie = 1e-6;    // image points stand on a lattice: one in the very middle goes to the first half, whatever the last digit says

    /// Length along the longest direction; `beyond`: the rows past the middle
    double halve(const std::vector<Point3>& X, const Rows& rows, std::vector<char>& beyond)
    {
        const size_t n = rows.size();
        beyond.assign(n, 0);
        if (n < 2) return 0;
        Eigen::Vector3d mean = Eigen::Vector3d::Zero();
        for (size_t i : rows) mean += Eigen::Vector3d(X[i].data());
        mean /= static_cast<double>(n);
        Eigen::Matrix3d C = Eigen::Matrix3d::Zero();
        for (size_t i : rows) {
            const Eigen::Vector3d y = Eigen::Vector3d(X[i].data()) - mean;
            C += y * y.transpose();
        }
        Eigen::Vector3d u = Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d>(C).eigenvectors().col(2);    // ascending values
        int k = 0;
        for (int j = 1; j < 3; ++j) {
            if (std::fabs(u[j]) > std::fabs(u[k])) k = j;
        }
        if (!(u[k] > 0)) u = -u;
        std::vector<double> s(n);
        for (size_t j = 0; j < n; ++j) s[j] = (Eigen::Vector3d(X[rows[j]].data()) - mean).dot(u);
        const auto [lo, hi] = std::minmax_element(s.begin(), s.end());
        const double length = *hi - *lo, middle = (*lo + *hi) / 2;
        for (size_t j = 0; j < n; ++j) beyond[j] = s[j] > middle + kTie;
        return length;
    }
}

FinerPieces WireCell::Clus::InterPieces::cut_pieces(const Pieces& in, const Image& image, const std::vector<std::optional<Point3>>& start, const CutSizes& sizes)
{
    const size_t n = image.points.size(), np = in.pieces.size();
    if (image.x.size() != n || image.q.size() != n || in.point_piece.size() != n || in.point_unit.size() != n) raise<ValueError>("InterCut: point arrays of different length");
    if (!start.empty() && start.size() != np) raise<ValueError>("InterCut: %d starts for %d pieces", start.size(), np);
    std::vector<Point3> X = image.points;
    for (size_t i = 0; i < n; ++i) X[i][0] = image.x[i];
    std::vector<char> near(n, 0);
    for (size_t i = 0; i < n && !start.empty(); ++i) {
        const auto& s = start[in.point_piece[i]];
        if (!s) continue;
        const double x = X[i][0] - (*s)[0], y = X[i][1] - (*s)[1], z = X[i][2] - (*s)[2];
        near[i] = std::sqrt(x * x + y * y + z * z) <= sizes.near;
    }

    FinerPieces out;
    std::vector<std::pair<size_t, Rows>> lines, clumps;    // the piece it comes from, its points
    std::vector<char> beyond;
    for (size_t c = 0; c < np; ++c) {
        Rows line;
        std::map<size_t, Rows> clump;    // by unit
        for (size_t i : in.pieces[c].points) {
            const size_t u = in.point_unit[i];
            if (in.units[u].kind == kClump) clump[u].push_back(i);
            else line.push_back(i);
        }
        std::vector<Rows> parts;
        for (auto& [u, rows] : clump) {
            std::vector<Rows> todo{std::move(rows)};
            while (!todo.empty()) {
                const Rows r = std::move(todo.back());
                todo.pop_back();
                const bool finer = std::any_of(r.begin(), r.end(), [&](size_t i) { return near[i]; });
                if (!(halve(X, r, beyond) > (finer ? std::min(sizes.length, sizes.length_near) : sizes.length))) {
                    parts.push_back(r);
                    continue;
                }
                Rows a, b;
                for (size_t j = 0; j < r.size(); ++j) (beyond[j] ? b : a).push_back(r[j]);
                todo.push_back(std::move(a));
                todo.push_back(std::move(b));
            }
        }
        std::sort(parts.begin(), parts.end(), [](const Rows& a, const Rows& b) { return a.size() != b.size() ? a.size() > b.size() : a[0] < b[0]; });
        const bool lined = !line.empty();
        const size_t first = clumps.size();
        for (auto& p : parts) {
            if (p.size() >= sizes.least || (!lined && clumps.size() == first)) {
                clumps.push_back({c, std::move(p)});
            }
            else {
                Rows& to = lined ? line : clumps[first].second;
                to.insert(to.end(), p.begin(), p.end());
            }
        }
        if (lined) lines.push_back({c, std::move(line)});
    }

    out.pieces.point_piece.assign(n, -1);
    const size_t nline = lines.size();
    for (auto* group : {&lines, &clumps}) {
        for (auto& [c, rows] : *group) {
            const size_t me = out.pieces.pieces.size();
            const Piece& from = in.pieces[c];
            std::sort(rows.begin(), rows.end());
            Piece p;
            Unit u;
            p.volume = from.volume;
            if (me < nline) {
                u = in.units[from.units.at(0)];
                p.kind = from.kind;
                p.line = from.line;
                p.arc = from.arc;
            }
            for (size_t i : rows) {
                p.q += image.q[i];
                out.pieces.point_piece[i] = static_cast<int>(me);
            }
            u.piece = me;
            u.points = rows;
            p.units = {me};
            p.points = std::move(rows);
            out.pieces.units.push_back(std::move(u));
            out.pieces.pieces.push_back(std::move(p));
            out.old.push_back(static_cast<int>(c));
        }
    }
    out.pieces.point_unit = out.pieces.point_piece;
    return out;
}

FinerPieces WireCell::Clus::InterPieces::cut_again(const FinerPieces& first, const Image& image, const std::vector<std::optional<Point3>>& place, CutSizes sizes)
{
    sizes.length = HUGE_VAL;
    auto out = cut_pieces(first.pieces, image, place, sizes);
    for (int& o : out.old) o = first.old.at(o);
    return out;
}
