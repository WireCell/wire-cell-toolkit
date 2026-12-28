// pr_ml doc 92 O851 -- FastIncompleteCholesky gives the factor of Eigen 3.4.0's IncompleteCholesky bit by bit, also where columns lose
// entries and where the factorization starts again with a larger diagonal, and the conjugate gradient with it the same answer.

#include "WireCellClus/FastIncompleteCholesky.h"
#include "WireCellClus/TrackFitting.h"
#include "WireCellUtil/doctest.h"

#include <cstring>
#include <random>

using namespace WireCell::Clus;
using SpMat = Eigen::SparseMatrix<double>;
using EigenIC = Eigen::IncompleteCholesky<double, Eigen::Lower, Eigen::AMDOrdering<int>>;

namespace {
// R^T R + lam^2 F^T F as in the charge fit: points along a few lines that cross, each smeared over cells; F ties neighbours of a line
SpMat system_of_lines(int lines, int points, int cells, double width, double lam, unsigned seed)
{
    std::mt19937 gen(seed);
    std::uniform_real_distribution<double> u(0, 1);
    const int n = lines * points;
    std::vector<Eigen::Triplet<double>> t, f;
    for (int l = 0; l < lines; ++l) {
        const double x0 = u(gen) * cells, y0 = u(gen) * cells, a = 6.283 * u(gen), step = 0.6 + 0.8 * u(gen);
        for (int p = 0; p < points; ++p) {
            const double x = x0 + p * step * std::cos(a), y = y0 + p * step * std::sin(a);
            const int id = l * points + p, r = static_cast<int>(3 * width) + 1;
            for (int cx = static_cast<int>(x) - r; cx <= x + r; ++cx) {
                for (int cy = static_cast<int>(y) - r; cy <= y + r; ++cy) {
                    const int wx = ((cx % cells) + cells) % cells, wy = ((cy % cells) + cells) % cells;
                    t.emplace_back(wx * cells + wy, id, (0.5 + u(gen)) * std::exp(-0.5 * ((cx - x) * (cx - x) + (cy - y) * (cy - y)) / (width * width)));
                }
            }
            if (p) { f.emplace_back(id, id, -lam); f.emplace_back(id, id - 1, lam); }
        }
    }
    SpMat R(cells * cells, n), F(n, n);
    R.setFromTriplets(t.begin(), t.end());
    F.setFromTriplets(f.begin(), f.end());
    SpMat RT = R.transpose(), FT = F.transpose();
    SpMat A = RT * R + FT * F;
    for (int i = 0; i < n; ++i) A.coeffRef(i, i) += 0.0;
    A.makeCompressed();
    return A;
}

bool same_bits(const double* a, const double* b, Eigen::Index n) { return std::memcmp(a, b, n * sizeof(double)) == 0; }
}  // namespace

TEST_CASE("fast incomplete cholesky: the factor of Eigen 3.4.0, bit by bit")
{
#if EIGEN_WORLD_VERSION == 3 && EIGEN_MAJOR_VERSION == 4 && EIGEN_MINOR_VERSION == 0
    int with_shift = 0;
    for (unsigned seed = 1; seed <= 24; ++seed) {
        const SpMat A = system_of_lines(4 + seed % 7, 40 + 5 * (seed % 5), 24 + 4 * (seed % 3), 1.0 + 0.35 * (seed % 4), seed % 2 ? 0.3 : 0.01, seed);
        EigenIC theirs;
        theirs.compute(A);
        FastIncompleteCholesky ours;
        ours.compute(A);
        CAPTURE(seed);
        REQUIRE(theirs.info() == ours.info());
        if (theirs.info() != Eigen::Success) continue;
        const auto &a = theirs.matrixL(), &b = ours.matrixL();
        REQUIRE(a.nonZeros() == b.nonZeros());
        CHECK(std::memcmp(a.outerIndexPtr(), b.outerIndexPtr(), (a.cols() + 1) * sizeof(int)) == 0);
        CHECK(std::memcmp(a.innerIndexPtr(), b.innerIndexPtr(), a.nonZeros() * sizeof(int)) == 0);
        CHECK(same_bits(a.valuePtr(), b.valuePtr(), a.nonZeros()));
        CHECK(same_bits(theirs.scalingS().data(), ours.scalingS().data(), A.rows()));
        // a second try leaves its shift in the first diagonal: (scaled A)_00 + shift = L_00^2
        int first = 0;
        while (theirs.permutationP().indices()(first) != 0) ++first;
        const double s = theirs.scalingS()(0), d = A.coeff(first, first) * (s * s);
        with_shift += a.valuePtr()[0] * a.valuePtr()[0] - d > 5e-4;

        Eigen::VectorXd x = Eigen::VectorXd::LinSpaced(A.rows(), 1, 2), rhs = A * x, x0 = Eigen::VectorXd::Constant(A.rows(), 1.5);
        Eigen::ConjugateGradient<SpMat, Eigen::Lower | Eigen::Upper, EigenIC> cg1;
        Eigen::ConjugateGradient<SpMat, Eigen::Lower | Eigen::Upper, FastIncompleteCholesky> cg2;
        cg1.setTolerance(1e-10);
        cg2.setTolerance(1e-10);
        cg1.compute(A);
        cg2.compute(A);
        const Eigen::VectorXd y1 = cg1.solveWithGuess(rhs, x0), y2 = cg2.solveWithGuess(rhs, x0);
        CHECK(cg1.iterations() == cg2.iterations());
        CHECK(same_bits(y1.data(), y2.data(), y1.size()));
    }
    CHECK(with_shift > 0);   // the case that starts again is among them
    CHECK(with_shift < 24);
    MESSAGE("systems that needed a larger diagonal: " << with_shift << " of 24");
#else
    MESSAGE("another Eigen than 3.4.0: nothing to compare with");
#endif
}

TEST_CASE("fast incomplete cholesky: small and singular systems")
{
    SpMat A(1, 1);
    A.insert(0, 0) = 4.0;
    A.makeCompressed();
    FastIncompleteCholesky one;
    one.compute(A);
    CHECK(one.info() == Eigen::Success);
    CHECK(one.matrixL().coeff(0, 0) == doctest::Approx(1.0));   // scaled to 1

    SpMat Z(3, 3);   // a zero on the diagonal, stored: a shift makes it work, as in Eigen
    Z.insert(0, 0) = 1.0;
    Z.insert(1, 1) = 0.0;
    Z.insert(2, 2) = 2.0;
    Z.makeCompressed();
    EigenIC theirs;
    theirs.compute(Z);
    FastIncompleteCholesky ours;
    ours.compute(Z);
    REQUIRE(theirs.info() == ours.info());
    CHECK(same_bits(theirs.matrixL().valuePtr(), ours.matrixL().valuePtr(), 3));
}

// pr_ml doc 92 O936: spd_cg_ic_solve copies the matrix only if a diagonal entry is missing.  The answer is that of Eigen's factor on a copy
// with every diagonal stored, whether the matrix comes compressed, with spare room, or with places missing.
TEST_CASE("fast incomplete cholesky: the solve without a copy of the matrix")
{
#if EIGEN_WORLD_VERSION == 3 && EIGEN_MAJOR_VERSION == 4 && EIGEN_MINOR_VERSION == 0
    for (unsigned seed = 1; seed <= 8; ++seed) {
        CAPTURE(seed);
        const SpMat A = system_of_lines(4 + seed % 5, 40, 26, 1.2, 0.2, seed);
        const int n = A.rows();
        SpMat loose = A;   // not compressed
        loose.reserve(Eigen::VectorXi::Constant(n, 3));
        REQUIRE(!loose.isCompressed());
        SpMat holes(n + 2, n + 2);   // two unknowns without any entry
        std::vector<Eigen::Triplet<double>> t;
        for (int j = 0; j < n; ++j) for (SpMat::InnerIterator it(A, j); it; ++it) t.emplace_back(it.row() + (it.row() >= n / 2), j + (j >= n / 2), it.value());
        holes.setFromTriplets(t.begin(), t.end());
        for (const SpMat* M : {&A, static_cast<const SpMat*>(&loose), static_cast<const SpMat*>(&holes)}) {
            const int m = M->rows();
            SpMat full = *M;
            for (int i = 0; i < m; ++i) full.coeffRef(i, i) += 0.0;
            full.makeCompressed();
            const Eigen::VectorXd rhs = *M * Eigen::VectorXd::LinSpaced(m, 1, 2), x0 = Eigen::VectorXd::Constant(m, 1.5);
            Eigen::ConjugateGradient<SpMat, Eigen::Lower | Eigen::Upper, EigenIC> cg;
            cg.setTolerance(1e-10);
            cg.compute(full);
            REQUIRE(cg.info() == Eigen::Success);
            const Eigen::VectorXd theirs = cg.solveWithGuess(rhs, x0);
            const SpMat before = *M;
            Eigen::VectorXd ours;
            long iterations = 0;
            double error = 0;
            REQUIRE(TrackFitting::spd_cg_ic_solve(*M, rhs, x0, 1e-10, ours, iterations, error));
            CHECK(iterations == cg.iterations());
            CHECK(same_bits(ours.data(), theirs.data(), m));
            CHECK(before.nonZeros() == M->nonZeros());
        }
    }
#endif
}
