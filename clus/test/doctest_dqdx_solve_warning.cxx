// pr_ml doc 110 -- DqdxSolveWarning.h: the rule by which the two charge fits warn that their solver stopped before it
// had converged.  The rule must say what Eigen's own info() says, for the solvers as TrackFitting calls them.
// The log line itself is written inside the fits; it is tested on real events (clus/docs/track_fitting_spd_solver.md).

#include "WireCellUtil/doctest.h"
#include "WireCellClus/DqdxSolveWarning.h"
#include "WireCellClus/TrackFitting.h"

#include <Eigen/Sparse>
#include <Eigen/IterativeLinearSolvers>
#include <cmath>
#include <limits>
#include <vector>

using namespace WireCell::Clus;
using SpMat = Eigen::SparseMatrix<double>;

namespace {
// The ill-conditioned system of doctest_trackfitting_spd_solver.cxx: a Gaussian smear over an m x m grid (radius 3,
// width 1.5) and a weak first-difference regulariser.  BiCGSTAB runs to its cap on it.
void smear_system(int m, SpMat& A, Eigen::VectorXd& b)
{
    const int n = m * m, rad = 3;
    const double sig = 1.5, lam = 1e-2;
    std::vector<Eigen::Triplet<double>> T, G;
    for (int a = 0; a < m; ++a)
        for (int c = 0; c < m; ++c) {
            const int i = a * m + c;
            for (int da = -rad; da <= rad; ++da)
                for (int dc = -rad; dc <= rad; ++dc) {
                    const int a2 = a + da, c2 = c + dc;
                    if (a2 < 0 || c2 < 0 || a2 >= m || c2 >= m) continue;
                    T.emplace_back(i, a2 * m + c2, std::exp(-0.5 * (da * da + dc * dc) / (sig * sig)));
                }
            G.emplace_back(i, i, -lam);
            G.emplace_back(i, c + 1 < m ? i + 1 : i, lam);
        }
    SpMat R(n, n), F(n, n);
    R.setFromTriplets(T.begin(), T.end());
    F.setFromTriplets(G.begin(), G.end());
    Eigen::VectorXd xt(n);
    for (int i = 0; i < n; ++i) xt(i) = 1.0 + 0.5 * std::sin(i * 0.05) + (i % 97 == 0 ? 3.0 : 0.0);
    const SpMat Rt = R.transpose(), Ft = F.transpose();
    A = Rt * R + Ft * F;
    b = Rt * (R * xt);
}
}  // namespace

TEST_CASE("doc 110 solve warning: the limit counts as converged, a NaN does not")
{
    CHECK(dqdx_solve_converged(0.0, 1e-10));
    CHECK(dqdx_solve_converged(1e-10, 1e-10));
    CHECK_FALSE(dqdx_solve_converged(1.0001e-10, 1e-10));
    CHECK_FALSE(dqdx_solve_converged(std::numeric_limits<double>::quiet_NaN(), 1e-10));
    CHECK_FALSE(dqdx_solve_converged(std::numeric_limits<double>::infinity(), 1e-10));
}

TEST_CASE("doc 110 solve warning: which solves are reported")
{
    const double old_tol = Eigen::NumTraits<double>::epsilon();   // BiCGSTAB's default
    CHECK_FALSE(dqdx_solve_warns(1e-17, old_tol));      // converged
    CHECK_FALSE(dqdx_solve_warns(4.12e-14, old_tol));   // not converged, but good to 13 digits
    CHECK_FALSE(dqdx_solve_warns(1e-10, old_tol));      // the limit itself is not reported
    CHECK(dqdx_solve_warns(1.0001e-10, old_tol));
    CHECK(dqdx_solve_warns(1.86e-4, old_tol));
    CHECK_FALSE(dqdx_solve_warns(1e-10, 1e-10));        // CG, converged
    CHECK(dqdx_solve_warns(7.05e-5, 1e-10));            // CG, stopped at its cap
    CHECK_FALSE(dqdx_solve_warns(5e-9, 1e-8));          // a looser tolerance that was reached is no early stop
    CHECK(dqdx_solve_warns(std::numeric_limits<double>::quiet_NaN(), old_tol));
    CHECK(dqdx_solve_warns(std::numeric_limits<double>::infinity(), 1e-10));
}

TEST_CASE("doc 110 solve warning: BiCGSTAB as the charge fits call it")
{
    Eigen::BiCGSTAB<SpMat> solver;

    SUBCASE("stopped at its cap: not converged")
    {
        SpMat A;
        Eigen::VectorXd b;
        smear_system(24, A, b);
        solver.compute(A);
        const Eigen::VectorXd x = solver.solveWithGuess(b, Eigen::VectorXd::Ones(A.rows()));
        REQUIRE(x.allFinite());                                // a finite answer, which the fit uses
        REQUIRE(solver.iterations() == 2 * A.rows());
        REQUIRE(solver.info() == Eigen::NoConvergence);
        CHECK_FALSE(dqdx_solve_converged(solver.error(), solver.tolerance()));
        CHECK(dqdx_solve_warns(solver.error(), solver.tolerance()) == (solver.error() > dqdx_warn_error));
    }
    SUBCASE("solved: converged")
    {
        SpMat A(4, 4);
        A.setIdentity();
        const Eigen::VectorXd b = Eigen::VectorXd::Ones(4);
        solver.compute(A);
        const Eigen::VectorXd x = solver.solveWithGuess(b, Eigen::VectorXd::Zero(4));
        REQUIRE(solver.info() == Eigen::Success);
        CHECK(x == b);
        CHECK(dqdx_solve_converged(solver.error(), solver.tolerance()));
    }
    SUBCASE("no charge at all (b = 0): converged")
    {
        SpMat A(4, 4);
        A.setIdentity();
        solver.compute(A);
        const Eigen::VectorXd x = solver.solveWithGuess(Eigen::VectorXd::Zero(4), Eigen::VectorXd::Ones(4));
        REQUIRE(solver.info() == Eigen::Success);
        CHECK(x.isZero(0));
        CHECK(dqdx_solve_converged(solver.error(), solver.tolerance()));
    }
}

TEST_CASE("doc 110 solve warning: the CG solve of spd_solver on the same system has converged")
{
    SpMat A;
    Eigen::VectorXd b, x;
    smear_system(24, A, b);
    long iters = -1;
    double err = -1;
    REQUIRE(TrackFitting::spd_cg_ic_solve(A, b, Eigen::VectorXd::Ones(A.rows()), 1e-10, x, iters, err));
    CHECK(iters < 2 * A.rows());
    CHECK(dqdx_solve_converged(err, 1e-10));
    CHECK_FALSE(dqdx_solve_warns(err, 1e-10));
}
