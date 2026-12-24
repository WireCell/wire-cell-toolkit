// pr_ml doc 110 (Xin, 2026-12-23): when does a charge (dQ/dx) fit say that its solver stopped before it had converged?
//
// TrackFitting::dQ_dx_multi_fit and dQ_dx_fit use the solver's answer also when the iterations ran to their cap first,
// and nothing in the log said so.  Both now write one warning line when the error
// that is left is worth looking at.  Log only: no fit result depends on this file.
#ifndef WIRECELLCLUS_DQDXSOLVEWARNING_H
#define WIRECELLCLUS_DQDXSOLVEWARNING_H

namespace WireCell::Clus {

    /// Eigen's own rule for BiCGSTAB and ConjugateGradient: the relative error that the solver reports is at most the
    /// tolerance it was given.  A NaN error has not converged.
    inline bool dqdx_solve_converged(double error, double tolerance)
    {
        return error <= tolerance;
    }

    /// The relative error above which a solve that did not converge is reported: what the CG solve (spd_solver) is asked for by
    /// default.  The older BiCGSTAB solve has Eigen's default tolerance, the machine precision 2.2e-16.  It often stops just
    /// above that with an answer that is good to 10 digits and more, and a warning for each of these would hide the real ones.
    constexpr double dqdx_warn_error = 1e-10;

    /// Shall the fit warn?  Yes if the solver has not converged by its own tolerance and the error left is above dqdx_warn_error, or
    /// is not a number.
    inline bool dqdx_solve_warns(double error, double tolerance)
    {
        return !dqdx_solve_converged(error, tolerance) && !(error <= dqdx_warn_error);
    }

}

#endif
