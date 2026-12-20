// pr_ml O349 (P) -- a sparse-matrix fill without per-insert reallocation.
//
// TrackFitting::dQ_dx_multi_fit fills its column-major response matrices
// (RU / RV / RW) one insert at a time with no reservation.  Eigen 3.4 gives a
// column room 2 on the first random insert and, each time a column fills,
// reserveInnerVectors moves every later column: on FD-HD fits with ~2.8 M
// entries this took 48 % of the CPU (pr_ml datalane sec 6.175).
//
// replay_sparse_inserts takes the entries in the order they were found, counts
// them per column, reserves exactly that, and inserts them in the same order.
// Every Eigen insert path keeps a column sorted by inner index, a new entry
// going after the ones already there, so the matrix holds the same entries in
// the same per-column order as the direct fill: only the reallocation is gone.
// An empty list leaves the matrix untouched (still compressed, as the direct
// fill with no insert would).
#ifndef WIRECELLCLUS_SPARSEINSERTREPLAY_H
#define WIRECELLCLUS_SPARSEINSERTREPLAY_H

#include <Eigen/Sparse>
#include <vector>

namespace WireCell::Clus {

    inline void replay_sparse_inserts(Eigen::SparseMatrix<double>& R,
                                      const std::vector<Eigen::Triplet<double>>& ins)
    {
        static_assert(!Eigen::SparseMatrix<double>::IsRowMajor, "column-major: the outer index is the column");
        if (ins.empty()) return;
        Eigen::VectorXi cnt = Eigen::VectorXi::Zero(R.outerSize());
        for (const auto& t : ins) ++cnt[t.col()];
        R.reserve(cnt);
        for (const auto& t : ins) R.insert(t.row(), t.col()) = t.value();
    }

}

#endif
