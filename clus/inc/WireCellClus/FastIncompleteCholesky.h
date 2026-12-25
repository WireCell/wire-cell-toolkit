#ifndef WIRECELLCLUS_FASTINCOMPLETECHOLESKY_H
#define WIRECELLCLUS_FASTINCOMPLETECHOLESKY_H

// pr_ml doc 92 O851: Eigen 3.4.0's IncompleteCholesky<double, Lower, AMDOrdering<int>> with the same bits, about twice as fast on the
// large charge fits.  Used by TrackFitting::spd_cg_ic_solve.
//
// What is different: Eigen looks for the smallest row left in a column every time the column is used, by a walk over all its rows.
// Here the rows of a column are sorted once, when the column is made, and every use takes the next one.  The exchanges that Eigen
// makes in the storage of the column are made as well, so the entries are met in the same order.
//
// What is the same on purpose: Eigen 3.4.0 does not clear its marker (col_pattern) of a row that it drops from a column.  A later
// column that meets such a row adds the product to the entry at the marked place, and not to a new one.  The factor is therefore not
// quite the one of Lin and More's paper, and the factorization is more often started again with a shifted diagonal.  The answers of
// the charge fit depend on it in their last digits (the conjugate gradient stops at a relative error of 1e-10), so it is kept.

#include <Eigen/IterativeLinearSolvers>
#include <Eigen/Sparse>

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace WireCell::Clus {

    class FastIncompleteCholesky : public Eigen::IncompleteCholesky<double, Eigen::Lower, Eigen::AMDOrdering<int>> {
        using Base = Eigen::IncompleteCholesky<double, Eigen::Lower, Eigen::AMDOrdering<int>>;
        using Matrix = Eigen::SparseMatrix<double>;

       public:
        void compute(const Matrix& mat)
        {
            this->analyzePattern(mat);
            factorize(mat);
        }

        void factorize(const Matrix& mat)
        {
            const int n = static_cast<int>(mat.rows());
            this->m_L.resize(n, n);
            if (this->m_perm.rows() == n) {
                Matrix tmp(n, n);
                tmp = mat.selfadjointView<Eigen::Lower>().twistedBy(this->m_perm);
                this->m_L.selfadjointView<Eigen::Lower>() = tmp.selfadjointView<Eigen::Lower>();
            }
            else {
                this->m_L.selfadjointView<Eigen::Lower>() = mat.selfadjointView<Eigen::Lower>();
            }
            this->m_info = Eigen::NumericalIssue;
            if (run(n)) {
                this->m_factorizationIsOk = true;
                this->m_info = Eigen::Success;
            }
        }

       private:
        // Column k: its diagonal is entry m_cp[k], the others follow.  The t-th smallest row of the others lies at the place
        // m_place[first + t], and the entry at the place p has the rank m_rank[first + p] (first = m_cp[k] + 1; both counted from first).
        const int* m_cp{nullptr};
        int* m_row{nullptr};
        double* m_val{nullptr};
        std::vector<int> m_place, m_rank;
        std::vector<int> m_at;                       // the entry that column k gives next
        std::vector<int> m_head, m_tail, m_next;     // per row: the columns that give it something, in the order they came

        void reset_lists()
        {
            std::fill(m_head.begin(), m_head.end(), -1);
            std::fill(m_tail.begin(), m_tail.end(), -1);
        }

        // the smallest row of column k from entry jk on is exchanged into jk, and the column waits for that row
        void bring(int k, int jk)
        {
            if (jk >= m_cp[k + 1]) return;
            const int first = m_cp[k] + 1, t = jk - first, p = m_place[jk];
            if (p != t) {
                std::swap(m_row[jk], m_row[first + p]);
                std::swap(m_val[jk], m_val[first + p]);
                const int other = m_rank[jk];
                m_rank[first + p] = other;
                m_place[first + other] = p;
                m_rank[jk] = t;
                m_place[jk] = t;
            }
            m_at[k] = jk;
            const int j = m_row[jk];
            m_next[k] = -1;
            if (m_tail[j] < 0) m_head[j] = k;
            else m_next[m_tail[j]] = k;
            m_tail[j] = k;
        }

        // takes vj times the m entries (r, x) from the work column; returns its new length.  A row without a marker starts with
        // plus the product, as in Eigen 3.4.0
        static int take(const int* __restrict r, const double* __restrict x, int m, double vj, double* __restrict work, int* __restrict marker,
                        int* __restrict work_row, int length)
        {
            for (int i = 0; i < m; ++i) {
                const int l = r[i], q = marker[l];
                const double y = x[i] * vj;
                if (q >= 0) {
                    work[q] -= y;
                }
                else {
                    work[length] = y;
                    work_row[length] = l;
                    marker[l] = length++;
                }
            }
            return length;
        }

        bool run(int n)
        {
            this->m_L.makeCompressed();
            const int nnz = static_cast<int>(this->m_L.nonZeros());
            m_cp = this->m_L.outerIndexPtr();
            m_row = this->m_L.innerIndexPtr();
            m_val = this->m_L.valuePtr();
            auto& scale = this->m_scale;
            scale.setZero(n);
            for (int j = 0; j < n; ++j) {
                for (int k = m_cp[j]; k < m_cp[j + 1]; ++k) {
                    const double a = m_val[k] * m_val[k];
                    scale(j) += a;
                    if (m_row[k] != j) scale(m_row[k]) += a;
                }
            }
            for (int j = 0; j < n; ++j) {
                const double s = std::sqrt(std::sqrt(scale(j)));
                scale(j) = s > (std::numeric_limits<double>::min)() ? 1.0 / s : 1.0;
            }
            double least = (std::numeric_limits<double>::max)();
            for (int j = 0; j < n; ++j) {
                for (int k = m_cp[j]; k < m_cp[j + 1]; ++k) m_val[k] *= scale(j) * scale(m_row[k]);
                least = Eigen::numext::mini(m_val[m_cp[j]], least);
            }
            const std::vector<double> val0(m_val, m_val + nnz);
            const std::vector<int> row0(m_row, m_row + nnz);

            m_place.assign(nnz, 0);
            m_rank.assign(nnz, 0);
            m_at.assign(n, 0);
            m_next.assign(n, -1);
            m_head.assign(n, -1);
            m_tail.assign(n, -1);
            std::vector<int> marker(n, -1), work_row(n);
            std::vector<double> work(n);
            std::vector<long long> keys;

            double shift = least <= 0 ? initial_shift() - least : 0;
            for (int tries = 0;;) {
                for (int j = 0; j < n; ++j) m_val[m_cp[j]] += shift;
                int j = 0;
                for (; j < n; ++j) {
                    const double diag = m_val[m_cp[j]];
                    const int first = m_cp[j] + 1, kept = m_cp[j + 1] - first;
                    int length = 0;
                    for (int i = first; i < m_cp[j + 1]; ++i) {
                        work[length] = m_val[i];
                        work_row[length] = m_row[i];
                        marker[m_row[i]] = length++;
                    }
                    for (int k = m_head[j]; k >= 0;) {
                        const int after = m_next[k], jk = m_at[k];
                        length = take(m_row + jk + 1, m_val + jk + 1, m_cp[k + 1] - jk - 1, m_val[jk], work.data(), marker.data(), work_row.data(), length);
                        bring(k, jk + 1);
                        k = after;
                    }
                    if (diag <= 0) {   // again from the start, with a larger diagonal
                        if (++tries >= 10) return false;
                        shift = Eigen::numext::maxi(initial_shift(), 2 * shift);
                        std::copy(val0.begin(), val0.end(), m_val);
                        std::copy(row0.begin(), row0.end(), m_row);
                        std::fill(marker.begin(), marker.end(), -1);
                        reset_lists();
                        break;
                    }
                    const double root = std::sqrt(diag);
                    m_val[m_cp[j]] = root;
                    for (int k = 0; k < length; ++k) {
                        work[k] /= root;
                        m_val[m_cp[work_row[k]]] -= work[k] * work[k];
                    }
                    Eigen::Map<Eigen::VectorXd> w(work.data(), length);
                    Eigen::Map<Eigen::VectorXi> wr(work_row.data(), length);
                    Eigen::internal::QuickSplit(w, wr, static_cast<Eigen::Index>(kept));
                    keys.resize(kept);
                    for (int t = 0; t < kept; ++t) {
                        m_val[first + t] = work[t];
                        m_row[first + t] = work_row[t];
                        marker[work_row[t]] = -1;   // only the kept ones, see above
                        keys[t] = (static_cast<long long>(work_row[t]) << 32) | t;
                    }
                    std::sort(keys.begin(), keys.end());
                    for (int t = 0; t < kept; ++t) {
                        const int p = static_cast<int>(keys[t] & 0xffffffffLL);
                        m_place[first + t] = p;
                        m_rank[first + p] = t;
                    }
                    bring(j, first);
                }
                if (j == n) return true;
            }
        }

        static double initial_shift() { return 1e-3; }   // Eigen's default (setInitialShift is not used)
    };

}  // namespace WireCell::Clus

#endif
