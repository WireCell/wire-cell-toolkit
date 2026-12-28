#ifndef WIRECELLCLUS_NORMALMATRIX_H
#define WIRECELLCLUS_NORMALMATRIX_H

// pr_ml doc 92 O936: the matrix of the charge fit, A = L1*R1 + L2*R2 + L3*R3 + L4*R4, made column by column.  Used by TrackFitting::dQ_dx_multi_fit.
//
// Eigen's expression keeps the four products, their partial sums and the result side by side, four to five times the matrix.  Here only
// the result stands, with exactly the room it needs.
//
// Same bits as Eigen 3.4.0: a product adds its terms in the order of conservative_sparse_sparse_product, and an entry is
// ((p1 + p2) + p3) + p4, with 0 for a product that has none.

#include <Eigen/Sparse>

#include <algorithm>
#include <array>
#include <limits>
#include <stdexcept>
#include <vector>

namespace WireCell::Clus {

    inline void sum_of_products(const std::array<const Eigen::SparseMatrix<double>*, 4>& L,
                                const std::array<const Eigen::SparseMatrix<double>*, 4>& R, Eigen::SparseMatrix<double>& A)
    {
        using SM = Eigen::SparseMatrix<double>;
        const int rows = static_cast<int>(L[0]->rows()), cols = static_cast<int>(R[0]->cols());
        for (int p = 0; p < 4; ++p) {
            if (L[p]->rows() != rows || R[p]->cols() != cols || L[p]->cols() != R[p]->rows()) {
                throw std::invalid_argument("sum_of_products: sizes do not match");
            }
        }
        A.resize(rows, cols);

        // entries per column
        std::vector<int> seen(rows, -1), count(cols, 0);
        long total = 0;
        for (int j = 0; j < cols; ++j) {
            int n = 0;
            for (int p = 0; p < 4; ++p) {
                for (SM::InnerIterator r(*R[p], j); r; ++r) {
                    for (SM::InnerIterator l(*L[p], r.index()); l; ++l) {
                        if (seen[l.index()] != j) { seen[l.index()] = j; ++n; }
                    }
                }
            }
            count[j] = n;
            total += n;
        }
        if (total > std::numeric_limits<int>::max()) throw std::length_error("sum_of_products: too many entries for int indices");
        A.resizeNonZeros(total);
        int* outer = A.outerIndexPtr();
        outer[0] = 0;
        for (int j = 0; j < cols; ++j) outer[j + 1] = outer[j] + count[j];
        int* row = A.innerIndexPtr();
        double* val = A.valuePtr();

        std::vector<int> of_one(rows, -1), list(rows), one(rows);
        std::vector<double> sum(rows), acc(rows);   // of a column: the sum so far, and the product at work
        std::fill(seen.begin(), seen.end(), -1);
        int stamp = -1;
        for (int j = 0; j < cols; ++j) {
            int n = 0;
            for (int p = 0; p < 4; ++p) {
                int m = 0;
                if (stamp == std::numeric_limits<int>::max()) { std::fill(of_one.begin(), of_one.end(), -1); stamp = -1; }
                ++stamp;                            // one per column and product
                for (SM::InnerIterator r(*R[p], j); r; ++r) {
                    const double y = r.value();
                    for (SM::InnerIterator l(*L[p], r.index()); l; ++l) {
                        const int i = static_cast<int>(l.index());
                        if (of_one[i] != stamp) { of_one[i] = stamp; acc[i] = l.value() * y; one[m++] = i; }
                        else acc[i] += l.value() * y;
                    }
                }
                for (int k = 0; k < m; ++k) {
                    const int i = one[k];
                    if (seen[i] != j) { seen[i] = j; sum[i] = acc[i]; list[n++] = i; }
                    else sum[i] += acc[i];
                }
            }
            int* to = row + outer[j];
            double* v = val + outer[j];
            // + 0.0: Eigen's sum turns a -0 into 0
            if (n > rows / 16) {
                int k = 0;
                for (int i = 0; i < rows; ++i) if (seen[i] == j) { to[k] = i; v[k++] = sum[i] + 0.0; }
            }
            else {
                std::sort(list.begin(), list.begin() + n);
                for (int k = 0; k < n; ++k) { to[k] = list[k]; v[k] = sum[list[k]] + 0.0; }
            }
        }
    }

}  // namespace WireCell::Clus

#endif
