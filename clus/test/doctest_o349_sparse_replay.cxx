// pr_ml O349 (P) (datalane sec 6.176): replay_sparse_inserts, the reserved fill of dQ_dx_multi_fit's RU / RV / RW.
// The matrices it builds must hold exactly what the direct, unreserved inserts give: the same entries in the same
// per-column order, bit for bit, and so the same normal matrix R^T R.  The full path needs an event; its record is
// the registered byte-identical gates (T_rec_charge with the close merge off and on).
//
// Fails without the patch: WireCellClus/SparseInsertReplay.h is new, so this file does not compile there.
#include "WireCellClus/SparseInsertReplay.h"
#include "WireCellUtil/doctest.h"

#include <cstring>
#include <random>
#include <set>

using SM = Eigen::SparseMatrix<double>;
using Trip = Eigen::Triplet<double>;

namespace {
    // the order the loops find entries in: random columns, rows unsorted within a column, no (row, col) twice
    std::vector<Trip> random_inserts(int rows, int cols, int n, unsigned seed)
    {
        std::mt19937 rng(seed);
        std::uniform_int_distribution<int> R(0, rows - 1), C(0, cols - 1);
        std::uniform_real_distribution<double> V(-3.0, 3.0);
        std::set<std::pair<int, int>> seen;
        std::vector<Trip> out;
        while ((int) out.size() < n) {
            int r = R(rng), c = C(rng);
            if (!seen.insert({r, c}).second) continue;
            out.emplace_back(r, c, V(rng) / 7.0);
        }
        return out;
    }
    SM direct(int rows, int cols, const std::vector<Trip>& ins)
    {
        SM m(rows, cols);
        for (const auto& t : ins) m.insert(t.row(), t.col()) = t.value();
        return m;
    }
    // per column: the stored (index, value bits) sequence, read through InnerIterator as every consumer does
    bool same_content(const SM& a, const SM& b)
    {
        if (a.rows() != b.rows() || a.cols() != b.cols() || a.nonZeros() != b.nonZeros()) return false;
        for (int k = 0; k < a.outerSize(); ++k) {
            SM::InnerIterator ia(a, k), ib(b, k);
            for (; ia && ib; ++ia, ++ib) {
                if (ia.index() != ib.index()) return false;
                if (std::memcmp(&ia.valueRef(), &ib.valueRef(), sizeof(double)) != 0) return false;
            }
            if (ia || ib) return false;
        }
        return true;
    }
}

TEST_CASE("o349 replay_sparse_inserts: same matrix as the direct fill, bit for bit")
{
    for (unsigned seed : {1u, 2u, 3u}) {
        const int rows = 400, cols = 60;
        auto ins = random_inserts(rows, cols, 5000, seed);   // ~83 per column: many column refills when unreserved
        SM a = direct(rows, cols, ins);
        SM b(rows, cols);
        WireCell::Clus::replay_sparse_inserts(b, ins);
        CHECK(same_content(a, b));
        // what dQ_dx_multi_fit computes from them
        SM at = a.transpose(), bt = b.transpose();
        SM na = at * a, nb = bt * b;
        CHECK(same_content(na, nb));
        // and after compression (hashes and copies compress)
        a.makeCompressed(); b.makeCompressed();
        CHECK(same_content(a, b));
    }
}

TEST_CASE("o349 replay_sparse_inserts: columns left empty and a single column")
{
    const int rows = 50, cols = 30;
    std::vector<Trip> ins = {{7, 4, 1.5}, {3, 4, -0.25}, {49, 29, 2.0}, {0, 4, 0.1}, {12, 0, 1e-300}};
    SM a = direct(rows, cols, ins), b(rows, cols);
    WireCell::Clus::replay_sparse_inserts(b, ins);
    CHECK(same_content(a, b));
    CHECK(b.nonZeros() == 5);
    SM::InnerIterator it(b, 4);
    CHECK(it.index() == 0); ++it; CHECK(it.index() == 3); ++it; CHECK(it.index() == 7);
}

TEST_CASE("o349 replay_sparse_inserts: an empty list leaves the matrix untouched")
{
    SM b(20, 10);
    WireCell::Clus::replay_sparse_inserts(b, {});
    CHECK(b.isCompressed());
    CHECK(b.nonZeros() == 0);
    SM a = direct(20, 10, {});
    CHECK(same_content(a, b));
}

TEST_CASE("o349 replay_sparse_inserts: storage is reserved once, exactly")
{
    const int rows = 300, cols = 40;
    auto ins = random_inserts(rows, cols, 3000, 9u);
    SM b(rows, cols);
    WireCell::Clus::replay_sparse_inserts(b, ins);
    // reserve(counts) leaves each column exactly its count of room: every column is full, none was grown past it
    for (int k = 0; k < cols; ++k)
        CHECK(b.outerIndexPtr()[k + 1] - b.outerIndexPtr()[k] == b.innerNonZeroPtr()[k]);
}
