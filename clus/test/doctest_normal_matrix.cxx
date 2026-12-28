// pr_ml doc 92 O936 -- sum_of_products gives the matrix of Eigen's expression L1*R1 + L2*R2 + L3*R3 + L4*R4 bit by bit: the same entries stored
// (also those that are zero), in the same places, with the same values.

#include "WireCellClus/NormalMatrix.h"
#include "WireCellUtil/doctest.h"

#include <cstring>
#include <random>

using WireCell::Clus::sum_of_products;
using SpMat = Eigen::SparseMatrix<double>;

namespace {
SpMat some(std::mt19937& gen, int rows, int cols, double fill)
{
    std::uniform_real_distribution<double> u(0, 1);
    std::vector<Eigen::Triplet<double>> t;
    for (int j = 0; j < cols; ++j)
        for (int i = 0; i < rows; ++i)
            if (u(gen) < fill) {
                const double x = u(gen);   // zeros, minus zeros and pairs that cancel are among them
                t.emplace_back(i, j, x < 0.05 ? 0.0 : x < 0.1 ? -0.0 : x < 0.3 ? 1.0 : x < 0.5 ? -1.0 : std::exp(20 * (u(gen) - 0.5)));
            }
    SpMat m(rows, cols);
    m.setFromTriplets(t.begin(), t.end());
    return m;
}

void same(const SpMat& a, const SpMat& b)
{
    REQUIRE(a.rows() == b.rows());
    REQUIRE(a.cols() == b.cols());
    REQUIRE(a.isCompressed());
    REQUIRE(a.nonZeros() == b.nonZeros());
    CHECK(std::memcmp(a.outerIndexPtr(), b.outerIndexPtr(), (a.cols() + 1) * sizeof(int)) == 0);
    if (!a.nonZeros()) return;
    CHECK(std::memcmp(a.innerIndexPtr(), b.innerIndexPtr(), a.nonZeros() * sizeof(int)) == 0);
    CHECK(std::memcmp(a.valuePtr(), b.valuePtr(), a.nonZeros() * sizeof(double)) == 0);
}
}  // namespace

TEST_CASE("normal matrix: the bits of Eigen's expression")
{
    std::mt19937 gen(936);
    std::uniform_real_distribution<double> u(0, 1);
    for (int k = 0; k < 200; ++k) {
        CAPTURE(k);
        const int n = 1 + gen() % 150, a = 1 + gen() % 200, b = 1 + gen() % 200, c = 1 + gen() % 200;
        const double f = k % 4 == 0 ? 0.2 : 0.5 * u(gen) * u(gen) * u(gen);   // some nearly empty, some dense
        const SpMat RU = some(gen, a, n, f), RV = some(gen, b, n, f), RW = some(gen, c, n, k % 7 ? f : 0.0), F = some(gen, n, n, f);
        SpMat MU = some(gen, a, a, 0.05), MV = some(gen, b, b, 0.05), MW = some(gen, c, c, 0.05);
        const SpMat RUT = RU.transpose(), RVT = RV.transpose(), RWT = RW.transpose(), FT = F.transpose();
        SpMat theirs = RUT * MU * RU + RVT * MV * RV + RWT * MW * RW + FT * F;
        theirs.makeCompressed();
        const SpMat LU = RUT * MU, LV = RVT * MV, LW = RWT * MW;
        SpMat ours = some(gen, 3, 5, 0.5);   // what stood there before must not matter
        sum_of_products({&LU, &LV, &LW, &FT}, {&RU, &RV, &RW, &F}, ours);
        same(ours, theirs);
    }
}

TEST_CASE("normal matrix: sizes that do not match are refused")
{
    const SpMat a(4, 3), b(3, 4), c(2, 4);
    SpMat out;
    CHECK_NOTHROW(sum_of_products({&a, &a, &a, &a}, {&b, &b, &b, &b}, out));
    CHECK(out.nonZeros() == 0);
    CHECK_THROWS(sum_of_products({&a, &a, &a, &a}, {&b, &b, &b, &c}, out));
}
