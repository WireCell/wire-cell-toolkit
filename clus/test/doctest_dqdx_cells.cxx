// pr_ml doc 92 O798: two steps of the dQ/dx fit made faster without a change of any bit.
//   GausCells.h: the response in the cells around a point, from factors kept per time bin and per wire bin, against cal_gaus_integral_seg
//   calculate_compact_matrix_multi: sorted arrays, against the maps of sets that it had before (kept here as the reference)
#include "WireCellUtil/doctest.h"

#include "WireCellClus/GausCells.h"
#include "WireCellClus/TrackFitting.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <map>
#include <random>
#include <set>
#include <vector>

using namespace WireCell::Clus;

namespace {

    bool same_bits(double a, double b) { return std::memcmp(&a, &b, sizeof a) == 0; }

    double dqdx_pair_value(const std::vector<std::pair<long long, double>>& pv, long long key)
    {
        auto it = std::upper_bound(pv.begin(), pv.end(), key, [](long long k, const std::pair<long long, double>& e) { return k < e.first; });
        return it != pv.begin() && (it - 1)->first == key ? (it - 1)->second : 0.0;
    }

    // calculate_compact_matrix_multi as it was at bc34d9a4
    std::vector<std::vector<double>> before(const std::vector<std::vector<int>>& connected_vec, Eigen::SparseMatrix<double>& weight_matrix, const Eigen::SparseMatrix<double>& response_matrix_transpose, int n_2d_measurements, int n_3d_positions, double cut_position){
        // Initialize results vector - returns sharing ratios for each 3D position
        std::vector<std::vector<double>> results(n_3d_positions);

        // Initialize count vector for 2D measurements
        std::vector<int> count_2d(n_2d_measurements, 1);

        // Maps for storing relationships between 2D and 3D indices
        std::map<int, std::set<int>> map_2d_to_3d;
        std::map<int, std::set<int>> map_3d_to_2d;
        // §4.5: flat vector gives O(1) access vs O(log N) for std::map<pair<int,int>,double>
        // doc pdvd/28 round 2: the (row, col) -> value lookup used to be a DENSE
        // n_3d x n_2d double array (a 1000-point STM fit over a 90k-row cluster:
        // 720 MB, zero-filled per call).  Only the response matrix's nonzeros are
        // ever written or read, so a sorted (key, value) vector answers every
        // read identically (absent -> 0.0, as the zero-filled array did).
        std::vector<std::pair<long long, double>> pair_values;
        pair_values.reserve(response_matrix_transpose.nonZeros());

        // Build mapping structures by iterating through sparse matrix
        for (int k = 0; k < response_matrix_transpose.outerSize(); ++k) {
            int count = 0;

            for (Eigen::SparseMatrix<double>::InnerIterator it(response_matrix_transpose, k); it; ++it) {
                int row = it.row();
                int col = it.col();
                double value = it.value();

                // Build 2D to 3D mapping
                if (map_2d_to_3d.find(col) != map_2d_to_3d.end()) {
                    map_2d_to_3d[col].insert(row);
                } else {
                    std::set<int> temp_set;
                    temp_set.insert(row);
                    map_2d_to_3d[col] = temp_set;
                }

                // Build 3D to 2D mapping  
                if (map_3d_to_2d.find(row) != map_3d_to_2d.end()) {
                    map_3d_to_2d[row].insert(col);
                } else {
                    std::set<int> temp_set;
                    temp_set.insert(col);
                    map_3d_to_2d[row] = temp_set;
                }

                // Store pair values for later lookup
                pair_values.emplace_back(static_cast<long long>(row) * n_2d_measurements + col, value);
                count++;
            }

            count_2d.at(k) = count;
        }
        // stable: a (row, col) can be entered twice -- a wrapped channel puts two wires
        // of one plane into one 2D row and the response fill visits it once per wire
        // -- and the dense array kept the LAST write in iteration order.
        std::stable_sort(pair_values.begin(), pair_values.end(),
                         [](const std::pair<long long, double>& a, const std::pair<long long, double>& b) { return a.first < b.first; });

        // Calculate average count for 3D positions
        std::vector<std::pair<double, int>> average_count(n_3d_positions);
        for (auto it = map_3d_to_2d.begin(); it != map_3d_to_2d.end(); ++it) {
            int row = it->first;
            double sum1 = 0.0;
            double sum2 = 0.0;
            int flag = 0;

            for (auto it1 = it->second.begin(); it1 != it->second.end(); ++it1) {
                int col = *it1;
                double val = dqdx_pair_value(pair_values, static_cast<long long>(row) * n_2d_measurements + col);
                sum1 += count_2d[col] * val;
                sum2 += val;
                if (count_2d[col] > 2) {
                    flag = 1;
                }
            }
            average_count.at(row) = std::make_pair(sum1 / sum2, flag);
        }

        // Update 2D measurement weights based on 3D position sharing
        for (auto it = map_2d_to_3d.begin(); it != map_2d_to_3d.end(); ++it) {
            int col = it->first;
            double sum1 = 0.0;
            double sum2 = 0.0;
            int flag = 0;

            for (auto it1 = it->second.begin(); it1 != it->second.end(); ++it1) {
                int row = *it1;
                double val = dqdx_pair_value(pair_values, static_cast<long long>(row) * n_2d_measurements + col);
                if (average_count.at(row).second == 1) {
                    flag = 1;
                }
                sum1 += average_count.at(row).first * val;
                sum2 += val;
            }

            // Adjust weight matrix coefficients based on sharing criteria
            if (flag == 1 && weight_matrix.coeffRef(col, col) == 1 && sum1 > cut_position * sum2) {
                weight_matrix.coeffRef(col, col) = std::pow(1.0 / (sum1 / sum2 - cut_position + 1), 2);
            }
        }

        // Calculate sharing ratios between connected 3D positions (key difference from regular version)
        for (auto it = map_3d_to_2d.begin(); it != map_3d_to_2d.end(); ++it) {
            int row = it->first;

            // Skip if row is out of bounds for connected_vec
            if (row >= static_cast<int>(connected_vec.size())) continue;

            // For each connected neighbor defined in connected_vec
            for (size_t i = 0; i < connected_vec.at(row).size(); i++) {
                double sum[2] = {0.0, 0.0};

                // Find the connected neighbor
                auto it1 = map_3d_to_2d.find(connected_vec.at(row).at(i));

                // Count total connections for current 3D position
                for (auto it3 = it->second.begin(); it3 != it->second.end(); ++it3) {
                    sum[0] += 1.0;  // Total count (using 1 instead of val as in WCP)
                }

                // Count shared connections with this connected neighbor
                if (it1 != map_3d_to_2d.end()) {
                    std::vector<int> common_results(it->second.size());
                    auto it3 = std::set_intersection(
                        it->second.begin(), it->second.end(),
                        it1->second.begin(), it1->second.end(),
                        common_results.begin()
                    );
                    common_results.resize(it3 - common_results.begin());

                    for (auto it4 = common_results.begin(); it4 != common_results.end(); ++it4) {
                        sum[1] += 1.0;  // Shared count (using 1 instead of val as in WCP)
                    }
                }

                // Calculate sharing ratio for this connected neighbor
                results.at(row).push_back(sum[1] / (sum[0] + 1e-9));
            }
        }

        // Ensure all result vectors have the correct size
        for (size_t i = 0; i < results.size(); i++) {
            if (i < connected_vec.size() && results.at(i).size() != connected_vec.at(i).size()) {
                results.at(i).resize(connected_vec.at(i).size(), 0.0);
            }
        }

        // Return the 2D vector directly (consistent with WCPPID)
        return results;
    }

}  // namespace

TEST_CASE("dqdx cells: the factors per bin give the integral's bits")
{
    TrackFitting tf;
    std::mt19937 rng(3);
    std::uniform_real_distribution<double> u(0, 1);
    size_t cells = 0, inside = 0, differ = 0;
    for (int event = 0; event < 200; ++event) {
        const int nt = event % 3 ? 4 : 10, n = 1 + event % 7;
        std::vector<double> ct, st, cw, sw, weights;
        const double t0 = 4000 * u(rng), w0 = 800 * u(rng) - 5;
        for (int i = 0; i < n; ++i) {
            ct.push_back(t0 + 6 * u(rng));
            cw.push_back(w0 + 3 * u(rng));
            st.push_back(1 + 5 * u(rng));
            sw.push_back(0.1 + u(rng));
            weights.push_back(event == 5 ? 0.0 : event == 6 ? 1.0 : u(rng));   // 5: no weight at all
        }
        if (event % 4 == 0) cw[0] = std::floor(cw[0]) + 0.5;   // a centre on the edge of a bin
        const double nsigma = event % 5 ? 4.0 : 1.5;
        GausAxis t(ct, st, 0.5 * nt, nsigma), w(cw, sw, 0.5, nsigma);
        for (int wire = static_cast<int>(w0) - 5; wire < w0 + 8; ++wire) {
            for (int time = static_cast<int>(t0) / nt * nt - 6 * nt; time < t0 + 8 * nt; time += nt) {
                const double a = tf.cal_gaus_integral_seg(time, wire, ct, st, cw, sw, weights, 0, nsigma, nt), b = gaus_cell(t.at(time), w.at(wire), weights);
                ++cells;
                inside += a > 0;
                differ += !same_bits(a, b);
            }
        }
    }
    CHECK(differ == 0);
    CHECK(inside > 1000);
    CHECK(cells > 2 * inside);
}

TEST_CASE("dqdx cells: the sharing matrix keeps its bits")
{
    TrackFitting tf;
    std::mt19937 rng(5);
    std::uniform_real_distribution<double> u(0, 1);
    size_t shares = 0, positive = 0, changed = 0, differ = 0, twice = 0;
    for (int event = 0; event < 60; ++event) {
        const int n3 = 1 + static_cast<int>(60 * u(rng)), n2 = 1 + static_cast<int>(300 * u(rng));
        // the response of a chain of points in neighbouring measurements; some points and measurements stay empty
        Eigen::SparseMatrix<double> R(n3, n2);
        R.reserve(12 * n2);
        for (int col = 0; col < n2; ++col) {
            R.startVec(col);
            if (u(rng) < 0.1) continue;
            const int c = col * n3 / n2;
            for (int row = std::max(0, c - 3); row < std::min(n3, c + 4); ++row) {
                if (u(rng) < 0.4 || row % 17 == 3) continue;
                R.insertBackByOuterInnerUnordered(col, row) = u(rng);
                if (u(rng) < 0.05) {   // the same pair a second time, as a wrapped channel gives it
                    R.insertBackByOuterInnerUnordered(col, row) = u(rng);
                    ++twice;
                }
            }
        }
        R.finalize();
        Eigen::SparseMatrix<double> W1(n2, n2);
        for (int k = 0; k < n2; ++k) W1.insert(k, k) = u(rng) < 0.8 ? 1.0 : 0.3;
        auto W2 = W1;
        const auto W0 = W1;
        std::vector<std::vector<int>> next(event % 6 == 5 ? n3 / 2 : n3);   // also a shorter list than there are positions
        for (int row = 0; row < static_cast<int>(next.size()); ++row) {
            if (row) next[row].push_back(row - 1);
            if (row + 1 < n3) next[row].push_back(row + 1);
            if (u(rng) < 0.1) next[row].push_back(static_cast<int>(n3 * u(rng)));
        }
        const double cut = event % 2 ? 2.0 : 3.0;
        const auto a = before(next, W1, R, n2, n3, cut), b = tf.calculate_compact_matrix_multi(next, W2, R, n2, n3, cut);
        REQUIRE(a.size() == b.size());
        for (size_t i = 0; i < a.size(); ++i) {
            REQUIRE(a[i].size() == b[i].size());
            for (size_t j = 0; j < a[i].size(); ++j) {
                ++shares;
                positive += a[i][j] > 0;
                differ += !same_bits(a[i][j], b[i][j]);
            }
        }
        for (int k = 0; k < n2; ++k) {
            changed += W1.coeff(k, k) != W0.coeff(k, k);
            differ += !same_bits(W1.coeff(k, k), W2.coeff(k, k));
        }
    }
    CHECK(differ == 0);
    CHECK(positive > 500);
    CHECK(changed > 500);
    CHECK(twice > 50);
}
