/** pr_ml doc 92 O798: the response of a trajectory point in the 2-D cells around it, with each factor computed once.
 *
 * TrackFitting::cal_gaus_integral (flag 0) is a product of a time factor and a wire factor, each a difference of two error
 * functions.  A point's cells form a grid, and the same factor came back for every cell of a row or a column.  Here it is kept per
 * time bin and per wire bin.  The expressions and their order are those of cal_gaus_integral_seg: the values are the same bits.
 */
#ifndef WIRECELLCLUS_GAUSCELLS_H
#define WIRECELLCLUS_GAUSCELLS_H

#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

namespace WireCell::Clus {

    /// The factors of all sub-samples along one axis, by bin.  `half`: half a bin.  Keeps references to `centers` and `sigmas`.
    class GausAxis {
      public:
        GausAxis(const std::vector<double>& centers, const std::vector<double>& sigmas, double half, double nsigma)
          : m_c(centers)
          , m_s(sigmas)
          , m_half(half)
          , m_nsigma(nsigma)
        {
        }

        /// one factor per sub-sample; -1 where the bin is more than nsigma sigmas away.  Valid until the next call
        const std::vector<double>& at(int bin)
        {
            for (size_t k = m_n; k-- > 0;) {
                if (m_memo[k].first == bin) return m_memo[k].second;
            }
            if (m_n == m_memo.size()) m_memo.emplace_back();
            auto& [b, f] = m_memo[m_n++];
            b = bin;
            f.resize(m_c.size());
            for (size_t i = 0; i < m_c.size(); ++i) {
                f[i] = std::fabs(bin - m_c[i]) <= m_nsigma * m_s[i]
                           ? 0.5 * (std::erf((bin + m_half - m_c[i]) / std::sqrt(2.) / m_s[i]) -
                                    std::erf((bin - m_half - m_c[i]) / std::sqrt(2.) / m_s[i]))
                           : -1.0;
            }
            return f;
        }

      private:
        const std::vector<double>&m_c, &m_s;
        double m_half, m_nsigma;
        std::vector<std::pair<int, std::vector<double>>> m_memo;
        size_t m_n{0};
    };

    /// cal_gaus_integral_seg(tbin, wbin, ..., flag = 0, nsigma, cur_ntime_ticks) from the factors of the two axes
    inline double gaus_cell(const std::vector<double>& t, const std::vector<double>& w, const std::vector<double>& weights)
    {
        double result = 0, sum = 0;
        for (size_t i = 0; i < t.size(); ++i) {
            if (t[i] >= 0 && w[i] >= 0) result += t[i] * w[i] * weights[i];
            sum += weights[i];
        }
        return sum > 0 ? result / sum : 0;
    }

}  // namespace WireCell::Clus

#endif
