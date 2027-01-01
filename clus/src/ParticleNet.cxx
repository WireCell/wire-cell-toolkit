// See ParticleNet.h.  Python: d122_net_r1.py (graphs, collate, start_values).

#include "WireCellClus/ParticleNet.h"
#include "WireCellUtil/Exceptions.h"

#include <algorithm>
#include <cmath>
#include <limits>

using namespace WireCell;
using namespace WireCell::Clus;
using namespace WireCell::Clus::ParticleNet;

namespace {
    using P3 = std::array<float, 3>;
    enum { tk_here = 12, tk_ax = 16, tk_sx = 19, tk_q1 = 22 };
    bool is_log(size_t k) { return k < 8 || k == 10 || k == 14 || k == 15 || k >= tk_q1; }    // the values with a long tail
    bool is_start(size_t k) { return k >= tk_sx && k < tk_sx + 3; }                           // only for the start values

    P3 sub(const P3& a, const P3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }

    // The miss distances below are small differences of large squares in 32 bits, so the order of the roundings shows in them (up to .005 in
    // the logarithm).  These two repeat torch: a length with one rounding per term, norm(dim), and a product with every term rounded, (a * b).sum.
    // std::fma and volatile say it in the language, whatever a compiler is allowed to fuse.
    float rounded(float x)
    {
        volatile float v = x;
        return v;
    }
    float norm(const P3& a) { return std::sqrt(std::fma(a[2], a[2], std::fma(a[1], a[1], rounded(a[0] * a[0])))); }
    float dot(const P3& a, const P3& b) { return rounded(rounded(a[0] * b[0]) + rounded(a[1] * b[1])) + rounded(a[2] * b[2]); }
    /// How far a line through a point at distance r passes, when the way along it is al
    float miss(float r, float al) { return std::sqrt(std::max(rounded(r * r) - rounded(al * al), 0.0f)); }
    float lg(float x) { return std::log1p(std::max(x, 0.0f)); }
    float known(float x) { return std::isnan(x) ? 0.0f : x; }
}  // namespace

const std::array<std::string, kFitValues>& ParticleNet::fit_names()
{
    static const std::array<std::string, kFitValues> names{"n_fit",  "len_mm",   "dq_med",   "dq_a",      "dq_b",       "dq_iqr", "chi2_med", "dist_med", "reliable", "in_trunk", "order",
                                                           "in_body", "tk_here", "tk_found", "tk_len_mm", "tk_core_mm", "tk_ax",  "tk_ay",    "tk_az",    "tk_sx",    "tk_sy",    "tk_sz",
                                                           "tk_q1",  "tk_q2",    "tk_q3",    "tk_q4",     "tk_q5",      "tk_q6",  "tk_q7",    "tk_q8",    "tk_q9",    "tk_q10"};
    return names;
}

std::vector<float> ParticleNet::start_values(const InterPieces::ParticleInput& values, const std::vector<FitRow>& fit, const std::vector<int>& group,
                                             const std::vector<P3>& start)
{
    const size_t n = values.pieces.size();
    if (fit.size() != n || group.size() != n) raise<ValueError>("ParticleNet: %d pieces, fit values of %d, groups of %d", n, fit.size(), group.size());
    for (int g : group) {
        if (g < 0 || g >= static_cast<int>(start.size())) raise<ValueError>("ParticleNet: a piece in an interaction without a row of its own");
    }
    std::vector<float> out(n * kStartValues, 0.0f), nearest(n, std::numeric_limits<float>::infinity());
    std::vector<P3> middle(n, P3{0, 0, 0});
    std::vector<size_t> count(n, 0);
    for (size_t j = 0; j < values.cells.size(); ++j) {
        const size_t i = values.cell_piece[j];
        nearest[i] = std::min(nearest[i], norm(sub(values.cells[j], start[group[i]])));
        for (int k = 0; k < 3; ++k) middle[i][k] += values.cells[j][k];
        ++count[i];
    }
    for (size_t i = 0; i < n; ++i) {
        float* o = &out[i * kStartValues];
        const P3& s = start[group[i]];
        for (float& v : middle[i]) v /= static_cast<float>(std::max<size_t>(count[i], 1));
        o[0] = lg(nearest[i]);
        o[1] = lg(norm(sub(middle[i], s)));
        if (fit[i][tk_here] == 1) {
            const P3 a{known(fit[i][tk_ax]), known(fit[i][tk_ax + 1]), known(fit[i][tk_ax + 2])}, t{known(fit[i][tk_sx]), known(fit[i][tk_sx + 1]), known(fit[i][tk_sx + 2])};
            const P3 v = sub(t, s);
            const float r = norm(v), al = dot(v, a);
            o[8] = 1;
            o[9] = lg(r);
            o[10] = al / std::max(r, 1.0f);
            o[11] = lg(miss(r, al));
        }
    }
    for (size_t j = 0; j + 1 < values.end_piece.size(); j += 2) {
        const size_t i = values.end_piece[j];
        float* o = &out[i * kStartValues];
        const P3 a = sub(values.end_point[j], start[group[i]]), b = sub(values.end_point[j + 1], start[group[i]]);
        const float ra = norm(a), rb = norm(b), r = std::min(ra, rb), al = rb < ra ? dot(b, values.end_direction[j + 1]) : dot(a, values.end_direction[j]);
        o[2] = lg(r);
        o[3] = lg(std::max(ra, rb));
        o[4] = al / std::max(r, 1.0f);
        o[5] = lg(miss(r, al));
        o[6] = 1;
        o[7] = lg(r - nearest[i]);
    }
    return out;
}

FirstInput ParticleNet::first_input(const InterPieces::Pieces& pieces, const InterPieces::ParticleInput& values, const std::vector<FitRow>& fit,
                                    const std::vector<InterPieces::Parent>& parents, const std::vector<int>& group, const std::vector<P3>& start)
{
    const size_t n = pieces.pieces.size();
    if (values.pieces.size() != n || values.rows.size() != parents.size()) raise<ValueError>("ParticleNet: values of %d pieces and %d rows for %d and %d", values.pieces.size(), values.rows.size(), n, parents.size());
    FirstInput o;
    o.pieces = n;
    o.rows = parents.size();
    o.interactions = start.size();
    o.s = start_values(values, fit, group, start);
    for (size_t i = 0; i < n; ++i) {
        o.xn.insert(o.xn.end(), values.pieces[i].begin(), values.pieces[i].end());
        o.kind.push_back(pieces.pieces[i].kind);
        for (size_t k = 0; k < kFitValues; ++k) {
            if (is_start(k)) continue;
            const bool there = std::isfinite(fit[i][k]);
            const float v = there ? fit[i][k] : 0.0f;
            o.g.push_back(is_log(k) ? lg(v) : v);
            o.gk.push_back(there);
        }
    }
    for (size_t r = 0; r < parents.size(); ++r) {
        const auto& a = parents[r];
        if (a.piece < 0 || a.piece >= static_cast<int>(n) || a.parent >= static_cast<int>(n)) raise<ValueError>("ParticleNet: a row with a piece that is none");
        o.xe.insert(o.xe.end(), values.rows[r].begin(), values.rows[r].end());
        o.c.push_back(a.piece);
        o.p.push_back(a.parent >= 0 ? a.parent : static_cast<int64_t>(n) + 2 * group[a.piece] + (a.parent == InterPieces::Parent::kNone));
        o.ck.push_back(a.kind);
        o.rk.push_back(static_cast<float>(a.rank));
        o.ds.push_back(a.distance);
    }
    return o;
}
