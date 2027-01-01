// See VertexFinder.h and docs/vertex_finder.md.  The networks were trained with the numbers of a Python program; the steps and the order of
// the sums are kept, except where neighbours of a point are added up (there the order is that of the points).
#include "WireCellClus/VertexFinder.h"
#include "WireCellClus/InterPieces.h"
#include "WireCellClus/SecondPass.h"    // axes_of
#include "WireCellUtil/Exceptions.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <numeric>

using namespace WireCell;
using namespace WireCell::Clus;
using namespace WireCell::Clus::VertexFinder;

namespace {
    constexpr double kInf = std::numeric_limits<double>::infinity();
    constexpr int kLevels = 7;                               // of both networks: a grid's size is a multiple of 2^6
    constexpr size_t kTracks = VertexTracks::kColumns;       // the last of a point's values
    constexpr double kFace = 3.0;                            // a cluster this near to a wall touches it
    constexpr double kSameCluster = 1.0, kLink = 3.0;        // a track point and an image point; track points without one
    constexpr size_t kFewPoints = 5;

    /// How the answers of a network are put together.
    struct Settings {
        double cell, bandwidth, apart;
        int rounds;
        size_t seeds, places, peaks, hot;
    };
    constexpr Settings kFirst{1.0, 1.0, 10.0, 15, 64, 4, 2, 4096}, kSecond{0.3, 0.4, 1.0, 20, 32, 3, 1, 2048};
    constexpr double kMayVote = 0.05, kHot = 0.02;
    constexpr size_t kVotes = 4096;
    constexpr size_t kBoxes = 4;                             // the second network's boxes
    constexpr double kBoxSide = 64.0, kUpstream = 0.25;      // the place lies a quarter of the box from its upstream face
    constexpr double kAround = 20.0;                         // the charge that gives the direction
    constexpr double kHotNear = 1.5, kPlaceWidth = 2.0;
    constexpr std::array<Point3, 4> kShifts{{{0, 0, 0}, {0.5, 0, 0}, {0, 0.5, 0}, {0, 0, 0.5}}};

    Point3 wide(const Point3f& p) { return {p[0], p[1], p[2]}; }
    Point3 minus(const Point3& a, const Point3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
    double dot(const Point3& a, const Point3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
    double square(const Point3& a, const Point3& b) { return dot(minus(a, b), minus(a, b)); }
    double distance(const Point3& a, const Point3& b) { return std::sqrt(square(a, b)); }
    template <typename P>
    bool finite(const P& p) { return std::isfinite(p[0]) && std::isfinite(p[1]) && std::isfinite(p[2]); }
    double chance(float x) { return 1 / (1 + std::exp(-x)); }    // in 32 bits

    /// A number as 16 bits hold it, ties to even.
    float half(float x)
    {
        if (x == 0) return x;
        const double step = std::ldexp(1.0, std::max(std::ilogb(x), -14) - 10);
        return static_cast<float>(std::nearbyint(x / step) * step);
    }

    /// All points within a distance, by cells of that size.
    class Near {
      public:
        Near(const std::vector<Point3>& points, double reach)
          : m_points(points)
          , m_reach(reach)
        {
            for (size_t i = 0; i < points.size(); ++i) m_order.emplace_back(cell(points[i]), i);
            std::sort(m_order.begin(), m_order.end());
        }
        /// f(row, square of the distance), for those at most the reach away
        template <typename F>
        void visit(const Point3& x, F&& f) const
        {
            const auto c = cell(x);
            for (int i = -1; i < 2; ++i) {
                for (int j = -1; j < 2; ++j) {
                    // the three cells along z stand one after the other
                    const Cell low{c[0] + i, c[1] + j, c[2] - 1}, high{c[0] + i, c[1] + j, c[2] + 2};
                    for (auto it = std::lower_bound(m_order.begin(), m_order.end(), std::make_pair(low, size_t{0})); it != m_order.end() && it->first < high; ++it) {
                        const double d = square(m_points[it->second], x);
                        if (d <= m_reach * m_reach) f(it->second, d);
                    }
                }
            }
        }

      private:
        using Cell = std::array<int64_t, 3>;
        const std::vector<Point3>& m_points;
        double m_reach;
        std::vector<std::pair<Cell, size_t>> m_order;
        Cell cell(const Point3& p) const
        {
            Cell c;
            for (int k = 0; k < 3; ++k) c[k] = static_cast<int64_t>(std::floor(p[k] / m_reach));
            return c;
        }
    };

    /// Number and moments of vectors; the spreads along the axes (squares, falling) and the long axis.
    struct Moments {
        double n{0};
        Point3 one{};
        std::array<double, 6> two{};    // xx yy zz xy xz yz
        void add(const Point3& d)
        {
            ++n;
            for (int k = 0; k < 3; ++k) {
                one[k] += d[k];
                two[k] += d[k] * d[k];
            }
            two[3] += d[0] * d[1];
            two[4] += d[0] * d[2];
            two[5] += d[1] * d[2];
        }
        std::pair<Point3, Point3> axes() const
        {
            const double m = std::max(n, 1.0);
            const Point3 c{one[0] / m, one[1] / m, one[2] / m};
            std::array<std::array<double, 3>, 3> a{};
            for (int k = 0; k < 3; ++k) a[k][k] = two[k] / m - c[k] * c[k];
            a[1][0] = a[0][1] = two[3] / m - c[0] * c[1];
            a[2][0] = a[0][2] = two[4] / m - c[0] * c[2];
            a[2][1] = a[1][2] = two[5] / m - c[1] * c[2];
            const auto r = SecondPass::axes_of(a);
            return {{std::max(r.value[2], 0.0), std::max(r.value[1], 0.0), std::max(r.value[0], 0.0)}, {r.vector[0][2], r.vector[1][2], r.vector[2][2]}};
        }
    };
    /// how much like a line, like a plane
    std::pair<double, double> line_plane(const Point3& s)
    {
        const double most = std::max(s[0], 1e-12);
        return {(s[0] - s[1]) / most, (s[1] - s[2]) / most};
    }

    /// Clusters numbered by size, the largest first; of equal ones the smaller old number first.
    std::vector<int64_t> by_size(const std::vector<int>& cluster, size_t& number)
    {
        std::map<int, size_t> count;
        for (int c : cluster) ++count[c];
        std::vector<std::pair<int, size_t>> order(count.begin(), count.end());
        std::stable_sort(order.begin(), order.end(), [](const auto& a, const auto& b) { return a.second > b.second; });
        std::map<int, int64_t> place;
        for (const auto& [c, n] : order) place.emplace(c, place.size());
        number = order.size();
        std::vector<int64_t> r;
        r.reserve(cluster.size());
        for (int c : cluster) r.push_back(place[c]);
        return r;
    }
    /// Points at most kLink apart belong together; numbered in the same way.
    std::vector<int64_t> linked(const std::vector<Point3>& points)
    {
        std::vector<int> root(points.size());
        std::iota(root.begin(), root.end(), 0);
        const std::function<int(int)> top = [&](int i) {
            while (root[i] != i) i = root[i] = root[root[i]];
            return i;
        };
        const Near near(points, kLink);
        for (size_t i = 0; i < points.size(); ++i) {
            near.visit(points[i], [&](size_t j, double) {
                const int a = top(i), b = top(j);
                root[std::max(a, b)] = std::min(a, b);
            });
        }
        for (size_t i = 0; i < points.size(); ++i) root[i] = top(i);
        size_t n = 0;
        return by_size(root, n);
    }

    using Values = std::vector<std::array<float, kPointValues>>;
    enum { LOG_Q, LOG_SIZE, COUNTS, CHARGES = COUNTS + 3, SHAPE = CHARGES + 3, DIRECTION = SHAPE + 5, PULL = DIRECTION + 6, FAR_PULL = PULL + 3, FAR_Q = FAR_PULL + 3, CLUSTER, WALLS = CLUSTER + 9, SIDE = WALLS + 4, TRACKS };
    static_assert(TRACKS + kTracks == kPointValues);

    void neighbourhood(const std::vector<Point3>& x, const std::vector<double>& q, Values& out)
    {
        constexpr std::array<double, 3> reach{0.5, 1, 3};
        const Near near(x, reach[2]);
        for (size_t i = 0; i < x.size(); ++i) {
            std::array<double, 3> n{}, charge{};
            std::array<Moments, 2> around;    // within 1 and 3 cm
            Point3 pull{};
            near.visit(x[i], [&](size_t j, double s) {
                const double d = std::sqrt(s);
                const Point3 v = minus(x[j], x[i]);
                for (int k = 0; k < 3; ++k) {
                    if (!(d <= reach[k])) continue;
                    ++n[k];
                    charge[k] += q[j];
                    if (k) around[k - 1].add(v);
                }
                for (int k = 0; k < 3; ++k) pull[k] += q[j] * v[k];
            });
            auto& o = out[i];
            for (int k = 0; k < 3; ++k) {
                o[COUNTS + k] = std::log1p(n[k]);
                o[CHARGES + k] = std::log1p(charge[k] / 1e4);
                o[PULL + k] = pull[k] / std::max(charge[2], 1e-9) / 3.0;
            }
            for (int k = 0; k < 2; ++k) {
                if (around[k].n < 3) continue;
                const auto [spread, axis] = around[k].axes();
                const auto [line, plane] = line_plane(spread);
                o[SHAPE + 2 * k] = line;
                o[SHAPE + 2 * k + 1] = plane;
                if (k == 0) continue;
                o[SHAPE + 4] = std::sqrt(spread[0] + spread[1] + spread[2]) / reach[2];
                const std::array<double, 6> both{axis[0] * axis[0], axis[1] * axis[1], axis[2] * axis[2], axis[0] * axis[1], axis[0] * axis[2], axis[1] * axis[2]};
                std::copy(both.begin(), both.end(), o.begin() + DIRECTION);
            }
        }
    }

    /// The charge within 10 cm and where it pulls, from cells of 1 cm.
    void far_pull(const std::vector<Point3>& x, const std::vector<double>& q, Values& out)
    {
        constexpr double reach = 10;
        std::map<std::array<int64_t, 3>, size_t> cells;
        std::vector<std::array<int64_t, 3>> key(x.size());
        for (size_t i = 0; i < x.size(); ++i) {
            for (int k = 0; k < 3; ++k) key[i][k] = static_cast<int64_t>(std::floor(x[i][k]));
            cells.emplace(key[i], 0);
        }
        size_t n = 0;
        for (auto& c : cells) c.second = n++;
        std::vector<size_t> of(x.size());
        std::vector<double> charge(n, 0), count(n, 0);
        std::vector<Point3> centre(n, Point3{0, 0, 0}), plain(n, Point3{0, 0, 0});
        for (size_t i = 0; i < x.size(); ++i) {
            const size_t c = of[i] = cells[key[i]];
            charge[c] += q[i];
            ++count[c];
            for (int k = 0; k < 3; ++k) {
                centre[c][k] += q[i] * x[i][k];
                plain[c][k] += x[i][k];
            }
        }
        for (size_t c = 0; c < n; ++c) {
            for (int k = 0; k < 3; ++k) centre[c][k] = charge[c] > 0 ? centre[c][k] / std::max(charge[c], 1e-9) : plain[c][k] / count[c];
        }
        std::vector<double> sum(n, 0);
        std::vector<Point3> pull(n, Point3{0, 0, 0});
        const Near near(centre, reach);
        for (size_t c = 0; c < n; ++c) {
            near.visit(centre[c], [&](size_t j, double) {
                sum[c] += charge[j];
                for (int k = 0; k < 3; ++k) pull[c][k] += charge[j] * (centre[j][k] - centre[c][k]);
            });
            for (double& v : pull[c]) v = v / std::max(sum[c], 1e-9) / reach;
        }
        for (size_t i = 0; i < x.size(); ++i) {
            for (int k = 0; k < 3; ++k) out[i][FAR_PULL + k] = pull[of[i]][k] + (centre[of[i]][k] - x[i][k]) / reach;
            out[i][FAR_Q] = std::log1p(sum[of[i]] / 1e5);
        }
    }

    /// Size, charge, form of the clusters and where a point lies in its own.  Gives the number of clusters.
    size_t clusters(const Detector& d, const std::vector<Point3>& x, const std::vector<double>& q, const std::vector<int64_t>& cluster, Values& out)
    {
        std::map<int64_t, size_t> place;
        for (int64_t c : cluster) place.emplace(c, 0);
        size_t n = 0;
        for (auto& p : place) p.second = n++;
        struct One {
            double size{0}, charge{0}, low{kInf}, high{-kInf}, line{0}, faces{0}, rank{0};
            Point3 centre{}, spread{}, axis{}, from{kInf, kInf, kInf}, to{-kInf, -kInf, -kInf};
            Moments moments;
        };
        std::vector<One> all(n);
        std::vector<size_t> of(x.size());
        for (size_t i = 0; i < x.size(); ++i) {
            auto& c = all[of[i] = place[cluster[i]]];
            ++c.size;
            c.charge += q[i];
            for (int k = 0; k < 3; ++k) {
                c.centre[k] += x[i][k];
                c.from[k] = std::min(c.from[k], x[i][k]);
                c.to[k] = std::max(c.to[k], x[i][k]);
            }
        }
        for (auto& c : all) {
            for (double& v : c.centre) v /= c.size;
        }
        for (size_t i = 0; i < x.size(); ++i) all[of[i]].moments.add(minus(x[i], all[of[i]].centre));
        const double side = std::max(std::abs(d.anode), std::abs(d.cathode));
        const Point3 low{-side, -d.y, d.z[0]}, high{side, d.y, d.z[1]};
        for (auto& c : all) {
            std::tie(c.spread, c.axis) = c.moments.axes();
            c.line = line_plane(c.spread).first;
            if (c.axis[2] < 0) c.axis = {-c.axis[0], -c.axis[1], -c.axis[2]};
            for (int k = 0; k < 3; ++k) c.faces += (c.from[k] < low[k] + kFace) + (c.to[k] > high[k] - kFace);
        }
        std::vector<double> along(x.size());
        for (size_t i = 0; i < x.size(); ++i) {
            auto& c = all[of[i]];
            along[i] = dot(minus(x[i], c.centre), c.axis);
            c.low = std::min(c.low, along[i]);
            c.high = std::max(c.high, along[i]);
        }
        std::vector<size_t> order(n);
        std::iota(order.begin(), order.end(), 0);
        std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return all[a].charge > all[b].charge; });
        for (size_t i = 0; i < n; ++i) all[order[i]].rank = i;
        for (size_t i = 0; i < x.size(); ++i) {
            const auto& c = all[of[i]];
            const double length = c.high - c.low;
            out[i][LOG_SIZE] = std::log1p(c.size);
            const std::array<double, 9> v{std::log1p(c.size), std::log1p(c.charge / 1e4), std::log1p(length), std::log1p(2 * std::sqrt(c.spread[1])), std::log1p(2 * std::sqrt(c.spread[2])), c.line, c.faces, (along[i] - c.low) / std::max(length, 1e-6), std::log1p(c.rank)};
            std::copy(v.begin(), v.end(), out[i].begin() + CLUSTER);
        }
        return n;
    }

    /// Distances to anode, cathode and the nearer walls in y and z, and on which side the anode lies.
    void walls(const Detector& d, const Point3& p, std::array<float, kPointValues>& out)
    {
        const double x = d.two_drifts ? std::abs(p[0]) : p[0], s = d.cathode > d.anode ? 1 : -1;
        const std::array<double, 4> w{(x - d.anode) * s, (d.cathode - x) * s, d.y - std::abs(p[1]), std::min(p[2] - d.z[0], d.z[1] - p[2])};
        for (int k = 0; k < 4; ++k) out[WALLS + k] = std::log1p(static_cast<double>(static_cast<float>(std::max(w[k], 0.0))));
        out[SIDE] = !d.two_drifts ? 1 : p[0] == 0 ? 0 : (p[0] > 0 ? -s : s);
    }

    // ---- cells

    struct Grid {
        double cell;
        Point3 origin;
        std::array<int64_t, 3> shape;
    };
    Grid grid(const Point3& low, const Point3& high, double cell, const Point3& shift)
    {
        constexpr int64_t m = 1 << (kLevels - 1);
        Grid g{cell, {}, {}};
        for (int k = 0; k < 3; ++k) {
            g.origin[k] = low[k] - shift[k] * cell;
            const auto n = static_cast<int64_t>(std::ceil((high[k] - g.origin[k]) / cell) + 1);
            g.shape[k] = (n + m - 1) / m * m;
        }
        return g;
    }

    /// The cells of a grid that hold a point, for those of `rows`.  hot, place: only for the second network.
    struct Hint {
        const InterPieces::Tree* hot{nullptr};
        const std::vector<float>* hot_start{nullptr};
        Point3 place{};
    };
    Sample sample(const Event& event, const std::vector<Point3>& x, const std::vector<size_t>& rows, const Values& values, const Grid& g, bool all_inside, const Hint* hint)
    {
        Sample s;
        s.shape = g.shape;
        s.summary = event.summary;
        s.ncell_values = kPointValues + 5 + (hint ? 2 : 0);
        struct One {
            std::array<int64_t, 3> cell;
            size_t row;
        };
        std::vector<One> p;
        for (size_t i : rows) {
            One o{{}, i};
            bool inside = true;
            for (int k = 0; k < 3; ++k) {
                o.cell[k] = static_cast<int64_t>(std::floor((x[i][k] - g.origin[k]) / g.cell));
                inside &= o.cell[k] >= 0 && o.cell[k] < g.shape[k];
            }
            if (inside) p.push_back(o);
            else if (all_inside) raise<ValueError>("VertexFinder: a point outside the detector's box");
        }
        if (p.empty()) raise<ValueError>("VertexFinder: no point on the grid");
        std::vector<size_t> order(p.size());
        std::iota(order.begin(), order.end(), 0);
        std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return p[a].cell < p[b].cell; });
        s.point_cell.resize(p.size());
        for (size_t at = 0; at < order.size();) {
            const auto cell = p[order[at]].cell;
            Point3 centre{};
            std::array<double, kPointValues> mean{};
            double charge = 0, n = 0;
            size_t most = order[at];
            for (; at < order.size() && p[order[at]].cell == cell; ++at) {
                const size_t i = p[order[at]].row;
                s.point_cell[order[at]] = s.cells.size();
                for (int k = 0; k < 3; ++k) centre[k] += x[i][k];
                for (size_t k = 0; k < kPointValues; ++k) mean[k] += values[i][k];
                charge += std::max(event.charge[i], 0.0f);
                ++n;
                if (event.charge[i] > event.charge[p[most].row]) most = order[at];
            }
            for (double& v : centre) v /= n;
            for (double v : mean) s.cell_values.push_back(v / n);
            s.cell_values.push_back(std::log1p(charge / 1e4));
            s.cell_values.push_back(std::log1p(n));
            for (int k = 0; k < 3; ++k) s.cell_values.push_back((centre[k] - (g.origin[k] + (cell[k] + 0.5) * g.cell)) / g.cell);
            if (hint) {
                float hot = 0;
                if (hint->hot && hint->hot->size()) {
                    const auto [j, d] = hint->hot->nearer(centre, kHotNear);
                    if (j < hint->hot->size()) hot = (*hint->hot_start)[j];
                }
                s.cell_values.push_back(hot);
                s.cell_values.push_back(std::exp(-0.5 * square(centre, hint->place) / (kPlaceWidth * kPlaceWidth)));
            }
            s.cells.push_back(cell);
            s.cell_cluster.push_back(event.cluster[p[most].row]);
            s.centres.push_back({static_cast<float>(centre[0]), static_cast<float>(centre[1]), static_cast<float>(centre[2])});
        }
        for (const auto& o : p) {
            s.point_values.insert(s.point_values.end(), values[o.row].begin(), values[o.row].end());
            for (int k = 0; k < 3; ++k) s.point_values.push_back((x[o.row][k] - (g.origin[k] + (o.cell[k] + 0.5) * g.cell)) / g.cell);
        }
        return s;
    }
    void same_shape(std::vector<Sample>& samples)
    {
        std::array<int64_t, 3> most{};
        for (const auto& s : samples) {
            for (int k = 0; k < 3; ++k) most[k] = std::max(most[k], s.shape[k]);
        }
        for (auto& s : samples) s.shape = most;
    }

    // ---- answers

    /// Rows by falling score, each at least `apart` from those before it, at most `most` of them.
    std::vector<size_t> spaced(const std::vector<Point3>& x, const std::vector<double>& score, double apart, size_t most)
    {
        std::vector<size_t> order(x.size()), keep;
        std::iota(order.begin(), order.end(), 0);
        std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return score[a] > score[b]; });
        for (size_t i : order) {
            if (keep.size() >= most) break;
            if (std::none_of(keep.begin(), keep.end(), [&](size_t j) { return distance(x[j], x[i]) < apart; })) keep.push_back(i);
        }
        return keep;
    }

    struct Pool {
        std::vector<Point3> votes, cells;    // cells: those of the first sample
        std::vector<double> weight, votes_start, start, any;
        std::map<int64_t, double> cluster;
        double event{0};
    };
    /// mirrored: the sample's y is turned round.
    Pool pool(const Sample* samples, const Answer* answers, size_t n, const std::function<bool(size_t)>& mirrored)
    {
        Pool r;
        std::map<int64_t, std::pair<double, int>> cluster;
        for (size_t v = 0; v < n; ++v) {
            const auto& s = samples[v];
            const auto& a = answers[v];
            const size_t m = s.cells.size();
            if (a.start.size() != m || a.any.size() != m || a.offset.size() != 3 * m || a.cluster.size() != a.cluster_start.size()) raise<ValueError>("VertexFinder: an answer of another size");
            for (const auto* x : {&a.start, &a.any, &a.offset, &a.cluster_start}) {
                for (float y : *x) {
                    if (!std::isfinite(y)) raise<ValueError>("VertexFinder: an answer that is not finite");
                }
            }
            if (!std::isfinite(a.event)) raise<ValueError>("VertexFinder: an answer that is not finite");
            const double turn = mirrored(v) ? -1 : 1;
            std::vector<Point3> cells(m);
            std::vector<double> start(m), any(m);
            std::vector<size_t> voters;
            for (size_t i = 0; i < m; ++i) {
                cells[i] = wide(s.centres[i]);
                start[i] = chance(a.start[i]);
                any[i] = chance(a.any[i]);
                if (any[i] >= kMayVote) voters.push_back(i);
            }
            if (voters.size() > kVotes) {
                std::stable_sort(voters.begin(), voters.end(), [&](size_t i, size_t j) { return any[i] > any[j]; });
                voters.resize(kVotes);
            }
            for (size_t i : voters) {
                Point3 p;
                for (int k = 0; k < 3; ++k) p[k] = cells[i][k] + a.offset[3 * i + k];
                p[1] *= turn;
                r.votes.push_back(p);
                r.weight.push_back(any[i] / n);
                r.votes_start.push_back(start[i]);
            }
            for (auto& c : cells) c[1] *= turn;
            if (v == 0) {
                r.cells = cells;
                r.start = start;
                r.any = any;
            }
            else {    // at the cells of the first sample: the nearest cell
                const auto close = [](const Point3& x, const Point3& y) {
                    for (int k = 0; k < 3; ++k) {
                        if (!(std::abs(x[k] - y[k]) <= 1e-8 + 1e-5 * std::abs(y[k]))) return false;
                    }
                    return true;
                };
                const bool same = cells.size() == r.cells.size() && std::equal(cells.begin(), cells.end(), r.cells.begin(), close);
                const InterPieces::Tree tree(cells);
                for (size_t i = 0; i < r.cells.size(); ++i) {
                    const size_t j = same ? i : tree.nearest(r.cells[i]).first;
                    r.start[i] += start[j];
                    r.any[i] += any[j];
                }
            }
            for (size_t i = 0; i < a.cluster.size(); ++i) {
                auto& c = cluster[a.cluster[i]];
                c.first += chance(a.cluster_start[i]);
                ++c.second;
            }
            r.event += chance(a.event);
        }
        for (size_t i = 0; i < r.cells.size(); ++i) {
            r.start[i] /= n;
            r.any[i] /= n;
        }
        for (const auto& [c, p] : cluster) r.cluster[c] = p.first / p.second;
        r.event /= n;
        return r;
    }

    std::vector<Place> find_places(const Pool& p, const Settings& o)
    {
        std::vector<Place> out;
        if (!p.votes.empty()) {
            std::vector<Point3> x;
            for (size_t i : spaced(p.votes, p.weight, std::max(o.bandwidth, 0.5), o.seeds)) x.push_back(p.votes[i]);
            const double reach = 3 * o.bandwidth;
            for (int round = 0; round < o.rounds; ++round) {    // mean shift
                double moved = 0;
                for (auto& at : x) {
                    double sum = 0;
                    Point3 to{};
                    for (size_t i = 0; i < p.votes.size(); ++i) {
                        const double d = square(p.votes[i], at);
                        if (!(d <= reach * reach)) continue;
                        const double w = p.weight[i] * std::exp(-0.5 * d / (o.bandwidth * o.bandwidth));
                        sum += w;
                        for (int k = 0; k < 3; ++k) to[k] += w * p.votes[i][k];
                    }
                    if (!(sum > 0)) continue;
                    for (double& v : to) v /= sum;
                    moved = std::max(moved, distance(to, at));
                    at = to;
                }
                if (moved < 1e-4) break;
            }
            double all = 0;
            for (size_t i = 0; i < p.votes.size(); ++i) all += p.weight[i] * p.votes_start[i];
            std::vector<double> score(x.size(), 0);
            for (size_t j = 0; j < x.size(); ++j) {
                for (size_t i = 0; i < p.votes.size(); ++i) {
                    if (square(p.votes[i], x[j]) <= 1) score[j] += p.weight[i] * p.votes_start[i];
                }
                score[j] /= std::max(all, 1e-12);
            }
            for (size_t j : spaced(x, score, o.apart, o.places)) out.push_back({x[j], score[j], true});
        }
        for (size_t i : spaced(p.cells, p.start, std::max(o.apart, 1.0), o.peaks)) out.push_back({p.cells[i], p.start[i], false});
        return out;
    }

    bool inside(const Point3& p, const Point3& low, const Point3& high)
    {
        for (int k = 0; k < 3; ++k) {
            if (!(p[k] >= low[k] && p[k] < high[k])) return false;
        }
        return true;
    }
    /// A box whose place lies upstream of the charge around it.
    Box box_at(const Point3& at, const Event& event, const std::vector<Point3>& x, const std::map<int64_t, double>& cluster)
    {
        Box b{at, {}, {}};
        Point3 centre = at;
        std::vector<size_t> rows;
        std::vector<double> w;
        double sum = 0;
        size_t charged = 0;
        for (size_t i = 0; i < x.size(); ++i) {
            if (!(square(x[i], at) <= kAround * kAround)) continue;
            double v = std::max(static_cast<double>(event.charge[i]), 0.0);
            if (!cluster.empty()) {
                const auto it = cluster.find(event.cluster[i]);
                v *= it == cluster.end() ? 0 : it->second;
            }
            rows.push_back(i);
            w.push_back(v);
            sum += v;
            charged += v > 0;
        }
        if (charged >= 3) {
            Point3 mean{};
            for (size_t i = 0; i < rows.size(); ++i) {
                for (int k = 0; k < 3; ++k) mean[k] += w[i] * x[rows[i]][k];
            }
            for (double& v : mean) v /= sum;
            std::array<std::array<double, 3>, 3> spread{};
            for (size_t i = 0; i < rows.size(); ++i) {
                const Point3 d = minus(x[rows[i]], mean);
                for (int j = 0; j < 3; ++j) {
                    for (int k = 0; k < 3; ++k) spread[j][k] += w[i] * d[j] * d[k];
                }
            }
            for (auto& r : spread) {
                for (double& v : r) v /= sum;
            }
            const auto axes = SecondPass::axes_of(spread);
            Point3 axis{axes.vector[0][2], axes.vector[1][2], axes.vector[2][2]};
            double s = 0;
            for (size_t i = 0; i < rows.size(); ++i) s += w[i] * dot(minus(x[rows[i]], at), axis);
            for (int k = 0; k < 3; ++k) centre[k] = at[k] + (s < 0 ? -axis[k] : axis[k]) * kBoxSide * (0.5 - kUpstream);
        }
        for (int k = 0; k < 3; ++k) {
            b.low[k] = centre[k] - kBoxSide / 2;
            b.high[k] = centre[k] + kBoxSide / 2;
        }
        return b;
    }
    std::vector<size_t> rows_inside(const std::vector<Point3>& x, const Point3& low, const Point3& high)
    {
        std::vector<size_t> r;
        for (size_t i = 0; i < x.size(); ++i) {
            if (inside(x[i], low, high)) r.push_back(i);
        }
        return r;
    }
    std::vector<Point3> wide(const std::vector<Point3f>& p)
    {
        std::vector<Point3> r;
        r.reserve(p.size());
        for (const auto& x : p) r.push_back(wide(x));
        return r;
    }
}  // namespace

Detector VertexFinder::detector(const std::string& name)
{
    // walls where the image points of the training events end; x from the detectors' configurations
    if (name == "sbnd") return {0, true, 201.2, 0, 200, {0, 501}, {-205, -205, -5}, {205, 205, 505}, 0.28822};
    if (name == "fdhd") return {1, true, 3.95, 362.92, 600.1, {0.5, 1392.2}, {-362.92 - 5, -600.1 - 5, 0.5 - 5}, {362.92 + 5, 600.1 + 5, 1392.2 + 5}, 0.30494};
    if (name == "fdvd") return {2, false, 323.43, -325, 673.1, {1, 2091.5}, {-325. - 5, -673.1 - 5, 1. - 5}, {325. + 5, 673.1 + 5, 2091.5 + 5}, 0.5344};
    raise<ValueError>("VertexFinder: no numbers for the detector '%s'", name);
    return {};
}

Event VertexFinder::make_event(const Detector& d, const std::vector<Point3f>& image, const std::vector<float>& image_charge, const std::vector<int>& image_cluster, const VertexTracks::Cloud& cloud, const std::vector<VertexTracks::Row>& tracks)
{
    const size_t ni = image.size(), nc = cloud.points.size(), n = ni + nc;
    if (image_charge.size() != ni || image_cluster.size() != ni || cloud.q.size() != nc || tracks.size() != n) raise<ValueError>("VertexFinder: numbers of points that do not fit together");
    if (d.number < 0 || d.number >= int(kDetectors)) raise<ValueError>("VertexFinder: detector number %d", d.number);
    if (n < kFewPoints) raise<ValueError>("VertexFinder: %d points are too few", n);
    Event e;
    e.points = image;
    e.points.insert(e.points.end(), cloud.points.begin(), cloud.points.end());
    e.charge = image_charge;
    for (float q : cloud.q) {
        const auto charge = static_cast<float>(std::max((static_cast<double>(q) + 1000.0) / static_cast<double>(0.1f), 0.0));
        e.charge.push_back(ni ? static_cast<float>(charge * static_cast<float>(d.charge_ratio)) : charge);
    }
    for (size_t i = 0; i < n; ++i) {
        if (!finite(e.points[i]) || !std::isfinite(e.charge[i])) raise<ValueError>("VertexFinder: a point that is not finite");
        for (float v : tracks[i]) {
            if (!std::isfinite(v)) raise<ValueError>("VertexFinder: a track number that is not finite");
        }
    }
    const auto x = wide(e.points);

    // a track point belongs to the cluster of the image point next to it; the others are linked among themselves
    size_t number = 0;
    e.cluster = by_size(image_cluster, number);
    {
        const InterPieces::Tree tree({x.begin(), x.begin() + ni});
        std::vector<Point3> alone;
        std::vector<size_t> row;
        for (size_t i = ni; i < n; ++i) {
            const auto [j, dist] = tree.nearest(x[i]);
            const bool has = ni && dist <= kSameCluster;
            e.cluster.push_back(has ? e.cluster[j] : -1);
            if (has) continue;
            alone.push_back(x[i]);
            row.push_back(i);
        }
        const auto c = linked(alone);
        for (size_t i = 0; i < row.size(); ++i) e.cluster[row[i]] = number + c[i];
    }

    std::vector<double> q(n);
    double all = 0;
    for (size_t i = 0; i < n; ++i) all += q[i] = std::max(static_cast<double>(e.charge[i]), 0.0);
    e.values.assign(n, {});
    neighbourhood(x, q, e.values);
    far_pull(x, q, e.values);
    number = clusters(d, x, q, e.cluster, e.values);
    for (size_t i = 0; i < n; ++i) {
        auto& v = e.values[i];
        v[LOG_Q] = std::log1p(q[i] / 1000);
        walls(d, x[i], v);
        std::copy(tracks[i].begin(), tracks[i].end(), v.begin() + TRACKS);
        for (float& y : v) y = half(y);
    }
    // of the event's numbers only these are left; the others stand at "absent"
    e.summary[0] = std::log1p(static_cast<double>(n));
    e.summary[7] = 1;
    e.summary[9] = std::log1p(all / 1e5);
    e.summary[12] = std::log1p(static_cast<float>(number));
    e.summary[13 + d.number] = 1;
    return e;
}

std::vector<Sample> VertexFinder::first_samples(const Detector& d, const Event& event)
{
    const auto x = wide(event.points);
    std::vector<size_t> rows(x.size());
    std::iota(rows.begin(), rows.end(), 0);
    std::vector<Sample> out;
    for (const auto& shift : kShifts) out.push_back(sample(event, x, rows, event.values, grid(d.grid_low, d.grid_high, kFirst.cell, shift), true, nullptr));
    same_shape(out);
    return out;
}

First VertexFinder::first_places(const std::vector<Sample>& samples, const std::vector<Answer>& answers)
{
    if (samples.empty() || samples.size() != answers.size()) raise<ValueError>("VertexFinder: %d samples, %d answers", samples.size(), answers.size());
    const auto p = pool(samples.data(), answers.data(), samples.size(), [](size_t) { return false; });
    First r;
    r.places = find_places(p, kFirst);
    r.cluster = p.cluster;
    std::vector<size_t> hot;
    for (size_t i = 0; i < p.cells.size(); ++i) {
        if (std::max(p.start[i], p.any[i]) >= kHot) hot.push_back(i);
    }
    if (hot.size() > kFirst.hot) {
        std::stable_sort(hot.begin(), hot.end(), [&](size_t a, size_t b) { return p.start[a] > p.start[b]; });
        hot.resize(kFirst.hot);
    }
    for (size_t i : hot) {
        r.hot.push_back({static_cast<float>(p.cells[i][0]), static_cast<float>(p.cells[i][1]), static_cast<float>(p.cells[i][2])});
        r.hot_start.push_back(p.start[i]);
    }
    return r;
}

Second VertexFinder::second_samples(const Event& event, const First& first)
{
    const auto x = wide(event.points);
    if (x.empty() || event.charge.size() != x.size() || event.cluster.size() != x.size() || event.values.size() != x.size()) raise<ValueError>("VertexFinder: an event that does not fit together");
    // voted places first, then single cells that are not next to one of them
    std::vector<Point3> at;
    for (const bool voted : {true, false}) {
        for (const auto& p : first.places) {
            if (p.voted != voted || at.size() >= kBoxes) continue;
            if (voted || std::none_of(at.begin(), at.end(), [&](const Point3& a) { return !(distance(a, p.at) > 1); })) at.push_back(p.at);
        }
    }
    // the event mirrored in y: the places, and the values that change their sign
    auto turned = x;
    auto values = event.values;
    for (auto& p : turned) p[1] = -p[1];
    for (auto& v : values) {
        for (int k : {DIRECTION + 3, DIRECTION + 5, PULL + 1, FAR_PULL + 1}) v[k] = -v[k];
    }
    auto hot = wide(first.hot);
    const InterPieces::Tree hot_tree(hot);
    for (auto& p : hot) p[1] = -p[1];
    const InterPieces::Tree turned_tree(hot);

    Second r;
    for (const auto& p : at) {
        auto box = box_at(p, event, x, first.cluster);
        if (rows_inside(x, box.low, box.high).size() < 3) {    // a place in the empty: the nearest point
            size_t j = 0;
            for (size_t i = 1; i < x.size(); ++i) {
                if (square(x[i], p) < square(x[j], p)) j = i;
            }
            box = box_at(x[j], event, x, first.cluster);
        }
        if (rows_inside(x, box.low, box.high).size() < 3) continue;
        r.boxes.push_back(box);
        for (const bool mirrored : {false, true}) {
            Point3 low = box.low, high = box.high;
            Hint hint{mirrored ? &turned_tree : &hot_tree, &first.hot_start, box.at};
            if (mirrored) {
                low[1] = -box.high[1];
                high[1] = -box.low[1];
                hint.place[1] = -box.at[1];
            }
            const auto& points = mirrored ? turned : x;
            const auto rows = rows_inside(points, low, high);
            for (const auto& shift : kShifts) r.samples.push_back(sample(event, points, rows, mirrored ? values : event.values, grid(low, high, kSecond.cell, shift), false, &hint));
        }
    }
    same_shape(r.samples);
    return r;
}

std::vector<Place> VertexFinder::second_places(const Second& second, const std::vector<Answer>& answers)
{
    if (second.samples.size() != answers.size() || second.samples.size() != second.boxes.size() * kSamplesPerBox) raise<ValueError>("VertexFinder: %d samples, %d answers", second.samples.size(), answers.size());
    std::vector<Place> out;
    for (size_t b = 0; b < second.boxes.size(); ++b) {
        const size_t at = b * kSamplesPerBox;
        const auto p = pool(&second.samples[at], &answers[at], kSamplesPerBox, [](size_t v) { return v >= kSamplesPerBox / 2; });
        for (auto place : find_places(p, kSecond)) {
            place.score *= p.event;    // and the start lies in this box at all
            out.push_back(place);
        }
    }
    std::stable_sort(out.begin(), out.end(), [](const Place& a, const Place& b) { return a.voted != b.voted ? a.voted : a.score > b.score; });
    return out;
}
