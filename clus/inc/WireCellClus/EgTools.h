/** pr_ml doc 117: tools of the external graph builder (EgBuild.h): polylines, a k-d tree, shortest paths, connected parts.
 *
 * They follow numpy / scipy where the frozen Python builder uses these (117_results/flat_r10/make/flat_core.py, 5b07c6ca in
 * wcp-porting-validation, pr_ml/docs), with one rule of our own where scipy leaves a tie open: the lower point number wins.
 */
#ifndef WIRECELLCLUS_EGTOOLS_H
#define WIRECELLCLUS_EGTOOLS_H

#include <cmath>
#include <cstddef>
#include <limits>
#include <utility>
#include <vector>

namespace WireCell::Clus::Eg {

    struct Vec3 {
        double x{0}, y{0}, z{0};
    };
    inline Vec3 operator+(const Vec3& a, const Vec3& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
    inline Vec3 operator-(const Vec3& a, const Vec3& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
    inline Vec3 operator*(double s, const Vec3& a) { return {s * a.x, s * a.y, s * a.z}; }
    inline Vec3 operator/(const Vec3& a, double s) { return {a.x / s, a.y / s, a.z / s}; }
    inline bool operator==(const Vec3& a, const Vec3& b) { return a.x == b.x && a.y == b.y && a.z == b.z; }
    inline double dot(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
    inline double norm(const Vec3& a) { return std::sqrt(dot(a, a)); }
    inline double dist(const Vec3& a, const Vec3& b) { return norm(a - b); }

    /// How near two lengths have to be to count as equal, in mm (pr_ml doc 117, O803).  0 = the reference's rules: the last digit decides.
    /// The points of an image lie on a lattice, so equal lengths are common, and which of them comes out larger is an accident.  With a
    /// value above 0 such a tie goes to the lower number, and a length within it of a limit counts as inside the limit.
    /// Set for the time of one build, for the thread that does it.
    double tie();
    class Tie {
      public:
        explicit Tie(double mm);
        ~Tie();
        Tie(const Tie&) = delete;
        Tie& operator=(const Tie&) = delete;

      private:
        double m_before;
    };
    inline bool below(double a, double b) { return a < b - tie(); }
    inline bool above(double a, double b) { return a > b + tie(); }

    using Line = std::vector<Vec3>;
    constexpr double INF = std::numeric_limits<double>::infinity();

    /// arc length at every point; empty for an empty line
    std::vector<double> arc(const Line& p);
    /// the whole length (0 below two points)
    double length(const Line& p);
    /// points every `step` mm along the line and its last point; a last stretch under a quarter step is joined to the one before
    Line resample(const Line& p, double step);
    /// mean position in a window of `win` mm along the line; the two ends stay
    Line smooth(const Line& p, double win);
    /// the angle between two directions, degrees; 90 if one is zero (as the reference: the dot product is 0)
    double angle(const Vec3& u, const Vec3& v);
    /// v / |v|, zero for |v| <= 1e-9
    Vec3 unit(const Vec3& v);
    /// nearest point of a line to x
    struct Foot {
        double d{INF};
        Vec3 p;
        double s{0};      // arc length at p
        size_t edge{0};   // the lower edge at a tie
        double t{0};      // place on the edge, 0 to 1
    };
    Foot foot(const Line& p, const Vec3& x);

    /// Nearest neighbours in up to three dimensions.  Results do not depend on the tree: of two equally near points the lower number is
    /// taken, balls come in rising order.
    class Tree {
      public:
        Tree() = default;
        explicit Tree(const std::vector<Vec3>& points);
        bool empty() const { return m_p.empty(); }
        size_t size() const { return m_p.size(); }
        /// (distance, number) of the nearest point; (inf, 0) in an empty tree
        std::pair<double, size_t> nearest(const Vec3& x) const;
        /// min(bound, distance of the nearest point), without a search beyond the bound
        double nearest_within(const Vec3& x, double bound) const;
        /// numbers of the points within r (r included), rising
        std::vector<int> ball(const Vec3& x, double r) const;
        /// the same in no order, for who only counts them
        std::vector<int> ball_unsorted(const Vec3& x, double r) const { return within(x, r + tie()); }
        /// pairs i < j within r, sorted
        std::vector<std::pair<int, int>> pairs(double r) const;

      private:
        std::vector<int> within(const Vec3& x, double r) const;   // any order
        struct Node {
            int lo{0}, hi{0}, left{-1}, right{-1}, axis{0};
            double cut{0};
        };
        int build(int lo, int hi);
        std::vector<Vec3> m_p;
        std::vector<int> m_i;
        std::vector<Node> m_n;
    };

    /// distance of every point to a line, by the line's 1 mm samples (the reference's d_poly)
    std::vector<double> to_line(const std::vector<Vec3>& q, const Line& line);

    /// An undirected graph with weights.  An edge given more than once has the SUM of its weights, as scipy's csr_matrix makes it.
    class Links {
      public:
        Links() = default;
        Links(size_t n, const std::vector<int>& a, const std::vector<int>& b, const std::vector<double>& w);
        size_t size() const { return m_ptr.empty() ? 0 : m_ptr.size() - 1; }
        const std::vector<size_t>& ptr() const { return m_ptr; }
        const std::vector<int>& to() const { return m_to; }
        const std::vector<double>& w() const { return m_w; }
        std::vector<double>& w() { return m_w; }
        /// the part on the given nodes (rising numbers), renumbered 0, 1, ...
        Links part(const std::vector<int>& nodes) const;
        /// without every edge that touches a flagged node
        Links without(const std::vector<char>& flagged) const;

      private:
        std::vector<size_t> m_ptr;
        std::vector<int> m_to;
        std::vector<double> m_w;
    };

    /// numbers of the connected parts, in the order of their lowest node
    std::vector<int> components(const Links& g, int* count = nullptr);

    struct Routes {
        std::vector<double> d;    // inf where not reached
        std::vector<int> from;    // node before, -1 at a source or where not reached
    };
    /// shortest ways from the nearest of the sources; at equal length the node with the lower number is settled first
    Routes shortest(const Links& g, const std::vector<int>& sources);
    /// The same from a growing set of sources: d is always what shortest() gives for all sources added so far, and walk() goes the way that
    /// it gives.  The weights must be positive.
    class Reach {
      public:
        explicit Reach(Links g);
        void add(const std::vector<int>& sources);
        /// v and the nodes before it, back to the source
        std::vector<int> walk(int v) const;
        std::vector<double> d;

      private:
        Links m_g;
    };
    /// v and the nodes before it, back to the source
    std::vector<int> walk(const std::vector<int>& from, int v);

    /// numpy's quantile, linear interpolation; `v` need not be sorted
    double quantile(std::vector<double> v, double q);

    /// union-find with the reference's rules
    class Union {
      public:
        explicit Union(size_t n);
        int find(int a);
        void join(int a, int b) { m_par[find(a)] = find(b); }   // the root of b stays

      private:
        std::vector<int> m_par;
    };

}  // namespace WireCell::Clus::Eg

#endif
