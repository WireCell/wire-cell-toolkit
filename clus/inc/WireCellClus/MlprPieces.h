/** The pieces of the external graph network's points (pr_ml doc 109, port stage C, "gL100").

    Plain functions on arrays: no cluster, no file, no torch.  They follow the Python reference step by step,
    pr_ml/docs/109_results/d109_port_stages_ABC_r3.md sec 4.2 and 5 (with additions 1 to 3):
      88_results/scripts/d88_link.py       candidates()   near links
      88_results/scripts/d88_pairdec.py    p_cut(), far_links()
      88_results/scripts/d92_e1gap_probe_h.py   long_links(), mws_ta(), decode_all()

    All positions are in mm.  Everything is deterministic: points are named by their row, no pointer is ever compared.

    TWO ROUNDINGS ARE PART OF THE METHOD.
    - The numbers of the network are rounded to float16, and the class columns go from float64 to float16 in ONE step (half_bits(double)).
    - The raw positions are those of the reference's records, which store them as float32: round them to float
      and widen them again (as_recorded()) before they are given to near_links(), far_links() and long_links().
 */
#ifndef WIRECELLCLUS_MLPRPIECES_H
#define WIRECELLCLUS_MLPRPIECES_H

#include "WireCellClus/MlprInput.h"    // through_float

#include <array>
#include <cstdint>
#include <string>
#include <vector>

namespace WireCell::Clus::Mlpr {

    // ------------------------------------------------------------------ float16

    /// The IEEE float16 nearest to x, ties to even, straight from the 64 bits (numpy's float64 -> float16).  A float argument
    /// widens exactly, so it is rounded once as well.  Rounding a double to float first gives other answers near a tie.
    uint16_t half_bits(double x);

    /// The value of a float16.
    double half_value(uint16_t h);

    /// x rounded to float16, as a double.
    inline double as_half(double x) { return half_value(half_bits(x)); }

    // ------------------------------------------------------------------ after the network

    /// The 17 numbers of a point that the later steps read, as float16: the seven class shares (softmax, rounded, divided by
    /// weight^0.75 and by their sum), the embedding (8), the key-point score 1 / (1 + exp(-t0)) and the distance min(exp(t1) - 1, 40 mm) / 40.
    /// class_weights: from the network's training log, the first one replaced by 1.
    std::array<uint16_t, 17> point_columns(const float* logit7, const float* emb8, const float* term2,
                                           const std::array<double, 7>& class_weights);

    // ------------------------------------------------------------------ random numbers

    /// CRC-32 of the bytes of a text (zlib's; "123456789" gives 0xCBF43926).
    uint32_t text_seed(const std::string& text);

    /// numpy's default_rng(seed) for a seed of one 32-bit word: SeedSequence and PCG64 (XSL RR 128/64).
    class Draws {
      public:
        explicit Draws(uint32_t seed);
        /// The next 64-bit number.
        uint64_t raw();
        /// The next number in [0, 1).
        double unit() { return static_cast<double>(raw() >> 11) * 0x1.0p-53; }

      private:
        void step();
        uint64_t m_hi{0}, m_lo{0};        // the state
        uint64_t m_inc_hi{0}, m_inc_lo{0};
    };

    // ------------------------------------------------------------------ links

    using Point3 = std::array<double, 3>;

    /// Links between points i and j (rows), d apart in mm.
    struct Links {
        std::vector<int> i, j;
        std::vector<double> d;
        size_t size() const { return i.size(); }
        void add(int a, int b, double dist)
        {
            i.push_back(a);
            j.push_back(b);
            d.push_back(dist);
        }
    };

    /// A coordinate as the reference's records hold it: float32, widened again.
    inline double as_recorded(double mm) { return through_float(mm); }

    /// The class of a point: the largest of the seven float16 class columns, the first one at a tie.
    int class_of(const uint16_t* seven);
    /// The class group of a class (0 to 6): 0, 1, 2, 3, 3, 5, 6.
    int class_group(int cls);
    /// Does this class (shower, blip, Michel, delta: 3 to 6) take long links?
    inline bool takes_long_links(int cls) { return cls >= 3; }

    /// Near links: each point to its k nearest others closer than r (strictly, on squared distances): all first neighbours, points
    /// rising, then all second ones, and so on.  Links are directed, i -> j and j -> i both stand in the list.  The groups are not looked at.
    /// Among equally far points the search library's own order holds (Xin's O731).
    /// steady: among equally far points the one with the lowest row, and the point itself is left out, not the first answer.
    Links near_links(const std::vector<Point3>& x, int k, double r, bool steady = false);

    /// Far links: each point draws n_far numbers and picks members of its own box (side `box`, same group); pairs lo to hi mm
    /// apart are kept (both ends included), each once with i < j, sorted.  The draws are numpy's.
    Links far_links(const std::vector<Point3>& x, const std::vector<int64_t>& group, uint32_t seed,
                    int n_far = 8, double lo = 20.0, double hi = 50.0, double box = 100.0);

    /// Long links: per point with `takes` set, the first k points of its group (also with `takes` set) at rmin <= d < rmax among its q
    /// nearest such points; each pair once with i < j, sorted.
    Links long_links(const std::vector<Point3>& x, const std::vector<int64_t>& group, const std::vector<char>& takes,
                     double rmax = 100.0, int k = 8, int q = 32, double rmin = 10.0, bool steady = false);

    // ------------------------------------------------------------------ the pair network

    /// Three fully connected layers with the exact GELU between them, in double.  Weights row by row (outputs x inputs).
    class PairNet {
      public:
        struct Layer {
            int nout{0}, nin{0};
            std::vector<double> weight, bias;
        };
        PairNet() = default;
        /// Throws ValueError when the layers do not fit one another or 4 * dim + 3 inputs.
        PairNet(std::array<Layer, 3> layers, int dim);

        /// The probability that a piece boundary lies between i and j, for every link.  pp: n x dim pair vectors (values of float16);
        /// xnet: the network's centred positions in mm.
        std::vector<double> p_cut(const std::vector<double>& pp, const std::vector<Point3>& xnet, const Links& links) const;

        int dim() const { return m_dim; }

      private:
        std::array<Layer, 3> m_layers;
        int m_dim{0};
    };

    // ------------------------------------------------------------------ the watershed

    /// One link as the watershed takes it.
    struct Bond {
        int i, j;
        double weight;
        bool repulsive;
        int64_t place;    // in the unsorted list: near, long, far, those within their threshold only
    };

    /// The bonds in the watershed's order: strongest first; at equal weight attractive before repulsive, then the place in the list.
    std::vector<Bond> bonds(const Links& near, const std::vector<double>& p_near, const Links& lng, const std::vector<double>& p_long,
                            const Links& far, const std::vector<double>& p_far, double t_near = 0.7, double t_long = 0.5,
                            double t_far = 0.5);

    /// Mutex watershed over sorted bonds (Wolf et al., arXiv 1904.12654).  Returns a piece number per point, 0 upwards by first
    /// appearance.  Only the grouping has a meaning, not the numbers.
    std::vector<int> watershed(int n, const std::vector<Bond>& sorted);

    /// Far links like far_links(), the same number per point and just as random, but each draw depends on the seed and on places only: the boxes
    /// are fixed to the detector, and a point more or less changes the draws of the few points that would take it.
    Links steady_far_links(const std::vector<Point3>& x, const std::vector<int64_t>& group, uint32_t seed, int n_far = 8, double lo = 20.0,
                           double hi = 50.0, double box = 100.0);

    /// Rows in the order of their places: x, y, z in steps of 0.1 mm, so that the last digits have no effect.
    std::vector<int> order_of_places(const std::vector<Point3>& x);

    // ------------------------------------------------------------------ all of it

    struct PieceInput {
        std::vector<Point3> xraw;            // raw positions, as_recorded(), mm
        std::vector<Point3> xnet;            // the network's centred positions, mm
        std::vector<double> pp;              // n x dim pair vectors, values of float16
        std::vector<int> cls;                // class_of()
        std::vector<int> cluster;            // cluster number of the point tree
        uint32_t seed{0};
        // The pieces depend on where the points are, not on their order: the points are taken in the order of their places, of equally distant
        // neighbours the first ones in that order are taken, and the far links are steady_far_links().  Off: as the reference does it.
        bool steady{false};
    };
    struct PieceCounts {
        size_t near{0}, far{0}, lng{0}, bonds{0};
    };
    /// The pieces of one event's in-graph points, in the point order of the input.  The settings are those of S12 seed 2 and fixed on
    /// purpose: near links to 20 mm, long links to 100 mm, thresholds 0.7, 0.5, 0.5.
    std::vector<int> cut_pieces(const PieceInput& in, const PairNet& net, PieceCounts* counts = nullptr);

}  // namespace WireCell::Clus::Mlpr

#endif
