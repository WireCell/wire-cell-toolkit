/** Pieces of an event, and the numbers on pieces and links, for the network that groups them into interactions (pr_ml doc 121, doc 123, O1116).
 *
 * After the track fit every image point is put into one piece: a line of the graph within one drift volume, with the clumps that touch it,
 * or a clump of its own.  The network then reads 36 numbers per piece and 28 per link and says which links stay inside one interaction.
 *
 * The networks were trained with the numbers of Python programs (d122_pieces_r1.py, d121_realpack_r5.py).  This is the same calculation,
 * also in its oddities.  One of them decides the result: a point often has two nearest neighbours at exactly the same distance (lines that
 * meet share a point, image points stand on a lattice), and then the order of scipy's search tree decides.  Tree repeats it.
 *
 * All lengths in mm, charge in electrons.  Points and graph stand in the same frame; "raw" x is the one before any time is known.
 *
 * Pure functions, no toolkit configuration.
 */
#ifndef WIRECELLCLUS_INTERPIECES_H
#define WIRECELLCLUS_INTERPIECES_H

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace WireCell::Clus::InterPieces {

    using Point3 = std::array<double, 3>;

    /// The nearest neighbour with the choice that scipy.spatial.cKDTree (1.14, default settings) makes among places at equal distance.
    /// It rests on the order that GNU's std::nth_element leaves behind; the standard does not fix that order.
    class Tree {
      public:
        explicit Tree(std::vector<Point3> points);
        /// Row and distance; row = number of points when there is none.  With a bound: only places nearer than that, otherwise none and
        /// the bound; the choice among places at equal distance is then the same.
        std::pair<size_t, double> nearest(const Point3& x) const;
        std::pair<size_t, double> nearer(const Point3& x, double bound) const;
        /// The k nearest, nearest first, as cKDTree.query(x, k) gives them: which of several places at equal distance stands at the
        /// last rank, and in which order equal ones come, too.  Fewer places than k: row = number of points and an infinite distance.
        std::vector<std::pair<size_t, double>> nearest(const Point3& x, size_t k) const;
        /// Is there a place at most r away?
        bool any_within(const Point3& x, double r) const;
        size_t size() const { return m_points.size(); }

      private:
        struct Node {
            int axis{-1};    ///< -1: a leaf
            double split{0};
            size_t begin{0}, end{0};
            int less{-1}, more{-1};
        };
        std::vector<Point3> m_points;
        std::vector<size_t> m_order;
        std::vector<Node> m_nodes;
        Point3 m_low{}, m_high{};
        int build(size_t begin, size_t end);
        std::pair<size_t, double> search(const Point3& x, double best) const;    ///< best: square of the bound; gives the square
    };

    struct Volume {
        double anode_x{0}, cathode_x{0};
        double drift_sign{1};    ///< +1: the cathode lies at larger x than the anode, -1: at smaller x
    };
    struct Geometry {
        std::vector<Volume> volumes;
        std::optional<double> past_cathode;    ///< longest drift beyond the cathode inside the readout window, where there is such an end
    };

    struct Image {
        std::vector<Point3> points;    ///< raw x, y, z
        std::vector<double> x;         ///< x in the frame of the graph
        std::vector<double> q;         ///< not below 0
        std::vector<int> volume;       ///< row of Geometry::volumes
    };

    /// The particle graph of the event, in its own frame.
    struct Line {
        int id{0};
        bool track{true};           ///< else: a line in a shower
        std::array<int, 2> ends;    ///< numbers of the vertices at the first and last point
        std::vector<Point3> points;
    };
    struct Trunk {
        int id{0};
        std::vector<int> lines;
        Point3 start{}, axis{};
        bool found{false};
        double length{0}, to_core{0};
    };
    struct Body {
        int id{0};
        std::vector<int> lines;
        Point3 start{}, axis{};
        int trunk{-1};
        double length{0}, width{0};
    };
    struct Graph {
        std::vector<Line> lines;
        std::vector<Point3> clumps;    ///< the points of all clumps, one clump after the other
        std::vector<Trunk> trunks;
        std::vector<Body> bodies;
    };

    enum Kind { kTrack = 0, kShower = 1, kClump = 2 };

    struct Piece {
        int kind{kClump};                 ///< of its line, if it has one
        int volume{0};
        int line{-1};                     ///< Line::id
        std::array<double, 2> arc{};      ///< from, to along the line, from the line's first point; only with a line
        double q{0};
        std::vector<size_t> points;       ///< rows of the image, ascending
        std::vector<size_t> units;        ///< its line first
    };
    /// What a piece is made of: part of a line in one volume, or one clump
    struct Unit {
        int kind{kClump};
        size_t piece{0};
        std::vector<size_t> points;
        std::vector<Point3> path;         ///< raw frame; only a line
        size_t line{0};                   ///< row of Graph::lines; only a line
        std::array<bool, 2> whole{};      ///< holds the first, the last point of the line
    };
    struct Pieces {
        std::vector<Piece> pieces;
        std::vector<Unit> units;          ///< lines first
        std::vector<int> point_piece, point_unit;
    };

    /// Step 1.  Throws ValueError when sizes do not fit.
    Pieces make_pieces(const Image& image, const Geometry& geometry, const Graph& graph);

    constexpr size_t kPieceValues = 36, kLinkValues = 28;
    /// Names of the values, in their order
    const std::array<std::string, kPieceValues>& piece_names();
    const std::array<std::string, kLinkValues>& link_names();

    struct Values {
        std::vector<std::array<float, kPieceValues>> pieces;
        std::vector<char> large;                          ///< holds a line, or at least 1 % of the charge
        std::vector<std::array<int, 2>> links;            ///< two pieces, the smaller number first; ascending
        std::vector<int> rank;                            ///< 0: shared vertex or pointing; else the place among the neighbours, from 1
        std::vector<std::array<float, kLinkValues>> link_values;
    };

    /// Step 2: links to the `near` nearest large pieces of the volume and the `across` best ones across cathode or anode.
    Values make_values(const Pieces& pieces, const Image& image, const Geometry& geometry, const Graph& graph, size_t near = 24, size_t across = 8);

    /// One piece and one parent it may choose
    struct Parent {
        enum Kind { start = 0, none = 1, neighbour = 2, trunk_window = 3, pointed_back = 4 };    ///< the first that holds
        static constexpr int kStart = -1, kNone = -2;    ///< in place of a parent's number
        int piece{0}, parent{0};
        int kind{start};
        int trunk{-1};        ///< row of Graph::trunks: the parent holds this trunk and the piece lies in its window
        int back{-1};         ///< row of Graph::trunks: the piece holds this trunk and it points back to the parent
        int rank{0};          ///< neighbour: as Values::rank; else the place in its list, from 0
        float distance{0};    ///< neighbour: of the two pieces, in y and z only across volumes; else to the trunk's start
    };

    /// Step 10: the parents every piece may choose, for the network that builds the particle tree.  `group`: the interaction of each piece;
    /// parents stand in the same one.  `near`, `across`: neighbours in the volume and in others; `trunks`: at most so many of the last two kinds.
    /// Sorted by piece, kind, parent.  Throws ValueError when sizes do not fit.
    std::vector<Parent> possible_parents(const Pieces& pieces, const Image& image, const Geometry& geometry, const Graph& graph, const std::vector<int>& group,
                                         size_t near = 20, size_t across = 8, size_t trunks = 16);

    constexpr size_t kParticlePieceValues = 31, kParticleRowValues = 46;
    const std::array<std::string, kParticleRowValues>& particle_row_names();

    /// What the particle network reads of the pieces and of the rows of possible_parents, beside the values of the track fit
    struct ParticleInput {
        std::vector<std::array<float, kParticlePieceValues>> pieces;    ///< the first values of make_values, with zeros for kinds that do not occur
        std::vector<std::array<float, kParticleRowValues>> rows;        ///< rounded to 16 bits, as the network was trained; 0 for "start" and "none"
        std::vector<int> cell_piece;                                    ///< one point per 10 mm cell of a piece, in the frame of the graph
        std::vector<std::array<float, 3>> cells;
        std::vector<int> end_piece;                                     ///< the two ends of a piece with a line, and the direction from there into it
        std::vector<std::array<float, 3>> end_point, end_direction;
    };
    /// Step 11.  `holder`: per row of Graph::trunks the piece that holds the trunk, -1 none (the step that reads the track fit says which).
    /// Nothing here depends on the start of the interaction.  Throws ValueError when sizes do not fit.
    ParticleInput particle_input(const Pieces& pieces, const Image& image, const Geometry& geometry, const Graph& graph, const std::vector<Parent>& parents,
                                 const std::vector<int>& holder);

}  // namespace WireCell::Clus::InterPieces

#endif
