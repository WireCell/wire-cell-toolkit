/** pr_ml doc 117: the external graph builder: from the network's pieces and key points to the graph that the track fit reads.
 *
 * Port of the frozen Python builder flat_core.py (5b07c6ca; wcp-porting-validation, pr_ml/docs/117_results/flat_r10/make), with its
 * adopted options and the fixed numbering of nodes.  Port stage D = places .. joined, stage E = write and mark_fit.
 *
 * Lengths are in mm (no toolkit units): positions, places and all distances are those of the reference.
 */
#ifndef WIRECELLCLUS_EGBUILD_H
#define WIRECELLCLUS_EGBUILD_H

#include "WireCellClus/EgTools.h"

#include <array>
#include <string>
#include <vector>

namespace WireCell::Clus::Eg {

    /// the type of a piece; also the kind of a segment
    enum Type { NONE = -1, TRACK = 0, STUB = 1, DELTA = 2, MICHEL = 3, SHOWER = 4, LE = 5 };

    /// One event, per point; a, b: the edges of the points' graph.
    struct Event {
        std::vector<Vec3> X;               // mm
        std::vector<char> in;              // is the point in the graph?
        std::vector<int> a, b;             // edges
        std::vector<int> cluster;          // number of the cluster
        std::vector<int> cls;              // the network's class, 0 to 6
        std::vector<int> piece;            // the network's piece; one numbering for the event, any numbers; read for points in the graph
        std::vector<float> score;          // key-point score
        std::vector<float> away;           // distance to the track line in units of 40 mm
        std::vector<double> q;             // charge
        std::vector<int> wpid;             // plane id: apa << 4 | face << 3 | layers
        std::array<std::vector<int>, 3> wire;   // wire number per plane, -1 = none
    };

    struct Places {
        Line p;
        std::vector<double> score;   // the peak score behind each place
    };
    struct Pieces {
        std::vector<int> of;      // per point, -1 = none
        std::vector<Type> type;   // per piece
    };

    struct Segment {
        Line P;
        bool track{false};   // a track segment; else an object (stub, delta, Michel, shower)
        Type kind{TRACK};
        int piece{-1};
        int v0{-1}, v1{-1};   // the places at its two ends, -1 = none
    };
    struct Graph {
        std::vector<Segment> segs;
        std::vector<Vec3> clumps;
    };

    /// the content of the graph file
    struct File {
        struct Vertex {
            Vec3 p;
            std::vector<int> fit;   // the segments through which the vertex is fitted; empty = not marked
            bool hold{false};       // a free track end that the fit keeps in its place (mark_hold)
        };
        struct Seg {
            int v0{0}, v1{0};
            Line pts;
            bool track{false};
        };
        std::vector<Vertex> vertices;
        std::vector<Seg> segments;
        std::vector<Line> clumps;
    };

    /// spread: a place moves only along the directions in which the points around the peak spread (Steady::places)
    Places places(const Event& ev, bool spread = false);
    /// throws ValueError for a graph point without a piece, or a piece over two clusters or class groups
    Pieces pieces(const Event& ev);
    /// tracks, objects and their joins (the reference's G0)
    Graph first_graph(const Event& ev, const Places& pl, const Pieces& pc);
    /// shower bodies, gaps, nodes, joins through points (the reference's G)
    Graph joined(const Graph& g0, const Event& ev, const Places& pl, const Pieces& pc, int body_any = 0, int body_follow = 0);
    File write(const Graph& g, const Event& ev);
    /// marks the vertices that the track fit fits from their tracks
    void mark_fit(File& f);
    /// marks the free ends of track segments of 30 mm or more between their ends (hm_mark; Xin's O771, O784).  Not part of build()
    void mark_hold(File& f);

    /// the text of the graph file (ExternalGraph.h, version 1)
    std::string to_json(const File& f);

    /// Rules for the cases that the last digit or the order of the points decides (Xin's O803).  Off = the reference
    struct Steady {
        double tie{0};      // mm; > 0: lengths this near count as equal (Eg::Tie), and the points are put in an order of their own first
        bool places{false}; // a key point's place is fitted only along the directions in which its points spread
        int body_any{0};    // > 0: a shower part with this many points gets its side branches also without a start place (score just under the cut)
        int body_follow{0}; // > 0: in a shower part with this many points the side branches keep nearer to the network's track line (follow_line)
    };
    /// The same event with its points and edges in an order that does not depend on the one they came in, nor on the last digits: by x, y, z,
    /// where positions within `mm` along an axis are one; then by cluster number.  Pieces are renumbered by their first point.
    /// was: gets the old number of every point
    Event ordered(const Event& ev, double mm, std::vector<int>* was = nullptr);

    /// all of it
    File build(const Event& ev);
    File build(const Event& ev, const Steady& steady);

    /// what build() makes on its way, for who reads more from the event than the graph (EgBody.h)
    struct Made {
        Event event;             // with the points in the order in which it was built
        std::vector<int> was;    // the old number of every point
        Places places;
        Pieces pieces;
        Graph first;             // tracks and objects before the side branches and the joins
    };
    File build(const Event& ev, const Steady& steady, Made& made);

}  // namespace WireCell::Clus::Eg

#endif
