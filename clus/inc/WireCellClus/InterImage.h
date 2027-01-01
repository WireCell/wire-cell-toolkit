/** The image points and the particle graph of an event, as the steps from pieces to particles read them (pr_ml doc 123, O1139, step 17).
 *
 * ClusteringInteractions and ClusteringParticleTree both start here, so that they have the same points in the same order.
 *
 * THE ORDER COUNTS: first the saved "3d" rows of the clusters without a graph_pc, blob after blob, then the clusters with one, rows as they
 * stand; both in tree order.  It is the order of ClusteringMlpr and of the records of the Python chain.  A point often has two nearest
 * neighbours at the same distance, and then the order decides; never sort the points.
 *
 * FRAMES: x is that of the graph and the fit, corrected for the time that a cluster carries.  A cluster_times file does not move it: the
 * graph was made without the file's times, too.  "Raw" x is the one before any time is known.  Lengths in mm, charge in electrons, times in us.
 */
#ifndef WIRECELLCLUS_INTERIMAGE_H
#define WIRECELLCLUS_INTERIMAGE_H

#include "WireCellClus/InterGroups.h"
#include "WireCellClus/InterPieces.h"
#include "WireCellUtil/Configuration.h"

#include <map>
#include <string>
#include <utility>
#include <vector>

namespace WireCell::Clus::Facade {
    class Cluster;
    class Grouping;
}

namespace WireCell::Clus::InterImage {

    /// The drift volumes, and which one an anode face belongs to.
    struct Detector {
        InterPieces::Geometry geometry;
        std::map<std::pair<int, int>, int> volume;    ///< APA and face -> row of geometry.volumes
    };
    /** From a configuration with lengths in the toolkit's unit:
     *   volumes  [{anode_x, cathode_x, drift_sign, faces: [[apa, face], ...]}, ...]
     *   past_cathode  longest drift beyond the cathode inside the readout window; absent = no such end
     * Throws ValueError without a volume, with a drift sign that is not +1 or -1, or with a face named twice. */
    Detector detector(const Configuration& cfg);

    struct Names {
        std::string cloud{"mlpr"};          ///< ClusteringMlpr's cloud: the charge of the points of the graph
        std::string corrected_x{"x_t0cor"};    ///< column of the "3d" clouds
    };
    struct Event {
        InterPieces::Image image;
        std::vector<int> cluster;    ///< of each point, its number among the grouping's clusters
        std::vector<int> wpid;       ///< of each point, the wire plane id of its cell
        size_t outside{0};           ///< points outside the graph; they come first
        std::vector<std::pair<Facade::Cluster*, size_t>> parts;    ///< the clusters with points, and how many; in the order of the points
    };
    /// Throws ValueError for a face that is in no volume, a cloud without a column, or a cluster of the graph without ClusteringMlpr's cloud.
    Event read(const Facade::Grouping& grouping, const Detector& detector, const Names& names);

    /// The graph file of ClusteringEgBuild (ExternalGraph.h says what stands in it).  Without "trunks" and "bodies" (core = ''): ValueError.
    InterPieces::Graph read_graph(const std::string& file);

    /// file {"<ident of a cluster>": time in us}, as ClusteringMlpr's; an empty name gives an empty map
    std::map<int, double> read_times(const std::string& file);

    /** What is known about the time of each cluster, by its number among the clusters.
     *   times not empty: the file's time; every cluster with points must be named, and no cluster may carry a time of its own (ValueError)
     *   else the cluster's own: its time cluster_t0, and as id the number of its flash, matched_flash_gid, or without one the time
     * A cluster without a time has no label: marked no_flash by ClusteringNoFlashT0, or a cluster_t0 that means "none" (-1e11 or less). */
    std::map<int, InterGroups::Label> labels(const Facade::Grouping& grouping, const Event& event, const std::map<int, double>& times);

}  // namespace WireCell::Clus::InterImage

#endif
