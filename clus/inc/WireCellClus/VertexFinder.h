/** pr_ml doc 123 (Xin's O1127, O1139), step 7 of the port: where the neutrino starts.
 *
 * Two networks look at the points of one neutrino (VertexTracks): the first at all of it in cells of 1 cm, the second at boxes around the
 * first one's best places in cells of 3 mm.  Here stands all that is around them:
 *   make_event       the numbers of every point
 *   first_samples    what the first network reads: the cells, four times with the grid moved by half a cell
 *   first_places     its answers put together: the likely places
 *   second_samples   boxes around those, and what the second network reads: each box also mirrored in y
 *   second_places    its answers put together: the places, best first
 * The networks themselves run outside, as files in the toolkit's network service.
 *
 * Every cell with a fair chance votes for a place; the votes of all samples are pooled, and a mean shift finds where they pile up.
 *
 * Lengths in cm, 32-bit numbers where the networks were trained with them.  The detector's numbers are an input.
 * These are functions without a configuration; no component calls them yet.  Deterministic.
 */
#ifndef WIRECELLCLUS_VERTEXFINDER_H
#define WIRECELLCLUS_VERTEXFINDER_H

#include "WireCellClus/VertexTracks.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <map>
#include <string>
#include <vector>

namespace WireCell::Clus::VertexFinder {

    using VertexTracks::Point3;
    using VertexTracks::Point3f;

    /// Numbers of a detector as the networks were trained with them.
    struct Detector {
        int number{0};               ///< its place among the detectors of the training
        bool two_drifts{true};       ///< two drifts mirrored at x = 0: anode and cathode are |x|; else one drift
        double anode{0}, cathode{0};
        double y{0};                 ///< |y| of the walls
        std::array<double, 2> z{};
        Point3 grid_low{}, grid_high{};    ///< the box of the first network's grid; a point outside is refused
        double charge_ratio{1};      ///< charge of an image point over charge of a fit point
    };
    constexpr size_t kDetectors = 3;
    /// sbnd, fdhd or fdvd, with the numbers of training t1.  Throws ValueError for another name.
    Detector detector(const std::string& name);

    constexpr size_t kPointValues = 51, kEventValues = 16;
    struct Event {
        std::vector<Point3f> points;    ///< image points, then vertices and fit points of the tracks
        std::vector<float> charge;
        std::vector<int64_t> cluster;
        std::vector<std::array<float, kPointValues>> values;    ///< rounded to 16 bits, as in the training
        std::array<float, kEventValues> summary{};
    };
    /// image, image_charge, image_cluster: image points.  cloud: vertices and fit points.  tracks: VertexTracks::columns for the image points, then for the cloud.
    /// Throws ValueError if sizes do not fit together or a number is not finite.
    Event make_event(const Detector& detector, const std::vector<Point3f>& image, const std::vector<float>& image_charge, const std::vector<int>& image_cluster,
                     const VertexTracks::Cloud& cloud, const std::vector<VertexTracks::Row>& tracks);

    /// What a network reads, one sample.
    struct Sample {
        std::vector<std::array<int64_t, 3>> cells;    ///< sorted
        std::array<int64_t, 3> shape{};               ///< of the grid, the same for all samples of a call
        size_t ncell_values{0};
        std::vector<float> cell_values;       ///< ncell_values per cell
        std::vector<int64_t> cell_cluster;    ///< of its point with the most charge
        std::vector<float> point_values;      ///< kPointValues + 3 per point
        std::vector<int64_t> point_cell;
        std::array<float, kEventValues> summary{};
        std::vector<Point3f> centres;         ///< mean place of the points of a cell; not read by the network, the votes start there
    };
    /// What it answers, as it leaves the network.
    struct Answer {
        std::vector<float> start, any;         ///< per cell: this is the start; this cell may vote
        std::vector<float> offset;             ///< three per cell: from the cell to the start
        float event{0};                        ///< there is a start in the sample
        std::vector<int64_t> cluster;          ///< first network: clusters, and that the start belongs to them
        std::vector<float> cluster_start;
    };

    struct Place {
        Point3 at{};
        double score{0};
        bool voted{true};    ///< by votes; else a single cell with a high answer
    };

    std::vector<Sample> first_samples(const Detector& detector, const Event& event);
    struct First {
        std::vector<Place> places;             ///< voted ones first, best first
        std::vector<Point3f> hot;              ///< cells with a fair answer, and that answer
        std::vector<float> hot_start;
        std::map<int64_t, double> cluster;     ///< how likely the start belongs to a cluster
    };
    First first_places(const std::vector<Sample>& samples, const std::vector<Answer>& answers);

    struct Box {
        Point3 at{}, low{}, high{};    ///< place of the first network, corners
    };
    constexpr size_t kSamplesPerBox = 8;    ///< as it is and mirrored in y, each with four grids
    struct Second {
        std::vector<Box> boxes;
        std::vector<Sample> samples;    ///< kSamplesPerBox for every box
    };
    Second second_samples(const Event& event, const First& first);
    /// Best first.  Empty if no box holds three points; then the first network's places stand.
    std::vector<Place> second_places(const Second& second, const std::vector<Answer>& answers);

}  // namespace WireCell::Clus::VertexFinder

#endif
