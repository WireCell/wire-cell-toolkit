/** The input of the external graph network from the points of one event (pr_ml doc 109, port stage A).

    Plain functions on arrays: no cluster, no file, no torch.  The rules are those of
    pr_ml/docs/109_results/d109_port_stages_ABC_r3.md sec 3; the pattern is 109_results/scripts/d109_stageA_recipe_r3.py, columns().

    Lengths in mm, times in us, the electron lifetime in ms, as in the reference.

    WHAT IS EASY TO GET WRONG
    - Positions are rounded to float32 BEFORE the median is taken, and x in the frame without the trigger offset (as the reference's
      records hold it).  In another order up to 1.2 % of the points fall into another voxel of the network.
    - "Dead" is asked in float32: 1e11 stored as float is 99,999,997,952, below 1e11 as a double.
    - Dead is asked before the lifetime factor (a dead error is not scaled) and again after it.
 */
#ifndef WIRECELLCLUS_MLPRINPUT_H
#define WIRECELLCLUS_MLPRINPUT_H

#include <array>
#include <cstddef>
#include <vector>

namespace WireCell::Clus::Mlpr {

    /// Columns of the first input: x, y, z (m, centred), 4 charges, 3 charge errors, 3 dead flags, drift direction, 5 detectors.
    constexpr int n_columns = 19;

    /// The detectors in the order of the network's last five columns.
    enum class Detector { pdhd = 0, pdvd = 1, sbnd = 2, fdhd = 3, fdvd = 4 };

    /// One drift volume, in x.
    struct DriftVolume {
        int dirx{0};             // +1: the cathode lies at larger x than the anode
        double x_response{0};    // where the drift time is zero
        double x_anode{0}, x_cathode{0};
    };

    /// What the job's T0 correction took off the raw x of a point, beside the cluster's own time.
    struct Frame {
        double speed{0};             // drift speed, mm/us
        double trigger_offset{0};    // us, the job's own: contained in the corrected x
        bool operator==(const Frame& o) const { return speed == o.speed && trigger_offset == o.trigger_offset; }
    };

    /// Where the network's cells lie.  The network sorts the points into cells and joins the cells two by two, up to `coarsest`.  Off
    /// (coarsest 0): the cells are counted from the median of the points and the pairs from the lowest cell, so that a point more at the
    /// event's edge can move all of them.  On: both are fixed to the detector.
    struct FixedGrid {
        double cell{0};        // mm, the network's
        double coarsest{0};    // mm, the network's: cell x 2^(levels - 1)
        double offset{0};      // mm, of the cell faces in the detector: away from the places where many points lie
        bool on() const { return coarsest > 0; }
    };

    struct InputSettings {
        Detector detector{Detector::pdhd};
        std::vector<Frame> frames;    // one for the whole detector, or several: ProtoDUNE-VD data can have one for the bottom and one for the top
        double lifetime{0};          // ms
        double unit{0};              // median charge per point in the training: belongs to the network
        double extra_time{0};        // us, taken off x as well: 1.819 on FD-HD, else 0
        std::vector<DriftVolume> volumes;
        FixedGrid grid;
    };

    /// The points of one event, all of them, one entry per point.
    struct InputPoints {
        std::vector<double> x;                       // corrected for the cluster's time and the trigger offset
        std::vector<double> y, z;                    // raw
        std::vector<int> dirx;                       // drift direction, +1 or -1
        std::vector<int> frame;                      // the point's entry in InputSettings::frames; empty = the first for all
        std::array<std::vector<double>, 4> charge;    // total, U, V, W
        std::array<std::vector<double>, 3> error;     // U, V, W; 1e11 or more = dead plane
        std::vector<char> no_single_blob;            // the point's cell is not exactly one saved blob: dead planes are cleared
        size_t size() const { return x.size(); }
    };

    struct NetworkInput {
        std::vector<float> f;                        // n x 19
        std::vector<float> x;                        // n x 3, the first three columns of f; with FixedGrid from a fixed place instead
        size_t extra{0};                             // rows behind the points in f and x that are no points: 1 with FixedGrid, else 0
        std::array<double, 3> median{{0, 0, 0}};      // mm
        std::array<size_t, 3> cleared{{0, 0, 0}};     // cleared cells of U, V, W
        size_t in_no_volume{0};                      // points without a drift volume: charge not corrected
        std::vector<char> near_edge;                 // within 0.002 mm of the end of a drift volume: rounding may switch the correction
        size_t size() const { return x.size() / 3 - extra; }    // points
    };

    /// v rounded to float32 and widened again.  ALWAYS use this for "as the reference stores it", never a plain pair of casts: GCC 12.2 at
    /// -O2 drops double -> float -> double when it converts two neighbouring numbers at once.  The volatile keeps the rounding.
    inline double through_float(double v)
    {
        volatile float f = static_cast<float>(v);
        return static_cast<double>(f);
    }

    /// Clears the upper halves of the wide vector registers.  A library that leaves them in use (seen after reading compressed files and after
    /// the network) makes all later SSE code of this thread 2 to 5 times slower on some processors, until something clears them.  No number
    /// changes.  Code compiled for AVX does this by itself.
    inline void clear_wide_registers()
    {
#if defined(__x86_64__) && defined(__GNUC__) && !defined(__AVX__)
        if (__builtin_cpu_supports("avx")) __asm__ volatile("vzeroupper");
#endif
    }

    /// Is this error that of a dead plane?
    inline bool is_dead(double error) { return static_cast<float>(error) >= 1e11f; }

    /// x of a point as the network has it, before centring: the corrected x, rounded in the frame without the trigger offset.
    double network_x(double x_corrected, int dirx, const Frame& frame, double extra_time = 0);

    /// The median of the values, numpy's: with an even number the mean of the two middle ones.  Throws ValueError when empty.
    double median_of(std::vector<double> v);

    /// The network's two inputs.  Throws ValueError when the arrays differ in length, a direction is not +1 or -1, or a setting is
    /// missing.  An event without points gives empty arrays.
    NetworkInput network_input(const InputPoints& points, const InputSettings& cfg);

}  // namespace WireCell::Clus::Mlpr

#endif
