/** The tie between neighbouring path points of the trajectory fit (pr_ml doc 110, d110_tie_design_r1.md and its addendum).
 *
 * The trajectory fit solves every path point alone, so neighbouring points scatter independently and the path zig-zags.  With the tie
 * the inner points of one segment are solved together: the sum of every point's own data cost, as fit_point has it, plus a cost for a
 * bend of the path,
 *
 *     sum_i  (u_i^T A_i u_i - 2 b_i^T u_i)   +   L^4 sum_c g_c  B_c^T S B_c ,
 *
 * u_i the shift of point i from its start, B_c the curvature of the path at point c (1/mm, from the spacing of the starting path), g_c
 * 1 on a straight stretch and 0 at a real bend, and S the chain's typical data matrix.  S is a MATRIX because the data hold a point
 * much more tightly along the drift than across the wires: with one number for all directions the same L would smooth much farther
 * across the wires.  With S the length L means the same in every direction, on every detector and for every charge.
 *
 * This file holds no detector objects: positions, normal matrices and spacings in, shifts out.  Nothing here runs unless
 * TrackFitting's parameter traj_tie_len_2nd is above 0.
 */
#ifndef WIRECELLCLUS_TRAJECTORYTIE_H
#define WIRECELLCLUS_TRAJECTORYTIE_H

#include "WireCellUtil/Point.h"

#include <Eigen/Dense>

#include <cstddef>
#include <map>
#include <utility>
#include <vector>

namespace WireCell::Clus::PR {

    /// One path point as the tie sees it.
    struct TiePoint {
        enum Kind {
            kOut,     ///< not part of any chain (a free vertex, a point outside the detector): the chain ends before it
            kKnown,   ///< stays where it is and counts as a neighbour (a held vertex, a point without data)
            kFree     ///< solved
        };
        Kind kind{kOut};
        std::pair<int, int> face{-1, -1};                  ///< (apa, face) whose raw frame `start`, A and b are in
        Eigen::Vector3d start{Eigen::Vector3d::Zero()};    ///< the point of the starting path, raw frame of `face`
        Eigen::Matrix3d A{Eigen::Matrix3d::Zero()};        ///< R^T R of the point's 2-D cells (kFree)
        Eigen::Vector3d b{Eigen::Vector3d::Zero()};        ///< R^T (data - R start) (kFree)
    };

    struct TieOptions {
        double length{0};          ///< L; 0 = no tie, every point is returned as not solved
        double max_gap{30};        ///< a chain is cut where two neighbours are farther apart
        size_t min_free{5};        ///< a chain with fewer solved points is left alone
        /// Pull towards the start, as a part of S.  It matters only where a direction has no data over a long stretch (dead wires in one
        /// view): without it the path would be continued there as a straight line from the last measured points.
        double memory{0.01};
    };

    struct TieResult {
        std::vector<char> solved;                ///< per path point: 1 = `shift` is its solution, 0 = leave today's result
        std::vector<Eigen::Vector3d> shift;      ///< from `start`
        size_t chains{0};                        ///< chains solved together
        size_t short_chains{0};                  ///< chains left alone, fewer than min_free solved points
        size_t failed{0};                        ///< chains whose system could not be solved; left alone
    };

    /// Solve one segment's points in path order.  `spacing` holds the size() - 1 distances of the starting path, `weight` the size()
    /// values g.  A chain is cut at a kOut point, at a change of face, and at a spacing above max_gap.
    TieResult tie_path(const std::vector<TiePoint>& points, const std::vector<double>& spacing, const std::vector<double>& weight,
                       const TieOptions& options);

    /// The wire geometry of one (apa, face): time = offset_t + slope_x * x;  wire of plane k = offset[k] + slope_y[k] * y + slope_z[k] * z.
    struct TieGeom {
        double offset_t{0}, slope_x{0};
        double offset[3]{0, 0, 0}, slope_y[3]{0, 0, 0}, slope_z[3]{0, 0, 0};
    };

    /// One measured 2-D cell of a path point: its (apa, face), plane 0/1/2, wire and time, and the weight of its rows.
    struct TieCell {
        std::pair<int, int> face{-1, -1};
        int plane{0};
        double wire{0}, time{0}, scaling{0};
    };

    /// A point's normal equations A u = b about `start` (raw frame of `solve_face`), from its cells.  Every cell is read with the wire
    /// geometry of ITS OWN face; a cell whose face is not in `geoms`, or whose time mapping (slope_x, offset_t) is not the solve face's,
    /// or whose scaling is 0, is left out.  (Reading another anode's cell with the solve face's wires threw points by up to 1.7 m in
    /// FD-VD, doc 110 TIEDIAG r1.)  Returns the number of cells used; `faces_used`, when given, the number of distinct faces among them.
    size_t tie_normal_rows(const std::vector<TieCell>& cells, const std::map<std::pair<int, int>, TieGeom>& geoms,
                           const std::pair<int, int>& solve_face, const Eigen::Vector3d& start, Eigen::Matrix3d& A, Eigen::Vector3d& b,
                           size_t* faces_used = nullptr);

    /// Per point the angle in degrees between the straight lines through the path points up to `arm` before and after it, itself
    /// included; NaN where one side has fewer than 3 points.
    std::vector<double> bend_angles(const std::vector<WireCell::Point>& path, double arm);

    /// 1 below `limit` degrees and where the angle cannot be read (NaN), 0 above twice the limit, evenly in between.
    double bend_weight(double angle, double limit);

}  // namespace WireCell::Clus::PR

#endif
