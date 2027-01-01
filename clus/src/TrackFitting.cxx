#include "WireCellClus/TrackFitting.h"
#include "WireCellClus/GausCells.h"
#include "WireCellClus/EndTrimGap.h"   // doc pdvd/38 gap-aware end trim
#include "WireCellClus/DqdxSolveWarning.h"   // pr_ml doc 110: a charge solve that stopped before it converged
#include "WireCellClus/TrackFitting_Util.h"
#include "WireCellClus/PRSegmentFunctions.h"
#include "WireCellClus/FastIncompleteCholesky.h"
#include "WireCellClus/NormalMatrix.h"           // pr_ml doc 92 O936: the charge fit's matrix
#include "WireCellClus/SparseInsertReplay.h"   // pr_ml O349 (P): dQ_dx_multi_fit R-matrix fill
#include "WireCellClus/TrajectoryTie.h"        // pr_ml doc 110: traj_tie_len_2nd

#include "WireCellUtil/Logging.h"
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <set>
#include <unordered_set>
#include <Eigen/Dense>   // doc pdvd/111 trace: 3x3 leave-one-plane-out solves
#include <string>
#include <sstream>
#include <iomanip>
#include <limits>   // pr_ml doc 79: NaN for a clump left out


using namespace WireCell;
using namespace WireCell::Clus;
using namespace WireCell::Clus::Facade;

// Named logger for this file.  At runtime set its level independently:
//   Log::set_level("debug", "clus.TrackFitting");   // this file only
//   Log::set_level("debug", "clus");                 // whole clus subsystem
static auto s_log = WireCell::Log::logger("clus.TrackFitting");

// doc 30 r2: log-only census, off unless WCT_D30_FILL_CENSUS is set.  It sizes
// the one remaining large lever in fill_fitted_charge_2d -- the function stores
// an entry for EVERY cell of the fit's charge map, including cells the fit
// predicts nothing on (pred_charge stays 0).  These counters say what fraction
// that is, i.e. how much a "predicted cells only" knob would actually buy,
// without changing any output.
static size_t d30_cells = 0, d30_cells_pred = 0, d30_cells_live = 0;
// doc 30 round 3 adds two: the SEED count (cells whose RAW prediction is
// nonzero -- the ungated test the pad filter actually uses, always >= the
// pred_charge count above) and the KEPT count (cells that survive the pad).
static size_t d30_cells_seed = 0, d30_cells_kept = 0;
static const bool d30_census = (getenv("WCT_D30_FILL_CENSUS") != nullptr);

// doc 30 round 3: the "predicted cells + a pad" filter for the DISPLAY product
// both fill_fitted_charge_2d flavours build.  With the knob OFF
// (Parameters::proj_pad_wire < 0) `on` is false, operator() short-circuits to
// an unconditional true and nothing else here runs -- the legacy loop keeps its
// exact row order and its last-writer-wins overwrite on cells two rows share.
namespace {
    struct ProjKeep {
        bool on{false};
        bool overflow{false};   ///< a coordinate did not fit pack(); fail OPEN
        int pad_w{0};
        int pad_slices{0};
        std::unordered_set<uint64_t> keep;

        /// (apa, face, plane, wire, time) -> 64 bits: apa 12 | face 2 | plane 2
        /// | wire 20 | time 28.  Every field of a real cell is >= 0 and well
        /// inside its field (PDHD/PDVD: apa < 150, wire < 2^11, time in ticks
        /// < 2^14).  A value that did NOT fit would alias two cells onto one key
        /// and silently keep the wrong one, with no log line -- so the range is
        /// CHECKED rather than masked, and anything out of range degrades this
        /// filter to the legacy "store everything" behaviour.  The next detector
        /// to bind this is not PDHD.
        static inline bool in_range(int apa, int face, int plane, int wire, int time) {
            return apa >= 0 && apa < (1 << 12) && face >= 0 && face < 4
                && plane >= 0 && plane < 4 && wire >= 0 && wire < (1 << 20)
                && time >= 0 && time < (1 << 28);
        }
        static inline uint64_t pack(int apa, int face, int plane, int wire, int time) {
            return (uint64_t(apa) << 52) | (uint64_t(face) << 50)
                 | (uint64_t(plane) << 48) | (uint64_t(wire) << 28)
                 | uint64_t(time);
        }

        /// Dilate one seed cell into the keep set.  Stored times are
        /// slice-quantized (floor(tick/n)*n), so the time pad steps by the
        /// slice width, not by one tick.
        void seed(int apa, int face, int plane, int wire, int time, int nticks_per_slice) {
            if (!in_range(apa, face, plane, wire, time)) {
                if (!overflow) {
                    SPDLOG_LOGGER_WARN(s_log,
                        "fill_fitted_charge_2d: proj_pad coordinate out of packing range "
                        "(apa={} face={} plane={} wire={} time={}); the display filter is "
                        "disabled for this fit and every cell is stored",
                        apa, face, plane, wire, time);
                }
                overflow = true;
                return;
            }
            const int step = nticks_per_slice > 0 ? nticks_per_slice : 1;
            const int dt = pad_slices * step;
            for (int w = wire - pad_w; w <= wire + pad_w; ++w) {
                if (w < 0) continue;
                for (int t = time - dt; t <= time + dt; t += step) {
                    if (t < 0) continue;
                    keep.insert(pack(apa, face, plane, w, t));
                }
            }
        }

        inline bool operator()(int apa, int face, int plane, int wire, int time) const {
            if (!on || overflow) return true;
            if (!in_range(apa, face, plane, wire, time)) return true;   // fail OPEN
            return keep.count(pack(apa, face, plane, wire, time)) != 0;
        }
    };
}

using geo_point_t = WireCell::Point;

// doc pdhd/11: per-stage trajectory trace, log-only, off unless WCT_STM_PATH_DEBUG
// is set.  It answers "at which step of the fitting chain does the trajectory
// leave the image?" -- the owner's question about PDHD 028084/9 cluster 126,
// whose stm_fit runs 8-17 cm off the Steiner path for its whole x<0 leg.
//
// Emits, per stage, one STMPATHN header and one STMPATH line per point:
//     STMPATHN <tag> <stage> <npoints>
//     STMPATH  <tag> <stage> <i> <x_cm> <y_cm> <z_cm>
// The seed's own Dijkstra edge lengths are recoverable offline as consecutive
// point distances of the "seed" stage, so a single long MST bridge edge in the
// Steiner walk shows up without instrumenting the graph itself.
static bool stm_path_debug()
{
    static const bool v = (getenv("WCT_STM_PATH_DEBUG") != nullptr);
    return v;
}

static void stm_path_dump(const std::string& tag, const char* stage,
                          const std::vector<WireCell::Point>& pts)
{
    if (!stm_path_debug()) return;
    std::cout << "STMPATHN " << tag << " " << stage << " " << pts.size() << std::endl;
    for (size_t i = 0; i != pts.size(); ++i) {
        std::cout << "STMPATH " << tag << " " << stage << " " << i
                  << " " << pts[i].x() / units::cm
                  << " " << pts[i].y() / units::cm
                  << " " << pts[i].z() / units::cm << std::endl;
    }
}

static void stm_path_dump(const std::string& tag, const char* stage,
                          const std::vector<std::pair<WireCell::Point, std::shared_ptr<PR::Segment>>>& ptss)
{
    if (!stm_path_debug()) return;
    std::vector<WireCell::Point> pts;
    pts.reserve(ptss.size());
    for (const auto& pr : ptss) pts.push_back(pr.first);
    stm_path_dump(tag, stage, pts);
}

// doc pdvd/111: per-point association trace of trajectory_fit, log-only, off unless
// WCT_TRAJ_ASSOC_DEBUG is set.  It answers "which plane put this fitted point where it
// is?": for every trajectory point it prints the per-plane association (cell count,
// charge, the effective-weight wire/time centroid), the solved position, the three
// leave-one-plane-out solves of the same normal equations, and what the post-solve
// steps did to the point (skip_trajectory_point, area-smoothing revert).  Every value
// is computed on the side from the matrices the fit already built; nothing the fit
// uses is read back, so the trajectory is unchanged with the variable set or unset.
//
//     TRAJASSOC <tag> <method> <call> <i> <cluster> <apa> <face> <kept> <skip> <rev> <nan>
//               <init xyz> <sol xyz> <final xyz> <noU xyz> <noV xyz> <noW xyz>      (cm)
//               then per plane U, V, W: <ncell> <sum_q> <wcen> <tcen> <wsol> <quantity>
//     tsol      (the solved point's time coordinate, ticks) closes the line.
// wcen/tcen are weighted by scaling^2 (the least-squares weight); wsol/tsol project the
// solved point with the point's own (apa, face) offsets and slopes.  <final> is nan when
// the point did not survive.  Cell-level lines for clusters listed (comma-separated
// idents) in WCT_TRAJ_ASSOC_CLUSTERS:
//     TRAJCELL <tag> <method> <call> <i> <plane> <apa> <face> <wire> <time> <q> <qerr> <div> <scaling>
static bool traj_assoc_debug()
{
    static const bool v = (getenv("WCT_TRAJ_ASSOC_DEBUG") != nullptr);
    return v;
}

static bool traj_assoc_cells_for(int ident)
{
    static const std::set<int> ids = []() {
        std::set<int> s;
        const char* e = getenv("WCT_TRAJ_ASSOC_CLUSTERS");
        if (e) {
            std::stringstream ss(e);
            std::string tok;
            while (std::getline(ss, tok, ',')) {
                if (!tok.empty()) s.insert(std::atoi(tok.c_str()));
            }
        }
        return s;
    }();
    return ids.count(ident) > 0;
}

namespace {
    struct TrajAssocCell {
        int plane, apa, face, wire, time;
        double q, qerr, div, scaling;
    };
    struct TrajAssocPoint {
        int apa{-1}, face{-1};
        bool nan{false}, kept{false}, skip{false}, rev{false};
        WireCell::Point init, sol, fin, loo[3];
        std::vector<TrajAssocCell> cells;
        double quantity[3]{0, 0, 0};
    };
}

// Temporary determinism-debug helpers, enabled with WCT_DET_DEBUG=1.
// FNV-1a over raw double bytes; prints stable per-call checksums of solver
// inputs so two runs can be diffed to localize run-to-run divergence.
namespace {
    inline uint64_t det_fnv(const double* p, size_t n, uint64_t h = 1469598103934665603ULL) {
        const unsigned char* b = reinterpret_cast<const unsigned char*>(p);
        for (size_t i = 0; i < n * sizeof(double); ++i) { h ^= b[i]; h *= 1099511628211ULL; }
        return h;
    }
    inline bool det_dbg() {
        static const bool on = (getenv("WCT_DET_DEBUG") != nullptr);
        return on;
    }
    inline void det_dump(const char* tag, const Eigen::SparseMatrix<double>& A,
                         const Eigen::VectorXd& b, const Eigen::VectorXd& x0) {
        if (!det_dbg()) return;
        Eigen::SparseMatrix<double> Ac = A; Ac.makeCompressed();
        uint64_t ha = det_fnv(Ac.valuePtr(), Ac.nonZeros());
        uint64_t hb = det_fnv(b.data(), b.size());
        uint64_t hx = det_fnv(x0.data(), x0.size());
        fprintf(stderr, "WCT_DET %s n=%ld nnz=%ld A=%016lx b=%016lx x0=%016lx\n",
                tag, (long)b.size(), (long)Ac.nonZeros(), ha, hb, hx);
    }
}


TrackFitting::TrackFitting(FittingType fitting_type) 
    : m_fitting_type(fitting_type) 
{

}

// ============================================================================
// Parameter management methods
// ============================================================================

// icarus/docs/06: the anode ident N of a parameter named "electron_lifetime_apa<N>".
static int electron_lifetime_apa_ident(const std::string& name)
{
    const std::string digits = name.substr(std::string("electron_lifetime_apa").size());
    if (digits.empty() || digits.find_first_not_of("0123456789") != std::string::npos) {
        raise<ValueError>("TrackFitting: Unknown parameter name '%s'", name.c_str());
    }
    return std::stoi(digits);
}

void TrackFitting::set_parameter(const std::string& name, double value) {
    // Map parameter names to struct members
    if (name == "traj_cover_probe") {          // doc pr/67, log-only
        m_params.traj_cover_probe = value;
    } else if (name == "good_point_pitch_frac") {   // doc pdvd/32 round 3
        m_params.good_point_pitch_frac = value;
    } else if (name == "end_trim_gap_len") {        // doc pdvd/38, WCT units (mm)
        m_params.end_trim_gap_len = value;
    } else if (name == "vertex_fit_max_move") {     // doc pdvd/140, WCT units (mm)
        m_params.vertex_fit_max_move = value;
    } else if (name == "fit_face_from_cells") {     // doc pdvd/141 sec 3: > 0 = on
        m_params.fit_face_from_cells = value;
    } else if (name == "dqdx_face_rule") {          // pr_ml O299: > 0 = on (dQ/dx multi fit uses the fit's solve face)
        m_params.dqdx_face_rule = value;
    } else if (name == "dqdx_vertex_link_half_cell") {   // pr_ml O309: > 0 = on (a half cell at a paf change)
        m_params.dqdx_vertex_link_half_cell = value;
    } else if (name == "dqdx_fit_keep_all_points") {   // doc pr/107
        m_params.dqdx_fit_keep_all_points = value;
    } else if (name == "keep_dqdx_response") {          // doc pdvd/81
        m_params.keep_dqdx_response = value;
    } else if (name == "dqdx_clump_term") {             // pr_ml doc 79: > 0 = on
        m_params.dqdx_clump_term = value;
    } else if (name == "traj_clump_claim") {            // pr_ml doc 79: > 0 = on
        m_params.traj_clump_claim = value;
    } else if (name == "spd_solver") {                  // pr_ml doc 87b: > 0 = CG + IncompleteCholesky
        m_params.spd_solver = value;
    } else if (name == "spd_solver_tol") {              // pr_ml doc 87b
        m_params.spd_solver_tol = value;
    } else if (name == "electron_lifetime") {           // icarus/docs/04, WCT time units
        m_params.electron_lifetime = value;
        if (value > 0) {
            SPDLOG_LOGGER_INFO(s_log, "electron_lifetime: tau = {:.4g} ms; fitted dQ of flash-matched clusters is corrected by exp(t_drift/tau)",
                               value / units::ms);
        }
    } else if (name == "electron_lifetime_allow_unmatched") {   // wcfm/docs/25
        m_params.electron_lifetime_allow_unmatched = value;
        if (value != 0) {
            SPDLOG_LOGGER_INFO(s_log, "electron_lifetime_allow_unmatched: clusters without a matched flash are corrected too (their cluster_t0 is taken as the true t0)");
        }
    } else if (name.rfind("electron_lifetime_apa", 0) == 0) {   // icarus/docs/06, WCT time units
        const int apa = electron_lifetime_apa_ident(name);
        m_params.electron_lifetime_apa[apa] = value;
        if (value > 0) {
            SPDLOG_LOGGER_INFO(s_log, "electron_lifetime: anode {} tau = {:.4g} ms (overrides electron_lifetime for points in this anode)",
                               apa, value / units::ms);
        }
    } else if (name == "excl_t0_frame") {              // doc pdvd/45
        m_params.excl_t0_frame = value;
    } else if (name == "proj_skip_unmapped_face") {    // doc pdvd/45 sec 13
        m_params.proj_skip_unmapped_face = value;
    } else if (name == "traj_final_fill_charge_test") {  // doc pdhd/11
        m_params.traj_final_fill_charge_test = value;
    } else if (name == "gaus_nsigma") {                 // doc pdvd/44
        m_params.gaus_nsigma = value;
    } else if (name == "DL") {
        m_params.DL = value;
    } else if (name == "DT") {
        m_params.DT = value;
    } else if (name == "col_sigma_w_T") {
        m_params.col_sigma_w_T = value;
    } else if (name == "ind_sigma_u_T") {
        m_params.ind_sigma_u_T = value;
    } else if (name == "ind_sigma_v_T") {
        m_params.ind_sigma_v_T = value;
    } else if (name == "rel_uncer_ind") {
        m_params.rel_uncer_ind = value;
    } else if (name == "rel_uncer_col") {
        m_params.rel_uncer_col = value;
    } else if (name == "add_uncer_ind") {
        m_params.add_uncer_ind = value;
    } else if (name == "add_uncer_col") {
        m_params.add_uncer_col = value;
    } else if (name == "add_sigma_L") {
        m_params.add_sigma_L = value;
    } else if (name == "low_dis_limit") {
        m_params.low_dis_limit = value;
    } else if (name == "end_point_limit") {
        m_params.end_point_limit = value;
    } else if (name == "time_tick_cut") {
        m_params.time_tick_cut = value;
    } else if (name == "rel_charge_uncer") {
        m_params.rel_charge_uncer = value;
    } else if (name == "add_charge_uncer") {
        m_params.add_charge_uncer = value;
    } else if (name == "default_charge_th") {
        m_params.default_charge_th = value;
    } else if (name == "default_charge_err") {
        m_params.default_charge_err = value;
    } else if (name == "scaling_quality_th") {
        m_params.scaling_quality_th = value;
    } else if (name == "scaling_ratio") {
        m_params.scaling_ratio = value;
    } else if (name == "area_ratio1") {
        m_params.area_ratio1 = value;
    } else if (name == "area_ratio2") {
        m_params.area_ratio2 = value;
    } else if (name == "skip_default_ratio_1") {
        m_params.skip_default_ratio_1 = value;
    } else if (name == "skip_ratio_cut") {
        m_params.skip_ratio_cut = value;
    } else if (name == "skip_ratio_1_cut") {
        m_params.skip_ratio_1_cut = value;
    } else if (name == "skip_angle_cut_1") {
        m_params.skip_angle_cut_1 = value;
    } else if (name == "skip_angle_cut_2") {
        m_params.skip_angle_cut_2 = value;
    } else if (name == "skip_angle_cut_3") {
        m_params.skip_angle_cut_3 = value;
    } else if (name == "skip_dis_cut") {
        m_params.skip_dis_cut = value;
    } else if (name == "skip_revert_iso_xext_cut") {
        m_params.skip_revert_iso_xext_cut = value;
    } else if (name == "fit_blob_coverage") {
        m_params.fit_blob_coverage = value;
    } else if (name == "fit_blob_coverage_ghost_dis") {
        m_params.fit_blob_coverage_ghost_dis = value;
    } else if (name == "fit_blob_coverage_weight") {
        m_params.fit_blob_coverage_weight = value;
    } else if (name == "seed_recenter_sigma") {        // doc pdvd/111
        m_params.seed_recenter_sigma = value;
    } else if (name == "seed_recenter_iter") {         // doc pdvd/111
        m_params.seed_recenter_iter = value;
    } else if (name == "seed_recenter_max_move") {     // doc pdvd/111
        m_params.seed_recenter_max_move = value;
    } else if (name == "fit_weight_pow") {
        m_params.fit_weight_pow = value;
    } else if (name == "assoc_cont_center") {
        m_params.assoc_cont_center = value;
    } else if (name == "steady") {                     // pr_ml doc 117
        m_params.steady = value;
    } else if (name == "dqdx_end_smooth") {            // pr_ml doc 119
        m_params.dqdx_end_smooth = value;
    } else if (name == "dqdx_end_smooth_len") {        // pr_ml doc 119
        m_params.dqdx_end_smooth_len = value;
    } else if (name == "dqdx_end_err_len") {           // pr_ml doc 119
        m_params.dqdx_end_err_len = value;
    } else if (name == "dqdx_empty_anchor") {          // pr_ml doc 119
        m_params.dqdx_empty_anchor = value;
    } else if (name == "dqdx_empty_part") {            // pr_ml doc 119
        m_params.dqdx_empty_part = value;
    } else if (name == "traj_tie_len_2nd") {           // pr_ml doc 110
        m_params.traj_tie_len_2nd = value;
    } else if (name == "traj_tie_bend") {              // pr_ml doc 110
        m_params.traj_tie_bend = value;
    } else if (name == "default_dQ_dx") {
        m_params.default_dQ_dx = value;
    } else if (name == "end_point_factor") {
        m_params.end_point_factor = value;
    } else if (name == "mid_point_factor") {
        m_params.mid_point_factor = value;
    } else if (name == "nlevel") {
        m_params.nlevel = static_cast<int>(value);
    } else if (name == "charge_cut") {
        m_params.charge_cut = value;
    } else if (name == "share_charge_err") {
        m_params.share_charge_err = value;
    } else if (name == "min_drift_time") {
        m_params.min_drift_time = value;
    } else if (name == "search_range") {
        m_params.search_range = value;
    } else if (name == "dead_ind_weight") {
        m_params.dead_ind_weight = value;
    } else if (name == "dead_col_weight") {
        m_params.dead_col_weight = value;
    } else if (name == "close_ind_weight") {
        m_params.close_ind_weight = value;
    } else if (name == "close_col_weight") {
        m_params.close_col_weight = value;
    } else if (name == "overlap_th") {
        m_params.overlap_th = value;
    } else if (name == "dx_norm_length") {
        m_params.dx_norm_length = value;
    } else if (name == "lambda") {
        m_params.lambda = value;
    } else if (name == "div_sigma") {
        m_params.div_sigma = value;
    } else if (name == "proj_pad_wire") {
        m_params.proj_pad_wire = value;
    } else if (name == "proj_pad_time") {
        m_params.proj_pad_time = value;
    } else {
        raise<ValueError>("TrackFitting: Unknown parameter name '%s'", name.c_str());
    }
}

double TrackFitting::get_parameter(const std::string& name) const {
    // Map parameter names to struct members
    if (name == "DL") {
        return m_params.DL;
    } else if (name == "DT") {
        return m_params.DT;
    } else if (name == "col_sigma_w_T") {
        return m_params.col_sigma_w_T;
    } else if (name == "ind_sigma_u_T") {
        return m_params.ind_sigma_u_T;
    } else if (name == "ind_sigma_v_T") {
        return m_params.ind_sigma_v_T;
    } else if (name == "rel_uncer_ind") {
        return m_params.rel_uncer_ind;
    } else if (name == "rel_uncer_col") {
        return m_params.rel_uncer_col;
    } else if (name == "add_uncer_ind") {
        return m_params.add_uncer_ind;
    } else if (name == "add_uncer_col") {
        return m_params.add_uncer_col;
    } else if (name == "add_sigma_L") {
        return m_params.add_sigma_L;
    } else if (name == "low_dis_limit") {
        return m_params.low_dis_limit;
    } else if (name == "end_point_limit") {
        return m_params.end_point_limit;
    } else if (name == "time_tick_cut") {
        return m_params.time_tick_cut;
    } else if (name == "rel_charge_uncer") {
        return m_params.rel_charge_uncer;
    } else if (name == "add_charge_uncer") {
        return m_params.add_charge_uncer;
    } else if (name == "default_charge_th") {
        return m_params.default_charge_th;
    } else if (name == "default_charge_err") {
        return m_params.default_charge_err;
    } else if (name == "scaling_quality_th") {
        return m_params.scaling_quality_th;
    } else if (name == "scaling_ratio") {
        return m_params.scaling_ratio;
    } else if (name == "area_ratio1") {
        return m_params.area_ratio1;
    } else if (name == "area_ratio2") {
        return m_params.area_ratio2;
    } else if (name == "skip_default_ratio_1") {
        return m_params.skip_default_ratio_1;
    } else if (name == "skip_ratio_cut") {
        return m_params.skip_ratio_cut;
    } else if (name == "skip_ratio_1_cut") {
        return m_params.skip_ratio_1_cut;
    } else if (name == "skip_angle_cut_1") {
        return m_params.skip_angle_cut_1;
    } else if (name == "skip_angle_cut_2") {
        return m_params.skip_angle_cut_2;
    } else if (name == "skip_angle_cut_3") {
        return m_params.skip_angle_cut_3;
    } else if (name == "skip_dis_cut") {
        return m_params.skip_dis_cut;
    } else if (name == "skip_revert_iso_xext_cut") {
        return m_params.skip_revert_iso_xext_cut;
    } else if (name == "dqdx_fit_keep_all_points") {   // doc pr/107
        return m_params.dqdx_fit_keep_all_points;
    } else if (name == "keep_dqdx_response") {          // doc pdvd/81
        return m_params.keep_dqdx_response;
    } else if (name == "dqdx_clump_term") {             // pr_ml doc 79
        return m_params.dqdx_clump_term;
    } else if (name == "traj_clump_claim") {            // pr_ml doc 79
        return m_params.traj_clump_claim;
    } else if (name == "spd_solver") {                  // pr_ml doc 87b
        return m_params.spd_solver;
    } else if (name == "spd_solver_tol") {              // pr_ml doc 87b
        return m_params.spd_solver_tol;
    } else if (name == "electron_lifetime") {           // icarus/docs/04
        return m_params.electron_lifetime;
    } else if (name == "electron_lifetime_allow_unmatched") {   // wcfm/docs/25
        return m_params.electron_lifetime_allow_unmatched;
    } else if (name.rfind("electron_lifetime_apa", 0) == 0) {   // icarus/docs/06
        auto it = m_params.electron_lifetime_apa.find(electron_lifetime_apa_ident(name));
        return it == m_params.electron_lifetime_apa.end() ? 0.0 : it->second;
    } else if (name == "excl_t0_frame") {              // doc pdvd/45
        return m_params.excl_t0_frame;
    } else if (name == "proj_skip_unmapped_face") {    // doc pdvd/45 sec 13
        return m_params.proj_skip_unmapped_face;
    } else if (name == "traj_final_fill_charge_test") {  // doc pdhd/11
        return m_params.traj_final_fill_charge_test;
    } else if (name == "gaus_nsigma") {                 // doc pdvd/44
        return m_params.gaus_nsigma;
    } else if (name == "good_point_pitch_frac") {      // doc pdvd/32 round 3
        return m_params.good_point_pitch_frac;
    } else if (name == "end_trim_gap_len") {           // doc pdvd/38
        return m_params.end_trim_gap_len;
    } else if (name == "vertex_fit_max_move") {        // doc pdvd/140
        return m_params.vertex_fit_max_move;
    } else if (name == "fit_face_from_cells") {        // doc pdvd/141 sec 3
        return m_params.fit_face_from_cells;
    } else if (name == "dqdx_face_rule") {             // pr_ml O299
        return m_params.dqdx_face_rule;
    } else if (name == "dqdx_vertex_link_half_cell") {  // pr_ml O309
        return m_params.dqdx_vertex_link_half_cell;
    } else if (name == "fit_blob_coverage") {
        return m_params.fit_blob_coverage;
    } else if (name == "fit_blob_coverage_ghost_dis") {
        return m_params.fit_blob_coverage_ghost_dis;
    } else if (name == "fit_blob_coverage_weight") {
        return m_params.fit_blob_coverage_weight;
    } else if (name == "seed_recenter_sigma") {        // doc pdvd/111
        return m_params.seed_recenter_sigma;
    } else if (name == "seed_recenter_iter") {         // doc pdvd/111
        return m_params.seed_recenter_iter;
    } else if (name == "seed_recenter_max_move") {     // doc pdvd/111
        return m_params.seed_recenter_max_move;
    } else if (name == "fit_weight_pow") {
        return m_params.fit_weight_pow;
    } else if (name == "assoc_cont_center") {
        return m_params.assoc_cont_center;
    } else if (name == "steady") {                     // pr_ml doc 117
        return m_params.steady;
    } else if (name == "dqdx_end_smooth") {            // pr_ml doc 119
        return m_params.dqdx_end_smooth;
    } else if (name == "dqdx_end_smooth_len") {        // pr_ml doc 119
        return m_params.dqdx_end_smooth_len;
    } else if (name == "dqdx_end_err_len") {           // pr_ml doc 119
        return m_params.dqdx_end_err_len;
    } else if (name == "dqdx_empty_anchor") {          // pr_ml doc 119
        return m_params.dqdx_empty_anchor;
    } else if (name == "dqdx_empty_part") {            // pr_ml doc 119
        return m_params.dqdx_empty_part;
    } else if (name == "traj_tie_len_2nd") {           // pr_ml doc 110
        return m_params.traj_tie_len_2nd;
    } else if (name == "traj_tie_bend") {              // pr_ml doc 110
        return m_params.traj_tie_bend;
    } else if (name == "default_dQ_dx") {
        return m_params.default_dQ_dx;
    } else if (name == "end_point_factor") {
        return m_params.end_point_factor;
    } else if (name == "mid_point_factor") {
        return m_params.mid_point_factor;
    } else if (name == "nlevel") {
        return static_cast<double>(m_params.nlevel);
    } else if (name == "charge_cut") {
        return m_params.charge_cut;
    } else if (name == "share_charge_err") {
        return m_params.share_charge_err;
    } else if (name == "min_drift_time") {
        return m_params.min_drift_time;
    } else if (name == "search_range") {
        return m_params.search_range;
    } else if (name == "dead_ind_weight") {
        return m_params.dead_ind_weight;
    } else if (name == "dead_col_weight") {
        return m_params.dead_col_weight;
    } else if (name == "close_ind_weight") {
        return m_params.close_ind_weight;
    } else if (name == "close_col_weight") {
        return m_params.close_col_weight;
    } else if (name == "overlap_th") {
        return m_params.overlap_th;
    } else if (name == "dx_norm_length") {
        return m_params.dx_norm_length;
    } else if (name == "lambda") {
        return m_params.lambda;
    } else if (name == "div_sigma") {
        return m_params.div_sigma;
    } else if (name == "proj_pad_wire") {
        return m_params.proj_pad_wire;
    } else if (name == "proj_pad_time") {
        return m_params.proj_pad_time;
    } else {
        raise<ValueError>("TrackFitting: Unknown parameter name '%s'", name.c_str());
        return 0;
    }
}



void TrackFitting::clear_graph(){
    m_graph = nullptr;
    m_clusters.clear();
    m_loaded_clusters.clear();
    m_charge_data_dirty = true;
    m_blobs.clear();
    m_cluster_edges.clear();
    m_all_edges.clear();
    m_ordered_nodes_vec.clear();
    m_cluster_charge_data.clear();
    m_cluster_fitted_charge_2d.clear();
    m_fitted_charge_2d.clear();
}


// doc pdvd/28 M3: drop the fit-side scratch of a fitter that will only be READ
// from now on (the grouping slots the writers walk: unnamed, "nu<i>", "stm").
// Keeps everything a consumer getter returns -- m_graph, m_segments,
// m_fitted_charge_2d, m_cluster_fitted_charge_2d, showers / pi0 maps / main
// vertex / tagger + kine info / scoreboard / bridged + dropped id sets -- and
// clears the rest: the readout-charge maps, the 2D<->3D association maps, the
// global readout->blob map, per-cluster charge caches, edge/node caches,
// channel lookup caches and the coverage index.  Any later fit on this object
// reloads them (m_charge_data_dirty), so the release is output-neutral for a
// consumer that never fits again.  The 039252/5 heap profile put ~0.78 GB of
// live heap in these members across the 12 candidate fitters.
void TrackFitting::release_fit_scratch(){
    m_shared_cells = {};
    m_charge_data.clear();
    m_dqdx_responses.clear();   // doc pdvd/81
    m_orig_charge_data.clear();
    m_2d_to_3d.clear();
    m_3d_to_2d.clear();
    global_rb_map.clear();
    m_cluster_charge_data.clear();
    m_loaded_clusters.clear();
    m_charge_data_dirty = true;
    m_blobs.clear();
    m_cluster_edges.clear();
    m_all_edges.clear();
    m_ordered_nodes_vec.clear();
    m_cluster_xext_cache.clear();
    m_hot_cache.clear();
    m_cold_cache.clear();
    m_access_count.clear();
    m_cov_fit_scope.clear();
    m_cov_vtx_info.clear();
    m_cov_index = CovIndex();
    // unordered_map::clear() keeps the bucket array; swap it away too.
    decltype(m_charge_data)().swap(m_charge_data);
    decltype(m_orig_charge_data)().swap(m_orig_charge_data);
    decltype(global_rb_map)().swap(global_rb_map);
    decltype(m_cluster_charge_data)().swap(m_cluster_charge_data);
    decltype(m_cluster_edges)().swap(m_cluster_edges);
}

void TrackFitting::reset_for_new_event(){
    // See the header for why this exists.  Order matters only in that
    // clear_graph()/clear_segments() must run before m_grouping is dropped --
    // neither reads it, but keeping the cheap containers first makes the
    // "everything below points into the dead event tree" reading obvious.
    // WCT_TF_RESET_CENSUS=1: name what the PREVIOUS event left behind, at
    // reset entry, before anything is dropped.  Diagnostic only -- unset =>
    // not a single line and not a single branch taken in the hot path.  This
    // is what identified m_cluster_xext_cache as the carrier (doc 76 round 3).
    static const bool reset_census = std::getenv("WCT_TF_RESET_CENSUS") != nullptr;
    if (reset_census) {
        std::string carried;
        const auto note = [&carried](const char* what, size_t n) {
            if (n) carried += " " + std::string(what) + "=" + std::to_string(n);
        };
        note("graph", m_graph ? 1 : 0);
        note("clusters", m_clusters.size());
        note("blobs", m_blobs.size());
        note("segments", m_segments.size());
        note("global_rb_map", global_rb_map.size());
        note("charge_data", m_charge_data.size());
        note("cluster_xext_cache", m_cluster_xext_cache.size());
        note("cov_fit_scope", m_cov_fit_scope.size());
        note("cov_vtx_info", m_cov_vtx_info.size());
        note("main_vertex", m_main_vertex ? 1 : 0);
        note("showers", m_showers.size());
        note("pi0_showers", m_pi0_showers.size());
        note("map_shower_pio_id", m_map_shower_pio_id.size());
        note("bridged_cluster_ids", m_bridged_cluster_ids.size());
        note("dropped_satellite_shower_ids", m_dropped_satellite_shower_ids.size());
        note("hot_cache", m_hot_cache.size());
        note("cold_cache", m_cold_cache.size());
        SPDLOG_LOGGER_INFO(s_log, "tf_reset_census: carried from the previous event:{}",
                           carried.empty() ? std::string(" <nothing>") : carried);
    }

    flush_lifetime_census();   // icarus/docs/04

    clear_graph();
    clear_segments();

    // Points into the per-event Points tree.
    m_grouping = nullptr;
    m_cluster_filter = nullptr;
    m_channel_wires_memo.clear();   // doc pdvd/28 round 2: geometry memo follows the grouping
    m_channel_wires_memo_grouping = nullptr;

    // Keyed by Facade::Blob* from the dead tree; fill_global_rb_map() refuses
    // to rebuild while it is non-empty, so leaving it is silent corruption
    // rather than a crash.
    global_rb_map.clear();
    m_shared_cells = {};   // points into m_charge_data

    // Keyed by CoordReadout (apa, time, channel) -- the SAME key space in
    // every event, so a stale entry is not overwritten unless the new event
    // happens to touch that cell.
    m_charge_data.clear();
    m_orig_charge_data.clear();
    m_2d_to_3d.clear();
    m_3d_to_2d.clear();
    m_charge_data_dirty = true;

    // Geometry-keyed and therefore reusable, but BuildGeometry() runs again on
    // the next sync_from_graph() anyway; dropping it keeps "no state crosses
    // the boundary" a single rule with no exceptions.
    clear_cache();

    // doc 76 round 3.  Everything above is state that would CRASH on reuse;
    // everything below is state that would silently give the wrong ANSWER, so
    // the first round did not notice it was missing.  The rule the block
    // comment above claims -- no state crosses the event boundary -- is only
    // true once both halves are dropped.
    //
    // m_cluster_xext_cache is the one that actually moved a physics number:
    // it memoises cluster ident() -> blob-center drift-x extent for
    // skip_revert_iso_xext_cut (SBND production 200.0 = 20 cm), and cluster
    // idents REPEAT from event to event, so event N's cluster 11 was answered
    // with event N-1's cluster 11 extent.  When the two straddle the cut, the
    // trajectory-point charge revert is abstained (or not) for the wrong
    // reason and the fitted trajectory moves.
    m_cluster_xext_cache.clear();

    // Rebuilt (cleared first) by rebuild_cov_fit_scope(), but only while the
    // fit_blob_coverage knob is on -- with the knob off they would hold the
    // previous event's Cluster* / vertex positions for the whole process.
    m_cov_fit_scope.clear();
    m_cov_vtx_info.clear();
    m_cov_index = CovIndex();   // doc pdvd/28 T1: points into the dead event tree

    // Pattern-recognition results TaggerCheckNeutrino stashes here for the
    // downstream consumers (Bee particle flow, PrDisplayDump, the kine/tagger
    // trees).  They are written at the END of visit(), so an event that
    // finishes without writing one -- no vertex, a knob off, or a selected
    // candidate >0 whose values landed on a FRESH fitter instead -- leaves the
    // previous event's copy in place for a consumer to read as its own.  The
    // shower/vertex handles additionally point into the destroyed event tree.
    m_main_vertex = nullptr;
    m_main_cluster_id = -1;
    m_showers.clear();
    m_pi0_showers.clear();
    m_map_shower_pio_id.clear();
    m_map_pio_id_showers.clear();
    m_map_pio_id_mass.clear();
    m_bridged_cluster_ids.clear();
    m_dropped_satellite_shower_ids.clear();
    m_kine_info = PR::KineInfo{};
    m_tagger_info = PR::TaggerInfo{};
    m_vertex_scoreboard.clear();
    m_dlvtx_calls.clear();   // ai-helper issue 35
}


void TrackFitting::clear_segments(){
    m_segments.clear();
    m_clusters.clear();
    m_loaded_clusters.clear();
    m_charge_data_dirty = true;
    m_blobs.clear();
    m_cluster_charge_data.clear();
    m_cluster_fitted_charge_2d.clear();
    m_fitted_charge_2d.clear();
}

void TrackFitting::sync_from_graph(){
    if (!m_graph) return;

    // ordered_edges, not boost::edges: segments_first below is the first
    // segment in a *stable* order, where (*segments_set.begin()) used to be
    // the lowest shared_ptr address, i.e. pointer order.
    std::shared_ptr<PR::Segment> segments_first;
    size_t nsegments = 0;
    for (const auto& ed : PR::ordered_edges(*m_graph)) {
        auto& edge_bundle = (*m_graph)[ed];
        if (edge_bundle.segment) {
            if (!segments_first) segments_first = edge_bundle.segment;
            ++nsegments;
            m_clusters.insert(edge_bundle.segment->cluster());
        }
    }

    if (m_grouping == nullptr && segments_first) {
        m_grouping = segments_first->cluster()->grouping();
        BuildGeometry();
    }

    for (auto& cluster : m_clusters) {
        for (auto& blob : cluster->children()) {
            m_blobs.insert(blob);
        }
    }

    SPDLOG_LOGGER_TRACE(s_log, "sync_from_graph: segments={} clusters={} blobs={}", nsegments, m_clusters.size(), m_blobs.size());
}

void TrackFitting::inherit_from(const TrackFitting& src, Facade::Cluster* cluster)
{
    // Copy basic configuration
    m_params  = src.m_params;
    m_dv      = src.m_dv;
    m_pcts    = src.m_pcts;

    // Copy grouping pointer so sync_from_graph skips BuildGeometry()
    m_grouping = src.m_grouping;

    // Copy all pre-built wire-plane geometry
    wpid_params  = src.wpid_params;
    wpid_U_dir   = src.wpid_U_dir;
    wpid_V_dir   = src.wpid_V_dir;
    wpid_W_dir   = src.wpid_W_dir;
    apas         = src.apas;
    wpid_geoms   = src.wpid_geoms;
    wpid_offsets = src.wpid_offsets;
    wpid_slopes  = src.wpid_slopes;

    // Copy wire-channel lookup cache to avoid repeated anode queries
    m_hot_cache    = src.m_hot_cache;
    m_cold_cache   = src.m_cold_cache;
    m_access_count = src.m_access_count;

    // Copy the global readout-blob map so fill_global_rb_map() is a no-op.
    // fill_global_rb_map() iterates m_grouping->children() (ALL clusters), so
    // without this copy it would scan every cluster in the grouping — as expensive
    // as a fully cold fitter.  The parent has already built this once.
    global_rb_map = src.global_rb_map;
    m_shared_cells = {};

    // Pre-populate the cluster's charge data from the parent's per-cluster cache
    if (cluster) {
        m_clusters.insert(cluster);
        m_loaded_clusters.insert(cluster);
        for (auto& blob : cluster->children()) {
            m_blobs.insert(blob);
        }
        auto it = src.m_cluster_charge_data.find(cluster);
        if (it != src.m_cluster_charge_data.end()) {
            m_charge_data = it->second;
        }
    }
    m_charge_data_dirty = false;
}

void TrackFitting::build_cluster_edges() {
    m_cluster_edges.clear();
    m_all_edges.clear();
    m_ordered_nodes_vec.clear();
    if (!m_graph) return;
    for (auto e : PR::ordered_edges(*m_graph)) {
        auto& edge_bundle = (*m_graph)[e];
        if (!edge_bundle.segment) continue;
        m_all_edges.push_back(e);
        if (edge_bundle.segment->cluster())
            m_cluster_edges[edge_bundle.segment->cluster()].push_back(e);
    }
    m_ordered_nodes_vec = PR::ordered_nodes(*m_graph);
}

const std::vector<PR::edge_descriptor>& TrackFitting::get_segment_edges() const {
    if (m_cluster_filter) {
        auto it = m_cluster_edges.find(m_cluster_filter);
        if (it != m_cluster_edges.end()) return it->second;
        static const std::vector<PR::edge_descriptor> empty;
        return empty;
    }
    return m_all_edges;
}

void TrackFitting::add_graph(std::shared_ptr<PR::Graph> graph){
    if (m_graph == graph) return;
    m_graph = graph;
    sync_from_graph();
}

void TrackFitting::add_cluster(std::shared_ptr<Facade::Cluster> cluster){
    auto [it, inserted] = m_clusters.insert(cluster.get());
    if (inserted) m_charge_data_dirty = true;
    for (auto& blob: cluster->children()){
        m_blobs.insert(blob);
    }
}

void TrackFitting::preload_clusters(const std::vector<Facade::Cluster*>& clusters)
{
    for (auto* cluster : clusters) {
        auto [it, inserted] = m_clusters.insert(cluster);
        if (inserted) m_charge_data_dirty = true;

        if (m_grouping == nullptr) {
            m_grouping = cluster->grouping();
            BuildGeometry();
        }

        for (auto& blob : cluster->children()) {
            m_blobs.insert(blob);
        }
    }
    if (m_charge_data_dirty) {
        prepare_data();
    }
}

void TrackFitting::add_segment(std::shared_ptr<PR::Segment> segment){
    m_segments.insert(segment);
    auto [it, inserted] = m_clusters.insert(segment->cluster());
    if (inserted) m_charge_data_dirty = true;

    if (m_grouping == nullptr){
        m_grouping = segment->cluster()->grouping();

        BuildGeometry();
    }

    // pr_ml O798: only when there is something new; m_blobs is a count for the log
    if (inserted || m_blobs.empty()) {
        for (auto& cluster: m_clusters){
            for (auto& blob: cluster->children()){
                m_blobs.insert(blob);
            }
        }
    }

    SPDLOG_LOGGER_TRACE(s_log, "Added segment with {} points. clusters={} blobs={}", segment->wcpts().size(), m_clusters.size(), m_blobs.size());
}

void TrackFitting::BuildGeometry(){
    // Get all the wire plane IDs from the grouping
    const auto& wpids = m_grouping->wpids();    
    compute_wireplane_params(wpids, m_dv, wpid_params, wpid_U_dir, wpid_V_dir, wpid_W_dir, apas);

    // Clear existing maps
    wpid_offsets.clear();
    wpid_slopes.clear();
     // Get all unique APA/face combinations
    std::set<std::pair<int, int>> apa_face_combinations;

    // loop over wpids ...
    for (const auto& wpid : wpids) {
        double time_slice_width = //m_dv->metadata(wpid)["nticks_live_slice"].asDouble() *  
        m_dv->metadata(wpid)["tick_drift"].asDouble();

        WirePlaneId wpid_u(kUlayer, wpid.face(), wpid.apa());
        WirePlaneId wpid_v(kVlayer, wpid.face(), wpid.apa());
        WirePlaneId wpid_w(kWlayer, wpid.face(), wpid.apa());

        double pitch_u = m_dv->pitch_vector(wpid_u).magnitude();
        double pitch_v = m_dv->pitch_vector(wpid_v).magnitude();
        double pitch_w = m_dv->pitch_vector(wpid_w).magnitude();

        wpid_geoms[wpid] = std::make_tuple(time_slice_width, pitch_u, pitch_v, pitch_w);
        // std::cout << "Geometry: " << time_slice_width/units::cm << " " << pitch_u/units::cm << " " << pitch_v/units::cm << " " << pitch_w/units::cm << std::endl;

        apa_face_combinations.insert({wpid.apa(), wpid.face()});
    }
    
    // Process each APA/face combination
    for (const auto& [apa, face] : apa_face_combinations) {
        try {
            // Get anode interface for this APA/face
            auto anode = m_grouping->get_anode(apa);
            if (!anode) {
                std::cerr << "TrackFitting: Could not get anode for APA " << apa << std::endl;
                continue;
            }
            
            auto iface = anode->faces()[face];
            if (!iface) {
                std::cerr << "TrackFitting: Could not get face " << face << " for APA " << apa << std::endl;
                continue;
            }
            
            // Get geometry parameters from grouping
            const auto& pitch_mags = m_grouping->pitch_mags();
            const auto& proj_centers = m_grouping->proj_centers();
            
            // Get wire angles for this APA/face
            const auto [angle_u, angle_v, angle_w] = m_grouping->wire_angles(apa, face);
            std::vector<double> angles = {angle_u, angle_v, angle_w};
            
            // Get time/drift parameters from grouping cache
            double time_offset = m_grouping->get_time_offset().at(apa).at(face);
            double drift_speed = m_grouping->get_drift_speed().at(apa).at(face);
            double tick = m_grouping->get_tick().at(apa).at(face);
            
            // Get drift direction and origin from anode face
            double xsign = iface->dirx();
            double xorig = iface->planes()[2]->wires().front()->center().x();
            
            // Create WirePlaneId for this APA/face combination
            WirePlaneId wpid(kAllLayers, face, apa);
            
            // Calculate slopes and offsets for each plane
            std::pair<double, double> slope_yu_zu, slope_yv_zv, slope_yw_zw;
            double offset_u, offset_v, offset_w, offset_t;
            
            // U plane (plane index 0)
            double pitch_u = pitch_mags.at(apa).at(face).at(0);
            double center_u = proj_centers.at(apa).at(face).at(0);
            offset_u = -(center_u + 0.5 * pitch_u) / pitch_u;
            slope_yu_zu = {-sin(angles[0]) / pitch_u, cos(angles[0]) / pitch_u};
            
            // V plane (plane index 1)
            double pitch_v = pitch_mags.at(apa).at(face).at(1);
            double center_v = proj_centers.at(apa).at(face).at(1);
            offset_v = -(center_v + 0.5 * pitch_v) / pitch_v;
            slope_yv_zv = {-sin(angles[1]) / pitch_v, cos(angles[1]) / pitch_v};
            
            // W plane (plane index 2)
            double pitch_w = pitch_mags.at(apa).at(face).at(2);
            double center_w = proj_centers.at(apa).at(face).at(2);
            offset_w = -(center_w + 0.5 * pitch_w) / pitch_w;
            slope_yw_zw = {-sin(angles[2]) / pitch_w, cos(angles[2]) / pitch_w};
            
            // Time conversion parameters
            // From drift2time: time = (drift - xorig)/(xsign * drift_speed) - time_offset
            // tick_index = round(time / tick)
            double slope_t = 1.0 / (xsign * drift_speed * tick);
            offset_t = -(xorig / (xsign * drift_speed) + time_offset) / tick;
            
            // Store in maps
            wpid_offsets[wpid] = std::make_tuple(offset_t, offset_u, offset_v, offset_w);
            wpid_slopes[wpid] = std::make_tuple(
                slope_t,           // T slope (for x direction)
                slope_yu_zu,       // U plane slopes (y, z)
                slope_yv_zv,       // V plane slopes (y, z)
                slope_yw_zw        // W plane slopes (y, z)
            );
            
            // // Debug output (optional - can be removed)
            // std::cout << "TrackFitting: Initialized geometry for APA " << apa 
            //           << " Face " << face << std::endl;
            // std::cout << "  Offsets: T=" << offset_t << " U=" << offset_u 
            //           << " V=" << offset_v << " W=" << offset_w << std::endl;
            // std::cout << "  Slopes: T=" << slope_t 
            //           << " U=(" << slope_yu_zu.first << "," << slope_yu_zu.second << ")"
            //           << " V=(" << slope_yv_zv.first << "," << slope_yv_zv.second << ")"
            //           << " W=(" << slope_yw_zw.first << "," << slope_yw_zw.second << ")" << std::endl;
                      
        } catch (const std::exception& e) {
            std::cerr << "TrackFitting: Error initializing geometry for APA " << apa 
                      << " Face " << face << ": " << e.what() << std::endl;
        }
    }
    
    // std::cout << "TrackFitting: Geometry initialization complete. Processed " 
    //           << wpid_offsets.size() << " wire plane configurations." << std::endl;


}

IAnodePlane::pointer TrackFitting::get_anode(int apa_ident) const {
    if (!m_grouping) {
        std::cerr << "TrackFitting: No grouping available to get anode" << std::endl;
        return nullptr;
    }
    
    try {
        return m_grouping->get_anode(apa_ident);
    } catch (const std::exception& e) {
        std::cerr << "TrackFitting: Error getting anode " << apa_ident << ": " << e.what() << std::endl;
        return nullptr;
    }
}

std::map<int, IAnodePlane::pointer> TrackFitting::get_all_anodes() const {
    std::map<int, IAnodePlane::pointer> result;
    
    if (!m_grouping) {
        return result;
    }
    
    // Get all unique APAs from the clusters
    std::set<int> apa_idents;
    // Extract APAs from cluster's wire plane IDs
    auto wpids = m_grouping->wpids();
    for (const auto& wpid : wpids) {
        apa_idents.insert(wpid.apa());
    }
    
    // Get anode for each APA
    for (int apa_ident : apa_idents) {
        auto anode = get_anode(apa_ident);
        if (anode) {
            result[apa_ident] = anode;
        }
    }
    
    return result;
}

int TrackFitting::get_channel_for_wire(int apa, int face, int plane, int wire) const {
    m_cache_stats.total_lookups++;
    
    PlaneKey plane_key = std::make_tuple(apa, face, plane);
    
    // Check hot cache first (O(1) for frequently accessed planes)
    auto hot_it = m_hot_cache.find(plane_key);
    if (hot_it != m_hot_cache.end()) {
        if (wire >= 0 && wire < static_cast<int>(hot_it->second.size())) {
            m_cache_stats.hot_hits++;
            return hot_it->second[wire];
        }
        return -1; // Wire index out of bounds
    }
    
    // Check cold cache (individual wire lookups)
    WireKey wire_key = std::make_tuple(apa, face, plane, wire);
    auto cold_it = m_cold_cache.find(wire_key);
    if (cold_it != m_cold_cache.end()) {
        m_cache_stats.cold_hits++;

        // doc sbnd_xin/docs/pr/97 D2 -- read the channel BEFORE the promotion.
        // cache_entire_plane() erases every wire of this plane from
        // m_cold_cache (see its "Remove individual wire entries" loop), which
        // frees the std::map node `cold_it` points at.  The legacy
        // `return cold_it->second` after that call is a read of freed memory
        // (valgrind: "Invalid read of size 4 ... 48 bytes inside a block of
        // size 56 free'd", 3 contexts in wcdoctest-clus).  It is benign only
        // while the allocator has not handed the 56-byte node to someone else;
        // when it has, this returns a garbage channel number.  Not a knob: the
        // legacy read is undefined behaviour and the intended value is
        // unambiguous, so the fix is gated by an A/B instead (CLAUDE.md M13
        // precedent: unknobbed fix OK only if undefined AND gated).
        const int cached_channel = cold_it->second;

        // Update access count for this plane
        m_access_count[plane_key]++;

        // Promote to hot cache if threshold reached
        if (m_access_count[plane_key] >= HOT_THRESHOLD) {
            cache_entire_plane(apa, face, plane);
        }

        return cached_channel;
    }
    
    // Cache miss - fetch from anode and cache result
    int channel = fetch_channel_from_anode(apa, face, plane, wire);
    if (channel != -1) {
        m_cold_cache[wire_key] = channel;
        m_access_count[plane_key]++;
        m_cache_stats.cold_entries_count++;
    }
    
    return channel;
}

const std::vector<std::tuple<int, int, int>>& TrackFitting::get_wires_for_channel(int apa, int channel_number) const {
    // doc pdvd/28 round 2: memoised.  Both dQ/dx fits ask this once per 2D row
    // (up to ~90k rows per fit); the answer depends only on the fixed geometry.
    // The memo is valid for one grouping (the anodes are looked up through it):
    // a different grouping pointer, or none, empties it; a failed anode lookup
    // is never cached, so a call made before the grouping is set answers
    // "no wires" exactly as the unmemoised code did and leaves no trace.
    if (m_channel_wires_memo_grouping != m_grouping) {
        m_channel_wires_memo.clear();
        m_channel_wires_memo_grouping = m_grouping;
    }
    const long long memo_key = (static_cast<long long>(apa) << 32) ^ static_cast<unsigned int>(channel_number);
    auto memo_it = m_channel_wires_memo.find(memo_key);
    if (memo_it != m_channel_wires_memo.end()) return memo_it->second;

    std::vector<std::tuple<int, int, int>> result;
    
    auto anode = get_anode(apa);
    if (!anode) {
        static const std::vector<std::tuple<int, int, int>> no_wires;
        return no_wires;
    }
    
    // Get all wires for this channel (handles wrapped wires)
    auto wires = anode->wires(channel_number);
    
    for (const auto& wire : wires) {
        auto wpid = wire->planeid();
        result.emplace_back(wpid.face(), wpid.index(), wire->index());
    }
    
    return m_channel_wires_memo.emplace(memo_key, std::move(result)).first->second;
}

void TrackFitting::clear_cache() const {
    m_hot_cache.clear();
    m_cold_cache.clear();
    m_access_count.clear();
    m_cache_stats = {0, 0, 0, 0, 0};
}

TrackFitting::CacheStats TrackFitting::get_cache_stats() const {
    auto stats = m_cache_stats;
    stats.hot_planes_count = m_hot_cache.size();
    stats.cold_entries_count = m_cold_cache.size();
    return stats;
}

void TrackFitting::cache_entire_plane(int apa, int face, int plane) const {
    auto anode = get_anode(apa);
    if (!anode) return;
    
    const auto& faces = anode->faces();
    if (face >= static_cast<int>(faces.size()) || !faces[face]) return;
    
    const auto& planes = faces[face]->planes();
    if (plane >= static_cast<int>(planes.size())) return;
    
    const auto& wires = planes[plane]->wires();
    PlaneKey plane_key = std::make_tuple(apa, face, plane);
    
    // Cache entire plane (this is the "hot" cache promotion)
    auto& hot_vec = m_hot_cache[plane_key];
    hot_vec.resize(wires.size());
    for (size_t i = 0; i < wires.size(); ++i) {
        hot_vec[i] = wires[i]->channel();
    }
    
    // Remove individual wire entries from cold cache to save memory
    for (size_t i = 0; i < wires.size(); ++i) {
        WireKey wire_key = std::make_tuple(apa, face, plane, static_cast<int>(i));
        if (m_cold_cache.erase(wire_key)) {
            m_cache_stats.cold_entries_count--;
        }
    }
    
    m_cache_stats.hot_planes_count++;
    
    // std::cout << "TrackFitting: Promoted plane (" << apa << "," << face << "," << plane 
            //   << ") to hot cache with " << wires.size() << " wires" << std::endl;
}

int TrackFitting::fetch_channel_from_anode(int apa, int face, int plane, int wire) const {
    auto anode = get_anode(apa);
    if (!anode) return -1;
    
    const auto& faces = anode->faces();
    if (face >= static_cast<int>(faces.size()) || !faces[face]) return -1;
    
    const auto& planes = faces[face]->planes();
    if (plane >= static_cast<int>(planes.size())) return -1;
    
    const auto& wires = planes[plane]->wires();
    if (wire < 0 || wire >= static_cast<int>(wires.size())) return -1;

    return wires[wire]->channel();
}



void TrackFitting::prepare_data() {
    sync_from_graph();

    // Only process clusters whose charge data has not yet been loaded.
    // This allows incremental loading when associated clusters are added after
    // the main cluster has already been processed.
    // Cluster-id order: the dead-channel pass below FP-accumulates into shared
    // coords, so iteration order must be content-stable.
    std::set<Facade::Cluster*, PR::ClusterPtrCmp> new_clusters;
    for (auto& cluster : m_clusters) {
        if (m_loaded_clusters.find(cluster) == m_loaded_clusters.end()) {
            new_clusters.insert(cluster);
        }
    }
    if (new_clusters.empty()) return;
    m_shared_cells = {};   // new cells come in

    // Process every new Facade::Cluster
    for (auto& cluster : new_clusters) {
        // Get boundary range using get_uvwt_range which returns map<WirePlaneId, tuple<int,int,int,int>>
        auto uvwt_ranges = cluster->get_uvwt_range();
        
        // Get the grouping from the cluster
        auto grouping = cluster->grouping();
        
        // Process each wpid (wire plane ID) separately
        for (const auto& [wpid, range_tuple] : uvwt_ranges) {
            int apa = wpid.apa();
            int face = wpid.face();
            
            // Get the ranges for this wpid
            // auto [u_size, v_size, w_size, t_size] = range_tuple;
            
            // Get min/max values for this specific apa/face
            auto [u_min, v_min, w_min, t_min] = cluster->get_uvwt_min(apa, face);
            auto [u_max, v_max, w_max, t_max] = cluster->get_uvwt_max(apa, face);

            u_min -= 5; v_min -=5; w_min-=5;
            u_max += 5; v_max +=5; w_max+=5;
            t_min -= 20;
            t_max += 20;
            // std::cout << "U Limits: " << u_min << " " << u_max << std::endl;
            // std::cout << "V Limits: " << v_min << " " << v_max << std::endl;
            // std::cout << "W Limits: " << w_min << " " << w_max << std::endl;

            // Process each plane (0=U, 1=V, 2=W)
            for (int plane = 0; plane < 3; ++plane) {
                int wire_min, wire_max, time_min, time_max;
                
                // Set the wire range based on plane
                switch (plane) {
                    case 0: wire_min = u_min; wire_max = u_max; break;
                    case 1: wire_min = v_min; wire_max = v_max; break;
                    case 2: wire_min = w_min; wire_max = w_max; break;
                }
                time_min = t_min;
                time_max = t_max;
                
                // Get charge information for this plane
                auto charge_map = grouping->get_overlap_good_ch_charge(
                    time_min, time_max, wire_min, wire_max, apa, face, plane);
                
                // Process each charge entry
                for (const auto& [time_wire, charge_data] : charge_map) {
                    int time_slice = time_wire.first;
                    int wire_index = time_wire.second;
                    double charge = charge_data.first;
                    double charge_err = charge_data.second;

                    int channel = fetch_channel_from_anode(apa, face, plane, wire_index);

                    // Create key for m_charge_data
                    CoordReadout data_key(apa, time_slice, channel);
                    
                    int flag = 1; // Default flag for all-live-channel case
                    
                    // Check for negative charge
                    if (charge < 0) {
                        charge = 0;
                        charge_err = 1000;
                        flag = 2;
                    }
                    
                    // Save to m_charge_data and per-cluster cache
                    m_charge_data[data_key] = {charge, charge_err, flag};
                    m_cluster_charge_data[cluster][data_key] = {charge, charge_err, flag};
                }
            }
        }
    }

    for (auto& cluster : new_clusters) {
         // Get the grouping from the cluster
        auto grouping = cluster->grouping();
        // Handle dead channels - loop over all Facade::Blobs in cluster
        for (const auto* blob : cluster->children()) {
            auto wpid = blob->wpid();
            int apa = wpid.apa();
            int face = wpid.face();
            
            // Check each plane for dead channels
            for (int plane = 0; plane < 3; ++plane) {
                // Check if this plane is bad for this blob
                if (grouping->is_blob_plane_bad(blob, plane)) {
                    // Get blob properties
                    double blob_charge = blob->charge();
                    
                    // Get wire range for this plane
                    int wire_min, wire_max;
                    switch (plane) {
                        case 0: 
                            wire_min = blob->u_wire_index_min();
                            wire_max = blob->u_wire_index_max();
                            break;
                        case 1: 
                            wire_min = blob->v_wire_index_min();
                            wire_max = blob->v_wire_index_max();
                            break;
                        case 2: 
                            wire_min = blob->w_wire_index_min();
                            wire_max = blob->w_wire_index_max();
                            break;
                    }
                    
                    int num_wires = wire_max - wire_min;
                    if (num_wires <= 0) continue;

                    // Get time range — loop over ALL slices the blob spans (S1.8 fix)
                    int time_slice_min = blob->slice_index_min();
                    int time_slice_max = blob->slice_index_max();
                    int num_slices = time_slice_max - time_slice_min;
                    if (num_slices <= 0) num_slices = 1;
                    double charge_per_cell = blob_charge / (num_wires * num_slices);
                    double charge_err_per_cell = sqrt(pow(charge_per_cell * m_params.rel_charge_uncer, 2) + pow(m_params.add_charge_uncer, 2));

                    for (int time_slice = time_slice_min; time_slice < time_slice_max; ++time_slice) {
                    for (int wire_index = wire_min; wire_index < wire_max; ++wire_index) {
                        int channel = fetch_channel_from_anode(apa, face, plane, wire_index);
                        CoordReadout data_key(apa, time_slice, channel);

                        // Check if content exists
                        auto it = m_charge_data.find(data_key);

                        if (it == m_charge_data.end()) {
                            // No existing content
                            m_charge_data[data_key] = {charge_per_cell, charge_err_per_cell, 0};
                            m_cluster_charge_data[cluster][data_key] = {charge_per_cell, charge_err_per_cell, 0};
                        } else if (it->second.flag == 0) {
                            // Existing content with flag = 0
                            it->second.charge += charge_per_cell;
                            it->second.charge_err = sqrt(pow(it->second.charge_err, 2) + pow(charge_err_per_cell, 2));
                            m_cluster_charge_data[cluster][data_key] = it->second;
                        }
                        // If flag != 0, do nothing
                    }
                    }
                }
            }
        }
    }


    // §2.9: inflate charge_err for live pixels adjacent to dead channels.
    // Prototype: PR3DCluster_trajectory_fit.h:1813-1857.
    // Inflation factors: induction planes (U,V) × 5, collection plane (W) × 2.5.
    // This down-weights measurements near dead regions in the trajectory/dQ-dx fits.
    //
    // Strategy: collect dead-channel keys introduced by new_clusters this call only,
    // so that previously-loaded live pixels are not inflated a second time on
    // incremental prepare_data() calls.
    {
        std::set<CoordReadout> new_dead_keys;
        for (auto& cluster : new_clusters) {
            auto it = m_cluster_charge_data.find(cluster);
            if (it == m_cluster_charge_data.end()) continue;
            for (const auto& [key, meas] : it->second) {
                if (meas.flag == 0) new_dead_keys.insert(key);
            }
        }

        if (!new_dead_keys.empty()) {
            for (auto& [coord_key, meas] : m_charge_data) {
                if (meas.flag == 0 || meas.charge <= 0) continue;

                int apa  = coord_key.apa;
                int time = coord_key.time;
                int ch   = coord_key.channel;

                bool near_dead =
                    new_dead_keys.count(CoordReadout(apa, time, ch + 1)) > 0 ||
                    new_dead_keys.count(CoordReadout(apa, time, ch - 1)) > 0;
                if (!near_dead) continue;

                // Determine induction vs collection to pick the right factor.
                const auto& wire_info = get_wires_for_channel(apa, ch);
                if (wire_info.empty()) continue;
                int plane = std::get<1>(wire_info.front());  // (face, plane, wire)
                double factor = (plane < 2) ? 5.0 : 2.5;    // U/V induction × 5, W collection × 2.5
                meas.charge_err *= factor;
            }
        }
    }

    // std::cout << "Number of Measurements: " << m_charge_data.size() << std::endl;

    // Mark these clusters as loaded so future calls skip them.
    m_loaded_clusters.insert(new_clusters.begin(), new_clusters.end());
    m_charge_data_dirty = false;
}

void TrackFitting::collect_2D_charge(std::map<CoordReadout, ChargeMeasurement>& charge_2d_u, std::map<CoordReadout, ChargeMeasurement>& charge_2d_v, std::map<CoordReadout, ChargeMeasurement>& charge_2d_w, std::map<std::pair<int, int>, std::vector<std::tuple<int, int, int>>>& map_apa_ch_plane_wires){
    
    // Clear output maps
    charge_2d_u.clear();
    charge_2d_v.clear();
    charge_2d_w.clear();
    map_apa_ch_plane_wires.clear();
    
    // Track which (apa, channel) pairs we've already processed for geometry map
    // This avoids redundant lookups since geometry doesn't depend on time
    std::set<std::pair<int, int>> processed_apa_channel;
    
    // Step 1: Iterate through m_charge_data once to:
    //   a) Divide charges into U/V/W maps based on plane
    //   b) Collect unique (apa, channel) pairs for geometry processing
    for (const auto& [coord_key, charge_measurement] : m_charge_data) {
        int apa = coord_key.apa;
        int channel = coord_key.channel;
        
        // Mark this (apa, channel) for geometry processing
        auto apa_ch_pair = std::make_pair(apa, channel);
        processed_apa_channel.insert(apa_ch_pair);
        
        // Get wire information for this channel to determine plane
        const auto& wire_info = get_wires_for_channel(apa, channel);
        
        // Classify charge data by plane and store in appropriate map
        // A channel can map to multiple wires (wrapped wires), but they should be on same plane
        for (const auto& [face, plane, wire] : wire_info) {
            // Store in appropriate plane map based on plane index
            // Assuming plane: 0=U, 1=V, 2=W
            if (plane == 0) {
                charge_2d_u[coord_key] = charge_measurement;
            } else if (plane == 1) {
                charge_2d_v[coord_key] = charge_measurement;
            } else if (plane == 2) {
                charge_2d_w[coord_key] = charge_measurement;
            }
            
            // Only need to categorize once per channel
            break;
        }
    }
    
    // Step 2: Build geometry map efficiently - only process unique (apa, channel) pairs
    // This is time-independent, so we only need to do this once per channel
    for (const auto& apa_ch_pair : processed_apa_channel) {
        int apa = apa_ch_pair.first;
        int channel = apa_ch_pair.second;
        
        // Get all wires for this channel (handles wrapped wires)
        const auto& wire_info = get_wires_for_channel(apa, channel);
        
        // Store in map: (apa, channel) -> vector of (face, plane, wire)
        map_apa_ch_plane_wires[apa_ch_pair] = wire_info;
    }
}

void TrackFitting::fill_global_rb_map() {
    if (global_rb_map.size() != 0) return;
    m_shared_cells = {};

    // Pre-size the hash map based on already-built charge data to avoid rehashing.
    if (!m_charge_data.empty()) {
        global_rb_map.reserve(m_charge_data.size() * 2);
    }

    // Per-plane metadata computed once on first encounter of each (apa, face, plane).
    //   has_dead_wires: if false, is_blob_plane_bad() always returns false → skip it.
    //   hot_vec:        direct pointer into hot-cache vector for O(1) wire→channel lookup.
    struct PlaneInfo {
        bool has_dead_wires{false};
        const std::vector<int>* hot_vec{nullptr};
    };
    std::map<PlaneKey, PlaneInfo> plane_info_cache;

    auto clusters = m_grouping->children();

    // Single pass over all blobs.  Hot cache and dead-wire checks are performed
    // once per unique (apa, face, plane) and reused for all subsequent blobs.
    for (auto& cluster : clusters) {
        if (!cluster->get_scope_filter(cluster->get_default_scope())) continue;

        for (auto blob : cluster->children()) {
            if (!blob) continue;

            auto wpid = blob->wpid();
            int apa  = wpid.apa();
            int face = wpid.face();
            int time_slice = blob->slice_index_min();

            for (int plane = 0; plane < 3; ++plane) {
                PlaneKey pk = std::make_tuple(apa, face, plane);

                // On first encounter, warm the hot cache and check for dead wires.
                auto pi_it = plane_info_cache.find(pk);
                if (pi_it == plane_info_cache.end()) {
                    cache_entire_plane(apa, face, plane);
                    PlaneInfo pi;
                    pi.has_dead_wires = !m_grouping->get_dead_winds(apa, face, plane).empty();
                    auto ht = m_hot_cache.find(pk);
                    pi.hot_vec = (ht != m_hot_cache.end()) ? &ht->second : nullptr;
                    pi_it = plane_info_cache.emplace(pk, pi).first;
                }
                const PlaneInfo& pi = pi_it->second;

                // If the plane has dead wires, check whether this blob's slice is
                // mostly covered by them; otherwise skip the expensive per-wire scan.
                if (pi.has_dead_wires && m_grouping->is_blob_plane_bad(blob, plane)) continue;

                // Get wire bounds for this plane.
                int wire_min, wire_max;
                switch (plane) {
                    case 0: wire_min = blob->u_wire_index_min(); wire_max = blob->u_wire_index_max(); break;
                    case 1: wire_min = blob->v_wire_index_min(); wire_max = blob->v_wire_index_max(); break;
                    case 2: wire_min = blob->w_wire_index_min(); wire_max = blob->w_wire_index_max(); break;
                    default: continue;
                }
                if (wire_min >= wire_max) continue;

                // Wire → channel via O(1) hot-cache vector access.
                const std::vector<int>* hot_vec = pi.hot_vec;
                int hot_size = hot_vec ? static_cast<int>(hot_vec->size()) : 0;

                for (int wire_index = wire_min; wire_index < wire_max; ++wire_index) {
                    int channel;
                    if (hot_vec && wire_index < hot_size) {
                        channel = (*hot_vec)[wire_index];
                    } else {
                        channel = fetch_channel_from_anode(apa, face, plane, wire_index);
                    }
                    if (channel == -1) continue;

                    global_rb_map[CoordReadout(apa, time_slice, channel)].insert(blob);
                }
            }
        }
    }

    SPDLOG_LOGGER_TRACE(s_log, "Global RB Map filled with {} coordinate entries.", global_rb_map.size());

}

void TrackFitting::fill_fitted_charge_2d(
    const std::map<CoordReadout, std::pair<ChargeMeasurement, std::set<Coord2D>>>& map_U,
    const std::map<CoordReadout, std::pair<ChargeMeasurement, std::set<Coord2D>>>& map_V,
    const std::map<CoordReadout, std::pair<ChargeMeasurement, std::set<Coord2D>>>& map_W,
    const Eigen::VectorXd& pred_u, const Eigen::VectorXd& pred_v, const Eigen::VectorXd& pred_w,
    double rel_uncer_ind, double rel_uncer_col,
    double add_uncer_ind, double add_uncer_col)
{
    m_fitted_charge_2d.clear();

    // doc 30 round 3: seed pass, identical in meaning to the row flavour's --
    // see Parameters::proj_pad_wire.  Inert while proj_pad_wire < 0.
    ProjKeep pk;
    pk.on = (m_params.proj_pad_wire >= 0);
    if (pk.on) {
        pk.pad_w = static_cast<int>(m_params.proj_pad_wire);
        pk.pad_slices = m_params.proj_pad_time > 0 ? static_cast<int>(m_params.proj_pad_time) : 0;
        std::map<int, std::map<int, int>> nticks_map;
        if (m_grouping) nticks_map = m_grouping->get_nticks_per_slice();
        auto nticks_at = [&nticks_map](int apa, int face) {
            auto a = nticks_map.find(apa);
            if (a == nticks_map.end()) return 1;
            auto f = a->second.find(face);
            return f == a->second.end() ? 1 : f->second;
        };
        auto seed_plane = [&](const std::map<CoordReadout, std::pair<ChargeMeasurement, std::set<Coord2D>>>& plane_map,
                              const Eigen::VectorXd& pred_data, int plane_idx) {
            int idx = 0;
            for (const auto& [coord_key, result] : plane_map) {
                const int ridx = idx++;
                if (pred_data(ridx) == 0) continue;
                for (const auto& c2d : result.second) {
                    pk.seed(c2d.apa, c2d.face, plane_idx, c2d.wire, c2d.time,
                            nticks_at(c2d.apa, c2d.face));
                }
            }
        };
        seed_plane(map_U, pred_u, 0);
        seed_plane(map_V, pred_v, 1);
        seed_plane(map_W, pred_w, 2);
    }

    // Lambda to process one plane
    auto process_plane = [&](const std::map<CoordReadout, std::pair<ChargeMeasurement, std::set<Coord2D>>>& plane_map,
                             const Eigen::VectorXd& pred_data,
                             int plane_idx,
                             double rel_uncer, double add_uncer) {
        int idx = 0;
        for (const auto& [coord_key, result] : plane_map) {
            const int ridx = idx++;   // doc 30 r3: hoisted so a skipped row still advances
            const auto& measurement = result.first;
            const auto& coord_2d_set = result.second;

            // Un-whiten predicted charge
            double pred_charge = 0;
            if (measurement.charge > 0 && measurement.flag != 0) {
                double total_err = sqrt(pow(measurement.charge_err, 2)
                                      + pow(measurement.charge * rel_uncer, 2)
                                      + pow(add_uncer, 2));
                pred_charge = pred_data(ridx) * total_err;
            }

            // doc 30 r3: drop the whole row, global_rb_map probe included, when
            // no cell of it survives the pad.
            if (pk.on) {
                bool any = false;
                for (const auto& c2d : coord_2d_set) {
                    if (pk(c2d.apa, c2d.face, plane_idx, c2d.wire, c2d.time)) { any = true; break; }
                }
                if (!any) continue;
            }

            // Get cluster associations from global_rb_map
            std::set<Facade::Cluster*, PR::ClusterPtrCmp> clusters;
            auto rb_it = global_rb_map.find(coord_key);
            if (rb_it != global_rb_map.end()) {
                for (auto* blob : rb_it->second) {
                    auto* cl = blob->cluster();
                    if (cl) clusters.insert(cl);
                }
            }

            // Store for each Coord2D (handles wrapped wires with multiple face/wire)
            for (const auto& c2d : coord_2d_set) {
                if (!pk(c2d.apa, c2d.face, plane_idx, c2d.wire, c2d.time)) continue;
                APAFacePlane afp{c2d.apa, c2d.face, plane_idx};
                WireTime wt{c2d.wire, c2d.time};
                auto& entry = m_fitted_charge_2d[afp][wt];
                entry.charge = measurement.charge;
                entry.charge_err = measurement.charge_err;
                entry.pred_charge = pred_charge;
                entry.flag = measurement.flag;
                entry.clusters = clusters;
            }
        }
    };

    process_plane(map_U, pred_u, 0, rel_uncer_ind, add_uncer_ind);
    process_plane(map_V, pred_v, 1, rel_uncer_ind, add_uncer_ind);
    process_plane(map_W, pred_w, 2, rel_uncer_col, add_uncer_col);

    record_cluster_fitted_charge_2d();
}

// doc pdvd/28 round 2 (T2): row-table flavour for the single-track fit.  The
// body mirrors the map flavour above line for line; the rows arrive in the
// same CoordReadout order and each row's coords in the same Coord2D order.
void TrackFitting::fill_fitted_charge_2d(const std::array<std::vector<DqdxRow>, 3>& plane_rows,
                                         const std::vector<Coord2D>& coords,
                                         const Eigen::VectorXd& pred_u, const Eigen::VectorXd& pred_v, const Eigen::VectorXd& pred_w,
                                         double rel_uncer_ind, double rel_uncer_col,
                                         double add_uncer_ind, double add_uncer_col)
{
    m_fitted_charge_2d.clear();

    // doc 30 round 3: seed pass -- collect the cells the fit actually predicts
    // and dilate them by the configured pad.  Inert (and not even built) while
    // proj_pad_wire < 0, which is every detector's shipped configuration.
    ProjKeep pk;
    pk.on = (m_params.proj_pad_wire >= 0);
    if (pk.on) {
        pk.pad_w = static_cast<int>(m_params.proj_pad_wire);
        pk.pad_slices = m_params.proj_pad_time > 0 ? static_cast<int>(m_params.proj_pad_time) : 0;
        std::map<int, std::map<int, int>> nticks_map;
        if (m_grouping) nticks_map = m_grouping->get_nticks_per_slice();
        auto nticks_at = [&nticks_map](int apa, int face) {
            auto a = nticks_map.find(apa);
            if (a == nticks_map.end()) return 1;
            auto f = a->second.find(face);
            return f == a->second.end() ? 1 : f->second;
        };
        auto seed_plane = [&](const std::vector<DqdxRow>& rows,
                              const Eigen::VectorXd& pred_data, int plane_idx) {
            int idx = 0;
            for (const auto& row : rows) {
                const int ridx = idx++;
                // The RAW prediction, before the charge>0 && flag!=0 gate that
                // zeroes pred_charge -- see Parameters::proj_pad_wire.
                if (pred_data(ridx) == 0) continue;
                for (uint32_t ci = row.c0; ci < row.c1; ++ci) {
                    const auto& c2d = coords[ci];
                    pk.seed(c2d.apa, c2d.face, plane_idx, c2d.wire, c2d.time,
                            nticks_at(c2d.apa, c2d.face));
                }
            }
        };
        seed_plane(plane_rows[0], pred_u, 0);
        seed_plane(plane_rows[1], pred_v, 1);
        seed_plane(plane_rows[2], pred_w, 2);
    }

    auto process_plane = [&](const std::vector<DqdxRow>& rows,
                             const Eigen::VectorXd& pred_data,
                             int plane_idx,
                             double rel_uncer, double add_uncer) {
        int idx = 0;
        for (const auto& row : rows) {
            const int ridx = idx++;   // doc 30 r3: hoisted so a skipped row still advances
            const auto& measurement = row.meas;

            double pred_charge = 0;
            if (measurement.charge > 0 && measurement.flag != 0) {
                double total_err = sqrt(pow(measurement.charge_err, 2)
                                      + pow(measurement.charge * rel_uncer, 2)
                                      + pow(add_uncer, 2));
                pred_charge = pred_data(ridx) * total_err;
            }

            if (d30_census) {
                const uint32_t n = row.c1 - row.c0;
                d30_cells += n;
                if (pred_charge != 0) d30_cells_pred += n;
                if (pred_data(ridx) != 0) d30_cells_seed += n;
                if (measurement.charge > 0 && measurement.flag != 0) d30_cells_live += n;
            }

            // doc 30 r3: with the filter ON, drop the whole row -- including its
            // global_rb_map probe, 10.3 % of the job's flat profile -- when none
            // of its cells survive the pad.  Counted before this point so the
            // census denominator stays the full map.
            if (pk.on) {
                bool any = false;
                for (uint32_t ci = row.c0; ci < row.c1 && !any; ++ci) {
                    const auto& c2d = coords[ci];
                    any = pk(c2d.apa, c2d.face, plane_idx, c2d.wire, c2d.time);
                }
                if (!any) continue;
            }

            std::set<Facade::Cluster*, PR::ClusterPtrCmp> clusters;
            auto rb_it = global_rb_map.find(row.key);
            if (rb_it != global_rb_map.end()) {
                for (auto* blob : rb_it->second) {
                    auto* cl = blob->cluster();
                    if (cl) clusters.insert(cl);
                }
            }

            for (uint32_t ci = row.c0; ci < row.c1; ++ci) {
                const auto& c2d = coords[ci];
                if (!pk(c2d.apa, c2d.face, plane_idx, c2d.wire, c2d.time)) continue;
                if (d30_census) ++d30_cells_kept;
                APAFacePlane afp{c2d.apa, c2d.face, plane_idx};
                WireTime wt{c2d.wire, c2d.time};
                auto& entry = m_fitted_charge_2d[afp][wt];
                entry.charge = measurement.charge;
                entry.charge_err = measurement.charge_err;
                entry.pred_charge = pred_charge;
                entry.flag = measurement.flag;
                entry.clusters = clusters;
            }
        }
    };

    process_plane(plane_rows[0], pred_u, 0, rel_uncer_ind, add_uncer_ind);
    process_plane(plane_rows[1], pred_v, 1, rel_uncer_ind, add_uncer_ind);
    process_plane(plane_rows[2], pred_w, 2, rel_uncer_col, add_uncer_col);

    if (d30_census) {
        SPDLOG_LOGGER_DEBUG(s_log,
            "d30_fill_census: cells={} live={} predicted={} seed={} kept={} "
            "pred_frac={:.4f} live_frac={:.4f} seed_frac={:.4f} keep_frac={:.4f} "
            "pad_w={} pad_slices={} stored_this_fit={}",
            d30_cells, d30_cells_live, d30_cells_pred, d30_cells_seed, d30_cells_kept,
            d30_cells ? double(d30_cells_pred) / d30_cells : 0.0,
            d30_cells ? double(d30_cells_live) / d30_cells : 0.0,
            d30_cells ? double(d30_cells_seed) / d30_cells : 0.0,
            d30_cells ? double(d30_cells_kept) / d30_cells : 0.0,
            pk.on ? pk.pad_w : -1, pk.on ? pk.pad_slices : -1,
            m_fitted_charge_2d.size());
    }
    record_cluster_fitted_charge_2d();
}

void TrackFitting::build_dqdx_rows(const std::unordered_map<CoordReadout, ChargeMeasurement, CoordReadoutHash>& charge_source,
                                   std::array<std::vector<DqdxRow>, 3>& plane_rows,
                                   std::vector<Coord2D>& coords) const
{
    std::vector<const std::pair<const CoordReadout, ChargeMeasurement>*> ordered;
    ordered.reserve(charge_source.size());
    for (const auto& kv : charge_source) ordered.push_back(&kv);
    std::sort(ordered.begin(), ordered.end(),
              [](const std::pair<const CoordReadout, ChargeMeasurement>* a,
                 const std::pair<const CoordReadout, ChargeMeasurement>* b) { return a->first < b->first; });

    coords.clear();
    coords.reserve(ordered.size());
    for (auto& rows : plane_rows) rows.clear();
    const auto coord_equal = [](const Coord2D& a, const Coord2D& b) { return !(a < b) && !(b < a); };

    for (const auto* kv : ordered) {
        const CoordReadout& key = kv->first;
        const auto& wires_info = get_wires_for_channel(key.apa, key.channel);
        if (wires_info.empty()) continue; // Skip if no wire mapping found

        const uint32_t c0 = coords.size();
        int plane = -1; // asssuming all wires are from the same plane name ...
        for (const auto& wire_info : wires_info) {
            int face = std::get<0>(wire_info);
            plane = std::get<1>(wire_info);
            int wire = std::get<2>(wire_info);
            WirePlaneLayer_t plane_layer = (plane == 0) ? kUlayer : 
                                        (plane == 1) ? kVlayer : kWlayer;
            coords.emplace_back(key.apa, face, key.time, wire, key.channel, plane_layer);
        }
        // std::set<Coord2D> order and uniqueness.
        std::sort(coords.begin() + c0, coords.end());
        coords.erase(std::unique(coords.begin() + c0, coords.end(), coord_equal), coords.end());
        if (plane < 0 || plane > 2) {   // the switch stored nothing for other planes
            coords.erase(coords.begin() + c0, coords.end());
            continue;
        }
        plane_rows[plane].push_back({key, kv->second, c0, static_cast<uint32_t>(coords.size())});
    }
}

// doc pdvd/81
const TrackFitting::DqdxResponse* TrackFitting::get_dqdx_response(const Facade::Cluster* cluster) const
{
    for (const auto& r : m_dqdx_responses) {
        if (r.cluster == cluster) return &r;
    }
    return nullptr;
}

// pr_ml doc 79 (P4)
void TrackFitting::set_charge_clumps(const Facade::Cluster* cluster, std::vector<std::vector<WireCell::Point>> clumps)
{
    m_clump_charges.erase(cluster);
    if (clumps.empty()) { m_charge_clumps.erase(cluster); return; }
    m_charge_clumps[cluster] = std::move(clumps);
}

const std::vector<double>* TrackFitting::get_clump_charges(const Facade::Cluster* cluster) const
{
    auto it = m_clump_charges.find(cluster);
    return it == m_clump_charges.end() ? nullptr : &it->second;
}

// doc pdvd/81
Eigen::VectorXd TrackFitting::masked_response_prediction(const Eigen::SparseMatrix<double>& R,
                                                         const Eigen::VectorXd& pos,
                                                         const std::vector<char>& col_mask,
                                                         const std::vector<double>& row_scale)
{
    Eigen::VectorXd masked = Eigen::VectorXd::Zero(pos.size());
    const Eigen::Index nmask = static_cast<Eigen::Index>(col_mask.size());
    for (Eigen::Index k = 0; k < pos.size() && k < nmask; ++k) {
        if (col_mask[k]) masked(k) = pos(k);
    }
    Eigen::VectorXd out = Eigen::VectorXd::Zero(R.rows());
    if (pos.size() == R.cols()) out = R * masked;
    const Eigen::Index nscale = static_cast<Eigen::Index>(row_scale.size());
    for (Eigen::Index i = 0; i < out.size(); ++i) {
        out(i) *= (i < nscale) ? row_scale[i] : 0.0;
    }
    return out;
}

// pr_ml doc 87b (Xin 2026-11-22, "Same, all four solves"): the normal equations of the
// four solves are symmetric positive (semi-)definite; CG with an incomplete-Cholesky
// preconditioner is the solver for that class (BiCGSTAB at machine-epsilon tolerance
// ran to its cap on the slow FD-HD event and returned a wrong answer).
bool TrackFitting::spd_cg_ic_solve(const Eigen::SparseMatrix<double>& A, const Eigen::VectorXd& b,
                                   const Eigen::VectorXd& x0, double tol,
                                   Eigen::VectorXd& x, long& iters, double& err)
{
    x = x0; iters = 0; err = 0;
    if (A.rows() == 0 || A.rows() != A.cols() || A.rows() != b.size() || x0.size() != b.size()) return false;
    // IncompleteCholesky reads the first stored entry of each lower column as its diagonal:
    // store every diagonal explicitly (a zero where A has none; the values are unchanged).
    // A second copy of the matrix is made only if one is missing.
    bool every_diagonal = A.isCompressed();
    for (Eigen::Index i = 0; every_diagonal && i < A.rows(); ++i) {
        const int* lo = A.innerIndexPtr() + A.outerIndexPtr()[i];
        const int* hi = A.innerIndexPtr() + A.outerIndexPtr()[i + 1];
        every_diagonal = std::binary_search(lo, hi, static_cast<int>(i));
    }
    Eigen::SparseMatrix<double> with_diagonal;
    if (!every_diagonal) {
        with_diagonal = A;
        for (Eigen::Index i = 0; i < with_diagonal.rows(); ++i) with_diagonal.coeffRef(i, i) += 0.0;
        with_diagonal.makeCompressed();
    }
    const Eigen::SparseMatrix<double>& As = every_diagonal ? A : with_diagonal;
    Eigen::ConjugateGradient<Eigen::SparseMatrix<double>, Eigen::Lower | Eigen::Upper, FastIncompleteCholesky> cg;   // pr_ml doc 92 O851
    cg.setTolerance(tol);
    cg.compute(As);
    if (cg.info() != Eigen::Success) return false;
    Eigen::VectorXd xs = cg.solveWithGuess(b, x0);
    iters = (long) cg.iterations();
    err = cg.error();
    if (!std::isfinite(err) || !xs.allFinite()) return false;
    x = xs;   // converged, or stopped at the cap with a finite answer (CG's error() says which)
    return true;
}

// pr_ml doc 110 (Xin, 2026-12-23): the answer of a charge solve that stopped before it had converged is used as it
// is; say so in the log if the error left is above 1e-10 (DqdxSolveWarning.h).  Log only.
static void warn_dqdx_not_converged(const char* fit, int cluster, const char* solver, long unknowns, long iterations,
                                    double error, double tolerance)
{
    SPDLOG_LOGGER_WARN(s_log,
                       "dQ/dx {} fit, cluster {}: {} stopped after {} iterations before it converged (relative error {:.3g}, "
                       "tolerance {:.3g}, {} unknowns); its charges are used as they are",
                       fit, cluster, solver, iterations, error, tolerance, unknowns);
}

void TrackFitting::record_cluster_fitted_charge_2d()
{
    // Persist this cluster's cells so they survive when the next
    // do_multi_tracking(..., &other_cluster) clears m_fitted_charge_2d.
    if (m_cluster_filter) {
        // doc pr/109 §8: identity is the CLUSTER POINTER, not its ident.  The
        // previous ident-keyed map made two live clusters sharing an ident
        // compare equal and discarded the earlier snapshot whole (uBooNE
        // 5384-6528: the main cluster lost all 2141 cells of prediction).
        // Capture order is deterministic -- it is the order the visitor fits
        // clusters in -- and assemble_fitted_charge_2d() re-sorts by ident
        // before merging, so the merged map keeps its old ordering guarantee.
        auto held = std::find_if(m_cluster_fitted_charge_2d.begin(), m_cluster_fitted_charge_2d.end(),
                                 [this](const ClusterFitted2D& e) { return e.cluster == m_cluster_filter; });
        if (held != m_cluster_fitted_charge_2d.end()) {
            held->cells = m_fitted_charge_2d;   // re-fit of the same cluster: latest wins
        }
        else {
            const int ident = m_cluster_filter->get_cluster_id();
            for (const auto& e : m_cluster_fitted_charge_2d) {
                if (e.ident != ident) continue;
                SPDLOG_LOGGER_WARN(s_log,
                    "fill_fitted_charge_2d: cluster ident {} is shared by two live clusters; "
                    "both snapshots are kept ({} plane group(s) held)",
                    ident, e.cells.size());
                break;
            }
            m_cluster_fitted_charge_2d.push_back({m_cluster_filter, ident, m_fitted_charge_2d});
        }
    }
}

void TrackFitting::add_fitted_charge_2d_snapshot(Facade::Cluster* cluster, int ident, int pass,
                                                 const std::map<APAFacePlane, std::map<WireTime, FittedCharge2D>>& cells)
{
    // doc pdvd/42: the STM tagger's hand-off holder.  One entry per fitted
    // PASS, in the order the passes were fitted; a cluster fitted forward and
    // backward contributes two entries that differ in `pass` and in `cells`.
    m_cluster_fitted_charge_2d.push_back({cluster, ident, cells, pass});
}

void TrackFitting::add_fitted_charge_2d_snapshot(Facade::Cluster* cluster, int ident, int pass,
                                                 std::map<APAFacePlane, std::map<WireTime, FittedCharge2D>>&& cells)
{
    // doc 30 (memory): identical to the const& overload above except that the
    // caller's map is moved in rather than copied.  The STM tagger held every
    // pass's cell map twice at the hand-off (once in m_acc_pass_snapshots, once
    // here); on PDHD 029107/18 that second copy was 1.97 GB of live heap.
    m_cluster_fitted_charge_2d.push_back({cluster, ident, std::move(cells), pass});
}

void TrackFitting::assemble_fitted_charge_2d()
{
    m_fitted_charge_2d.clear();
    // doc pr/109 §8: walk in (ident, capture index) order.  The snapshots are
    // held in capture order now, but the merge below is last-writer-wins on
    // cells claimed by more than one cluster, so the walk order decides
    // pred_charge and must not depend on anything run-dependent (doc pr/28
    // §4.3: a pointer-ordered walk moved 10.2% of cells between two runs).
    // std::stable_sort keeps capture order within one ident.
    std::vector<const ClusterFitted2D*> ordered;
    ordered.reserve(m_cluster_fitted_charge_2d.size());
    for (const auto& e : m_cluster_fitted_charge_2d) ordered.push_back(&e);
    std::stable_sort(ordered.begin(), ordered.end(),
                     [](const ClusterFitted2D* a, const ClusterFitted2D* b) { return a->ident < b->ident; });
    for (const auto* entry : ordered) {
        const auto& afp_map = entry->cells;
        for (const auto& [afp, wt_map] : afp_map) {
            auto& dst = m_fitted_charge_2d[afp];
            for (const auto& [wt, fc] : wt_map) {
                // Last-writer-wins on cross-cluster overlap.  charge/charge_err
                // depend only on the readout (not the cluster), so the overwrite
                // is benign; pred_charge is NOT -- a satellite cluster holding a
                // main-cluster cell in its padded bounding box predicts 0 there
                // and, having the higher ident, wins.  Writers that need the
                // prediction a named cluster's own fit produced must read
                // get_cluster_fitted_charge_2d() instead (doc pr/109 §8).
                dst[wt] = fc;
            }
        }
    }
}

void TrackFitting::merge_fitted_charge_2d(const std::map<APAFacePlane, std::map<WireTime, FittedCharge2D>>& other)
{
    for (const auto& [afp, wt_map] : other) {
        auto& dst = m_fitted_charge_2d[afp];
        for (const auto& [wt, fc] : wt_map) {
            // Last-writer-wins, matching assemble_fitted_charge_2d.
            dst[wt] = fc;
        }
    }
}

// ============================================================================
// Helper functions for organize_segments_path methods
// ============================================================================

void TrackFitting::check_and_reset_close_vertices() {
    if (!m_graph) return;

    for (const auto& ed : get_segment_edges()) {
        auto& edge_bundle = (*m_graph)[ed];
        auto segment = edge_bundle.segment;
        if (!segment) continue;

        // Get vertices connected to this segment
        auto vd1 = boost::source(ed, *m_graph);
        auto vd2 = boost::target(ed, *m_graph);
        auto& v1_bundle = (*m_graph)[vd1];
        auto& v2_bundle = (*m_graph)[vd2];
        auto start_v = v1_bundle.vertex;
        auto end_v = v2_bundle.vertex;
        
        if (!start_v || !end_v) continue;
        
        // Determine which vertex corresponds to which end of the segment
        const auto& segment_wcpts = segment->wcpts();
        if (segment_wcpts.empty()) continue;
        
        // Check vertex ordering by comparing with segment endpoints
        // Use wcpt().point to determine which vertex matches the segment's front/back
        double dist_start_front = (start_v->wcpt().point - segment_wcpts.front().point).magnitude();
        double dist_start_back  = (start_v->wcpt().point - segment_wcpts.back().point).magnitude();

        // std::cout << "Vertex Distance Check: " << start_v->wcpt().point << " to front " << segment_wcpts.front().point << " = " << dist_start_front/units::cm << " cm, to back " << segment_wcpts.back().point << " = " << dist_start_back/units::cm << " cm" << std::endl;

        // If start_v is closer to the back, swap
        if (dist_start_back < dist_start_front) {
            std::swap(start_v, end_v);
            std::swap(vd1, vd2);
        }
        
        // Check if vertices are too close together
        double vertex_distance = sqrt(
            pow(start_v->fit().point.x() - end_v->fit().point.x(), 2) +
            pow(start_v->fit().point.y() - end_v->fit().point.y(), 2) +
            pow(start_v->fit().point.z() - end_v->fit().point.z(), 2)
        );
        
        if (vertex_distance < 0.01 * units::cm) {
            if (m_vtx_dump) {   // pr_ml O310 vertex dump (debug only)
                fputs(PR::vtx_dump_reset_line(m_traj_dump_call, segment->get_graph_index(), start_v->get_graph_index(),
                                              end_v->get_graph_index(), vertex_distance, boost::degree(vd1, *m_graph),
                                              boost::degree(vd2, *m_graph)).c_str(), m_vtx_dump);
            }
            // Reset vertices to original points if they are endpoints (degree 1)
            if (boost::degree(vd1, *m_graph) == 1) {
                PR::Fit start_fit = start_v->fit();
                start_fit.point = start_v->wcpt().point;
                start_v->fit(start_fit);
            }
            if (boost::degree(vd2, *m_graph) == 1) {
                PR::Fit end_fit = end_v->fit();
                end_fit.point = end_v->wcpt().point;
                end_v->fit(end_fit);
            }
            // doc pr/28 T6: do NOT rebuild the segment's fits here.  The prototype
            // (multi_track_fitting.h:1383-1392, and again at :1158) resets only the
            // two vertex fit points and leaves the fitted trajectory alone.
            // Replacing fits() with the two endpoints discarded every interior
            // point, and since organize_segments_path_{2nd,3rd} rebuild curr_pts
            // from segment->fits() (:1358-1361), the segment came back as a
            // straight line between its vertices.  Both organisers already take
            // their endpoints from the vertex fits (:1384-1401), so the
            // consistency this was reaching for is provided downstream anyway.
            SPDLOG_LOGGER_TRACE(s_log,
                                "check_and_reset_close_vertices: vertices {} cm apart on a "
                                "segment with {} fit point(s); vertex points reset, trajectory kept",
                                vertex_distance / units::cm, segment->fits().size());
        }
    }
}

bool TrackFitting::get_ordered_segment_vertices(
    std::shared_ptr<PR::Segment> segment,
    const PR::edge_descriptor& ed,
    std::shared_ptr<PR::Vertex>& start_v,
    std::shared_ptr<PR::Vertex>& end_v,
    PR::node_descriptor& vd1,
    PR::node_descriptor& vd2
) {
    if (!m_graph || !segment) return false;
    
    // Get vertices connected to this segment
    vd1 = boost::source(ed, *m_graph);
    vd2 = boost::target(ed, *m_graph);
    auto& v1_bundle = (*m_graph)[vd1];
    auto& v2_bundle = (*m_graph)[vd2];
    start_v = v1_bundle.vertex;
    end_v = v2_bundle.vertex;
    
    if (!start_v || !end_v) return false;
    
    // Determine which vertex corresponds to which end of the segment
    const auto& segment_wcpts = segment->wcpts();
    if (segment_wcpts.empty()) return false;
    
    // Use wcpt().point to determine which vertex matches the segment's front/back
    double dist_start_front = (start_v->wcpt().point - segment_wcpts.front().point).magnitude();
    double dist_start_back  = (start_v->wcpt().point - segment_wcpts.back().point).magnitude();

    // std::cout << "Vertex Distance Check 1: " << start_v->wcpt().point << " to front " << segment_wcpts.front().point << " = " << dist_start_front/units::cm << " cm, to back " << segment_wcpts.back().point << " = " << dist_start_back/units::cm << " cm" << std::endl;

    // If start_v is closer to the back, swap
    if (dist_start_back < dist_start_front) {
        std::swap(start_v, end_v);
        std::swap(vd1, vd2);
    }
    
    return true;
}

std::vector<PR::Fit> TrackFitting::generate_fits_with_projections(
    std::shared_ptr<PR::Segment> segment,
    const std::vector<WireCell::Point>& pts
) {
    std::vector<PR::Fit> fits;
    if (!segment || pts.empty()) return fits;
    
    auto cluster = segment->cluster();
    const auto transform = m_pcts->pc_transform(cluster->get_scope_transform(cluster->get_default_scope()));
    double cluster_t0 = cluster->get_cluster_t0();
    
    for (size_t i = 0; i != pts.size(); i++) {
        PR::Fit fit;
        fit.point = pts.at(i);
        fit.dQ = 0;
        fit.dx = -1;
        fit.reduced_chi2 = 0;
        
        // Generate 2D projections
        auto test_wpid = m_dv->contained_by(pts.at(i));
        if (test_wpid.apa() != -1 && test_wpid.face() != -1) {
            int apa = test_wpid.apa();
            int face = test_wpid.face();
            
            auto p_raw = transform->backward(pts.at(i), cluster_t0, face, apa);
            WirePlaneId wpid(kAllLayers, face, apa);
            auto offset_it = wpid_offsets.find(wpid);
            auto slope_it = wpid_slopes.find(wpid);
            
            if (offset_it != wpid_offsets.end() && slope_it != wpid_slopes.end()) {
                auto offset_t = std::get<0>(offset_it->second);
                auto offset_u = std::get<1>(offset_it->second);
                auto offset_v = std::get<2>(offset_it->second);
                auto offset_w = std::get<3>(offset_it->second);
                auto slope_x = std::get<0>(slope_it->second);
                auto slope_yu = std::get<1>(slope_it->second).first;
                auto slope_zu = std::get<1>(slope_it->second).second;
                auto slope_yv = std::get<2>(slope_it->second).first;
                auto slope_zv = std::get<2>(slope_it->second).second;
                auto slope_yw = std::get<3>(slope_it->second).first;
                auto slope_zw = std::get<3>(slope_it->second).second;
                
                fit.pu = offset_u + (slope_yu * p_raw.y() + slope_zu * p_raw.z());
                fit.pv = offset_v + (slope_yv * p_raw.y() + slope_zv * p_raw.z());
                fit.pw = offset_w + (slope_yw * p_raw.y() + slope_zw * p_raw.z());
                fit.pt = offset_t + slope_x * p_raw.x();
                fit.paf = std::make_pair(apa, face);
            }
        }
        
        fits.push_back(fit);
    }
    
    return fits;
}

void TrackFitting::organize_segments_path_3rd(double step_size){
    if (!m_graph) return;

    // First pass: check for vertices that are too close together
    check_and_reset_close_vertices();

    // Second pass: organize segments path with uniform step size
    for (const auto& ed : get_segment_edges()) {
        auto& edge_bundle = (*m_graph)[ed];
        auto segment = edge_bundle.segment;
        if (!segment) continue;

        // Get ordered vertices
        std::shared_ptr<PR::Vertex> start_v, end_v;
        PR::node_descriptor vd1, vd2;
        if (!get_ordered_segment_vertices(segment, ed, start_v, end_v, vd1, vd2)) continue;
        
        // Check if vertices are endpoints (degree == 1)
        bool flag_startv_end = (boost::degree(vd1, *m_graph) == 1);
        bool flag_endv_end = (boost::degree(vd2, *m_graph) == 1);
        
        std::vector<WireCell::Point> pts, curr_pts;

        // Get current fitted path from the segment.
        //
        // doc pdvd/30 round 2 described a degenerate state here: once fits()
        // has collapsed to its two endpoint vertices it carries no shape, yet
        // it is still non-empty, so this test keeps it and the (bent) wcpts()
        // path held in the same object is never consulted -- the pass resamples
        // a straight chord.  `traj_degenerate_wcpts_fallback` guarded an opt-in
        // fallback to wcpts() for that one state.  RETIRED by owner decision
        // 2026-09-03 (doc pdvd/31 round 6): on the event it was built for it is
        // inert -- the charge check drops the arm either way -- it was never
        // enabled in any detector's config, and it is not the fix for the
        // symptom (doc pdvd/30 attributed that to fit_exclusion contention with
        // a duplicated segment; doc pdvd/45 traced it to update_association
        // comparing a raw-frame cell against t0-corrected segment clouds, knob
        // excl_t0_frame).  Retiring restores the single legacy test.
        const bool use_wcpts = segment->fits().empty();

        if (!use_wcpts) {
            for (const auto& fit : segment->fits()) {
                curr_pts.push_back(fit.point);
            }
        } else {
            // No fits at all, or (knob on) a degenerate fits(): use wcpts
            for (const auto& wcpt : segment->wcpts()) {
                curr_pts.push_back(wcpt.point);
            }
        }

        // doc pdvd/30 follow-up: env-gated (WCT_DQDX_DROP_DEBUG=1), source of
        // curr_pts BEFORE examine_end_ps_vec, to see whether a segment enters
        // this pass already empty (never populated by an earlier round) or
        // gets drained here.  No config knob, no behavior change.
        {
            static const bool debug_seg_drop = (getenv("WCT_DQDX_DROP_DEBUG") != nullptr);
            if (debug_seg_drop) {
                const int cid = segment->cluster() ? segment->cluster()->get_cluster_id() : -1;
                const int gi = static_cast<int>(segment->get_graph_index());
                SPDLOG_LOGGER_DEBUG(s_log,
                    "organize_segments_path_3rd: segment gi={} cluster={} pre-examine curr_pts={} "
                    "(from {}), fits_size={}, wcpts_size={}",
                    gi, cid, curr_pts.size(),
                    use_wcpts ? "wcpts" : "fits",
                    segment->fits().size(), segment->wcpts().size());
            }
        }

        // Examine end points
        curr_pts = examine_end_ps_vec(segment, curr_pts, flag_startv_end, flag_endv_end);

        // If all fit points collapsed to the same location (degenerate 2-point segment),
        // fall back to the vertex wcpt positions so downstream logic sees a real extent.
        if (curr_pts.size() <= 1 ||
            (curr_pts.front() - curr_pts.back()).magnitude() < 0.01 * units::cm) {
            curr_pts.clear();
            curr_pts.push_back(start_v->fit().point);
            curr_pts.push_back(end_v->fit().point);
        }

        WireCell::Point start_p, end_p;

        // Update start vertex fit to match the segment endpoint (or use fixed fit)
        if (!start_v->fit().flag_fix) {
            start_p = curr_pts.front();
            PR::Fit sf = start_v->fit();
            sf.point = start_p;
            start_v->fit(sf);
        } else {
            start_p = start_v->fit().point;
        }

        // Update end vertex fit to match the segment endpoint (or use fixed fit)
        if (!end_v->fit().flag_fix) {
            end_p = curr_pts.back();
            PR::Fit ef = end_v->fit();
            ef.point = end_p;
            end_v->fit(ef);
        } else {
            end_p = end_v->fit().point;
        }

        // Build points with uniform step size
        pts.push_back(start_p);
        double extra_dis = 0;
        
        for (size_t i = 0; i != curr_pts.size(); i++) {
            WireCell::Point p1 = curr_pts.at(i);
            
            double dis_end = sqrt(pow(p1.x() - end_p.x(), 2) + pow(p1.y() - end_p.y(), 2) + pow(p1.z() - end_p.z(), 2));
            if (dis_end + steady_mm() < step_size) continue;
            
            double dis_prev = sqrt(pow(p1.x() - pts.back().x(), 2) + pow(p1.y() - pts.back().y(), 2) + pow(p1.z() - pts.back().z(), 2));
            
            if (dis_prev + extra_dis > step_size) {
                extra_dis += dis_prev;
                while (extra_dis > step_size) {
                    if (dis_prev <= 0) break;  // guard against zero-length segment
                    WireCell::Point tmp_p(
                        pts.back().x() + (p1.x() - pts.back().x()) / dis_prev * step_size,
                        pts.back().y() + (p1.y() - pts.back().y()) / dis_prev * step_size,
                        pts.back().z() + (p1.z() - pts.back().z()) / dis_prev * step_size
                    );
                    pts.push_back(tmp_p);
                    dis_prev = sqrt(pow(p1.x() - pts.back().x(), 2) + pow(p1.y() - pts.back().y(), 2) + pow(p1.z() - pts.back().z(), 2));
                    extra_dis -= step_size;
                }
            } else if (dis_prev + extra_dis < step_size) {
                extra_dis += dis_prev;
                continue;
            } else {
                pts.push_back(p1);
                extra_dis = 0;
            }
        }
        
        // Handle end point properly
        {
            double dis1 = sqrt(pow(pts.back().x() - end_p.x(), 2) + pow(pts.back().y() - end_p.y(), 2) + pow(pts.back().z() - end_p.z(), 2));
            
            if (dis1 + steady_mm() < step_size * 0.6) {
                if (pts.size() <= 1) {
                    // Do nothing
                } else {
                    double dis2 = sqrt(pow(pts.back().x() - pts.at(pts.size()-2).x(), 2) +
                                     pow(pts.back().y() - pts.at(pts.size()-2).y(), 2) +
                                     pow(pts.back().z() - pts.at(pts.size()-2).z(), 2));
                    if (dis2 > 0) {  // guard against zero-length segment (duplicate consecutive points)
                        double dis3 = (dis1 + dis2) / 2.0;

                        WireCell::Point tmp_p(
                            pts.at(pts.size()-2).x() + (pts.back().x() - pts.at(pts.size()-2).x()) / dis2 * dis3,
                            pts.at(pts.size()-2).y() + (pts.back().y() - pts.at(pts.size()-2).y()) / dis2 * dis3,
                            pts.at(pts.size()-2).z() + (pts.back().z() - pts.at(pts.size()-2).z()) / dis2 * dis3
                        );
                        pts.pop_back();
                        pts.push_back(tmp_p);
                    }
                }
            } else if (dis1 + steady_mm() > step_size * 1.6) {
                int npoints = std::round(dis1 / step_size + steady_frac());
                WireCell::Point p_save = pts.back();
                for (int j = 0; j + 1 < npoints; j++) {
                    WireCell::Point p(
                        p_save.x() + (end_p.x() - p_save.x()) / npoints * (j + 1),
                        p_save.y() + (end_p.y() - p_save.y()) / npoints * (j + 1),
                        p_save.z() + (end_p.z() - p_save.z()) / npoints * (j + 1)
                    );
                    pts.push_back(p);
                }
            }
            
            pts.push_back(end_p);
        }
        
        // Ensure there is no single point
        if (pts.size() == 1) {
            pts.push_back(end_p);
        }
        
        // Generate 2D projections and store fit points in the segment
        segment->fits(generate_fits_with_projections(segment, pts));
    }
}

void TrackFitting::organize_segments_path_2nd(double low_dis_limit, double end_point_limit){
    if (!m_graph) return;

    // First pass: check for vertices that are too close together
    check_and_reset_close_vertices();

    // Second pass: organize segments path with 2D projection
    for (const auto& ed : get_segment_edges()) {
        auto& edge_bundle = (*m_graph)[ed];
        auto segment = edge_bundle.segment;
        if (!segment) continue;

        // Get ordered vertices
        std::shared_ptr<PR::Vertex> start_v, end_v;
        PR::node_descriptor vd1, vd2;
        if (!get_ordered_segment_vertices(segment, ed, start_v, end_v, vd1, vd2)) continue;
        
        // Check if vertices are endpoints (degree == 1)
        bool flag_startv_end = (boost::degree(vd1, *m_graph) == 1);
        bool flag_endv_end = (boost::degree(vd2, *m_graph) == 1);
        
        std::vector<WireCell::Point> pts, curr_pts;
        
        // Get current fitted path from the segment
        if (!segment->fits().empty()) {
            for (const auto& fit : segment->fits()) {
                curr_pts.push_back(fit.point);
            }
        } else {
            // If no fits, use original wcpts
            for (const auto& wcpt : segment->wcpts()) {
                curr_pts.push_back(wcpt.point);
            }
        }


        // Examine end points
        curr_pts = examine_end_ps_vec(segment, curr_pts, flag_startv_end, flag_endv_end);

        // If all fit points collapsed to the same location (degenerate 2-point segment),
        // fall back to the vertex wcpt positions so downstream logic sees a real extent.
        if (curr_pts.size() <= 1 ||
            (curr_pts.front() - curr_pts.back()).magnitude() < 0.01 * units::cm) {
            curr_pts.clear();
            curr_pts.push_back(start_v->fit().point);
            curr_pts.push_back(end_v->fit().point);
        }

        WireCell::Point start_p, end_p;

        // Process start vertex
        if (!start_v->fit().flag_fix) {
            start_p = curr_pts.front();

            if (flag_startv_end) {
                WireCell::Point p2 = curr_pts.front();
                double dis1 = 0;
                for (auto it = curr_pts.begin(); it != curr_pts.end(); it++) {
                    p2 = *it;
                    dis1 = sqrt(pow(start_p.x() - p2.x(), 2) + pow(start_p.y() - p2.y(), 2) + pow(start_p.z() - p2.z(), 2));
                    if (dis1 + steady_mm() > low_dis_limit) break;
                }
                if (dis1 != 0) {
                    start_p = WireCell::Point(
                        start_p.x() + (start_p.x() - p2.x()) / dis1 * end_point_limit,
                        start_p.y() + (start_p.y() - p2.y()) / dis1 * end_point_limit,
                        start_p.z() + (start_p.z() - p2.z()) / dis1 * end_point_limit
                    );
                }
            }

            // Set fit point for start vertex
            PR::Fit start_fit = start_v->fit();
            start_fit.point = start_p;
            start_v->fit(start_fit);
        } else {
            start_p = start_v->fit().point;
        }

        // Process end vertex
        if (!end_v->fit().flag_fix) {
            end_p = curr_pts.back();
            
            if (flag_endv_end) {
                WireCell::Point p2 = curr_pts.back();
                double dis1 = 0;
                for (auto it = curr_pts.rbegin(); it != curr_pts.rend(); it++) {
                    p2 = *it;
                    dis1 = sqrt(pow(end_p.x() - p2.x(), 2) + pow(end_p.y() - p2.y(), 2) + pow(end_p.z() - p2.z(), 2));
                    if (dis1 + steady_mm() > low_dis_limit) break;
                }
                if (dis1 != 0) {
                    end_p = WireCell::Point(
                        end_p.x() + (end_p.x() - p2.x()) / dis1 * end_point_limit,
                        end_p.y() + (end_p.y() - p2.y()) / dis1 * end_point_limit,
                        end_p.z() + (end_p.z() - p2.z()) / dis1 * end_point_limit
                    );
                }
            }
            
            // Set fit point for end vertex
            PR::Fit end_fit = end_v->fit();
            end_fit.point = end_p;
            end_v->fit(end_fit);
        } else {
            end_p = end_v->fit().point;
        }
        
        // Build the middle points
        pts.push_back(start_p);
        for (size_t i = 0; i != curr_pts.size(); i++) {
            WireCell::Point p1 = curr_pts.at(i);
            double dis = low_dis_limit;
            double dis1 = sqrt(pow(p1.x() - end_p.x(), 2) + pow(p1.y() - end_p.y(), 2) + pow(p1.z() - end_p.z(), 2));
            if (pts.size() > 0) {
                dis = sqrt(pow(p1.x() - pts.back().x(), 2) + pow(p1.y() - pts.back().y(), 2) + pow(p1.z() - pts.back().z(), 2));
            }
            
            if (dis1 + steady_mm() < low_dis_limit * 0.8) {
                continue;
            } else if (dis + steady_mm() < low_dis_limit * 0.8) {
                continue;
            } else if (dis + steady_mm() < low_dis_limit * 1.6) {
                pts.push_back(p1);
            } else {
                int npoints = std::round(dis / low_dis_limit + steady_frac());
                WireCell::Point p_save = pts.back();
                for (int j = 0; j != npoints; j++) {
                    WireCell::Point p(
                        p_save.x() + (p1.x() - p_save.x()) / npoints * (j + 1),
                        p_save.y() + (p1.y() - p_save.y()) / npoints * (j + 1),
                        p_save.z() + (p1.z() - p_save.z()) / npoints * (j + 1)
                    );
                    pts.push_back(p);
                }
            }
        }
        
        // Handle final connection to end point
        {
            double dis1 = sqrt(pow(pts.back().x() - end_p.x(), 2) + pow(pts.back().y() - end_p.y(), 2) + pow(pts.back().z() - end_p.z(), 2));
            if (dis1 + steady_mm() < low_dis_limit * 0.2) {
                if (pts.size() > 1) pts.pop_back();
            } else if (dis1 + steady_mm() > low_dis_limit * 1.6) {
                int npoints = std::round(dis1 / low_dis_limit + steady_frac());
                WireCell::Point p_save = pts.back();
                for (int j = 0; j + 1 < npoints; j++) {
                    WireCell::Point p(
                        p_save.x() + (end_p.x() - p_save.x()) / npoints * (j + 1),
                        p_save.y() + (end_p.y() - p_save.y()) / npoints * (j + 1),
                        p_save.z() + (end_p.z() - p_save.z()) / npoints * (j + 1)
                    );
                    pts.push_back(p);
                }
            }
            pts.push_back(end_p);
        }
        
        // Handle case where only one point exists
        if (pts.size() == 1) {
            pts.push_back(end_p);
        }
        
        // Generate 2D projections and store fit points in the segment
        segment->fits(generate_fits_with_projections(segment, pts));
    }
}


void TrackFitting::organize_segments_path(double low_dis_limit, double end_point_limit){
    if (!m_graph) return;

    // Iterate over segment edges for the current cluster filter
    for (const auto& ed : get_segment_edges()) {
        auto& edge_bundle = (*m_graph)[ed];
        auto segment = edge_bundle.segment;
        if (!segment) continue;

        // Get ordered vertices
        std::shared_ptr<PR::Vertex> start_v, end_v;
        PR::node_descriptor vd1, vd2;
        if (!get_ordered_segment_vertices(segment, ed, start_v, end_v, vd1, vd2)) continue;
        
        // Check if vertices are endpoints (degree == 1)
        bool flag_startv_end = (boost::degree(vd1, *m_graph) == 1);
        bool flag_endv_end = (boost::degree(vd2, *m_graph) == 1);
        
        std::vector<WireCell::Point> pts;
        std::vector<WireCell::Point> temp_wcps_vec;
        
        // Convert WCPoints to Points
        for (const auto& wcp : segment->wcpts()) {
            temp_wcps_vec.push_back(wcp.point);
        }
        
        WireCell::Point start_p, end_p;

        // Process start vertex
        if (!start_v->fit().flag_fix) {
            start_p = temp_wcps_vec.front();
            
            if (flag_startv_end) {
                WireCell::Point p2 = temp_wcps_vec.front();
                double dis1 = 0;
                for (auto it = temp_wcps_vec.begin(); it != temp_wcps_vec.end(); it++) {
                    p2 = *it;
                    dis1 = sqrt(pow(start_p.x() - p2.x(), 2) + pow(start_p.y() - p2.y(), 2) + pow(start_p.z() - p2.z(), 2));
                    if (dis1 + steady_mm() > low_dis_limit) break;
                }
                if (dis1 != 0) {
                    start_p = WireCell::Point(
                        start_p.x() + (start_p.x() - p2.x()) / dis1 * end_point_limit,
                        start_p.y() + (start_p.y() - p2.y()) / dis1 * end_point_limit,
                        start_p.z() + (start_p.z() - p2.z()) / dis1 * end_point_limit
                    );
                }
            }
            
            // Set fit point for start vertex
            PR::Fit start_fit = start_v->fit();
            start_fit.point = start_p;
            start_v->fit(start_fit);
        } else {
            start_p = start_v->fit().point;
        }
        
        // Process end vertex
        if (!end_v->fit().flag_fix) {
            end_p = temp_wcps_vec.back();
            
            if (flag_endv_end) {
                WireCell::Point p2 = temp_wcps_vec.back();
                double dis1 = 0;
                for (auto it = temp_wcps_vec.rbegin(); it != temp_wcps_vec.rend(); it++) {
                    p2 = *it;
                    dis1 = sqrt(pow(end_p.x() - p2.x(), 2) + pow(end_p.y() - p2.y(), 2) + pow(end_p.z() - p2.z(), 2));
                    if (dis1 + steady_mm() > low_dis_limit) break;
                }
                if (dis1 != 0) {
                    end_p = WireCell::Point(
                        end_p.x() + (end_p.x() - p2.x()) / dis1 * end_point_limit,
                        end_p.y() + (end_p.y() - p2.y()) / dis1 * end_point_limit,
                        end_p.z() + (end_p.z() - p2.z()) / dis1 * end_point_limit
                    );
                }
            }
            
            // Set fit point for end vertex
            PR::Fit end_fit = end_v->fit();
            end_fit.point = end_p;
            end_v->fit(end_fit);
        } else {
            end_p = end_v->fit().point;
        }
        
        // Build the middle points
        pts.push_back(start_p);
        for (size_t i = 0; i != temp_wcps_vec.size(); i++) {
            WireCell::Point p1 = temp_wcps_vec.at(i);
            double dis = low_dis_limit;
            double dis1 = sqrt(pow(p1.x() - end_p.x(), 2) + pow(p1.y() - end_p.y(), 2) + pow(p1.z() - end_p.z(), 2));
            if (pts.size() > 0) {
                dis = sqrt(pow(p1.x() - pts.back().x(), 2) + pow(p1.y() - pts.back().y(), 2) + pow(p1.z() - pts.back().z(), 2));
            }
            
            if (dis1 + steady_mm() < low_dis_limit * 0.8) {
                continue;
            } else if (dis + steady_mm() < low_dis_limit * 0.8) {
                continue;
            } else if (dis + steady_mm() < low_dis_limit * 1.6) {
                pts.push_back(p1);
            } else {
                int npoints = std::round(dis / low_dis_limit + steady_frac());
                WireCell::Point p_save = pts.back();
                for (int j = 0; j != npoints; j++) {
                    WireCell::Point p(
                        p_save.x() + (p1.x() - p_save.x()) / npoints * (j + 1),
                        p_save.y() + (p1.y() - p_save.y()) / npoints * (j + 1),
                        p_save.z() + (p1.z() - p_save.z()) / npoints * (j + 1)
                    );
                    pts.push_back(p);
                }
            }
        }
        
        // Handle final connection to end point
        {
            double dis1 = sqrt(pow(pts.back().x() - end_p.x(), 2) + pow(pts.back().y() - end_p.y(), 2) + pow(pts.back().z() - end_p.z(), 2));
            if (dis1 + steady_mm() < low_dis_limit * 0.2) {
                if (pts.size() > 1) pts.pop_back();
            } else if (dis1 + steady_mm() > low_dis_limit * 1.6) {
                int npoints = std::round(dis1 / low_dis_limit + steady_frac());
                WireCell::Point p_save = pts.back();
                for (int j = 0; j + 1 < npoints; j++) {
                    WireCell::Point p(
                        p_save.x() + (end_p.x() - p_save.x()) / npoints * (j + 1),
                        p_save.y() + (end_p.y() - p_save.y()) / npoints * (j + 1),
                        p_save.z() + (end_p.z() - p_save.z()) / npoints * (j + 1)
                    );
                    pts.push_back(p);
                }
            }
            pts.push_back(end_p);
        }
        
        // Generate 2D projections and store fit points in the segment
        segment->fits(generate_fits_with_projections(segment, pts));
    }



}

std::vector<WireCell::Point> TrackFitting::organize_orig_path(std::shared_ptr<PR::Segment> segment, double low_dis_limit, double end_point_limit) {
    std::vector<WireCell::Point> pts;

    // Get the WCPoints from the segment
    const auto& segment_wcpts = segment->wcpts();
    if (segment_wcpts.empty()) {
        return pts;
    }

    // Convert WCPoints to vector for easier manipulation
    std::vector<WireCell::Point> temp_wcps_vec;
    for (const auto& wcp : segment_wcpts) {
        temp_wcps_vec.push_back(wcp.point);
    }

    // Fill in the beginning point ...
    {
        WireCell::Point p1 = temp_wcps_vec.front();
        WireCell::Point p2 = temp_wcps_vec.front();
        double dis1 = 0;
        for (auto it = temp_wcps_vec.begin(); it != temp_wcps_vec.end(); it++) {
            p2 = *it;
            dis1 = sqrt(pow(p1.x() - p2.x(), 2) + pow(p1.y() - p2.y(), 2) + pow(p1.z() - p2.z(), 2));
            if (dis1 + steady_mm() > low_dis_limit) break;
        }
        if (dis1 != 0) {
            WireCell::Point extended_p1(
                p1.x() + (p1.x() - p2.x()) / dis1 * end_point_limit,
                p1.y() + (p1.y() - p2.y()) / dis1 * end_point_limit,
                p1.z() + (p1.z() - p2.z()) / dis1 * end_point_limit
            );
            pts.push_back(extended_p1);
        }
    }

    // std::cout << "Test b: " <<  pts.size() << " " << pts.back() << " " << temp_wcps_vec.front() << std::endl;

    // Fill in the middle part
    for (size_t i = 0; i != temp_wcps_vec.size(); i++) {
        WireCell::Point p1 = temp_wcps_vec.at(i);

        double dis = low_dis_limit;
        if (pts.size() > 0) {
            dis = sqrt(pow(p1.x() - pts.back().x(), 2) + pow(p1.y() - pts.back().y(), 2) + pow(p1.z() - pts.back().z(), 2));
        }

        if (dis + steady_mm() < low_dis_limit * 0.8) {
            continue;
        } else if (dis + steady_mm() < low_dis_limit * 1.6) {
            pts.push_back(p1);
        } else {
            int npoints = std::round(dis / low_dis_limit + steady_frac());
            WireCell::Point p_save = pts.back();
            for (int j = 0; j != npoints; j++) {
                WireCell::Point p(
                    p_save.x() + (p1.x() - p_save.x()) / npoints * (j + 1),
                    p_save.y() + (p1.y() - p_save.y()) / npoints * (j + 1),
                    p_save.z() + (p1.z() - p_save.z()) / npoints * (j + 1)
                );
                pts.push_back(p);
            }
        }
    }

    // std::cout << "Test m: " <<  pts.size() << " " << pts.back() << " " << temp_wcps_vec.back() << std::endl;


    // Fill in the end part
    {
        WireCell::Point p1 = temp_wcps_vec.back();
        WireCell::Point p2 = temp_wcps_vec.back();
        double dis1 = 0;
        for (auto it = temp_wcps_vec.rbegin(); it != temp_wcps_vec.rend(); it++) {
            p2 = *it;
            dis1 = sqrt(pow(p1.x() - p2.x(), 2) + pow(p1.y() - p2.y(), 2) + pow(p1.z() - p2.z(), 2));
            if (dis1 + steady_mm() > low_dis_limit) break;
        }
        if (dis1 != 0) {
            WireCell::Point extended_p1(
                p1.x() + (p1.x() - p2.x()) / dis1 * end_point_limit,
                p1.y() + (p1.y() - p2.y()) / dis1 * end_point_limit,
                p1.z() + (p1.z() - p2.z()) / dis1 * end_point_limit
            );
            pts.push_back(extended_p1);
        }
    }

    // std::cout << "Test e: " <<  pts.size() << " " << pts.back() << " " << temp_wcps_vec.back() << std::endl;


    return pts;
}

// doc pdvd/111: seed re-centring (Parameters::seed_recenter_sigma).  The measured
// defect: 90 % of the PDHD STM-fit rows more than 1 cm off the image ridge were
// already off in the Steiner seed at that place, and the fit, whose association
// window reaches about one window per pass, kept a recovery at only 7 % of them.
// Directions come from the ORIGINAL seed (+-2 points), so every point is moved
// against the same reference regardless of order; the candidate image points are
// sorted by index so the kernel sums are order-stable.
void TrackFitting::recenter_seed_path(std::shared_ptr<PR::Segment> segment, std::vector<WireCell::Point>& pts,
                                      double half_slab) const
{
    const double sigma = m_params.seed_recenter_sigma;
    if (!(sigma > 0) || pts.size() < 3 || !segment) return;
    const auto* cluster = segment->cluster();
    if (!cluster) return;
    const int max_iter = std::max(1, static_cast<int>(std::lround(m_params.seed_recenter_iter)));
    const double max_move = m_params.seed_recenter_max_move;
    const double gather = 3.0 * sigma + max_move;
    const std::vector<WireCell::Point> orig = pts;
    const int n = static_cast<int>(orig.size());
    std::vector<size_t> idx;
    std::vector<WireCell::Point> cand;
    std::vector<double> weights;
    for (int i = 0; i != n; ++i) {
        const WireCell::Vector dir = orig[std::min(n - 1, i + 2)] - orig[std::max(0, i - 2)];
        if (!(dir.magnitude() > 0)) continue;
        const auto res = cluster->kd_radius(gather, orig[i]);
        idx.clear(); cand.clear(); weights.clear();
        for (const auto& r : res) idx.push_back(r.first);
        std::sort(idx.begin(), idx.end());
        for (size_t k : idx) {
            const auto* blob = cluster->blob_with_point(k);
            if (!blob) continue;
            const double q = blob->charge();
            const int np = blob->npoints();
            if (!(q > 0) || np <= 0) continue;
            cand.push_back(cluster->point3d(k));
            weights.push_back(q / np);
        }
        pts[i] = TrackFittingUtil::recenter_point_transverse(orig[i], dir, cand, weights, sigma, half_slab,
                                                              max_iter, max_move);
    }
}

std::vector<WireCell::Point> TrackFitting::examine_end_ps_vec(std::shared_ptr<PR::Segment> segment,const std::vector<WireCell::Point>& pts, bool flag_start, bool flag_end) {
    // doc pr/82 sec 12.7 companion guard.  `ps_list.front()` / `.back()` below
    // (:1949, :1998) are unguarded, so an empty `pts` is undefined behaviour
    // here too -- it happens to survive in practice (the observed crash landed
    // in the caller instead), which is exactly why it is worth closing rather
    // than relying on.  An empty input already yields an empty result, so this
    // only makes the existing outcome well-defined.
    if (pts.empty()) return {};

    std::list<WireCell::Point> ps_list(pts.begin(), pts.end());

    // doc pr/67 P3: record what this function AMPUTATES.  This is the primary
    // END trimmer -- it pops points off the front/back while is_good_point is
    // false -- and it does so silently today, so a tip that was fitted and
    // then removed is indistinguishable from one never reached (the owner's
    // second hypothesis for this round).  Log-only; byte-identical when off.
    const bool pr67_probe = m_params.traj_cover_probe > 0;
    const size_t pr67_n_in = pts.size();
    const WireCell::Point pr67_front_in = pts.empty() ? WireCell::Point() : pts.front();
    const WireCell::Point pr67_back_in  = pts.empty() ? WireCell::Point() : pts.back();

    // get the cluster from the segment
    auto cluster = segment->cluster();
    const auto transform = m_pcts->pc_transform(cluster->get_scope_transform(cluster->get_default_scope()));
    double cluster_t0 = cluster->get_cluster_t0();

    // doc pdvd/38: the same strict three-plane support test the two pop loops
    // below apply to a list end, as a predicate on an arbitrary point, so the
    // gap scan can ask it about the INTERIOR.  A face-invalid point counts as
    // unsupported, matching the pop loops (they pop it).  Only ever called when
    // m_params.end_trim_gap_len > 0.
    auto trim_point_supported = [&](const WireCell::Point& p) -> bool {
        auto wpid = m_dv->contained_by(p);
        if (wpid.face() == -1 || wpid.apa() == -1) return false;
        auto p_raw = transform->backward(p, cluster_t0, wpid.face(), wpid.apa());
        return m_grouping->is_good_point(p_raw, wpid.apa(), wpid.face(), 0.2*units::cm + steady_mm(), 0, 0,
                                         m_params.good_point_pitch_frac);
    };

    if (flag_start) {
        // test start
        WireCell::Point temp_start = ps_list.front();
        // doc pdvd/38: the pop loop is unchanged; the outer loop runs it exactly
        // once and breaks when end_trim_gap_len is 0 (byte-identical legacy).
        // The pop loop is deliberately LEFT AT ITS ORIGINAL INDENTATION so the
        // diff of this production path shows only added lines.
        while (true) {
        while (ps_list.size() > 0) {
            // figure out the wpid for ps_list.front() ...
            auto test_wpid = m_dv->contained_by(ps_list.front());

            if (test_wpid.face() != -1 && test_wpid.apa() != -1) {
                // this function takes the raw points ...
                auto temp_p_raw = transform->backward(ps_list.front(), cluster_t0, test_wpid.face(), test_wpid.apa());
                // std::cout << temp_p_raw << " " << ps_list.front() << " " << test_wpid.apa() << " " << test_wpid.face() << std::endl;
                if (m_grouping->is_good_point(temp_p_raw, test_wpid.apa(), test_wpid.face(), 0.2*units::cm + steady_mm(), 0, 0,
                                              m_params.good_point_pitch_frac)) break;
            }
            temp_start = ps_list.front();
            ps_list.pop_front();
        }
            // doc pdvd/38: the surviving tip passes, but is it ATTACHED?
            // Measure the supported stretch at the tip and the unsupported run
            // inward of it; if that run is longer than the threshold AND longer
            // than the stretch it holds, the stretch is a detached island --
            // drop it and let the pop loop above eat the gap behind it.
            // Terminates: each iteration removes at least one point.
            if (m_params.end_trim_gap_len <= 0) break;
            if (ps_list.size() < 2) break;
            const auto isl = Clus::scan_tip_island(ps_list.begin(), ps_list.end(),
                                                   trim_point_supported);
            if (!(isl.detached && isl.gap_len > m_params.end_trim_gap_len
                  && isl.gap_len > isl.supported_len
                  && isl.body_len > isl.supported_len)) break;
            for (std::size_t i = 0; i < isl.npoints && !ps_list.empty(); ++i) {
                temp_start = ps_list.front();
                ps_list.pop_front();
            }
        }

        if (ps_list.size() > 0) {
            double dis_step = 0.2*units::cm;
            double temp_dis = sqrt(pow(temp_start.x() - ps_list.front().x(), 2) + pow(temp_start.y() - ps_list.front().y(), 2) + pow(temp_start.z() - ps_list.front().z(), 2));
            int ntest = std::round(temp_dis / dis_step + steady_frac());
            for (int i = 1; i < ntest; i++) {
                WireCell::Point test_p(temp_start.x() + (ps_list.front().x() - temp_start.x())/ntest * i,
                                       temp_start.y() + (ps_list.front().y() - temp_start.y())/ntest * i,
                                       temp_start.z() + (ps_list.front().z() - temp_start.z())/ntest * i);
                // figure out the wpid for the test_p ...
                auto test_wpid = m_dv->contained_by(test_p);
                if (test_wpid.face() != -1 && test_wpid.apa() != -1) {
                    // this function takes the raw points ...
                    auto temp_p_raw = transform->backward(test_p, cluster_t0, test_wpid.face(), test_wpid.apa());
                    if (m_grouping->is_good_point(temp_p_raw, test_wpid.apa(), test_wpid.face(), 0.2*units::cm + steady_mm(), 0, 0,
                                                  m_params.good_point_pitch_frac)) {
                        ps_list.push_front(test_p);
                        break;
                    }
                }
            }
        } else {
            // S1.7: only re-insert temp_start if it has a valid face; if the entire
            // list was drained because all points were face-invalid, returning an
            // empty list lets the caller (organize_ps_path) fall back to the
            // original pts rather than handing back an out-of-detector point.
            auto ts_wpid = m_dv->contained_by(temp_start);
            if (ts_wpid.face() != -1 && ts_wpid.apa() != -1) {
                ps_list.push_front(temp_start);
            }
        }
    }

    // doc pdvd/30: the flag_start block above can legitimately leave ps_list
    // EMPTY -- it pops every point failing is_good_point, and its S1.7
    // else-branch re-inserts temp_start ONLY when that point has a valid face.
    // The empty-INPUT guard at the top of this function does not cover that
    // drained-to-empty state, so `ps_list.back()` below read a std::list
    // sentinel.  That is not merely undefined-but-harmless: the garbage point
    // becomes temp_end, and the symmetric S1.7 else-branch at :2229 will
    // push_back() it if contained_by() happens to report a valid face --
    // inventing an out-of-detector point, precisely what S1.7 exists to
    // prevent.  Skipping the block yields the empty list that the S1.7 comment
    // already documents as the intended "caller falls back to the original
    // pts" signal.  Same class as the pr/82 sec 12.7 guard at the top of this
    // function, and shipped the same way (unconditional): the behaviour it
    // replaces is undefined, not a legacy path to be preserved.
    if (flag_end && !ps_list.empty()) {
        WireCell::Point temp_end = ps_list.back();
        // doc pdvd/38: symmetric with the start block; inward is rbegin->rend.
        // Pop loop left at its original indentation, as above.
        while (true) {
        while (ps_list.size() > 0) {
            // figure out the wpid for the ps_list.back() ...
            auto test_wpid = m_dv->contained_by(ps_list.back());
            if (test_wpid.face() != -1 && test_wpid.apa() != -1) {
                //this function takes the raw points ...
                auto temp_p_raw = transform->backward(ps_list.back(), cluster_t0, test_wpid.face(), test_wpid.apa());
                if (m_grouping->is_good_point(temp_p_raw, test_wpid.apa(), test_wpid.face(), 0.2*units::cm + steady_mm(), 0, 0,
                                              m_params.good_point_pitch_frac)) break;
            }
            temp_end = ps_list.back();
            ps_list.pop_back();
        }
            if (m_params.end_trim_gap_len <= 0) break;
            if (ps_list.size() < 2) break;
            const auto isl = Clus::scan_tip_island(ps_list.rbegin(), ps_list.rend(),
                                                   trim_point_supported);
            if (!(isl.detached && isl.gap_len > m_params.end_trim_gap_len
                  && isl.gap_len > isl.supported_len
                  && isl.body_len > isl.supported_len)) break;
            for (std::size_t i = 0; i < isl.npoints && !ps_list.empty(); ++i) {
                temp_end = ps_list.back();
                ps_list.pop_back();
            }
        }
        if (ps_list.size() > 0) {
            double dis_step = 0.2*units::cm;
            double temp_dis = sqrt(pow(temp_end.x() - ps_list.back().x(), 2) + pow(temp_end.y() - ps_list.back().y(), 2) + pow(temp_end.z() - ps_list.back().z(), 2));
            int ntest = std::round(temp_dis / dis_step + steady_frac());
            for (int i = 1; i < ntest; i++) {
                WireCell::Point test_p(temp_end.x() + (ps_list.back().x() - temp_end.x())/ntest * i,
                                       temp_end.y() + (ps_list.back().y() - temp_end.y())/ntest * i,
                                       temp_end.z() + (ps_list.back().z() - temp_end.z())/ntest * i);

                auto test_wpid = m_dv->contained_by(test_p);
                // figure out the wpid for the test_p ...
                if (test_wpid.face() != -1 && test_wpid.apa() != -1) {
                    // the following function takes raw points ...
                    auto temp_p_raw = transform->backward(test_p, cluster_t0, test_wpid.face(), test_wpid.apa());
                    if (m_grouping->is_good_point(temp_p_raw, test_wpid.apa(), test_wpid.face(), 0.2*units::cm + steady_mm(), 0, 0,
                                                  m_params.good_point_pitch_frac)) {
                        ps_list.push_back(test_p);
                        break;
                    }
                }
            }
        } else {
            // S1.7: only re-insert temp_end if it has a valid face (symmetric with start branch).
            auto te_wpid = m_dv->contained_by(temp_end);
            if (te_wpid.face() != -1 && te_wpid.apa() != -1) {
                ps_list.push_back(temp_end);
            }
        }
    }

    std::vector<WireCell::Point> tmp_pts(ps_list.begin(), ps_list.end());

    // doc pr/67 P3: report only when the ends actually moved, so the line is
    // a signal rather than per-call noise.
    // doc pdvd/30 follow-up: also fire on a total drain (tmp_pts empty),
    // which the original !tmp_pts.empty() guard hid entirely -- that is
    // exactly the case organize_segments_path_3rd's size()<=1 fallback
    // cares about, so it must not be silent here.  Cluster id + graph
    // index added (segment->id() alone, printed before, is a different,
    // often-unset internal id and cannot be cross-referenced against the
    // WCT_DQDX_DROP_DEBUG segment gi=/cluster= lines).  Still gated on the
    // pre-existing pr67_probe knob (C++ default off): byte-identical when
    // off, and this file's own existing convention for read-only, log-only
    // instrumentation.
    if (pr67_probe && pr67_n_in > 0) {
        const int cid = segment && segment->cluster() ? segment->cluster()->get_cluster_id() : -1;
        const int gi = segment ? static_cast<int>(segment->get_graph_index()) : -1;
        if (tmp_pts.empty()) {
            SPDLOG_LOGGER_DEBUG(s_log,
                "pr67 examine_end_ps_vec: segment gi={} cluster={} DRAINED TO EMPTY: "
                "npts {} -> 0; in front=({:.2f},{:.2f},{:.2f}) back=({:.2f},{:.2f},{:.2f})",
                gi, cid, pr67_n_in,
                pr67_front_in.x()/units::cm, pr67_front_in.y()/units::cm, pr67_front_in.z()/units::cm,
                pr67_back_in.x()/units::cm, pr67_back_in.y()/units::cm, pr67_back_in.z()/units::cm);
            return tmp_pts;
        }
        const double moved_front = ray_length(Ray{pr67_front_in, tmp_pts.front()});
        const double moved_back  = ray_length(Ray{pr67_back_in,  tmp_pts.back()});
        if (moved_front > 0.5*units::cm || moved_back > 0.5*units::cm || tmp_pts.size() <= 2) {
            SPDLOG_LOGGER_DEBUG(s_log,
                "pr67 examine_end_ps_vec: segment gi={} cluster={} npts {} -> {}; front moved {:.2f} cm "
                "({:.2f},{:.2f},{:.2f})->({:.2f},{:.2f},{:.2f}); back moved {:.2f} cm "
                "({:.2f},{:.2f},{:.2f})->({:.2f},{:.2f},{:.2f})",
                gi, cid, pr67_n_in, tmp_pts.size(),
                moved_front/units::cm,
                pr67_front_in.x()/units::cm, pr67_front_in.y()/units::cm, pr67_front_in.z()/units::cm,
                tmp_pts.front().x()/units::cm, tmp_pts.front().y()/units::cm, tmp_pts.front().z()/units::cm,
                moved_back/units::cm,
                pr67_back_in.x()/units::cm, pr67_back_in.y()/units::cm, pr67_back_in.z()/units::cm,
                tmp_pts.back().x()/units::cm, tmp_pts.back().y()/units::cm, tmp_pts.back().z()/units::cm);
        }
    }
    return tmp_pts;
}


void TrackFitting::organize_ps_path(std::shared_ptr<PR::Segment> segment, std::vector<WireCell::Point>& pts, double low_dis_limit, double end_point_limit) {
    // doc pr/82 sec 12.7: there is nothing to organize in an empty path, and
    // every ps_vec.front()/back() below is undefined behaviour if we proceed.
    //
    // The trap is two-step and neither step is wrong on its own.
    // examine_end_ps_vec DELIBERATELY returns an empty list when the whole path
    // was drained as face-invalid (:1985-1993: "returning an empty list lets the
    // caller (organize_ps_path) fall back to the original pts"), and the
    // `size() <= 1` fallback below implements exactly that -- but it silently
    // assumes `pts` is itself non-empty.  The second call site (:8870) rebuilds
    // `pts` from `ptss` immediately beforehand, and `ptss` can come back empty,
    // so both are empty and `ps_vec.front()` reads unmapped memory.
    //
    // Observed as a hard, deterministic SIGSEGV on SBND data evt 54629
    // (work-mcp2k-cb0816), 1 event in 2000: organize_ps_path -> D3Vector copy
    // ctor -> D3Vector::x().  Leaving `pts` untouched and returning is what the
    // existing fallback already intends for a path with nothing in it.
    //
    // Byte-identical on every defined path: the early-out fires only where the
    // current code has no defined behaviour at all.
    if (pts.empty()) return;

    std::vector<WireCell::Point> ps_vec = examine_end_ps_vec(segment, pts, true, true);
    if (ps_vec.size() <= 1) ps_vec = pts;
    if (ps_vec.empty()) return;

    pts.clear();
    // fill in the beginning part
    {
        WireCell::Point p1 = ps_vec.front();
        WireCell::Point p2 = ps_vec.front();
        double dis1 = 0;
        for (auto it = ps_vec.begin(); it != ps_vec.end(); it++) {
            p2 = *it;
            dis1 = sqrt(pow(p1.x() - p2.x(), 2) + pow(p1.y() - p2.y(), 2) + pow(p1.z() - p2.z(), 2));
            if (dis1 + steady_mm() > low_dis_limit) break;
        }
        if (dis1 + steady_mm() > low_dis_limit) {
            WireCell::Point extended_p1(
                p1.x() + (p1.x() - p2.x()) / dis1 * end_point_limit,
                p1.y() + (p1.y() - p2.y()) / dis1 * end_point_limit,
                p1.z() + (p1.z() - p2.z()) / dis1 * end_point_limit
            );
            pts.push_back(extended_p1);
        }
    }
    
    // fill in the middle part
    for (size_t i = 0; i != ps_vec.size(); i++) {
        WireCell::Point p1 = ps_vec.at(i);
        double dis;
        if (pts.size() != 0) {
            dis = sqrt(pow(p1.x() - pts.back().x(), 2) + pow(p1.y() - pts.back().y(), 2) + pow(p1.z() - pts.back().z(), 2));
        } else {
            dis = sqrt(pow(p1.x() - ps_vec.back().x(), 2) + pow(p1.y() - ps_vec.back().y(), 2) + pow(p1.z() - ps_vec.back().z(), 2));
        }
        
        // std::cout << i << " " << dis << " " << low_dis_limit * 0.8 << " " << low_dis_limit * 1.6 << std::endl;

        if (dis + steady_mm() < low_dis_limit * 0.8) {
            continue;
        } else if (dis + steady_mm() < low_dis_limit * 1.6) {
            pts.push_back(p1);
        } else {
            int npoints = std::round(dis / low_dis_limit + steady_frac());
            WireCell::Point p_save = pts.back();
            for (int j = 0; j != npoints; j++) {
                WireCell::Point p(
                    p_save.x() + (p1.x() - p_save.x()) / npoints * (j + 1),
                    p_save.y() + (p1.y() - p_save.y()) / npoints * (j + 1),
                    p_save.z() + (p1.z() - p_save.z()) / npoints * (j + 1)
                );
                pts.push_back(p);
            }
        }
    }
    
    // fill in the end part
    if (end_point_limit != 0) {
        WireCell::Point p1 = ps_vec.back();
        WireCell::Point p2 = ps_vec.back();
        double dis1 = 0;
        for (auto it = ps_vec.rbegin(); it != ps_vec.rend(); it++) {
            p2 = *it;
            dis1 = sqrt(pow(p1.x() - p2.x(), 2) + pow(p1.y() - p2.y(), 2) + pow(p1.z() - p2.z(), 2));
            if (dis1 + steady_mm() > low_dis_limit) break;
        }
        if (dis1 != 0) {
            WireCell::Point extended_p1(
                p1.x() + (p1.x() - p2.x()) / dis1 * end_point_limit,
                p1.y() + (p1.y() - p2.y()) / dis1 * end_point_limit,
                p1.z() + (p1.z() - p2.z()) / dis1 * end_point_limit
            );
            pts.push_back(extended_p1);
        }
    } else if (!pts.empty()) {
        // pts can still be empty here: a single-point ps_vec pushes nothing in
        // the beginning block (dis1 == 0) and takes the `continue` branch in
        // the middle loop (dis == 0), so pts.back() below would read before the
        // allocation (doc 60 §4).  Output is unchanged either way -- whatever
        // this branch pushes onto an empty pts leaves size 1, which the
        // pts.size() <= 1 fallback overwrites with ps_vec regardless.
        WireCell::Point p1 = ps_vec.back();
        double dis1 = sqrt(pow(p1.x() - pts.back().x(), 2) + pow(p1.y() - pts.back().y(), 2) + pow(p1.z() - pts.back().z(), 2));
        if (dis1 + steady_mm() >= 0.45*units::cm)
            pts.push_back(p1);
    }
    
    if (pts.size() <= 1)
        pts = ps_vec;
}


std::tuple<int, int> TrackFitting::tick_and_wire(const WireCell::Point& p_raw, int apa, int face, int plane) const
{
    if (!(m_params.steady > 0)) return m_grouping->convert_3Dpoint_time_ch(p_raw, apa, face, plane);
    return {static_cast<int>(std::round(m_grouping->convert_3Dpoint_time_cont(p_raw, apa, face) + steady_frac())),
            static_cast<int>(std::round(m_grouping->convert_3Dpoint_wire_cont(p_raw, apa, face, plane) + steady_frac()))};
}

// pr_ml doc 92 O851: PointMemory (see the header)
const std::vector<std::pair<int, int>>& TrackFitting::PointMemory::covered_wires(const Facade::Cluster* cluster, int apa, int face, int plane, int time,
                                                                                int nticks_per_slice)
{
    if (m_last && m_last_key.cluster == cluster && m_last_key.time == time && m_last_key.apa == apa && m_last_key.face == face &&
        m_last_key.plane == plane && m_last_key.nticks == nticks_per_slice) {
        return *m_last;
    }
    const CoverKey key{cluster, apa, face, plane, time, nticks_per_slice};
    auto [it, made] = m_cover.try_emplace(key);
    if (made) {   // the blobs that is_cell_covered_by_own_blobs looks at with no tolerance, their wire ranges put together
        std::vector<std::pair<int, int>> all;
        const auto& tbm = cluster->time_blob_map();
        const auto ait = tbm.find(apa);
        if (ait != tbm.end()) {
            const auto fit = ait->second.find(face);
            if (fit != ait->second.end()) {
                const auto end = fit->second.upper_bound(time);
                for (auto s = fit->second.lower_bound(time - nticks_per_slice + 1); s != end; ++s) {
                    for (const auto* blob : s->second) {
                        if (time < blob->slice_index_min() || time >= blob->slice_index_max()) continue;
                        const int lo = plane == 0 ? blob->u_wire_index_min() : plane == 1 ? blob->v_wire_index_min() : blob->w_wire_index_min();
                        const int hi = plane == 0 ? blob->u_wire_index_max() : plane == 1 ? blob->v_wire_index_max() : blob->w_wire_index_max();
                        if (lo < hi) all.emplace_back(lo, hi);
                    }
                }
            }
        }
        std::sort(all.begin(), all.end());
        for (const auto& r : all) {
            if (!it->second.empty() && r.first <= it->second.back().second) it->second.back().second = std::max(it->second.back().second, r.second);
            else it->second.push_back(r);
        }
    }
    m_last_key = key;
    m_last = &it->second;   // an unordered_map's elements stay in their place
    return *m_last;
}

bool TrackFitting::cell_in_own_blobs(const Facade::Cluster* cluster, int apa, int face, int plane, int wire, int time, int tol_cells, int nticks_per_slice) const
{
    if (!m_point_memory || tol_cells != 0) return is_cell_covered_by_own_blobs(cluster, apa, face, plane, wire, time, tol_cells, nticks_per_slice);
    const auto& r = m_point_memory->covered_wires(cluster, apa, face, plane, time, nticks_per_slice);
    auto it = std::upper_bound(r.begin(), r.end(), wire, [](int w, const std::pair<int, int>& x) { return w < x.first; });
    return it != r.begin() && wire < std::prev(it)->second;
}

void TrackFitting::form_point_association(std::shared_ptr<PR::Segment> segment, WireCell::Point& p, PlaneData& temp_2dut, PlaneData& temp_2dvt, PlaneData& temp_2dwt,
                                          double dis_cut, int nlevel, double time_tick_cut)
{
    if (!m_point_memory) {
        find_point_association(segment, p, temp_2dut, temp_2dvt, temp_2dwt, dis_cut, nlevel, time_tick_cut);
        return;
    }
    auto& memory = *m_point_memory;
    PlaneData* planes[3] = {&temp_2dut, &temp_2dvt, &temp_2dwt};
    const WirePlaneLayer_t layers[3] = {WirePlaneLayer_t::kUlayer, WirePlaneLayer_t::kVlayer, WirePlaneLayer_t::kWlayer};
    const PointMemory::PointKey key{segment->cluster(), {p.x(), p.y(), p.z(), dis_cut, time_tick_cut}, nlevel};
    const auto known = memory.points.find(key);
    if (known != memory.points.end()) {
        const PointMemory::Cell* c = known->second.cells.data();
        for (int q = 0; q < 3; ++q) {
            auto& cells = planes[q]->associated_2d_points;
            cells.clear();
            planes[q]->deweighted_2d_points.clear();
            for (int i = 0; i < known->second.count[q]; ++i, ++c) {
                cells.emplace_hint(cells.end(), c->apa, c->face, c->time, c->wire, c->channel, layers[q]);   // they were stored in the set's order
            }
        }
        return;
    }
    find_point_association(segment, p, temp_2dut, temp_2dvt, temp_2dwt, dis_cut, nlevel, time_tick_cut);
    const size_t n = temp_2dut.associated_2d_points.size() + temp_2dvt.associated_2d_points.size() + temp_2dwt.associated_2d_points.size();
    if (memory.ncells + n > PointMemory::max_cells) return;
    PointMemory::PointCells store;
    store.cells.reserve(n);
    for (int q = 0; q < 3; ++q) {
        store.count[q] = static_cast<int>(planes[q]->associated_2d_points.size());
        for (const auto& c : planes[q]->associated_2d_points) {
            store.cells.push_back({c.time, c.wire, c.channel, static_cast<short>(c.apa), static_cast<short>(c.face)});
        }
    }
    memory.ncells += n;
    memory.points.emplace(key, std::move(store));
}

 void TrackFitting::find_point_association(std::shared_ptr<PR::Segment> segment,WireCell::Point &p, PlaneData& temp_2dut, PlaneData& temp_2dvt, PlaneData& temp_2dwt, double dis_cut, int nlevel, double time_tick_cut ){

     // Clear previous associations
    temp_2dut.associated_2d_points.clear();
    temp_2dvt.associated_2d_points.clear();
    temp_2dwt.associated_2d_points.clear();
    // doc pr/49: fresh foreign-ghost classification per point.
    temp_2dut.deweighted_2d_points.clear();
    temp_2dvt.deweighted_2d_points.clear();
    temp_2dwt.deweighted_2d_points.clear();
    
    // Get cluster from segment
    auto cluster = segment->cluster();
    const auto transform = m_pcts->pc_transform(cluster->get_scope_transform(cluster->get_default_scope()));
    double cluster_t0 = cluster->get_cluster_t0();
    // find the raw point ...


    // Get closest point in cluster and find neighbors using graph
    auto closest_result = cluster->get_closest_wcpoint(geo_point_t(p.x(), p.y(), p.z()));
    size_t closest_point_index = closest_result.first;
    geo_point_t closest_point = closest_result.second;
    if (m_params.steady > 0) {
        const auto near = cluster->kd_knn(16, geo_point_t(p.x(), p.y(), p.z()));
        closest_point_index = TrackFittingUtil::steady_nearest(near, steady_mm(), [&](size_t k) { return cluster->point3d(k); });
        closest_point = cluster->point3d(closest_point_index);
    }

    double temp_dis = sqrt(pow(closest_point.x() - p.x(), 2) + 
                        pow(closest_point.y() - p.y(), 2) + 
                        pow(closest_point.z() - p.z(), 2));
    // cur_ntime_ticks: number of time ticks per slice, derived from the closest blob.
    // Used to round projected time coordinates to the nearest slice boundary across all faces.
    int cur_ntime_ticks = cluster->blob_with_point(closest_point_index)->slice_index_max()
                        - cluster->blob_with_point(closest_point_index)->slice_index_min();


    // std::cout << "Closest " << closest_point << " " << p << " " << temp_dis/units::cm << " " << dis_cut/units::cm << std::endl;

    if (temp_dis < dis_cut){
        
        // auto p_raw = transform->backward(p, cluster_t0, face, apa);
        // std::cout << "WirePlaneId: " << wpid << ", Angles: (" << angle_u << ", " << angle_v << ", " << angle_w << ")" << " " << time_tick_width/units::cm << " " << pitch_u/units::cm << " " << pitch_v/units::cm << " " << pitch_w/units::cm << std::endl;
        // Get graph algorithms interface
        // auto cached_gas = cluster->get_cached_graph_algorithms();
        // for (auto ga: cached_gas){
        //     std::cout << "GraphAlgorithm name: " << ga << std::endl;
        // }
        
        const auto& ga = cluster->graph_algorithms("basic_pid");
        //Find nearby points using graph traversal
        auto total_vertices_found = ga.find_neighbors_nlevel(closest_point_index, nlevel);
        // std::cout << "Neighbors: " << closest_point_index << " " << total_vertices_found.size() << std::endl;
        
        // S1.4/S5.1: Collect nearby blobs from ALL faces (not just the primary face).
        // Blobs on a neighbouring face that are close to the trajectory point p must also
        // contribute charge measurements; previously they were silently discarded.
        std::unordered_set<const Facade::Blob*> nearby_blobs_set;
        for (auto vertex_idx : total_vertices_found) {
            const Facade::Blob* blob = cluster->blob_with_point(vertex_idx);
            if (blob) {
                nearby_blobs_set.insert(blob);  // no face filter — collect across all faces
            }
        }

        // Group blobs by (apa, face) so each face is processed with its own geometry
        // and its own projection of p into that face's wire/time coordinates.
        std::map<std::pair<int,int>, std::vector<const Facade::Blob*>> blobs_by_face;
        for (const auto* blob : nearby_blobs_set) {
            auto bwpid = blob->wpid();
            blobs_by_face[{bwpid.apa(), bwpid.face()}].push_back(blob);
        }

        for (const auto& [af, face_blobs] : blobs_by_face) {
            int apa2 = af.first;
            int face2 = af.second;

            // Look up geometry for this face using the first blob's wpid as the map key.
            WirePlaneId face_wpid = face_blobs.front()->wpid();
            auto paras2 = wpid_params.find(face_wpid);
            auto geoms2 = wpid_geoms.find(face_wpid);
            if (paras2 == wpid_params.end() || geoms2 == wpid_geoms.end()) continue;

            double angle_u2      = std::get<1>(paras2->second);
            double angle_v2      = std::get<2>(paras2->second);
            double angle_w2      = std::get<3>(paras2->second);
            double time_tick_width2 = std::get<0>(geoms2->second);
            double pitch_u2      = std::get<1>(geoms2->second);
            double pitch_v2      = std::get<2>(geoms2->second);
            double pitch_w2      = std::get<3>(geoms2->second);

            // Project the fit point p into this face's wire/time coordinates.
            auto p_raw2 = transform->backward(geo_point_t(p.x(), p.y(), p.z()), cluster_t0, face2, apa2);
            auto ch_u2  = tick_and_wire(p_raw2, apa2, face2, 0);
            auto ch_v2  = tick_and_wire(p_raw2, apa2, face2, 1);
            auto ch_w2  = tick_and_wire(p_raw2, apa2, face2, 2);
            int cur_wire_u2      = std::get<1>(ch_u2);
            int cur_wire_v2      = std::get<1>(ch_v2);
            int cur_wire_w2      = std::get<1>(ch_w2);
            int cur_time_slice2  = std::floor(std::get<0>(ch_u2) / cur_ntime_ticks) * cur_ntime_ticks;

            // doc pdvd/101 assoc_cont_center: centre of the wire window below -- the rounded wire
            // when off (int -> float is exact, so the window is the legacy one bit for bit).
            float cen_u2 = cur_wire_u2, cen_v2 = cur_wire_v2, cen_w2 = cur_wire_w2;
            if (m_params.assoc_cont_center != 0) {
                cen_u2 = m_grouping->convert_3Dpoint_wire_cont(p_raw2, apa2, face2, 0) + steady_frac();
                cen_v2 = m_grouping->convert_3Dpoint_wire_cont(p_raw2, apa2, face2, 1) + steady_frac();
                cen_w2 = m_grouping->convert_3Dpoint_wire_cont(p_raw2, apa2, face2, 2) + steady_frac();
            }

            // Adaptive distance cuts for this face.
            double dis_cut_u2 = dis_cut, dis_cut_v2 = dis_cut, dis_cut_w2 = dis_cut;
            double max_ts_u2 = 0, max_ts_v2 = 0, max_ts_w2 = 0;

            for (const auto* blob : face_blobs) {
                int this_time_slice = blob->slice_index_min();
                if (cur_wire_u2 >= blob->u_wire_index_min()-1 && cur_wire_u2 < blob->u_wire_index_max()+1)
                    max_ts_u2 = std::max(max_ts_u2, static_cast<double>(abs(this_time_slice - cur_time_slice2)));
                if (cur_wire_v2 >= blob->v_wire_index_min()-1 && cur_wire_v2 < blob->v_wire_index_max()+1)
                    max_ts_v2 = std::max(max_ts_v2, static_cast<double>(abs(this_time_slice - cur_time_slice2)));
                if (cur_wire_w2 >= blob->w_wire_index_min()-1 && cur_wire_w2 < blob->w_wire_index_max()+1)
                    max_ts_w2 = std::max(max_ts_w2, static_cast<double>(abs(this_time_slice - cur_time_slice2)));
            }

            if (max_ts_u2 * time_tick_width2 * 1.2 < dis_cut_u2) dis_cut_u2 = max_ts_u2 * time_tick_width2 * 1.2;
            if (max_ts_v2 * time_tick_width2 * 1.2 < dis_cut_v2) dis_cut_v2 = max_ts_v2 * time_tick_width2 * 1.2;
            if (max_ts_w2 * time_tick_width2 * 1.2 < dis_cut_w2) dis_cut_w2 = max_ts_w2 * time_tick_width2 * 1.2;

            // Process each blob in this face group.
            for (const auto* blob : face_blobs) {
                int this_time_slice = blob->slice_index_min();

                double rem_dis_sq_cut_u = pow(dis_cut_u2,2) - pow((cur_time_slice2-this_time_slice)*time_tick_width2, 2);
                double rem_dis_sq_cut_v = pow(dis_cut_v2,2) - pow((cur_time_slice2-this_time_slice)*time_tick_width2, 2);
                double rem_dis_sq_cut_w = pow(dis_cut_w2,2) - pow((cur_time_slice2-this_time_slice)*time_tick_width2, 2);

                if ((rem_dis_sq_cut_u > 0 || rem_dis_sq_cut_v > 0 || rem_dis_sq_cut_w > 0)
                        && abs(cur_time_slice2 - this_time_slice) <= time_tick_cut) {

                    float min_u_dis, min_v_dis, min_w_dis;

                    if (cur_wire_u2 < blob->u_wire_index_min())       min_u_dis = blob->u_wire_index_min() - cur_wire_u2;
                    else if (cur_wire_u2 < blob->u_wire_index_max())   min_u_dis = 0;
                    else                                                min_u_dis = cur_wire_u2 - blob->u_wire_index_max() + 1;

                    if (cur_wire_v2 < blob->v_wire_index_min())       min_v_dis = blob->v_wire_index_min() - cur_wire_v2;
                    else if (cur_wire_v2 < blob->v_wire_index_max())   min_v_dis = 0;
                    else                                                min_v_dis = cur_wire_v2 - blob->v_wire_index_max() + 1;

                    if (cur_wire_w2 < blob->w_wire_index_min())       min_w_dis = blob->w_wire_index_min() - cur_wire_w2;
                    else if (cur_wire_w2 < blob->w_wire_index_max())   min_w_dis = 0;
                    else                                                min_w_dis = cur_wire_w2 - blob->w_wire_index_max() + 1;

                    float range_sq_u2, range_sq_v2, range_sq_w2;
                    WireCell::Clus::TrackFittingUtil::calculate_ranges_simplified(
                        angle_u2, angle_v2, angle_w2,
                        rem_dis_sq_cut_u, rem_dis_sq_cut_v, rem_dis_sq_cut_w,
                        min_u_dis, min_v_dis, min_w_dis,
                        pitch_u2, pitch_v2, pitch_w2,
                        range_sq_u2, range_sq_v2, range_sq_w2);

                    if (range_sq_u2 > 0 && range_sq_v2 > 0 && range_sq_w2 > 0) {
                        float half_u = sqrt(range_sq_u2) / pitch_u2;
                        float half_v = sqrt(range_sq_v2) / pitch_v2;
                        float half_w = sqrt(range_sq_w2) / pitch_w2;

                        for (int j = std::round(cen_u2 - half_u); j <= std::round(cen_u2 + half_u); j++) {
                            Coord2D coord(apa2, face2, this_time_slice, j,
                                         get_channel_for_wire(apa2, face2, 0, j), WirePlaneLayer_t::kUlayer);
                            temp_2dut.associated_2d_points.insert(coord);
                        }
                        for (int j = std::round(cen_v2 - half_v); j <= std::round(cen_v2 + half_v); j++) {
                            Coord2D coord(apa2, face2, this_time_slice, j,
                                         get_channel_for_wire(apa2, face2, 1, j), WirePlaneLayer_t::kVlayer);
                            temp_2dvt.associated_2d_points.insert(coord);
                        }
                        for (int j = std::round(cen_w2 - half_w); j <= std::round(cen_w2 + half_w); j++) {
                            Coord2D coord(apa2, face2, this_time_slice, j,
                                         get_channel_for_wire(apa2, face2, 2, j), WirePlaneLayer_t::kWlayer);
                            temp_2dwt.associated_2d_points.insert(coord);
                        }
                    }
                }
            }
        } // end per-face-group loop
    }

    // std::cout << "Pixels: " << temp_2dut.associated_2d_points.size() << " " << temp_2dvt.associated_2d_points.size() << " " << temp_2dwt.associated_2d_points.size() << std::endl;

    
    // Steiner Tree ...  size_major() term: presence alone does not imply
    // points (Clustering_Util.cxx:81 -- Dataset::size() counts arrays); a
    // zero-point steiner cloud makes kd_steiner_knn return empty and the
    // .front() calls below read past the end.
    if (cluster->has_graph("steiner_graph") && cluster->has_pc("steiner_pc")
        && cluster->get_pc("steiner_pc").size_major() > 0) {
        auto graph_name = "steiner_graph";
        auto pc_name = "steiner_pc";   
        const auto& steiner_pc = cluster->get_pc(pc_name);
        const auto& coords = cluster->get_default_scope().coords;
        const auto& x_coords = steiner_pc.get(coords.at(0))->elements<double>();
        const auto& y_coords = steiner_pc.get(coords.at(1))->elements<double>();
        const auto& z_coords = steiner_pc.get(coords.at(2))->elements<double>();
        const auto& wpid_array = steiner_pc.get("wpid")->elements<WirePlaneId>();


        auto steiner_search_result = cluster->kd_steiner_knn(m_params.steady > 0 ? 16 : 1, p);
        if (m_params.steady > 0) {
            const size_t k = TrackFittingUtil::steady_nearest(steiner_search_result, steady_mm(), [&](size_t j) { return WireCell::Point(x_coords[j], y_coords[j], z_coords[j]); });
            const auto it = std::find_if(steiner_search_result.begin(), steiner_search_result.end(), [&](const auto& r) { return r.first == k; });
            steiner_search_result.assign(1, *it);
        }
        auto steiner_search_point = cluster->kd_steiner_points(steiner_search_result);

        size_t closest_point_index = steiner_search_result.front().first;
        auto closest_point = steiner_search_point.front().first;
        auto closest_point_wpid = steiner_search_point.front().second.first;

        // 
        // std::cout << closest_point_index << " " << closest_point << " " << p << " " << closest_point_wpid << " " << test << std::endl;
        
        double temp_dis = sqrt(pow(closest_point.x() - p.x(), 2) + 
                               pow(closest_point.y() - p.y(), 2) + 
                               pow(closest_point.z() - p.z(), 2));

        // std::cout << "Steiner " << temp_dis << " " << dis_cut << " " <<apa << " " << closest_point_wpid.apa() << " " << face << " " << closest_point_wpid.face() << std::endl;

        if (temp_dis < dis_cut){
            // S1.4: Use the Steiner closest-point's own (apa, face) for all projections.
            // The outer scope 'apa'/'face' come from the primary blob's closest cluster point,
            // which may be in a different face when the trajectory crosses an APA boundary.
            int st_apa  = closest_point_wpid.apa();
            int st_face = closest_point_wpid.face();

            // Look up geometry for this Steiner face.
            auto st_paras = wpid_params.find(closest_point_wpid);
            auto st_geoms  = wpid_geoms.find(closest_point_wpid);
            if (st_paras != wpid_params.end() && st_geoms != wpid_geoms.end()) {
            double st_angle_u        = std::get<1>(st_paras->second);
            double st_angle_v        = std::get<2>(st_paras->second);
            double st_angle_w        = std::get<3>(st_paras->second);
            double st_time_tick_width = std::get<0>(st_geoms->second);
            double st_pitch_u        = std::get<1>(st_geoms->second);
            double st_pitch_v        = std::get<2>(st_geoms->second);
            double st_pitch_w        = std::get<3>(st_geoms->second);

            // Get graph algorithms interface
            const auto& ga = cluster->graph_algorithms(graph_name);

            // Find nearby points using graph traversal (equivalent to original nested loop)
            auto total_vertices_found = ga.find_neighbors_nlevel(closest_point_index, nlevel);

            // Project the closest Steiner point into its own face's wire/time space.
            auto closest_point_raw = transform->backward(closest_point, cluster_t0, st_face, st_apa);

            auto cur_u = tick_and_wire(closest_point_raw, st_apa, st_face, 0);
            auto cur_v = tick_and_wire(closest_point_raw, st_apa, st_face, 1);
            auto cur_w = tick_and_wire(closest_point_raw, st_apa, st_face, 2);

            int cur_time_slice = std::floor(std::get<0>(cur_u)/cur_ntime_ticks)*cur_ntime_ticks;
            int cur_wire_u = std::get<1>(cur_u);
            int cur_wire_v = std::get<1>(cur_v);
            int cur_wire_w = std::get<1>(cur_w);

            // doc pdvd/101 assoc_cont_center: window centre (the rounded wire when off; exact).
            float cen_u = cur_wire_u, cen_v = cur_wire_v, cen_w = cur_wire_w;
            if (m_params.assoc_cont_center != 0) {
                cen_u = m_grouping->convert_3Dpoint_wire_cont(closest_point_raw, st_apa, st_face, 0) + steady_frac();
                cen_v = m_grouping->convert_3Dpoint_wire_cont(closest_point_raw, st_apa, st_face, 1) + steady_frac();
                cen_w = m_grouping->convert_3Dpoint_wire_cont(closest_point_raw, st_apa, st_face, 2) + steady_frac();
            }

            // Calculate adaptive distance cuts (equivalent to original max_time_slice_u/v/w calculation)
            double dis_cut_u = dis_cut;
            double dis_cut_v = dis_cut;
            double dis_cut_w = dis_cut;

            double max_time_slice_u = 0;
            double max_time_slice_v = 0;
            double max_time_slice_w = 0;

            std::map<int, std::tuple<int, int, int, int, int, int> > map_time_wires;

            // Collect point indices — only those in the same (apa, face) as the Steiner entry point.
            for (auto vertex_idx : total_vertices_found) {
                    auto vertex_wpid = wpid_array[vertex_idx];

                    if (vertex_wpid.apa() != st_apa || vertex_wpid.face() != st_face) continue;

                    // Handle points not associated with blobs
                    geo_point_t vertex_point = {x_coords[vertex_idx],
                                                y_coords[vertex_idx],
                                                z_coords[vertex_idx]};

                    auto vertex_point_raw = transform->backward(vertex_point, cluster_t0, st_face, st_apa);
                    auto vertex_u = tick_and_wire(vertex_point_raw, st_apa, st_face, 0);
                    auto vertex_v = tick_and_wire(vertex_point_raw, st_apa, st_face, 1);
                    auto vertex_w = tick_and_wire(vertex_point_raw, st_apa, st_face, 2);

                    int vertex_time_slice = std::floor(std::get<0>(vertex_u)/cur_ntime_ticks)*cur_ntime_ticks;
                    int vertex_wire_u = std::get<1>(vertex_u);
                    int vertex_wire_v = std::get<1>(vertex_v);
                    int vertex_wire_w = std::get<1>(vertex_w);

                    int umin = vertex_wire_u, umax = vertex_wire_u+1;
                    int vmin = vertex_wire_v, vmax = vertex_wire_v+1;
                    int wmin = vertex_wire_w, wmax = vertex_wire_w+1;
                    auto it = map_time_wires.find(vertex_time_slice);
                    if (it == map_time_wires.end()) {
                        map_time_wires[vertex_time_slice] = std::make_tuple(umin, umax, vmin, vmax, wmin, wmax);
                    } else {
                        auto& tup = it->second;
                        std::get<0>(tup) = std::min(std::get<0>(tup), umin);
                        std::get<1>(tup) = std::max(std::get<1>(tup), umax);
                        std::get<2>(tup) = std::min(std::get<2>(tup), vmin);
                        std::get<3>(tup) = std::max(std::get<3>(tup), vmax);
                        std::get<4>(tup) = std::min(std::get<4>(tup), wmin);
                        std::get<5>(tup) = std::max(std::get<5>(tup), wmax);
                    }
            }

            for (const auto& [vertex_time_slice, wire_ranges] : map_time_wires) {
                int umin = std::get<0>(wire_ranges);
                int umax = std::get<1>(wire_ranges);
                int vmin = std::get<2>(wire_ranges);
                int vmax = std::get<3>(wire_ranges);
                int wmin = std::get<4>(wire_ranges);
                int wmax = std::get<5>(wire_ranges);

                for (auto vertex_wire_u = umin; vertex_wire_u < umax; ++vertex_wire_u) {
                    if (abs(vertex_wire_u - cur_wire_u)*st_pitch_u <= dis_cut + steady_mm()) {
                        if (abs(vertex_time_slice - cur_time_slice) > max_time_slice_u)
                            max_time_slice_u = abs(vertex_time_slice - cur_time_slice);
                    }
                }
                for (auto vertex_wire_v = vmin; vertex_wire_v < vmax; ++vertex_wire_v) {
                    if (abs(vertex_wire_v - cur_wire_v)*st_pitch_v <= dis_cut + steady_mm()) {
                        if (abs(vertex_time_slice - cur_time_slice) > max_time_slice_v)
                            max_time_slice_v = abs(vertex_time_slice - cur_time_slice);
                    }
                }
                for (auto vertex_wire_w = wmin; vertex_wire_w < wmax; ++vertex_wire_w) {
                    if (abs(vertex_wire_w - cur_wire_w)*st_pitch_w <= dis_cut + steady_mm()) {
                        if (abs(vertex_time_slice - cur_time_slice) > max_time_slice_w)
                            max_time_slice_w = abs(vertex_time_slice - cur_time_slice);
                    }
                }
            }

            if (max_time_slice_u * st_time_tick_width * 1.2 < dis_cut_u)
                dis_cut_u = max_time_slice_u * st_time_tick_width * 1.2;
            if (max_time_slice_v * st_time_tick_width * 1.2 < dis_cut_v)
                dis_cut_v = max_time_slice_v * st_time_tick_width * 1.2;
            if (max_time_slice_w * st_time_tick_width * 1.2 < dis_cut_w)
                dis_cut_w = max_time_slice_w * st_time_tick_width * 1.2;

            for (const auto& [vertex_time_slice, wire_ranges] : map_time_wires) {
                int umin = std::get<0>(wire_ranges);
                int umax = std::get<1>(wire_ranges);
                int vmin = std::get<2>(wire_ranges);
                int vmax = std::get<3>(wire_ranges);
                int wmin = std::get<4>(wire_ranges);
                int wmax = std::get<5>(wire_ranges);

                double rem_dis_cut_u = pow(dis_cut_u, 2) - pow((cur_time_slice - vertex_time_slice) * st_time_tick_width, 2);
                double rem_dis_cut_v = pow(dis_cut_v, 2) - pow((cur_time_slice - vertex_time_slice) * st_time_tick_width, 2);
                double rem_dis_cut_w = pow(dis_cut_w, 2) - pow((cur_time_slice - vertex_time_slice) * st_time_tick_width, 2);

                if ((rem_dis_cut_u > 0 || rem_dis_cut_v > 0 || rem_dis_cut_w > 0) && abs(cur_time_slice - vertex_time_slice) <= time_tick_cut) {

                float min_u_dis, min_v_dis, min_w_dis;

                if (cur_wire_u < umin)       min_u_dis = umin - cur_wire_u;
                else if (cur_wire_u >= umax)  min_u_dis = cur_wire_u - umax + 1;
                else                          min_u_dis = 0;

                if (cur_wire_v < vmin)       min_v_dis = vmin - cur_wire_v;
                else if (cur_wire_v >= vmax)  min_v_dis = cur_wire_v - vmax + 1;
                else                          min_v_dis = 0;

                if (cur_wire_w < wmin)       min_w_dis = wmin - cur_wire_w;
                else if (cur_wire_w >= wmax)  min_w_dis = cur_wire_w - wmax + 1;
                else                          min_w_dis = 0;

                float range_u, range_v, range_w;
                WireCell::Clus::TrackFittingUtil::calculate_ranges_simplified(
                    st_angle_u, st_angle_v, st_angle_w,
                    rem_dis_cut_u, rem_dis_cut_v, rem_dis_cut_w,
                    min_u_dis, min_v_dis, min_w_dis,
                    st_pitch_u, st_pitch_v, st_pitch_w,
                    range_u, range_v, range_w);

                    if (range_u > 0 && range_v > 0 && range_w > 0) {
                        float half_u = sqrt(range_u) / st_pitch_u;
                        float half_v = sqrt(range_v) / st_pitch_v;
                        float half_w = sqrt(range_w) / st_pitch_w;
                        float low_u_limit = cen_u - half_u;
                        float high_u_limit = cen_u + half_u;
                        float low_v_limit = cen_v - half_v;
                        float high_v_limit = cen_v + half_v;
                        float low_w_limit = cen_w - half_w;
                        float high_w_limit = cen_w + half_w;

                        for (int j = std::round(low_u_limit); j <= std::round(high_u_limit); j++) {
                            Coord2D coord(st_apa, st_face, vertex_time_slice, j,
                                        get_channel_for_wire(st_apa, st_face, 0, j), WirePlaneLayer_t::kUlayer);
                            temp_2dut.associated_2d_points.insert(coord);
                        }
                        for (int j = std::round(low_v_limit); j <= std::round(high_v_limit); j++) {
                            Coord2D coord(st_apa, st_face, vertex_time_slice, j,
                                        get_channel_for_wire(st_apa, st_face, 1, j), WirePlaneLayer_t::kVlayer);
                            temp_2dvt.associated_2d_points.insert(coord);
                        }
                        for (int j = std::round(low_w_limit); j <= std::round(high_w_limit); j++) {
                            Coord2D coord(st_apa, st_face, vertex_time_slice, j,
                                        get_channel_for_wire(st_apa, st_face, 2, j), WirePlaneLayer_t::kWlayer);
                            temp_2dwt.associated_2d_points.insert(coord);
                        }
                    }
                }
            }
            } // end geometry-lookup guard
        }
    }

    
    // std::cout << "Pixels 1: " << temp_2dut.associated_2d_points.size() << " " << temp_2dvt.associated_2d_points.size() << " " << temp_2dwt.associated_2d_points.size() << std::endl;

     // Fallback: simple projection if no associations were found from complex method
    if (temp_2dut.associated_2d_points.size() == 0 &&
        temp_2dvt.associated_2d_points.size() == 0 &&
        temp_2dwt.associated_2d_points.size() == 0) {

        // Derive apa/face and wire indices directly from the fit point p, not from the
        // closest cluster point (which may be outside dis_cut and far in wire space).
        auto fb_wpid = m_dv->contained_by(p);
        int fb_apa = fb_wpid.apa();
        int fb_face = fb_wpid.face();
        if (fb_apa != -1 && fb_face != -1) {
            auto fb_p_raw = transform->backward(geo_point_t(p.x(), p.y(), p.z()), cluster_t0, fb_face, fb_apa);
            auto fb_ch_u = tick_and_wire(fb_p_raw, fb_apa, fb_face, 0);
            auto fb_ch_v = tick_and_wire(fb_p_raw, fb_apa, fb_face, 1);
            auto fb_ch_w = tick_and_wire(fb_p_raw, fb_apa, fb_face, 2);
            int fb_time_slice = std::floor(std::get<0>(fb_ch_u) / cur_ntime_ticks) * cur_ntime_ticks;
            int fb_wire_u = std::get<1>(fb_ch_u);
            int fb_wire_v = std::get<1>(fb_ch_v);
            int fb_wire_w = std::get<1>(fb_ch_w);

            // Convert time_tick_cut to integer for iteration
            int time_cut = static_cast<int>(time_tick_cut);
            int wire_cut = time_cut/cur_ntime_ticks;

            // Simple diamond pattern projection around current point
            for (int i = -wire_cut; i <= wire_cut; i++) {
                // loop over time dimension ...
                for (int j = -time_cut; j <= time_cut; j+=cur_ntime_ticks) {
                    if (abs(i*cur_ntime_ticks) + abs(j) <= time_cut) {
                        // U plane projection
                        Coord2D coord_u(fb_apa, fb_face, fb_time_slice + j, fb_wire_u + i,
                                       get_channel_for_wire(fb_apa, fb_face, 0, fb_wire_u + i),
                                       kUlayer);
                        temp_2dut.associated_2d_points.insert(coord_u);

                        // V plane projection
                        Coord2D coord_v(fb_apa, fb_face, fb_time_slice + j, fb_wire_v + i,
                                       get_channel_for_wire(fb_apa, fb_face, 1, fb_wire_v + i),
                                       kVlayer);
                        temp_2dvt.associated_2d_points.insert(coord_v);

                        // W plane projection
                        Coord2D coord_w(fb_apa, fb_face, fb_time_slice + j, fb_wire_w + i,
                                       get_channel_for_wire(fb_apa, fb_face, 2, fb_wire_w + i),
                                       kWlayer);
                        temp_2dwt.associated_2d_points.insert(coord_w);
                    }
                }
            }
        }
    }

    // std::cout << "Pixels 2: " << temp_2dut.associated_2d_points.size() << " " << temp_2dvt.associated_2d_points.size() << " " << temp_2dwt.associated_2d_points.size() << std::endl;


 }

// doc pr/98 perf: one kd query for the ONE plane the calling loop consumes,
// instead of segment_get_closest_2d_distances' three (the prototype also
// queries a single plane, ProtoSegment::get_closest_2d_dis(x,y,plane)).
// Same cloud fallback as the tuple helper, plus the pr/98 sentinel guard:
// absent/empty cloud OR empty per-plane tree (the -1.0 return) => 1e9 = "no
// measurement", the prototype's empty-tree answer (ToyPointCloud.cxx:415-437).
static double exclusion_closest_2d_dis(const std::shared_ptr<PR::Segment>& seg,
                                       const WireCell::Point& p, int apa, int face, int plane)
{
    auto dpc = seg->dpcloud("fit");
    if (!dpc || dpc->npoints() == 0) dpc = seg->dpcloud("main");
    if (!dpc || dpc->npoints() == 0) return 1e9;
    // doc pr/98 perf: distance-only query (no l2g/cluster lookups, no
    // result-vector allocation); same search, same values.
    const double d = dpc->get_closest_2d_dis(p, plane, face, apa);
    return d < 0 ? 1e9 : d;
}

// doc pr/98 perf: pack a Coord2D's identity into one 64-bit key for the
// per-segment decision cache (unordered_map beats std::map's Coord2D
// operator< chain in the profile).  Fields are small non-negative ints:
// apa/face a few, plane 0-2, wire and time each well under 2^24.
static inline uint64_t exclusion_cache_key(const TrackFitting::Coord2D& c)
{
    return (static_cast<uint64_t>(static_cast<uint32_t>(c.apa) & 0xFF) << 56) |
           (static_cast<uint64_t>(static_cast<uint32_t>(c.face) & 0xF) << 52) |
           (static_cast<uint64_t>(static_cast<uint32_t>(c.plane) & 0xF) << 48) |
           (static_cast<uint64_t>(static_cast<uint32_t>(c.wire) & 0xFFFFFF) << 24) |
           (static_cast<uint64_t>(static_cast<uint32_t>(c.time) & 0xFFFFFF));
}

// doc pr/109 sec 9: exclusion-decision dump (env WCT_EXCL_DUMP; unset => this
// function is never called and the fast path below is untouched).  Runs the
// competitor scan to completion instead of early-breaking, so the recorded
// min_other is the TRUE nearest-competitor distance rather than "the first one
// that tied or beat us".  The returned decision is identical to the fast path:
//   fast path keeps iff  min_dis < 0.3 cm  OR  no other has dis <= min_dis
//   here      keeps iff  min_dis < 0.3 cm  OR  min-over-others > min_dis
// which are the same predicate.
bool TrackFitting::exclusion_keep_dump(const std::shared_ptr<PR::Segment>& segment,
                                       const std::vector<std::shared_ptr<PR::Segment>>& all_segments,
                                       const WireCell::Point& test_point, const Coord2D& coord,
                                       int apa, int face, int plane, double min_dis_track)
{
    double min_other = 1e9;
    for (const auto& other_seg : all_segments) {
        if (other_seg == segment) continue;
        const double d = exclusion_closest_2d_dis(other_seg, test_point, apa, face, plane);
        if (d < min_other) min_other = d;
    }
    const bool floored = (min_dis_track < 0.3 * units::cm);
    const bool keep = floored || (min_other > min_dis_track);

    double q = 0; int flag = -1;
    CoordReadout coord_key(coord.apa, coord.time, coord.channel);
    auto charge_it = m_charge_data.find(coord_key);
    if (charge_it != m_charge_data.end()) { q = charge_it->second.charge; flag = charge_it->second.flag; }

    fprintf(m_excl_dump, "%d %d %d %d %d %d %d %.1f %d %.4f %.4f %d %d %zu %.3f %.3f %.3f\n",
            m_traj_dump_call, m_traj_dump_stage, plane, apa, face, coord.wire, coord.time,
            q, flag, min_dis_track / units::cm, min_other / units::cm,
            (int)keep, (int)floored, all_segments.size(),
            m_excl_dump_pt.x() / units::cm, m_excl_dump_pt.y() / units::cm,
            m_excl_dump_pt.z() / units::cm);
    return keep;
}

// pr_ml doc 87b -- the exact competitor index (Xin's word 2026-11-23, "Exact
// competitor index"; registered in doc 87b before the code).
//
// update_association's competitor scan asks every other segment of the cluster
// for its 2-D distance to a cell (one k-d query each, early break at the first
// segment as close or closer): cells x segments per pass.  On an FD-HD tuning
// event with 414 segments in one cluster that scan was 79 % of the CPU (doc 87b
// profile read).  The index answers "which segments could lie within r of the
// cell" from a 2-D grid per (plane, face, apa) over every segment's exclusion
// cloud ("fit", else "main": exclusion_closest_2d_dis' choice); each occupied
// grid cell lists the segments with a stored 2-D point in it.  Only those
// candidates are then asked, in all_segments order, with the unchanged
// exclusion_closest_2d_dis and the unchanged '<=' and early break.  A segment
// the grid leaves out has every stored point outside the enlarged radius, so
// its distance exceeds r and it could not have dropped the cell: every decision
// equals the full scan's, ties and the 1e9 sentinel included.
//
// The full scan still runs when the own distance is kRMax or more (the 1e9 "no
// measurement" case among them), when the chosen clouds do not all carry the
// same wpid_params (one projection must serve every segment), when
// all_segments is not the vector the index was built on, and when a 2-D tree
// is not in owned storage.  Clouds are replaced between segments within one
// pass (set_fit_associate_vec after each segment's loop), so every
// update_association call refreshes each segment's chosen cloud (object and
// size), and a grid re-indexes exactly the segments that changed before it is
// read.  The grid holds the clouds it indexed alive, so a freed cloud's address
// cannot come back as a "same" cloud.
static std::shared_ptr<const Facade::DynamicPointCloud> exclusion_cloud(const std::shared_ptr<PR::Segment>& seg)
{
    std::shared_ptr<const Facade::DynamicPointCloud> dpc = seg->dpcloud("fit");
    if (!dpc || dpc->npoints() == 0) dpc = seg->dpcloud("main");
    if (!dpc || dpc->npoints() == 0) return nullptr;
    return dpc;
}

struct TrackFitting::ExclusionIndex {
    static constexpr double kCell = 10.0;   // grid cell edge (WCT length units: mm)
    static constexpr double kRMax = 200.0;  // own distances at or above this: the full scan

    using dpc_ptr = std::shared_ptr<const Facade::DynamicPointCloud>;

    const std::vector<std::shared_ptr<PR::Segment>>* segs{nullptr};
    std::vector<dpc_ptr> cur;          // chosen cloud per segment (nullptr: none)
    std::vector<size_t> cur_n;
    dpc_ptr ref;                       // the projection reference
    std::map<WirePlaneId, std::tuple<Facade::geo_point_t, double, double, double>> ref_params;
    bool have_ref{false};
    size_t n_mismatch{0};              // chosen clouds whose wpid_params differ from ref_params
    std::vector<char> mismatch;
    uint64_t gen{1};                   // bumps whenever a chosen cloud changes

    struct Grid {
        uint64_t gen{0};
        bool ok{true};                 // false: a tree not in owned storage (full scan)
        std::vector<dpc_ptr> built;    // per segment: the cloud indexed here
        std::vector<size_t> built_n;
        std::vector<std::vector<uint64_t>> cells;   // per segment: its occupied cells
        std::unordered_map<uint64_t, std::vector<int>> grid;   // cell -> segments
    };
    std::unordered_map<int, Grid> grids;   // key: (apa * 8 + face) * 4 + plane

    std::vector<uint32_t> mark;            // per segment: last query stamp
    uint32_t stamp{0};
    std::vector<int> cand;

    explicit ExclusionIndex(const std::vector<std::shared_ptr<PR::Segment>>& s)
      : segs(&s), cur(s.size()), cur_n(s.size(), 0), mismatch(s.size(), 0), mark(s.size(), 0) {}

    static int64_t cell_of(double v) { return static_cast<int64_t>(std::floor(v / kCell)); }
    static uint64_t cell_key(int64_t cx, int64_t cy)
    {
        return (static_cast<uint64_t>(cx) << 32) ^ static_cast<uint64_t>(static_cast<uint32_t>(cy));
    }

    bool valid() const { return have_ref && n_mismatch == 0 && !ref_params.empty(); }

    // Bring every segment's chosen cloud up to date (once per update_association call).
    void refresh()
    {
        const auto& S = *segs;
        for (size_t i = 0; i < S.size(); ++i) {
            dpc_ptr d = exclusion_cloud(S[i]);
            const size_t n = d ? d->npoints() : 0;
            if (d == cur[i] && n == cur_n[i]) continue;
            cur[i] = d;
            cur_n[i] = n;
            ++gen;
            if (d && !have_ref) {
                ref = d;
                ref_params = d->get_wpid_params();
                have_ref = true;
            }
            const char mm = (d && !(d->get_wpid_params() == ref_params)) ? 1 : 0;
            if (mm && !mismatch[i]) ++n_mismatch;
            else if (!mm && mismatch[i]) --n_mismatch;
            mismatch[i] = mm;
        }
    }

    // Re-index the segments whose chosen cloud changed since this grid was read.
    void update(Grid& g, int plane, int face, int apa)
    {
        const size_t n = segs->size();
        if (g.built.size() != n) {
            g.built.assign(n, nullptr);
            g.built_n.assign(n, 0);
            g.cells.assign(n, {});
        }
        for (size_t i = 0; i < n; ++i) {
            if (g.built[i] == cur[i] && g.built_n[i] == cur_n[i]) continue;
            for (const auto c : g.cells[i]) {
                auto it = g.grid.find(c);
                if (it == g.grid.end()) continue;
                auto& v = it->second;
                v.erase(std::remove(v.begin(), v.end(), static_cast<int>(i)), v.end());
                if (v.empty()) g.grid.erase(it);
            }
            g.cells[i].clear();
            g.built[i] = cur[i];
            g.built_n[i] = cur_n[i];
            if (!cur[i]) continue;
            const auto* t = cur[i]->kd2d_find(plane, face, apa);
            if (!t || t->npoints() == 0) continue;
            const auto& cols = t->points();
            const size_t np = t->npoints();
            if (cols.size() != 2 || cols[0].size() != np || cols[1].size() != np) {
                g.ok = false;
                return;
            }
            auto& cl = g.cells[i];
            cl.reserve(np);
            for (size_t j = 0; j < np; ++j) cl.push_back(cell_key(cell_of(cols[0][j]), cell_of(cols[1][j])));
            std::sort(cl.begin(), cl.end());
            cl.erase(std::unique(cl.begin(), cl.end()), cl.end());
            for (const auto c : cl) g.grid[c].push_back(static_cast<int>(i));
        }
    }

    // The segments with a stored 2-D point within r (enlarged) of the cell, in
    // all_segments order; nullptr when this grid cannot be used.
    const std::vector<int>* query(int plane, int face, int apa, const WireCell::Point& p, double r)
    {
        Grid& g = grids[(apa * 8 + face) * 4 + plane];
        if (g.gen != gen) {
            update(g, plane, face, apa);
            g.gen = gen;
        }
        if (!g.ok) return nullptr;
        const auto q = ref->project_2d(p, plane, face, apa);
        const double rr = r * (1.0 + 1e-9) + 1e-6;
        const int64_t x0 = cell_of(q[0] - rr), x1 = cell_of(q[0] + rr);
        const int64_t y0 = cell_of(q[1] - rr), y1 = cell_of(q[1] + rr);
        if (++stamp == 0) {
            std::fill(mark.begin(), mark.end(), 0);
            stamp = 1;
        }
        cand.clear();
        for (int64_t cx = x0; cx <= x1; ++cx) {
            for (int64_t cy = y0; cy <= y1; ++cy) {
                auto it = g.grid.find(cell_key(cx, cy));
                if (it == g.grid.end()) continue;
                for (const int s : it->second) {
                    if (mark[s] != stamp) {
                        mark[s] = stamp;
                        cand.push_back(s);
                    }
                }
            }
        }
        std::sort(cand.begin(), cand.end());
        return &cand;
    }
};

void TrackFitting::exclusion_index_begin(const std::vector<std::shared_ptr<PR::Segment>>& segments)
{
    m_excl_index = std::make_shared<ExclusionIndex>(segments);
}

void TrackFitting::exclusion_index_end() { m_excl_index.reset(); }

bool TrackFitting::exclusion_competitors_keep(const std::shared_ptr<PR::Segment>& segment,
                                              const std::vector<std::shared_ptr<PR::Segment>>& all_segments,
                                              const WireCell::Point& test_point,
                                              int apa, int face, int plane, double min_dis_track)
{
    ExclusionIndex* ix = m_excl_index.get();
    if (ix && ix->segs == &all_segments && ix->valid() && min_dis_track < ExclusionIndex::kRMax) {
        const std::vector<int>* cand = ix->query(plane, face, apa, test_point, min_dis_track);
        if (cand) {
            ++m_excl_index_used;
            for (const int i : *cand) {
                const auto& other_seg = all_segments[i];
                if (other_seg == segment) continue;
                const double temp_dis = exclusion_closest_2d_dis(other_seg, test_point, apa, face, plane);
                if (temp_dis <= min_dis_track) return false;
            }
            return true;
        }
    }
    // The full scan (today's loop).
    for (const auto& other_seg : all_segments) {
        if (other_seg == segment) continue;
        const double temp_dis = exclusion_closest_2d_dis(other_seg, test_point, apa, face, plane);
        if (temp_dis <= min_dis_track) return false;
    }
    return true;
}

void TrackFitting::update_association(std::shared_ptr<PR::Segment> segment,
                                      const std::vector<std::shared_ptr<PR::Segment>>& all_segments,
                                      PlaneData& temp_2dut, PlaneData& temp_2dvt, PlaneData& temp_2dwt,
                                      ExclusionDecisionCache* decision_cache){
    if (!m_graph || !segment) return;

    // pr_ml doc 87b: bring the exclusion index's view of every segment's cloud
    // up to date (clouds are replaced between segments within one pass).
    if (m_excl_index && !m_excl_dump && m_excl_index->segs == &all_segments) m_excl_index->refresh();

    // doc pr/98: the former `cluster`/`transform` locals here were dead (never
    // read below; the prototype's update_association takes no transform either,
    // PR3DCluster_multi_track_fitting.h:970) and their m_pcts dereference was
    // the only obstacle to a fixture-level doctest.  Removed.

    // all_segments is pre-built by the caller (form_map_graph) and shared across all points
    // of a segment, avoiding a redundant O(S) rebuild per fit point (S3.4.1).
    // It comes from get_segment_edges(), which m_cluster_filter restricts to the
    // fitted cluster's own segments -- the same-cluster arbitration the prototype
    // enforces via its get_cluster_id() filter (PR3DCluster_multi_track_fitting.h:739-748).
    // Every m_fit_exclusion call site passes a cluster filter; an exclusion call with a
    // nullptr filter would arbitrate against the whole graph and diverge from the prototype.

    // doc pr/98: DynamicPointCloud::get_closest_2d_point_info returns a -1.0
    // sentinel when a segment has no points at the queried (plane,face,apa) --
    // e.g. a competitor segment on the other drift face.  The prototype's
    // ToyPointCloud::get_closest_2d_dis returns 1e9 there (empty kd-tree,
    // prototype data/src/ToyPointCloud.cxx:415-437), i.e. "no measurement".
    // Unguarded, the -1.0 poisons min_dis1_track (one cross-face competitor
    // strips every cell beyond the 0.3 cm floor) and inverts min_dis_track
    // (always-keep).  Map negatives to 1e9 for prototype parity.

    // doc pr/98 perf, all three plane loops:
    //  - decision cache: the keep test is fit-point-independent, so a cell
    //    already decided for this segment (this pass) is not recomputed;
    //  - 0.3 cm floor first: such a cell is kept regardless of competitors,
    //    so the competitor scan is skipped entirely;
    //  - early break: one competitor at distance <= min_dis_track already
    //    forces the drop (the keep rule is strict '<').
    // All three reproduce the plain rule
    //   keep <=> min_dis_track < min-over-others || min_dis_track < 0.3 cm
    // decision-for-decision.

    // Process U plane (plane 0)
    std::set<Coord2D> save_2dut;
    for (auto it = temp_2dut.associated_2d_points.begin(); it != temp_2dut.associated_2d_points.end(); it++) {
        const auto& coord = *it;

        if (decision_cache) {
            auto hit = decision_cache->find(exclusion_cache_key(coord));
            if (hit != decision_cache->end()) {
                if (hit->second) save_2dut.insert(coord);
                continue;
            }
        }

        int apa = coord.apa;
        int face = coord.face;

        auto offset_it = wpid_offsets.find(WirePlaneId(kAllLayers, face, apa));
        auto slope_it = wpid_slopes.find(WirePlaneId(kAllLayers, face, apa));

        if (offset_it == wpid_offsets.end() || slope_it == wpid_slopes.end()) continue;

        auto offset_t = std::get<0>(offset_it->second);
        auto offset_u = std::get<1>(offset_it->second);
        auto slope_x = std::get<0>(slope_it->second);
        auto slope_yu = std::get<1>(slope_it->second).first;

        double raw_x = (coord.time - offset_t) / slope_x;
        double raw_y = (coord.wire - offset_u)/slope_yu;
        if (!m_excl_x_shift.empty()) {   // doc pdvd/45: raw -> t0-corrected frame
            auto sh = m_excl_x_shift.find(WirePlaneId(kAllLayers, face, apa).ident());
            if (sh != m_excl_x_shift.end()) raw_x -= sh->second;
        }

        WireCell::Point test_point(raw_x, raw_y, 0);

        double min_dis_track = exclusion_closest_2d_dis(segment, test_point, apa, face, 0);

        bool keep = true;
        if (m_excl_dump) {   // doc pr/109 sec 9, debug only; same decision, full scan
            keep = exclusion_keep_dump(segment, all_segments, test_point, coord, apa, face, 0, min_dis_track);
        }
        else if (min_dis_track >= 0.3 * units::cm) {
            // pr_ml doc 87b: the same scan through the exact competitor index
            // (candidates only, re-checked with exclusion_closest_2d_dis).
            keep = exclusion_competitors_keep(segment, all_segments, test_point, apa, face, 0, min_dis_track);
        }

        if (decision_cache) (*decision_cache)[exclusion_cache_key(coord)] = keep;
        if (keep) save_2dut.insert(coord);
    }

    // Process V plane (plane 1)
    std::set<Coord2D> save_2dvt;
    for (auto it = temp_2dvt.associated_2d_points.begin(); it != temp_2dvt.associated_2d_points.end(); it++) {
        const auto& coord = *it;

        if (decision_cache) {
            auto hit = decision_cache->find(exclusion_cache_key(coord));
            if (hit != decision_cache->end()) {
                if (hit->second) save_2dvt.insert(coord);
                continue;
            }
        }

        int apa = coord.apa;
        int face = coord.face;

        auto offset_it = wpid_offsets.find(WirePlaneId(kAllLayers, face, apa));
        auto slope_it = wpid_slopes.find(WirePlaneId(kAllLayers, face, apa));

        if (offset_it == wpid_offsets.end() || slope_it == wpid_slopes.end()) continue;

        auto offset_t = std::get<0>(offset_it->second);
        auto offset_v = std::get<2>(offset_it->second);
        auto slope_x = std::get<0>(slope_it->second);
        auto slope_yv = std::get<2>(slope_it->second).first;

        double raw_x = (coord.time - offset_t) / slope_x;
        double raw_y = (coord.wire - offset_v)/slope_yv;
        if (!m_excl_x_shift.empty()) {   // doc pdvd/45: raw -> t0-corrected frame
            auto sh = m_excl_x_shift.find(WirePlaneId(kAllLayers, face, apa).ident());
            if (sh != m_excl_x_shift.end()) raw_x -= sh->second;
        }
        WireCell::Point test_point(raw_x, raw_y, 0);

        double min_dis_track = exclusion_closest_2d_dis(segment, test_point, apa, face, 1);

        bool keep = true;
        if (m_excl_dump) {   // doc pr/109 sec 9, debug only; same decision, full scan
            keep = exclusion_keep_dump(segment, all_segments, test_point, coord, apa, face, 1, min_dis_track);
        }
        else if (min_dis_track >= 0.3 * units::cm) {
            // pr_ml doc 87b: the same scan through the exact competitor index
            // (candidates only, re-checked with exclusion_closest_2d_dis).
            keep = exclusion_competitors_keep(segment, all_segments, test_point, apa, face, 1, min_dis_track);
        }

        if (decision_cache) (*decision_cache)[exclusion_cache_key(coord)] = keep;
        if (keep) save_2dvt.insert(coord);
    }

    // Process W plane (plane 2)
    std::set<Coord2D> save_2dwt;
    for (auto it = temp_2dwt.associated_2d_points.begin(); it != temp_2dwt.associated_2d_points.end(); it++) {
        const auto& coord = *it;

        if (decision_cache) {
            auto hit = decision_cache->find(exclusion_cache_key(coord));
            if (hit != decision_cache->end()) {
                if (hit->second) save_2dwt.insert(coord);
                continue;
            }
        }

        int apa = coord.apa;
        int face = coord.face;

        auto offset_it = wpid_offsets.find(WirePlaneId(kAllLayers, face, apa));
        auto slope_it = wpid_slopes.find(WirePlaneId(kAllLayers, face, apa));

        if (offset_it == wpid_offsets.end() || slope_it == wpid_slopes.end()) continue;

        auto offset_t = std::get<0>(offset_it->second);
        auto offset_w = std::get<3>(offset_it->second);
        auto slope_x = std::get<0>(slope_it->second);
        auto slope_zw = std::get<3>(slope_it->second).second;

        // W plane measures Z (angle_w = 0, slope_yw = 0): reconstruct Z from wire index.
        // Using slope_yw (= -sin(angle_w)/pitch_w = 0) here would cause divide-by-zero.
        double raw_x = (coord.time - offset_t) / slope_x;
        double raw_z = (coord.wire - offset_w) / slope_zw;
        if (!m_excl_x_shift.empty()) {   // doc pdvd/45: raw -> t0-corrected frame
            auto sh = m_excl_x_shift.find(WirePlaneId(kAllLayers, face, apa).ident());
            if (sh != m_excl_x_shift.end()) raw_x -= sh->second;
        }
        WireCell::Point test_point(raw_x, 0, raw_z);

        double min_dis_track = exclusion_closest_2d_dis(segment, test_point, apa, face, 2);

        bool keep = true;
        if (m_excl_dump) {   // doc pr/109 sec 9, debug only; same decision, full scan
            keep = exclusion_keep_dump(segment, all_segments, test_point, coord, apa, face, 2, min_dis_track);
        }
        else if (min_dis_track >= 0.3 * units::cm) {
            // pr_ml doc 87b: the same scan through the exact competitor index
            // (candidates only, re-checked with exclusion_closest_2d_dis).
            keep = exclusion_competitors_keep(segment, all_segments, test_point, apa, face, 2, min_dis_track);
        }

        if (decision_cache) (*decision_cache)[exclusion_cache_key(coord)] = keep;
        if (keep) save_2dwt.insert(coord);
    }

    // Update the input plane data with filtered results
    temp_2dut.associated_2d_points = save_2dut;
    temp_2dvt.associated_2d_points = save_2dvt;
    temp_2dwt.associated_2d_points = save_2dwt;
}


// doc pr/49: own-blob-coverage predicate for the fit_blob_coverage knob.
// A blob covers (wire, time) in `plane` iff time (tick) is in
// [slice_index_min - tol_ticks, slice_index_max + tol_ticks) and wire is in
// the blob's half-open per-plane interval widened by tol_cells.  The
// time_blob_map() key is blob->slice_index_min() (unit: tick), so the key
// window below assumes uniform slice width == nticks_per_slice (true per
// detector; the per-blob interval check re-verifies inclusion, so a wider
// blob could only be missed, never wrongly matched).
bool TrackFitting::is_cell_covered_by_own_blobs(const Facade::Cluster* cluster, int apa, int face,
                                                int plane, int wire, int time,
                                                int tol_cells, int nticks_per_slice) const
{
    const auto& tbm = cluster->time_blob_map();
    auto ait = tbm.find(apa);
    if (ait == tbm.end()) return false;
    auto fit = ait->second.find(face);
    if (fit == ait->second.end()) return false;
    const auto& smap = fit->second;

    const int tol_ticks = tol_cells * nticks_per_slice;
    // covering keys satisfy time - tol_ticks - width < key <= time + tol_ticks
    auto it = smap.lower_bound(time - tol_ticks - nticks_per_slice + 1);
    const auto end = smap.upper_bound(time + tol_ticks);
    for (; it != end; ++it) {
        for (const auto* blob : it->second) {
            if (time < blob->slice_index_min() - tol_ticks) continue;
            if (time >= blob->slice_index_max() + tol_ticks) continue;
            int wmin = 0, wmax = 0;
            switch (plane) {
                case 0: wmin = blob->u_wire_index_min(); wmax = blob->u_wire_index_max(); break;
                case 1: wmin = blob->v_wire_index_min(); wmax = blob->v_wire_index_max(); break;
                default: wmin = blob->w_wire_index_min(); wmax = blob->w_wire_index_max(); break;
            }
            if (wire >= wmin - tol_cells && wire < wmax + tol_cells) return true;
        }
    }
    return false;
}

// doc pr/49 (round 3, scope-aware): foreign-coverage half of the
// fit_blob_coverage test -- does any OUT-OF-SCOPE cluster claim this cell?
// Out-of-scope = not the fitted cluster and not in m_cov_fit_scope (clusters
// owning a segment in the current fit; rebuild_cov_fit_scope below).
// Clusters fitted together in the same PR graph are aware of each other --
// their shared projections are legitimate charge, never a ghost (57441's
// claimant, cluster 13, owns ZERO segments and stays foreign).  ghost_dis > 0
// adds an optional 3D distance gate (`other->get_closest_dis(p) > ghost_dis`);
// the round-3 default is 0 = scope-only.  Existential OR over the grouping's
// clusters (stable child order, and order cannot affect an OR), each via the
// same interval-search predicate above; the kd query runs only for a cluster
// that actually covers the cell, so the common case never pays it.
// doc pdvd/28 T1: build (or re-validate) the per-grouping coverage index --
// see the header.  Cost O(total blobs) per rebuild; rebuilt only when the
// (cluster, nblobs) signature of children() changed.
static const bool s_cov_census = std::getenv("WCT_TF_COVERAGE_CENSUS") != nullptr;

void TrackFitting::ensure_cov_index(const Facade::Grouping* grouping) const
{
    const auto& kids = grouping->children();
    bool fresh = (m_cov_index.grouping == grouping && m_cov_index.signature.size() == kids.size());
    for (size_t i = 0; fresh && i < kids.size(); ++i) {
        if (m_cov_index.signature[i].first != kids[i] ||
            m_cov_index.signature[i].second != static_cast<size_t>(kids[i]->nchildren())) {
            fresh = false;
        }
    }
    if (fresh) return;
    m_cov_index.grouping = grouping;
    m_cov_index.signature.clear();
    m_cov_index.by_face.clear();
    m_cov_index.signature.reserve(kids.size());
    for (const auto* c : kids) {
        m_cov_index.signature.emplace_back(c, static_cast<size_t>(c->nchildren()));
        for (const auto& [apa, fmap] : c->time_blob_map()) {
            for (const auto& [face, smap] : fmap) {
                CovBox box;
                box.cluster = c;
                bool first = true;
                for (const auto& [key, blobs] : smap) {
                    for (const auto* b : blobs) {
                        const int smin = b->slice_index_min(), smax = b->slice_index_max();
                        const int wmin[3] = {b->u_wire_index_min(), b->v_wire_index_min(), b->w_wire_index_min()};
                        const int wmax[3] = {b->u_wire_index_max(), b->v_wire_index_max(), b->w_wire_index_max()};
                        if (first) {
                            box.smin = smin; box.smax = smax;
                            for (int q = 0; q < 3; ++q) { box.wmin[q] = wmin[q]; box.wmax[q] = wmax[q]; }
                            first = false;
                            continue;
                        }
                        box.smin = std::min(box.smin, smin);
                        box.smax = std::max(box.smax, smax);
                        for (int q = 0; q < 3; ++q) {
                            box.wmin[q] = std::min(box.wmin[q], wmin[q]);
                            box.wmax[q] = std::max(box.wmax[q], wmax[q]);
                        }
                    }
                }
                if (!first) m_cov_index.by_face[{apa, face}].push_back(box);
            }
        }
    }
    if (s_cov_census) {
        size_t nboxes = 0;
        for (const auto& kv : m_cov_index.by_face) nboxes += kv.second.size();
        s_log->debug("TF_COV_CENSUS index rebuilt: clusters={} faces={} boxes={} | since last: calls={} visited={} box_pass={} covered={}",
                     kids.size(), m_cov_index.by_face.size(), nboxes,
                     m_cov_census[0], m_cov_census[1], m_cov_census[2], m_cov_census[3]);
        for (auto& v : m_cov_census) v = 0;
    }
}

void TrackFitting::flush_lifetime_census()
{
    // icarus/docs/04: census of the electron-lifetime correction (knob on only).
    if (m_params.electron_lifetime > 0 && (m_lifetime_ncorr + m_lifetime_nskip) > 0) {
        SPDLOG_LOGGER_INFO(s_log, "electron_lifetime: tau = {:.4g} ms, {} fitted points corrected, {} skipped (no matched flash / no live face)",
                           m_params.electron_lifetime / units::ms, m_lifetime_ncorr, m_lifetime_nskip);
    }
    m_lifetime_ncorr = m_lifetime_nskip = 0;
}

TrackFitting::~TrackFitting()
{
    flush_lifetime_census();
    if (s_cov_census && m_cov_census[0]) {
        s_log->debug("TF_COV_CENSUS at destruction: calls={} visited={} box_pass={} covered={}",
                     m_cov_census[0], m_cov_census[1], m_cov_census[2], m_cov_census[3]);
    }
}

bool TrackFitting::is_cell_covered_by_foreign_blobs(const Facade::Grouping* grouping,
                                                    const Facade::Cluster* cluster,
                                                    const WireCell::Point& p, double ghost_dis,
                                                    int apa, int face,
                                                    int plane, int wire, int time,
                                                    int tol_cells, int nticks_per_slice,
                                                    const Facade::Cluster** claimant) const
{
    if (!grouping) return false;
    // doc pdvd/28 T1: walk the (apa,face) index instead of every cluster in
    // the grouping.  A cluster with no blob in this (apa,face) can never
    // cover the cell (is_cell_covered_by_own_blobs returns false at the
    // apa/face lookups); a cluster whose box excludes (time, wire) can never
    // cover it either (every blob interval lies inside the box).  Survivors
    // are visited in children() order with the verbatim predicate.
    if (m_cov_index.grouping != grouping || m_cov_index.signature.size() != grouping->children().size()) {
        ensure_cov_index(grouping);
    }
    if (s_cov_census) ++m_cov_census[0];
    auto fit = m_cov_index.by_face.find({apa, face});
    if (fit == m_cov_index.by_face.end()) return false;
    const int tol_ticks = tol_cells * nticks_per_slice;
    const int pl = (plane == 0) ? 0 : (plane == 1) ? 1 : 2;
    for (const auto& box : fit->second) {
        const auto* other = box.cluster;
        if (other == cluster) continue;
        if (s_cov_census) ++m_cov_census[1];
        if (time < box.smin - tol_ticks || time >= box.smax + tol_ticks) continue;
        if (wire < box.wmin[pl] - tol_cells || wire >= box.wmax[pl] + tol_cells) continue;
        if (s_cov_census) ++m_cov_census[2];
        if (m_cov_fit_scope.count(other)) continue;
        if (!is_cell_covered_by_own_blobs(other, apa, face, plane, wire, time,
                                          tol_cells, nticks_per_slice)) continue;
        if (s_cov_census) ++m_cov_census[3];
        if (ghost_dis <= 0 || other->get_closest_dis(p) > ghost_dis) {
            if (claimant) *claimant = other;
            return true;
        }
    }
    return false;
}

// doc pr/49 round 3: collect the fitting scope -- every cluster owning a
// segment in the current fit.  Fresh walk of m_graph's edges (same idiom as
// sync_from_graph; NOT the m_cluster_edges cache, which the single-tracking
// path never rebuilds and which would be stale there), plus the explicit
// segment's cluster on the form_map path.  Deliberately NOT filtered by
// m_cluster_filter: when the fit is filtered to one cluster's segments, the
// other graph clusters are still fitted together in the same pattern and
// their shared projections stay legitimate.
void TrackFitting::rebuild_cov_fit_scope(const std::shared_ptr<PR::Segment>& seg)
{
    m_cov_fit_scope.clear();
    m_cov_vtx_info.clear();
    if (m_grouping) ensure_cov_index(m_grouping);   // doc pdvd/28 T1: full signature check per pass
    if (m_graph) {
        for (const auto& ed : PR::ordered_edges(*m_graph)) {
            auto& edge_bundle = (*m_graph)[ed];
            if (edge_bundle.segment && edge_bundle.segment->cluster()) {
                m_cov_fit_scope.insert(edge_bundle.segment->cluster());
            }
        }
        // doc pr/50: vertex positions + degrees for sentinel diagnostics.
        for (const auto& nd : PR::ordered_nodes(*m_graph)) {
            const auto& vtx = (*m_graph)[nd].vertex;
            if (!vtx) continue;
            const WireCell::Point vp = vtx->fit().valid() ? vtx->fit().point : vtx->wcpt().point;
            m_cov_vtx_info.emplace_back(vp, static_cast<int>(boost::out_degree(nd, *m_graph)));
        }
    }
    if (seg && seg->cluster()) m_cov_fit_scope.insert(seg->cluster());
}

 void TrackFitting::examine_point_association(std::shared_ptr<PR::Segment> segment, WireCell::Point &p, PlaneData& temp_2dut, PlaneData& temp_2dvt, PlaneData& temp_2dwt, bool flag_end_point, double charge_cut){

    // Get cluster from segment
    auto cluster = segment->cluster();
    const auto transform = m_pcts->pc_transform(cluster->get_scope_transform(cluster->get_default_scope()));
    double cluster_t0 = cluster->get_cluster_t0();

    auto first_blob = segment->cluster()->children()[0];
    int cur_ntime_ticks = first_blob->slice_index_max() - first_blob->slice_index_min();

    // find the apa and face ...
    auto wpid = m_dv->contained_by(p);
    int apa = wpid.apa();
    int face = wpid.face();
    
    if (apa == -1 || face == -1) return;

    // // Convert 3D point to wire/time coordinates for each plane
    geo_point_t p_raw = transform->backward(p, cluster_t0, face, apa);
    auto [time_u, wire_u] = tick_and_wire(p_raw, apa, face, 0);
    auto [time_v, wire_v] = tick_and_wire(p_raw, apa, face, 1);
    auto [time_w, wire_w] = tick_and_wire(p_raw, apa, face, 2);

    std::set<int> temp_types_u;
    std::set<int> temp_types_v;
    std::set<int> temp_types_w;
    
    std::set<Coord2D> saved_2dut;
    std::set<Coord2D> saved_2dvt;
    std::set<Coord2D> saved_2dwt;

    std::vector<float> results;
    results.resize(3,0);
    
    // doc pr/49 (fit_blob_coverage knob, C++ default -1 = off): when on,
    // classify live candidate cells that are OUTSIDE the fitted cluster's
    // own blob coverage AND INSIDE an OUT-OF-SCOPE cluster's (round 3: one
    // with no segment in the current fit, per m_cov_fit_scope) as
    // foreign-ghost cells -- the 18255-57441 V-plane projection ghost enters
    // here as real charge from a cluster 163 cm away, with zero segments in
    // the pattern, whose own tiled footprint claims those cells.  Such cells
    // STAY in the association but fit_point down-weights them by
    // fit_blob_coverage_weight (owner: a dead-channel region can leave good
    // single-view charge with no 3D image, which the fit must still use --
    // deweight, don't drop).  Cells covered by nobody, or claimed by a
    // cluster fitted together with this one (in m_cov_fit_scope), keep full
    // weight, so events with no out-of-scope overlap are untouched.  Live
    // (flag 1) cells only: dead-derived cells (flag 0) and the rescue
    // anchors injected below are exempt.  End/vertex points are exempt via
    // flag_end_point (which also covers form_map_graph's dummy-segment
    // vertex calls, where segment->cluster() may not be the vertex's own
    // cluster).
    const bool cov_on = (m_params.fit_blob_coverage >= 0) && !flag_end_point;
    const int cov_tol = cov_on ? static_cast<int>(m_params.fit_blob_coverage) : 0;
    const double cov_gdis = m_params.fit_blob_coverage_ghost_dis;
    std::set<Coord2D> dw_2dut, dw_2dvt, dw_2dwt;
    // doc pr/50 sentinel diagnostics: claimant clusters (keyed by stable
    // cluster id) and how many deweighted cells the OWN cluster would cover
    // at tolerance cov_tol+2 (near-vertex tiling-edge indicator).
    std::map<int, const Facade::Cluster*> cov_claimants;
    int cov_own_tol2 = 0;

    // Process U plane
    for (auto it = temp_2dut.associated_2d_points.begin(); it != temp_2dut.associated_2d_points.end(); it++){
        CoordReadout coord_key(it->apa, it->time, it->channel);
        auto charge_it = m_charge_data.find(coord_key);
        if (charge_it != m_charge_data.end() && charge_it->second.charge > charge_cut) {
            if (cov_on && charge_it->second.flag == 1 &&
                !cell_in_own_blobs(cluster, it->apa, it->face, 0, it->wire, it->time, cov_tol, cur_ntime_ticks)) {
                const Facade::Cluster* clmt = nullptr;
                if (is_cell_covered_by_foreign_blobs(m_grouping, cluster, p, cov_gdis, it->apa, it->face, 0, it->wire, it->time, cov_tol, cur_ntime_ticks, &clmt)) {
                    dw_2dut.insert(*it);
                    if (clmt) cov_claimants.emplace(clmt->get_cluster_id(), clmt);
                    if (is_cell_covered_by_own_blobs(cluster, it->apa, it->face, 0, it->wire, it->time, cov_tol + 2, cur_ntime_ticks)) ++cov_own_tol2;
                }
            }
            temp_types_u.insert(charge_it->second.flag);
            if (charge_it->second.flag == 0) results.at(0)++;
            saved_2dut.insert(*it);
        }
    }

    // Process V plane
    for (auto it = temp_2dvt.associated_2d_points.begin(); it != temp_2dvt.associated_2d_points.end(); it++){
        CoordReadout coord_key(it->apa, it->time, it->channel);
        auto charge_it = m_charge_data.find(coord_key);
        // std::cout << "V: " << it->time/4 << " " << it->channel << " " << std::endl;
        if (charge_it != m_charge_data.end() && charge_it->second.charge > charge_cut) {
        // std::cout << "V: " << it->time/4 << " " << it->channel << " " << charge_it->second.charge << " " << charge_cut << std::endl;

            if (cov_on && charge_it->second.flag == 1 &&
                !cell_in_own_blobs(cluster, it->apa, it->face, 1, it->wire, it->time, cov_tol, cur_ntime_ticks)) {
                const Facade::Cluster* clmt = nullptr;
                if (is_cell_covered_by_foreign_blobs(m_grouping, cluster, p, cov_gdis, it->apa, it->face, 1, it->wire, it->time, cov_tol, cur_ntime_ticks, &clmt)) {
                    dw_2dvt.insert(*it);
                    if (clmt) cov_claimants.emplace(clmt->get_cluster_id(), clmt);
                    if (is_cell_covered_by_own_blobs(cluster, it->apa, it->face, 1, it->wire, it->time, cov_tol + 2, cur_ntime_ticks)) ++cov_own_tol2;
                }
            }
            temp_types_v.insert(charge_it->second.flag);
            if (charge_it->second.flag == 0) results.at(1)++;
            saved_2dvt.insert(*it);
        }
    }

    // Process W plane
    for (auto it = temp_2dwt.associated_2d_points.begin(); it != temp_2dwt.associated_2d_points.end(); it++){
        CoordReadout coord_key(it->apa, it->time, it->channel);
        auto charge_it = m_charge_data.find(coord_key);
        if (charge_it != m_charge_data.end() && charge_it->second.charge > charge_cut) {
            if (cov_on && charge_it->second.flag == 1 &&
                !cell_in_own_blobs(cluster, it->apa, it->face, 2, it->wire, it->time, cov_tol, cur_ntime_ticks)) {
                const Facade::Cluster* clmt = nullptr;
                if (is_cell_covered_by_foreign_blobs(m_grouping, cluster, p, cov_gdis, it->apa, it->face, 2, it->wire, it->time, cov_tol, cur_ntime_ticks, &clmt)) {
                    dw_2dwt.insert(*it);
                    if (clmt) cov_claimants.emplace(clmt->get_cluster_id(), clmt);
                    if (is_cell_covered_by_own_blobs(cluster, it->apa, it->face, 2, it->wire, it->time, cov_tol + 2, cur_ntime_ticks)) ++cov_own_tol2;
                }
            }
            temp_types_w.insert(charge_it->second.flag);
            if (charge_it->second.flag == 0) results.at(2)++;
            saved_2dwt.insert(*it);
        }
    }

    if (cov_on && (dw_2dut.size() + dw_2dvt.size() + dw_2dwt.size() > 0)) {
        // doc pr/50: diagnostic tail -- distance to (and degree of) the
        // nearest pattern vertex at fire time, per-claimant 3D distances,
        // and the tol+2 own-coverage count.  Prefix kept byte-stable for
        // the pr/49 census scripts, which anchor on the leading text.
        double cov_vdis = -1;
        int cov_vdeg = -1;
        for (const auto& [vp, deg] : m_cov_vtx_info) {
            const double d = (p - vp).magnitude();
            if (cov_vdis < 0 || d < cov_vdis) { cov_vdis = d; cov_vdeg = deg; }
        }
        std::ostringstream cov_cl;
        for (const auto& [cid, clp] : cov_claimants) {
            cov_cl << cid << ":" << std::fixed << std::setprecision(1)
                   << clp->get_closest_dis(p)/units::cm << ":" << clp->npoints() << ",";
        }
        SPDLOG_LOGGER_DEBUG(s_log, "fit_blob_coverage: deweighted foreign live cells u={} v={} w={} (tol={} w={}) at ({:.2f},{:.2f},{:.2f}) vtx_dis={:.2f} vtx_deg={} own_tol2={} claimants=[{}]",
                            dw_2dut.size(), dw_2dvt.size(), dw_2dwt.size(), cov_tol, m_params.fit_blob_coverage_weight,
                            p.x()/units::cm, p.y()/units::cm, p.z()/units::cm,
                            cov_vdis/units::cm, cov_vdeg, cov_own_tol2, cov_cl.str());
    }

    // Calculate quality ratios
    if (temp_2dut.associated_2d_points.size() != 0)
        results.at(0) = (saved_2dut.size() - results.at(0)*1.0)/temp_2dut.associated_2d_points.size();
    else
        results.at(0) = 0;
    
    if (temp_2dvt.associated_2d_points.size() != 0)
        results.at(1) = (saved_2dvt.size() - results.at(1)*1.0)/temp_2dvt.associated_2d_points.size();
    else
        results.at(1) = 0;
    
    if (temp_2dwt.associated_2d_points.size() != 0)
        results.at(2) = (saved_2dwt.size() - results.at(2)*1.0)/temp_2dwt.associated_2d_points.size();
    else
        results.at(2) = 0;

    // Reset if only flag 0 found
    if (temp_types_u.find(0) != temp_types_u.end() && temp_types_u.size() == 1){
        saved_2dut.clear();
        results.at(0) = 0;
    }
    if (temp_types_v.find(0) != temp_types_v.end() && temp_types_v.size() == 1){
        saved_2dvt.clear();
        results.at(1) = 0;
    }
    if (temp_types_w.find(0) != temp_types_w.end() && temp_types_w.size() == 1){
        saved_2dwt.clear();
        results.at(2) = 0;
    }

    // std::cout << saved_2dut.size() << " " << saved_2dvt.size() << " " << saved_2dwt.size() << " " << charge_cut << std::endl;


    // Handle dead plane scenarios
    // U and V planes are dead ...
    if (saved_2dut.size() == 0 && saved_2dvt.size() == 0 && saved_2dwt.size() != 0){
        int channel_u = get_channel_for_wire(apa, face, 0, wire_u);
        int channel_v = get_channel_for_wire(apa, face, 1, wire_v);
        saved_2dut.insert(Coord2D(apa, face, time_u, wire_u, channel_u, kUlayer));
        saved_2dvt.insert(Coord2D(apa, face, time_v, wire_v, channel_v, kVlayer));
        
        // W plane check for outliers
        if (!flag_end_point && saved_2dwt.size() > 0)
        {
            std::pair<double, double> ave_pos = std::make_pair(0,0);
            double total_charge = 0;
            for (auto it1 = saved_2dwt.begin(); it1 != saved_2dwt.end(); it1++){
                CoordReadout coord_key(it1->apa, it1->time, it1->channel);
                auto charge_it = m_charge_data.find(coord_key);
                if (charge_it != m_charge_data.end()){
                    ave_pos.first += it1->wire * charge_it->second.charge;
                    ave_pos.second += it1->time * charge_it->second.charge;
                    total_charge += charge_it->second.charge;
                }
            }
            if (total_charge != 0){
                ave_pos.first /= total_charge;
                ave_pos.second /= total_charge;
            }
            double rms = 0;
            for (auto it1 = saved_2dwt.begin(); it1 != saved_2dwt.end(); it1++){
                rms += pow(it1->wire - ave_pos.first, 2) + pow((it1->time - ave_pos.second)/cur_ntime_ticks, 2);
            }
            rms = sqrt(rms/saved_2dwt.size());

            if (sqrt(pow(ave_pos.first - wire_w, 2) + pow((ave_pos.second - time_w)/cur_ntime_ticks, 2)) > 0.75*rms && 
                saved_2dwt.size() <= 5 && saved_2dwt.size() < 0.2 * temp_2dwt.associated_2d_points.size()){
                saved_2dwt.clear();
                int channel_w = get_channel_for_wire(apa, face, 2, wire_w);
                saved_2dwt.insert(Coord2D(apa, face, time_w, wire_w, channel_w, kWlayer));
                results.at(2) = 0;
            }
        }
    }
    else if (saved_2dut.size() == 0 && saved_2dwt.size() == 0 && saved_2dvt.size() != 0){
        // U and W planes are dead ...
        int channel_u = get_channel_for_wire(apa, face, 0, wire_u);
        int channel_w = get_channel_for_wire(apa, face, 2, wire_w);
        saved_2dut.insert(Coord2D(apa, face, time_u, wire_u, channel_u, kUlayer));
        saved_2dwt.insert(Coord2D(apa, face, time_w, wire_w, channel_w, kWlayer));
        
        // V plane check for outliers
        if (!flag_end_point && saved_2dvt.size() > 0)
        {
            std::pair<double, double> ave_pos = std::make_pair(0,0);
            double total_charge = 0;
            for (auto it1 = saved_2dvt.begin(); it1 != saved_2dvt.end(); it1++){
                CoordReadout coord_key(it1->apa, it1->time, it1->channel);
                auto charge_it = m_charge_data.find(coord_key);
                if (charge_it != m_charge_data.end()){
                    ave_pos.first += it1->wire * charge_it->second.charge;
                    ave_pos.second += it1->time * charge_it->second.charge;
                    total_charge += charge_it->second.charge;
                }
            }
            if (total_charge != 0){
                ave_pos.first /= total_charge;
                ave_pos.second /= total_charge;
            }
            double rms = 0;
            for (auto it1 = saved_2dvt.begin(); it1 != saved_2dvt.end(); it1++){
                rms += pow(it1->wire - ave_pos.first, 2) + pow((it1->time - ave_pos.second)/cur_ntime_ticks, 2);
            }
            rms = sqrt(rms/saved_2dvt.size());

            if (sqrt(pow(ave_pos.first - wire_v, 2) + pow((ave_pos.second - time_v)/cur_ntime_ticks, 2)) > 0.75*rms && 
                saved_2dvt.size() <= 5 && saved_2dvt.size() < 0.2 * temp_2dvt.associated_2d_points.size()){
                saved_2dvt.clear();
                int channel_v = get_channel_for_wire(apa, face, 1, wire_v);
                saved_2dvt.insert(Coord2D(apa, face, time_v, wire_v, channel_v, kVlayer));
                results.at(1) = 0;
            }
        }
    }
    else if (saved_2dvt.size() == 0 && saved_2dwt.size() == 0 && saved_2dut.size() != 0){
        // V and W planes are dead ...
        int channel_v = get_channel_for_wire(apa, face, 1, wire_v);
        int channel_w = get_channel_for_wire(apa, face, 2, wire_w);
        saved_2dvt.insert(Coord2D(apa, face, time_v, wire_v, channel_v, kVlayer));
        saved_2dwt.insert(Coord2D(apa, face, time_w, wire_w, channel_w, kWlayer));
        
        // U plane check for outliers
        if (!flag_end_point && saved_2dut.size() > 0)
        {
            std::pair<double, double> ave_pos = std::make_pair(0,0);
            double total_charge = 0;
            for (auto it1 = saved_2dut.begin(); it1 != saved_2dut.end(); it1++){
                CoordReadout coord_key(it1->apa, it1->time, it1->channel);
                auto charge_it = m_charge_data.find(coord_key);
                if (charge_it != m_charge_data.end()){
                    ave_pos.first += it1->wire * charge_it->second.charge;
                    ave_pos.second += it1->time * charge_it->second.charge;
                    total_charge += charge_it->second.charge;
                }
            }
            if (total_charge != 0){
                ave_pos.first /= total_charge;
                ave_pos.second /= total_charge;
            }
            double rms = 0;
            for (auto it1 = saved_2dut.begin(); it1 != saved_2dut.end(); it1++){
                rms += pow(it1->wire - ave_pos.first, 2) + pow((it1->time - ave_pos.second)/cur_ntime_ticks, 2);
            }
            rms = sqrt(rms/saved_2dut.size());

            if (sqrt(pow(ave_pos.first - wire_u, 2) + pow((ave_pos.second - time_u)/cur_ntime_ticks, 2)) > 0.75*rms && 
                saved_2dut.size() <= 5 && saved_2dut.size() < 0.2 * temp_2dut.associated_2d_points.size()){
                saved_2dut.clear();
                int channel_u = get_channel_for_wire(apa, face, 0, wire_u);
                saved_2dut.insert(Coord2D(apa, face, time_u, wire_u, channel_u, kUlayer));
                results.at(0) = 0;
            }
        }
    }
    // Handle partial dead plane scenarios (only one plane dead, check outliers in others)
    else if (saved_2dut.size() == 0 && saved_2dwt.size() != 0 && saved_2dvt.size() != 0){
        // Only U plane is dead, check W and V plane outliers
        auto check_outliers = [&](std::set<Coord2D>& saved_plane, std::vector<float>& results, int result_idx, 
                                 const std::set<Coord2D>& temp_plane, int expected_wire, int expected_time) {
            if (!flag_end_point && saved_plane.size() > 0)
            {
                // §5.5: after §2.4's multi-face fix, saved_plane may contain pixels from a
                // different (apa,face) than the trajectory point.  Wire-index comparisons
                // across faces are meaningless, so skip the outlier replacement in that case.
                for (const auto& px : saved_plane) {
                    if (px.apa != apa || px.face != face) return;
                }
                std::pair<double, double> ave_pos = std::make_pair(0,0);
                double total_charge = 0;
                for (auto it1 = saved_plane.begin(); it1 != saved_plane.end(); it1++){
                    CoordReadout coord_key(it1->apa, it1->time, it1->channel);
                    auto charge_it = m_charge_data.find(coord_key);
                    if (charge_it != m_charge_data.end()){
                        ave_pos.first += it1->wire * charge_it->second.charge;
                        ave_pos.second += it1->time * charge_it->second.charge;
                        total_charge += charge_it->second.charge;
                    }
                }
                if (total_charge != 0){
                    ave_pos.first /= total_charge;
                    ave_pos.second /= total_charge;
                }
                double rms = 0;
                for (auto it1 = saved_plane.begin(); it1 != saved_plane.end(); it1++){
                    rms += pow(it1->wire - ave_pos.first, 2) + pow((it1->time - ave_pos.second)/cur_ntime_ticks, 2);
                }
                rms = sqrt(rms/saved_plane.size());

                if (sqrt(pow(ave_pos.first - expected_wire, 2) + pow((ave_pos.second - expected_time)/cur_ntime_ticks, 2)) > 0.75*rms && 
                    saved_plane.size() <= 5 && saved_plane.size() < 0.2 * temp_plane.size()){
                    saved_plane.clear();
                    int channel = get_channel_for_wire(apa, face, result_idx == 2 ? 2 : 1, expected_wire);
                    WirePlaneLayer_t plane_layer = (result_idx == 2) ? kWlayer : kVlayer;
                    saved_plane.insert(Coord2D(apa, face, expected_time, expected_wire, channel, plane_layer));
                    results.at(result_idx) = 0;
                }
            }
        };
        
        check_outliers(saved_2dwt, results, 2, temp_2dwt.associated_2d_points, wire_w, time_w);
        check_outliers(saved_2dvt, results, 1, temp_2dvt.associated_2d_points, wire_v, time_v);
    }
    else if (saved_2dvt.size() == 0 && saved_2dut.size() != 0 && saved_2dwt.size() != 0){
        // Only V plane is dead, check U and W plane outliers
        auto check_outliers = [&](std::set<Coord2D>& saved_plane, std::vector<float>& results, int result_idx, 
                                 const std::set<Coord2D>& temp_plane, int expected_wire, int expected_time) {
            if (!flag_end_point && saved_plane.size() > 0)
            {
                // §5.5: after §2.4's multi-face fix, saved_plane may contain pixels from a
                // different (apa,face) than the trajectory point.  Wire-index comparisons
                // across faces are meaningless, so skip the outlier replacement in that case.
                for (const auto& px : saved_plane) {
                    if (px.apa != apa || px.face != face) return;
                }
                std::pair<double, double> ave_pos = std::make_pair(0,0);
                double total_charge = 0;
                for (auto it1 = saved_plane.begin(); it1 != saved_plane.end(); it1++){
                    CoordReadout coord_key(it1->apa, it1->time, it1->channel);
                    auto charge_it = m_charge_data.find(coord_key);
                    if (charge_it != m_charge_data.end()){
                        ave_pos.first += it1->wire * charge_it->second.charge;
                        ave_pos.second += it1->time * charge_it->second.charge;
                        total_charge += charge_it->second.charge;
                    }
                }
                if (total_charge != 0){
                    ave_pos.first /= total_charge;
                    ave_pos.second /= total_charge;
                }
                double rms = 0;
                for (auto it1 = saved_plane.begin(); it1 != saved_plane.end(); it1++){
                    rms += pow(it1->wire - ave_pos.first, 2) + pow((it1->time - ave_pos.second)/cur_ntime_ticks, 2);
                }
                rms = sqrt(rms/saved_plane.size());

                if (sqrt(pow(ave_pos.first - expected_wire, 2) + pow((ave_pos.second - expected_time)/cur_ntime_ticks, 2)) > 0.75*rms && 
                    saved_plane.size() <= 5 && saved_plane.size() < 0.2 * temp_plane.size()){
                    saved_plane.clear();
                    int channel = get_channel_for_wire(apa, face, result_idx == 0 ? 0 : 2, expected_wire);
                    WirePlaneLayer_t plane_layer = (result_idx == 0) ? kUlayer : kWlayer;
                    saved_plane.insert(Coord2D(apa, face, expected_time, expected_wire, channel, plane_layer));
                    results.at(result_idx) = 0;
                }
            }
        };
        
        check_outliers(saved_2dut, results, 0, temp_2dut.associated_2d_points, wire_u, time_u);
        check_outliers(saved_2dwt, results, 2, temp_2dwt.associated_2d_points, wire_w, time_w);
    }
    else if (saved_2dwt.size() == 0 && saved_2dut.size() != 0 && saved_2dvt.size() != 0){
        // Only W plane is dead, check U and V plane outliers  
        auto check_outliers = [&](std::set<Coord2D>& saved_plane, std::vector<float>& results, int result_idx, 
                                 const std::set<Coord2D>& temp_plane, int expected_wire, int expected_time) {
            if (!flag_end_point && saved_plane.size() > 0)
            {
                // §5.5: after §2.4's multi-face fix, saved_plane may contain pixels from a
                // different (apa,face) than the trajectory point.  Wire-index comparisons
                // across faces are meaningless, so skip the outlier replacement in that case.
                for (const auto& px : saved_plane) {
                    if (px.apa != apa || px.face != face) return;
                }
                std::pair<double, double> ave_pos = std::make_pair(0,0);
                double total_charge = 0;
                for (auto it1 = saved_plane.begin(); it1 != saved_plane.end(); it1++){
                    CoordReadout coord_key(it1->apa, it1->time, it1->channel);
                    auto charge_it = m_charge_data.find(coord_key);
                    if (charge_it != m_charge_data.end()){
                        ave_pos.first += it1->wire * charge_it->second.charge;
                        ave_pos.second += it1->time * charge_it->second.charge;
                        total_charge += charge_it->second.charge;
                    }
                }
                if (total_charge != 0){
                    ave_pos.first /= total_charge;
                    ave_pos.second /= total_charge;
                }
                double rms = 0;
                for (auto it1 = saved_plane.begin(); it1 != saved_plane.end(); it1++){
                    rms += pow(it1->wire - ave_pos.first, 2) + pow((it1->time - ave_pos.second)/cur_ntime_ticks, 2);
                }
                rms = sqrt(rms/saved_plane.size());

                if (sqrt(pow(ave_pos.first - expected_wire, 2) + pow((ave_pos.second - expected_time)/cur_ntime_ticks, 2)) > 0.75*rms && 
                    saved_plane.size() <= 5 && saved_plane.size() < 0.2 * temp_plane.size()){
                    saved_plane.clear();
                    int channel = get_channel_for_wire(apa, face, result_idx, expected_wire);
                    WirePlaneLayer_t plane_layer = (result_idx == 0) ? kUlayer : kVlayer;
                    saved_plane.insert(Coord2D(apa, face, expected_time, expected_wire, channel, plane_layer));
                    results.at(result_idx) = 0;
                }
            }
        };
        
        check_outliers(saved_2dut, results, 0, temp_2dut.associated_2d_points, wire_u, time_u);
        check_outliers(saved_2dvt, results, 1, temp_2dvt.associated_2d_points, wire_v, time_v);
    }
    else if (saved_2dwt.size() == 0 && saved_2dut.size() == 0 && saved_2dvt.size() == 0){
        // All planes are dead, use fallback coordinates
        int channel_u = get_channel_for_wire(apa, face, 0, wire_u);
        int channel_v = get_channel_for_wire(apa, face, 1, wire_v);
        int channel_w = get_channel_for_wire(apa, face, 2, wire_w);
        saved_2dut.insert(Coord2D(apa, face, time_u, wire_u, channel_u, kUlayer));
        saved_2dvt.insert(Coord2D(apa, face, time_v, wire_v, channel_v, kVlayer));
        saved_2dwt.insert(Coord2D(apa, face, time_w, wire_w, channel_w, kWlayer));
    }
    
    // Update PlaneData with filtered results
    temp_2dut.associated_2d_points = saved_2dut;
    temp_2dvt.associated_2d_points = saved_2dvt;
    temp_2dwt.associated_2d_points = saved_2dwt;

    // doc pr/49: hand the foreign-ghost classification to fit_point (empty
    // sets on the legacy path).  Cells the rescue logic above cleared out of
    // the saved sets may linger here; fit_point only consults membership for
    // cells it iterates, so stale entries are inert.
    temp_2dut.deweighted_2d_points = dw_2dut;
    temp_2dvt.deweighted_2d_points = dw_2dvt;
    temp_2dwt.deweighted_2d_points = dw_2dwt;

    // Update quantity fields with calculated results
    temp_2dut.quantity = results.at(0);
    temp_2dvt.quantity = results.at(1);
    temp_2dwt.quantity = results.at(2);

 }

void TrackFitting::form_map_graph(bool flag_exclusion, double end_point_factor, double mid_point_factor, int nlevel, double time_tick_cut, double charge_cut){
    // Rebuild edge cache (graph structure may have changed since last call)
    build_cluster_edges();

    // doc pr/49 round 3: refresh the fitting scope for the foreign-coverage
    // test (knob-on only; the legacy path takes no branch).  The graph
    // supplies every fitted cluster here, so no explicit segment is needed.
    if (m_params.fit_blob_coverage >= 0) rebuild_cov_fit_scope(nullptr);

    // Clear existing mappings
    m_3d_to_2d.clear();
    m_2d_to_3d.clear();

    // Reset fit properties for all vertices (filtered to target cluster if set)
    for (auto vd : m_ordered_nodes_vec) {
        if (m_cluster_filter) {
            bool has_cluster_seg = false;
            for (auto oe_e : sorted_out_edges(vd, *m_graph)) {
                auto& eb = (*m_graph)[oe_e];
                if (eb.segment && eb.segment->cluster() == m_cluster_filter) { has_cluster_seg = true; break; }
            }
            if (!has_cluster_seg) continue;
        }
        auto& v_bundle = (*m_graph)[vd];
        if (v_bundle.vertex) {
            bool flag_fix = v_bundle.vertex->flag_fix();
            v_bundle.vertex->reset_fit_prop();
            v_bundle.vertex->flag_fix(flag_fix);
        }
    }

    // Collect segments and reset their fit properties
    std::vector<std::shared_ptr<PR::Segment>> segments;
    for (const auto& ed : get_segment_edges()) {
        auto& edge_bundle = (*m_graph)[ed];
        if (edge_bundle.segment) {
            segments.push_back(edge_bundle.segment);
            edge_bundle.segment->reset_fit_prop();
        }
    }

    // pr_ml doc 79 (K3, traj_clump_claim; default 0 => nothing is appended): the
    // fitted cluster's charge clumps compete for 2-D cells in update_association
    // as segments that are not in the graph.  Appended, so segments[0] (the
    // vertices' dummy below) is unchanged; built afresh per call from the clump
    // points ("main" cloud only).
    if (m_params.traj_clump_claim > 0 && flag_exclusion && m_cluster_filter && !segments.empty()) {
        auto cit = m_charge_clumps.find(m_cluster_filter);
        if (cit != m_charge_clumps.end()) {
            for (const auto& pts : cit->second) {
                if (pts.empty()) continue;
                auto cs = PR::make_segment();
                std::vector<PR::WCPoint> w;
                w.reserve(pts.size());
                for (const auto& p : pts) { PR::WCPoint q; q.point = p; w.push_back(q); }
                cs->wcpts(w).cluster(m_cluster_filter);
                PR::create_segment_point_cloud(cs, pts, m_dv, "main");
                segments.push_back(cs);
            }
        }
    }

    // pr_ml doc 87b: the exact competitor index for this pass (see
    // ExclusionIndex), over the final segment list; ended on every exit.
    struct ExclIndexScope {
        TrackFitting* tf{nullptr};
        ~ExclIndexScope() { if (tf) tf->exclusion_index_end(); }
    } excl_index_scope;
    if (flag_exclusion && !m_excl_dump) {
        exclusion_index_begin(segments);
        excl_index_scope.tf = this;
    }

    int count = 0;

    // Process each segment
    int dump_seg_index = -1;   // doc pr/108 stage dump: same segment numbering as traj_dump_fits
    for (const auto& ed : get_segment_edges()) {
        auto& edge_bundle = (*m_graph)[ed];
        if (!edge_bundle.segment) continue;
        ++dump_seg_index;

        auto segment = edge_bundle.segment;
        auto& fits = segment->fits();
        if (fits.empty()) continue;

        // doc pr/98 perf: per-segment exclusion decision cache (valid for
        // exactly this scope -- see the ExclusionDecisionCache comment in
        // TrackFitting.h).  Unused when flag_exclusion is off.
        ExclusionDecisionCache excl_cache;

        // Get start and end vertices for this segment
        auto vd1 = boost::source(ed, *m_graph);
        auto vd2 = boost::target(ed, *m_graph);
        auto& v_bundle1 = (*m_graph)[vd1];
        auto& v_bundle2 = (*m_graph)[vd2];

        std::shared_ptr<PR::Vertex> start_v = nullptr, end_v = nullptr;

        if (v_bundle1.vertex && v_bundle2.vertex) {
            // Determine which vertex is start and which is end by comparing with first/last fit points
            double dist1_first = (v_bundle1.vertex->wcpt().point - segment->wcpts().front().point).magnitude();
            double dist1_last = (v_bundle1.vertex->wcpt().point - segment->wcpts().back().point).magnitude();

            if (dist1_first < dist1_last) {
                start_v = v_bundle1.vertex;
                end_v = v_bundle2.vertex;
            } else {
                start_v = v_bundle2.vertex;
                end_v = v_bundle1.vertex;
            }
        }

        // Calculate distances between consecutive fit points
        std::vector<double> distances;
        for (size_t i = 0; i + 1 < fits.size(); i++) {
            distances.push_back((fits[i+1].point - fits[i].point).magnitude());
        }

        // std::vector<WireCell::Point> saved_pts;
        // std::vector<int> saved_index;
        // std::vector<bool> saved_skip;
        std::vector<PR::Fit> saved_fits;

        // Process each fit point
        for (size_t i = 0; i < fits.size(); i++) {
            double dis_cut;
            
            if (i == 0) {
                dis_cut = std::min(distances.empty() ? 0.0 : distances[0] * end_point_factor, 
                                  4.0/3.0 * end_point_factor * units::cm);
                if (start_v && start_v->fit_range() < 0) {
                    start_v->fit_range(dis_cut);
                } else if (start_v && dis_cut < start_v->fit_range()) {
                    start_v->fit_range(dis_cut);
                }
            } else if (i + 1 == fits.size()) {
                dis_cut = std::min(distances.empty() ? 0.0 : distances.back() * end_point_factor, 
                                  4.0/3.0 * end_point_factor * units::cm);
                if (end_v && end_v->fit_range() < 0) {
                    end_v->fit_range(dis_cut);
                } else if (end_v && dis_cut < end_v->fit_range()) {
                    end_v->fit_range(dis_cut);
                }
            } else {
                double dist_prev = i > 0 ? distances[i-1] : 0.0;
                double dist_next = i < distances.size() ? distances[i] : 0.0;
                dis_cut = std::min(std::max(dist_prev * mid_point_factor, dist_next * mid_point_factor), 
                                  4.0/3.0 * mid_point_factor * units::cm);
            }

            // std::cout << i << " " << fits[i].point << " " << fits[i].index << " " << end_point_factor << " " << dis_cut << std::endl;


            // Not the first and last point - process middle points
            if (i != 0 && i + 1 != fits.size()) {
                TrackFitting::PlaneData temp_2dut, temp_2dvt, temp_2dwt;
                form_point_association(segment, fits[i].point, temp_2dut, temp_2dvt, temp_2dwt, dis_cut, nlevel, time_tick_cut);
                const size_t dump_n0[3] = {temp_2dut.associated_2d_points.size(), temp_2dvt.associated_2d_points.size(), temp_2dwt.associated_2d_points.size()};  // doc pr/108

                // std::cout << i << " " << fits[i].point << " " << temp_2dut.quantity << " " << temp_2dvt.quantity << " " << temp_2dwt.quantity << " " << temp_2dut.associated_2d_points.size() << " " << temp_2dvt.associated_2d_points.size() << " " << temp_2dwt.associated_2d_points.size() << " " << dis_cut/units::cm << " " << nlevel << " " << time_tick_cut<< std::endl;


                if (flag_exclusion) {
                    if (m_excl_dump) m_excl_dump_pt = fits[i].point;   // doc pr/109 sec 9, debug only
                    // doc pdvd/45: put update_association's test points into the
                    // frame of the segment clouds.  The cells were produced from
                    // this fit point through backward(t0) + convert_3Dpoint_time_ch
                    // (form_point_association); update_association turns a cell
                    // back into x with the geometric (offset_t, slope_t).  Run
                    // THIS point through exactly those two conversions and record,
                    // per (apa, face), how far the result lands from the point
                    // itself: that is the frame offset every cell of this point
                    // carries (cluster t0 AND any time-origin difference between
                    // the two conversions, e.g. PDVD's trigger offset), measured
                    // rather than reconstructed from t0 arithmetic.  Knob-on only;
                    // the map stays empty otherwise (legacy path untouched).
                    m_excl_x_shift.clear();
                    if (m_params.excl_t0_frame > 0 && segment->cluster() && m_grouping && m_pcts) {
                        auto xcl = segment->cluster();
                        const auto xform = m_pcts->pc_transform(xcl->get_scope_transform(xcl->get_default_scope()));
                        const double xt0 = xcl->get_cluster_t0();
                        const auto& fp = fits[i].point;
                        for (const auto& [xwpid, xoff] : wpid_offsets) {
                            auto xsl = wpid_slopes.find(xwpid);
                            if (xsl == wpid_slopes.end()) continue;
                            const int xapa = xwpid.apa(), xface = xwpid.face();
                            const auto p_raw = xform->backward(geo_point_t(fp.x(), fp.y(), fp.z()), xt0, xface, xapa);
                            const int tind = std::get<0>(m_grouping->convert_3Dpoint_time_ch(p_raw, xapa, xface, 0));
                            const double x_geo = (tind - std::get<0>(xoff)) / std::get<0>(xsl->second);
                            m_excl_x_shift[xwpid.ident()] = x_geo - fp.x();
                        }
                    }
                    update_association(segment, segments, temp_2dut, temp_2dvt, temp_2dwt, &excl_cache);
                    m_excl_x_shift.clear();
                }
                const size_t dump_n1[3] = {temp_2dut.associated_2d_points.size(), temp_2dvt.associated_2d_points.size(), temp_2dwt.associated_2d_points.size()};  // doc pr/108: after exclusion, before examine

                // Examine point association
                bool is_end_point = (i == 1 || i + 2 == fits.size());
                examine_point_association(segment, fits[i].point, temp_2dut, temp_2dvt, temp_2dwt, is_end_point, charge_cut);


                // doc pr/107: on the pre-dQ/dx pass with dqdx_fit_keep_all_points
                // on, a zero-quantity point is stored (empty association,
                // fresh index) instead of dropped -- prototype parity, see
                // do_multi_tracking.  Legacy: drop.
                if (m_traj_dump && m_traj_dump_stage > 0) {   // doc pr/108 stage dump
                    const bool kept = (temp_2dut.quantity + temp_2dvt.quantity + temp_2dwt.quantity > 0 || m_keep_zero_quantity_points);
                    fprintf(m_traj_dump, "%d map%d %d %zu %.4f %.4f %.4f %zu %zu %zu %zu %zu %zu %.3f %.3f %.3f %d %.3f %zu %zu %zu\n",
                            m_traj_dump_call, m_traj_dump_stage, dump_seg_index, i,
                            fits[i].point.x() / units::cm, fits[i].point.y() / units::cm, fits[i].point.z() / units::cm,
                            dump_n0[0], dump_n0[1], dump_n0[2],
                            dump_n1[0], dump_n1[1], dump_n1[2],
                            temp_2dut.quantity, temp_2dvt.quantity, temp_2dwt.quantity, (int)kept, dis_cut / units::cm,
                            temp_2dut.associated_2d_points.size(), temp_2dvt.associated_2d_points.size(), temp_2dwt.associated_2d_points.size());
                }
                if (temp_2dut.quantity + temp_2dvt.quantity + temp_2dwt.quantity > 0 || m_keep_zero_quantity_points) {
                    // Store in mapping structures
                    m_3d_to_2d[count].set_plane_data(WirePlaneLayer_t::kUlayer, temp_2dut);
                    m_3d_to_2d[count].set_plane_data(WirePlaneLayer_t::kVlayer, temp_2dvt);
                    m_3d_to_2d[count].set_plane_data(WirePlaneLayer_t::kWlayer, temp_2dwt);

                    // Fill reverse mappings
                    for (const auto& coord : temp_2dut.associated_2d_points) {
                        m_2d_to_3d[coord].insert(count);
                    }
                    for (const auto& coord : temp_2dvt.associated_2d_points) {
                        m_2d_to_3d[coord].insert(count);
                    }
                    for (const auto& coord : temp_2dwt.associated_2d_points) {
                        m_2d_to_3d[coord].insert(count);
                    }

                    saved_fits.push_back(fits[i]);
                    saved_fits.back().index = count;
                    saved_fits.back().flag_fix = false;

                    count++;
                }
            } else if (i == 0) {
                // First point
                saved_fits.push_back(fits[i]);
                saved_fits.back().flag_fix = true;
                if (start_v->fit_index() == -1) {
                    start_v->fit_index(count);
                    saved_fits.back().index = count;
                    count++;
                }else{
                    saved_fits.back().index = start_v->fit_index();
                    // saved_index.push_back(start_v->fit_index());

                }
            } else if (i + 1 == fits.size()) {
                // Last point
                saved_fits.push_back(fits[i]);
                saved_fits.back().flag_fix = true;
                if (end_v->fit_index() == -1) {
                    end_v->fit_index(count);
                    saved_fits.back().index = count;
                    count++;
                }else{
                    saved_fits.back().index = end_v->fit_index();
                }
            }
        }

        // std::cout << "Form Map: "  << " " << saved_pts.size() << " " << m_2d_to_3d.size() << " " << m_3d_to_2d.size() << std::endl;


        // doc pdvd/30 round 2: WCT_DQDX_DROP_DEBUG=1 attributes the
        // zero-quantity interior-point drop to the form_map_graph call that
        // actually performs it.  do_multi_tracking's own counter wraps only
        // the third (pre-dQ/dx) call, so a segment collapsed during
        // trajectory round 1 or 2 -- which dqdx_fit_keep_all_points does NOT
        // cover -- was invisible.  Log-only, env-gated; no behavior change.
        {
            static const bool debug_seg_drop = (getenv("WCT_DQDX_DROP_DEBUG") != nullptr);
            if (debug_seg_drop && saved_fits.size() != fits.size()) {
                const int cid = segment->cluster() ? segment->cluster()->get_cluster_id() : -1;
                SPDLOG_LOGGER_DEBUG(s_log,
                    "form_map_graph: WCT_DQDX_DROP_DEBUG stage={} segment gi={} cluster={} "
                    "zero-quantity drop {} -> {} points (wcpts={})",
                    m_traj_dump_stage, static_cast<int>(segment->get_graph_index()), cid,
                    fits.size(), saved_fits.size(), segment->wcpts().size());
            }
        }

        // Set fit associate vector for the segment
        segment->set_fit_associate_vec(std::move(saved_fits), m_dv, "fit");
    }

    // Deal with all vertices again
    for (auto vd : m_ordered_nodes_vec) {
        auto& v_bundle = (*m_graph)[vd];
        if (!v_bundle.vertex) continue;

        // Apply cluster filter: skip vertices not belonging to the target cluster.
        // Without this, stale fit_index/fit_range values from other clusters' vertices
        // (set in a previous form_map_graph call) corrupt m_3d_to_2d with wrong indices
        // and wrong charge associations, producing ghost fit points.
        if (m_cluster_filter) {
            bool has_cluster_seg = false;
            for (auto oe_e : sorted_out_edges(vd, *m_graph)) {
                auto& eb = (*m_graph)[oe_e];
                if (eb.segment && eb.segment->cluster() == m_cluster_filter) { has_cluster_seg = true; break; }
            }
            if (!has_cluster_seg) continue;
        }

        auto vertex = v_bundle.vertex;
        double dis_cut = vertex->fit_range();
        int vertex_count = vertex->fit_index();
        
        if (dis_cut > 0 && vertex_count >= 0) {
            WireCell::Point pt = vertex->fit().point;

            TrackFitting::PlaneData temp_2dut, temp_2dvt, temp_2dwt;
            
            // For vertex, we need to pass a dummy segment - use first available segment
            std::shared_ptr<PR::Segment> dummy_segment = nullptr;
            if (!segments.empty()) {
                dummy_segment = segments[0];
            }
            
            if (dummy_segment) {
                form_point_association(dummy_segment, pt, temp_2dut, temp_2dvt, temp_2dwt, dis_cut, nlevel, time_tick_cut);

                // std::cout << "V " << vertex->fit().point << " " << temp_2dut.quantity << " " << temp_2dvt.quantity << " " << temp_2dwt.quantity << " " << temp_2dut.associated_2d_points.size() << " " << temp_2dvt.associated_2d_points.size() << " " << temp_2dwt.associated_2d_points.size() << " " << dis_cut/units::cm << " " << nlevel << " " << time_tick_cut << std::endl;

                examine_point_association(dummy_segment, pt, temp_2dut, temp_2dvt, temp_2dwt, true, charge_cut);

                // Store vertex associations
                m_3d_to_2d[vertex_count].set_plane_data(WirePlaneLayer_t::kUlayer, temp_2dut);
                m_3d_to_2d[vertex_count].set_plane_data(WirePlaneLayer_t::kVlayer, temp_2dvt);
                m_3d_to_2d[vertex_count].set_plane_data(WirePlaneLayer_t::kWlayer, temp_2dwt);

                // Fill reverse mappings
                for (const auto& coord : temp_2dut.associated_2d_points) {
                    m_2d_to_3d[coord].insert(vertex_count);
                }
                for (const auto& coord : temp_2dvt.associated_2d_points) {
                    m_2d_to_3d[coord].insert(vertex_count);
                }
                for (const auto& coord : temp_2dwt.associated_2d_points) {
                    m_2d_to_3d[coord].insert(vertex_count);
                }
            }
        }
    }

    //  std::cout << "Form Map: "  << " I " <<  " " << m_2d_to_3d.size() << " " << m_3d_to_2d.size() << std::endl;
}


void TrackFitting::form_map(std::vector<std::pair<WireCell::Point, std::shared_ptr<PR::Segment>>>& ptss, double end_point_factor, double mid_point_factor, int nlevel, double time_tick_cut, double charge_cut) {
    // Implementation of form_map function

    m_3d_to_2d.clear();
    m_2d_to_3d.clear();

    // doc pr/49 round 3: refresh the fitting scope for the foreign-coverage
    // test (knob-on only; the legacy path takes no branch).  This is the
    // single-tracking path: every ptss entry pairs a point with the SAME
    // segment, so its cluster plus any graph-fitted clusters form the scope
    // (in the neutrino lifecycle m_graph is the shared per-event pattern
    // graph and m_cluster_edges is stale here -- rebuild_cov_fit_scope walks
    // the graph fresh).
    if (m_params.fit_blob_coverage >= 0) {
        rebuild_cov_fit_scope(ptss.empty() ? nullptr : ptss.front().second);
    }

    std::vector<std::pair<WireCell::Point, std::shared_ptr<PR::Segment>>> saved_pts;
    int count = 0;
    
    // Calculate distances between consecutive points
    std::vector<double> distances;
    for (size_t i = 0; i + 1 != ptss.size(); i++) {
        distances.push_back(sqrt(pow(ptss.at(i+1).first.x() - ptss.at(i).first.x(), 2) +
                               pow(ptss.at(i+1).first.y() - ptss.at(i).first.y(), 2) +
                               pow(ptss.at(i+1).first.z() - ptss.at(i).first.z(), 2)));
    }

    // Loop over the path
    for (size_t i = 0; i != ptss.size(); i++) {
        double dis_cut;
        if (i == 0) {
            dis_cut = std::min(distances.at(i) * end_point_factor, 4/3. * end_point_factor * units::cm);
        } else if (i + 1 == ptss.size()) {
            dis_cut = std::min(distances.back() * end_point_factor, 4/3. * end_point_factor * units::cm);
        } else {
            dis_cut = std::min(std::max(distances.at(i-1) * mid_point_factor, distances.at(i) * mid_point_factor), 
                              4/3. * mid_point_factor * units::cm);
        }

        // std::cout << i << " " << distances.at(i) << " " << end_point_factor << " " << dis_cut << std::endl;

        // check point's apa and face ...
        // find the apa and face ...
        auto wpid = m_dv->contained_by(ptss.at(i).first);
        auto segment = ptss.at(i).second;
        int apa = wpid.apa();
        int face = wpid.face();
        
        if (apa != -1 && face != -1) {

            TrackFitting::PlaneData temp_2dut, temp_2dvt, temp_2dwt;
            form_point_association(segment, ptss.at(i).first, temp_2dut, temp_2dvt, temp_2dwt, dis_cut, nlevel, time_tick_cut);

            // std::cout << i << " S " << ptss.at(i).first << " " << temp_2dut.associated_2d_points.size() << " " << temp_2dvt.associated_2d_points.size() << " " << temp_2dwt.associated_2d_points.size() << " " << dis_cut/units::cm << " " << nlevel << " " << time_tick_cut << std::endl;

            if (i == 0 || i == 1 || i + 1 == ptss.size() || i + 2 == ptss.size()) {
                examine_point_association(segment, ptss.at(i).first, temp_2dut, temp_2dvt, temp_2dwt, true, charge_cut);
            } else {
                examine_point_association(segment, ptss.at(i).first, temp_2dut, temp_2dvt, temp_2dwt, false, charge_cut);
            }
            // std::cout << i << " E " << ptss.at(i).first << " " << temp_2dut.associated_2d_points.size() << " " << temp_2dvt.associated_2d_points.size() << " " << temp_2dwt.associated_2d_points.size() << std::endl;


            // Fill the mapping data if we have valid associations
            if (temp_2dut.quantity + temp_2dvt.quantity + temp_2dwt.quantity > 0) {
                m_3d_to_2d[count].set_plane_data(WirePlaneLayer_t::kUlayer, temp_2dut);
                m_3d_to_2d[count].set_plane_data(WirePlaneLayer_t::kVlayer, temp_2dvt);
                m_3d_to_2d[count].set_plane_data(WirePlaneLayer_t::kWlayer, temp_2dwt);


                // Fill reverse mapping for U/V/W planes
                for (const auto& coord : temp_2dut.associated_2d_points)
                    m_2d_to_3d[coord].insert(count);
                for (const auto& coord : temp_2dvt.associated_2d_points)
                    m_2d_to_3d[coord].insert(count);
                for (const auto& coord : temp_2dwt.associated_2d_points)
                    m_2d_to_3d[coord].insert(count);

                saved_pts.push_back(std::make_pair(ptss.at(i).first, segment));
                count++;
            }
        }
    }

    // std::cout << "Form Map: " << ptss.size() << " " << saved_pts.size() << " " << m_2d_to_3d.size() << " " << m_3d_to_2d.size() << std::endl;
    
    ptss = std::move(saved_pts);  // S3.6: move instead of copy


    // {
    //     int apa = 0, face = 0;
    //     auto cur_u = m_grouping->convert_3Dpoint_time_ch(ptss.back().first, apa, face, 0);
    //     auto cur_v = m_grouping->convert_3Dpoint_time_ch(ptss.back().first, apa, face, 1);
    //     auto cur_w = m_grouping->convert_3Dpoint_time_ch(ptss.back().first, apa, face, 2);

    //     std::cout << std::get<0>(cur_u) << " " << std::get<1>(cur_u) << " " << std::get<1>(cur_v) << " " << std::get<1>(cur_w)  << std::endl;

    //     WirePlaneId wpid(kAllLayers, face, apa);

    //     auto pt = std::get<0>(wpid_offsets[wpid]) + ptss.back().first.x() * std::get<0>(wpid_slopes[wpid]);
    //     auto pu = std::get<1>(wpid_offsets[wpid]) + std::get<1>(wpid_slopes[wpid]).first * ptss.back().first.y() + std::get<1>(wpid_slopes[wpid]).second * ptss.back().first.z();
    //     auto pv = std::get<2>(wpid_offsets[wpid]) + std::get<2>(wpid_slopes[wpid]).first * ptss.back().first.y() + std::get<2>(wpid_slopes[wpid]).second * ptss.back().first.z();
    //     auto pw = std::get<3>(wpid_offsets[wpid]) + std::get<3>(wpid_slopes[wpid]).first * ptss.back().first.y() + std::get<3>(wpid_slopes[wpid]).second * ptss.back().first.z();

    //     std::cout << pt << " " << pu << " " << pv << " " << pw << std::endl;
    // }
}


WireCell::Point TrackFitting::fit_point(WireCell::Point& init_p, int i, std::shared_ptr<PR::Segment> segment, std::map<std::pair<int, int>, std::map<std::tuple<int, int, int>, double>>& map_Udiv_fac, std::map<std::pair<int, int>, std::map<std::tuple<int, int, int>, double>>& map_Vdiv_fac, std::map<std::pair<int, int>, std::map<std::tuple<int, int, int>, double>>& map_Wdiv_fac, double offset_t, double slope_x, double offset_u, double slope_yu, double slope_zu, double offset_v, double slope_yv, double slope_zv, double offset_w, double slope_yw, double slope_zw, const std::pair<int,int>* solve_face, const std::map<std::pair<int,int>, FitFaceGeom>* geoms){
    // Check if the point index exists in the 3D to 2D mapping
    auto point_it = m_3d_to_2d.find(i);
    if (point_it == m_3d_to_2d.end()) {
        return init_p; // Return original point if no 2D associations found
    }
    
    const auto& point_info = point_it->second;
    
    // Get plane data for each wire plane
    auto plane_data_u = point_info.get_plane_data(WirePlaneLayer_t::kUlayer);
    auto plane_data_v = point_info.get_plane_data(WirePlaneLayer_t::kVlayer);
    auto plane_data_w = point_info.get_plane_data(WirePlaneLayer_t::kWlayer);
    
    int n_2D_u = 2 * plane_data_u.associated_2d_points.size();
    int n_2D_v = 2 * plane_data_v.associated_2d_points.size();
    int n_2D_w = 2 * plane_data_w.associated_2d_points.size();
    
    // Set up Eigen matrices and vectors
    Eigen::VectorXd temp_pos_3D(3), data_u_2D(n_2D_u), data_v_2D(n_2D_v), data_w_2D(n_2D_w);
    Eigen::VectorXd temp_pos_3D_init(3);
    Eigen::SparseMatrix<double> RU(n_2D_u, 3);
    Eigen::SparseMatrix<double> RV(n_2D_v, 3);
    Eigen::SparseMatrix<double> RW(n_2D_w, 3);
    
    auto test_wpid = m_dv->contained_by(init_p);
    // doc pdvd/141 sec 3: with a solve face given (fit_face_from_cells) the frame is that face, not the containing one.
    if (solve_face) test_wpid = WirePlaneId(kAllLayers, solve_face->second, solve_face->first);
    // A cell measured by another face is read with its own face's wire geometry; a face that is not mapped or has
    // another time mapping (another drift volume) cannot share this frame and its cell is left out.  plane 0/1/2.
    // Without geoms (legacy) this never changes anything.
    auto row_geom = [&](int capa, int cface, int plane, double& off, double& sy, double& sz) -> bool {
        if (!geoms || !solve_face) return true;
        if (capa == solve_face->first && cface == solve_face->second) return true;
        auto git = geoms->find({capa, cface});
        if (git == geoms->end()) return false;
        const auto& g = git->second;
        if (g.slope_x != slope_x || g.offset_t != offset_t) return false;
        if (plane == 0) { off = g.offset_u; sy = g.slope_yu; sz = g.slope_zu; }
        else if (plane == 1) { off = g.offset_v; sy = g.slope_yv; sz = g.slope_zv; }
        else { off = g.offset_w; sy = g.slope_yw; sz = g.slope_zw; }
        return true;
    };
    // Defense in depth: both current callers pre-check containment upstream,
    // but that contract is unstated and backward()/forward() with apa==-1 is
    // .at(-1) -> std::out_of_range (class-C, doc pr/11 sec 6.3).  Mirror the
    // existing no-2D-associations early return above.
    if (test_wpid.apa() == -1 || test_wpid.face() == -1) {
        return init_p;
    }
    auto cluster = segment->cluster();
    auto cluster_t0 = cluster->get_cluster_t0();
    const auto transform = m_pcts->pc_transform(cluster->get_scope_transform(cluster->get_default_scope()));
    // Initialization with its raw position
    auto p_raw = transform->backward(init_p, cluster_t0, test_wpid.face(), test_wpid.apa());

    // Initialize with input point
    temp_pos_3D_init(0) = p_raw.x();
    temp_pos_3D_init(1) = p_raw.y();
    temp_pos_3D_init(2) = p_raw.z();
    
    // Initialize data vectors to zero
    data_u_2D.setZero();
    data_v_2D.setZero();
    data_w_2D.setZero();
    
    // Fill U plane data
    int index = 0;
    for (auto it = plane_data_u.associated_2d_points.begin(); it != plane_data_u.associated_2d_points.end(); it++) {
        // Get charge measurement
        CoordReadout charge_key(it->apa, it->time, it->channel);
        double charge = m_params.default_charge_th, charge_err = m_params.default_charge_err; // Default values (100, 1000 from WCP)

        auto charge_it = m_charge_data.find(charge_key);
        if (charge_it != m_charge_data.end()) {
            charge = charge_it->second.charge;
            charge_err = charge_it->second.charge_err;
        }

        if (charge < m_params.default_charge_th) {
            charge = m_params.default_charge_th;
            charge_err = m_params.default_charge_err;
        }

        // Get division factor
        double div_factor = 1.0;
        auto apa_face_key = std::make_pair(it->apa, it->face);
        auto div_key = std::make_tuple(it->time, it->wire, i);
        auto div_it1 = map_Udiv_fac.find(apa_face_key);
        if (div_it1 != map_Udiv_fac.end()) { 
            auto div_it2 = div_it1->second.find(div_key);
            if (div_it2 != div_it1->second.end()) {
                div_factor = div_it2->second; 
            }
        }

        double scaling = (charge / charge_err) * div_factor;
        
        if (plane_data_u.quantity < m_params.scaling_quality_th) {
            if (plane_data_u.quantity != 0) {
                scaling *= pow(plane_data_u.quantity / m_params.scaling_quality_th, 1);
            } else {
                scaling *= m_params.scaling_ratio;
            }
        }

        // doc pr/49: foreign-ghost cells keep their measurement at reduced weight.
        if (!plane_data_u.deweighted_2d_points.empty() && plane_data_u.deweighted_2d_points.count(*it)) {
            scaling *= m_params.fit_blob_coverage_weight;
        }


        // doc pdvd/101: position-LSQ weight power (TrackFitting.h fit_weight_pow).  The row
        // scale s becomes |s|^(pow/2), so the weight is |s|^pow; the default 2 skips this.
        if (m_params.fit_weight_pow != 2.0) scaling = std::pow(std::abs(scaling), 0.5 * m_params.fit_weight_pow);

        double r_off = offset_u, r_sy = slope_yu, r_sz = slope_zu;   // doc pdvd/141 sec 3 (legacy: unchanged)
        if (!row_geom(it->apa, it->face, 0, r_off, r_sy, r_sz)) scaling = 0;
        if (scaling != 0) {
            data_u_2D(2 * index) = scaling * (it->wire - r_off);
            data_u_2D(2 * index + 1) = scaling * (it->time - offset_t);
            
            RU.insert(2 * index, 1) = scaling * r_sy;     // Y --> U
            RU.insert(2 * index, 2) = scaling * r_sz;     // Z --> U
            RU.insert(2 * index + 1, 0) = scaling * slope_x;  // X --> T
        }
        index++;
    }
    // std::cout << "U plane " << index << " points filled." << std::endl;
    
    // Fill V plane data
    index = 0;
    for (auto it = plane_data_v.associated_2d_points.begin(); it != plane_data_v.associated_2d_points.end(); it++) {
        // Get charge measurement
        CoordReadout charge_key(it->apa, it->time, it->channel);
        double charge = m_params.default_charge_th, charge_err = m_params.default_charge_err; // Default values

        auto charge_it = m_charge_data.find(charge_key);
        if (charge_it != m_charge_data.end()) {
            charge = charge_it->second.charge;
            charge_err = charge_it->second.charge_err;
        }

        if (charge < m_params.default_charge_th) {
            charge = m_params.default_charge_th;
            charge_err = m_params.default_charge_err;
        }

        // Get division factor
        double div_factor = 1.0;
        auto apa_face_key = std::make_pair(it->apa, it->face);
        auto div_key = std::make_tuple(it->time, it->wire, i);
        auto div_it1 = map_Vdiv_fac.find(apa_face_key);
        if (div_it1 != map_Vdiv_fac.end()) { 
            auto div_it2 = div_it1->second.find(div_key);
            if (div_it2 != div_it1->second.end()) {
                div_factor = div_it2->second; 
            }
        }

        double scaling = (charge / charge_err) * div_factor;
        
        if (plane_data_v.quantity < m_params.scaling_quality_th) {
            if (plane_data_v.quantity != 0) {
                scaling *= pow(plane_data_v.quantity / m_params.scaling_quality_th, 1);
            } else {
                scaling *= m_params.scaling_ratio;
            }
        }

        // doc pr/49: foreign-ghost cells keep their measurement at reduced weight.
        if (!plane_data_v.deweighted_2d_points.empty() && plane_data_v.deweighted_2d_points.count(*it)) {
            scaling *= m_params.fit_blob_coverage_weight;
        }

        // doc pdvd/101: fit_weight_pow (see fit_point, U plane).
        if (m_params.fit_weight_pow != 2.0) scaling = std::pow(std::abs(scaling), 0.5 * m_params.fit_weight_pow);

        double r_off = offset_v, r_sy = slope_yv, r_sz = slope_zv;   // doc pdvd/141 sec 3 (legacy: unchanged)
        if (!row_geom(it->apa, it->face, 1, r_off, r_sy, r_sz)) scaling = 0;
        if (scaling != 0) {
            data_v_2D(2 * index) = scaling * (it->wire - r_off);
            data_v_2D(2 * index + 1) = scaling * (it->time - offset_t);
            
            RV.insert(2 * index, 1) = scaling * r_sy;     // Y --> V
            RV.insert(2 * index, 2) = scaling * r_sz;     // Z --> V
            RV.insert(2 * index + 1, 0) = scaling * slope_x;  // X --> T
        }
        index++;
    }
    // std::cout << "V plane " << index << " points filled." << std::endl;
    // Fill W plane data
    index = 0;
    for (auto it = plane_data_w.associated_2d_points.begin(); it != plane_data_w.associated_2d_points.end(); it++) {
        // Get charge measurement
        CoordReadout charge_key(it->apa, it->time, it->channel);
        double charge = m_params.default_charge_th, charge_err = m_params.default_charge_err; // Default values

        auto charge_it = m_charge_data.find(charge_key);
        if (charge_it != m_charge_data.end()) {
            charge = charge_it->second.charge;
            charge_err = charge_it->second.charge_err;
        }

        if (charge < m_params.default_charge_th) {
            charge = m_params.default_charge_th;
            charge_err = m_params.default_charge_err;
        }

        // Get division factor
        double div_factor = 1.0;
        auto apa_face_key = std::make_pair(it->apa, it->face);
        auto div_key = std::make_tuple(it->time, it->wire, i);
        auto div_it1 = map_Wdiv_fac.find(apa_face_key);
        if (div_it1 != map_Wdiv_fac.end()) { 
            auto div_it2 = div_it1->second.find(div_key);
            if (div_it2 != div_it1->second.end()) {
                div_factor = div_it2->second; 
            }
        }

        double scaling = (charge / charge_err) * div_factor;
        
        if (plane_data_w.quantity < m_params.scaling_quality_th) {
            if (plane_data_w.quantity != 0) {
                scaling *= pow(plane_data_w.quantity / m_params.scaling_quality_th, 1);
            } else {
                scaling *= m_params.scaling_ratio;
            }
        }

        // doc pr/49: foreign-ghost cells keep their measurement at reduced weight.
        if (!plane_data_w.deweighted_2d_points.empty() && plane_data_w.deweighted_2d_points.count(*it)) {
            scaling *= m_params.fit_blob_coverage_weight;
        }

        // doc pdvd/101: fit_weight_pow (see fit_point, U plane).
        if (m_params.fit_weight_pow != 2.0) scaling = std::pow(std::abs(scaling), 0.5 * m_params.fit_weight_pow);

        double r_off = offset_w, r_sy = slope_yw, r_sz = slope_zw;   // doc pdvd/141 sec 3 (legacy: unchanged)
        if (!row_geom(it->apa, it->face, 2, r_off, r_sy, r_sz)) scaling = 0;
        if (scaling != 0) {
            data_w_2D(2 * index) = scaling * (it->wire - r_off);
            data_w_2D(2 * index + 1) = scaling * (it->time - offset_t);

            RW.insert(2 * index, 1) = scaling * r_sy;     // Y --> W
            RW.insert(2 * index, 2) = scaling * r_sz;     // Z --> W
            RW.insert(2 * index + 1, 0) = scaling * slope_x;  // X --> T
        }
        index++;
    }
    // std::cout << "W plane " << index << " points filled." << std::endl;
    // Solve the least squares problem
    Eigen::SparseMatrix<double> RUT = RU.transpose();
    Eigen::SparseMatrix<double> RVT = RV.transpose();
    Eigen::SparseMatrix<double> RWT = RW.transpose();

    Eigen::BiCGSTAB<Eigen::SparseMatrix<double>> solver;
    Eigen::VectorXd b = RUT * data_u_2D + RVT * data_v_2D + RWT * data_w_2D;
    Eigen::SparseMatrix<double> A = RUT * RU + RVT * RV + RWT * RW;

    // pr_ml doc 87b (spd_solver > 0): CG + IncompleteCholesky first; if it fails, the
    // legacy BiCGSTAB solve below runs unchanged.  Off: spd_done stays false.
    bool spd_done = false;
    if (m_params.spd_solver > 0) {
        Eigen::VectorXd xs; long si = 0; double se = 0;
        if (spd_cg_ic_solve(A, b, temp_pos_3D_init, m_params.spd_solver_tol, xs, si, se)) {
            temp_pos_3D = xs; spd_done = true;
        }
    }
    if (!spd_done) {
        solver.compute(A);
        temp_pos_3D = solver.solveWithGuess(b, temp_pos_3D_init);
    }
    
    WireCell::Point final_p_raw, final_p;
    
    // Check if solver succeeded
    if (!spd_done && std::isnan(solver.error())) {
        // Return initialization if solver failed
        final_p_raw = WireCell::Point(temp_pos_3D_init(0), temp_pos_3D_init(1), temp_pos_3D_init(2));
    } else {
        // Return fitted result
        final_p_raw = WireCell::Point(temp_pos_3D(0), temp_pos_3D(1), temp_pos_3D(2));
    }

    final_p = transform->forward(final_p_raw, cluster_t0, test_wpid.face(), test_wpid.apa());

    return final_p;
}

// pr_ml doc 110 (traj_tie_len_2nd): fit_point's rows as normal equations about init_p.  fit_point is duplicated, not shared, so that it
// stays as it is; the three planes are one loop here.  Keep the row scale equal to fit_point's.
bool TrackFitting::fit_point_normal(const WireCell::Point& init_p, int i, const std::shared_ptr<PR::Segment>& segment, const DivFactorMap& map_Udiv_fac, const DivFactorMap& map_Vdiv_fac, const DivFactorMap& map_Wdiv_fac,
                                    const std::map<std::pair<int,int>, PR::TieGeom>& geoms, const std::pair<int,int>& solve_face,
                                    Eigen::Vector3d& start, Eigen::Matrix3d& A, Eigen::Vector3d& b, size_t* faces_all, size_t* faces_used)
{
    A.setZero();
    b.setZero();
    if (faces_all) *faces_all = 0;
    if (faces_used) *faces_used = 0;
    auto cluster = segment->cluster();
    const auto transform = m_pcts->pc_transform(cluster->get_scope_transform(cluster->get_default_scope()));
    const auto raw = transform->backward(init_p, cluster->get_cluster_t0(), solve_face.second, solve_face.first);
    start = Eigen::Vector3d(raw.x(), raw.y(), raw.z());

    const auto point_it = m_3d_to_2d.find(i);
    if (point_it == m_3d_to_2d.end()) return false;

    // the weights of fit_point's rows (a copy); the rows themselves are made by PR::tie_normal_rows, each cell with its own face's wires (r1d)
    const WirePlaneLayer_t layers[3] = {WirePlaneLayer_t::kUlayer, WirePlaneLayer_t::kVlayer, WirePlaneLayer_t::kWlayer};
    const DivFactorMap* div_maps[3] = {&map_Udiv_fac, &map_Vdiv_fac, &map_Wdiv_fac};
    std::vector<PR::TieCell> cells;
    std::set<std::pair<int,int>> all_faces;
    for (int plane = 0; plane < 3; ++plane) {
        const auto plane_data = point_it->second.get_plane_data(layers[plane]);
        for (const auto& c2 : plane_data.associated_2d_points) {
            double charge = m_params.default_charge_th, charge_err = m_params.default_charge_err;
            const auto charge_it = m_charge_data.find(CoordReadout(c2.apa, c2.time, c2.channel));
            if (charge_it != m_charge_data.end()) {
                charge = charge_it->second.charge;
                charge_err = charge_it->second.charge_err;
            }
            if (charge < m_params.default_charge_th) {
                charge = m_params.default_charge_th;
                charge_err = m_params.default_charge_err;
            }
            double div_factor = 1.0;
            const auto div_it1 = div_maps[plane]->find(std::make_pair(c2.apa, c2.face));
            if (div_it1 != div_maps[plane]->end()) {
                const auto div_it2 = div_it1->second.find(std::make_tuple(c2.time, c2.wire, i));
                if (div_it2 != div_it1->second.end()) div_factor = div_it2->second;
            }
            double scaling = (charge / charge_err) * div_factor;
            if (plane_data.quantity < m_params.scaling_quality_th) {
                if (plane_data.quantity != 0) scaling *= plane_data.quantity / m_params.scaling_quality_th;
                else scaling *= m_params.scaling_ratio;
            }
            if (!plane_data.deweighted_2d_points.empty() && plane_data.deweighted_2d_points.count(c2)) scaling *= m_params.fit_blob_coverage_weight;
            if (m_params.fit_weight_pow != 2.0) scaling = std::pow(std::abs(scaling), 0.5 * m_params.fit_weight_pow);

            PR::TieCell cell;
            cell.face = std::make_pair(int(c2.apa), int(c2.face));
            cell.plane = plane;
            cell.wire = c2.wire;
            cell.time = c2.time;
            cell.scaling = scaling;
            cells.push_back(cell);
            all_faces.insert(cell.face);
        }
    }
    if (faces_all) *faces_all = all_faces.size();
    return PR::tie_normal_rows(cells, geoms, solve_face, start, A, b, faces_used) > 0;
}

void TrackFitting::multi_trajectory_fit(int charge_div_method, double div_sigma, double tie_length){
    if (!m_graph) return;
    
    // create pss_vec ...
    std::map<int, std::pair<WireCell::Point, std::shared_ptr<PR::Segment>>> map_index_pss;
    for (const auto& ed : get_segment_edges()) {
        auto& edge_bundle = (*m_graph)[ed];
        if (!edge_bundle.segment) continue;
        auto segment = edge_bundle.segment;
        const auto& fits = segment->fits();
        for (const auto& fit : fits) {
            int idx = fit.index;
            map_index_pss[idx] = std::make_pair(fit.point, segment);
        }
    }


    // Create charge division factor maps for each APA/face combination
    // Structure: [apa/face] -> [time/wire/3D_index] -> factor
    std::map<std::pair<int, int>, std::map<std::tuple<int, int, int>, double>> map_Udiv_fac;
    std::map<std::pair<int, int>, std::map<std::tuple<int, int, int>, double>> map_Vdiv_fac;
    std::map<std::pair<int, int>, std::map<std::tuple<int, int, int>, double>> map_Wdiv_fac;

    // Equal division - same as in trajectory_fit
    for (auto it = m_2d_to_3d.begin(); it != m_2d_to_3d.end(); it++) {
        for (auto it1 = it->second.begin(); it1 != it->second.end(); it1++) {
            WirePlaneLayer_t plane = it->first.plane;
            int apa = it->first.apa;
            int face = it->first.face;
            int time = it->first.time;
            int wire = it->first.wire;
            
            auto apa_face_key = std::make_pair(apa, face);
            auto div_key = std::make_tuple(time, wire, *it1);
            
            if (plane == WirePlaneLayer_t::kUlayer) {
                map_Udiv_fac[apa_face_key][div_key] = 1.0 / it->second.size();
            } else if (plane == WirePlaneLayer_t::kVlayer) {
                map_Vdiv_fac[apa_face_key][div_key] = 1.0 / it->second.size();
            } else if (plane == WirePlaneLayer_t::kWlayer) {
                map_Wdiv_fac[apa_face_key][div_key] = 1.0 / it->second.size();
            }
        }
    }

    if (charge_div_method == 2) {
        // Use div_sigma for Gaussian weighting
        // Process each plane separately
        std::map<WirePlaneLayer_t, std::map<std::pair<int, int>, std::map<std::tuple<int, int, int>, double>>*> plane_maps = {
            {WirePlaneLayer_t::kUlayer, &map_Udiv_fac},
            {WirePlaneLayer_t::kVlayer, &map_Vdiv_fac},
            {WirePlaneLayer_t::kWlayer, &map_Wdiv_fac}
        };

        for (auto& [plane, div_fac_map] : plane_maps) {
            // Calculate Gaussian weights
            for (auto& [apa_face, coord_idx_fac] : *div_fac_map) {
                int apa = apa_face.first;
                int face = apa_face.second; 

                WirePlaneId wpid(kAllLayers, face, apa);
                auto offset_it = wpid_offsets.find(wpid);
                auto slope_it = wpid_slopes.find(wpid);
                auto geom_it = wpid_geoms.find(wpid);
                // S1.15: guard against unknown wpid (e.g. boundary-crossing points)
                if (offset_it == wpid_offsets.end() || slope_it == wpid_slopes.end() || geom_it == wpid_geoms.end()) continue;

                auto offset_t = std::get<0>(offset_it->second);
                auto offset_u = std::get<1>(offset_it->second);
                auto offset_v = std::get<2>(offset_it->second);
                auto offset_w = std::get<3>(offset_it->second);
                auto slope_x = std::get<0>(slope_it->second);
                auto slope_yu = std::get<1>(slope_it->second).first;
                auto slope_zu = std::get<1>(slope_it->second).second;
                auto slope_yv = std::get<2>(slope_it->second).first;
                auto slope_zv = std::get<2>(slope_it->second).second;
                auto slope_yw = std::get<3>(slope_it->second).first;
                auto slope_zw = std::get<3>(slope_it->second).second;

                auto time_tick_width = std::get<0>(geom_it->second);
                auto pitch_u = std::get<1>(geom_it->second);
                auto pitch_v = std::get<2>(geom_it->second);
                auto pitch_w = std::get<3>(geom_it->second);

               
                // double sum = 0;
                std::map<std::pair<int, int>, double> map_tw_sum;

                // Calculate weights
                for (auto& [coord_idx, fac] : coord_idx_fac) {
                    int time = std::get<0>(coord_idx);
                    int wire = std::get<1>(coord_idx);
                    int idx = std::get<2>(coord_idx);

                    auto pss_vec_it = map_index_pss.find(idx);
                    if (pss_vec_it == map_index_pss.end()) continue;

                    auto segment = pss_vec_it->second.second;
                    auto cluster = segment->cluster();
                    const auto transform = m_pcts->pc_transform(cluster->get_scope_transform(cluster->get_default_scope()));
                    double cluster_t0 = cluster->get_cluster_t0();

                    // S2.2: project the 3D point into the PIXEL's (apa, face), not the point's own face.
                    // The pixel belongs to apa_face (the outer loop key); slope_x/offset_t etc. were
                    // looked up for that same apa_face.  Using the point's own face here would mix
                    // frames when the track crosses an APA boundary.
                    int pixel_apa = apa_face.first, pixel_face = apa_face.second;
                    auto p_raw = transform->backward(pss_vec_it->second.first, cluster_t0, pixel_face, pixel_apa);

                    double central_t = slope_x * p_raw.x() + offset_t;
                    double central_ch = 0;
                        
                    if (plane == WirePlaneLayer_t::kUlayer) {
                        central_ch = slope_yu * p_raw.y() + slope_zu * p_raw.z() + offset_u;
                    } else if (plane == WirePlaneLayer_t::kVlayer) {
                        central_ch = slope_yv * p_raw.y() + slope_zv * p_raw.z() + offset_v;
                    } else if (plane == WirePlaneLayer_t::kWlayer) {
                        central_ch = slope_yw * p_raw.y() + slope_zw * p_raw.z() + offset_w;
                    }
                        
                    double pitch = (plane == WirePlaneLayer_t::kUlayer) ? pitch_u :
                                    (plane == WirePlaneLayer_t::kVlayer) ? pitch_v : pitch_w;
                        
                    double factor = exp(-0.5 * (pow((central_t - time) * time_tick_width, 2) + pow((central_ch - wire) * pitch, 2)) / pow(div_sigma, 2));

                    // std::cout << plane << " " << time << " " << wire << " " << idx << " " << central_t << " " << central_ch << " " << factor << std::endl;

                    fac = factor;
                    // sum += factor;

                    auto [it, inserted] = map_tw_sum.try_emplace(std::make_pair(time, wire), factor);
                    if (!inserted) {
                        it->second += factor;
                    }

                }

                // Normalize weights
                for (auto& [coord_idx, fac] : coord_idx_fac) {
                    double sum = map_tw_sum[std::make_pair(std::get<0>(coord_idx), std::get<1>(coord_idx))];
                    fac /= sum;
                    // std::cout << plane << " " << std::get<0>(coord_idx) << " " << std::get<1>(coord_idx) << " " << fac << " " << sum << std::endl;
                }
            }
        }
    }
    
    // S3.4.2: Build per-(apa,face) geometry cache once here instead of doing two O(log F)
    // map lookups per vertex and per segment fit point.  F is small (2–8 for typical detectors)
    // so the cache fits easily in L1 cache and eliminates repeated std::map traversals.
    struct FaceGeom {
        double offset_t, offset_u, offset_v, offset_w;
        double slope_x;
        double slope_yu, slope_zu;
        double slope_yv, slope_zv;
        double slope_yw, slope_zw;
    };
    std::map<std::pair<int,int>, FaceGeom> face_geom_cache;
    for (const auto& [wpid, offsets] : wpid_offsets) {
        auto slope_it = wpid_slopes.find(wpid);
        if (slope_it == wpid_slopes.end()) continue;
        auto key = std::make_pair(wpid.apa(), wpid.face());
        if (face_geom_cache.count(key)) continue;
        const auto& slopes = slope_it->second;
        face_geom_cache[key] = FaceGeom{
            std::get<0>(offsets), std::get<1>(offsets), std::get<2>(offsets), std::get<3>(offsets),
            std::get<0>(slopes),
            std::get<1>(slopes).first,  std::get<1>(slopes).second,
            std::get<2>(slopes).first,  std::get<2>(slopes).second,
            std::get<3>(slopes).first,  std::get<3>(slopes).second
        };
    }

    // doc pdvd/141 sec 3 (fit_face_from_cells, default off): the solve face of a 3D point = the mapped (apa, face)
    // holding most of its 2D cells (PR::fit_face_majority; tie: lowest).  face_of(): true when the knob is on and
    // the point has cells in a mapped face; `out` is then the solve face.  A census line is written when that face
    // differs from the containing one.
    const bool face_from_cells = m_params.fit_face_from_cells > 0;
    std::map<std::pair<int,int>, FitFaceGeom> fit_geoms;
    if (face_from_cells) {
        for (const auto& [k, fgc] : face_geom_cache) {
            fit_geoms[k] = FitFaceGeom{fgc.offset_t, fgc.offset_u, fgc.offset_v, fgc.offset_w, fgc.slope_x,
                                       fgc.slope_yu, fgc.slope_zu, fgc.slope_yv, fgc.slope_zv, fgc.slope_yw, fgc.slope_zw};
        }
    }
    auto face_of = [&](int idx, const WirePlaneId& contained, const char* what, const WireCell::Point& p,
                       std::pair<int,int>& out) -> bool {
        if (!face_from_cells) return false;
        auto pit = m_3d_to_2d.find(idx);
        if (pit == m_3d_to_2d.end()) return false;
        std::map<std::pair<int,int>, int> counts;
        const WirePlaneLayer_t layers[3] = {WirePlaneLayer_t::kUlayer, WirePlaneLayer_t::kVlayer, WirePlaneLayer_t::kWlayer};
        for (int ip = 0; ip < 3; ++ip) {
            for (const auto& c2 : pit->second.get_plane_data(layers[ip]).associated_2d_points) {
                if (face_geom_cache.count({c2.apa, c2.face})) ++counts[{c2.apa, c2.face}];
            }
        }
        if (!PR::fit_face_majority(counts, out)) return false;
        if (out.first != contained.apa() || out.second != contained.face()) {
            SPDLOG_LOGGER_DEBUG(s_log, "pdvd141 fit_face: {} at ({:.1f},{:.1f},{:.1f}) contained {}/{} cells {}/{} ({} faces)",
                                what, p.x() / units::cm, p.y() / units::cm, p.z() / units::cm,
                                contained.apa(), contained.face(), out.first, out.second, counts.size());
        }
        return true;
    };

    // pr_ml doc 110: the tie (TrajectoryTie.h) and its one debug line per call.  Tie off => no code path.
    const bool count_tie = tie_length > 0;   // the tie acts in pass 2 only
    struct TieCensus {
        size_t segments{0}, inner{0}, free{0}, tied{0}, released{0}, chains{0}, short_chains{0}, failed{0}, held{0};
        // the points the charge rule could put back and did: the tied ones, and all with cells of their own
        size_t tied_could{0}, tied_back{0}, tied_exempt{0}, own_could{0}, own_back{0}, own_exempt{0}, back_shape{0}, dropped{0};
        size_t multi_face{0}, multi_face_used{0};   // r1d: tied points whose cells lie in more than one (apa, face): all cells / used cells
        double move_sum{0}, move_max{0}, tied_back_sum{0};
    } tie_census;
    auto is_held_end = [](size_t i, size_t n, const std::shared_ptr<PR::Vertex>& a, const std::shared_ptr<PR::Vertex>& b) {
        return (i == 0 && a && a->flag_fix()) || (i + 1 == n && b && b->flag_fix());
    };
    // r1d: every face's wire geometry, so that the tie reads each cell with its own face's wires (PR::tie_normal_rows)
    std::map<std::pair<int,int>, PR::TieGeom> tie_geoms;
    if (tie_length > 0) {
        for (const auto& [k, fgc] : face_geom_cache) {
            PR::TieGeom g;
            g.offset_t = fgc.offset_t;
            g.slope_x = fgc.slope_x;
            g.offset[0] = fgc.offset_u; g.offset[1] = fgc.offset_v; g.offset[2] = fgc.offset_w;
            g.slope_y[0] = fgc.slope_yu; g.slope_y[1] = fgc.slope_yv; g.slope_y[2] = fgc.slope_yw;
            g.slope_z[0] = fgc.slope_zu; g.slope_z[1] = fgc.slope_zv; g.slope_z[2] = fgc.slope_zw;
            tie_geoms[k] = g;
        }
    }

    // Process vertices first
    for (auto vd : m_ordered_nodes_vec) {
        auto& v_bundle = (*m_graph)[vd];
        if (!v_bundle.vertex) continue;

        // Apply cluster filter: stale fit_index values from other clusters (left over from
        // a previous dQ/dx form_map_graph pass) would otherwise be processed here, corrupting
        // those clusters' vertex fit positions with data from the current cluster's charge map.
        if (m_cluster_filter) {
            bool has_cluster_seg = false;
            for (auto oe_e : sorted_out_edges(vd, *m_graph)) {
                auto& eb = (*m_graph)[oe_e];
                if (eb.segment && eb.segment->cluster() == m_cluster_filter) { has_cluster_seg = true; break; }
            }
            if (!has_cluster_seg) continue;
        }

        auto vertex = v_bundle.vertex;
        int i = vertex->fit_index();
        bool flag_fit_fix = vertex->flag_fix();
        WireCell::Point init_p = vertex->fit().point;

        if (!flag_fit_fix && i >= 0) {
            auto pss_it = map_index_pss.find(i);
            if (pss_it == map_index_pss.end() || !pss_it->second.second) continue;
            auto segment = pss_it->second.second;
            auto cluster = segment->cluster();
            auto cluster_t0 = cluster->get_cluster_t0();
            const auto transform = m_pcts->pc_transform(cluster->get_scope_transform(cluster->get_default_scope()));
            // Get geometry parameters for this point (via cache)
            auto test_wpid = m_dv->contained_by(init_p);
            if (test_wpid.apa() == -1 || test_wpid.face() == -1) continue;
            std::pair<int,int> v_face;   // doc pdvd/141 sec 3
            const bool v_from_cells = face_of(i, test_wpid, "vertex", init_p, v_face);
            if (v_from_cells) test_wpid = WirePlaneId(kAllLayers, v_face.second, v_face.first);
            auto fg_it = face_geom_cache.find({test_wpid.apa(), test_wpid.face()});
            if (fg_it == face_geom_cache.end()) continue;
            const auto& fg = fg_it->second;
            auto offset_t = fg.offset_t, offset_u = fg.offset_u,
                 offset_v = fg.offset_v, offset_w = fg.offset_w;
            auto slope_x  = fg.slope_x;
            auto slope_yu = fg.slope_yu, slope_zu = fg.slope_zu;
            auto slope_yv = fg.slope_yv, slope_zv = fg.slope_zv;
            auto slope_yw = fg.slope_yw, slope_zw = fg.slope_zw;
            
            // Fit the vertex point
            WireCell::Point fitted_p = fit_point(init_p, i, segment, map_Udiv_fac, map_Vdiv_fac, map_Wdiv_fac,
                                                offset_t, slope_x, offset_u, slope_yu, slope_zu,
                                                offset_v, slope_yv, slope_zv, offset_w, slope_yw, slope_zw,
                                                v_from_cells ? &v_face : nullptr, v_from_cells ? &fit_geoms : nullptr);
            
            // std::cout << "Vertex Fit " << i << " " << init_p << " --> " << fitted_p << std::endl;

            // doc pdvd/140 sec 2: a vertex fit that jumps far is logged (log-only, any setting) and, with
            // vertex_fit_max_move > 0, undone.  The census line carries the face the solve used and the
            // anodes of the 2D associations it was fed, which is what tells a frame mismatch from a bad fit.
            {
                const double move = (fitted_p - init_p).magnitude();
                const bool guard = m_params.vertex_fit_max_move > 0 && move > m_params.vertex_fit_max_move;
                if (move > 10 * units::cm || guard) {
                    int n2d[3] = {0, 0, 0};
                    std::set<std::pair<int, int>> assoc_apas;
                    auto pit = m_3d_to_2d.find(i);
                    if (pit != m_3d_to_2d.end()) {
                        const WirePlaneLayer_t layers[3] = {WirePlaneLayer_t::kUlayer, WirePlaneLayer_t::kVlayer, WirePlaneLayer_t::kWlayer};
                        for (int ip = 0; ip < 3; ++ip) {
                            const auto& pd = pit->second.get_plane_data(layers[ip]);
                            n2d[ip] = pd.associated_2d_points.size();
                            for (const auto& c2 : pd.associated_2d_points) assoc_apas.insert({c2.apa, c2.face});
                        }
                    }
                    std::string apas;
                    for (const auto& a : assoc_apas) apas += (apas.empty() ? "" : ",") + std::to_string(a.first) + "/" + std::to_string(a.second);
                    SPDLOG_LOGGER_DEBUG(s_log,
                        "pdvd140 vertex_fit_move: cluster={} move_cm={:.1f} init=({:.1f},{:.1f},{:.1f}) fit=({:.1f},{:.1f},{:.1f}) "
                        "solve_apa={} solve_face={} assoc_apas=[{}] n2d=({},{},{}) -> {}",
                        cluster->get_cluster_id(), move / units::cm,
                        init_p.x() / units::cm, init_p.y() / units::cm, init_p.z() / units::cm,
                        fitted_p.x() / units::cm, fitted_p.y() / units::cm, fitted_p.z() / units::cm,
                        test_wpid.apa(), test_wpid.face(), apas, n2d[0], n2d[1], n2d[2],
                        guard ? "REVERTED" : "kept");
                }
                if (guard) fitted_p = init_p;
            }

            // Update vertex with fitted position and projections
            auto& vertex_fit = vertex->fit();
            vertex_fit.point = fitted_p;
            vertex_fit.index = -1;

            // S2.4: re-query (apa, face) for the FITTED position — fit_point may have moved
            // the vertex across an APA boundary, so test_wpid (from init_p) is no longer valid.
            auto fitted_wpid = m_dv->contained_by(fitted_p);
            if (fitted_wpid.apa() == -1 || fitted_wpid.face() == -1) {
                // fitted_p landed outside known geometry; fall back to init_p frame
                fitted_wpid = test_wpid;
            }
            if (v_from_cells) fitted_wpid = test_wpid;   // doc pdvd/141 sec 3: the projections follow the solve face
            // Re-look up geometry for the fitted position's face via cache (may differ from init_p's)
            const FaceGeom* proj_fg = &fg;  // default: same face as init_p
            if (fitted_wpid.apa() != test_wpid.apa() || fitted_wpid.face() != test_wpid.face()) {
                auto pfg_it = face_geom_cache.find({fitted_wpid.apa(), fitted_wpid.face()});
                if (pfg_it != face_geom_cache.end()) proj_fg = &pfg_it->second;
            }
            double proj_offset_t = proj_fg->offset_t, proj_offset_u = proj_fg->offset_u;
            double proj_offset_v = proj_fg->offset_v, proj_offset_w = proj_fg->offset_w;
            double proj_slope_x  = proj_fg->slope_x;
            double proj_slope_yu = proj_fg->slope_yu, proj_slope_zu = proj_fg->slope_zu;
            double proj_slope_yv = proj_fg->slope_yv, proj_slope_zv = proj_fg->slope_zv;
            double proj_slope_yw = proj_fg->slope_yw, proj_slope_zw = proj_fg->slope_zw;
            auto fitted_p_raw = transform->backward(fitted_p, cluster_t0, fitted_wpid.face(), fitted_wpid.apa());
            vertex_fit.pu = proj_offset_u + (proj_slope_yu * fitted_p_raw.y() + proj_slope_zu * fitted_p_raw.z());
            vertex_fit.pv = proj_offset_v + (proj_slope_yv * fitted_p_raw.y() + proj_slope_zv * fitted_p_raw.z());
            vertex_fit.pw = proj_offset_w + (proj_slope_yw * fitted_p_raw.y() + proj_slope_zw * fitted_p_raw.z());
            vertex_fit.pt = proj_offset_t + proj_slope_x * fitted_p_raw.x();

            vertex_fit.paf = std::make_pair(fitted_wpid.apa(), fitted_wpid.face());
        }
    }
    
    // Process segments (tracks)
    for (const auto& ed : get_segment_edges()) {
        auto& edge_bundle = (*m_graph)[ed];
        if (!edge_bundle.segment) continue;

        auto segment = edge_bundle.segment;
        auto cluster = segment->cluster();
        auto cluster_t0 = cluster->get_cluster_t0();
        const auto transform = m_pcts->pc_transform(cluster->get_scope_transform(cluster->get_default_scope()));
        auto& fits = segment->fits();
        if (fits.empty()) continue;

        // Get start and end vertices
        auto vd1 = boost::source(ed, *m_graph);
        auto vd2 = boost::target(ed, *m_graph);
        auto& v_bundle1 = (*m_graph)[vd1];
        auto& v_bundle2 = (*m_graph)[vd2];

        std::shared_ptr<PR::Vertex> start_v = nullptr, end_v = nullptr;
        if (v_bundle1.vertex && v_bundle2.vertex) {
            // Determine which vertex is start and which is end by comparing with first/last fit points
            double dist1_first = (v_bundle1.vertex->wcpt().point - segment->wcpts().front().point).magnitude();
            double dist1_last = (v_bundle1.vertex->wcpt().point - segment->wcpts().back().point).magnitude();

            if (dist1_first < dist1_last) {
                start_v = v_bundle1.vertex;
                end_v = v_bundle2.vertex;
            } else {
                start_v = v_bundle2.vertex;
                end_v = v_bundle1.vertex;
            }
        }
        
        // Get initial points and fit info
        std::vector<WireCell::Point> init_ps;
        std::vector<int> init_indices;
        std::vector<bool> init_fit_skip;
        
        for (const auto& fit : fits) {
            init_ps.push_back(fit.point);
            init_indices.push_back(fit.index);
            init_fit_skip.push_back(fit.flag_fix);
        }
        
        if (init_ps.empty()) continue;
        
        // Set endpoint positions from fitted vertices
        if (start_v) init_ps.front() = start_v->fit().point;
        if (end_v) init_ps.back() = end_v->fit().point;
        
        std::vector<WireCell::Point> final_ps;
        // doc pdvd/141 sec 3: the solve face of each point (first = -2: none, the legacy containing face is used)
        std::vector<std::pair<int,int>> solve_faces(init_ps.size(), std::make_pair(-2, -2));
        if (face_from_cells) {
            if (start_v && start_v->fit().paf.first >= 0) solve_faces.front() = start_v->fit().paf;
            if (end_v && end_v->fit().paf.first >= 0) solve_faces.back() = end_v->fit().paf;
        }
        
        // Fit each point in the segment
        for (size_t i = 0; i < init_ps.size(); i++) {
            if (i == 0) {
                // Use start vertex position
                final_ps.push_back(start_v ? start_v->fit().point : init_ps[i]);
            } else if (i + 1 == init_ps.size()) {
                // Use end vertex position  
                final_ps.push_back(end_v ? end_v->fit().point : init_ps[i]);
            } else {
                WireCell::Point temp_p = init_ps[i];
                
                if (!init_fit_skip[i] && init_indices[i] >= 0) {
                    // Get geometry parameters via cache
                    auto test_wpid = m_dv->contained_by(init_ps[i]);
                    if (test_wpid.apa() != -1 && test_wpid.face() != -1) {
                        std::pair<int,int> p_face;   // doc pdvd/141 sec 3
                        const bool p_from_cells = face_of(init_indices[i], test_wpid, "point", init_ps[i], p_face);
                        if (p_from_cells) { test_wpid = WirePlaneId(kAllLayers, p_face.second, p_face.first); solve_faces[i] = p_face; }
                        auto sfg_it = face_geom_cache.find({test_wpid.apa(), test_wpid.face()});
                        if (sfg_it != face_geom_cache.end()) {
                            const auto& sfg = sfg_it->second;
                            // Fit the point
                            temp_p = fit_point(init_ps[i], init_indices[i], segment,
                                               map_Udiv_fac, map_Vdiv_fac, map_Wdiv_fac,
                                               sfg.offset_t, sfg.slope_x,
                                               sfg.offset_u, sfg.slope_yu, sfg.slope_zu,
                                               sfg.offset_v, sfg.slope_yv, sfg.slope_zv,
                                               sfg.offset_w, sfg.slope_yw, sfg.slope_zw,
                                               p_from_cells ? &p_face : nullptr, p_from_cells ? &fit_geoms : nullptr);
                        }
                    }
                }
                // std::cout << "Fit point Track " << i << ": (" << init_ps[i].x() << ", " << init_ps[i].y() << ", " << init_ps[i].z() << ")" <<  " : (" << temp_p.x() << ", " << temp_p.y() << ", " << temp_p.z() << ")" << std::endl;
                final_ps.push_back(temp_p);
            }
        }
        

        std::vector<char> tie_solved;   // pr_ml doc 110: stays empty with the tie off
        std::vector<std::pair<size_t, std::string>> tie_diag;   // pr_ml doc 110 TIEDIAG (r1c): stays empty with the tie off
        // pr_ml doc 110 (traj_tie_len_2nd, default 0 = this block is not entered): the inner points solved again, tied to their
        // neighbours.  final_ps holds today's results; a chain that is not solved keeps them.
        if (tie_length > 0 && init_ps.size() >= 2) {
            const size_t n = init_ps.size();
            std::vector<PR::TiePoint> tie_points(n);
            std::vector<size_t> tie_faces_all(n, 0), tie_faces_used(n, 0);   // r1d: distinct (apa, face) among a point's cells: all / used
            for (size_t i = 0; i < n; ++i) {
                const bool is_end = i == 0 || i + 1 == n;
                const auto& end_v_here = i == 0 ? start_v : end_v;
                if (is_end && !(end_v_here && end_v_here->flag_fix())) continue;   // a free vertex: not tied, nothing is pulled to it
                std::pair<int,int> key = solve_faces[i];
                if (key.first < 0) {
                    const auto w = m_dv->contained_by(init_ps[i]);
                    if (w.apa() == -1 || w.face() == -1) continue;
                    key = std::make_pair(w.apa(), w.face());
                }
                const auto git = tie_geoms.find(key);
                if (git == tie_geoms.end()) continue;
                auto& tp = tie_points[i];
                tp.face = key;
                // the index of a vertex or of a point that is left fixed is not looked up: -1 is in no map.  r1d: every cell is read
                // with its own face's wires, a cell of another time mapping is left out; a point left without a cell stays at its start.
                const bool has_cells = fit_point_normal(init_ps[i], (is_end || init_fit_skip[i]) ? -1 : init_indices[i], segment,
                                                        map_Udiv_fac, map_Vdiv_fac, map_Wdiv_fac, tie_geoms, key, tp.start, tp.A, tp.b,
                                                        &tie_faces_all[i], &tie_faces_used[i]);
                tp.kind = has_cells ? PR::TiePoint::kFree : PR::TiePoint::kKnown;
            }
            std::vector<double> spacing(n - 1), weight(n);
            for (size_t i = 0; i + 1 < n; ++i) spacing[i] = (init_ps[i + 1] - init_ps[i]).magnitude();
            const auto angles = PR::bend_angles(init_ps, 30 * units::mm);
            for (size_t i = 0; i < n; ++i) weight[i] = PR::bend_weight(angles[i], m_params.traj_tie_bend);
            PR::TieOptions tie_options;
            tie_options.length = tie_length;
            const auto tied = PR::tie_path(tie_points, spacing, weight, tie_options);
            tie_solved = tied.solved;
            tie_census.chains += tied.chains;
            tie_census.short_chains += tied.short_chains;
            tie_census.failed += tied.failed;
            for (size_t i = 0; i < n; ++i) {
                if (tie_points[i].kind == PR::TiePoint::kFree) ++tie_census.free;
                if (is_held_end(i, n, start_v, end_v) && tie_points[i].kind == PR::TiePoint::kKnown) ++tie_census.held;
                if (!tied.solved[i]) continue;
                const Eigen::Vector3d q = tie_points[i].start + tied.shift[i];
                const auto p = transform->forward(WireCell::Point(q(0), q(1), q(2)), cluster_t0, tie_points[i].face.second, tie_points[i].face.first);
                const double move = (p - final_ps[i]).magnitude();
                if (move > 20 * units::mm) {   // pr_ml doc 110 TIEDIAG (r1c): a large move described; reads only, changes nothing
                    const auto& tp = tie_points[i];
                    const auto f = tp.face;
                    const auto trip = transform->forward(transform->backward(init_ps[i], cluster_t0, f.second, f.first), cluster_t0, f.second, f.first);
                    const auto today_raw = transform->backward(final_ps[i], cluster_t0, f.second, f.first);
                    const Eigen::Vector3d today_shift = Eigen::Vector3d(today_raw.x(), today_raw.y(), today_raw.z()) - tp.start;
                    const Eigen::Vector3d& sh = tied.shift[i];
                    Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> es(tp.A);
                    const Eigen::Vector3d ev = es.eigenvalues();   // ascending
                    const double tr = tp.A.trace();
                    const double weak = sh.norm() > 0 ? std::abs(es.eigenvectors().col(0).dot(sh)) / sh.norm() : 0.0;
                    const auto cbi = m_dv->contained_by(init_ps[i]);
                    const auto cbt = m_dv->contained_by(final_ps[i]);
                    const auto cbp = m_dv->contained_by(p);
                    const bool today_moved = !(final_ps[i].x() == init_ps[i].x() && final_ps[i].y() == init_ps[i].y() && final_ps[i].z() == init_ps[i].z());
                    auto kind = [&](size_t k) -> int { return k < n ? int(tie_points[k].kind) : -1; };
                    auto mm = [](const WireCell::Point& q) { return fmt::format("{:.1f},{:.1f},{:.1f}", q.x() / units::mm, q.y() / units::mm, q.z() / units::mm); };
                    // the point's 2-D cells per (apa, face): all / used by fit_point_normal (its face rule and its nonzero scaling, copied)
                    std::string cells = "none";
                    {
                        const int idx = (i == 0 || i + 1 == n || init_fit_skip[i]) ? -1 : init_indices[i];
                        const auto pit = m_3d_to_2d.find(idx);
                        const auto git = tie_geoms.find(f);
                        if (pit != m_3d_to_2d.end() && git != tie_geoms.end()) {
                            std::map<std::pair<int,int>, std::pair<int,int>> count;
                            const WirePlaneLayer_t layers[3] = {WirePlaneLayer_t::kUlayer, WirePlaneLayer_t::kVlayer, WirePlaneLayer_t::kWlayer};
                            const DivFactorMap* div_maps[3] = {&map_Udiv_fac, &map_Vdiv_fac, &map_Wdiv_fac};
                            for (int plane = 0; plane < 3; ++plane) {
                                const auto pd = pit->second.get_plane_data(layers[plane]);
                                for (const auto& c2 : pd.associated_2d_points) {
                                    auto& cnt = count[{c2.apa, c2.face}];
                                    ++cnt.first;
                                    {   // r1d: PR::tie_normal_rows' rule, every cell with its own face's wires, another time mapping left out
                                        const auto og = tie_geoms.find({c2.apa, c2.face});
                                        if (og == tie_geoms.end() || og->second.slope_x != git->second.slope_x || og->second.offset_t != git->second.offset_t) continue;
                                    }
                                    double charge = m_params.default_charge_th, charge_err = m_params.default_charge_err;
                                    const auto ch = m_charge_data.find(CoordReadout(c2.apa, c2.time, c2.channel));
                                    if (ch != m_charge_data.end()) { charge = ch->second.charge; charge_err = ch->second.charge_err; }
                                    if (charge < m_params.default_charge_th) { charge = m_params.default_charge_th; charge_err = m_params.default_charge_err; }
                                    double div_factor = 1.0;
                                    const auto d1 = div_maps[plane]->find(std::make_pair(c2.apa, c2.face));
                                    if (d1 != div_maps[plane]->end()) {
                                        const auto d2 = d1->second.find(std::make_tuple(c2.time, c2.wire, idx));
                                        if (d2 != d1->second.end()) div_factor = d2->second;
                                    }
                                    double scaling = (charge / charge_err) * div_factor;
                                    if (pd.quantity < m_params.scaling_quality_th) scaling *= pd.quantity != 0 ? pd.quantity / m_params.scaling_quality_th : m_params.scaling_ratio;
                                    if (!pd.deweighted_2d_points.empty() && pd.deweighted_2d_points.count(c2)) scaling *= m_params.fit_blob_coverage_weight;
                                    if (m_params.fit_weight_pow != 2.0) scaling = std::pow(std::abs(scaling), 0.5 * m_params.fit_weight_pow);
                                    cnt.second += scaling != 0;
                                }
                            }
                            cells.clear();
                            for (const auto& kv : count) cells += fmt::format("{}{}/{}:{}/{}", cells.empty() ? "" : ",", kv.first.first, kv.first.second, kv.second.first, kv.second.second);
                        }
                    }
                    tie_diag.emplace_back(i, fmt::format(
                        "seg {} n {} i {} kinds {}/{}/{} gap_mm {:.1f}/{:.1f} weight {:.2f} face_tie {}/{} solve_face {}/{} in_init {}/{} in_today {}/{} in_tie {}/{} "
                        "today_moved {} trip_mm {:.4f} shift_mm {:.1f} today_shift_mm {:.1f} move_mm {:.1f} shift_xyz_mm {:.1f},{:.1f},{:.1f} "
                        "eig_over_trace {:.2e},{:.2e},{:.2e} trace {:.3e} weak_part {:.3f} cells_all_used {} init {} today {} tie {}",
                        segment->id(), n, i, kind(i - 1), kind(i), kind(i + 1), i > 0 ? spacing[i - 1] / units::mm : -1.0, i + 1 < n ? spacing[i] / units::mm : -1.0,
                        weight[i], f.first, f.second, solve_faces[i].first, solve_faces[i].second, cbi.apa(), cbi.face(), cbt.apa(), cbt.face(), cbp.apa(), cbp.face(),
                        int(today_moved), (trip - init_ps[i]).magnitude() / units::mm, sh.norm() / units::mm, today_shift.norm() / units::mm, move / units::mm,
                        sh(0) / units::mm, sh(1) / units::mm, sh(2) / units::mm, tr > 0 ? ev(0) / tr : 0.0, tr > 0 ? ev(1) / tr : 0.0, tr > 0 ? ev(2) / tr : 0.0, tr,
                        weak, cells, mm(init_ps[i]), mm(final_ps[i]), mm(p)));
                }
                ++tie_census.tied;
                tie_census.multi_face += tie_faces_all[i] > 1;
                tie_census.multi_face_used += tie_faces_used[i] > 1;
                tie_census.released += weight[i] < 1;
                tie_census.move_sum += move;
                tie_census.move_max = std::max(tie_census.move_max, move);
                final_ps[i] = p;
            }
        }

        // Apply trajectory examination/smoothing
        m_examine_record = count_tie;   // pr_ml doc 110
        std::vector<WireCell::Point> examined_ps = examine_segment_trajectory(segment, final_ps, init_ps, init_indices);

        if (count_tie && final_ps.size() == init_ps.size() && m_examine_put_back.size() == init_ps.size()) {
            // pr_ml doc 110: what the put-back step did, point by point; nothing is changed here.  The charge rule of
            // skip_trajectory_point can act on a point only where its cluster is not exempt (skip_revert_iso_xext_cut), its reference
            // point lies in a known face, and the fitted point has not left that face.
            auto same = [](const WireCell::Point& a, const WireCell::Point& b) { return a.x() == b.x() && a.y() == b.y() && a.z() == b.z(); };
            bool exempt = false;
            if (m_params.skip_revert_iso_xext_cut >= 0) {   // the extent along the drift, as skip_trajectory_point has it
                // pr_ml O798: once per cluster and call of do_multi_tracking, not once per segment (this only feeds the count)
                if (m_census_xext.first != cluster) {
                    double xmin = 1e300, xmax = -1e300;
                    for (const Blob* b : cluster->children()) {
                        const double bx = b->center_pos().x();
                        xmin = std::min(xmin, bx);
                        xmax = std::max(xmax, bx);
                    }
                    m_census_xext = {cluster, (xmax > xmin) ? (xmax - xmin) : 0.0};
                }
                exempt = m_census_xext.second < m_params.skip_revert_iso_xext_cut;
            }
            const size_t n = init_ps.size();
            for (size_t i = 1; i + 1 < n; ++i) {
                ++tie_census.inner;
                const bool own = !init_fit_skip[i] && init_indices[i] >= 0 && m_3d_to_2d.count(init_indices[i]) > 0;
                const bool tied_here = i < tie_solved.size() && tie_solved[i];
                if (!own && !tied_here) continue;
                if (exempt) {
                    tie_census.own_exempt += own;
                    tie_census.tied_exempt += tied_here;
                    continue;
                }
                const auto ref = m_dv->contained_by(init_ps[i]);
                const auto now = m_dv->contained_by(final_ps[i]);
                const bool known = face_geom_cache.count({ref.apa(), ref.face()}) > 0;
                const bool left = now.apa() != -1 && now.face() != -1 && (now.apa() != ref.apa() || now.face() != ref.face());
                if (!known || left) continue;
                const bool back = m_examine_put_back[i] != 0;
                tie_census.own_could += own;
                tie_census.own_back += own && back;
                tie_census.tied_could += tied_here;
                if (tied_here && back) {
                    ++tie_census.tied_back;
                    tie_census.tied_back_sum += (init_ps[i] - final_ps[i]).magnitude();
                }
            }
            // a kept point is a copy of final_ps[j] or of init_ps[j], in order; what the charge rule did not put back, the shape rule did
            size_t j = 0;
            for (const auto& e : examined_ps) {
                while (j < n && !same(e, final_ps[j]) && !same(e, init_ps[j])) ++j;
                if (j == n) break;
                tie_census.back_shape += !same(e, final_ps[j]) && !m_examine_put_back[j];
                ++j;
            }
            ++tie_census.segments;
            tie_census.dropped += n - examined_ps.size();
        }
        for (const auto& d : tie_diag) {   // pr_ml doc 110 TIEDIAG (r1c): after the put-back step; final_ps[i] holds the tied point
            const size_t i = d.first;
            const bool back = i < m_examine_put_back.size() && m_examine_put_back[i] != 0;
            bool kept = false;
            for (const auto& e : examined_ps) kept = kept || (e.x() == final_ps[i].x() && e.y() == final_ps[i].y() && e.z() == final_ps[i].z());
            SPDLOG_LOGGER_DEBUG(s_log, "TIEDIAG cluster {} {} put_back {} kept_as_tied {}", m_cluster_filter ? m_cluster_filter->get_cluster_id() : -1, d.second, int(back), int(kept));
        }
        
        // std::cout  << " fitted with " << examined_ps.size() << " " << init_ps.size() << " " << final_ps.size() << " points." << std::endl;

        // Update segment with fitted results
        std::vector<PR::Fit> new_fits;
        for (size_t i = 0; i < examined_ps.size(); i++) {
            PR::Fit fit;
            fit.point = examined_ps[i];
            fit.index = -1;
            fit.flag_fix = false;
            
            // Calculate 2D projections
            auto test_wpid = m_dv->contained_by(examined_ps[i]);
            // doc pdvd/141 sec 3: the projection follows the solve face when the point kept its index
            if (face_from_cells && examined_ps.size() == solve_faces.size() && solve_faces[i].first >= 0 &&
                face_geom_cache.count(solve_faces[i])) {
                test_wpid = WirePlaneId(kAllLayers, solve_faces[i].second, solve_faces[i].first);
            }
            // pr_ml O299 (dqdx_face_rule, default off): when the examine step changed the point count, the point
            // takes the solve face of the nearest fitted point (final_ps is index-aligned with solve_faces), so a
            // point's stored paf never falls back to the containing face while its neighbours keep their cells' face.
            else if (face_from_cells && m_params.dqdx_face_rule > 0 && examined_ps.size() != solve_faces.size() &&
                     final_ps.size() == solve_faces.size() && !final_ps.empty()) {
                size_t jbest = 0; double dbest = (final_ps[0] - examined_ps[i]).magnitude();
                for (size_t j = 1; j < final_ps.size(); ++j) {
                    const double d = (final_ps[j] - examined_ps[i]).magnitude();
                    if (d < dbest) { dbest = d; jbest = j; }   // strict <: the first nearest wins (stable)
                }
                if (solve_faces[jbest].first >= 0 && face_geom_cache.count(solve_faces[jbest])) {
                    test_wpid = WirePlaneId(kAllLayers, solve_faces[jbest].second, solve_faces[jbest].first);
                }
            }

            if (test_wpid.apa() != -1 && test_wpid.face() != -1) {
                auto pfg_it = face_geom_cache.find({test_wpid.apa(), test_wpid.face()});
                auto examined_p_raw = transform->backward(examined_ps[i], cluster_t0, test_wpid.face(), test_wpid.apa());
                fit.paf = std::make_pair(test_wpid.apa(), test_wpid.face());

                if (pfg_it != face_geom_cache.end()) {
                    const auto& pfg = pfg_it->second;
                    fit.pu = pfg.offset_u + (pfg.slope_yu * examined_p_raw.y() + pfg.slope_zu * examined_p_raw.z());
                    fit.pv = pfg.offset_v + (pfg.slope_yv * examined_p_raw.y() + pfg.slope_zv * examined_p_raw.z());
                    fit.pw = pfg.offset_w + (pfg.slope_yw * examined_p_raw.y() + pfg.slope_zw * examined_p_raw.z());
                    fit.pt = pfg.offset_t + pfg.slope_x * examined_p_raw.x();
                }
            }
            
            new_fits.push_back(fit);
        }
        
        // Update segment fits
        segment->fits() = new_fits;
    }

    if (count_tie && tie_census.segments > 0) {   // pr_ml doc 110
        const auto& c = tie_census;
        SPDLOG_LOGGER_DEBUG(s_log, "TRAJTIE cluster {} length_mm {} segments {} inner {} free {} tied {} released {} chains {} short {} failed {} held {} "
                           "move_mean_mm {:.3f} move_max_mm {:.3f} tied_could {} tied_back {} tied_back_mean_mm {:.3f} tied_exempt {} "
                           "own_could {} own_back {} own_exempt {} back_shape {} multi_face {} multi_face_used {} dropped {}",
                           m_cluster_filter ? m_cluster_filter->get_cluster_id() : -1, tie_length / units::mm, c.segments, c.inner, c.free, c.tied,
                           c.released, c.chains, c.short_chains, c.failed, c.held, c.tied ? c.move_sum / c.tied / units::mm : 0.0,
                           c.move_max / units::mm, c.tied_could, c.tied_back, c.tied_back ? c.tied_back_sum / c.tied_back / units::mm : 0.0,
                           c.tied_exempt, c.own_could, c.own_back, c.own_exempt, c.back_shape, c.multi_face, c.multi_face_used, c.dropped);
    }
}


// track trajectory fitting // should fit all APA ...
void TrackFitting::trajectory_fit(std::vector<std::pair<WireCell::Point, std::shared_ptr<PR::Segment>>>& pss_vec, int charge_div_method, double div_sigma){
    if (pss_vec.empty()) return;

    // Create charge division factor maps
    // apa/face --> time/wire, 3D indx --> fac
    std::map<std::pair<int, int>, std::map<std::tuple<int, int, int>, double>> map_Udiv_fac;
    std::map<std::pair<int, int>, std::map<std::tuple<int, int, int>, double>> map_Vdiv_fac;
    std::map<std::pair<int, int>, std::map<std::tuple<int, int, int>, double>> map_Wdiv_fac;

    // Charge division method
    // Equal division
    for (auto it = m_2d_to_3d.begin(); it != m_2d_to_3d.end(); it++) {
        for (auto it1 = it->second.begin(); it1 != it->second.end(); it1++) {
            WirePlaneLayer_t plane = it->first.plane;
            int apa = it->first.apa;
            int face = it->first.face;
            int time = it->first.time;
            int wire = it->first.wire;
            if (plane == WirePlaneLayer_t::kUlayer) {
                map_Udiv_fac[std::make_pair(apa, face)][std::make_tuple(time, wire, *it1)] = 1.0 / it->second.size();
            } else if (plane == WirePlaneLayer_t::kVlayer) {
                map_Vdiv_fac[std::make_pair(apa, face)][std::make_tuple(time, wire, *it1)] = 1.0 / it->second.size();
            } else if (plane == WirePlaneLayer_t::kWlayer) {
                map_Wdiv_fac[std::make_pair(apa, face)][std::make_tuple(time, wire, *it1)] = 1.0 / it->second.size();
            }
        }
    }

    if (charge_div_method == 2) {
        // Use div_sigma for Gaussian weighting
        // Process each plane separately
        std::map<WirePlaneLayer_t, std::map<std::pair<int, int>, std::map<std::tuple<int, int, int>, double>>*> plane_maps = {
            {WirePlaneLayer_t::kUlayer, &map_Udiv_fac},
            {WirePlaneLayer_t::kVlayer, &map_Vdiv_fac},
            {WirePlaneLayer_t::kWlayer, &map_Wdiv_fac}
        };

        for (auto& [plane, div_fac_map] : plane_maps) {
            // Calculate Gaussian weights
            for (auto& [apa_face, coord_idx_fac] : *div_fac_map) {
                int apa = apa_face.first;
                int face = apa_face.second; 

                WirePlaneId wpid(kAllLayers, face, apa);
                auto offset_it = wpid_offsets.find(wpid);
                auto slope_it = wpid_slopes.find(wpid);
                auto geom_it = wpid_geoms.find(wpid);
                // S1.15: guard against unknown wpid (e.g. boundary-crossing points)
                if (offset_it == wpid_offsets.end() || slope_it == wpid_slopes.end() || geom_it == wpid_geoms.end()) continue;

                auto offset_t = std::get<0>(offset_it->second);
                auto offset_u = std::get<1>(offset_it->second);
                auto offset_v = std::get<2>(offset_it->second);
                auto offset_w = std::get<3>(offset_it->second);
                auto slope_x = std::get<0>(slope_it->second);
                auto slope_yu = std::get<1>(slope_it->second).first;
                auto slope_zu = std::get<1>(slope_it->second).second;
                auto slope_yv = std::get<2>(slope_it->second).first;
                auto slope_zv = std::get<2>(slope_it->second).second;
                auto slope_yw = std::get<3>(slope_it->second).first;
                auto slope_zw = std::get<3>(slope_it->second).second;

                auto time_tick_width = std::get<0>(geom_it->second);
                auto pitch_u = std::get<1>(geom_it->second);
                auto pitch_v = std::get<2>(geom_it->second);
                auto pitch_w = std::get<3>(geom_it->second);

               
                // double sum = 0;
                std::map<std::pair<int, int>, double> map_tw_sum;

                // Calculate weights
                for (auto& [coord_idx, fac] : coord_idx_fac) {
                    int time = std::get<0>(coord_idx);
                    int wire = std::get<1>(coord_idx);
                    int idx = std::get<2>(coord_idx);

                    

                    auto segment = pss_vec.at(idx).second;
                    auto cluster = segment->cluster();
                    const auto transform = m_pcts->pc_transform(cluster->get_scope_transform(cluster->get_default_scope()));
                    double cluster_t0 = cluster->get_cluster_t0();

                    // S1.3: project the 3D point into the PIXEL's (apa, face) frame so that
                    // central_t and central_ch are in the same coordinate system as the 2D pixel.
                    // Using the point's own face (test_wpid) was wrong for boundary-crossing tracks.
                    auto p_raw = transform->backward(pss_vec[idx].first, cluster_t0, face, apa);

                    double central_t = slope_x * p_raw.x() + offset_t;
                    double central_ch = 0;
                        
                    if (plane == WirePlaneLayer_t::kUlayer) {
                        central_ch = slope_yu * p_raw.y() + slope_zu * p_raw.z() + offset_u;
                    } else if (plane == WirePlaneLayer_t::kVlayer) {
                        central_ch = slope_yv * p_raw.y() + slope_zv * p_raw.z() + offset_v;
                    } else if (plane == WirePlaneLayer_t::kWlayer) {
                        central_ch = slope_yw * p_raw.y() + slope_zw * p_raw.z() + offset_w;
                    }
                        
                    double pitch = (plane == WirePlaneLayer_t::kUlayer) ? pitch_u :
                                    (plane == WirePlaneLayer_t::kVlayer) ? pitch_v : pitch_w;
                        
                    double factor = exp(-0.5 * (pow((central_t - time) * time_tick_width, 2) + pow((central_ch - wire) * pitch, 2)) / pow(div_sigma, 2));

                    // std::cout << plane << " " << time << " " << wire << " " << idx << " " << central_t << " " << central_ch << " " << factor << std::endl;

                    fac = factor;
                    // sum += factor;

                    auto [it, inserted] = map_tw_sum.try_emplace(std::make_pair(time, wire), factor);
                    if (!inserted) {
                        it->second += factor;
                    }

                }


                
                // Normalize weights
                for (auto& [coord_idx, fac] : coord_idx_fac) {
                    double sum = map_tw_sum[std::make_pair(std::get<0>(coord_idx), std::get<1>(coord_idx))];
                    fac /= sum;
                    // std::cout << plane << " " << std::get<0>(coord_idx) << " " << std::get<1>(coord_idx) << " " << fac << " " << sum << std::endl;
                }
            }
        }
    }
    

    // Main fitting loop using Eigen
    Eigen::VectorXd pos_3D(3 * pss_vec.size());

    // doc pdvd/111: side record for the WCT_TRAJ_ASSOC_DEBUG trace (empty and untouched when unset).
    const bool assoc_dbg = traj_assoc_debug();
    std::vector<TrajAssocPoint> assoc_pts;
    static long assoc_call = 0;
    long assoc_this_call = 0;
    if (assoc_dbg) {
        assoc_pts.resize(pss_vec.size());
        assoc_this_call = ++assoc_call;
    }

    // §4.1: per-cluster transform cache — pc_transform() is constant for a given cluster
    IPCTransform::pointer fit_xform;
    Facade::Cluster* fit_xform_cluster = nullptr;
    double fit_xform_t0 = 0.0;

    for (size_t i = 0; i < pss_vec.size(); i++) {
        // Get 2D associations for this 3D point — §4.7: use .at() to expose index mismatch
        const auto& point_info = m_3d_to_2d.at(i);

        auto segment = pss_vec.at(i).second;
        auto cluster = segment->cluster();
        if (cluster != fit_xform_cluster) {
            fit_xform = m_pcts->pc_transform(cluster->get_scope_transform(cluster->get_default_scope()));
            fit_xform_t0 = cluster->get_cluster_t0();
            fit_xform_cluster = cluster;
        }
        const auto& transform = fit_xform;
        double cluster_t0 = fit_xform_t0;

        auto plane_data_u = point_info.get_plane_data(WirePlaneLayer_t::kUlayer);
        auto plane_data_v = point_info.get_plane_data(WirePlaneLayer_t::kVlayer);
        auto plane_data_w = point_info.get_plane_data(WirePlaneLayer_t::kWlayer);
        
        int n_2D_u = 2 * plane_data_u.associated_2d_points.size();
        int n_2D_v = 2 * plane_data_v.associated_2d_points.size();
        int n_2D_w = 2 * plane_data_w.associated_2d_points.size();

        // std::cout << i << " " << n_2D_u << " " << n_2D_v << " " << n_2D_w << std::endl;
        
        Eigen::VectorXd temp_pos_3D(3), data_u_2D(n_2D_u), data_v_2D(n_2D_v), data_w_2D(n_2D_w);
        Eigen::VectorXd temp_pos_3D_init(3);
        Eigen::SparseMatrix<double> RU(n_2D_u, 3);
        Eigen::SparseMatrix<double> RV(n_2D_v, 3);
        Eigen::SparseMatrix<double> RW(n_2D_w, 3);
        
        auto test_wpid = m_dv->contained_by(pss_vec[i].first);
        // Initialization with its raw position.  A point outside every
        // detector volume gives apa()/face() == -1 and backward() is then
        // m_trigger_offsets.at(-1) -> std::out_of_range (the class-C abort,
        // doc pr/11 sec 6.3).  Cannot `continue` here: pos_3D rows are
        // indexed by i and a skipped row would stay uninitialized.  Use the
        // corrected point as its own raw seed instead -- such a point has no
        // 2D associations, so the solve keeps (regularizes around) the seed.
        WireCell::Point p_raw = pss_vec[i].first;
        if (test_wpid.apa() != -1 && test_wpid.face() != -1) {
            p_raw = transform->backward(pss_vec[i].first, cluster_t0, test_wpid.face(), test_wpid.apa());
        }

        temp_pos_3D_init(0) = p_raw.x();
        temp_pos_3D_init(1) = p_raw.y();
        temp_pos_3D_init(2) = p_raw.z();

        // Initialize data vectors
        data_u_2D.setZero();
        data_v_2D.setZero();
        data_w_2D.setZero();
        
        // §4.2: last-value cache for U-plane wpid → offsets/slopes; updated only when (apa,face) changes
        int u_cached_apa = -1, u_cached_face = -1;
        auto u_offset_it = wpid_offsets.cend();
        auto u_slope_it  = wpid_slopes.cend();

        // Fill U plane data
        int index = 0;
        for (auto it = plane_data_u.associated_2d_points.begin(); it != plane_data_u.associated_2d_points.end(); it++) {
            
            // Get charge measurement
            CoordReadout charge_key(it->apa, it->time, it->channel);
            double charge = m_params.default_charge_th, charge_err = m_params.default_charge_err; // Default values

            auto charge_it = m_charge_data.find(charge_key);
            if (charge_it != m_charge_data.end()) {
                charge = charge_it->second.charge;
                charge_err = charge_it->second.charge_err;
            }

            if (charge < m_params.default_charge_th) {
                charge = m_params.default_charge_th;
                charge_err = m_params.default_charge_err;
            }

            // Get division factor
            double div_factor = 1.0;
            auto apa_face_key = std::make_pair(it->apa, it->face);
            auto div_key = std::make_tuple(it->time, it->wire, (int)i);
            auto div_it1 = map_Udiv_fac.find(apa_face_key);
            if (div_it1 != map_Udiv_fac.end()) { 
                auto div_it2 = div_it1->second.find(div_key);
                if (div_it2 != div_it1->second.end()) {
                    div_factor = div_it2->second; 
                }
            }
  
            double scaling = (charge / charge_err) * div_factor;
            
            // Apply quality factor (simplified version)
            if (plane_data_u.quantity < m_params.scaling_quality_th) {
                if (plane_data_u.quantity != 0) {
                    scaling *= pow(plane_data_u.quantity / m_params.scaling_quality_th, 1);
                } else {
                    scaling *= m_params.scaling_ratio;
                }
            }

            // doc pr/49: foreign-ghost cells keep their measurement at reduced weight.
            if (!plane_data_u.deweighted_2d_points.empty() && plane_data_u.deweighted_2d_points.count(*it)) {
                scaling *= m_params.fit_blob_coverage_weight;
            }

            if (it->apa != u_cached_apa || it->face != u_cached_face) {
                WirePlaneId wpid(kAllLayers, it->face, it->apa);
                u_offset_it = wpid_offsets.find(wpid);
                u_slope_it  = wpid_slopes.find(wpid);
                u_cached_apa  = it->apa;
                u_cached_face = it->face;
            }
            // S1.15: guard against unknown wpid
            if (u_offset_it == wpid_offsets.end() || u_slope_it == wpid_slopes.end()) { index++; continue; }

            auto offset_t = std::get<0>(u_offset_it->second);
            auto offset_u = std::get<1>(u_offset_it->second);
            auto slope_x = std::get<0>(u_slope_it->second);
            auto slope_yu = std::get<1>(u_slope_it->second).first;
            auto slope_zu = std::get<1>(u_slope_it->second).second;
               
            // doc pdvd/101: fit_weight_pow (see fit_point, U plane).
            if (m_params.fit_weight_pow != 2.0) scaling = std::pow(std::abs(scaling), 0.5 * m_params.fit_weight_pow);

            if (assoc_dbg) {
                assoc_pts[i].cells.push_back({0, it->apa, it->face, it->wire, it->time,
                                              charge, charge_err, div_factor, scaling});
            }
            if (scaling != 0) {
                data_u_2D(2 * index) = scaling * (it->wire - offset_u);
                data_u_2D(2 * index + 1) = scaling * (it->time - offset_t);
                
                RU.insert(2 * index, 1) = scaling * slope_yu;     // Y --> U
                RU.insert(2 * index, 2) = scaling * slope_zu;     // Z --> U
                RU.insert(2 * index + 1, 0) = scaling * slope_x;  // X --> T
            }
            // std::cout << index << " U " << n_2D_u << std::endl;
            index++;
        }
        
        // §4.2: last-value cache for V-plane wpid → offsets/slopes
        int v_cached_apa = -1, v_cached_face = -1;
        auto v_offset_it = wpid_offsets.cend();
        auto v_slope_it  = wpid_slopes.cend();

        // std::cout << "Fill V " << std::endl;
        // Fill V plane data (similar to U)
        index = 0;
        for (auto it = plane_data_v.associated_2d_points.begin(); it != plane_data_v.associated_2d_points.end(); it++) {
            
            // Get charge measurement
            CoordReadout charge_key(it->apa, it->time, it->channel);
            double charge = m_params.default_charge_th, charge_err = m_params.default_charge_err; // Default values

            auto charge_it = m_charge_data.find(charge_key);
            if (charge_it != m_charge_data.end()) {
                charge = charge_it->second.charge;
                charge_err = charge_it->second.charge_err;
            }

            if (charge < m_params.default_charge_th) {
                charge = m_params.default_charge_th;
                charge_err = m_params.default_charge_err;
            }

            // Get division factor
            double div_factor = 1.0;
            auto apa_face_key = std::make_pair(it->apa, it->face);
            auto div_key = std::make_tuple(it->time, it->wire, (int)i);
            auto div_it1 = map_Vdiv_fac.find(apa_face_key);
            if (div_it1 != map_Vdiv_fac.end()) { 
                auto div_it2 = div_it1->second.find(div_key);
                if (div_it2 != div_it1->second.end()) {
                    div_factor = div_it2->second; 
                }
            }
  
            double scaling = (charge / charge_err) * div_factor;
            
            // Apply quality factor (simplified version)
            if (plane_data_v.quantity < m_params.scaling_quality_th) {
                if (plane_data_v.quantity != 0) {
                    scaling *= pow(plane_data_v.quantity / m_params.scaling_quality_th, 1);
                } else {
                    scaling *= m_params.scaling_ratio;
                }
            }

            // doc pr/49: foreign-ghost cells keep their measurement at reduced weight.
            if (!plane_data_v.deweighted_2d_points.empty() && plane_data_v.deweighted_2d_points.count(*it)) {
                scaling *= m_params.fit_blob_coverage_weight;
            }

            if (it->apa != v_cached_apa || it->face != v_cached_face) {
                WirePlaneId wpid(kAllLayers, it->face, it->apa);
                v_offset_it = wpid_offsets.find(wpid);
                v_slope_it  = wpid_slopes.find(wpid);
                v_cached_apa  = it->apa;
                v_cached_face = it->face;
            }
            // S1.15: guard against unknown wpid
            if (v_offset_it == wpid_offsets.end() || v_slope_it == wpid_slopes.end()) { index++; continue; }

            auto offset_t = std::get<0>(v_offset_it->second);
            auto offset_v = std::get<2>(v_offset_it->second);
            auto slope_x = std::get<0>(v_slope_it->second);
            auto slope_yv = std::get<2>(v_slope_it->second).first;
            auto slope_zv = std::get<2>(v_slope_it->second).second;
            
            // std::cout << "Test: " << std::endl;
            // doc pdvd/101: fit_weight_pow (see fit_point, U plane).
            if (m_params.fit_weight_pow != 2.0) scaling = std::pow(std::abs(scaling), 0.5 * m_params.fit_weight_pow);

            if (assoc_dbg) {
                assoc_pts[i].cells.push_back({1, it->apa, it->face, it->wire, it->time,
                                              charge, charge_err, div_factor, scaling});
            }
            if (scaling != 0) {
                data_v_2D(2 * index) = scaling * (it->wire - offset_v);
                data_v_2D(2 * index + 1) = scaling * (it->time - offset_t);
                
                RV.insert(2 * index, 1) = scaling * slope_yv;     // Y --> V
                RV.insert(2 * index, 2) = scaling * slope_zv;     // Z --> V
                RV.insert(2 * index + 1, 0) = scaling * slope_x;  // X --> T
            }
            // std::cout << index << " V " << n_2D_v << std::endl;

            index++;
        }
        
        // §4.2: last-value cache for W-plane wpid → offsets/slopes
        int w_cached_apa = -1, w_cached_face = -1;
        auto w_offset_it = wpid_offsets.cend();
        auto w_slope_it  = wpid_slopes.cend();

        // std::cout << "Fill W " << std::endl;

        // Fill W plane data (similar to U and V)
        index = 0;
        for (auto it = plane_data_w.associated_2d_points.begin(); it != plane_data_w.associated_2d_points.end(); it++) {
            
            // Get charge measurement
            CoordReadout charge_key(it->apa, it->time, it->channel);
            double charge = m_params.default_charge_th, charge_err = m_params.default_charge_err; // Default values

            auto charge_it = m_charge_data.find(charge_key);
            if (charge_it != m_charge_data.end()) {
                charge = charge_it->second.charge;
                charge_err = charge_it->second.charge_err;
            }

            if (charge < m_params.default_charge_th) {
                charge = m_params.default_charge_th;
                charge_err = m_params.default_charge_err;
            }

            // Get division factor
            double div_factor = 1.0;
            auto apa_face_key = std::make_pair(it->apa, it->face);
            auto div_key = std::make_tuple(it->time, it->wire, (int)i);
            auto div_it1 = map_Wdiv_fac.find(apa_face_key);
            if (div_it1 != map_Wdiv_fac.end()) { 
                auto div_it2 = div_it1->second.find(div_key);
                if (div_it2 != div_it1->second.end()) {
                    div_factor = div_it2->second; 
                }
            }
  
            double scaling = (charge / charge_err) * div_factor;
            
            // Apply quality factor (simplified version)
            if (plane_data_w.quantity < m_params.scaling_quality_th) {
                if (plane_data_w.quantity != 0) {
                    scaling *= pow(plane_data_w.quantity / m_params.scaling_quality_th, 1);
                } else {
                    scaling *= m_params.scaling_ratio;
                }
            }

            // doc pr/49: foreign-ghost cells keep their measurement at reduced weight.
            if (!plane_data_w.deweighted_2d_points.empty() && plane_data_w.deweighted_2d_points.count(*it)) {
                scaling *= m_params.fit_blob_coverage_weight;
            }

            if (it->apa != w_cached_apa || it->face != w_cached_face) {
                WirePlaneId wpid(kAllLayers, it->face, it->apa);
                w_offset_it = wpid_offsets.find(wpid);
                w_slope_it  = wpid_slopes.find(wpid);
                w_cached_apa  = it->apa;
                w_cached_face = it->face;
            }
            // S1.15: guard against unknown wpid
            if (w_offset_it == wpid_offsets.end() || w_slope_it == wpid_slopes.end()) { index++; continue; }

            auto offset_t = std::get<0>(w_offset_it->second);
            auto offset_w = std::get<3>(w_offset_it->second);
            auto slope_x = std::get<0>(w_slope_it->second);
            auto slope_yw = std::get<3>(w_slope_it->second).first;
            auto slope_zw = std::get<3>(w_slope_it->second).second;
            
            // doc pdvd/101: fit_weight_pow (see fit_point, U plane).
            if (m_params.fit_weight_pow != 2.0) scaling = std::pow(std::abs(scaling), 0.5 * m_params.fit_weight_pow);

            if (assoc_dbg) {
                assoc_pts[i].cells.push_back({2, it->apa, it->face, it->wire, it->time,
                                              charge, charge_err, div_factor, scaling});
            }
            if (scaling != 0) {
                data_w_2D(2 * index) = scaling * (it->wire - offset_w);
                data_w_2D(2 * index + 1) = scaling * (it->time - offset_t);
                
                RW.insert(2 * index, 1) = scaling * slope_yw;     // Y --> W
                RW.insert(2 * index, 2) = scaling * slope_zw;     // Z --> W
                RW.insert(2 * index + 1, 0) = scaling * slope_x;  // X --> T
            }
            // std::cout << index << " W " << n_2D_w << std::endl;

            index++;
        }
        
        // Solve the least squares problem
        Eigen::SparseMatrix<double> RUT = RU.transpose();
        Eigen::SparseMatrix<double> RVT = RV.transpose();
        Eigen::SparseMatrix<double> RWT = RW.transpose();
        
        Eigen::BiCGSTAB<Eigen::SparseMatrix<double>> solver;
        Eigen::VectorXd b = RUT * data_u_2D + RVT * data_v_2D + RWT * data_w_2D;
        Eigen::SparseMatrix<double> A = RUT * RU + RVT * RV + RWT * RW;

        det_dump("traj_multi", A, b, temp_pos_3D_init);
        // pr_ml doc 87b (spd_solver > 0): CG + IncompleteCholesky first; if it fails, the
        // legacy BiCGSTAB solve below runs unchanged.  Off: spd_done stays false.
        bool spd_done = false;
        if (m_params.spd_solver > 0) {
            Eigen::VectorXd xs; long si = 0; double se = 0;
            if (spd_cg_ic_solve(A, b, temp_pos_3D_init, m_params.spd_solver_tol, xs, si, se)) {
                temp_pos_3D = xs; spd_done = true;
            }
        }
        if (!spd_done) {
            solver.compute(A);
            temp_pos_3D = solver.solveWithGuess(b, temp_pos_3D_init);
        }

        // Store result or use initial position if solver failed
        // these are raw positions ...
        if (!spd_done && std::isnan(solver.error())) {
            pos_3D(3 * i) = temp_pos_3D_init(0);
            pos_3D(3 * i + 1) = temp_pos_3D_init(1);
            pos_3D(3 * i + 2) = temp_pos_3D_init(2);
        } else {
            pos_3D(3 * i) = temp_pos_3D(0);
            pos_3D(3 * i + 1) = temp_pos_3D(1);
            pos_3D(3 * i + 2) = temp_pos_3D(2);
        }

        // doc pdvd/111: leave-one-plane-out solves of the same normal equations, on the side.
        if (assoc_dbg) {
            auto& ap = assoc_pts[i];
            ap.nan = !spd_done && std::isnan(solver.error());   // pr_ml doc 87b: no BiCGSTAB ran when spd_done
            ap.quantity[0] = plane_data_u.quantity;
            ap.quantity[1] = plane_data_v.quantity;
            ap.quantity[2] = plane_data_w.quantity;
            if (test_wpid.apa() != -1 && test_wpid.face() != -1) {
                ap.apa = test_wpid.apa();
                ap.face = test_wpid.face();
            }
            const Eigen::SparseMatrix<double> AU = RUT * RU, AV = RVT * RV, AW = RWT * RW;
            const Eigen::VectorXd bU = RUT * data_u_2D, bV = RVT * data_v_2D, bW = RWT * data_w_2D;
            const Eigen::SparseMatrix<double> Al[3] = {AV + AW, AU + AW, AU + AV};
            const Eigen::VectorXd bl[3] = {bV + bW, bU + bW, bU + bV};
            auto to_corr = [&](const Eigen::Vector3d& r) {
                WireCell::Point praw(r(0), r(1), r(2));
                if (ap.apa == -1) return praw;
                return transform->forward(praw, cluster_t0, ap.face, ap.apa);
            };
            ap.init = pss_vec[i].first;
            ap.sol = to_corr(Eigen::Vector3d(pos_3D(3 * i), pos_3D(3 * i + 1), pos_3D(3 * i + 2)));
            for (int k = 0; k != 3; ++k) {
                const Eigen::Matrix3d Ad(Al[k]);
                Eigen::Vector3d r = Ad.colPivHouseholderQr().solve(bl[k]);
                // a plane pair without a time row (or rank < 3) leaves an undetermined direction;
                // report the init coordinate there rather than an arbitrary null-space value
                if (Ad.colPivHouseholderQr().rank() < 3 || !r.allFinite()) r = temp_pos_3D_init;
                ap.loo[k] = to_corr(r);
            }
        }
        // std::cout << "Track Fitting: " << i << " " << temp_pos_3D(0) << " " << temp_pos_3D(1) << " " << temp_pos_3D(2) << " " << temp_pos_3D_init(0) << " " << temp_pos_3D_init(1) << " " << temp_pos_3D_init(2) << std::endl;
    }
    
    // Clear and rebuild fine tracking path
    fine_tracking_path.clear();
    pu.clear();
    pv.clear();
    pw.clear();
    pt.clear();
    paf.clear();
    
    std::vector<std::pair<WireCell::Point, std::shared_ptr<PR::Segment>>> temp_fine_tracking_path;
    std::vector<std::pair<int, int> > saved_paf;
    int skip_count = 0;
    std::vector<size_t> assoc_fine_i;   // doc pdvd/111 trace: pss_vec index of each kept point
    
    // §4.1: per-cluster transform cache for the post-solve path-building pass
    IPCTransform::pointer path_xform;
    Facade::Cluster* path_xform_cluster = nullptr;
    double path_xform_t0 = 0.0;

    for (size_t i = 0; i < pss_vec.size(); i++) {
        WireCell::Point p_raw(pos_3D(3 * i), pos_3D(3 * i + 1), pos_3D(3 * i + 2));
        auto segment = pss_vec.at(i).second;
        auto cluster = segment->cluster();
        if (cluster != path_xform_cluster) {
            path_xform = m_pcts->pc_transform(cluster->get_scope_transform(cluster->get_default_scope()));
            path_xform_t0 = cluster->get_cluster_t0();
            path_xform_cluster = cluster;
        }
        const auto& transform = path_xform;
        double cluster_t0 = path_xform_t0;
        auto test_wpid = m_dv->contained_by(pss_vec[i].first);
        // Point outside every detector volume: forward() would be
        // .at(-1) -> std::out_of_range (class-C, doc pr/11 sec 6.3).  Skip
        // the point, mirroring the do_single_tracking 2nd-pass guard at the
        // organize_ps_path consumer (:8533); the three output vectors below
        // are appended together so skipping keeps them consistent.
        if (test_wpid.apa() == -1 || test_wpid.face() == -1) continue;

        auto p = transform->forward(p_raw, cluster_t0, test_wpid.face(), test_wpid.apa());
        auto apa_face = std::make_pair(test_wpid.apa(), test_wpid.face());
        // all corrected points ...
        // Single-track path: form_map compacted ptss to the surviving points
        // (`ptss = saved_pts`, :3397), so the loop position IS the m_3d_to_2d key
        // and index == i here -- unchanged by the T3 fix.
        bool flag_skip =  skip_trajectory_point(p, apa_face, i, i, pss_vec, fine_tracking_path);

        // std::cout << "Skip: " << i << " " << flag_skip << std::endl;
        // Protection against too many consecutive skips
        if (flag_skip) {
            skip_count++;
            if (skip_count <= 3) {
                if (assoc_dbg) assoc_pts[i].skip = true;
                continue;
            } else {
                skip_count = 0;
            }
        }

        // now all corrected points ... 
        if (assoc_dbg) {
            assoc_pts[i].kept = true;
            assoc_fine_i.push_back(i);
        }
        temp_fine_tracking_path.push_back(pss_vec[i]);
        fine_tracking_path.push_back(std::make_pair(p, segment));
        saved_paf.push_back(std::make_pair(test_wpid.apa(), test_wpid.face()));
    }
    
    // Apply trajectory smoothing (simplified version of the area-based correction)
    for (size_t i = 0; i < fine_tracking_path.size(); i++) {
        bool flag_replace = false;
        
        // Check triangle area for smoothness (-1, +1 neighbors)
        if (i != 0 && i + 1 != fine_tracking_path.size()) {
            double a = sqrt(pow(fine_tracking_path[i-1].first.x() - fine_tracking_path[i].first.x(), 2) +
                          pow(fine_tracking_path[i-1].first.y() - fine_tracking_path[i].first.y(), 2) +
                          pow(fine_tracking_path[i-1].first.z() - fine_tracking_path[i].first.z(), 2));
            double b = sqrt(pow(fine_tracking_path[i+1].first.x() - fine_tracking_path[i].first.x(), 2) +
                          pow(fine_tracking_path[i+1].first.y() - fine_tracking_path[i].first.y(), 2) +
                          pow(fine_tracking_path[i+1].first.z() - fine_tracking_path[i].first.z(), 2));
            double c = sqrt(pow(fine_tracking_path[i-1].first.x() - fine_tracking_path[i+1].first.x(), 2) +
                          pow(fine_tracking_path[i-1].first.y() - fine_tracking_path[i+1].first.y(), 2) +
                          pow(fine_tracking_path[i-1].first.z() - fine_tracking_path[i+1].first.z(), 2));
            
            double s = (a + b + c) / 2.0;
            double area1 = sqrt(s * (s - a) * (s - b) * (s - c));
            
            // Compare with original point
            a = sqrt(pow(fine_tracking_path[i-1].first.x() - temp_fine_tracking_path[i].first.x(), 2) +
                    pow(fine_tracking_path[i-1].first.y() - temp_fine_tracking_path[i].first.y(), 2) +
                    pow(fine_tracking_path[i-1].first.z() - temp_fine_tracking_path[i].first.z(), 2));
            b = sqrt(pow(fine_tracking_path[i+1].first.x() - temp_fine_tracking_path[i].first.x(), 2) +
                    pow(fine_tracking_path[i+1].first.y() - temp_fine_tracking_path[i].first.y(), 2) +
                    pow(fine_tracking_path[i+1].first.z() - temp_fine_tracking_path[i].first.z(), 2));
            
            s = (a + b + c) / 2.0;
            double area2 = sqrt(s * (s - a) * (s - b) * (s - c));

            if (area1 > m_params.area_ratio1 * c && area1 > m_params.area_ratio2 * area2) {
                flag_replace = true;
            }
        }

        //-2, +1
        if ((!flag_replace) && i>=2 && i+1 != fine_tracking_path.size()){
            double a = sqrt(pow(fine_tracking_path.at(i-2).first.x() - fine_tracking_path.at(i).first.x(),2)
                    +pow(fine_tracking_path.at(i-2).first.y() - fine_tracking_path.at(i).first.y(),2)
                    +pow(fine_tracking_path.at(i-2).first.z() - fine_tracking_path.at(i).first.z(),2));
            double b = sqrt(pow(fine_tracking_path.at(i+1).first.x() - fine_tracking_path.at(i).first.x(),2)
                    +pow(fine_tracking_path.at(i+1).first.y() - fine_tracking_path.at(i).first.y(),2)
                    +pow(fine_tracking_path.at(i+1).first.z() - fine_tracking_path.at(i).first.z(),2));
            double c = sqrt(pow(fine_tracking_path.at(i-2).first.x() - fine_tracking_path.at(i+1).first.x(),2)
                    +pow(fine_tracking_path.at(i-2).first.y() - fine_tracking_path.at(i+1).first.y(),2)
                    +pow(fine_tracking_path.at(i-2).first.z() - fine_tracking_path.at(i+1).first.z(),2));
            double s = (a+b+c)/2.;
            double area1 = sqrt(s*(s-a)*(s-b)*(s-c));

            a = sqrt(pow(fine_tracking_path.at(i-2).first.x() - temp_fine_tracking_path.at(i).first.x(),2)
                +pow(fine_tracking_path.at(i-2).first.y() - temp_fine_tracking_path.at(i).first.y(),2)
                +pow(fine_tracking_path.at(i-2).first.z() - temp_fine_tracking_path.at(i).first.z(),2));
            b = sqrt(pow(fine_tracking_path.at(i+1).first.x() - temp_fine_tracking_path.at(i).first.x(),2)
                +pow(fine_tracking_path.at(i+1).first.y() - temp_fine_tracking_path.at(i).first.y(),2)
                +pow(fine_tracking_path.at(i+1).first.z() - temp_fine_tracking_path.at(i).first.z(),2));
            s = (a+b+c)/2.;
            double area2 = sqrt(s*(s-a)*(s-b)*(s-c));
            //std::cout << i << " B " << area1/c << " " << area2/c  << std::endl;
            if (area1 > m_params.area_ratio1 * c && area1 > m_params.area_ratio2 * area2) flag_replace = true;	
        }
        //-1, +2
        if ((!flag_replace) && i>0 && i+2<fine_tracking_path.size()){
            double a = sqrt(pow(fine_tracking_path.at(i-1).first.x() - fine_tracking_path.at(i).first.x(),2)
                    +pow(fine_tracking_path.at(i-1).first.y() - fine_tracking_path.at(i).first.y(),2)
                    +pow(fine_tracking_path.at(i-1).first.z() - fine_tracking_path.at(i).first.z(),2));
            double b = sqrt(pow(fine_tracking_path.at(i+2).first.x() - fine_tracking_path.at(i).first.x(),2)
                    +pow(fine_tracking_path.at(i+2).first.y() - fine_tracking_path.at(i).first.y(),2)
                    +pow(fine_tracking_path.at(i+2).first.z() - fine_tracking_path.at(i).first.z(),2));
            double c = sqrt(pow(fine_tracking_path.at(i-1).first.x() - fine_tracking_path.at(i+2).first.x(),2)
                    +pow(fine_tracking_path.at(i-1).first.y() - fine_tracking_path.at(i+2).first.y(),2)
                    +pow(fine_tracking_path.at(i-1).first.z() - fine_tracking_path.at(i+2).first.z(),2));
            double s = (a+b+c)/2.;
            double area1 = sqrt(s*(s-a)*(s-b)*(s-c));

            a = sqrt(pow(fine_tracking_path.at(i-1).first.x() - temp_fine_tracking_path.at(i).first.x(),2)
                +pow(fine_tracking_path.at(i-1).first.y() - temp_fine_tracking_path.at(i).first.y(),2)
                +pow(fine_tracking_path.at(i-1).first.z() - temp_fine_tracking_path.at(i).first.z(),2));
            b = sqrt(pow(fine_tracking_path.at(i+2).first.x() - temp_fine_tracking_path.at(i).first.x(),2)
                +pow(fine_tracking_path.at(i+2).first.y() - temp_fine_tracking_path.at(i).first.y(),2)
                +pow(fine_tracking_path.at(i+2).first.z() - temp_fine_tracking_path.at(i).first.z(),2));
            s = (a+b+c)/2.;
            double area2 = sqrt(s*(s-a)*(s-b)*(s-c));

            //      std::cout << i << " C " << area1/c << " " << area2/c  << std::endl;
            
            if (area1 > m_params.area_ratio1 * c && area1 > m_params.area_ratio2 * area2) flag_replace = true;
        }
        
        
        if (flag_replace) {
            fine_tracking_path[i] = temp_fine_tracking_path[i];
        }
        if (assoc_dbg) assoc_pts[assoc_fine_i.at(i)].rev = flag_replace;

        // std::cout << i << " " << flag_replace << " " << std::endl;
    }

    if (assoc_dbg) {
        for (size_t k = 0; k != fine_tracking_path.size(); ++k) assoc_pts[assoc_fine_i.at(k)].fin = fine_tracking_path[k].first;
        auto xyz = [](std::ostream& os, const WireCell::Point& q, bool valid) {
            if (valid) os << " " << q.x() / units::cm << " " << q.y() / units::cm << " " << q.z() / units::cm;
            else os << " nan nan nan";
        };
        for (size_t i = 0; i != pss_vec.size(); ++i) {
            const auto& ap = assoc_pts[i];
            auto cluster = pss_vec[i].second->cluster();
            const int ident = cluster ? cluster->ident() : -1;
            std::ostringstream os;
            os << std::setprecision(7) << "TRAJASSOC " << m_path_debug_tag << " " << charge_div_method << " "
               << assoc_this_call << " " << i << " " << ident << " " << ap.apa << " " << ap.face << " "
               << ap.kept << " " << ap.skip << " " << ap.rev << " " << ap.nan;
            xyz(os, ap.init, true);
            xyz(os, ap.sol, true);
            xyz(os, ap.fin, ap.kept);
            for (int k = 0; k != 3; ++k) xyz(os, ap.loo[k], true);
            // per-plane association summary; wsol/tsol use the point's own (apa, face) geometry
            double wsol[3] = {std::nan(""), std::nan(""), std::nan("")};
            double tsol = std::nan("");
            if (ap.apa != -1) {
                WirePlaneId wpid(kAllLayers, ap.face, ap.apa);
                auto oit = wpid_offsets.find(wpid);
                auto sit = wpid_slopes.find(wpid);
                if (oit != wpid_offsets.end() && sit != wpid_slopes.end()) {
                    const auto transform = m_pcts->pc_transform(cluster->get_scope_transform(cluster->get_default_scope()));
                    const auto r = transform->backward(ap.sol, cluster->get_cluster_t0(), ap.face, ap.apa);
                    tsol = std::get<0>(oit->second) + std::get<0>(sit->second) * r.x();
                    wsol[0] = std::get<1>(oit->second) + std::get<1>(sit->second).first * r.y() + std::get<1>(sit->second).second * r.z();
                    wsol[1] = std::get<2>(oit->second) + std::get<2>(sit->second).first * r.y() + std::get<2>(sit->second).second * r.z();
                    wsol[2] = std::get<3>(oit->second) + std::get<3>(sit->second).first * r.y() + std::get<3>(sit->second).second * r.z();
                }
            }
            for (int pl = 0; pl != 3; ++pl) {
                int n = 0;
                double sq = 0, sw = 0, swx = 0, swt = 0;
                for (const auto& c : ap.cells) {
                    if (c.plane != pl) continue;
                    ++n;
                    sq += c.q;
                    const double w2 = c.scaling * c.scaling;
                    sw += w2; swx += w2 * c.wire; swt += w2 * c.time;
                }
                os << " " << n << " " << sq << " " << (sw > 0 ? swx / sw : std::nan("")) << " "
                   << (sw > 0 ? swt / sw : std::nan("")) << " " << wsol[pl] << " " << ap.quantity[pl];
            }
            os << " " << tsol;
            std::cout << os.str() << std::endl;
            if (traj_assoc_cells_for(ident)) {
                for (const auto& c : ap.cells) {
                    std::cout << "TRAJCELL " << m_path_debug_tag << " " << charge_div_method << " " << assoc_this_call
                              << " " << i << " " << c.plane << " " << c.apa << " " << c.face << " " << c.wire << " "
                              << c.time << " " << c.q << " " << c.qerr << " " << c.div << " " << c.scaling << std::endl;
                }
            }
        }
    }
    
    // Generate 2D projections
    pu.clear();
    pv.clear();
    pw.clear();
    pt.clear();
    paf.clear();
    for (size_t i = 0; i < fine_tracking_path.size(); i++) {
        WireCell::Point p = fine_tracking_path[i].first;
        auto segment = fine_tracking_path[i].second;
        auto cluster = segment->cluster();
        const auto transform = m_pcts->pc_transform(cluster->get_scope_transform(cluster->get_default_scope()));
        double cluster_t0 = cluster->get_cluster_t0();

        int apa = saved_paf.at(i).first;
        int face = saved_paf.at(i).second;

        auto p_raw = transform->backward(p, cluster_t0, face, apa);
        WirePlaneId wpid(kAllLayers, face, apa);
        auto offset_it = wpid_offsets.find(wpid);
        auto slope_it = wpid_slopes.find(wpid);
        // Every sibling of this lookup checks the find (e.g. :6081, :6437,
        // :7184); this one dereferenced end() on a miss -- undefined behavior,
        // worse than the crash it sits behind.  A miss for a valid (apa,face)
        // means missing geometry: WARN and skip; the resulting size mismatch
        // vs fine_tracking_path is then caught by do_single_tracking's
        // (now non-fatal) consistency check, which drops the segment's fit.
        if (offset_it == wpid_offsets.end() || slope_it == wpid_slopes.end()) {
            SPDLOG_LOGGER_WARN(s_log, "trajectory_fit: no wpid offsets/slopes for apa={} face={}; skipping projection for path point {}", apa, face, i);
            continue;
        }

        auto offset_t = std::get<0>(offset_it->second);
        auto offset_u = std::get<1>(offset_it->second);
        auto offset_v = std::get<2>(offset_it->second);
        auto offset_w = std::get<3>(offset_it->second);
        auto slope_x = std::get<0>(slope_it->second);
        auto slope_yu = std::get<1>(slope_it->second).first;
        auto slope_zu = std::get<1>(slope_it->second).second;
        auto slope_yv = std::get<2>(slope_it->second).first;
        auto slope_zv = std::get<2>(slope_it->second).second;
        auto slope_yw = std::get<3>(slope_it->second).first;
        auto slope_zw = std::get<3>(slope_it->second).second;

        pu.push_back(offset_u + (slope_yu * p_raw.y() + slope_zu * p_raw.z()));
        pv.push_back(offset_v + (slope_yv * p_raw.y() + slope_zv * p_raw.z()));
        pw.push_back(offset_w + (slope_yw * p_raw.y() + slope_zw * p_raw.z()));
        pt.push_back(offset_t + slope_x * p_raw.x());
        paf.push_back(std::make_pair(apa, face));

    }

        // std::cout << m_params.DL << std::endl;

    
    // Update the input vector with the fitted results
    pss_vec = fine_tracking_path;
}

std::vector<WireCell::Point> TrackFitting::examine_segment_trajectory(std::shared_ptr<PR::Segment> segment, std::vector<WireCell::Point>& final_ps_vec, std::vector<WireCell::Point>& init_ps_vec, const std::vector<int>& init_indices){
    // Create local trajectory data structures
    std::vector<std::pair<WireCell::Point, std::shared_ptr<PR::Segment>>> pss_vec;
    std::vector<std::pair<WireCell::Point, std::shared_ptr<PR::Segment>>> fine_tracking_path;
    std::vector<std::pair<WireCell::Point, std::shared_ptr<PR::Segment>>> temp_fine_tracking_path;
    std::vector<std::pair<int, int>> saved_paf;
    
    // Initialize pss_vec from input vectors
    if (final_ps_vec.size() != init_ps_vec.size()) {
        return std::vector<WireCell::Point>(); // Return empty if sizes don't match
    }
    
    // doc pr/28 T1/T2: pss_vec is skip_trajectory_point's COMPARISON path and must
    // hold the PRE-fit points -- the prototype passes init_ps_vec here
    // (multi_track_fitting.h:429) while p carries the fitted point.  Filling it
    // from final_ps_vec made p and pss_vec[i] the same point, so the charge ratio
    // was identically 3/3 with ratio_1 == 1 and the whole charge veto (and its
    // `p = ps_point` revert) was unreachable; the fold-back comparison angle1 was
    // likewise measured on the fitted rather than the initial path.  The
    // do_single_tracking caller (:4521) always passed pre-fit points and was right.
    for (size_t i = 0; i < final_ps_vec.size(); i++) {
        // std::cout << i << " " << final_ps_vec[i].x() << " " << final_ps_vec[i].y() << " " << final_ps_vec[i].z() << " : " << init_ps_vec[i].x() << " " << init_ps_vec[i].y() << " " << init_ps_vec[i].z() << std::endl;

        pss_vec.push_back(std::make_pair(init_ps_vec[i], segment));
    }

    // First pass: apply skip_trajectory_point logic
    int skip_count = 0;
    size_t n_reverted = 0, n_index_mismatch = 0;   // liveness (doc pr/28 T1/T3)
    if (m_examine_record) m_examine_put_back.assign(pss_vec.size(), 0);   // pr_ml doc 110
    for (size_t i = 0; i < pss_vec.size(); i++) {
        WireCell::Point p = final_ps_vec[i];

        // Get APA and face information from the COMPARISON point, mirroring the
        // single-track caller (:4510).  This is also what makes the face-crossing
        // guard at the top of skip_trajectory_point meaningful: it exists to catch
        // the fit having moved p out of the reference point's face.
        auto test_wpid = m_dv->contained_by(pss_vec[i].first);
        auto apa_face = std::make_pair(test_wpid.apa(), test_wpid.face());

        // Apply skip trajectory point check.  init_indices[i] is the GLOBAL
        // m_3d_to_2d key (T3); the loop position i is not.
        bool flag_skip = skip_trajectory_point(p, apa_face, i,
                                               i < init_indices.size() ? init_indices[i] : -1,
                                               pss_vec, fine_tracking_path);
        
        if (m_examine_record) m_examine_put_back[i] = (p - final_ps_vec[i]).magnitude() > 0;   // pr_ml doc 110: only the charge rule moves p
        // std::cout << "Skip Check: " << i << " " << flag_skip << std::endl;

        // Vertex points (first and last) should not be skipped
        if (i == 0 || i + 1 == final_ps_vec.size()) {
            flag_skip = false;
        }
        
        // Protection against too many consecutive skips
        if (flag_skip) {
            skip_count++;
            if (skip_count <= 3) {
                continue;
            } else {
                skip_count = 0;
            }
        }
        
        if (i < init_indices.size() && init_indices[i] != static_cast<int>(i)) ++n_index_mismatch;
        if ((p - final_ps_vec[i]).magnitude() > 0) ++n_reverted;

        // Store points for trajectory smoothing
        temp_fine_tracking_path.push_back(std::make_pair(init_ps_vec[i], segment));
        fine_tracking_path.push_back(std::make_pair(p, segment));
        saved_paf.push_back(std::make_pair(test_wpid.apa(), test_wpid.face()));
    }

    SPDLOG_LOGGER_TRACE(s_log,
                        "examine_segment_trajectory: segment {} -- {} point(s) in, {} kept, "
                        "{} charge-reverted, {} with a global index != loop position",
                        segment->get_graph_index(), final_ps_vec.size(),
                        fine_tracking_path.size(), n_reverted, n_index_mismatch);


    // Second pass: Apply trajectory smoothing (area-based correction)
    for (size_t i = 0; i < fine_tracking_path.size(); i++) {
        bool flag_replace = false;
        
        // Check triangle area for smoothness (-1, +1 neighbors)
        if (i != 0 && i + 1 != fine_tracking_path.size()) {
            double a = sqrt(pow(fine_tracking_path[i-1].first.x() - fine_tracking_path[i].first.x(), 2) +
                          pow(fine_tracking_path[i-1].first.y() - fine_tracking_path[i].first.y(), 2) +
                          pow(fine_tracking_path[i-1].first.z() - fine_tracking_path[i].first.z(), 2));
            double b = sqrt(pow(fine_tracking_path[i+1].first.x() - fine_tracking_path[i].first.x(), 2) +
                          pow(fine_tracking_path[i+1].first.y() - fine_tracking_path[i].first.y(), 2) +
                          pow(fine_tracking_path[i+1].first.z() - fine_tracking_path[i].first.z(), 2));
            double c = sqrt(pow(fine_tracking_path[i-1].first.x() - fine_tracking_path[i+1].first.x(), 2) +
                          pow(fine_tracking_path[i-1].first.y() - fine_tracking_path[i+1].first.y(), 2) +
                          pow(fine_tracking_path[i-1].first.z() - fine_tracking_path[i+1].first.z(), 2));
            
            double s = (a + b + c) / 2.0;
            double area1 = sqrt(s * (s - a) * (s - b) * (s - c));
            
            // Compare with original point
            a = sqrt(pow(fine_tracking_path[i-1].first.x() - temp_fine_tracking_path[i].first.x(), 2) +
                    pow(fine_tracking_path[i-1].first.y() - temp_fine_tracking_path[i].first.y(), 2) +
                    pow(fine_tracking_path[i-1].first.z() - temp_fine_tracking_path[i].first.z(), 2));
            b = sqrt(pow(fine_tracking_path[i+1].first.x() - temp_fine_tracking_path[i].first.x(), 2) +
                    pow(fine_tracking_path[i+1].first.y() - temp_fine_tracking_path[i].first.y(), 2) +
                    pow(fine_tracking_path[i+1].first.z() - temp_fine_tracking_path[i].first.z(), 2));
            
            s = (a + b + c) / 2.0;
            double area2 = sqrt(s * (s - a) * (s - b) * (s - c));

            if (area1 > m_params.area_ratio1 * c && area1 > m_params.area_ratio2 * area2) {
                flag_replace = true;
            }
        }

        // -2, +1 neighbor check
        if ((!flag_replace) && i >= 2 && i + 1 != fine_tracking_path.size()) {
            double a = sqrt(pow(fine_tracking_path[i-2].first.x() - fine_tracking_path[i].first.x(), 2) +
                          pow(fine_tracking_path[i-2].first.y() - fine_tracking_path[i].first.y(), 2) +
                          pow(fine_tracking_path[i-2].first.z() - fine_tracking_path[i].first.z(), 2));
            double b = sqrt(pow(fine_tracking_path[i+1].first.x() - fine_tracking_path[i].first.x(), 2) +
                          pow(fine_tracking_path[i+1].first.y() - fine_tracking_path[i].first.y(), 2) +
                          pow(fine_tracking_path[i+1].first.z() - fine_tracking_path[i].first.z(), 2));
            double c = sqrt(pow(fine_tracking_path[i-2].first.x() - fine_tracking_path[i+1].first.x(), 2) +
                          pow(fine_tracking_path[i-2].first.y() - fine_tracking_path[i+1].first.y(), 2) +
                          pow(fine_tracking_path[i-2].first.z() - fine_tracking_path[i+1].first.z(), 2));
            double s = (a + b + c) / 2.0;
            double area1 = sqrt(s * (s - a) * (s - b) * (s - c));

            a = sqrt(pow(fine_tracking_path[i-2].first.x() - temp_fine_tracking_path[i].first.x(), 2) +
                    pow(fine_tracking_path[i-2].first.y() - temp_fine_tracking_path[i].first.y(), 2) +
                    pow(fine_tracking_path[i-2].first.z() - temp_fine_tracking_path[i].first.z(), 2));
            b = sqrt(pow(fine_tracking_path[i+1].first.x() - temp_fine_tracking_path[i].first.x(), 2) +
                    pow(fine_tracking_path[i+1].first.y() - temp_fine_tracking_path[i].first.y(), 2) +
                    pow(fine_tracking_path[i+1].first.z() - temp_fine_tracking_path[i].first.z(), 2));
            s = (a + b + c) / 2.0;
            double area2 = sqrt(s * (s - a) * (s - b) * (s - c));
            
            if (area1 > m_params.area_ratio1 * c && area1 > m_params.area_ratio2 * area2) {
                flag_replace = true;	
            }
        }
        
        // -1, +2 neighbor check
        if ((!flag_replace) && i > 0 && i + 2 < fine_tracking_path.size()) {
            double a = sqrt(pow(fine_tracking_path[i-1].first.x() - fine_tracking_path[i].first.x(), 2) +
                          pow(fine_tracking_path[i-1].first.y() - fine_tracking_path[i].first.y(), 2) +
                          pow(fine_tracking_path[i-1].first.z() - fine_tracking_path[i].first.z(), 2));
            double b = sqrt(pow(fine_tracking_path[i+2].first.x() - fine_tracking_path[i].first.x(), 2) +
                          pow(fine_tracking_path[i+2].first.y() - fine_tracking_path[i].first.y(), 2) +
                          pow(fine_tracking_path[i+2].first.z() - fine_tracking_path[i].first.z(), 2));
            double c = sqrt(pow(fine_tracking_path[i-1].first.x() - fine_tracking_path[i+2].first.x(), 2) +
                          pow(fine_tracking_path[i-1].first.y() - fine_tracking_path[i+2].first.y(), 2) +
                          pow(fine_tracking_path[i-1].first.z() - fine_tracking_path[i+2].first.z(), 2));
            double s = (a + b + c) / 2.0;
            double area1 = sqrt(s * (s - a) * (s - b) * (s - c));

            a = sqrt(pow(fine_tracking_path[i-1].first.x() - temp_fine_tracking_path[i].first.x(), 2) +
                    pow(fine_tracking_path[i-1].first.y() - temp_fine_tracking_path[i].first.y(), 2) +
                    pow(fine_tracking_path[i-1].first.z() - temp_fine_tracking_path[i].first.z(), 2));
            b = sqrt(pow(fine_tracking_path[i+2].first.x() - temp_fine_tracking_path[i].first.x(), 2) +
                    pow(fine_tracking_path[i+2].first.y() - temp_fine_tracking_path[i].first.y(), 2) +
                    pow(fine_tracking_path[i+2].first.z() - temp_fine_tracking_path[i].first.z(), 2));
            s = (a + b + c) / 2.0;
            double area2 = sqrt(s * (s - a) * (s - b) * (s - c));
            
            if (area1 > m_params.area_ratio1 * c && area1 > m_params.area_ratio2 * area2) {
                flag_replace = true;
            }
        }
        
        // Replace with original point if flagged
        if (flag_replace) {
            fine_tracking_path[i] = temp_fine_tracking_path[i];
        }
    }
    
    // Extract the final trajectory points
    std::vector<WireCell::Point> result_ps;
    for (const auto& point_pair : fine_tracking_path) {
        result_ps.push_back(point_pair.first);
    }
    
    return result_ps;
}


bool TrackFitting::skip_trajectory_point(WireCell::Point& p, std::pair<int, int>& apa_face, int i, int index, std::vector<std::pair<WireCell::Point, std::shared_ptr<PR::Segment>>>& pss_vec,  std::vector<std::pair<WireCell::Point, std::shared_ptr<PR::Segment>>>& fine_tracking_path){
    // Extract APA and face information from the reference (comparison) point
    int apa = apa_face.first;
    int face = apa_face.second;

    // S1.2: resolve the fitted point p's actual (apa, face) — the fit may have moved p
    // to a different face than the reference point pss_vec[i].first.
    {
        auto p_actual_wpid = m_dv->contained_by(p);
        if (p_actual_wpid.apa() != -1 && p_actual_wpid.face() != -1) {
            if (p_actual_wpid.apa() != apa || p_actual_wpid.face() != face) {
                // p crossed a face boundary — cross-face charge comparison is ill-posed;
                // conservatively do not skip this point.
                return false;
            }
            // Confirm apa/face from the fitted point's actual location
            apa = p_actual_wpid.apa();
            face = p_actual_wpid.face();
        }
    }
    const int total_pss = static_cast<int>(pss_vec.size());
    
    // Get geometry parameters for this APA/face
    WirePlaneId wpid(kAllLayers, face, apa);
    
    auto offset_it = wpid_offsets.find(wpid);
    auto slope_it = wpid_slopes.find(wpid);
    
    if (offset_it == wpid_offsets.end() || slope_it == wpid_slopes.end()) {
        return false; // Can't process without geometry info
    }
    
    // Extract offsets and slopes
    double offset_t = std::get<0>(offset_it->second);
    double offset_u = std::get<1>(offset_it->second);
    double offset_v = std::get<2>(offset_it->second);
    double offset_w = std::get<3>(offset_it->second);
    
    double slope_x = std::get<0>(slope_it->second);
    double slope_yu = std::get<1>(slope_it->second).first;
    double slope_zu = std::get<1>(slope_it->second).second;
    double slope_yv = std::get<2>(slope_it->second).first;
    double slope_zv = std::get<2>(slope_it->second).second;
    double slope_yw = std::get<3>(slope_it->second).first;
    double slope_zw = std::get<3>(slope_it->second).second;

    auto segment = pss_vec.at(i).second;
    auto cluster = segment->cluster();
    const auto transform = m_pcts->pc_transform(cluster->get_scope_transform(cluster->get_default_scope()));
    double cluster_t0 = cluster->get_cluster_t0();

    // S1.13: guard against empty cluster
    if (cluster->children().empty()) return false;
    auto first_blob = cluster->children()[0];
    int cur_ntime_ticks = first_blob->slice_index_max() - first_blob->slice_index_min();
    if (cur_ntime_ticks <= 0) cur_ntime_ticks = 1;

    // Initialization with its raw position
    auto p_raw = transform->backward(p, cluster_t0, face, apa);
    // Calculate 2D projections for current point p
    int t1 = std::round((offset_t + slope_x * p_raw.x())/cur_ntime_ticks + steady_frac()) * cur_ntime_ticks;  // this needs some fix ... 
    int u1 = std::round(offset_u + (slope_yu * p_raw.y() + slope_zu * p_raw.z()) + steady_frac());
    int v1 = std::round(offset_v + (slope_yv * p_raw.y() + slope_zv * p_raw.z()) + steady_frac());
    int w1 = std::round(offset_w + (slope_yw * p_raw.y() + slope_zw * p_raw.z()) + steady_frac());

    // // test ...
    // auto cur_u = m_grouping->convert_3Dpoint_time_ch(p_raw, 0, 0, 0);
    // auto cur_v = m_grouping->convert_3Dpoint_time_ch(p_raw, 0, 0, 1);
    // auto cur_w = m_grouping->convert_3Dpoint_time_ch(p_raw, 0, 0, 2);
    // // std::cout << t1 << " " << u1 << " " << v1 << " " << w1 << " " << std::get<0>(cur_u) << " " << std::get<1>(cur_u) << " " << std::get<1>(cur_v) << " " << std::get<1>(cur_w) << std::endl;



    // Calculate 2D projections for comparison point pss_vec[i]
    WireCell::Point ps_point = pss_vec.at(i).first;
    auto ps_point_raw = transform->backward(ps_point, cluster_t0, face, apa);
    int t2 = std::round((offset_t + slope_x * ps_point_raw.x())/cur_ntime_ticks + steady_frac())*cur_ntime_ticks; // this needs some fix ...
    int u2 = std::round(offset_u + (slope_yu * ps_point_raw.y() + slope_zu * ps_point_raw.z()) + steady_frac());
    int v2 = std::round(offset_v + (slope_yv * ps_point_raw.y() + slope_zv * ps_point_raw.z()) + steady_frac());
    int w2 = std::round(offset_w + (slope_yw * ps_point_raw.y() + slope_zw * ps_point_raw.z()) + steady_frac());

    // Helper lambda to get charge from nearby coordinates
    auto get_charge_sum = [&](int wire, int time, WirePlaneLayer_t plane) -> double {
        double charge_sum = 0.0;
        
        // std::cout << m_charge_data.size() << std::endl;
        // for (const auto& [coord_key, charge_measurement] : m_charge_data) {
        //     int apa = coord_key.apa;
        //     int time = coord_key.time;
        //     int channel = coord_key.channel;
        //     // Get wires for this channel
        //     std::cout << "apa: " << apa << ", time: " << time << ", channel: " << channel << std::endl;
        // }

        // Convert WirePlaneLayer_t to plane number: kUlayer(1)->0, kVlayer(2)->1, kWlayer(4)->2
        int plane_num = -1;
        if (plane == kUlayer) plane_num = 0;
        else if (plane == kVlayer) plane_num = 1;
        else if (plane == kWlayer) plane_num = 2;
        
        // Search in a 3x3 neighborhood (±1 in wire and time)
        // Only consider the center, wire ±1, and time ±1 (total 5 combinations)
        for (int dw = -1; dw <= 1; dw++) {
            int channel = get_channel_for_wire(apa, face, plane_num, wire + dw);
            if (channel < 0) continue;
            // Center (dt = 0)
            {
            CoordReadout charge_key(apa, time, channel);
            auto charge_it = m_charge_data.find(charge_key);
            if (charge_it != m_charge_data.end() && charge_it->second.flag != 0) {
                charge_sum += charge_it->second.charge;
            }
            }
        }
        // Time -1
        {
            int channel = get_channel_for_wire(apa, face, plane_num, wire);
            if (channel >= 0) {
            CoordReadout charge_key(apa, time - cur_ntime_ticks, channel);
            auto charge_it = m_charge_data.find(charge_key);
            if (charge_it != m_charge_data.end() && charge_it->second.flag != 0) {
                charge_sum += charge_it->second.charge;
            }
            }
        }
        // Time +1
        {
            int channel = get_channel_for_wire(apa, face, plane_num, wire);
            if (channel >= 0) {
            CoordReadout charge_key(apa, time + cur_ntime_ticks, channel);
            auto charge_it = m_charge_data.find(charge_key);
            if (charge_it != m_charge_data.end() && charge_it->second.flag != 0) {
                charge_sum += charge_it->second.charge;
            }
            }
        }
              
        return charge_sum;
    };
    
    // Get charges for point p (c1)
    double c1_u = get_charge_sum(u1, t1, kUlayer);
    double c1_v = get_charge_sum(v1, t1, kVlayer);
    double c1_w = get_charge_sum(w1, t1, kWlayer);
    
    // Get charges for comparison point (c2)
    double c2_u = get_charge_sum(u2, t2, kUlayer);
    double c2_v = get_charge_sum(v2, t2, kVlayer);
    double c2_w = get_charge_sum(w2, t2, kWlayer);
    
    // std::cout << "Skip inside: " << t1 << " " << u1 << " " << v1 << " " << w1 << " | " << t2 << " " << u2 << " " << v2 << " " << w2 << " | " << c1_u << " " << c1_v << " " << c1_w << " " << c2_u << " " << c2_v << " " << c2_w << std::endl;

    // Calculate charge ratios
    double ratio = 0;
    double ratio_1 = 1;
    
    // U plane ratio
    if (c2_u != 0) {
        ratio += c1_u / c2_u;
        if (c1_u != 0)
            ratio_1 *= c1_u / c2_u;
        else
            ratio_1 *= m_params.skip_default_ratio_1;
    } else {
        ratio += 1;
    }
    
    // V plane ratio
    if (c2_v != 0) {
        ratio += c1_v / c2_v;
        if (c1_v != 0)
            ratio_1 *= c1_v / c2_v;
        else
            ratio_1 *= m_params.skip_default_ratio_1;
    } else {
        ratio += 1;
    }
    
    // W plane ratio
    if (c2_w != 0) {
        ratio += c1_w / c2_w;
        if (c1_w != 0)
            ratio_1 *= c1_w / c2_w;
        else
            ratio_1 *= m_params.skip_default_ratio_1;
    } else {
        ratio += 1;
    }

    // std::cout << "Inside: " << ratio << " " << ratio_1 << std::endl;
    
    // Apply charge-based correction: the fitted point sits on less charge than the
    // point it came from, so revert it.  (prototype trajectory_fit.h:745-750)
    if (ratio / 3.0 < m_params.skip_ratio_cut || ratio_1 < m_params.skip_ratio_1_cut) {
        // doc pr/28 S17: this revert has no distance-based safety margin (measured:
        // individual reverts are ~0.4 cm median, not a teleport -- the flank comes
        // from many small reverts applied consistently along an isochronous
        // stretch, blocking the fit's own smoothing rather than one bad jump).  On
        // an isochronous cluster c1/c2 can integrate the same overlapping charge
        // blob rather than two resolvable samples of a track -- see
        // porting_dictionary.md.  C++ default of the knob is -1 = off, unconditional
        // revert, matching the prototype and pre-S17 toolkit behaviour exactly.
        bool abstain_revert = false;
        if (m_params.skip_revert_iso_xext_cut >= 0) {
            double xext;
            auto cache_it = m_cluster_xext_cache.find(cluster->ident());
            if (cache_it != m_cluster_xext_cache.end()) {
                xext = cache_it->second;
            } else {
                double xmin = 1e300, xmax = -1e300;
                for (const Blob* b : cluster->children()) {
                    const double bx = b->center_pos().x();
                    xmin = std::min(xmin, bx);
                    xmax = std::max(xmax, bx);
                }
                xext = (xmax > xmin) ? (xmax - xmin) : 0.0;
                m_cluster_xext_cache[cluster->ident()] = xext;
            }
            abstain_revert = (xext < m_params.skip_revert_iso_xext_cut);
        }
        SPDLOG_LOGGER_TRACE(s_log,
                            "skip_trajectory_point: charge revert at i={} index={} "
                            "ratio/3={} ratio_1={} moved={} cm abstain={}",
                            i, index, ratio / 3.0, ratio_1,
                            (p - ps_point).magnitude() / units::cm, abstain_revert);
        if (!abstain_revert) {
            p = ps_point;
        }
    }
    
    // Angle constraint checking
    if (fine_tracking_path.size() >= 2) {
        // Get direction vectors for angle calculation
        auto& last_point = fine_tracking_path[fine_tracking_path.size()-1].first;
        auto& second_last_point = fine_tracking_path[fine_tracking_path.size()-2].first;
        
        // Vector from second-to-last to last point in fine tracking path
        WireCell::Vector v1(last_point.x() - second_last_point.x(),
                           last_point.y() - second_last_point.y(),
                           last_point.z() - second_last_point.z());
        
        // Vector from last point to current point p
        WireCell::Vector v2(p.x() - last_point.x(),
                           p.y() - last_point.y(),
                           p.z() - last_point.z());

        // std::cout << ratio << " " << ratio_1 << " (" << p.x() << " " << p.y() << " " <<p.z() <<") (" << last_point.x() << " " << last_point.y() << " " << last_point.z() << ") (" << second_last_point.x() << " " << second_last_point.y() << " " << second_last_point.z() << ")" << std::endl;

        // Calculate angle between vectors (in degrees)
        double dot_product = v1.dot(v2);
        double mag1 = sqrt(v1.x()*v1.x() + v1.y()*v1.y() + v1.z()*v1.z());
        double mag2 = sqrt(v2.x()*v2.x() + v2.y()*v2.y() + v2.z()*v2.z());
        
        double angle = 180.0;  // Default to large angle if vectors are too small
        if (mag1 > 0 && mag2 > 0) {
            double cos_angle = dot_product / (mag1 * mag2);
            // Clamp to [-1, 1] to handle numerical errors
            cos_angle = std::max(-1.0, std::min(1.0, cos_angle));
            angle = acos(cos_angle) * 180.0 / M_PI;
        }
        
        // Calculate angle between consecutive segments in original path for comparison
        double angle1 = 180.0;
        if (i >= 2) {
            auto& p_i = pss_vec[i].first;
            auto& p_i1 = pss_vec[i-1].first;
            auto& p_i2 = pss_vec[i-2].first;
            
            WireCell::Vector v3(p_i1.x() - p_i2.x(), p_i1.y() - p_i2.y(), p_i1.z() - p_i2.z());
            WireCell::Vector v4(p_i.x() - p_i1.x(), p_i.y() - p_i1.y(), p_i.z() - p_i1.z());
            
            double dot_34 = v3.dot(v4);
            double mag3 = sqrt(v3.x()*v3.x() + v3.y()*v3.y() + v3.z()*v3.z());
            double mag4 = sqrt(v4.x()*v4.x() + v4.y()*v4.y() + v4.z()*v4.z());
            
            if (mag3 > 0 && mag4 > 0) {
                double cos_angle1 = dot_34 / (mag3 * mag4);
                cos_angle1 = std::max(-1.0, std::min(1.0, cos_angle1));
                angle1 = acos(cos_angle1) * 180.0 / M_PI;
            }
        }
        
        // Get hit information for dead channel detection, keyed by the caller's
        // `index` (T3).  In the single-track path form_map compacted ptss so that
        // index == i; in the multi-track path the key is the GLOBAL count assigned
        // by form_map_graph across every segment plus the vertices, which the
        // per-segment loop position does not track.  Reading m_3d_to_2d at `i`
        // there returned another point's plane quantities, or missed entirely and
        // left all three planes "dead" -- opening the angle>45 skip below on any
        // point past 45 degrees.  A genuine miss (index<0, or a vertex slot shared
        // with another segment) still lands here; the prototype's operator[] on an
        // absent key gives quantity 0 the same way (trajectory_fit.h:780-782).
        bool has_u_hits = false, has_v_hits = false, has_w_hits = false;
        // float n_u_hits = 0, n_v_hits = 0, n_w_hits = 0;
        if (m_3d_to_2d.find(index) != m_3d_to_2d.end()) {
            const auto& point_info = m_3d_to_2d.at(index);
            has_u_hits = point_info.get_plane_data(kUlayer).quantity > 0;
            has_v_hits = point_info.get_plane_data(kVlayer).quantity > 0;
            has_w_hits = point_info.get_plane_data(kWlayer).quantity > 0;
            // n_u_hits = point_info.get_plane_data(kUlayer).quantity;
            // n_v_hits = point_info.get_plane_data(kVlayer).quantity;
            // n_w_hits = point_info.get_plane_data(kWlayer).quantity;
        }
        
        // Check for dead channel conditions
        int dead_plane_count = 0;
        if (!has_u_hits) dead_plane_count++;
        if (!has_v_hits) dead_plane_count++;
        if (!has_w_hits) dead_plane_count++;

        // std::cout << "Inside: " << angle << " " << angle1 << " " << n_u_hits << " " << n_v_hits << " " << n_w_hits << " " << has_u_hits << " " << has_v_hits << " " << has_w_hits << " " << dead_plane_count << " " << mag2 << std::endl;
        
        if (angle > m_params.skip_angle_cut_3 && dead_plane_count >= 2) {
            return true;
        }
        
        // Check for fold-back or extreme angles
        if (angle > m_params.skip_angle_cut_1 || angle > angle1 + m_params.skip_angle_cut_2) {
            return true;
        }
        
        // Check last point protection
        if (i + 1 == total_pss && angle > m_params.skip_angle_cut_3 && mag2 < m_params.skip_dis_cut) {
            return true;
        }
    }


    
    return false;

 }


 double TrackFitting::cal_gaus_integral(int tbin, int wbin, double t_center, double t_sigma, 
                                       double w_center, double w_sigma, int flag, double nsigma, int cur_ntime_ticks) {
    // flag = 0: no boundary effect, pure Gaussian, time or collection plane
    // flag = 1: taking into account boundary effect for induction plane
    // flag = 2: more complex induction plane response
    
    double result = 0;
    
    // *** COORDINATE SYSTEM CLARIFICATION ***
    // In this toolkit convention:
    // - w_center = offset_u + (slope_yu * p.y + slope_zu * p.z)  [continuous coordinate]
    // - wbin = std::round(w_center)  [bin index - nearest integer]
    // - t_center = offset_t + slope_t * p.x  [continuous coordinate] 
    // - tbin = std::round(t_center)  [bin index - nearest integer]
    // Therefore: compare tbin vs t_center and wbin vs w_center DIRECTLY
    
    // Check if we're within nsigma range of both time and wire centers
    if (fabs(tbin - t_center) <= nsigma * t_sigma &&              // Direct comparison: bin index vs continuous center
        fabs(wbin - w_center) <= nsigma * w_sigma) {              // Direct comparison: bin index vs continuous center
        
        // Time dimension integration 
        // If tbin = std::round(t_center), then bin spans [tbin-0.5, tbin+0.5]
        result = 0.5 * (std::erf((tbin + 0.5*cur_ntime_ticks - t_center) / sqrt(2.) / t_sigma) - 
                       std::erf((tbin - 0.5*cur_ntime_ticks - t_center) / sqrt(2.) / t_sigma));
        
        if (flag == 0) {
            // Pure Gaussian case - simple wire dimension integration
            // If wbin = std::round(w_center), then bin spans [wbin-0.5, wbin+0.5]
            result *= 0.5 * (std::erf((wbin + 0.5 - w_center) / sqrt(2.) / w_sigma) - 
                            std::erf((wbin - 0.5 - w_center) / sqrt(2.) / w_sigma));

        // std::cout << tbin << " " << t_center << " " << t_sigma << " " << 0.5 * (std::erf((tbin + 0.5*cur_ntime_ticks - t_center) / sqrt(2.) / t_sigma) - 
        //                std::erf((tbin - 0.5*cur_ntime_ticks - t_center) / sqrt(2.) / t_sigma)) << " | " <<  0.5 * (std::erf((wbin + 0.5 - w_center) / sqrt(2.) / w_sigma) - 
        //                     std::erf((wbin - 0.5 - w_center) / sqrt(2.) / w_sigma)) << std::endl;

        } else if (flag == 1) {
            // Induction plane with bipolar response
            // All boundaries shift by -0.5 due to bin convention change
            
            // First part: positive lobe (was wbin+0.5 to wbin+1.5, now wbin+0.0 to wbin+1.0)
            double x2 = wbin + 1.0;     // was wbin + 1.5, shifted by -0.5
            double x1 = wbin + 0.0;     // was wbin + 0.5, shifted by -0.5 (bin center)
            double x0 = w_center;
            
            double content1 = 0.5 * (std::erf((x2 - x0) / sqrt(2.) / w_sigma) - 
                                    std::erf((x1 - x0) / sqrt(2.) / w_sigma));
            
            // Weight calculation for positive lobe
            double w1 = -pow(w_sigma, 2) / (-1) / sqrt(2. * 3.1415926) / w_sigma *
                       (exp(-pow(x0 - x2, 2) / 2. / pow(w_sigma, 2)) - 
                        exp(-pow(x0 - x1, 2) / 2. / pow(w_sigma, 2))) /
                       (0.5 * std::erf((x2 - x0) / sqrt(2.) / w_sigma) - 
                        0.5 * std::erf((x1 - x0) / sqrt(2.) / w_sigma)) +
                       (x0 - x2) / (-1);
            
            // Second part: negative lobe (was wbin-0.5 to wbin+0.5, now wbin-1.0 to wbin+0.0)
            x2 = wbin + 0.0;            // was wbin + 0.5, shifted by -0.5 (bin center)
            x1 = wbin - 1.0;            // was wbin - 0.5, shifted by -0.5
            
            double content2 = 0.5 * (std::erf((x2 - x0) / sqrt(2.) / w_sigma) - 
                                    std::erf((x1 - x0) / sqrt(2.) / w_sigma));
            
            // Weight calculation for negative lobe
            double w2 = -pow(w_sigma, 2) / (-1) / sqrt(2. * 3.1415926) / w_sigma *
                       (exp(-pow(x0 - x2, 2) / 2. / pow(w_sigma, 2)) - 
                        exp(-pow(x0 - x1, 2) / 2. / pow(w_sigma, 2))) /
                       (0.5 * std::erf((x2 - x0) / sqrt(2.) / w_sigma) - 
                        0.5 * std::erf((x1 - x0) / sqrt(2.) / w_sigma)) +
                       (x0 - x2) / (-1);
            
            // Combine positive and negative contributions
            result *= (content1 * w1 + content2 * (1 - w2));
            
        } else if (flag == 2) {
            // More complex induction response with multiple components
            // All boundaries shift by -0.5 due to bin convention change
            double sum = 0;
            
            // Component 1: (was wbin+0.5 to wbin+1.0, now wbin+0.0 to wbin+0.5)
            double x2 = wbin + 0.5;     // was wbin + 1.0, shifted by -0.5
            double x1 = wbin + 0.0;     // was wbin + 0.5, shifted by -0.5 (bin center)
            double x0 = w_center;
            
            double content1 = 0.5 * (std::erf((x2 - x0) / sqrt(2.) / w_sigma) - 
                                    std::erf((x1 - x0) / sqrt(2.) / w_sigma));
            double w1 = -pow(w_sigma, 2) / (-1) / sqrt(2. * 3.1415926) / w_sigma *
                       (exp(-pow(x0 - x2, 2) / 2. / pow(w_sigma, 2)) - 
                        exp(-pow(x0 - x1, 2) / 2. / pow(w_sigma, 2))) /
                       (0.5 * std::erf((x2 - x0) / sqrt(2.) / w_sigma) - 
                        0.5 * std::erf((x1 - x0) / sqrt(2.) / w_sigma)) +
                       (x0 - x2) / (-1);
            
            sum += content1 * (0.545 + 0.697 * w1);
            
            // Component 2: (was wbin+1.0 to wbin+1.5, now wbin+0.5 to wbin+1.0)
            x2 = wbin + 1.0;            // was wbin + 1.5, shifted by -0.5
            x1 = wbin + 0.5;            // was wbin + 1.0, shifted by -0.5
            
            content1 = 0.5 * (std::erf((x2 - x0) / sqrt(2.) / w_sigma) - 
                             std::erf((x1 - x0) / sqrt(2.) / w_sigma));
            w1 = -pow(w_sigma, 2) / (-1) / sqrt(2. * 3.1415926) / w_sigma *
                (exp(-pow(x0 - x2, 2) / 2. / pow(w_sigma, 2)) - 
                 exp(-pow(x0 - x1, 2) / 2. / pow(w_sigma, 2))) /
                (0.5 * std::erf((x2 - x0) / sqrt(2.) / w_sigma) - 
                 0.5 * std::erf((x1 - x0) / sqrt(2.) / w_sigma)) +
                (x0 - x2) / (-1);
            
            sum += content1 * (0.11364 + 0.1 * w1);
            
            // Component 3: (was wbin+0.0 to wbin+0.5, now wbin-0.5 to wbin+0.0)
            x2 = wbin + 0.0;            // was wbin + 0.5, shifted by -0.5 (bin center)
            x1 = wbin - 0.5;            // was wbin + 0.0, shifted by -0.5
            
            content1 = 0.5 * (std::erf((x2 - x0) / sqrt(2.) / w_sigma) - 
                             std::erf((x1 - x0) / sqrt(2.) / w_sigma));
            w1 = -pow(w_sigma, 2) / (-1) / sqrt(2. * 3.1415926) / w_sigma *
                (exp(-pow(x0 - x2, 2) / 2. / pow(w_sigma, 2)) - 
                 exp(-pow(x0 - x1, 2) / 2. / pow(w_sigma, 2))) /
                (0.5 * std::erf((x2 - x0) / sqrt(2.) / w_sigma) - 
                 0.5 * std::erf((x1 - x0) / sqrt(2.) / w_sigma)) +
                (x0 - x2) / (-1);
            
            sum += content1 * (0.545 + 0.697 * (1 - w1));
            
            // Component 4: (was wbin-0.5 to wbin+0.0, now wbin-1.0 to wbin-0.5)
            x2 = wbin - 0.5;            // was wbin + 0.0, shifted by -0.5
            x1 = wbin - 1.0;            // was wbin - 0.5, shifted by -0.5
            
            content1 = 0.5 * (std::erf((x2 - x0) / sqrt(2.) / w_sigma) - 
                             std::erf((x1 - x0) / sqrt(2.) / w_sigma));
            w1 = -pow(w_sigma, 2) / (-1) / sqrt(2. * 3.1415926) / w_sigma *
                (exp(-pow(x0 - x2, 2) / 2. / pow(w_sigma, 2)) - 
                 exp(-pow(x0 - x1, 2) / 2. / pow(w_sigma, 2))) /
                (0.5 * std::erf((x2 - x0) / sqrt(2.) / w_sigma) - 
                 0.5 * std::erf((x1 - x0) / sqrt(2.) / w_sigma)) +
                (x0 - x2) / (-1);
            
            sum += content1 * (0.11364 + 0.1 * (1 - w1));
            
            result *= sum;
        }
    }
    
    return result;
}


double TrackFitting::cal_gaus_integral_seg(int tbin, int wbin, std::vector<double>& t_centers, std::vector<double>& t_sigmas, std::vector<double>& w_centers, std::vector<double>& w_sigmas, std::vector<double>& weights, int flag, double nsigma, int cur_ntime_ticks){
  double result = 0;
  double result1 = 0;

  for (size_t i=0;i!=t_centers.size();i++){
    result += cal_gaus_integral(tbin,wbin,t_centers.at(i), t_sigmas.at(i), w_centers.at(i), w_sigmas.at(i),flag,nsigma,cur_ntime_ticks) * weights.at(i);
    result1 += weights.at(i);

    // std::cout << cal_gaus_integral(tbin,wbin,t_centers.at(i), t_sigmas.at(i), w_centers.at(i), w_sigmas.at(i),flag,nsigma,cur_ntime_ticks) << " " << weights.at(i) << std::endl;
  }

  // S1.12: guard against divide-by-zero when all weights are zero (degenerate segment)
  if (result1 > 0) result /= result1;
  else result = 0;

  return result;
}


void TrackFitting::update_dQ_dx_data() {
    // pr_ml O798: which cells are shared depends on the clusters and their blobs, on global_rb_map and on the cells of m_charge_data,
    // and stays the same from fit to fit of an event.  The list is kept (m_shared_cells) while all of these are the same; the places that
    // fill, clear or copy the maps forget it.
    std::vector<std::pair<const Facade::Cluster*, size_t>> of;   // the clusters, each with a sum over the addresses of its blobs
    of.reserve(m_clusters.size());
    for (auto cluster : m_clusters) {
        size_t sum = 0;
        for (auto blob : cluster->children()) sum += std::hash<const void*>{}(blob) * 0x9e3779b97f4a7c15ULL + 1;
        of.emplace_back(cluster, sum);
    }
    auto& kept = m_shared_cells;
    if (kept.owner != this || kept.of != of || kept.ncharge != m_charge_data.size() || kept.nreadout != global_rb_map.size()) {
        // Step 1: Loop over m_clusters to collect all track blobs
        std::unordered_set<const Facade::Blob*> track_blobs_set;
        for (auto cluster : m_clusters) {
            // Collect blobs from each cluster using toolkit convention
            for (auto blob : cluster->children()) {
                track_blobs_set.insert(blob);
            }
        }

        // Step 2: Check each track measurement against global_rb_map to find shared wires.
        // Iterate over m_charge_data (track-region only) instead of all of global_rb_map,
        // reducing cost from O(N_all_blobs) to O(N_track_measurements).
        kept.cells.clear();
        for (auto& cell : m_charge_data) {
            auto rb_it = global_rb_map.find(cell.first);
            if (rb_it == global_rb_map.end()) continue;
            for (auto blob : rb_it->second) {
                if (track_blobs_set.find(blob) == track_blobs_set.end()) {
                    // Found a blob not belonging to our track clusters
                    kept.cells.push_back(&cell);   // an unordered_map's elements stay in their place
                    break;
                }
            }
        }
        kept.owner = this;
        kept.of = std::move(of);
        kept.ncharge = m_charge_data.size();
        kept.nreadout = global_rb_map.size();
    }

    for (auto* cell : kept.cells) {
        m_orig_charge_data[cell->first] = cell->second;
        cell->second.charge_err = m_params.share_charge_err; // High penalty for shared wires
    }
}

void TrackFitting::recover_original_charge_data(){
    for (const auto& [coord_key, measurement] : m_orig_charge_data) {
        m_charge_data[coord_key] = measurement;
    }
    m_orig_charge_data.clear();
}

// doc pdvd/28 round 2: sparse lookup for the compact-matrix helpers (see pair_values there).
static double dqdx_pair_value(const std::vector<std::pair<long long, double>>& pv, long long key)
{
    // The LAST entry with this key (pv is stable-sorted in the insertion order
    // of the response matrix's nonzeros): the dense array this replaces was
    // overwritten by every duplicate, so its final value was the last one.
    auto it = std::upper_bound(pv.begin(), pv.end(), key,
                               [](long long k, const std::pair<long long, double>& e) { return k < e.first; });
    if (it != pv.begin() && (it - 1)->first == key) return (it - 1)->second;
    return 0.0;
}

std::vector<std::vector<double>> TrackFitting::calculate_compact_matrix_multi(std::vector<std::vector<int> >& connected_vec,Eigen::SparseMatrix<double>& weight_matrix, const Eigen::SparseMatrix<double>& response_matrix_transpose, int n_2d_measurements, int n_3d_positions, double cut_position){
    // Initialize results vector - returns sharing ratios for each 3D position
    std::vector<std::vector<double>> results(n_3d_positions);

    // Initialize count vector for 2D measurements
    std::vector<int> count_2d(n_2d_measurements, 1);

    // pr_ml O798: the relations 2D -> 3D and 3D -> 2D as sorted arrays (they were maps of sets, with a sorted list of all values for
    // the lookup).  Every sum below runs over the same entries in the same order as before: the results are the same bits.
    // A (3D, 2D) pair can stand twice in the matrix (a wrapped channel puts two wires of one plane into one 2D row): it counts once,
    // with the value that comes LAST, and count_2d counts both, as before.
    using Entry = std::pair<int, double>;                     // the other index, the value
    std::vector<size_t> ptr_2d(1, 0), ptr_3d(n_3d_positions + 1, 0);
    std::vector<Entry> of_2d;                                 // per 2D measurement: 3D positions, rising
    of_2d.reserve(response_matrix_transpose.nonZeros());
    for (int k = 0; k < response_matrix_transpose.outerSize(); ++k) {
        int count = 0;
        const size_t begin = of_2d.size();
        for (Eigen::SparseMatrix<double>::InnerIterator it(response_matrix_transpose, k); it; ++it) {
            of_2d.emplace_back(it.row(), it.value());
            count++;
        }
        const auto less = [](const Entry& a, const Entry& b) { return a.first < b.first; };
        if (!std::is_sorted(of_2d.begin() + begin, of_2d.end(), less)) std::stable_sort(of_2d.begin() + begin, of_2d.end(), less);
        size_t end = begin;
        for (size_t i = begin; i < of_2d.size(); ++i) {
            if (end > begin && of_2d[end - 1].first == of_2d[i].first) of_2d[end - 1] = of_2d[i];
            else of_2d[end++] = of_2d[i];
        }
        of_2d.resize(end);
        for (size_t i = begin; i < end; ++i) ++ptr_3d.at(of_2d[i].first + 1);
        ptr_2d.push_back(end);
        count_2d.at(k) = count;
    }
    for (int row = 0; row < n_3d_positions; ++row) ptr_3d[row + 1] += ptr_3d[row];
    std::vector<int> col_3d(of_2d.size());                    // per 3D position: 2D measurements, rising
    std::vector<double> val_3d(of_2d.size());
    {
        auto next = ptr_3d;
        for (size_t k = 0; k + 1 < ptr_2d.size(); ++k) {
            for (size_t i = ptr_2d[k]; i < ptr_2d[k + 1]; ++i) {
                const size_t at = next[of_2d[i].first]++;
                col_3d[at] = static_cast<int>(k);
                val_3d[at] = of_2d[i].second;
            }
        }
    }

    // Calculate average count for 3D positions
    std::vector<std::pair<double, int>> average_count(n_3d_positions);
    for (int row = 0; row < n_3d_positions; ++row) {
        if (ptr_3d[row] == ptr_3d[row + 1]) continue;
        double sum1 = 0.0;
        double sum2 = 0.0;
        int flag = 0;
        for (size_t i = ptr_3d[row]; i < ptr_3d[row + 1]; ++i) {
            sum1 += count_2d[col_3d[i]] * val_3d[i];
            sum2 += val_3d[i];
            if (count_2d[col_3d[i]] > 2) flag = 1;
        }
        average_count[row] = std::make_pair(sum1 / sum2, flag);
    }

    // Update 2D measurement weights based on 3D position sharing
    for (size_t col = 0; col + 1 < ptr_2d.size(); ++col) {
        if (ptr_2d[col] == ptr_2d[col + 1]) continue;
        double sum1 = 0.0;
        double sum2 = 0.0;
        int flag = 0;
        for (size_t i = ptr_2d[col]; i < ptr_2d[col + 1]; ++i) {
            const auto& [row, val] = of_2d[i];
            if (average_count[row].second == 1) flag = 1;
            sum1 += average_count[row].first * val;
            sum2 += val;
        }

        // Adjust weight matrix coefficients based on sharing criteria
        if (flag == 1 && weight_matrix.coeffRef(col, col) == 1 && sum1 > cut_position * sum2) {
            weight_matrix.coeffRef(col, col) = std::pow(1.0 / (sum1 / sum2 - cut_position + 1), 2);
        }
    }

    // Calculate sharing ratios between connected 3D positions (key difference from regular version)
    for (int row = 0; row < n_3d_positions; ++row) {
        if (ptr_3d[row] == ptr_3d[row + 1]) continue;

        // Skip if row is out of bounds for connected_vec
        if (row >= static_cast<int>(connected_vec.size())) continue;

        // For each connected neighbor defined in connected_vec: the share of this position's measurements that it has too (counts, as in WCP)
        const double total = static_cast<double>(ptr_3d[row + 1] - ptr_3d[row]);
        for (const int other : connected_vec[row]) {
            size_t shared = 0;
            if (other >= 0 && other < n_3d_positions) {
                size_t i = ptr_3d[row], j = ptr_3d[other];
                while (i < ptr_3d[row + 1] && j < ptr_3d[other + 1]) {
                    if (col_3d[i] < col_3d[j]) ++i;
                    else if (col_3d[j] < col_3d[i]) ++j;
                    else { ++shared; ++i; ++j; }
                }
            }
            results[row].push_back(static_cast<double>(shared) / (total + 1e-9));
        }
    }

    // Ensure all result vectors have the correct size
    for (size_t i = 0; i < results.size(); i++) {
        if (i < connected_vec.size() && results.at(i).size() != connected_vec.at(i).size()) {
            results.at(i).resize(connected_vec.at(i).size(), 0.0);
        }
    }

    // Return the 2D vector directly (consistent with WCPPID)
    return results;
}


std::vector<std::pair<double, double>> TrackFitting::calculate_compact_matrix(
    Eigen::SparseMatrix<double>& weight_matrix,
    const Eigen::SparseMatrix<double>& response_matrix_transpose,
    int n_2d_measurements,
    int n_3d_positions,
    double cut_position){
    std::vector<std::pair<double,double> > results(n_3d_positions, std::make_pair(0,0));

    // Initialize count vector for 2D measurements
    std::vector<int> count_2d(n_2d_measurements, 1);
    
    // Maps for storing relationships between 2D and 3D indices
    std::map<int, std::set<int>> map_2d_to_3d;
    std::map<int, std::set<int>> map_3d_to_2d;
    // §4.5: flat vector gives O(1) access vs O(log N) for std::map<pair<int,int>,double>
    // doc pdvd/28 round 2: the (row, col) -> value lookup used to be a DENSE
    // n_3d x n_2d double array (a 1000-point STM fit over a 90k-row cluster:
    // 720 MB, zero-filled per call).  Only the response matrix's nonzeros are
    // ever written or read, so a sorted (key, value) vector answers every
    // read identically (absent -> 0.0, as the zero-filled array did).
    std::vector<std::pair<long long, double>> pair_values;
    pair_values.reserve(response_matrix_transpose.nonZeros());
    
    // Build mapping structures by iterating through sparse matrix
    for (int k = 0; k < response_matrix_transpose.outerSize(); ++k) {
        int count = 0;
        
        for (Eigen::SparseMatrix<double>::InnerIterator it(response_matrix_transpose, k); it; ++it) {
            int row = it.row();
            int col = it.col();
            double value = it.value();

            // std::cout << "Row: " << row << ", Col: " << col << ", Value: " << value << std::endl;

            // Build 2D to 3D mapping
            if (map_2d_to_3d.find(col) != map_2d_to_3d.end()) {
                map_2d_to_3d[col].insert(row);
            } else {
                std::set<int> temp_set;
                temp_set.insert(row);
                map_2d_to_3d[col] = temp_set;
            }
            
            // Build 3D to 2D mapping  
            if (map_3d_to_2d.find(row) != map_3d_to_2d.end()) {
                map_3d_to_2d[row].insert(col);
            } else {
                std::set<int> temp_set;
                temp_set.insert(col);
                map_3d_to_2d[row] = temp_set;
            }
            
            // Store pair values for later lookup
            pair_values.emplace_back(static_cast<long long>(row) * n_2d_measurements + col, value);
            count++;
        }
        
        count_2d.at(k) = count;
    }
    // stable: a (row, col) can be entered twice -- a wrapped channel puts two wires
    // of one plane into one 2D row and the response fill visits it once per wire
    // -- and the dense array kept the LAST write in iteration order.
    std::stable_sort(pair_values.begin(), pair_values.end(),
                     [](const std::pair<long long, double>& a, const std::pair<long long, double>& b) { return a.first < b.first; });
    
    // Calculate average count for 3D positions
    std::vector<std::pair<double, int>> average_count(n_3d_positions);
    for (auto it = map_3d_to_2d.begin(); it != map_3d_to_2d.end(); ++it) {
        int row = it->first;
        double sum1 = 0.0;
        double sum2 = 0.0;
        int flag = 0;
        
        for (auto it1 = it->second.begin(); it1 != it->second.end(); ++it1) {
            int col = *it1;
            double val = dqdx_pair_value(pair_values, static_cast<long long>(row) * n_2d_measurements + col);
            sum1 += count_2d[col] * val;
            sum2 += val;
            if (count_2d[col] > 2) {
                flag = 1;
            }
        }
        // std::cout << row << " " << sum1 << " " << sum2 << " " << flag << std::endl;
        average_count.at(row) = std::make_pair(sum1 / sum2, flag);
    }
    
    // Update 2D measurement weights based on 3D position sharing
    for (auto it = map_2d_to_3d.begin(); it != map_2d_to_3d.end(); ++it) {
        int col = it->first;
        double sum1 = 0.0;
        double sum2 = 0.0;
        int flag = 0;
        
        for (auto it1 = it->second.begin(); it1 != it->second.end(); ++it1) {
            int row = *it1;
            double val = dqdx_pair_value(pair_values, static_cast<long long>(row) * n_2d_measurements + col);
            if (average_count.at(row).second == 1) {
                flag = 1;
            }
            sum1 += average_count.at(row).first * val;
            sum2 += val;
        }
        
        // Adjust weight matrix coefficients based on sharing criteria
        if (flag == 1 && weight_matrix.coeffRef(col, col) == 1 && sum1 > cut_position * sum2) {
            weight_matrix.coeffRef(col, col) = std::pow(1.0 / (sum1 / sum2 - cut_position + 1), 2);
        }
    }
    
    // Calculate sharing ratios between neighboring 3D positions
    
    for (auto it = map_3d_to_2d.begin(); it != map_3d_to_2d.end(); ++it) {
        int row = it->first;
        auto it_prev = map_3d_to_2d.find(row - 1);
        auto it_next = map_3d_to_2d.find(row + 1);
        
        double sum[3] = {0.0, 0.0, 0.0};
        
        // Count total connections for current 3D position
        for (auto it3 = it->second.begin(); it3 != it->second.end(); ++it3) {
            sum[0] += 1.0;  // Total count
        }
        
        // Count shared connections with previous neighbor
        if (it_prev != map_3d_to_2d.end()) {
            std::vector<int> common_results(it->second.size());
            auto it3 = std::set_intersection(
                it->second.begin(), it->second.end(),
                it_prev->second.begin(), it_prev->second.end(),
                common_results.begin()
            );
            common_results.resize(it3 - common_results.begin());
            
            for (auto it4 = common_results.begin(); it4 != common_results.end(); ++it4) {
                sum[1] += 1.0;  // Shared with previous
            }
        }
        
        // Count shared connections with next neighbor
        if (it_next != map_3d_to_2d.end()) {
            std::vector<int> common_results(it->second.size());
            auto it3 = std::set_intersection(
                it->second.begin(), it->second.end(),
                it_next->second.begin(), it_next->second.end(),
                common_results.begin()
            );
            common_results.resize(it3 - common_results.begin());
            
            for (auto it4 = common_results.begin(); it4 != common_results.end(); ++it4) {
                sum[2] += 1.0;  // Shared with next
            }
        }
        
        // std::cout << row << " " << sum[0] << " " << sum[1] << " " << sum[2] << std::endl;

        // Calculate overlap ratios
        if (sum[0] > 0) {
            results.at(row).first = sum[1] / sum[0];   // Previous neighbor ratio
            results.at(row).second = sum[2] / sum[0];  // Next neighbor ratio
        }
    }

    return results;
}

void TrackFitting::dQ_dx_fill(double dis_end_point_ext) {
    if (fine_tracking_path.size() <= 1) return;
    
    // Resize vectors to match fine_tracking_path size
    dQ.resize(fine_tracking_path.size(), 0);
    dx.resize(fine_tracking_path.size(), 0);
    reduced_chi2.resize(fine_tracking_path.size(), 0);
    // doc pdvd/56 T4: no per-plane information on the placeholder path (no
    // real fit ran), so the flags are all "no dead-channel information", 0.
    reg_flag_u.assign(fine_tracking_path.size(), 0);
    reg_flag_v.assign(fine_tracking_path.size(), 0);
    reg_flag_w.assign(fine_tracking_path.size(), 0);
    
    // Loop through each point in the fine tracking path
    for (size_t i = 0; i != fine_tracking_path.size(); i++) {
        WireCell::Point curr_rec_pos = fine_tracking_path.at(i).first;
        WireCell::Point prev_rec_pos, next_rec_pos;
        
        if (i == 0) {
            // First point: extrapolate backward from the direction to next point
            next_rec_pos = WireCell::Point(
                (fine_tracking_path.at(i).first.x() + fine_tracking_path.at(i+1).first.x()) / 2.0,
                (fine_tracking_path.at(i).first.y() + fine_tracking_path.at(i+1).first.y()) / 2.0,
                (fine_tracking_path.at(i).first.z() + fine_tracking_path.at(i+1).first.z()) / 2.0
            );
            
            double length = sqrt(
                pow(fine_tracking_path.at(i+1).first.x() - fine_tracking_path.at(i).first.x(), 2) +
                pow(fine_tracking_path.at(i+1).first.y() - fine_tracking_path.at(i).first.y(), 2) +
                pow(fine_tracking_path.at(i+1).first.z() - fine_tracking_path.at(i).first.z(), 2)
            );
            
            if (length == 0) {
                prev_rec_pos = fine_tracking_path.at(i).first;
            } else {
                prev_rec_pos = WireCell::Point(
                    fine_tracking_path.at(i).first.x() - (fine_tracking_path.at(i+1).first.x() - fine_tracking_path.at(i).first.x()) / length * dis_end_point_ext,
                    fine_tracking_path.at(i).first.y() - (fine_tracking_path.at(i+1).first.y() - fine_tracking_path.at(i).first.y()) / length * dis_end_point_ext,
                    fine_tracking_path.at(i).first.z() - (fine_tracking_path.at(i+1).first.z() - fine_tracking_path.at(i).first.z()) / length * dis_end_point_ext
                );
            }
        } else if (i + 1 == fine_tracking_path.size()) {
            // Last point: extrapolate forward from the direction from previous point
            prev_rec_pos = WireCell::Point(
                (fine_tracking_path.at(i).first.x() + fine_tracking_path.at(i-1).first.x()) / 2.0,
                (fine_tracking_path.at(i).first.y() + fine_tracking_path.at(i-1).first.y()) / 2.0,
                (fine_tracking_path.at(i).first.z() + fine_tracking_path.at(i-1).first.z()) / 2.0
            );
            
            double length = sqrt(
                pow(fine_tracking_path.at(i-1).first.x() - fine_tracking_path.at(i).first.x(), 2) +
                pow(fine_tracking_path.at(i-1).first.y() - fine_tracking_path.at(i).first.y(), 2) +
                pow(fine_tracking_path.at(i-1).first.z() - fine_tracking_path.at(i).first.z(), 2)
            );
            
            if (length == 0) {
                next_rec_pos = fine_tracking_path.at(i).first;
            } else {
                next_rec_pos = WireCell::Point(
                    fine_tracking_path.at(i).first.x() - (fine_tracking_path.at(i-1).first.x() - fine_tracking_path.at(i).first.x()) / length * dis_end_point_ext,
                    fine_tracking_path.at(i).first.y() - (fine_tracking_path.at(i-1).first.y() - fine_tracking_path.at(i).first.y()) / length * dis_end_point_ext,
                    fine_tracking_path.at(i).first.z() - (fine_tracking_path.at(i-1).first.z() - fine_tracking_path.at(i).first.z()) / length * dis_end_point_ext
                );
            }
        } else {
            // Middle points: use midpoints to neighboring points
            prev_rec_pos = WireCell::Point(
                (fine_tracking_path.at(i).first.x() + fine_tracking_path.at(i-1).first.x()) / 2.0,
                (fine_tracking_path.at(i).first.y() + fine_tracking_path.at(i-1).first.y()) / 2.0,
                (fine_tracking_path.at(i).first.z() + fine_tracking_path.at(i-1).first.z()) / 2.0
            );
            
            next_rec_pos = WireCell::Point(
                (fine_tracking_path.at(i).first.x() + fine_tracking_path.at(i+1).first.x()) / 2.0,
                (fine_tracking_path.at(i).first.y() + fine_tracking_path.at(i+1).first.y()) / 2.0,
                (fine_tracking_path.at(i).first.z() + fine_tracking_path.at(i+1).first.z()) / 2.0
            );
        }
        
        // Calculate dx as sum of distances to previous and next positions
        dx.at(i) = sqrt(
            pow(curr_rec_pos.x() - prev_rec_pos.x(), 2) +
            pow(curr_rec_pos.y() - prev_rec_pos.y(), 2) +
            pow(curr_rec_pos.z() - prev_rec_pos.z(), 2)
        ) + sqrt(
            pow(curr_rec_pos.x() - next_rec_pos.x(), 2) +
            pow(curr_rec_pos.y() - next_rec_pos.y(), 2) +
            pow(curr_rec_pos.z() - next_rec_pos.z(), 2)
        );
        
        // Set placeholder dQ value (5000 * dx as in original)
        dQ.at(i) = m_params.default_dQ_dx * dx.at(i);
        
        // Initialize reduced_chi2 to 0
        reduced_chi2.at(i) = 0;
    }

}

void TrackFitting::dQ_dx_multi_fit(double dis_end_point_ext, bool flag_dQ_dx_fit_reg){
    if (!m_graph) return;
    dqdx_mark_shared_cells();
    dqdx_multi_solve(dis_end_point_ext, flag_dQ_dx_fit_reg);
}

// pr_ml doc 92 O851: the charge fits that wait (set_defer_dqdx).  See the header.
void TrackFitting::set_defer_dqdx(bool on)
{
    if (!on) finish_dqdx();
    m_defer_dqdx = on;
}

void TrackFitting::finish_dqdx()
{
    if (!m_waiting_dqdx.cluster) return;
    const auto w = m_waiting_dqdx;
    m_waiting_dqdx = {};
    m_cluster_filter = w.cluster;
    build_cluster_edges();
    dqdx_multi_solve(w.dis_end_point_ext, w.flag_reg);
    m_cluster_filter = nullptr;
}

void TrackFitting::dqdx_mark_shared_cells()
{
    // Update charge data for shared wires
    update_dQ_dx_data();

    // Sync per-cluster charge cache with any shared-wire corrections from update_dQ_dx_data
    if (m_cluster_filter) {
        auto cit = m_cluster_charge_data.find(m_cluster_filter);
        if (cit != m_cluster_charge_data.end()) {
            for (auto& [key, meas] : cit->second) {
                auto it = m_charge_data.find(key);
                if (it != m_charge_data.end()) meas = it->second;
            }
        }
    }
}

void TrackFitting::dqdx_multi_solve(double dis_end_point_ext, bool flag_dQ_dx_fit_reg)
{
    // Clear output vectors
    dQ.clear();
    dx.clear();
    reduced_chi2.clear();

    // Use per-cluster charge data when filter is set (avoids iterating full m_charge_data)
    const auto* p_charge_source = &m_charge_data;
    if (m_cluster_filter) {
        auto cit = m_cluster_charge_data.find(m_cluster_filter);
        if (cit != m_cluster_charge_data.end()) p_charge_source = &cit->second;
    }
    const auto& charge_source = *p_charge_source;

    // doc pdvd/81: drop this cluster's stored response BEFORE the fit so an
    // early return below (no rows, no 2-D data) cannot leave a response paired
    // with fits that were reset to -1.  Re-captured after the prediction.
    const bool keep_response = m_params.keep_dqdx_response > 0 && m_cluster_filter;
    if (keep_response) {
        for (size_t i = 0; i < m_dqdx_responses.size(); ++i) {
            if (m_dqdx_responses[i].cluster == m_cluster_filter) {
                m_dqdx_responses.erase(m_dqdx_responses.begin() + i);
                break;
            }
        }
    }

    // Use parameters from member variable
    const double DL = m_params.DL;
    const double DT = m_params.DT;
    const double col_sigma_w_T = m_params.col_sigma_w_T;
    const double ind_sigma_u_T = m_params.ind_sigma_u_T;
    const double ind_sigma_v_T = m_params.ind_sigma_v_T;
    const double rel_uncer_ind = m_params.rel_uncer_ind;
    const double rel_uncer_col = m_params.rel_uncer_col;
    const double add_uncer_ind = m_params.add_uncer_ind;
    const double add_uncer_col = m_params.add_uncer_col;
    const double add_sigma_L = m_params.add_sigma_L;

    // Prepare charge data maps similar to dQ_dx_fit
    std::map<CoordReadout, std::pair<ChargeMeasurement, std::set<Coord2D>>> map_U_charge_2D, map_V_charge_2D, map_W_charge_2D;
    // doc pdvd/28 round 2: the same maps as before, built in key order with an
    // end() hint (O(1) per insert instead of a random-order O(log n) descent)
    // from the memoised channel->wires lookup.  Unique keys => identical maps.
    {
        std::vector<const std::pair<const CoordReadout, ChargeMeasurement>*> ordered;
        ordered.reserve(charge_source.size());
        for (const auto& kv : charge_source) ordered.push_back(&kv);
        std::sort(ordered.begin(), ordered.end(),
                  [](const std::pair<const CoordReadout, ChargeMeasurement>* a,
                     const std::pair<const CoordReadout, ChargeMeasurement>* b) { return a->first < b->first; });
        for (const auto* kv : ordered) {
            const CoordReadout& coord_readout = kv->first;
            const ChargeMeasurement& charge_measurement = kv->second;
            int apa = coord_readout.apa;
            int time = coord_readout.time;
            int channel = coord_readout.channel;
            const auto& wires_info = get_wires_for_channel(apa, channel);
            if (wires_info.empty()) continue;
            std::set<TrackFitting::Coord2D> associated_coords;
            int plane = -1; // asssuming all wires are from the same plane name ...
            for (const auto& wire_info : wires_info) {
                int face = std::get<0>(wire_info);
                plane = std::get<1>(wire_info);
                int wire = std::get<2>(wire_info);
                WirePlaneLayer_t plane_layer = (plane == 0) ? kUlayer : 
                                              (plane == 1) ? kVlayer : kWlayer;
                associated_coords.emplace(apa, face, time, wire, channel, plane_layer);
            }
            switch (plane) {
                case 0: map_U_charge_2D.emplace_hint(map_U_charge_2D.end(), coord_readout, std::make_pair(charge_measurement, std::move(associated_coords))); break;
                case 1: map_V_charge_2D.emplace_hint(map_V_charge_2D.end(), coord_readout, std::make_pair(charge_measurement, std::move(associated_coords))); break;
                case 2: map_W_charge_2D.emplace_hint(map_W_charge_2D.end(), coord_readout, std::make_pair(charge_measurement, std::move(associated_coords))); break;
            }
        }
    }
    SPDLOG_LOGGER_TRACE(s_log, "dQ/dx: U={} V={} W={}", map_U_charge_2D.size(), map_V_charge_2D.size(), map_W_charge_2D.size());
    
    // Count total 3D positions from all segments and vertices
    int n_3D_pos = 0;

    // S2.D1: Use stable integer keys to eliminate pointer-address non-determinism.
    // vertex_index_map: fit_index (int) → vertex ptr (for iteration at the connected_vec step)
    // segment_point_index_map: {segment_graph_index, i} → matrix row index
    // Iteration over vertex_index_map is now in stable fit_index order (not pointer order).
    std::map<int, std::shared_ptr<PR::Vertex>> vertex_index_map;   // key = fit().index (stable)
    std::map<std::pair<size_t, size_t>, int> segment_point_index_map; // key = {get_graph_index(), i}

    // First pass: assign indices to vertices and segments
    for (const auto& ed : get_segment_edges()) {
        auto& edge_bundle = (*m_graph)[ed];
        if (!edge_bundle.segment) continue;

        auto segment = edge_bundle.segment;
        auto& fits = segment->fits();
        if (fits.empty()) continue;

        // Get start and end vertices
        auto vd1 = boost::source(ed, *m_graph);
        auto vd2 = boost::target(ed, *m_graph);
        auto& v_bundle1 = (*m_graph)[vd1];
        auto& v_bundle2 = (*m_graph)[vd2];

        std::shared_ptr<PR::Vertex> start_v = nullptr, end_v = nullptr;
        // std::cout << "Check: " << v_bundle1.vertex->fit().index << " " << v_bundle2.vertex->fit().index << " " << fits.front().index << " " << fits.back().index << " " << fits.size() << std::endl;
        if (v_bundle1.vertex && v_bundle2.vertex) {
            if (v_bundle1.vertex->fit().index == fits.front().index) {
                start_v = v_bundle1.vertex;
                end_v = v_bundle2.vertex;
            } else {
                start_v = v_bundle2.vertex;
                end_v = v_bundle1.vertex;
            }
        }

        size_t seg_gidx = segment->get_graph_index();

        // Assign indices to points
        for (size_t i = 0; i < fits.size(); i++) {
            int idx = fits[i].index;
            if (i == 0) {
                // Start vertex — register in vertex_index_map keyed by fit_index
                if (start_v) {
                    int vfit_idx = start_v->fit().index;
                    vertex_index_map.emplace(vfit_idx, start_v);
                    idx = vfit_idx;
                    segment_point_index_map[{seg_gidx, i}] = idx;
                } else {
                    segment_point_index_map[{seg_gidx, i}] = idx;
                }
            } else if (i + 1 == fits.size()) {
                // End vertex — register in vertex_index_map keyed by fit_index
                if (end_v) {
                    int vfit_idx = end_v->fit().index;
                    vertex_index_map.emplace(vfit_idx, end_v);
                    idx = vfit_idx;
                    segment_point_index_map[{seg_gidx, i}] = idx;
                } else {
                    segment_point_index_map[{seg_gidx, i}] = idx;
                }
            } else {
                // Middle points
                segment_point_index_map[{seg_gidx, i}] = idx;
            }
            // Track maximum index to determine n_3D_pos
            if (idx + 1 > n_3D_pos) n_3D_pos = idx + 1;
        }
    }
    
    // std::cout << n_3D_pos << " 3D positions identified for dQ/dx fitting." << std::endl;

    if (n_3D_pos == 0) return;
    
    int n_2D_u = map_U_charge_2D.size();
    int n_2D_v = map_V_charge_2D.size();
    int n_2D_w = map_W_charge_2D.size();
    
    if (n_2D_u == 0 && n_2D_v == 0 && n_2D_w == 0) return;
    
    // Initialize Eigen matrices and vectors
    Eigen::VectorXd pos_3D(n_3D_pos), data_u_2D(n_2D_u), data_v_2D(n_2D_v), data_w_2D(n_2D_w);
    Eigen::VectorXd pred_data_u_2D(n_2D_u), pred_data_v_2D(n_2D_v), pred_data_w_2D(n_2D_w);
    Eigen::SparseMatrix<double> RU(n_2D_u, n_3D_pos);
    Eigen::SparseMatrix<double> RV(n_2D_v, n_3D_pos);
    Eigen::SparseMatrix<double> RW(n_2D_w, n_3D_pos);
    // pr_ml O349 (P): the R entries are recorded in the order the loops below find them and
    // inserted after the loops with each column's exact count reserved
    // (replay_sparse_inserts).  Unreserved inserts reallocated and moved the whole buffer
    // each time a column filled: 48 % of an FD-HD fit's CPU in close-merge refits.  Same
    // inserts, same order => the same matrices (nothing reads RU/RV/RW before the replay).
    std::vector<Eigen::Triplet<double>> RU_ins, RV_ins, RW_ins;
    
    std::vector<WireCell::Point> traj_pts(n_3D_pos);
    std::vector<double> local_dx(n_3D_pos, 0);
    std::vector<double> traj_reduced_chi2(n_3D_pos, 0);
    std::vector<int> reg_flag_u(n_3D_pos, 0), reg_flag_v(n_3D_pos, 0), reg_flag_w(n_3D_pos, 0);

    // pr_ml O299 (dqdx_face_rule, default 0 = off): the face a fit point or vertex is projected, associated,
    // flagged and lifetime-corrected in.  Off: the containing face (m_dv->contained_by), as before.  On: the face
    // the trajectory fit stored in Fit::paf (with fit_face_from_cells, the face of the point's 2-D cells, doc
    // pdvd/141 sec 3), when it is a mapped face; else the containing face.  transform->backward() with the face
    // that measured the point returns its imaging raw x whichever side of the cathode its corrected x lies on,
    // so its projection lands on its own pixels (datalane sec 6.81).
    const bool dqdx_face_rule = m_params.dqdx_face_rule > 0;
    auto dqdx_face = [&](const PR::Fit& f, const WireCell::Point& p) -> WirePlaneId {
        if (dqdx_face_rule && f.paf.first >= 0 && f.paf.second >= 0) {
            WirePlaneId w(kAllLayers, f.paf.second, f.paf.first);
            if (wpid_offsets.count(w) && wpid_slopes.count(w) && wpid_geoms.count(w)) return w;
        }
        return m_dv->contained_by(p);
    };
    
    // Initialize solution vector
    Eigen::VectorXd pos_3D_init(n_3D_pos);
    for (int i = 0; i < n_3D_pos; i++) {
        pos_3D_init(i) = 5000.0*6; // Initial guess for single MIP
    }
    
    // Fill data vectors with charge/uncertainty ratios
    {
        int n_u = 0;
        for (const auto& [coord_key, result] : map_U_charge_2D) {
            const auto& measurement = result.first;
            if (measurement.charge > 0) {
                double charge = measurement.charge;
                double charge_err = measurement.charge_err;
                double total_err = sqrt(charge_err*charge_err + (charge*rel_uncer_ind)*(charge*rel_uncer_ind) + add_uncer_ind*add_uncer_ind);
                data_u_2D(n_u) = charge / total_err;
            } else {
                data_u_2D(n_u) = 0;
            }
            // std::cout << coord_key.time << " " << coord_key.channel << " " << measurement.charge << " " << measurement.charge_err << " " << data_u_2D(n_u) << std::endl;

            n_u++;
        }
        
        int n_v = 0;
        for (const auto& [coord_key, result] : map_V_charge_2D) {
            const auto& measurement = result.first;
            if (measurement.charge > 0) {
                double charge = measurement.charge;
                double charge_err = measurement.charge_err;
                double total_err = sqrt(charge_err*charge_err + (charge*rel_uncer_ind)*(charge*rel_uncer_ind) + add_uncer_ind*add_uncer_ind);
                data_v_2D(n_v) = charge / total_err;
            } else {
                data_v_2D(n_v) = 0;
            }
            n_v++;
        }
        
        int n_w = 0;
        for (const auto& [coord_key, result] : map_W_charge_2D) {
            const auto& measurement = result.first;
            if (measurement.charge > 0) {
                double charge = measurement.charge;
                double charge_err = measurement.charge_err;
                double total_err = sqrt(charge_err*charge_err + (charge*rel_uncer_col)*(charge*rel_uncer_col) + add_uncer_col*add_uncer_col);
                data_w_2D(n_w) = charge / total_err;
            } else {
                data_w_2D(n_w) = 0;
            }
            n_w++;
        }
    }

    // Pre-build (wire, time) lookup sets keyed by (apa, face) so we don't rebuild them
    // inside the per-point loops (which would be O(n_points * n_measurements)).
    using WireTimePair = std::pair<int, int>;
    using ApaFaceKey   = std::pair<int, int>;
    std::map<ApaFaceKey, std::set<WireTimePair>> precomp_UT, precomp_VT, precomp_WT;
    for (const auto& [coord_key, result] : map_U_charge_2D) {
        for (const auto& coord2d : result.second) {
            if (coord2d.plane == kUlayer)
                precomp_UT[{coord2d.apa, coord2d.face}].insert({coord2d.wire, coord2d.time});
        }
    }
    for (const auto& [coord_key, result] : map_V_charge_2D) {
        for (const auto& coord2d : result.second) {
            if (coord2d.plane == kVlayer)
                precomp_VT[{coord2d.apa, coord2d.face}].insert({coord2d.wire, coord2d.time});
        }
    }
    for (const auto& [coord_key, result] : map_W_charge_2D) {
        for (const auto& coord2d : result.second) {
            if (coord2d.plane == kWlayer)
                precomp_WT[{coord2d.apa, coord2d.face}].insert({coord2d.wire, coord2d.time});
        }
    }
    static const std::set<WireTimePair> empty_wt_set;

    // Wire-indexed lookup: for each (apa,face), maps wire -> list of rows.
    // Lets inner loops query only wires within search_range instead of all N_2D rows.
    struct PlaneRow {
        int row;
        int wire;
        int time;
        double charge;
        double charge_err;
        int flag;
    };
    using WireRowMap = std::map<int, std::vector<PlaneRow>>;
    std::map<ApaFaceKey, WireRowMap> wire_idx_U, wire_idx_V, wire_idx_W;
    {
        int n = 0;
        for (const auto& [coord_key, result] : map_U_charge_2D) {
            for (const auto& c : result.second) {
                if (c.plane == kUlayer)
                    wire_idx_U[{c.apa, c.face}][c.wire].push_back(
                        {n, c.wire, c.time, result.first.charge, result.first.charge_err, result.first.flag});
            }
            ++n;
        }
    }
    {
        int n = 0;
        for (const auto& [coord_key, result] : map_V_charge_2D) {
            for (const auto& c : result.second) {
                if (c.plane == kVlayer)
                    wire_idx_V[{c.apa, c.face}][c.wire].push_back(
                        {n, c.wire, c.time, result.first.charge, result.first.charge_err, result.first.flag});
            }
            ++n;
        }
    }
    {
        int n = 0;
        for (const auto& [coord_key, result] : map_W_charge_2D) {
            for (const auto& c : result.second) {
                if (c.plane == kWlayer)
                    wire_idx_W[{c.apa, c.face}][c.wire].push_back(
                        {n, c.wire, c.time, result.first.charge, result.first.charge_err, result.first.flag});
            }
            ++n;
        }
    }

    // Build response matrices using cal_gaus_integral_seg
    for (const auto& ed : get_segment_edges()) {
        auto& edge_bundle = (*m_graph)[ed];
        if (!edge_bundle.segment) continue;

        auto segment = edge_bundle.segment;
        auto& fits = segment->fits();
        if (fits.empty()) continue;
        
        // Get time ticks from cluster
        int cur_ntime_ticks = 10; // Default value, should be calculated from cluster
        if (edge_bundle.segment && edge_bundle.segment->cluster()) {
            auto cluster = edge_bundle.segment->cluster();
            auto first_blob = cluster->children()[0];
            cur_ntime_ticks = first_blob->slice_index_max() - first_blob->slice_index_min();
        }

        // Cache segment_point_index_map lookups for this segment
        // S1.10/S2.D1: .at() catches missing-key bugs; key uses stable graph index
        std::vector<int> pt_idx(fits.size());
        size_t seg_gidx_lookup = segment->get_graph_index();
        for (size_t i = 0; i < fits.size(); i++) {
            pt_idx[i] = segment_point_index_map.at({seg_gidx_lookup, i});
        }

        // Fill trajectory points
        for (size_t i = 0; i < fits.size(); i++) {
            traj_pts[pt_idx[i]] = fits[i].point;
        }

        // Calculate dx values for middle points
        for (size_t i = 1; i + 1 < fits.size(); i++) {
            int idx = pt_idx[i];

            WireCell::Point prev_pos = fits[i-1].point;
            WireCell::Point curr_pos = fits[i].point;
            WireCell::Point next_pos = fits[i+1].point;

            WireCell::Point prev_mid = 0.5 * (prev_pos + curr_pos);
            WireCell::Point next_mid = 0.5 * (next_pos + curr_pos);

            double dx = (curr_pos - prev_mid).magnitude() + (curr_pos - next_mid).magnitude();
            // if (std::isnan(dx)) {
            //     std::cout << "dQ_dx_multi_fit: NaN dx at i=" << i
            //               << " curr=(" << curr_pos.x() << "," << curr_pos.y() << "," << curr_pos.z() << ")"
            //               << " prev=(" << prev_pos.x() << "," << prev_pos.y() << "," << prev_pos.z() << ")"
            //               << " next=(" << next_pos.x() << "," << next_pos.y() << "," << next_pos.z() << ")" << std::endl;
            // }
            local_dx[idx] = dx;
        }

        // Process middle points
        for (size_t i = 1; i + 1 < fits.size(); i++) {
            int idx = pt_idx[i];

            WireCell::Point prev_pos = (fits[i-1].point + fits[i].point) / 2.;
            WireCell::Point curr_pos = fits[i].point;
            WireCell::Point next_pos = (fits[i+1].point + fits[i].point) / 2.;
        
            // Create sampling points for Gaussian integration
            std::vector<double> centers_U, centers_V, centers_W, centers_T;
            std::vector<double> sigmas_T, sigmas_U, sigmas_V, sigmas_W;
            std::vector<double> weights;
            
            // Get geometry parameters
            auto test_wpid = dqdx_face(fits[i], curr_pos);   // pr_ml O299: = m_dv->contained_by(curr_pos) when off
            if (test_wpid.apa() == -1 || test_wpid.face() == -1) {
                // S5.2(c): point lies exactly on an APA boundary or outside the detector.
                // The Eigen row for this point is left unconstrained (regulariser only).
                SPDLOG_LOGGER_TRACE(s_log, "dQ_dx_multi_fit: trajectory point at ({:.2f},{:.2f},{:.2f}) has face=-1; regulariser-only constraint for this row", curr_pos.x(), curr_pos.y(), curr_pos.z());
                continue;
            }
            int apa = test_wpid.apa();
            int face = test_wpid.face();

            WirePlaneId wpid(kAllLayers, test_wpid.face(), test_wpid.apa());
            auto offset_it = wpid_offsets.find(wpid);
            auto slope_it = wpid_slopes.find(wpid);
            auto geom_it = wpid_geoms.find(wpid);

            if (offset_it == wpid_offsets.end() || slope_it == wpid_slopes.end() || geom_it == wpid_geoms.end()) continue;
            auto cluster = segment->cluster();
            const auto transform = m_pcts->pc_transform(cluster->get_scope_transform(cluster->get_default_scope()));
            double cluster_t0 = cluster->get_cluster_t0();

            auto offset_t = std::get<0>(offset_it->second);
            auto offset_u = std::get<1>(offset_it->second);
            auto offset_v = std::get<2>(offset_it->second);
            auto offset_w = std::get<3>(offset_it->second);
            auto slope_x = std::get<0>(slope_it->second);
            auto slope_yu = std::get<1>(slope_it->second).first;
            auto slope_zu = std::get<1>(slope_it->second).second;
            auto slope_yv = std::get<2>(slope_it->second).first;
            auto slope_zv = std::get<2>(slope_it->second).second;
            auto slope_yw = std::get<3>(slope_it->second).first;
            auto slope_zw = std::get<3>(slope_it->second).second;

            auto time_tick_width = std::get<0>(geom_it->second);
            auto pitch_u = std::get<1>(geom_it->second);
            auto pitch_v = std::get<2>(geom_it->second);
            auto pitch_w = std::get<3>(geom_it->second);

            // Get anode and tick information for drift time calculation
            auto anode = m_grouping->get_anode(test_wpid.apa());
            auto iface = anode->faces()[test_wpid.face()];
            // double xsign = iface->dirx();
            double xorig = iface->planes()[2]->wires().front()->center().x();  // Anode plane position
            // double tick_size = m_grouping->get_tick().at(test_wpid.apa()).at(test_wpid.face());
            double drift_speed = m_grouping->get_drift_speed().at(test_wpid.apa()).at(test_wpid.face());

            // std::cout << curr_pos << " " << prev_pos << " " << next_pos << std::endl;


            // Sample 5 points each from prev->curr and curr->next
            for (int j = 0; j < 5; j++) {
                // First half: prev -> curr
                WireCell::Point reco_pos = prev_pos + (curr_pos - prev_pos) * (j + 0.5) / 5.0;
                auto reco_pos_raw = transform->backward(reco_pos, cluster_t0, test_wpid.face(), test_wpid.apa());
                
                double central_T = offset_t + slope_x * reco_pos_raw.x();
                double central_U = offset_u + (slope_yu * reco_pos_raw.y() + slope_zu * reco_pos_raw.z());
                double central_V = offset_v + (slope_yv * reco_pos_raw.y() + slope_zv * reco_pos_raw.z());
                double central_W = offset_w + (slope_yw * reco_pos_raw.y() + slope_zw * reco_pos_raw.z());
                
                double weight = (prev_pos - curr_pos).magnitude();
                
                // Calculate drift time from drift distance
                double drift_distance = std::abs(reco_pos.x() - xorig);
                double drift_time = std::max(m_params.min_drift_time, drift_distance / drift_speed);
                double diff_sigma_L = sqrt(2 * DL * drift_time);
                double diff_sigma_T = sqrt(2 * DT * drift_time);
                
                double sigma_L   = std::hypot(diff_sigma_L, add_sigma_L) / time_tick_width;
                double sigma_T_u = std::hypot(diff_sigma_T, ind_sigma_u_T) / pitch_u;
                double sigma_T_v = std::hypot(diff_sigma_T, ind_sigma_v_T) / pitch_v;
                double sigma_T_w = std::hypot(diff_sigma_T, col_sigma_w_T) / pitch_w;

                centers_U.push_back(central_U);
                centers_V.push_back(central_V);
                centers_W.push_back(central_W);
                centers_T.push_back(central_T);
                weights.push_back(weight);
                sigmas_U.push_back(sigma_T_u);
                sigmas_V.push_back(sigma_T_v);
                sigmas_W.push_back(sigma_T_w);
                sigmas_T.push_back(sigma_L);

                // Second half: curr -> next
                reco_pos = next_pos + (curr_pos - next_pos) * (j + 0.5) / 5.0;
                reco_pos_raw = transform->backward(reco_pos, cluster_t0, test_wpid.face(), test_wpid.apa()); 

                central_T = offset_t + slope_x * reco_pos_raw.x();
                central_U = offset_u + (slope_yu * reco_pos_raw.y() + slope_zu * reco_pos_raw.z());
                central_V = offset_v + (slope_yv * reco_pos_raw.y() + slope_zv * reco_pos_raw.z());
                central_W = offset_w + (slope_yw * reco_pos_raw.y() + slope_zw * reco_pos_raw.z());
                
                weight = (next_pos - curr_pos).magnitude();
                
                // Calculate drift time from drift distance
                drift_distance = std::abs(reco_pos.x() - xorig);
                drift_time = std::max(m_params.min_drift_time, drift_distance / drift_speed);
                
                diff_sigma_L = sqrt(2 * DL * drift_time);
                diff_sigma_T = sqrt(2 * DT * drift_time);
                
            
                sigma_L   = std::hypot(diff_sigma_L, add_sigma_L) / time_tick_width;
                sigma_T_u = std::hypot(diff_sigma_T, ind_sigma_u_T) / pitch_u;
                sigma_T_v = std::hypot(diff_sigma_T, ind_sigma_v_T) / pitch_v;
                sigma_T_w = std::hypot(diff_sigma_T, col_sigma_w_T) / pitch_w;
                
                centers_U.push_back(central_U);
                centers_V.push_back(central_V);
                centers_W.push_back(central_W);
                centers_T.push_back(central_T);
                weights.push_back(weight);
                sigmas_U.push_back(sigma_T_u);
                sigmas_V.push_back(sigma_T_v);
                sigmas_W.push_back(sigma_T_w);
                sigmas_T.push_back(sigma_L);
            }
            
            // std::cout << i << " U ";
            // for (size_t idx = 0; idx < centers_U.size(); ++idx) {
            //     std::cout << centers_U[idx] << " ";
            // }
            // std::cout << std::endl;

            // std::cout << i << " V ";
            // for (size_t idx = 0; idx < centers_V.size(); ++idx) {
            //     std::cout << centers_V[idx] << " ";
            // }
            // std::cout << std::endl;

            // std::cout << i << " W ";
            // for (size_t idx = 0; idx < centers_W.size(); ++idx) {
            //     std::cout << centers_W[idx] << " ";
            // }
            // std::cout << std::endl;

            // std::cout << i << " T ";
            // for (size_t idx = 0; idx < centers_T.size(); ++idx) {
            //     std::cout << centers_T[idx] << " ";
            // }
            // std::cout << std::endl;

            // std::cout << i << " Weights ";
            // for (size_t idx = 0; idx < weights.size(); ++idx) {
            //     std::cout << weights[idx] << " ";
            // }
            // std::cout << std::endl;

            // std::cout <<i << " SU ";
            // for (size_t idx = 0; idx < sigmas_U.size(); ++idx) {
            //     std::cout << sigmas_U[idx] << " ";
            // }
            // std::cout << std::endl;

            // std::cout << i << " SV ";
            // for (size_t idx = 0; idx < sigmas_V.size(); ++idx) {
            //     std::cout << sigmas_V[idx] << " ";
            // }
            // std::cout << std::endl;

            // std::cout << i << " SW ";
            // for (size_t idx = 0; idx < sigmas_W.size(); ++idx) {
            //     std::cout << sigmas_W[idx] << " ";
            // }
            // std::cout << std::endl;

            // std::cout << i << " ST ";
            // for (size_t idx = 0; idx < sigmas_T.size(); ++idx) {
            //     std::cout << sigmas_T[idx] << " ";
            // }
            // std::cout << std::endl;

            // Fill response matrices using Gaussian integrals - U plane
            ApaFaceKey af_key = {apa, face};
            const auto& set_UT = precomp_UT.count(af_key) ? precomp_UT.at(af_key) : empty_wt_set;
            const auto& set_VT = precomp_VT.count(af_key) ? precomp_VT.at(af_key) : empty_wt_set;
            const auto& set_WT = precomp_WT.count(af_key) ? precomp_WT.at(af_key) : empty_wt_set;

            // pr_ml O798: every factor of the integrals once per time bin and once per wire bin (GausCells.h; the same bits)
            GausAxis axis_T(centers_T, sigmas_T, 0.5*cur_ntime_ticks, m_params.gaus_nsigma), axis_U(centers_U, sigmas_U, 0.5, m_params.gaus_nsigma),
                axis_V(centers_V, sigmas_V, 0.5, m_params.gaus_nsigma), axis_W(centers_W, sigmas_W, 0.5, m_params.gaus_nsigma);

            // Wire-indexed response matrix fill: iterate only wires within search_range
            const int int_sr = static_cast<int>(std::ceil(m_params.search_range));
            const double time_sr = m_params.search_range * cur_ntime_ticks;

            // U plane
            {
                auto uit = wire_idx_U.find(af_key);
                if (uit != wire_idx_U.end()) {
                    const auto& wire_map = uit->second;
                    int cw = static_cast<int>(std::round(centers_U.front()));
                    for (int dw = -int_sr; dw <= int_sr; ++dw) {
                        auto it = wire_map.find(cw + dw);
                        if (it == wire_map.end()) continue;
                        for (const auto& row : it->second) {
                            if (std::abs(row.time - centers_T.front()) > time_sr) continue;
                            double value = gaus_cell(axis_T.at(row.time), axis_U.at(row.wire), weights);
                            if (row.flag == 0 && value > 0) reg_flag_u[idx] = 1;
                            if (value > 0 && row.charge > 0 && row.flag != 0) {
                                double total_err = sqrt(row.charge_err*row.charge_err +
                                                      (row.charge*rel_uncer_ind)*(row.charge*rel_uncer_ind) +
                                                      add_uncer_ind*add_uncer_ind);
                                RU_ins.emplace_back(row.row, idx, value / total_err);
                            }
                        }
                    }
                }
            }

            // V plane
            {
                auto vit = wire_idx_V.find(af_key);
                if (vit != wire_idx_V.end()) {
                    const auto& wire_map = vit->second;
                    int cw = static_cast<int>(std::round(centers_V.front()));
                    for (int dw = -int_sr; dw <= int_sr; ++dw) {
                        auto it = wire_map.find(cw + dw);
                        if (it == wire_map.end()) continue;
                        for (const auto& row : it->second) {
                            if (std::abs(row.time - centers_T.front()) > time_sr) continue;
                            double value = gaus_cell(axis_T.at(row.time), axis_V.at(row.wire), weights);
                            if (row.flag == 0 && value > 0) reg_flag_v[idx] = 1;
                            if (value > 0 && row.charge > 0 && row.flag != 0) {
                                double total_err = sqrt(row.charge_err*row.charge_err +
                                                      (row.charge*rel_uncer_ind)*(row.charge*rel_uncer_ind) +
                                                      add_uncer_ind*add_uncer_ind);
                                RV_ins.emplace_back(row.row, idx, value / total_err);
                            }
                        }
                    }
                }
            }

            // W plane
            {
                auto wit = wire_idx_W.find(af_key);
                if (wit != wire_idx_W.end()) {
                    const auto& wire_map = wit->second;
                    int cw = static_cast<int>(std::round(centers_W.front()));
                    for (int dw = -int_sr; dw <= int_sr; ++dw) {
                        auto it = wire_map.find(cw + dw);
                        if (it == wire_map.end()) continue;
                        for (const auto& row : it->second) {
                            if (std::abs(row.time - centers_T.front()) > time_sr) continue;
                            double value = gaus_cell(axis_T.at(row.time), axis_W.at(row.wire), weights);
                            if (row.flag == 0 && value > 0) reg_flag_w[idx] = 1;
                            if (value > 0 && row.charge > 0 && row.flag != 0) {
                                double total_err = sqrt(row.charge_err*row.charge_err +
                                                      (row.charge*rel_uncer_col)*(row.charge*rel_uncer_col) +
                                                      add_uncer_col*add_uncer_col);
                                RW_ins.emplace_back(row.row, idx, value / total_err);
                            }
                        }
                    }
                }
            }
            
            // Additional checks on dead channels for segments
            if (reg_flag_u[idx] == 0) {
                for (size_t kk = 0; kk < centers_U.size(); kk++) {
                    if (set_UT.find(std::make_pair(std::round(centers_U[kk]), std::round(centers_T[kk]/cur_ntime_ticks)*cur_ntime_ticks)) == set_UT.end()) {
                        reg_flag_u[idx] = 1;
                        break;
                    }
                }
            }
            
            if (reg_flag_v[idx] == 0) {
                for (size_t kk = 0; kk < centers_V.size(); kk++) {
                     if (set_VT.find(std::make_pair(std::round(centers_V[kk]), std::round(centers_T[kk]/cur_ntime_ticks)*cur_ntime_ticks)) == set_VT.end()) {
                        reg_flag_v[idx] = 1;
                        break;
                    }
                }
            }
            
            if (reg_flag_w[idx] == 0) {
                for (size_t kk = 0; kk < centers_W.size(); kk++) {
                    if (set_WT.find(std::make_pair(std::round(centers_W[kk]), std::round(centers_T[kk]/cur_ntime_ticks)*cur_ntime_ticks)) == set_WT.end()) {
                        reg_flag_w[idx] = 1;
                        break;
                    }
                }
            }
            // std::cout << idx << " " << reg_flag_u[idx] << " " << reg_flag_v[idx] << " " << reg_flag_w[idx] << std::endl;

        }
    }


     // Calculate dx for vertices (endpoints) — key=fit_index(int), value=vertex ptr
    for (const auto& [vertex_idx, vertex] : vertex_index_map) {
        std::vector<WireCell::Point> connected_pts;
        
        WireCell::Clus::Facade::Cluster* cluster = nullptr;
        // pr_ml O299 (dqdx_face_rule on): the vertex and its segment neighbour are compared with one face rule
        // (dqdx_face).  Same face: the midpoint, as before (and as the prototype, PR3DCluster_multi_dQ_dx_fit.h
        // :460-483, always does).  A real face change: an in-face half cell of length dis_end_point_ext along the
        // segment, as dQ_dx_fit's per-face run ends do (dqdx_path_point_role, :9685-9714), instead of no link --
        // so a vertex with a segment never loses its dx and association.
        const PR::Fit& vfit_o299 = vertex->fit();   // a named reference: C++17 lambdas cannot capture a structured binding
        auto dqdx_vertex_link = [&](const PR::Fit& nb) {
            const auto fv = dqdx_face(vfit_o299, vfit_o299.point);
            const auto fn = dqdx_face(nb, nb.point);
            WireCell::Point p_link;
            if (PR::dqdx_vertex_link_point(vfit_o299.point, nb.point, fv.apa() == fn.apa() && fv.face() == fn.face(),
                                           dis_end_point_ext, p_link)) {
                connected_pts.push_back(p_link);
            }
        };
        // pr_ml O309 (dqdx_vertex_link_half_cell on, dqdx_face_rule off): today's paf test decides; equal -> the
        // midpoint (the same expression as below), different -> an in-face half cell instead of no link.
        const bool o309_half_cell = !dqdx_face_rule && m_params.dqdx_vertex_link_half_cell > 0;
        auto dqdx_vertex_link_o309 = [&](const PR::Fit& nb) {
            WireCell::Point p_link;
            if (PR::dqdx_vertex_link_o309(vfit_o299.point, nb.point, vfit_o299.paf == nb.paf, true, dis_end_point_ext, p_link)) {
                connected_pts.push_back(p_link);
            }
        };
        // Find connected segments.  Stable edge-index order: connected_pts
        // order feeds the total_dx FP sum below (and 'cluster' is last-wins),
        // so adjacency must not iterate in boost pointer order.
        auto vertex_desc = vertex->get_descriptor();
        if (vertex_desc != PR::Graph::null_vertex()) {
            for (auto edesc : PR::sorted_out_edges(vertex_desc, *m_graph)) {
                {
                    auto& edge_bundle = (*m_graph)[edesc];
                    if (edge_bundle.segment && !edge_bundle.segment->fits().empty()) {
                        auto& fits = edge_bundle.segment->fits();
                        cluster = edge_bundle.segment->cluster();

                        if (fits.size() > 1){
                        
                            // std::cout << vertex->fit().point << " " << vertex->fit().index << " " << fits.front().index << " " << fits.back().index << " " << vertex->fit().paf << " " << fits.front().paf << " " << fits.back().paf << " " << (vertex->fit().paf == fits[1].paf) << " " << (vertex->fit().paf == fits[fits.size() - 2].paf) << std::endl;

                            if (vertex->fit().index == fits.front().index) {
                                // Start point
                                if (dqdx_face_rule) dqdx_vertex_link(fits[1]);   // pr_ml O299
                                else if (o309_half_cell) dqdx_vertex_link_o309(fits[1]);   // pr_ml O309
                                else if (vertex->fit().paf == fits[1].paf) connected_pts.push_back((fits[1].point + vertex->fit().point) / 2.0);
                            } else {
                                // End point
                                if (dqdx_face_rule) dqdx_vertex_link(fits[fits.size() - 2]);   // pr_ml O299
                                else if (o309_half_cell) dqdx_vertex_link_o309(fits[fits.size() - 2]);   // pr_ml O309
                                else if (vertex->fit().paf == fits[fits.size() - 2].paf) connected_pts.push_back((fits[fits.size() - 2].point + vertex->fit().point) / 2.0);
                            }
                        }
                    }
                }
            }
        }

        // If only one connection, extend endpoint
        if (connected_pts.size() == 1) {
            WireCell::Point curr_pos = vertex->fit().point;
            WireCell::Vector raw_dir = connected_pts[0] - curr_pos;
            if (raw_dir.magnitude() > 0) {  // guard: zero vector from degenerate (zero-length) segment
                WireCell::Vector dir = raw_dir.norm();
                WireCell::Point extended = curr_pos - dir * dis_end_point_ext;
                connected_pts.push_back(extended);
            }
            // If zero-vector: don't extend; connected_pts stays size 1 with total_dx ≈ 0

            // std::cout << (connected_pts.back() - curr_pos).magnitude()/units::cm << " " << (connected_pts[0] - curr_pos).magnitude()/units::cm << std::endl;
        }

        // Skip vertex if no connected points (e.g. segment has only 1 fit point) or no cluster found
        if (connected_pts.empty() || cluster == nullptr) continue;

        // Calculate total dx
        double total_dx = 0;
        for (const auto& pt : connected_pts) {
            // std::cout << "Vertex connected point: (" << pt.x() << ", " << pt.y() << ", " << pt.z() << ")" << " " << (pt - vertex->fit().point).magnitude()/units::cm << std::endl;
            total_dx += (pt - vertex->fit().point).magnitude();
        }
        local_dx[vertex_idx] = total_dx;

        WireCell::Point curr_pos = vertex->fit().point;

        // Create sampling points for Gaussian integration
        std::vector<double> centers_U, centers_V, centers_W, centers_T;
        std::vector<double> sigmas_T, sigmas_U, sigmas_V, sigmas_W;
        std::vector<double> weights;
        
        // Get geometry parameters
        auto test_wpid = dqdx_face(vertex->fit(), curr_pos);   // pr_ml O299: = m_dv->contained_by(curr_pos) when off
        if (test_wpid.apa() == -1 || test_wpid.face() == -1) {
            // S5.2(c): point lies exactly on an APA boundary or outside the detector.
            // The Eigen row for this point is left unconstrained (regulariser only).
            SPDLOG_LOGGER_TRACE(s_log, "dQ_dx_fit: trajectory point at ({:.2f},{:.2f},{:.2f}) has face=-1; regulariser-only constraint for this row", curr_pos.x(), curr_pos.y(), curr_pos.z());
            continue;
        }
        int apa = test_wpid.apa();
        int face = test_wpid.face();

        WirePlaneId wpid(kAllLayers, test_wpid.face(), test_wpid.apa());
        auto offset_it = wpid_offsets.find(wpid);
        auto slope_it = wpid_slopes.find(wpid);
        auto geom_it = wpid_geoms.find(wpid);
        
        if (offset_it == wpid_offsets.end() || slope_it == wpid_slopes.end() || geom_it == wpid_geoms.end()) continue;
        const auto transform = m_pcts->pc_transform(cluster->get_scope_transform(cluster->get_default_scope()));
        double cluster_t0 = cluster->get_cluster_t0();

        auto offset_t = std::get<0>(offset_it->second);
        auto offset_u = std::get<1>(offset_it->second);
        auto offset_v = std::get<2>(offset_it->second);
        auto offset_w = std::get<3>(offset_it->second);
        auto slope_x = std::get<0>(slope_it->second);
        auto slope_yu = std::get<1>(slope_it->second).first;
        auto slope_zu = std::get<1>(slope_it->second).second;
        auto slope_yv = std::get<2>(slope_it->second).first;
        auto slope_zv = std::get<2>(slope_it->second).second;
        auto slope_yw = std::get<3>(slope_it->second).first;
        auto slope_zw = std::get<3>(slope_it->second).second;

        auto time_tick_width = std::get<0>(geom_it->second);
        auto pitch_u = std::get<1>(geom_it->second);
        auto pitch_v = std::get<2>(geom_it->second);
        auto pitch_w = std::get<3>(geom_it->second);

        // Get anode and tick information for drift time calculation
        auto anode = m_grouping->get_anode(test_wpid.apa());
        auto iface = anode->faces()[test_wpid.face()];
        // double xsign = iface->dirx();
        double xorig = iface->planes()[2]->wires().front()->center().x();  // Anode plane position
        // double tick_size = m_grouping->get_tick().at(test_wpid.apa()).at(test_wpid.face());
        double drift_speed = m_grouping->get_drift_speed().at(test_wpid.apa()).at(test_wpid.face());

        auto first_blob = cluster->children()[0];
        int cur_ntime_ticks = first_blob->slice_index_max() - first_blob->slice_index_min();

        for (size_t k = 0; k < connected_pts.size(); k++) {

            // std::cout << k << " " << curr_pos << " " << connected_pts[k] << std::endl;


            for (int j = 0; j < 5; j++) {
                WireCell::Point reco_pos = connected_pts[k] + (curr_pos - connected_pts[k]) * (j + 0.5) / 5.0;
            
                auto reco_pos_raw = transform->backward(reco_pos, cluster_t0, test_wpid.face(), test_wpid.apa());
                
                double central_T = offset_t + slope_x * reco_pos_raw.x();
                double central_U = offset_u + (slope_yu * reco_pos_raw.y() + slope_zu * reco_pos_raw.z());
                double central_V = offset_v + (slope_yv * reco_pos_raw.y() + slope_zv * reco_pos_raw.z());
                double central_W = offset_w + (slope_yw * reco_pos_raw.y() + slope_zw * reco_pos_raw.z());
                
                double weight = (connected_pts[k] - curr_pos).magnitude();
                
                // Calculate drift time from drift distance
                double drift_distance = std::abs(reco_pos.x() - xorig);
                double drift_time = std::max(m_params.min_drift_time, drift_distance / drift_speed);
                double diff_sigma_L = sqrt(2 * DL * drift_time);
                double diff_sigma_T = sqrt(2 * DT * drift_time);
                
                double sigma_L   = std::hypot(diff_sigma_L, add_sigma_L) / time_tick_width;
                double sigma_T_u = std::hypot(diff_sigma_T, ind_sigma_u_T) / pitch_u;
                double sigma_T_v = std::hypot(diff_sigma_T, ind_sigma_v_T) / pitch_v;
                double sigma_T_w = std::hypot(diff_sigma_T, col_sigma_w_T) / pitch_w;
                
                centers_U.push_back(central_U);
                centers_V.push_back(central_V);
                centers_W.push_back(central_W);
                centers_T.push_back(central_T);
                weights.push_back(weight);
                sigmas_U.push_back(sigma_T_u);
                sigmas_V.push_back(sigma_T_v);
                sigmas_W.push_back(sigma_T_w);
                sigmas_T.push_back(sigma_L);
            }
        }

        //  std::cout  << " U ";
        // for (size_t idx = 0; idx < centers_U.size(); ++idx) {
        //     std::cout << centers_U[idx] << " ";
        // }
        // std::cout << std::endl;

        ApaFaceKey af_key_v = {apa, face};
        const auto& set_UT = precomp_UT.count(af_key_v) ? precomp_UT.at(af_key_v) : empty_wt_set;
        const auto& set_VT = precomp_VT.count(af_key_v) ? precomp_VT.at(af_key_v) : empty_wt_set;
        const auto& set_WT = precomp_WT.count(af_key_v) ? precomp_WT.at(af_key_v) : empty_wt_set;

        GausAxis axis_T(centers_T, sigmas_T, 0.5*cur_ntime_ticks, m_params.gaus_nsigma), axis_U(centers_U, sigmas_U, 0.5, m_params.gaus_nsigma),
            axis_V(centers_V, sigmas_V, 0.5, m_params.gaus_nsigma), axis_W(centers_W, sigmas_W, 0.5, m_params.gaus_nsigma);

        // Wire-indexed response matrix fill for vertex
        const int int_sr_v = static_cast<int>(std::ceil(m_params.search_range));
        const double time_sr_v = m_params.search_range * cur_ntime_ticks;

        // U plane
        {
            auto uit = wire_idx_U.find(af_key_v);
            if (uit != wire_idx_U.end()) {
                const auto& wire_map = uit->second;
                int cw = static_cast<int>(std::round(centers_U.front()));
                for (int dw = -int_sr_v; dw <= int_sr_v; ++dw) {
                    auto it = wire_map.find(cw + dw);
                    if (it == wire_map.end()) continue;
                    for (const auto& row : it->second) {
                        if (std::abs(row.time - centers_T.front()) > time_sr_v) continue;
                        double value = gaus_cell(axis_T.at(row.time), axis_U.at(row.wire), weights);
                        if (row.flag == 0 && value > 0) reg_flag_u[vertex_idx] = 1;
                        if (value > 0 && row.charge > 0 && row.flag != 0) {
                            double total_err = sqrt(row.charge_err*row.charge_err +
                                                  (row.charge*rel_uncer_ind)*(row.charge*rel_uncer_ind) +
                                                  add_uncer_ind*add_uncer_ind);
                            RU_ins.emplace_back(row.row, vertex_idx, value / total_err);
                        }
                    }
                }
            }
        }

        // V plane
        {
            auto vit = wire_idx_V.find(af_key_v);
            if (vit != wire_idx_V.end()) {
                const auto& wire_map = vit->second;
                int cw = static_cast<int>(std::round(centers_V.front()));
                for (int dw = -int_sr_v; dw <= int_sr_v; ++dw) {
                    auto it = wire_map.find(cw + dw);
                    if (it == wire_map.end()) continue;
                    for (const auto& row : it->second) {
                        if (std::abs(row.time - centers_T.front()) > time_sr_v) continue;
                        double value = gaus_cell(axis_T.at(row.time), axis_V.at(row.wire), weights);
                        if (row.flag == 0 && value > 0) reg_flag_v[vertex_idx] = 1;
                        if (value > 0 && row.charge > 0 && row.flag != 0) {
                            double total_err = sqrt(row.charge_err*row.charge_err +
                                                  (row.charge*rel_uncer_ind)*(row.charge*rel_uncer_ind) +
                                                  add_uncer_ind*add_uncer_ind);
                            RV_ins.emplace_back(row.row, vertex_idx, value / total_err);
                        }
                    }
                }
            }
        }

        // W plane
        {
            auto wit = wire_idx_W.find(af_key_v);
            if (wit != wire_idx_W.end()) {
                const auto& wire_map = wit->second;
                int cw = static_cast<int>(std::round(centers_W.front()));
                for (int dw = -int_sr_v; dw <= int_sr_v; ++dw) {
                    auto it = wire_map.find(cw + dw);
                    if (it == wire_map.end()) continue;
                    for (const auto& row : it->second) {
                        if (std::abs(row.time - centers_T.front()) > time_sr_v) continue;
                        double value = gaus_cell(axis_T.at(row.time), axis_W.at(row.wire), weights);
                        if (row.flag == 0 && value > 0) reg_flag_w[vertex_idx] = 1;
                        if (value > 0 && row.charge > 0 && row.flag != 0) {
                            double total_err = sqrt(row.charge_err*row.charge_err +
                                                  (row.charge*rel_uncer_col)*(row.charge*rel_uncer_col) +
                                                  add_uncer_col*add_uncer_col);
                            RW_ins.emplace_back(row.row, vertex_idx, value / total_err);
                        }
                    }
                }
            }
        }

        // Additional checks on dead channels for segments
        if (reg_flag_u[vertex_idx] == 0) {
            for (size_t kk = 0; kk < centers_U.size(); kk++) {
                if (set_UT.find(std::make_pair(std::round(centers_U[kk]), std::round(centers_T[kk]/cur_ntime_ticks)*cur_ntime_ticks)) == set_UT.end()) {
                    reg_flag_u[vertex_idx] = 1;
                    break;
                }
            }
        }
        
        if (reg_flag_v[vertex_idx] == 0) {
            for (size_t kk = 0; kk < centers_V.size(); kk++) {
                    if (set_VT.find(std::make_pair(std::round(centers_V[kk]), std::round(centers_T[kk]/cur_ntime_ticks)*cur_ntime_ticks)) == set_VT.end()) {
                    reg_flag_v[vertex_idx] = 1;
                    break;
                }
            }
        }
        
        if (reg_flag_w[vertex_idx] == 0) {
            for (size_t kk = 0; kk < centers_W.size(); kk++) {
                if (set_WT.find(std::make_pair(std::round(centers_W[kk]), std::round(centers_T[kk]/cur_ntime_ticks)*cur_ntime_ticks)) == set_WT.end()) {
                    reg_flag_w[vertex_idx] = 1;
                    break;
                }
            }
        }

        // std::cout << vertex_idx << " " << reg_flag_u[vertex_idx] << " " << reg_flag_v[vertex_idx] << " " << reg_flag_w[vertex_idx] << std::endl;
    }
        
        
    // pr_ml doc 79 (P4) -- charge-clump columns.  Off (dqdx_clump_term == 0, or no
    // clumps set for this cluster) => nothing here runs and n_tot == n_3D_pos.
    // A clump is one unknown whose footprint is its 3-D points (equal weights),
    // each point's response built as an interior trajectory point's sub-sample
    // (diffusion + filter sigmas); the cell window is the point nearest the
    // clump's centre (it goes first, so .front() is it), and only the points on
    // that point's APA face take part.  A clump with no live cell is left out.
    // Columns are appended after the trajectory columns, so every existing
    // index (and keep_dqdx_response's column masks) is unchanged.
    // pr_ml O349 (P): fill RU / RV / RW from the recorded entries (see their declaration).
    replay_sparse_inserts(RU, RU_ins);
    replay_sparse_inserts(RV, RV_ins);
    replay_sparse_inserts(RW, RW_ins);
    for (auto* v : {&RU_ins, &RV_ins, &RW_ins}) std::vector<Eigen::Triplet<double>>().swap(*v);   // not read again

    int n_tot = n_3D_pos;
    std::vector<int> clump_of_col;          // column - n_3D_pos -> clump index
    std::vector<Eigen::Triplet<double>> CU_trip, CV_trip, CW_trip;
    const std::vector<std::vector<WireCell::Point>>* clumps_here = nullptr;
    if (m_params.dqdx_clump_term > 0 && m_cluster_filter) {
        auto cit = m_charge_clumps.find(m_cluster_filter);
        if (cit != m_charge_clumps.end() && !cit->second.empty()) clumps_here = &cit->second;
    }
    if (clumps_here) {
        auto cluster = m_cluster_filter;
        int cur_ntime_ticks = 10;
        if (!cluster->children().empty()) {
            auto first_blob = cluster->children()[0];
            cur_ntime_ticks = first_blob->slice_index_max() - first_blob->slice_index_min();
        }
        const auto transform = m_pcts->pc_transform(cluster->get_scope_transform(cluster->get_default_scope()));
        const double cluster_t0 = cluster->get_cluster_t0();
        const int int_sr = static_cast<int>(std::ceil(m_params.search_range));
        const double time_sr = m_params.search_range * cur_ntime_ticks;
        for (size_t ic = 0; ic < clumps_here->size(); ++ic) {
            const auto& pts = clumps_here->at(ic);
            if (pts.empty()) continue;
            WireCell::Point cen(0, 0, 0);
            for (const auto& p : pts) cen += p;
            cen = cen / double(pts.size());
            size_t iref = 0;
            for (size_t k = 1; k < pts.size(); ++k)
                if ((pts[k] - cen).magnitude() < (pts[iref] - cen).magnitude()) iref = k;
            auto ref_wpid = m_dv->contained_by(pts[iref]);
            if (ref_wpid.apa() == -1 || ref_wpid.face() == -1) continue;
            const int apa = ref_wpid.apa(), face = ref_wpid.face();
            WirePlaneId wpid(kAllLayers, face, apa);
            auto offset_it = wpid_offsets.find(wpid);
            auto slope_it = wpid_slopes.find(wpid);
            auto geom_it = wpid_geoms.find(wpid);
            if (offset_it == wpid_offsets.end() || slope_it == wpid_slopes.end() || geom_it == wpid_geoms.end()) continue;
            auto offset_t = std::get<0>(offset_it->second);
            auto offset_u = std::get<1>(offset_it->second);
            auto offset_v = std::get<2>(offset_it->second);
            auto offset_w = std::get<3>(offset_it->second);
            auto slope_x = std::get<0>(slope_it->second);
            auto slope_yu = std::get<1>(slope_it->second).first;
            auto slope_zu = std::get<1>(slope_it->second).second;
            auto slope_yv = std::get<2>(slope_it->second).first;
            auto slope_zv = std::get<2>(slope_it->second).second;
            auto slope_yw = std::get<3>(slope_it->second).first;
            auto slope_zw = std::get<3>(slope_it->second).second;
            auto time_tick_width = std::get<0>(geom_it->second);
            auto pitch_u = std::get<1>(geom_it->second);
            auto pitch_v = std::get<2>(geom_it->second);
            auto pitch_w = std::get<3>(geom_it->second);
            auto anode = m_grouping->get_anode(apa);
            auto iface = anode->faces()[face];
            double xorig = iface->planes()[2]->wires().front()->center().x();
            double drift_speed = m_grouping->get_drift_speed().at(apa).at(face);

            std::vector<double> centers_U, centers_V, centers_W, centers_T;
            std::vector<double> sigmas_T, sigmas_U, sigmas_V, sigmas_W;
            std::vector<double> weights;
            std::vector<size_t> order;
            order.push_back(iref);
            for (size_t k = 0; k < pts.size(); ++k) if (k != iref) order.push_back(k);
            for (size_t k : order) {
                const auto& reco_pos = pts[k];
                auto w = m_dv->contained_by(reco_pos);
                if (w.apa() != apa || w.face() != face) continue;
                auto reco_pos_raw = transform->backward(reco_pos, cluster_t0, face, apa);
                double drift_time = std::max(m_params.min_drift_time, std::abs(reco_pos.x() - xorig) / drift_speed);
                double diff_sigma_L = sqrt(2 * DL * drift_time);
                double diff_sigma_T = sqrt(2 * DT * drift_time);
                centers_T.push_back(offset_t + slope_x * reco_pos_raw.x());
                centers_U.push_back(offset_u + (slope_yu * reco_pos_raw.y() + slope_zu * reco_pos_raw.z()));
                centers_V.push_back(offset_v + (slope_yv * reco_pos_raw.y() + slope_zv * reco_pos_raw.z()));
                centers_W.push_back(offset_w + (slope_yw * reco_pos_raw.y() + slope_zw * reco_pos_raw.z()));
                weights.push_back(1.0);
                sigmas_T.push_back(std::hypot(diff_sigma_L, add_sigma_L) / time_tick_width);
                sigmas_U.push_back(std::hypot(diff_sigma_T, ind_sigma_u_T) / pitch_u);
                sigmas_V.push_back(std::hypot(diff_sigma_T, ind_sigma_v_T) / pitch_v);
                sigmas_W.push_back(std::hypot(diff_sigma_T, col_sigma_w_T) / pitch_w);
            }
            if (centers_T.empty()) continue;
            const int col = n_tot;
            size_t nfill = 0;
            ApaFaceKey af_key = {apa, face};
            GausAxis axis_T(centers_T, sigmas_T, 0.5*cur_ntime_ticks, m_params.gaus_nsigma);
            auto fill_plane = [&](const std::map<ApaFaceKey, WireRowMap>& widx, std::vector<double>& centers,
                                  std::vector<double>& sigmas, double rel_uncer, double add_uncer,
                                  std::vector<Eigen::Triplet<double>>& trip) {
                auto pit = widx.find(af_key);
                if (pit == widx.end()) return;
                GausAxis axis(centers, sigmas, 0.5, m_params.gaus_nsigma);
                const auto& wire_map = pit->second;
                int cw = static_cast<int>(std::round(centers.front()));
                for (int dw = -int_sr; dw <= int_sr; ++dw) {
                    auto it = wire_map.find(cw + dw);
                    if (it == wire_map.end()) continue;
                    for (const auto& row : it->second) {
                        if (std::abs(row.time - centers_T.front()) > time_sr) continue;
                        double value = gaus_cell(axis_T.at(row.time), axis.at(row.wire), weights);
                        if (value > 0 && row.charge > 0 && row.flag != 0) {
                            double total_err = sqrt(row.charge_err*row.charge_err + (row.charge*rel_uncer)*(row.charge*rel_uncer) + add_uncer*add_uncer);
                            trip.emplace_back(row.row, col, value / total_err);
                            ++nfill;
                        }
                    }
                }
            };
            const size_t nu0 = CU_trip.size(), nv0 = CV_trip.size(), nw0 = CW_trip.size();
            fill_plane(wire_idx_U, centers_U, sigmas_U, rel_uncer_ind, add_uncer_ind, CU_trip);
            fill_plane(wire_idx_V, centers_V, sigmas_V, rel_uncer_ind, add_uncer_ind, CV_trip);
            fill_plane(wire_idx_W, centers_W, sigmas_W, rel_uncer_col, add_uncer_col, CW_trip);
            if (nfill == 0) {
                CU_trip.resize(nu0); CV_trip.resize(nv0); CW_trip.resize(nw0);
                continue;
            }
            clump_of_col.push_back(static_cast<int>(ic));
            ++n_tot;
        }
        if (n_tot > n_3D_pos) {
            // append the clump columns: R -> [R | C]
            auto widen = [&](Eigen::SparseMatrix<double>& R, const std::vector<Eigen::Triplet<double>>& extra) {
                std::vector<Eigen::Triplet<double>> trip;
                trip.reserve(R.nonZeros() + extra.size());
                for (int k = 0; k < R.outerSize(); ++k)
                    for (Eigen::SparseMatrix<double>::InnerIterator it(R, k); it; ++it)
                        trip.emplace_back(it.row(), it.col(), it.value());
                trip.insert(trip.end(), extra.begin(), extra.end());
                Eigen::SparseMatrix<double> W(R.rows(), n_tot);
                W.setFromTriplets(trip.begin(), trip.end());
                R = std::move(W);
            };
            widen(RU, CU_trip); widen(RV, CV_trip); widen(RW, CW_trip);
            pos_3D_init.conservativeResize(n_tot);
            for (int i = n_3D_pos; i < n_tot; ++i) pos_3D_init(i) = 5000.0*6;
            local_dx.resize(n_tot, 0);
        }
    }

    // Build connected_vec for regularization
    std::vector<std::vector<int>> connected_vec(n_3D_pos);
    for (const auto& ed : get_segment_edges()) {
        auto& edge_bundle = (*m_graph)[ed];
        if (!edge_bundle.segment) continue;
        
        auto segment = edge_bundle.segment;
        auto& fits = segment->fits();
        if (fits.empty()) continue;
        
        // S1.10/S2.D1: .at() catches missing-key bugs; key uses stable graph index
        std::vector<int> pt_idx(fits.size());
        {
            size_t sg = segment->get_graph_index();
            for (size_t i = 0; i < fits.size(); i++) {
                pt_idx[i] = segment_point_index_map.at({sg, i});
            }
        }
        for (size_t i = 1; i + 1 < fits.size(); i++) {
            connected_vec[pt_idx[i]].push_back(pt_idx[i-1]);
            connected_vec[pt_idx[i]].push_back(pt_idx[i+1]);
        }
    }
    
    // Add vertex connections — iterate in stable fit_index order (key is int, value is vertex ptr)
    for (const auto& [vertex_idx, vertex] : vertex_index_map) {
        // Find connected segments.  Stable edge-index order: connected_vec
        // entry order feeds the F-matrix triplet accumulation (setFromTriplets
        // sums duplicates in triplet order), so adjacency must not iterate in
        // boost pointer order.
        auto vertex_desc = vertex->get_descriptor();
        if (vertex_desc != PR::Graph::null_vertex()) {
            for (auto edesc : PR::sorted_out_edges(vertex_desc, *m_graph)) {
                {
                    auto& edge_bundle = (*m_graph)[edesc];
                    if (edge_bundle.segment && !edge_bundle.segment->fits().empty()) {
                        auto& fits = edge_bundle.segment->fits();
                        // Find connected segment points
                        if (vertex_idx == fits.front().index) {
                           connected_vec[vertex_idx].push_back(fits[1].index);
                        } else if (vertex_idx == fits.back().index) {
                           connected_vec[vertex_idx].push_back(fits[fits.size() - 2].index);
                        }
                    }
                }
            }
        }
    }
    
    if (n_tot > n_3D_pos) connected_vec.resize(n_tot);   // pr_ml doc 79: clump columns have no neighbours

    // pr_ml doc 119 (O804): the points of a track's last stretch, from a point with one neighbour inwards along the only way there is
    auto last_stretch = [&](double len) {
        const size_t n = static_cast<size_t>(n_3D_pos);
        std::vector<char> near(n, 0);
        for (size_t i = 0; i < n && i < connected_vec.size(); i++) {
            if (connected_vec[i].size() != 1) continue;
            near[i] = 1;
            double way = 0;
            int before = static_cast<int>(i), at = connected_vec[i][0];
            while (at >= 0 && static_cast<size_t>(at) < n) {
                way += (traj_pts[at] - traj_pts[before]).magnitude();
                if (way > len * units::mm || connected_vec[at].size() != 2) break;
                near[at] = 1;
                const int next = connected_vec[at][0] == before ? connected_vec[at][1] : connected_vec[at][0];
                before = at;
                at = next == static_cast<int>(i) ? -1 : next;
            }
        }
        return near;
    };

    // pr_ml doc 119 (O807): dqdx_end_err_len > 0: a cell whose largest response is that of a point in a track's last stretch gets
    // an error that does not grow with its charge, for the solve alone (its row of R and of the data is scaled).  After the solve
    // the rows are put back: the predictions, their records and the chi2 keep the errors of before.
    const bool end_err = m_params.dqdx_end_err_len > 0;
    Eigen::SparseMatrix<double> RU_before, RV_before, RW_before;
    Eigen::VectorXd data_u_before, data_v_before, data_w_before;
    if (end_err) {
        RU_before = RU; RV_before = RV; RW_before = RW;
        data_u_before = data_u_2D; data_v_before = data_v_2D; data_w_before = data_w_2D;
        const auto near = last_stretch(m_params.dqdx_end_err_len);
        const double add_flat = std::max(add_uncer_ind, add_uncer_col);
        size_t n_scaled = 0;
        auto rescale = [&](const auto& plane_map, Eigen::SparseMatrix<double>& R, Eigen::VectorXd& data, double rel, double add) {
            const Eigen::Index rows = R.rows();
            std::vector<double> top(rows, 0), scale(rows, 1);
            std::vector<char> at_end(rows, 0);
            for (int k = 0; k < R.outerSize(); ++k) {
                const char mine = k < n_3D_pos ? near[k] : 0;
                for (Eigen::SparseMatrix<double>::InnerIterator it(R, k); it; ++it) {
                    if (it.value() > top[it.row()]) { top[it.row()] = it.value(); at_end[it.row()] = mine; }
                }
            }
            Eigen::Index row = 0;
            for (const auto& [coord_key, result] : plane_map) {
                const auto& m = result.first;
                if (at_end[row] && m.charge > 0 && m.flag != 0) {
                    scale[row] = flat_error_scale(m.charge, m.charge_err, m_params.rel_charge_uncer, m_params.add_charge_uncer, rel, add, add_flat);
                    data(row) *= scale[row];
                    ++n_scaled;
                }
                ++row;
            }
            for (int k = 0; k < R.outerSize(); ++k)
                for (Eigen::SparseMatrix<double>::InnerIterator it(R, k); it; ++it) it.valueRef() *= scale[it.row()];
        };
        rescale(map_U_charge_2D, RU, data_u_2D, rel_uncer_ind, add_uncer_ind);
        rescale(map_V_charge_2D, RV, data_v_2D, rel_uncer_ind, add_uncer_ind);
        rescale(map_W_charge_2D, RW, data_w_2D, rel_uncer_col, add_uncer_col);
        SPDLOG_LOGGER_DEBUG(s_log, "dQ_dx_multi_fit: {} cells at track ends with an error that does not grow", n_scaled);
    }

    // Build weight matrices and apply compact matrix analysis
    Eigen::SparseMatrix<double> MU(n_2D_u, n_2D_u), MV(n_2D_v, n_2D_v), MW(n_2D_w, n_2D_w);
    for (int k = 0; k < n_2D_u; k++) MU.insert(k, k) = 1;
    for (int k = 0; k < n_2D_v; k++) MV.insert(k, k) = 1;
    for (int k = 0; k < n_2D_w; k++) MW.insert(k, k) = 1;
    
    Eigen::SparseMatrix<double> RUT = RU.transpose();
    Eigen::SparseMatrix<double> RVT = RV.transpose();
    Eigen::SparseMatrix<double> RWT = RW.transpose();
    
    // Apply compact matrix regularization
    auto overlap_u = calculate_compact_matrix_multi(connected_vec, MU, RUT, n_2D_u, n_tot, 3.0);
    auto overlap_v = calculate_compact_matrix_multi(connected_vec, MV, RVT, n_2D_v, n_tot, 3.0);
    auto overlap_w = calculate_compact_matrix_multi(connected_vec, MW, RWT, n_2D_w, n_tot, 2.0);
    
    // for(size_t i=0;i!=connected_vec.size();i++){ 
    //     std::cout << i << " " << connected_vec.at(i).size() << " " << overlap_u.at(i).size() << " " << overlap_v.at(i).size() << " " << overlap_w.at(i).size() << std::endl;
    // }

    // Build regularization matrix using triplet accumulation (avoids repeated binary-search inserts)
    const double dead_ind_weight = m_params.dead_ind_weight;
    const double dead_col_weight = m_params.dead_col_weight;
    // The multi-track fit uses STRONGER close-wire (overlap) regularisation than
    // the single-track fit, exactly as it uses a stronger lambda below.  The
    // prototype hardcodes both pairs separately:
    //   single: close_ind 0.15 / close_col 0.45   (PR3DCluster_dQ_dx_fit.h:873-874)
    //   multi:  close_ind 0.25 / close_col 0.75   (PR3DCluster_multi_dQ_dx_fit.h:762-763)
    // i.e. x5/3 going single -> multi, alongside lambda's x8/5 (:933 -> :793).
    // m_params carries the single-track values (the config sets 0.15/0.45), so
    // scale here rather than adding a second knob -- same shape as the lambda
    // line below.  Written left-to-right so the arithmetic is FP-exact:
    // (0.15*5)/3 == 0.25 and (0.45*5)/3 == 0.75 to the last bit.
    const double close_ind_weight = m_params.close_ind_weight * 5.0 / 3.0;
    const double close_col_weight = m_params.close_col_weight * 5.0 / 3.0;

    std::vector<Eigen::Triplet<double>> F_triplets;
    F_triplets.reserve(n_3D_pos * 4);
    const size_t n3d = static_cast<size_t>(n_3D_pos);
    size_t n_close_terms = 0;   // how many overlap terms actually fire (liveness)
    size_t n_pairs = 0;
    std::vector<char> near_end(n3d, 0);
    if (m_params.dqdx_end_smooth != 1.0) near_end = last_stretch(m_params.dqdx_end_smooth_len);
    for (size_t i = 0; i < n3d; i++) {
        if (i >= connected_vec.size()) continue;

        bool flag_u = reg_flag_u[i];
        bool flag_v = reg_flag_v[i];
        bool flag_w = reg_flag_w[i];

        double weight = 0;
        if (flag_u) weight += dead_ind_weight;
        if (flag_v) weight += dead_ind_weight;
        if (flag_w) weight += dead_col_weight;

        double scaling = (connected_vec[i].size() > 2) ? 2.0 / connected_vec[i].size() : 1.0;

        for (size_t j = 0; j < connected_vec[i].size(); j++) {
            double weight1 = weight;
            int row = i;
            int col = connected_vec[i][j];

            double ou = overlap_u[i][j], ov = overlap_v[i][j], ow = overlap_w[i][j];
            // pr_ml doc 119 (O804): dqdx_end_smooth, on the overlap terms of a point with one neighbour; 1 = as before, bit for bit
            const double end = near_end[i] ? m_params.dqdx_end_smooth : 1.0;
            if (ou > m_params.overlap_th) { weight1 += end * close_ind_weight * (ou - 0.5) * (ou - 0.5); ++n_close_terms; }
            if (ov > m_params.overlap_th) { weight1 += end * close_ind_weight * (ov - 0.5) * (ov - 0.5); ++n_close_terms; }
            if (ow > m_params.overlap_th) { weight1 += end * close_col_weight * (ow - 0.5) * (ow - 0.5); ++n_close_terms; }

            double dx_norm_row = (local_dx[row] + 0.001 * units::cm) / m_params.dx_norm_length;
            double dx_norm_col = (local_dx[col] + 0.001 * units::cm) / m_params.dx_norm_length;
            F_triplets.emplace_back(row, row, -weight1 * scaling / dx_norm_row);
            F_triplets.emplace_back(row, col,  weight1 * scaling / dx_norm_col);
            ++n_pairs;
        }
    }

    SPDLOG_LOGGER_TRACE(s_log,
                        "dQ_dx_multi_fit: close-wire regulariser fired on {} of {} plane-pair terms "
                        "({} 3D positions); close_ind={} close_col={}",
                        n_close_terms, 3 * n_pairs, n_3D_pos, close_ind_weight, close_col_weight);

    Eigen::SparseMatrix<double> FMatrix(n_tot, n_tot);   // == n_3D_pos unless pr_ml doc 79 clump columns
    FMatrix.setFromTriplets(F_triplets.begin(), F_triplets.end());

    // Apply regularization strength
    double lambda = m_params.lambda*8.0/5.0; // adjusted for multi-track fitting ...
    if (!flag_dQ_dx_fit_reg) lambda *= 0.01;
    FMatrix *= lambda;
    
    Eigen::SparseMatrix<double> FMatrixT = FMatrix.transpose();

    // Solve the system
    Eigen::BiCGSTAB<Eigen::SparseMatrix<double>> solver;
    Eigen::VectorXd b = RUT * MU * data_u_2D + RVT * MV * data_v_2D + RWT * MW * data_w_2D;
    Eigen::SparseMatrix<double> A;   // RUT * MU * RU + RVT * MV * RV + RWT * MW * RW + FMatrixT * FMatrix, column by column: the same bits
    {
        const Eigen::SparseMatrix<double> LU = RUT * MU, LV = RVT * MV, LW = RWT * MW;
        sum_of_products({&LU, &LV, &LW, &FMatrixT}, {&RU, &RV, &RW, &FMatrix}, A);
    }

    if (m_params.dqdx_empty_anchor > 0) {   // pr_ml doc 119 (O804)
        std::vector<Eigen::Triplet<double>> hold;
        std::vector<double> seen(n_3D_pos, 0);
        for (int i = 0; i < n_3D_pos; ++i) {
            for (const auto* R : {&RU, &RV, &RW}) {
                for (Eigen::SparseMatrix<double>::InnerIterator it(*R, i); it; ++it) seen[i] += std::abs(it.value());
            }
        }
        // almost empty: its cells carry less than this part of what those of a typical point carry
        double least = 0;
        if (m_params.dqdx_empty_part > 0) {
            std::vector<double> some;
            for (double x : seen) if (x > 0) some.push_back(x);
            if (!some.empty()) {
                std::nth_element(some.begin(), some.begin() + some.size() / 2, some.end());
                least = m_params.dqdx_empty_part * some[some.size() / 2];
            }
        }
        for (int i = 0; i < n_3D_pos; ++i) {
            if (seen[i] > least) continue;
            const double w = lambda * m_params.dqdx_empty_anchor / ((local_dx[i] + 0.001 * units::cm) / m_params.dx_norm_length);
            hold.emplace_back(i, i, w * w);
        }
        for (const auto& t : hold) A.coeffRef(t.row(), t.col()) += t.value();   // in place: A += H makes a second matrix
        A.makeCompressed();
    }

    if (n_tot > n_3D_pos) {
        // pr_ml doc 79: a clump column has no regulariser; a ridge of 1e-9 x the mean
        // diagonal keeps BiCGSTAB's matrix non-singular.
        double dsum = 0; int dn = 0;
        for (int i = 0; i < n_3D_pos; ++i) { dsum += A.coeff(i, i); ++dn; }
        const double ridge = 1e-9 * (dn ? dsum / dn : 1.0);
        for (int i = n_3D_pos; i < n_tot; ++i) A.coeffRef(i, i) += ridge;
    }
    det_dump("dqdx_multi", A, b, pos_3D_init);
    if (det_dbg()) {
        auto hs = [](const Eigen::SparseMatrix<double>& m) {
            Eigen::SparseMatrix<double> c = m; c.makeCompressed();
            return det_fnv(c.valuePtr(), c.nonZeros());
        };
        uint64_t hp = 1469598103934665603ULL;
        for (const auto& p : traj_pts) {
            double xyz[3] = {p.x(), p.y(), p.z()};
            hp = det_fnv(xyz, 3, hp);
        }
        fprintf(stderr, "WCT_DET dqdx_cmp RU=%016lx MU=%016lx F=%016lx du=%016lx dv=%016lx dw=%016lx dx=%016lx pts=%016lx\n",
                hs(RU), hs(MU), hs(FMatrix),
                det_fnv(data_u_2D.data(), data_u_2D.size()),
                det_fnv(data_v_2D.data(), data_v_2D.size()),
                det_fnv(data_w_2D.data(), data_w_2D.size()),
                det_fnv(local_dx.data(), local_dx.size()), hp);
    }
    // doc pdvd/28: env-gated solver census (WCT_DQDX_SOLVE_CENSUS=1), log-only.
    static const bool solve_census = std::getenv("WCT_DQDX_SOLVE_CENSUS") != nullptr;
    std::chrono::steady_clock::time_point solve_t0;
    if (solve_census) solve_t0 = std::chrono::steady_clock::now();
    // pr_ml doc 87b (spd_solver > 0): CG + IncompleteCholesky first; if it fails, the
    // legacy BiCGSTAB solve below runs unchanged.  Off: spd_done stays false, and the
    // census / dump lines read the same BiCGSTAB counters as before.
    bool spd_done = false;
    long solve_iters = 0; double solve_err = 0;
    if (m_params.spd_solver > 0) {
        Eigen::VectorXd xs; long si = 0; double se = 0;
        if (spd_cg_ic_solve(A, b, pos_3D_init, m_params.spd_solver_tol, xs, si, se)) {
            pos_3D = xs; spd_done = true; solve_iters = si; solve_err = se;
            if (det_dbg()) fprintf(stderr, "WCT_DET dqdx_multi_out x=%016lx iters=%ld err=%.17g solver=cgic\n",
                                   det_fnv(pos_3D.data(), pos_3D.size()), solve_iters, solve_err);
        }
    }
    if (!spd_done) {
        solver.compute(A);
        pos_3D = solver.solveWithGuess(b, pos_3D_init);
        if (det_dbg()) fprintf(stderr, "WCT_DET dqdx_multi_out x=%016lx iters=%ld err=%.17g\n",
                               det_fnv(pos_3D.data(), pos_3D.size()), (long)solver.iterations(), solver.error());

        if (std::isnan(solver.error())) {
            pos_3D = solver.solve(b);
        }
        solve_iters = (long)solver.iterations(); solve_err = solver.error();
    }
    // pr_ml doc 110: log only.
    const double solve_tol = spd_done ? m_params.spd_solver_tol : (double) solver.tolerance();
    if (dqdx_solve_warns(solve_err, solve_tol)) {
        warn_dqdx_not_converged("multi", m_cluster_filter ? m_cluster_filter->ident() : -1, spd_done ? "CG" : "BiCGSTAB",
                                (long) A.rows(), solve_iters, solve_err, solve_tol);
    }
    if (solve_census) {
        s_log->debug("DQDX_SOLVE multi n3d={} n2d={}/{}/{} nnzA={} iters={} err={:.3g} ms={:.1f}{}",
                     n_3D_pos, n_2D_u, n_2D_v, n_2D_w, (long)A.nonZeros(), solve_iters, solve_err,
                     std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - solve_t0).count(),
                     spd_done ? " solver=cgic" : (m_params.spd_solver > 0 ? " solver=cgic_failed_bicgstab" : ""));
    }

    // doc sbnd_xin/docs/pr/108 sec 9 -- dQ/dx SYSTEM dump (debug only, env WCT_DQDX_DUMP=<path>;
    // unset => no code path).  Per 3D position: x y z, local_dx, reg flags u/v/w,
    // per-plane response column (count, sum of R values, b = R^T data), the
    // regulariser row (diag, off-diagonals), connected list with overlaps, and the
    // solution.  Same record layout on both sides.
    {
        static FILE* s_dq = [](){ const char* p = getenv("WCT_DQDX_DUMP"); return p ? fopen(p, "a") : (FILE*)0; }();
        if (s_dq) {
            Eigen::VectorXd bu = RUT * MU * data_u_2D, bv = RVT * MV * data_v_2D, bw = RWT * MW * data_w_2D;
            fprintf(s_dq, "%d dqdx call n3d=%d n2d=%d/%d/%d iters=%ld err=%.6g\n", m_traj_dump_call, (int)n_3D_pos, (int)n_2D_u, (int)n_2D_v, (int)n_2D_w, solve_iters, (double)solve_err);
            for (int k = 0; k < A.outerSize(); ++k)
                for (Eigen::SparseMatrix<double>::InnerIterator it(A, k); it; ++it)
                    fprintf(s_dq, "%d A %ld %ld %.10g\n", m_traj_dump_call, (long)it.row(), (long)it.col(), it.value());
            for (int i = 0; i < (int)n_3D_pos; ++i) fprintf(s_dq, "%d b %d %.10g %.10g\n", m_traj_dump_call, i, b(i), pos_3D_init(i));
            for (int i = 0; i < (int)n_3D_pos; ++i) {
                int cu = 0, cv = 0, cw = 0; double su = 0, sv = 0, sw = 0;
                for (Eigen::SparseMatrix<double>::InnerIterator it(RU, i); it; ++it) { ++cu; su += it.value(); }
                for (Eigen::SparseMatrix<double>::InnerIterator it(RV, i); it; ++it) { ++cv; sv += it.value(); }
                for (Eigen::SparseMatrix<double>::InnerIterator it(RW, i); it; ++it) { ++cw; sw += it.value(); }
                double fdiag = FMatrix.coeff(i, i);
                fprintf(s_dq, "%d dqdx %d %.4f %.4f %.4f %.4f %d %d %d %d %.4g %.4g %d %.4g %.4g %d %.4g %.4g %.4g %.1f %zu",
                        m_traj_dump_call, i, traj_pts[i].x()/units::cm, traj_pts[i].y()/units::cm, traj_pts[i].z()/units::cm, local_dx[i]/units::cm,
                        (int)reg_flag_u[i], (int)reg_flag_v[i], (int)reg_flag_w[i],
                        cu, su, bu(i), cv, sv, bv(i), cw, sw, bw(i), fdiag, pos_3D(i), connected_vec[i].size());
                for (size_t j = 0; j < connected_vec[i].size(); ++j)
                    fprintf(s_dq, " %d:%.2f/%.2f/%.2f:%.4g", connected_vec[i][j], overlap_u[i][j], overlap_v[i][j], overlap_w[i][j], FMatrix.coeff(i, connected_vec[i][j]));
                fprintf(s_dq, "\n");
            }
            fflush(s_dq);
        }
    }

    if (end_err) {   // pr_ml doc 119 (O807): the errors of before for all that follows
        RU = RU_before; RV = RV_before; RW = RW_before;
        data_u_2D = data_u_before; data_v_2D = data_v_before; data_w_2D = data_w_before;
    }

    // Calculate predictions
    pred_data_u_2D = RU * pos_3D;
    pred_data_v_2D = RV * pos_3D;
    pred_data_w_2D = RW * pos_3D;

    // doc pdvd/81: keep this cluster's response (see Parameters::keep_dqdx_response).
    // Row order = the map iteration order the data vectors were filled in above;
    // `scale` is that fill's total_err for a live row (charge > 0, flag != 0 --
    // the same gate fill_fitted_charge_2d applies to pred_charge), else 0.
    if (keep_response) {
        DqdxResponse resp;
        resp.cluster = m_cluster_filter;
        resp.ident = m_cluster_filter->ident();
        resp.R = {RU, RV, RW};
        resp.pos_3D = pos_3D;
        auto fill_rows = [](const std::map<CoordReadout, std::pair<ChargeMeasurement, std::set<Coord2D>>>& plane_map,
                            double rel_uncer, double add_uncer, std::vector<DqdxResponseRow>& out) {
            out.reserve(plane_map.size());
            for (const auto& [coord_key, result] : plane_map) {
                const auto& m = result.first;
                DqdxResponseRow row(coord_key);
                row.charge = m.charge;
                row.charge_err = m.charge_err;
                row.flag = m.flag;
                row.scale = (m.charge > 0 && m.flag != 0)
                    ? sqrt(m.charge_err*m.charge_err + (m.charge*rel_uncer)*(m.charge*rel_uncer) + add_uncer*add_uncer)
                    : 0.0;
                row.coords.assign(result.second.begin(), result.second.end());
                out.push_back(std::move(row));
            }
        };
        fill_rows(map_U_charge_2D, rel_uncer_ind, add_uncer_ind, resp.rows[0]);
        fill_rows(map_V_charge_2D, rel_uncer_ind, add_uncer_ind, resp.rows[1]);
        fill_rows(map_W_charge_2D, rel_uncer_col, add_uncer_col, resp.rows[2]);
        m_dqdx_responses.push_back(std::move(resp));
    }

    // Persist fitted 2D charge results
    fill_fitted_charge_2d(map_U_charge_2D, map_V_charge_2D, map_W_charge_2D,
                          pred_data_u_2D, pred_data_v_2D, pred_data_w_2D,
                          rel_uncer_ind, rel_uncer_col, add_uncer_ind, add_uncer_col);

    // Calculate reduced chi2
    traj_reduced_chi2.clear();
    // std::vector<int> traj_ndf(n_3D_pos, 0);
    
    // Calculate chi-squared contributions from U plane
    // S1.11: guard against zero predicted charge (matches guard in single-track dQ_dx_fit)
    for (int k = 0; k < RU.outerSize(); ++k) {
        double sum[3]={0,0,0};
        double sum1[3] = {0,0,0};
        for (Eigen::SparseMatrix<double>::InnerIterator it(RU, k); it; ++it) {
            if (pred_data_u_2D(it.row()) <= 0) continue;
            sum[0] += pow(data_u_2D(it.row()) - pred_data_u_2D(it.row()),2) * (it.value() * pos_3D(k) )/pred_data_u_2D(it.row());
            sum1[0] += (it.value() * pos_3D(k) )/pred_data_u_2D(it.row());
        }
        for (Eigen::SparseMatrix<double>::InnerIterator it(RV, k); it; ++it) {
            if (pred_data_v_2D(it.row()) <= 0) continue;
            sum[1] += pow(data_v_2D(it.row()) - pred_data_v_2D(it.row()),2) * (it.value() * pos_3D(k))/pred_data_v_2D(it.row());
            sum1[1] += (it.value() * pos_3D(k))/pred_data_v_2D(it.row());
        }
        for (Eigen::SparseMatrix<double>::InnerIterator it(RW, k); it; ++it) {
            if (pred_data_w_2D(it.row()) <= 0) continue;
            sum[2] += pow(data_w_2D(it.row()) - pred_data_w_2D(it.row()),2) * (it.value() * pos_3D(k))/pred_data_w_2D(it.row());
            sum1[2] += (it.value()*pos_3D(k))/pred_data_w_2D(it.row());
        }
        traj_reduced_chi2.push_back(sqrt((sum[0] + sum[1] + sum[2]/4.)/(sum1[0]+sum1[1]+sum1[2])));
    }
    
   
    
    // Update vertex and segment fit results — key=fit_index(int), value=vertex ptr
    for (const auto& [vertex_idx, vertex] : vertex_index_map) {
        if (vertex_idx >= n_3D_pos) continue;
        
        double dQ = pos_3D(vertex_idx);
        double dx = local_dx[vertex_idx];
        double reduced_chi2 = traj_reduced_chi2[vertex_idx];
        
        // Update vertex fit information
        auto& vertex_fit = vertex->fit();
        vertex_fit.dQ = dQ;
        vertex_fit.dx = dx;
        vertex_fit.reduced_chi2 = reduced_chi2;
    }
    
    for (const auto& ed : get_segment_edges()) {
        auto& edge_bundle = (*m_graph)[ed];
        if (!edge_bundle.segment) continue;

        auto segment = edge_bundle.segment;
        auto& fits = segment->fits();
        if (fits.empty()) continue;

        // Update segment fit information
        // S1.10/S2.D1: .at() catches missing-key bugs; key uses stable graph index
        std::vector<int> pt_idx(fits.size());
        {
            size_t sg = segment->get_graph_index();
            for (size_t i = 0; i < fits.size(); i++) {
                pt_idx[i] = segment_point_index_map.at({sg, i});
            }
        }
        for (size_t i = 0; i < fits.size(); i++) {
            int idx = pt_idx[i];
            if (idx >= n_3D_pos) continue;
            fits[i].dQ = pos_3D(idx);
            fits[i].dx = local_dx[idx];
            fits[i].reduced_chi2 = traj_reduced_chi2[idx];
        }
    }

    // icarus/docs/04: electron-lifetime correction of the fitted charge.  Off
    // (electron_lifetime == 0) => this block does nothing.  Applied after the
    // chi2 above, which compares the fit to the (uncorrected) measurement.
    if (clumps_here) {
        // pr_ml doc 79: the clump charges, in set_charge_clumps order (NaN: left out)
        std::vector<double> qc(clumps_here->size(), std::numeric_limits<double>::quiet_NaN());
        for (int i = n_3D_pos; i < n_tot; ++i) qc[clump_of_col[i - n_3D_pos]] = pos_3D(i);
        m_clump_charges[m_cluster_filter] = std::move(qc);
        SPDLOG_LOGGER_DEBUG(s_log, "dQ_dx_multi_fit: cluster {} clump term: {} clumps, {} with live cells", m_cluster_filter->ident(), clumps_here->size(), n_tot - n_3D_pos);
    }

    if (m_params.electron_lifetime > 0) {
        for (const auto& [vertex_idx, vertex] : vertex_index_map) {
            if (vertex_idx >= n_3D_pos) continue;
            auto& vertex_fit = vertex->fit();
            const auto wpid = dqdx_face(vertex_fit, vertex_fit.point);   // pr_ml O299: contained_by when off
            vertex_fit.dQ *= electron_lifetime_at(vertex->cluster(), vertex_fit.point, wpid.apa(), wpid.face());
        }
        for (const auto& ed : get_segment_edges()) {
            auto& edge_bundle = (*m_graph)[ed];
            if (!edge_bundle.segment) continue;
            auto segment = edge_bundle.segment;
            auto& fits = segment->fits();
            const size_t sg = segment->get_graph_index();
            for (size_t i = 0; i < fits.size(); i++) {
                auto it = segment_point_index_map.find({sg, i});
                if (it == segment_point_index_map.end() || it->second >= n_3D_pos) continue;
                const auto wpid = dqdx_face(fits[i], fits[i].point);   // pr_ml O299: contained_by when off
                fits[i].dQ *= electron_lifetime_at(segment->cluster(), fits[i].point, wpid.apa(), wpid.face());
            }
        }
    }
}


double Clus::TrackFitting::flat_error_scale(double charge, double charge_err, double rel_charge, double add_charge, double rel, double add, double add_flat)
{
    const double grow = charge * rel_charge;
    const double own = std::max(charge_err * charge_err - grow * grow, add_charge * add_charge);
    return std::sqrt((charge_err * charge_err + (charge * rel) * (charge * rel) + add * add) / (own + add_flat * add_flat));
}

double Clus::TrackFitting::electron_lifetime_factor(double drift_distance, double drift_speed, double lifetime)
{
    if (!(lifetime > 0) || !(drift_speed > 0)) return 1.0;
    return std::exp(std::abs(drift_distance) / drift_speed / lifetime);
}

double Clus::TrackFitting::electron_lifetime_for(const std::map<int, double>& by_apa, int apa, double fallback)
{
    auto it = by_apa.find(apa);
    return (it != by_apa.end() && it->second > 0) ? it->second : fallback;
}

double Clus::TrackFitting::electron_lifetime_at(const Facade::Cluster* cluster, const WireCell::Point& p, int apa, int face)
{
    if (!(m_params.electron_lifetime > 0)) return 1.0;
    // wcfm/docs/25: a cluster without a matched flash is corrected too when
    // electron_lifetime_allow_unmatched is on (light-less simulation: its
    // cluster_t0 is the true t0).  Off => this branch is never taken.
    if (m_params.electron_lifetime_allow_unmatched != 0 && cluster && !cluster->get_matched_flash()) {
        return electron_lifetime_unmatched_at(p, apa, face);
    }
    if (!cluster || apa < 0 || face < 0 || !m_grouping || !cluster->get_matched_flash()) {
        ++m_lifetime_nskip;
        return 1.0;
    }
    auto anode = m_grouping->get_anode(apa);
    if (!anode || face >= (int) anode->faces().size() || !anode->faces()[face]) {
        ++m_lifetime_nskip;
        return 1.0;
    }
    // Same anode position and drift speed as the fitter's diffusion model
    // (dQ_dx_multi_fit / dQ_dx_fit: drift_distance = |x - xorig|).
    const double xorig = anode->faces()[face]->planes()[2]->wires().front()->center().x();
    const double drift_speed = m_grouping->get_drift_speed().at(apa).at(face);
    ++m_lifetime_ncorr;
    return electron_lifetime_factor(p.x() - xorig, drift_speed,
                                    electron_lifetime_for(m_params.electron_lifetime_apa, apa, m_params.electron_lifetime));
}

double Clus::TrackFitting::electron_lifetime_unmatched_at(const WireCell::Point& p, int apa, int face)
{
    // wcfm/docs/25: electron_lifetime_at's correction for a cluster without a
    // matched flash; the same anode position, drift speed and census.
    if (apa < 0 || face < 0 || !m_grouping) {
        ++m_lifetime_nskip;
        return 1.0;
    }
    auto anode = m_grouping->get_anode(apa);
    if (!anode || face >= (int) anode->faces().size() || !anode->faces()[face]) {
        ++m_lifetime_nskip;
        return 1.0;
    }
    const double xorig = anode->faces()[face]->planes()[2]->wires().front()->center().x();
    const double drift_speed = m_grouping->get_drift_speed().at(apa).at(face);
    ++m_lifetime_ncorr;
    return electron_lifetime_factor(p.x() - xorig, drift_speed,
                                    electron_lifetime_for(m_params.electron_lifetime_apa, apa, m_params.electron_lifetime));
}

int Clus::TrackFitting::dqdx_path_point_role(int i, int n, const std::vector<std::pair<int, int>>& paf)
{
    if (i == 0) return 0;
    if (i != n - 1 && paf.at(i) != paf.at(i - 1)) return 0;   // run starts here and i+1 exists
    if (i == n - 1 || paf.at(i) != paf.at(i + 1)) return 1;   // run ends here (incl. the last point)
    if (paf.at(i) == paf.at(i - 1) && paf.at(i) == paf.at(i + 1)) return 2;
    return 3;
}

void WireCell::Clus::TrackFitting::dQ_dx_fit(double dis_end_point_ext, bool flag_dQ_dx_fit_reg) {
    if (fine_tracking_path.size() <= 1) return;
    
    // Clear output vectors
    dQ.clear();
    dx.clear();
    reduced_chi2.clear();
    
    // Update charge data for shared wires (uses existing toolkit function)
    update_dQ_dx_data();

    // Sync per-cluster charge cache with any shared-wire corrections from update_dQ_dx_data
    if (m_cluster_filter) {
        auto cit = m_cluster_charge_data.find(m_cluster_filter);
        if (cit != m_cluster_charge_data.end()) {
            for (auto& [key, meas] : cit->second) {
                auto it = m_charge_data.find(key);
                if (it != m_charge_data.end()) meas = it->second;
            }
        }
    }
    // Use per-cluster charge data when filter is set (avoids iterating full m_charge_data)
    const auto* p_charge_source = &m_charge_data;
    if (m_cluster_filter) {
        auto cit = m_cluster_charge_data.find(m_cluster_filter);
        if (cit != m_cluster_charge_data.end()) p_charge_source = &cit->second;
    }
    const auto& charge_source = *p_charge_source;

    const double DL = m_params.DL;
    const double DT = m_params.DT;
    const double col_sigma_w_T = m_params.col_sigma_w_T;
    const double ind_sigma_u_T = m_params.ind_sigma_u_T;
    const double ind_sigma_v_T = m_params.ind_sigma_v_T;
    const double rel_uncer_ind = m_params.rel_uncer_ind;
    const double rel_uncer_col = m_params.rel_uncer_col;
    const double add_uncer_ind = m_params.add_uncer_ind;
    const double add_uncer_col = m_params.add_uncer_col;
    const double add_sigma_L = m_params.add_sigma_L;

    // doc pdvd/28 round 2 (T2): this function used to build three
    // std::map<CoordReadout, pair<measurement, std::set<Coord2D>>> over EVERY
    // 2D cell of the loaded cluster -- up to ~90k rows and ~4 heap nodes per
    // row, rebuilt and torn down for every segment fitted (22 % of PDVD
    // 039349/7).  The same rows now live in flat per-plane tables in the same
    // CoordReadout order, with the per-row wires as a range of one shared
    // Coord2D vector in std::set order.  Row indices, response matrices,
    // regularisation flags and the product map are identical; only the
    // containers changed.  Exact; no knob.
    std::vector<Coord2D> row_coords;
    std::array<std::vector<DqdxRow>, 3> plane_rows;
    build_dqdx_rows(charge_source, plane_rows, row_coords);

    SPDLOG_LOGGER_TRACE(s_log, "dQ/dx: U={} V={} W={}", plane_rows[0].size(), plane_rows[1].size(), plane_rows[2].size());
    // for (const auto& [coord_key, result] : map_U_charge_2D) {
    //     std::cout << "CoordReadout: APA=" << coord_key.apa
    //               << ", Time=" << coord_key.time
    //               << ", Channel=" << coord_key.channel << std::endl;
    //     const auto& measurement = result.first;
    //     std::cout << "  Charge: " << measurement.charge
    //               << ", ChargeErr: " << measurement.charge_err
    //               << ", Flag: " << measurement.flag << std::endl;
    //     std::cout << "  Associated Coord2D set size: " << result.second.size() << std::endl;
    //     for (const auto& coord2d : result.second) {
    //         std::cout << "    Coord2D: APA=" << coord2d.apa
    //                   << ", Face=" << coord2d.face
    //                   << ", Time=" << coord2d.time
    //                   << ", Wire=" << coord2d.wire
    //                   << ", Channel=" << coord2d.channel
    //                   << ", Plane=" << coord2d.plane << std::endl;
    //     }
    // }


    int n_3D_pos = fine_tracking_path.size();
    // need to separate measurements into U, V, W and form separate matrices ... 
    // need to store measurement --> U, V, W --> measurements
    int n_2D_u = plane_rows[0].size();
    int n_2D_v = plane_rows[1].size();
    int n_2D_w = plane_rows[2].size();
    
    if (n_2D_u == 0 && n_2D_v == 0 && n_2D_w == 0) return;
    
    // // Initialize Eigen matrices and vectors
    Eigen::VectorXd pos_3D(n_3D_pos), data_u_2D(n_2D_u), data_v_2D(n_2D_v), data_w_2D(n_2D_w);
    Eigen::VectorXd pred_data_u_2D(n_2D_u), pred_data_v_2D(n_2D_v), pred_data_w_2D(n_2D_w);
    
    Eigen::SparseMatrix<double> RU(n_2D_u, n_3D_pos);
    Eigen::SparseMatrix<double> RV(n_2D_v, n_3D_pos);
    Eigen::SparseMatrix<double> RW(n_2D_w, n_3D_pos);
    
    Eigen::VectorXd pos_3D_init(n_3D_pos);
    // doc pdvd/56 T4: these are the TrackFitting MEMBER vectors (declared
    // beside dQ/dx/pu/pv/pw), not a function-local shadow -- do_single_tracking
    // reads them back after this function returns, the same way it already
    // reads dQ/dx/pu/pv/pw/pt/paf/reduced_chi2.  dQ_dx_multi_fit keeps its own
    // unrelated local of the same name; untouched.
    reg_flag_u.assign(n_3D_pos, 0);
    reg_flag_v.assign(n_3D_pos, 0);
    reg_flag_w.assign(n_3D_pos, 0);


    // Initialize solution vector
    for (int i = 0; i < n_3D_pos; i++) {
        pos_3D_init(i) = 50000.0; // Initial guess
    }
    
    // Fill data vectors with charge/uncertainty ratios
    {
        int n_u = 0;
        for (const auto& row : plane_rows[0]) {
            const auto& measurement = row.meas;
            if (measurement.charge >0) {
                double charge = measurement.charge;
                double charge_err = measurement.charge_err;
                double total_err = sqrt(pow(charge_err, 2) + pow(charge * rel_uncer_ind, 2) + pow(add_uncer_ind, 2));
                data_u_2D(n_u) = charge / total_err;
            } else {
                data_u_2D(n_u) = 0;
            }
            // std::cout << coord_key.time << " " << coord_key.channel << " " << measurement.charge << " " << measurement.charge_err << " " << data_u_2D(n_u) << std::endl;
            n_u++;
        }
        int n_v = 0;
        for (const auto& row : plane_rows[1]) {
            const auto& measurement = row.meas;
            if (measurement.charge >0) {
                double charge = measurement.charge;
                double charge_err = measurement.charge_err;
                double total_err = sqrt(pow(charge_err, 2) + pow(charge * rel_uncer_ind, 2) + pow(add_uncer_ind, 2));
                data_v_2D(n_v) = charge / total_err;
            } else {
                data_v_2D(n_v) = 0;
            }
            n_v++;
        }
        int n_w = 0;
        for (const auto& row : plane_rows[2]) {
            const auto& measurement = row.meas;
            if (measurement.charge >0) {
                double charge = measurement.charge;
                double charge_err = measurement.charge_err;
                double total_err = sqrt(charge_err*charge_err + (charge*rel_uncer_col)*(charge*rel_uncer_col) + add_uncer_col*add_uncer_col);
                data_w_2D(n_w) = charge / total_err;
            } else {
                data_w_2D(n_w) = 0;
            }
            n_w++;
        }
    }
    
    // Calculate dx values (path segment lengths)
    dx.resize(n_3D_pos);
    for (int i = 0; i < n_3D_pos; i++) {
        WireCell::Point prev_rec_pos, next_rec_pos;
        WireCell::Point curr_rec_pos = fine_tracking_path.at(i).first;

        // if (i!=0) std::cout << i << " TTT " << (paf.at(i) == paf.at(i-1)) << std::endl;

        const int role = dqdx_path_point_role(i, n_3D_pos, paf);
        if (role == 0) {
            // First point (of an (apa,face) run): extrapolate backward
            if (n_3D_pos > 1) {
                WireCell::Point next_point = fine_tracking_path.at(i+1).first;
                WireCell::Vector dir = next_point - curr_rec_pos;
                double length = dir.magnitude();
                if (length > 0) {
                    prev_rec_pos = curr_rec_pos - (dir / length) * dis_end_point_ext;
                } else {
                    prev_rec_pos = curr_rec_pos;
                }
                next_rec_pos = (curr_rec_pos + next_point) * 0.5;
            } else {
                prev_rec_pos = curr_rec_pos;
                next_rec_pos = curr_rec_pos;
            }
        } else if (role == 1) {
            // Last point (of an (apa,face) run): extrapolate forward
            WireCell::Point prev_point = fine_tracking_path.at(i-1).first;
            WireCell::Vector dir = curr_rec_pos - prev_point;
            double length = dir.magnitude();
            if (length > 0) {
                next_rec_pos = curr_rec_pos + (dir / length) * dis_end_point_ext;
            } else {
                next_rec_pos = curr_rec_pos;
            }
            prev_rec_pos = (curr_rec_pos + prev_point) * 0.5;
        } else if (role == 2) {
            // Middle point
            prev_rec_pos = (curr_rec_pos + fine_tracking_path.at(i-1).first) * 0.5;
            next_rec_pos = (curr_rec_pos + fine_tracking_path.at(i+1).first) * 0.5;
        }else {
            // Default case (should not happen)
            prev_rec_pos = curr_rec_pos;
            next_rec_pos = curr_rec_pos;
        }
        
        dx[i] = (curr_rec_pos - prev_rec_pos).magnitude() + (curr_rec_pos - next_rec_pos).magnitude();

        // std::cout << i << " " << dx[i] << std::endl;
    }
    
    // The per-(apa,face) (wire, time) cell sets of each plane, used below only
    // for membership tests: sorted+unique vectors answer exactly what the
    // std::set<pair<int,int>> they replace answered.
    using WireTimePair = std::pair<int, int>;
    using ApaFaceKey   = std::pair<int, int>;
    std::array<std::map<ApaFaceKey, std::vector<WireTimePair>>, 3> cells_wt;
    for (int p = 0; p < 3; ++p) {
        const WirePlaneLayer_t layer = (p == 0) ? kUlayer : (p == 1) ? kVlayer : kWlayer;
        for (const auto& row : plane_rows[p]) {
            for (uint32_t ci = row.c0; ci < row.c1; ++ci) {
                const auto& coord2d = row_coords[ci];
                if (coord2d.plane == layer)
                    cells_wt[p][{coord2d.apa, coord2d.face}].push_back({coord2d.wire, coord2d.time});
            }
        }
        for (auto& [af, cells] : cells_wt[p]) {
            std::sort(cells.begin(), cells.end());
            cells.erase(std::unique(cells.begin(), cells.end()), cells.end());
        }
    }
    static const std::vector<WireTimePair> empty_wt_set;
    auto has_cell = [](const std::vector<WireTimePair>& cells, const WireTimePair& wt) {
        return std::binary_search(cells.begin(), cells.end(), wt);
    };

    // Wire-indexed lookup, as in dQ_dx_multi_fit: for each (apa,face),
    // wire -> rows carrying the 2D-measurement row index and its charge.
    // The response-matrix fill below visits only wires near each trajectory
    // point instead of re-walking every 2D measurement per point -- the
    // full-map scan was O(n_3D_pos * n_2D) and dominated the STM tagger
    // (42.6% of the PR job on SBND evt 287517, doc 54).
    struct PlaneRow {
        int row;
        int wire;
        int time;
        double charge;
        double charge_err;
        int flag;
    };
    using WireRowMap = std::map<int, std::vector<PlaneRow>>;
    std::map<ApaFaceKey, WireRowMap> wire_idx_U, wire_idx_V, wire_idx_W;
    {
        auto index_plane = [&](const std::vector<DqdxRow>& rows, WirePlaneLayer_t layer,
                               std::map<ApaFaceKey, WireRowMap>& wire_idx) {
            int n = 0;
            for (const auto& row : rows) {
                for (uint32_t ci = row.c0; ci < row.c1; ++ci) {
                    const auto& c = row_coords[ci];
                    if (c.plane == layer)
                        wire_idx[{c.apa, c.face}][c.wire].push_back(
                            {n, c.wire, c.time, row.meas.charge, row.meas.charge_err, row.meas.flag});
                }
                ++n;
            }
        };
        index_plane(plane_rows[0], kUlayer, wire_idx_U);
        index_plane(plane_rows[1], kVlayer, wire_idx_V);
        index_plane(plane_rows[2], kWlayer, wire_idx_W);
    }

    // Build response matrices using geometry information
    for (int i = 0; i < n_3D_pos; i++) {
        WireCell::Point curr_rec_pos = fine_tracking_path.at(i).first;
        auto segment = fine_tracking_path.at(i).second;
        auto cluster = segment->cluster();
        const auto transform = m_pcts->pc_transform(cluster->get_scope_transform(cluster->get_default_scope()));
        double cluster_t0 = cluster->get_cluster_t0();
        // S1.13: guard against empty cluster; S1.14: guard degenerate slice width
        if (cluster->children().empty()) continue;
        auto first_blob = cluster->children()[0];
        int cur_ntime_ticks = first_blob->slice_index_max() - first_blob->slice_index_min();
        if (cur_ntime_ticks <= 0) cur_ntime_ticks = 1;

        int apa = paf.at(i).first;
        int face = paf.at(i).second;
                
        WirePlaneId wpid_key(kAllLayers, face, apa);
        
        // Get geometry parameters from wpid_offsets and wpid_slopes
        auto offset_it = wpid_offsets.find(wpid_key);
        auto slope_it = wpid_slopes.find(wpid_key);
        auto geom_it = wpid_geoms.find(wpid_key);
        
        if (offset_it == wpid_offsets.end() || slope_it == wpid_slopes.end() || geom_it == wpid_geoms.end()) continue;
        
        double offset_t = std::get<0>(offset_it->second);
        double offset_u = std::get<1>(offset_it->second);
        double offset_v = std::get<2>(offset_it->second);
        double offset_w = std::get<3>(offset_it->second);
        
        double slope_x = std::get<0>(slope_it->second);
        auto slope_yu = std::get<1>(slope_it->second).first;
        auto slope_zu = std::get<1>(slope_it->second).second;
        auto slope_yv = std::get<2>(slope_it->second).first;
        auto slope_zv = std::get<2>(slope_it->second).second;
        auto slope_yw = std::get<3>(slope_it->second).first;
        auto slope_zw = std::get<3>(slope_it->second).second;
        
        double time_tick_width = std::get<0>(geom_it->second);
        double pitch_u = std::get<1>(geom_it->second);
        double pitch_v = std::get<2>(geom_it->second);
        double pitch_w = std::get<3>(geom_it->second);

        // Get anode and tick information for drift time calculation
        auto anode = m_grouping->get_anode(apa);
        auto iface = anode->faces()[face];
        // double xsign = iface->dirx();
        double xorig = iface->planes()[2]->wires().front()->center().x();  // Anode plane position
        // double tick_size = m_grouping->get_tick().at(apa).at(face);
        double drift_speed = m_grouping->get_drift_speed().at(apa).at(face);

        
        // Calculate previous and next positions for Gaussian integration
        WireCell::Point prev_rec_pos, next_rec_pos;
        const int role = dqdx_path_point_role(i, n_3D_pos, paf);
        if (role == 0) {
            if (n_3D_pos > 1) {
                WireCell::Point next_point = fine_tracking_path.at(i+1).first;
                next_rec_pos = (curr_rec_pos + next_point) * 0.5;
                WireCell::Vector dir = next_point - curr_rec_pos;
                double length = dir.magnitude();
                if (length > 0) {
                    prev_rec_pos = curr_rec_pos - (dir / length) * dis_end_point_ext;
                } else {
                    prev_rec_pos = curr_rec_pos;
                }
            } else {
                prev_rec_pos = next_rec_pos = curr_rec_pos;
            }
        } else if (role == 1) {
            WireCell::Point prev_point = fine_tracking_path.at(i-1).first;
            prev_rec_pos = (curr_rec_pos + prev_point) * 0.5;
            WireCell::Vector dir = curr_rec_pos - prev_point;
            double length = dir.magnitude();
            if (length > 0) {
                next_rec_pos = curr_rec_pos + (dir / length) * dis_end_point_ext;
            } else {
                next_rec_pos = curr_rec_pos;
            }
        } else if (role == 2) {
            prev_rec_pos = (curr_rec_pos + fine_tracking_path.at(i-1).first) * 0.5;
            next_rec_pos = (curr_rec_pos + fine_tracking_path.at(i+1).first) * 0.5;
        }else{
            prev_rec_pos = curr_rec_pos;
            next_rec_pos = curr_rec_pos;
        }
        
        // Create Gaussian integration points and weights
        std::vector<double> centers_U, centers_V, centers_W, centers_T;
        std::vector<double> sigmas_U, sigmas_V, sigmas_W, sigmas_T;
        std::vector<double> weights;
        
        // Sample 5 points along each half-segment
        for (int j = 0; j < 5; j++) {
            // First half (prev to curr)
            WireCell::Point reco_pos = prev_rec_pos + (curr_rec_pos - prev_rec_pos) * (j + 0.5) / 5.0;
            // find out the raw position ...
            auto reco_pos_raw = transform->backward(reco_pos, cluster_t0, face, apa);

            double central_T = offset_t + slope_x * reco_pos_raw.x();
            double central_U = offset_u + (slope_yu * reco_pos_raw.y() + slope_zu * reco_pos_raw.z());
            double central_V = offset_v + (slope_yv * reco_pos_raw.y() + slope_zv * reco_pos_raw.z());
            double central_W = offset_w + (slope_yw * reco_pos_raw.y() + slope_zw * reco_pos_raw.z());
            double weight = (curr_rec_pos - prev_rec_pos).magnitude();
            
            // Calculate drift time from drift distance
            double drift_distance = std::abs(reco_pos.x() - xorig);
            double drift_time = std::max(m_params.min_drift_time, drift_distance / drift_speed);
            double diff_sigma_L = sqrt(2 * DL * drift_time);
            double diff_sigma_T = sqrt(2 * DT * drift_time);
            
            double sigma_L = sqrt(pow(diff_sigma_L, 2) + pow(add_sigma_L, 2)) / time_tick_width;
            double sigma_T_u = sqrt(pow(diff_sigma_T, 2) + pow(ind_sigma_u_T, 2)) / pitch_u;
            double sigma_T_v = sqrt(pow(diff_sigma_T, 2) + pow(ind_sigma_v_T, 2)) / pitch_v;
            double sigma_T_w = sqrt(pow(diff_sigma_T, 2) + pow(col_sigma_w_T, 2)) / pitch_w;
            
            centers_U.push_back(central_U);
            centers_V.push_back(central_V);
            centers_W.push_back(central_W);
            centers_T.push_back(central_T);
            weights.push_back(weight);
            sigmas_U.push_back(sigma_T_u);
            sigmas_V.push_back(sigma_T_v);
            sigmas_W.push_back(sigma_T_w);
            sigmas_T.push_back(sigma_L);
            
            // Second half (curr to next)
            reco_pos = next_rec_pos + (curr_rec_pos - next_rec_pos) * (j + 0.5) / 5.0;
            reco_pos_raw = transform->backward(reco_pos, cluster_t0, face, apa);

            central_T = offset_t + slope_x * reco_pos_raw.x();
            central_U = offset_u + (slope_yu * reco_pos_raw.y() + slope_zu * reco_pos_raw.z());
            central_V = offset_v + (slope_yv * reco_pos_raw.y() + slope_zv * reco_pos_raw.z());
            central_W = offset_w + (slope_yw * reco_pos_raw.y() + slope_zw * reco_pos_raw.z());
            weight = (curr_rec_pos - next_rec_pos).magnitude();

            // Calculate drift time from drift distance
            drift_distance = std::abs(reco_pos.x() - xorig);
            drift_time = std::max(m_params.min_drift_time, drift_distance / drift_speed);
            diff_sigma_L = sqrt(2 * DL * drift_time);
            diff_sigma_T = sqrt(2 * DT * drift_time);

            // std::cout << drift_time << " " << DL << " " << DT << " " << diff_sigma_L << " " << diff_sigma_T << std::endl;


            sigma_L = sqrt(pow(diff_sigma_L, 2) + pow(add_sigma_L, 2)) / time_tick_width;
            sigma_T_u = sqrt(pow(diff_sigma_T, 2) + pow(ind_sigma_u_T, 2)) / pitch_u;
            sigma_T_v = sqrt(pow(diff_sigma_T, 2) + pow(ind_sigma_v_T, 2)) / pitch_v;
            sigma_T_w = sqrt(pow(diff_sigma_T, 2) + pow(col_sigma_w_T, 2)) / pitch_w;
            
            centers_U.push_back(central_U);
            centers_V.push_back(central_V);
            centers_W.push_back(central_W);
            centers_T.push_back(central_T);
            weights.push_back(weight);
            sigmas_U.push_back(sigma_T_u);
            sigmas_V.push_back(sigma_T_v);
            sigmas_W.push_back(sigma_T_w);
            sigmas_T.push_back(sigma_L);
        }

        // std::cout << i << " U ";
        // for (size_t idx = 0; idx < centers_U.size(); ++idx) {
        //     std::cout << centers_U[idx] << " ";
        // }
        // std::cout << std::endl;

        // std::cout << i << " V ";
        // for (size_t idx = 0; idx < centers_V.size(); ++idx) {
        //     std::cout << centers_V[idx] << " ";
        // }
        // std::cout << std::endl;

        // std::cout << i << " W ";
        // for (size_t idx = 0; idx < centers_W.size(); ++idx) {
        //     std::cout << centers_W[idx] << " ";
        // }
        // std::cout << std::endl;

        // std::cout << i << " T ";
        // for (size_t idx = 0; idx < centers_T.size(); ++idx) {
        //     std::cout << centers_T[idx] << " ";
        // }
        // std::cout << std::endl;

        // std::cout << i << " Weights ";
        // for (size_t idx = 0; idx < weights.size(); ++idx) {
        //     std::cout << weights[idx] << " ";
        // }
        // std::cout << std::endl;

        // std::cout <<i << " SU ";
        // for (size_t idx = 0; idx < sigmas_U.size(); ++idx) {
        //     std::cout << sigmas_U[idx] << " ";
        // }
        // std::cout << std::endl;

        // std::cout << i << " SV ";
        // for (size_t idx = 0; idx < sigmas_V.size(); ++idx) {
        //     std::cout << sigmas_V[idx] << " ";
        // }
        // std::cout << std::endl;

        // std::cout << i << " SW ";
        // for (size_t idx = 0; idx < sigmas_W.size(); ++idx) {
        //     std::cout << sigmas_W[idx] << " ";
        // }
        // std::cout << std::endl;

        // std::cout << i << " ST ";
        // for (size_t idx = 0; idx < sigmas_T.size(); ++idx) {
        //     std::cout << sigmas_T[idx] << " ";
        // }
        // std::cout << std::endl;

        // Fill response matrices using Gaussian integration
        ApaFaceKey af_key = {apa, face};
        const auto& set_UT = cells_wt[0].count(af_key) ? cells_wt[0].at(af_key) : empty_wt_set;
        const auto& set_VT = cells_wt[1].count(af_key) ? cells_wt[1].at(af_key) : empty_wt_set;
        const auto& set_WT = cells_wt[2].count(af_key) ? cells_wt[2].at(af_key) : empty_wt_set;

        // Wire-indexed response-matrix fill: for each plane visit only the
        // wires inside the search window (wire_idx_* built once above), then
        // re-apply the ORIGINAL window predicate verbatim on each candidate.
        // The enumerated wire range is a superset of the predicate's, so the
        // accepted rows -- hence RU/RV/RW and reg_flag_* -- are identical to
        // the full-map scan this replaces.  Row visiting order can differ,
        // which Eigen absorbs: SparseMatrix::insert keeps each column's
        // storage row-sorted, so the assembled matrices are bit-identical.
        {
            auto uit = wire_idx_U.find(af_key);
            if (uit != wire_idx_U.end()) {
                const auto& wire_map = uit->second;
                const double wc = centers_U.front();
                const double sr = m_params.search_range;
                auto it_lo = wire_map.lower_bound(static_cast<int>(std::floor(wc - sr)));
                auto it_hi = wire_map.upper_bound(static_cast<int>(std::ceil(wc + sr)));
                for (auto wit = it_lo; wit != it_hi; ++wit) {
                    for (const auto& prow : wit->second) {
                        int wire = prow.wire;
                        int time = prow.time;
                        if (abs(wire - centers_U.front()) <= m_params.search_range && abs(time - centers_T.front()) <= m_params.search_range * cur_ntime_ticks) {
                            double value = cal_gaus_integral_seg(time, wire, centers_T, sigmas_T, centers_U, sigmas_U, weights, 0, m_params.gaus_nsigma, cur_ntime_ticks);

                            if (prow.flag == 0 && value > 0) reg_flag_u[i] = 1; // Dead channel

                            if (value > 0 && prow.charge > 0 && prow.flag != 0) {
                                double charge = prow.charge;
                                double charge_err = prow.charge_err;
                                double total_err = sqrt(pow(charge_err, 2) + pow(charge * rel_uncer_ind, 2) + pow(add_uncer_ind, 2));
                                RU.insert(prow.row, i) = value / total_err;
                            }
                        }
                    }
                }
            }
        }
        {
            auto vit_af = wire_idx_V.find(af_key);
            if (vit_af != wire_idx_V.end()) {
                const auto& wire_map = vit_af->second;
                const double wc = centers_V.front();
                const double sr = m_params.search_range;
                auto it_lo = wire_map.lower_bound(static_cast<int>(std::floor(wc - sr)));
                auto it_hi = wire_map.upper_bound(static_cast<int>(std::ceil(wc + sr)));
                for (auto wit = it_lo; wit != it_hi; ++wit) {
                    for (const auto& prow : wit->second) {
                        int wire = prow.wire;
                        int time = prow.time;
                        if (abs(wire - centers_V.front()) <= m_params.search_range && abs(time - centers_T.front()) <= m_params.search_range * cur_ntime_ticks) {
                            double value = cal_gaus_integral_seg(time, wire, centers_T, sigmas_T, centers_V, sigmas_V, weights, 0, m_params.gaus_nsigma, cur_ntime_ticks);

                            if (prow.flag == 0 && value > 0) reg_flag_v[i] = 1; // Dead channel

                            if (value > 0 && prow.charge > 0 && prow.flag != 0) {
                                double charge = prow.charge;
                                double charge_err = prow.charge_err;
                                double total_err = sqrt(pow(charge_err, 2) + pow(charge * rel_uncer_ind, 2) + pow(add_uncer_ind, 2));
                                RV.insert(prow.row, i) = value / total_err;
                            }
                        }
                    }
                }
            }
        }
        {
            auto wit_af = wire_idx_W.find(af_key);
            if (wit_af != wire_idx_W.end()) {
                const auto& wire_map = wit_af->second;
                const double wc = centers_W.front();
                const double sr = m_params.search_range;
                auto it_lo = wire_map.lower_bound(static_cast<int>(std::floor(wc - sr)));
                auto it_hi = wire_map.upper_bound(static_cast<int>(std::ceil(wc + sr)));
                for (auto wit = it_lo; wit != it_hi; ++wit) {
                    for (const auto& prow : wit->second) {
                        int wire = prow.wire;
                        int time = prow.time;
                        if (abs(wire - centers_W.front()) <= m_params.search_range && abs(time - centers_T.front()) <= m_params.search_range * cur_ntime_ticks) {
                            double value = cal_gaus_integral_seg(time, wire, centers_T, sigmas_T, centers_W, sigmas_W, weights, 0, m_params.gaus_nsigma, cur_ntime_ticks);

                            if (prow.flag == 0 && value > 0) reg_flag_w[i] = 1; // Dead channel

                            if (value > 0 && prow.charge > 0 && prow.flag != 0) {
                                double charge = prow.charge;
                                double charge_err = prow.charge_err;
                                double total_err = sqrt(charge_err*charge_err + (charge*rel_uncer_col)*(charge*rel_uncer_col) + add_uncer_col*add_uncer_col);
                                RW.insert(prow.row, i) = value / total_err;
                            }
                        }
                    }
                }
            }
        }


        // Additional dead channel checks
        if (reg_flag_u[i] == 0) { // apa, face
            for (size_t kk = 0; kk < centers_U.size(); kk++) {
                if (!has_cell(set_UT, std::make_pair(std::round(centers_U[kk]), std::round(centers_T[kk]/cur_ntime_ticks)*cur_ntime_ticks))) {
                    reg_flag_u[i] = 1;
                    break;
                }
            }
        }
        if (reg_flag_v[i] == 0) { // apa, face
            for (size_t kk = 0; kk < centers_V.size(); kk++) {
                if (!has_cell(set_VT, std::make_pair(std::round(centers_V[kk]), std::round(centers_T[kk]/cur_ntime_ticks)*cur_ntime_ticks))) {
                    reg_flag_v[i] = 1;
                    break;
                }
            }
        }
        if (reg_flag_w[i] == 0) { // apa, face
            for (size_t kk = 0; kk < centers_W.size(); kk++) {
                if (!has_cell(set_WT, std::make_pair(std::round(centers_W[kk]), std::round(centers_T[kk]/cur_ntime_ticks)*cur_ntime_ticks))) {
                    reg_flag_w[i] = 1;
                    break;
                }
            }
        }
        // std::cout << i << " " << reg_flag_u[i] << " " << reg_flag_v[i] << " " << reg_flag_w[i] << std::endl;

    }
    
    // Calculate compact matrices for overlap analysis
    Eigen::SparseMatrix<double> RUT = RU.transpose();
    Eigen::SparseMatrix<double> RVT = RV.transpose();
    Eigen::SparseMatrix<double> RWT = RW.transpose();
    
    Eigen::SparseMatrix<double> MU(n_2D_u, n_2D_u), MV(n_2D_v, n_2D_v), MW(n_2D_w, n_2D_w);
    for (int k = 0; k < n_2D_u; k++) MU.insert(k, k) = 1;
    for (int k = 0; k < n_2D_v; k++) MV.insert(k, k) = 1;
    for (int k = 0; k < n_2D_w; k++) MW.insert(k, k) = 1;
    
    // std::cout << "U: " << std::endl;
    std::vector<std::pair<double, double>> overlap_u = calculate_compact_matrix(MU, RUT, n_2D_u, n_3D_pos, 3);
    // std::cout << "V: " <<std::endl;
    std::vector<std::pair<double, double>> overlap_v = calculate_compact_matrix(MV, RVT, n_2D_v, n_3D_pos, 3);
    // std::cout << "W: " << std::endl;
    std::vector<std::pair<double, double>> overlap_w = calculate_compact_matrix(MW, RWT, n_2D_w, n_3D_pos, 2);
    
//     for (size_t i=0;i!=n_3D_pos;i++){
//         // std::cout << i << " " << reg_flag_u.at(i) << " " << reg_flag_v.at(i) << " " << reg_flag_w.at(i) << std::endl;
//         std::cout << i << " " << (overlap_u.at(i).first + overlap_u.at(i).second)/2. << " " 
//             << (overlap_v.at(i).first + overlap_v.at(i).second)/2. << " " 
//             << (overlap_w.at(i).first + overlap_w.at(i).second)/2. << " " << std::endl;
// //            << MU.coeffRef(i,i) << " " << MV.coeffRef(i,i) << " " << MW.coeffRef(i,i) << std::endl;
//     } 

        // int n_w = 0;
        // for (const auto& [coord_key, result] : map_W_charge_2D) {
        //     const auto& measurement = result.first;
        //     const auto& Coord2D_set = result.second;    
        //     int wire, time;
        //     for (const auto& coord2d : Coord2D_set) {
        //         wire = coord2d.wire;
        //         time = coord2d.time;
        //     }
        //     std::cout << n_w << " " << wire << " " << time << " " << MW.coeffRef(n_w,n_w) << " " << measurement.charge << " " << measurement.charge_err << std::endl;
        //     n_w++;
        // }
    

    // Add regularization based on dead channels and overlaps
    Eigen::SparseMatrix<double> FMatrix(n_3D_pos, n_3D_pos);

    const double dead_ind_weight = m_params.dead_ind_weight;
    const double dead_col_weight = m_params.dead_col_weight;
    const double close_ind_weight = m_params.close_ind_weight;
    const double close_col_weight = m_params.close_col_weight;

    for (int i = 0; i < n_3D_pos; i++) {
        bool flag_u = reg_flag_u[i];
        bool flag_v = reg_flag_v[i];
        bool flag_w = reg_flag_w[i];
        
        if (n_3D_pos != 1) {
            double weight = 0;
            if (flag_u) weight += dead_ind_weight;
            if (flag_v) weight += dead_ind_weight;
            if (flag_w) weight += dead_col_weight;
            
            if (i==0){
                if (overlap_u[i].second > m_params.overlap_th) weight += close_ind_weight * pow(2 * overlap_u[i].second - 1, 2);
                if (overlap_v[i].second > m_params.overlap_th) weight += close_ind_weight * pow(2 * overlap_v[i].second - 1, 2);
                if (overlap_w[i].second > m_params.overlap_th) weight += close_col_weight * pow(2 * overlap_w[i].second - 1, 2);
            }else if (i==n_3D_pos-1){
                if (overlap_u[i].first > m_params.overlap_th) weight += close_ind_weight * pow(2 * overlap_u[i].first - 1, 2);
                if (overlap_v[i].first > m_params.overlap_th) weight += close_ind_weight * pow(2 * overlap_v[i].first - 1, 2);
                if (overlap_w[i].first > m_params.overlap_th) weight += close_col_weight * pow(2 * overlap_w[i].first - 1, 2);
            }else{
                if (overlap_u.at(i).first + overlap_u.at(i).second > 2*m_params.overlap_th) weight += close_ind_weight * pow(overlap_u.at(i).first + overlap_u.at(i).second - 1,2);
                if (overlap_v.at(i).first + overlap_v.at(i).second > 2*m_params.overlap_th) weight += close_ind_weight * pow(overlap_v.at(i).first + overlap_v.at(i).second - 1,2);
                if (overlap_w.at(i).first + overlap_w.at(i).second > 2*m_params.overlap_th) weight += close_col_weight * pow(overlap_w.at(i).first + overlap_w.at(i).second - 1,2);

            }
            
            double dx_norm = (dx[i] + 0.001*units::cm) / m_params.dx_norm_length; // Normalize by 0.6 mm
            
            if (i == 0) {
                FMatrix.insert(0, 0) = -weight / dx_norm;
                if (n_3D_pos > 1) FMatrix.insert(0, 1) = weight / ((dx[1] + 0.001*units::cm) / m_params.dx_norm_length) ;
            } else if (i == n_3D_pos - 1) {
                FMatrix.insert(i, i) = -weight / dx_norm; 
                FMatrix.insert(i, i-1) = weight / ((dx[i-1] + 0.001*units::cm) / m_params.dx_norm_length);
            } else {
                FMatrix.insert(i, i) = -2.0 * weight / dx_norm;
                FMatrix.insert(i, i+1) = weight / ((dx[i+1] + 0.001*units::cm) / m_params.dx_norm_length);
                FMatrix.insert(i, i-1) = weight / ((dx[i-1] + 0.001*units::cm) / m_params.dx_norm_length);
            }
            // std::cout << i << " " << flag_u << " " << flag_v << " " << flag_w << " " << overlap_u.at(i).first << " | " <<  overlap_u.at(i).second << " " << overlap_v.at(i).first << " | " <<  overlap_v.at(i).second << " " << overlap_w.at(i).first << " | " << overlap_w.at(i).second << " " << weight << " " << dx_norm << std::endl;
            // std::cout << i << " " << FMatrix.coeff(i, i) << std::endl;
        }
    }
    
    // Apply regularization scaling
    double lambda = m_params.lambda;
    FMatrix *= lambda;
    if (!flag_dQ_dx_fit_reg) FMatrix *= 0.01;
    
    // Solve the linear system
    Eigen::SparseMatrix<double> FMatrixT = FMatrix.transpose();
    Eigen::BiCGSTAB<Eigen::SparseMatrix<double>> solver;
    
    Eigen::VectorXd b = RUT * MU * data_u_2D + RVT * MV * data_v_2D + RWT * MW * data_w_2D;
    Eigen::SparseMatrix<double> A = RUT * MU * RU + RVT * MV * RV + RWT * MW * RW + FMatrixT * FMatrix;
    
    // for (int i = 0; i < b.size(); ++i) {
    //     // Example: print or process each element of b
    //     std::cout << "b[" << i << "] = " << b[i] << " " << A.coeff(i, i) << " " << lambda <<  " " << flag_dQ_dx_fit_reg << std::endl;
    //     // You can add your processing logic here
    // }

    // doc pdvd/28: env-gated solver census (WCT_DQDX_SOLVE_CENSUS=1), log-only.
    static const bool solve_census = std::getenv("WCT_DQDX_SOLVE_CENSUS") != nullptr;
    std::chrono::steady_clock::time_point solve_t0;
    if (solve_census) solve_t0 = std::chrono::steady_clock::now();
    // pr_ml doc 87b (spd_solver > 0): CG + IncompleteCholesky first; if it fails, the
    // legacy BiCGSTAB solve below runs unchanged.  Off: spd_done stays false.
    bool spd_done = false;
    long solve_iters = 0; double solve_err = 0;
    if (m_params.spd_solver > 0) {
        Eigen::VectorXd xs; long si = 0; double se = 0;
        if (spd_cg_ic_solve(A, b, pos_3D_init, m_params.spd_solver_tol, xs, si, se)) {
            pos_3D = xs; spd_done = true; solve_iters = si; solve_err = se;
        }
    }
    if (!spd_done) {
        solver.compute(A);
        pos_3D = solver.solveWithGuess(b, pos_3D_init);

        if (std::isnan(solver.error())) {
            pos_3D = solver.solve(b);
        }
        solve_iters = (long)solver.iterations(); solve_err = solver.error();
    }
    // pr_ml doc 110: log only.
    const double solve_tol = spd_done ? m_params.spd_solver_tol : (double) solver.tolerance();
    if (dqdx_solve_warns(solve_err, solve_tol)) {
        warn_dqdx_not_converged("single", m_cluster_filter ? m_cluster_filter->ident() : -1, spd_done ? "CG" : "BiCGSTAB",
                                (long) A.rows(), solve_iters, solve_err, solve_tol);
    }
    if (solve_census) {
        s_log->debug("DQDX_SOLVE single n3d={} n2d={}/{}/{} nnzA={} iters={} err={:.3g} ms={:.1f}{}",
                     n_3D_pos, n_2D_u, n_2D_v, n_2D_w, (long)A.nonZeros(), solve_iters, solve_err,
                     std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - solve_t0).count(),
                     spd_done ? " solver=cgic" : (m_params.spd_solver > 0 ? " solver=cgic_failed_bicgstab" : ""));
    }

    // Extract dQ values and apply corrections
    dQ.resize(n_3D_pos);
    for (int i=0;i!=n_3D_pos;i++){
        dQ[i] = pos_3D(i);
    }
 
    // Calculate predictions and reduced chi-squared
    pred_data_u_2D = RU * pos_3D;
    pred_data_v_2D = RV * pos_3D;
    pred_data_w_2D = RW * pos_3D;

    // Persist fitted 2D charge results
    fill_fitted_charge_2d(plane_rows, row_coords,
                          pred_data_u_2D, pred_data_v_2D, pred_data_w_2D,
                          rel_uncer_ind, rel_uncer_col, add_uncer_ind, add_uncer_col);

    // Calculate reduced chi-squared for each 3D point
    reduced_chi2.resize(n_3D_pos);
    for (int k = 0; k < n_3D_pos; k++) {
        double sum[3] = {0, 0, 0};
        double sum1[3] = {0, 0, 0};
        
        for (Eigen::SparseMatrix<double>::InnerIterator it(RU, k); it; ++it) {
            if (pred_data_u_2D(it.row()) > 0) {
                sum[0] += pow(data_u_2D(it.row()) - pred_data_u_2D(it.row()), 2) * 
                          (it.value() * pos_3D(k)) / pred_data_u_2D(it.row());
                sum1[0] += (it.value() * pos_3D(k)) / pred_data_u_2D(it.row());
            }
        }
        
        for (Eigen::SparseMatrix<double>::InnerIterator it(RV, k); it; ++it) {
            if (pred_data_v_2D(it.row()) > 0) {
                sum[1] += pow(data_v_2D(it.row()) - pred_data_v_2D(it.row()), 2) * 
                          (it.value() * pos_3D(k)) / pred_data_v_2D(it.row());
                sum1[1] += (it.value() * pos_3D(k)) / pred_data_v_2D(it.row());
            }
        }
        
        for (Eigen::SparseMatrix<double>::InnerIterator it(RW, k); it; ++it) {
            if (pred_data_w_2D(it.row()) > 0) {
                sum[2] += pow(data_w_2D(it.row()) - pred_data_w_2D(it.row()), 2) * 
                          (it.value() * pos_3D(k)) / pred_data_w_2D(it.row());
                sum1[2] += (it.value() * pos_3D(k)) / pred_data_w_2D(it.row());
            }
        }
        
        double total_chi2 = sum[0] + sum[1] + sum[2] / 4.0; // Weight collection plane differently
        double total_weight = sum1[0] + sum1[1] + sum1[2];
        
        reduced_chi2[k] = (total_weight > 0) ? sqrt(total_chi2 / total_weight) : 0;
    }
    
    // icarus/docs/04: electron-lifetime correction of the fitted charge (see
    // dQ_dx_multi_fit).  Off (electron_lifetime == 0) => nothing happens.
    if (m_params.electron_lifetime > 0) {
        for (int i = 0; i < n_3D_pos; i++) {
            auto segment = fine_tracking_path.at(i).second;
            dQ[i] *= electron_lifetime_at(segment ? segment->cluster() : nullptr,
                                          fine_tracking_path.at(i).first, paf.at(i).first, paf.at(i).second);
        }
    }

    // Restore original charge data
    recover_original_charge_data();
}

// doc pr/108: stage dump helper (see header).
void TrackFitting::traj_dump_fits(const char* tag)
{
    if (!m_traj_dump) return;
    int si = 0;
    for (const auto& ed : get_segment_edges()) {
        auto sg = (*m_graph)[ed].segment;
        if (!sg) continue;
        const auto& fits = sg->fits();
        for (size_t i = 0; i < fits.size(); ++i) {
            fprintf(m_traj_dump, "%d %s %d %zu %.4f %.4f %.4f %.1f %.4f\n", m_traj_dump_call, tag, si, i,
                    fits[i].point.x() / units::cm, fits[i].point.y() / units::cm, fits[i].point.z() / units::cm,
                    fits[i].dQ, fits[i].dx / units::cm);
        }
        ++si;
    }
    fflush(m_traj_dump);
}

// pr_ml O310 vertex dump helper (see header).
void TrackFitting::vtx_dump(const char* tag)
{
    if (!m_vtx_dump || !m_graph) return;
    auto vr = boost::vertices(*m_graph);
    for (auto it = vr.first; it != vr.second; ++it) {   // descriptor order (vecS): deterministic
        const auto& vb = (*m_graph)[*it];
        if (!vb.vertex) continue;
        const auto& v = vb.vertex;
        fputs(PR::vtx_dump_vertex_line(m_traj_dump_call, tag, v->get_graph_index(), boost::degree(*it, *m_graph), v->fit().point,
                                       v->wcpt().point, v->fit().index, v->fit_range()).c_str(), m_vtx_dump);
    }
    for (const auto& ed : get_segment_edges()) {
        auto sg = (*m_graph)[ed].segment;
        if (!sg) continue;
        auto s_v = (*m_graph)[boost::source(ed, *m_graph)].vertex;
        auto t_v = (*m_graph)[boost::target(ed, *m_graph)].vertex;
        const size_t none = std::numeric_limits<size_t>::max();
        const auto& fits = sg->fits();
        const auto& w = sg->wcpts();
        const WireCell::Point fp = !fits.empty() ? fits.front().point : (!w.empty() ? w.front().point : WireCell::Point(0, 0, 0));
        const WireCell::Point bp = !fits.empty() ? fits.back().point : (!w.empty() ? w.back().point : WireCell::Point(0, 0, 0));
        fputs(PR::vtx_dump_segment_line(m_traj_dump_call, tag, sg->get_graph_index(), sg->cluster() ? (int)sg->cluster()->ident() : -1,
                                        sg->id(), s_v ? s_v->get_graph_index() : none, t_v ? t_v->get_graph_index() : none,
                                        fits.size(), fp, bp).c_str(), m_vtx_dump);
    }
    fflush(m_vtx_dump);
}

void TrackFitting::do_multi_tracking(bool flag_dQ_dx_fit_reg, bool flag_dQ_dx_fit, bool flag_force_load_data, bool flag_exclusion, bool flag_hack, Facade::Cluster* cluster_filter){
    m_census_xext = {nullptr, 0.0};   // pr_ml O798
    {   // doc pr/108 stage dump: one shared file per process, call counter shared by all fitters.
        // doc pr/109 sec 9 adds the exclusion-decision dump on the same counter.
        static FILE* s_dump = [](){ const char* p = getenv("WCT_TRAJ_DUMP"); return p ? fopen(p, "a") : nullptr; }();
        static FILE* s_excl = [](){ const char* p = getenv("WCT_EXCL_DUMP"); return p ? fopen(p, "a") : nullptr; }();
        static FILE* s_vtx = [](){ const char* p = getenv("WCT_VTX_DUMP"); return p ? fopen(p, "a") : nullptr; }();   // pr_ml O310
        static int s_call = 0;
        m_traj_dump = s_dump;
        m_excl_dump = s_excl;
        m_vtx_dump = s_vtx;
        if (m_traj_dump || m_excl_dump || m_vtx_dump) {
            m_traj_dump_call = ++s_call;
            m_traj_dump_stage = 0;
        }
        if (m_traj_dump) {
            fprintf(m_traj_dump, "%d call excl=%d cluster=%d\n", m_traj_dump_call, (int)flag_exclusion,
                    cluster_filter ? (int)cluster_filter->ident() : -1);
        }
        if (m_excl_dump) {
            fprintf(m_excl_dump, "# call %d excl=%d cluster=%d\n", m_traj_dump_call, (int)flag_exclusion,
                    cluster_filter ? (int)cluster_filter->ident() : -1);
        }
        if (m_vtx_dump) {   // pr_ml O310
            fprintf(m_vtx_dump, "%d call excl=%d cluster=%d\n", m_traj_dump_call, (int)flag_exclusion,
                    cluster_filter ? (int)cluster_filter->ident() : -1);
        }
    }

    // using DST_Clock = std::chrono::steady_clock;
    // using DST_MS = std::chrono::duration<double, std::milli>;
    // auto t_dst = DST_Clock::now();
    // m_perf = true;

    // pr_ml doc 92 O851: a charge fit still waiting for this cluster is never read; one of another cluster is done first
    if (m_waiting_dqdx.cluster && m_waiting_dqdx.cluster == cluster_filter) m_waiting_dqdx = {};
    else finish_dqdx();
    m_cluster_filter = cluster_filter;

    // Temporary determinism-debug: content hash of all fit points (see det_dbg()).
    // h  = order-dependent (graph-index order, includes wcpts)
    // hx = order-independent XOR of per-segment content hashes (no indices)
    // h diff + hx match -> pure graph-index relabeling; hx diff -> real content.
    auto det_fits = [&](const char* tag) {
        if (!det_dbg()) return;
        uint64_t h = 1469598103934665603ULL;
        uint64_t hx = 0;
        size_t np = 0, nw = 0;
        for (auto ed : PR::ordered_edges(*m_graph)) {
            auto seg = (*m_graph)[ed].segment;
            if (!seg) continue;
            uint64_t hs = 1469598103934665603ULL;
            for (const auto& w : seg->wcpts()) {
                double xyz[3] = {w.point.x(), w.point.y(), w.point.z()};
                hs = det_fnv(xyz, 3, hs);
                ++nw;
            }
            for (const auto& f : seg->fits()) {
                double xyz[3] = {f.point.x(), f.point.y(), f.point.z()};
                hs = det_fnv(xyz, 3, hs);
                ++np;
            }
            h = det_fnv(reinterpret_cast<const double*>(&hs), 1, h);
            hx ^= hs;
            if (tag[0] == 'd') { // dmt_entry detail: index -> content mapping
                fprintf(stderr, "WCT_DETE idx=%zu nw=%zu nf=%zu hs=%016lx\n",
                        seg->get_graph_index(), seg->wcpts().size(), seg->fits().size(), (unsigned long)hs);
            }
        }
        for (auto nd : PR::ordered_nodes(*m_graph)) {
            auto vtx = (*m_graph)[nd].vertex;
            if (!vtx) continue;
            double xyz[3] = {vtx->fit().point.x(), vtx->fit().point.y(), vtx->fit().point.z()};
            h = det_fnv(xyz, 3, h);
            hx ^= det_fnv(xyz, 3);
        }
        fprintf(stderr, "WCT_DETF %-24s np=%zu nw=%zu h=%016lx hx=%016lx\n",
                tag, np, nw, (unsigned long)h, (unsigned long)hx);
    };

    // Build edge/node cache once for the entire do_multi_tracking call
    build_cluster_edges();
    det_fits("dmt_entry");

    // Reset fit properties for all vertices first
    for (auto vd : m_ordered_nodes_vec) {
        if (m_cluster_filter) {
            bool has_cluster_seg = false;
            for (auto oe_e : sorted_out_edges(vd, *m_graph)) {
                auto& eb = (*m_graph)[oe_e];
                if (eb.segment && eb.segment->cluster() == m_cluster_filter) { has_cluster_seg = true; break; }
            }
            if (!has_cluster_seg) continue;
        }
        auto& v_bundle = (*m_graph)[vd];
        if (v_bundle.vertex) {
            bool flag_fix = v_bundle.vertex->flag_fix();
            if (!flag_fix){
                WireCell::Point p = v_bundle.vertex->wcpt().point;
                auto& vertex_fit = v_bundle.vertex->fit();
                vertex_fit.point = p;
            }

            // std::cout << "Vertex fit point before reset: " << flag_fix << " " << v_bundle.vertex->fit().point << " " << v_bundle.vertex->wcpt().point << std::endl;
            // v_bundle.vertex->reset_fit_prop();
            // v_bundle.vertex->flag_fix(flag_fix);
        }
    }

    bool flag_1st_tracking = true;
    bool flag_2nd_tracking = true; 
    bool flag_dQ_dx = flag_dQ_dx_fit;
    
    // Prepare the data for the fit - collect charge information from 2D projections.
    // prepare_data() is only called when new clusters have been added (dirty flag).
    // fill_global_rb_map() only runs once (it self-guards internally).
    if (flag_force_load_data || m_charge_data_dirty) {
        prepare_data();
    }
    if (flag_force_load_data || global_rb_map.size() == 0){
        fill_global_rb_map();
    }

    // if (m_perf) std::cout << "do_multiple_tracking timing: prepare_data took " << DST_MS(DST_Clock::now() - t_dst).count() << " ms" << std::endl; t_dst = DST_Clock::now();
    // First round of organizing the path from the path_wcps (shortest path)
    double low_dis_limit = m_params.low_dis_limit;
    double end_point_limit = m_params.end_point_limit;
    // int count_segments = 0;

    if (flag_1st_tracking){

        // for (auto e_it = edge_range.first; e_it != edge_range.second; ++e_it) {
        //         auto& edge_bundle = (*m_graph)[*e_it];
        //         if (edge_bundle.segment) {
        //             std::cout << "Segment fits size: " << edge_bundle.segment->fits().size() << std::endl;
        //             for (const auto& fit : edge_bundle.segment->fits()) {
        //                 std::cout << "  Fit point: " << fit.point << " " << fit.index << std::endl;
        //             }
        //         }
        //     }
        //     for (auto vp = boost::vertices(*m_graph); vp.first != vp.second; ++vp.first) {
        //         auto vd = *vp.first;
        //         auto& v_bundle = (*m_graph)[vd];
        //         if (v_bundle.vertex) {
        //             std::cout << v_bundle.vertex->fit().point << " VTX " << v_bundle.vertex->fit().index << std::endl;
        //         }
        //     }

        // for (auto e_it = edge_range.first; e_it != edge_range.second; ++e_it) {
        //     auto& edge_bundle = (*m_graph)[*e_it];
        //     if (edge_bundle.segment) {
        //         std::cout << "Segment fits size: " << edge_bundle.segment->fits().size() << std::endl;
        //     }
        // }

        
        vtx_dump("in");    // pr_ml O310 (debug only)
        organize_segments_path(low_dis_limit, end_point_limit);
        vtx_dump("org1");
        det_fits("organize_1st");

        // if (m_perf) std::cout << "do_multiple_tracking timing: organize_segments_path took " << DST_MS(DST_Clock::now() - t_dst).count() << " ms" << std::endl; t_dst = DST_Clock::now();

        // std::cout << "After first organization " << std::endl;

        // for (auto e_it = edge_range.first; e_it != edge_range.second; ++e_it) {
        //     auto& edge_bundle = (*m_graph)[*e_it];
        //     if (edge_bundle.segment) {
        //         std::cout << "Segment fits size: " << edge_bundle.segment->fits().size() << std::endl;
        //     }
        // }
        // for (auto e_it = edge_range.first; e_it != edge_range.second; ++e_it) {
        //     auto& edge_bundle = (*m_graph)[*e_it];
        //     if (edge_bundle.segment) {
        //         std::cout << "Segment fits size: " << edge_bundle.segment->fits().size() << std::endl;
        //         for (const auto& fit : edge_bundle.segment->fits()) {
        //             std::cout << "  Fit point: " << fit.point << " " << fit.index << std::endl;
        //         }
        //     }
        // }
        // for (auto vp = boost::vertices(*m_graph); vp.first != vp.second; ++vp.first) {
        //     auto vd = *vp.first;
        //     auto& v_bundle = (*m_graph)[vd];
        //     if (v_bundle.vertex) {
        //         std::cout << v_bundle.vertex->fit().point << " VTX " << v_bundle.vertex->fit().index << std::endl;
        //     }
        // }
  

        // auto edge_range = boost::edges(*m_graph);
        // for (auto e_it = edge_range.first; e_it != edge_range.second; ++e_it) {
        //     auto& edge_bundle = (*m_graph)[*e_it];
        //     if (edge_bundle.segment) {
        //         std::cout << "Segment fits size: " << edge_bundle.segment->fits().size() << std::endl;
        //         for (const auto& fit : edge_bundle.segment->fits()) {
        //             std::cout << "  Fit point: " << fit.point << " " << fit.index << std::endl;
        //         }
        //     }
        // }
        // for (auto vp = boost::vertices(*m_graph); vp.first != vp.second; ++vp.first) {
        //     auto vd = *vp.first;
        //     auto& v_bundle = (*m_graph)[vd];
        //     if (v_bundle.vertex) {
        //         std::cout << v_bundle.vertex->fit().point << " VTX " << v_bundle.vertex->fit().index << std::endl;
        //     }
        // }
        m_traj_dump_stage = 1;
        form_map_graph(flag_exclusion, m_params.end_point_factor, m_params.mid_point_factor, m_params.nlevel, m_params.time_tick_cut, m_params.charge_cut);
        det_fits("form_map_1st");

        // if (m_perf) std::cout << "do_multiple_tracking timing: form_map_graph took " << DST_MS(DST_Clock::now() - t_dst).count() << " ms" << std::endl; t_dst = DST_Clock::now();

        // for (auto e_it = edge_range.first; e_it != edge_range.second; ++e_it) {
        //     auto& edge_bundle = (*m_graph)[*e_it];
        //     if (edge_bundle.segment) {
        //         std::cout << "Segment fits size: " << edge_bundle.segment->fits().size() << std::endl;
        //         for (const auto& fit : edge_bundle.segment->fits()) {
        //             std::cout << "  Fit point: " << fit.point << " " << fit.index << std::endl;
        //         }
        //     }
        // }
        // for (auto vp = boost::vertices(*m_graph); vp.first != vp.second; ++vp.first) {
        //     auto vd = *vp.first;
        //     auto& v_bundle = (*m_graph)[vd];
        //     if (v_bundle.vertex) {
        //         std::cout << v_bundle.vertex->fit().point << " VTX " << v_bundle.vertex->fit().index << std::endl;
        //     }
        // }
        multi_trajectory_fit(1, m_params.div_sigma);
        traj_dump_fits("fit1");
        vtx_dump("fit1");
        det_fits("fit_1st");

        // if (m_perf) std::cout << "do_multiple_tracking timing: first track fitting took " << DST_MS(DST_Clock::now() - t_dst).count() << " ms" << std::endl; t_dst = DST_Clock::now();


        // std::cout << "After first Fit " << std::endl;

        
        // for (auto e_it = edge_range.first; e_it != edge_range.second; ++e_it) {
        //     auto& edge_bundle = (*m_graph)[*e_it];
        //     if (edge_bundle.segment) {
        //         std::cout << "Segment fits size: " << edge_bundle.segment->fits().size() << std::endl;
        //     }
        // }
        // for (auto e_it = edge_range.first; e_it != edge_range.second; ++e_it) {
        //     auto& edge_bundle = (*m_graph)[*e_it];
        //     if (edge_bundle.segment) {
        //         // if (count_segments == 0){
        //         //     std::vector<WireCell::Point> override_points = {
        //         //         WireCell::Point(2192.13, -873.682, 2094.73),
        //         //         WireCell::Point(2190.05, -877.433, 2095.44),
        //         //         WireCell::Point(2187.83, -882.064, 2096.35),
        //         //         WireCell::Point(2180.81, -896.504, 2099.74),
        //         //         WireCell::Point(2177.78, -906.556, 2101.00),
        //         //         WireCell::Point(2171.11, -917.69, 2104.21),
        //         //         WireCell::Point(2166.54, -930.426, 2106.31),
        //         //         WireCell::Point(2162.36, -936.867, 2108.50),
        //         //         WireCell::Point(2158.23, -947.918, 2110.48)
        //         //     };
        //         //     for (size_t i = 0; i < override_points.size() && i < edge_bundle.segment->fits().size(); ++i) {
        //         //         edge_bundle.segment->fits()[i].point = override_points[i];
        //         //     }
        //         // }else{
        //         //     std::vector<WireCell::Point> override_points = {
        //         //         WireCell::Point(2158.23, -947.918, 2110.48),
        //         //         WireCell::Point(2152.65, -958.508, 2113.46),
        //         //         WireCell::Point(2147.92, -966.199, 2115.89),
        //         //         WireCell::Point(2143.84, -977.016, 2117.63),
        //         //         WireCell::Point(2139.62, -984.948, 2119.62),
        //         //         WireCell::Point(2133.49, -997.683, 2122.44),
        //         //         WireCell::Point(2127.23, -1006.59, 2125.5),
        //         //         WireCell::Point(2123.37, -1017.77, 2127.39),
        //         //         WireCell::Point(2121.5, -1023.82, 2128.23),
        //         //         WireCell::Point(2120.98, -1028.6, 2128.63)
        //         //     };
        //         //     for (size_t i = 0; i < override_points.size() && i < edge_bundle.segment->fits().size(); ++i) {
        //         //         edge_bundle.segment->fits()[i].point = override_points[i];
        //         //     }
        //         // }
            
        //         std::cout << "Segment fits size: " << edge_bundle.segment->fits().size() << std::endl;
        //         for (const auto& fit : edge_bundle.segment->fits()) {
        //             std::cout << "  Fit point: " << fit.point << " " << fit.index << std::endl;
        //         }
        //     }
        //     count_segments++;
        // }
        // for (auto vp = boost::vertices(*m_graph); vp.first != vp.second; ++vp.first) {
        //     auto vd = *vp.first;
        //     auto& v_bundle = (*m_graph)[vd];
        //     if (v_bundle.vertex) {
        //         // // Set vertex fit point to the closest of the three given points
        //         // std::vector<WireCell::Point> candidate_points = {
        //         //     WireCell::Point(2192.13, -873.682, 2094.73),
        //         //     WireCell::Point(2158.23, -947.918, 2110.48),
        //         //     WireCell::Point(2120.98, -1028.6, 2128.63)
        //         // };
        //         // double min_dist = std::numeric_limits<double>::max();
        //         // WireCell::Point closest_point = v_bundle.vertex->fit().point;
        //         // for (const auto& cp : candidate_points) {
        //         //     double dist = sqrt(pow(cp.x() - v_bundle.vertex->fit().point.x(), 2) +
        //         //                        pow(cp.y() - v_bundle.vertex->fit().point.y(), 2) +
        //         //                        pow(cp.z() - v_bundle.vertex->fit().point.z(), 2));
        //         //     if (dist < min_dist) {
        //         //         min_dist = dist;
        //         //         closest_point = cp;
        //         //     }
        //         // }
        //         // v_bundle.vertex->fit().point = closest_point;


        //         std::cout << v_bundle.vertex->fit().point << " VTX " << v_bundle.vertex->fit().index << std::endl;
        //     }
        // }

    }

  
    if (flag_2nd_tracking){
        // second round trajectory fit ...
        low_dis_limit = m_params.low_dis_limit/2.;
        end_point_limit = m_params.end_point_limit/2.;
        
        // auto edge_range = boost::edges(*m_graph);
        // for (auto e_it = edge_range.first; e_it != edge_range.second; ++e_it) {
        //     auto& edge_bundle = (*m_graph)[*e_it];
        //     if (edge_bundle.segment) {
        //         std::cout << "Segment fits size: " << edge_bundle.segment->fits().size() << std::endl;
        //         for (const auto& fit : edge_bundle.segment->fits()) {
        //             std::cout << "  Fit point: " << fit.point << " " << fit.index << std::endl;
        //         }
        //     }
        // }
        // for (auto vp = boost::vertices(*m_graph); vp.first != vp.second; ++vp.first) {
        //     auto vd = *vp.first;
        //     auto& v_bundle = (*m_graph)[vd];
        //     if (v_bundle.vertex) {
        //         std::cout << v_bundle.vertex->fit().point << " VTX " << v_bundle.vertex->fit().index << std::endl;
        //     }
        // }

        // organize path
        organize_segments_path_2nd(low_dis_limit, end_point_limit);
        vtx_dump("org2");
        det_fits("organize_2nd");    
        // if (m_perf) std::cout << "do_multiple_tracking timing: organize_segments_path_2nd took " << DST_MS(DST_Clock::now() - t_dst).count() << " ms" << std::endl; t_dst = DST_Clock::now();

        
        // std::cout << "After second organization " << std::endl;
        //  for (auto e_it = edge_range.first; e_it != edge_range.second; ++e_it) {
        //     auto& edge_bundle = (*m_graph)[*e_it];
        //     if (edge_bundle.segment) {
        //         // std::cout << "Segment fits size: " << edge_bundle.segment->fits().size() << std::endl;
        //         // for (const auto& fit : edge_bundle.segment->fits()) {
        //         //     std::cout << "  Fit point: " << fit.point << " " << fit.index << std::endl;
        //         // }

        //             //  std::vector<WireCell::Point> override_points = {
        //             //    WireCell::Point(2290.29, 866.821, 6526.53),
        //             //     WireCell::Point(2292.28, 870.529, 6523),
        //             //     WireCell::Point(2293.02, 868.797, 6518),
        //             //     WireCell::Point(2293.75, 867.064, 6513),
        //             //     WireCell::Point(2294.48, 865.332, 6508),
        //             //     WireCell::Point(2294.59, 862.85, 6502.1),
        //             //     WireCell::Point(2294.7, 860.368, 6496.19),
        //             //     WireCell::Point(2294.8, 857.886, 6490.29),
        //             //     WireCell::Point(2294.91, 855.404, 6484.39),
        //             //     WireCell::Point(2293.59, 854.307, 6479.69),
        //             //     WireCell::Point(2292.28, 853.209, 6475),
        //             //     WireCell::Point(2291.73, 851.91, 6469.75),
        //             //     WireCell::Point(2291.18, 850.611, 6464.5),
        //             //     WireCell::Point(2290.63, 849.312, 6459.25),
        //             //     WireCell::Point(2290.08, 848.013, 6454),
        //             //     WireCell::Point(2289.34, 845.085, 6449.03),
        //             //     WireCell::Point(2288.6, 842.157, 6444.06),
        //             //     WireCell::Point(2287.86, 839.229, 6439.09),
        //             //     WireCell::Point(2287.03, 837.784, 6433.25),
        //             //     WireCell::Point(2286.21, 836.339, 6427.41),
        //             //     WireCell::Point(2283.47, 835.023, 6419.5),
        //             //     WireCell::Point(2283.47, 832.425, 6415),
        //             //     WireCell::Point(2283.47, 829.827, 6410.5),
        //             //     WireCell::Point(2283.47, 827.229, 6406),
        //             //     WireCell::Point(2283.47, 824.631, 6401.5),
        //             //     WireCell::Point(2283.47, 822.899, 6396.5),
        //             //     WireCell::Point(2283.47, 821.167, 6391.5),
        //             //     WireCell::Point(2283.47, 819.434, 6386.5),
        //             //     WireCell::Point(2282.37, 816.836, 6382),
        //             //     WireCell::Point(2281.27, 814.238, 6377.5),
        //             //     WireCell::Point(2281.65, 811.773, 6371.83)
        //             // };
        //             // for (size_t i = 0; i < override_points.size() && i < edge_bundle.segment->fits().size(); ++i) {
        //             //     edge_bundle.segment->fits()[i].point = override_points[i];
        //             // }
        //     }
        // }
        // for (auto vp = boost::vertices(*m_graph); vp.first != vp.second; ++vp.first) {
        //     auto vd = *vp.first;
        //     auto& v_bundle = (*m_graph)[vd];
        //     if (v_bundle.vertex) {
        //         std::cout << v_bundle.vertex->fit().point << " VTX " << v_bundle.vertex->fit().index << std::endl;
        //     }
        // }

        m_traj_dump_stage = 2;
        form_map_graph(flag_exclusion, m_params.end_point_factor, m_params.mid_point_factor, m_params.nlevel, m_params.time_tick_cut, m_params.charge_cut);
        det_fits("form_map_2nd");
        // if (m_perf) std::cout << "do_multiple_tracking timing: form_map_graph took " << DST_MS(DST_Clock::now() - t_dst).count() << " ms" << std::endl; t_dst = DST_Clock::now();

        multi_trajectory_fit(1, m_params.div_sigma, m_params.traj_tie_len_2nd * units::mm);   // pr_ml doc 110: 0 = no tie
        traj_dump_fits("fit2");
        vtx_dump("fit2");
        det_fits("fit_2nd");
        if (m_extra_round) {   // pr_ml doc 119 (set_extra_round; empty => skipped): the second round once more, after a change of the graph
            const auto change = std::move(m_extra_round);
            m_extra_round = nullptr;
            change();
            organize_segments_path_2nd(low_dis_limit, end_point_limit);
            vtx_dump("org2");
            form_map_graph(flag_exclusion, m_params.end_point_factor, m_params.mid_point_factor, m_params.nlevel, m_params.time_tick_cut, m_params.charge_cut);
            multi_trajectory_fit(1, m_params.div_sigma, m_params.traj_tie_len_2nd * units::mm);
            traj_dump_fits("fit2");
            vtx_dump("fit2");
            det_fits("fit_extra");
        }
        // if (m_perf) std::cout << "do_multiple_tracking timing: second track fitting took " << DST_MS(DST_Clock::now() - t_dst).count() << " ms" << std::endl; t_dst = DST_Clock::now();

        // std::cout << "After second Fit " << std::endl;

        // count_segments = 0;
        // for (auto e_it = edge_range.first; e_it != edge_range.second; ++e_it) {
        //     auto& edge_bundle = (*m_graph)[*e_it];
        //     if (edge_bundle.segment) {
        //         // if (count_segments == 0){
        //         //     std::vector<WireCell::Point> override_points = {
        //         //         WireCell::Point(2191.77, -873.687, 2094.66),
        //         //         WireCell::Point(2189.93, -878.246, 2095.67),
        //         //         WireCell::Point(2188.76, -881.477, 2096.10),
        //         //         WireCell::Point(2185.86, -886.508, 2097.41),
        //         //         WireCell::Point(2183.5, -890.672, 2098.29),
        //         //         WireCell::Point(2180.25, -899.103, 2099.89),
        //         //         WireCell::Point(2179.17, -902.032, 2100.32),
        //         //         WireCell::Point(2177.74, -905.425, 2101.21),
        //         //         WireCell::Point(2174.8, -911.866, 2102.45),
        //         //         WireCell::Point(2170.12, -919.848, 2104.71),
        //         //         WireCell::Point(2167.97, -925.905, 2105.65),
        //         //         WireCell::Point(2166.54, -930.426, 2106.31),
        //         //         WireCell::Point(2162.86, -936.994, 2108.18),
        //         //         WireCell::Point(2160.29, -942.265, 2109.29),
        //         //         WireCell::Point(2158.08, -947.736, 2110.60)
        //         //     };
        //         //     for (size_t i = 0; i < override_points.size() && i < edge_bundle.segment->fits().size(); ++i) {
        //         //         edge_bundle.segment->fits()[i].point = override_points[i];
        //         //     }
        //         // }else{
        //         //     std::vector<WireCell::Point> override_points = {
        //         //         WireCell::Point(2158.08, -947.736, 2110.6),
        //         //         WireCell::Point(2155.04, -952.146, 2112.02),
        //         //         WireCell::Point(2152.23, -958.438, 2113.63),
        //         //         WireCell::Point(2147.92, -966.199, 2115.89),
        //         //         WireCell::Point(2147.03, -967.753, 2116.48),
        //         //         WireCell::Point(2143.84, -977.016, 2117.63),
        //         //         WireCell::Point(2139.8, -983.235, 2119.51),
        //         //         WireCell::Point(2136.43, -990.294, 2120.93),
        //         //         WireCell::Point(2133.67, -997.807, 2122.05),
        //         //         WireCell::Point(2130.73, -1001.33, 2123.6),
        //         //         WireCell::Point(2127.06, -1006.35, 2125.66),
        //         //         WireCell::Point(2125.3, -1012.18, 2126.44),
        //         //         WireCell::Point(2121.84, -1018.37, 2128.12),
        //         //         WireCell::Point(2120.71, -1023.03, 2128.69),
        //         //         WireCell::Point(2120.71, -1026.48, 2128.67)
        //         //     };
        //         //     for (size_t i = 0; i < override_points.size() && i < edge_bundle.segment->fits().size(); ++i) {
        //         //         edge_bundle.segment->fits()[i].point = override_points[i];
        //         //     }
        //         // }
            
        //         std::cout << "Segment fits size: " << edge_bundle.segment->fits().size() << std::endl;
        //         for (const auto& fit : edge_bundle.segment->fits()) {
        //             std::cout << "  Fit point: " << fit.point << " " << fit.index << std::endl;
        //         }
        //     }
        //     count_segments++;
        // }
        // for (auto vp = boost::vertices(*m_graph); vp.first != vp.second; ++vp.first) {
        //     auto vd = *vp.first;
        //     auto& v_bundle = (*m_graph)[vd];
        //     if (v_bundle.vertex) {
        //         // // Set vertex fit point to the closest of the three given points
        //         // std::vector<WireCell::Point> candidate_points = {
        //         //     WireCell::Point(2191.77, -873.687, 2094.66),
        //         //     WireCell::Point(2158.08, -947.736, 2110.6),
        //         //     WireCell::Point(2120.71, -1026.48, 2128.67)
        //         // };
        //         // double min_dist = std::numeric_limits<double>::max();
        //         // WireCell::Point closest_point = v_bundle.vertex->fit().point;
        //         // for (const auto& cp : candidate_points) {
        //         //     double dist = sqrt(pow(cp.x() - v_bundle.vertex->fit().point.x(), 2) +
        //         //                        pow(cp.y() - v_bundle.vertex->fit().point.y(), 2) +
        //         //                        pow(cp.z() - v_bundle.vertex->fit().point.z(), 2));
        //         //     if (dist < min_dist) {
        //         //         min_dist = dist;
        //         //         closest_point = cp;
        //         //     }
        //         // }
        //         // v_bundle.vertex->fit().point = closest_point;


        //         std::cout << v_bundle.vertex->fit().point << " VTX " << v_bundle.vertex->fit().index << std::endl;
        //     }
        // }

        // organize path
        // doc pdvd/56 sec 9 item 1 / doc pdvd/61: this was a bare prototype
        // literal (PR3DCluster_multi_track_fitting.h:198 hard-codes all three
        // passes' steps; the toolkit port parameterized passes 1/2 via
        // m_params.low_dis_limit but left pass 3 as the verbatim prototype
        // constant, with no comment recording that as a decision).  Reusing
        // pass 2's own expression (:9536) is PROVEN byte-identical, not just
        // matched in value: low_dis_limit is 12.0 mm on every detector this
        // tree configures (PDVD/PDHD/SBND *_track_fitting.json) and equals
        // the C++ default (so uBooNE, which sets none of these keys,
        // inherits it too), so m_params.low_dis_limit/2. == 0.6*units::cm ==
        // 6.0 in IEEE double on every configuration in the tree today.  Do
        // NOT also touch end_point_limit nearby: it is halved at :9537 and
        // never reset before dQ_dx_multi_fit consumes it at :9890, so a
        // "symmetric" edit there would be a real behavior change, not a
        // no-op.
        low_dis_limit = m_params.low_dis_limit/2.;
        organize_segments_path_3rd(low_dis_limit);
        vtx_dump("org3");
        det_fits("organize_3rd");
        // if (m_perf) std::cout << "do_multiple_tracking timing: organize_segments_path_3rd took " << DST_MS(DST_Clock::now() - t_dst).count() << " ms" << std::endl; t_dst = DST_Clock::now();


        // if (cluster_filter && cluster_filter->get_cluster_id() == 933){
        //     std::cout << "After third organization " << std::endl;
        //     auto edge_range = boost::edges(*m_graph);
        //     for (auto e_it = edge_range.first; e_it != edge_range.second; ++e_it) {
        //         auto& edge_bundle = (*m_graph)[*e_it];
        //         if (!edge_bundle.segment) continue;
        //         if (edge_bundle.segment->cluster() != cluster_filter) continue;
        //         auto seg = edge_bundle.segment;
        //         auto vd_src = boost::source(*e_it, *m_graph);
        //         auto vd_tgt = boost::target(*e_it, *m_graph);
        //         auto vtx_a = (*m_graph)[vd_src].vertex;
        //         auto vtx_b = (*m_graph)[vd_tgt].vertex;
        //         std::cout << "  SEG nfits=" << seg->id() << " " << seg->fits().size() << " nwcpts=" << seg->wcpts().size() << std::endl;
        //         if (vtx_a) {
        //             std::cout << "    VTX_A wcpt=" << vtx_a->wcpt().point
        //                       << "  fit=" << vtx_a->fit().point
        //                       << "  fit_valid=" << vtx_a->fit().valid() << std::endl;
        //         }
        //         for (size_t i = 0; i < seg->fits().size(); ++i) {
        //             const auto& f = seg->fits()[i];
        //             std::cout << "    fit[" << i << "] point=" << f.point
        //                       << "  index=" << f.index
        //                       << "  dx=" << f.dx / units::cm << "cm"
        //                       << "  valid=" << f.valid() << std::endl;
        //         }
        //         if (vtx_b) {
        //             std::cout << "    VTX_B wcpt=" << vtx_b->wcpt().point
        //                       << "  fit=" << vtx_b->fit().point
        //                       << "  fit_valid=" << vtx_b->fit().valid() << std::endl;
        //         }
        //     }
        // }

        // std::cout << "After third organization " << std::endl;
        //  for (auto e_it = edge_range.first; e_it != edge_range.second; ++e_it) {
        //     auto& edge_bundle = (*m_graph)[*e_it];
        //     if (edge_bundle.segment) {
        //         std::cout << "Segment fits size: " << edge_bundle.segment->fits().size() << std::endl;
        //         for (const auto& fit : edge_bundle.segment->fits()) {
        //             std::cout << "  Fit point: " << fit.point << " " << fit.index << " " << fit.paf.first << " " << fit.paf.second << std::endl;
        //         }
        //     }
        // }
        // for (auto vp = boost::vertices(*m_graph); vp.first != vp.second; ++vp.first) {
        //     auto vd = *vp.first;
        //     auto& v_bundle = (*m_graph)[vd];
        //     if (v_bundle.vertex) {
        //         std::cout << v_bundle.vertex->fit().point << " VTX " << v_bundle.vertex->fit().index << " " << v_bundle.vertex->fit().paf.first << " " << v_bundle.vertex->fit().paf.second << std::endl;
        //     }
        // }

    }
  
  
    if (flag_dQ_dx){
        for (auto vd : m_ordered_nodes_vec) {
            if (m_cluster_filter) {
                bool has_cluster_seg = false;
                for (auto oe_e : sorted_out_edges(vd, *m_graph)) {
                    auto& eb = (*m_graph)[oe_e];
                    if (eb.segment && eb.segment->cluster() == m_cluster_filter) { has_cluster_seg = true; break; }
                }
                if (!has_cluster_seg) continue;
            }
            auto& v_bundle = (*m_graph)[vd];
            if (v_bundle.vertex) {
                bool flag_fix = v_bundle.vertex->flag_fix();
                v_bundle.vertex->reset_fit_prop();
                v_bundle.vertex->flag_fix(flag_fix);
            }
        }

        // form_map_graph rebuilds the edge cache, so use get_segment_edges() directly
        for (const auto& ed : get_segment_edges()) {
            auto& edge_bundle = (*m_graph)[ed];
            if (edge_bundle.segment) edge_bundle.segment->reset_fit_prop();
        }
        // doc pr/28 T4: this third form_map_graph has no prototype counterpart --
        // the prototype's ProtoSegment::reset_fit_prop() is a resize(), so the fit
        // indices survive the reset above and dQ_dx_multi_fit can reuse them, while
        // PR::Fit::reset() clears index outright and they must be rebuilt here.
        // Re-deriving the associations for the final post-_3rd positions is the
        // more defensible of the two, but it also re-runs form_map_graph's
        // zero-quantity point drop (:3201) on the final trajectory, which the
        // prototype never does.  Count the drop so it is never silent.
        size_t n_fits_before = 0;
        // doc pdvd/30 investigation: WCT_DQDX_DROP_DEBUG=1 attributes the
        // zero-quantity drop below to individual segments/clusters, which
        // the pre-existing aggregate counter (n_fits_before/after) cannot.
        // Env-gated so default log output/verbosity is unchanged; no config
        // knob, no behavior change, read-only instrumentation.
        static const bool debug_seg_drop = (getenv("WCT_DQDX_DROP_DEBUG") != nullptr);
        std::map<PR::SegmentPtr, std::vector<WireCell::Point>> seg_pts_before;
        for (const auto& ed : get_segment_edges()) {
            auto& eb = (*m_graph)[ed];
            if (eb.segment) {
                n_fits_before += eb.segment->fits().size();
                if (debug_seg_drop) {
                    auto& v = seg_pts_before[eb.segment];
                    for (const auto& f : eb.segment->fits()) v.push_back(f.point);
                }
            }
        }
        // doc pr/107 (dqdx_fit_keep_all_points): the prototype never drops a
        // trajectory point between the last trajectory round and the dQ/dx
        // fit (reset_fit_prop is a resize; dQ_dx_multi_fit reads the fit
        // indices and the 2-D charge maps, never the associations), so with
        // the knob on this pass keeps every point.  Trajectory rounds 1-2
        // above are untouched (exclusion stays exactly where the prototype
        // applies it).
        m_keep_zero_quantity_points = m_params.dqdx_fit_keep_all_points > 0;
        m_traj_dump_stage = 3;
        form_map_graph(flag_exclusion, m_params.end_point_factor, m_params.mid_point_factor, m_params.nlevel, m_params.time_tick_cut, m_params.charge_cut);
        m_keep_zero_quantity_points = false;
        size_t n_fits_after = 0;
        for (const auto& ed : get_segment_edges()) {
            auto& eb = (*m_graph)[ed];
            if (eb.segment) n_fits_after += eb.segment->fits().size();
        }
        if (debug_seg_drop) {
            for (const auto& ed : get_segment_edges()) {
                auto& eb = (*m_graph)[ed];
                if (!eb.segment) continue;
                auto it = seg_pts_before.find(eb.segment);
                const auto& before_pts = (it != seg_pts_before.end()) ? it->second : std::vector<WireCell::Point>();
                size_t before = before_pts.size();
                size_t after = eb.segment->fits().size();
                if (before != after) {
                    int cid = eb.segment->cluster() ? eb.segment->cluster()->get_cluster_id() : -1;
                    SPDLOG_LOGGER_DEBUG(s_log,
                        "do_multi_tracking: WCT_DQDX_DROP_DEBUG segment gi={} cluster={} "
                        "zero-quantity drop {} -> {} points",
                        eb.segment->get_graph_index(), cid, before, after);
                    // doc pdvd/30 follow-up: does the pre-drop point list trace
                    // the segment's own (possibly bent) shape, or a straight
                    // chord between its two ends?  Report each point's
                    // perpendicular distance from the straight line through
                    // before_pts.front()/back() -- near-zero everywhere means
                    // "straight interpolation", real excursions mean the
                    // resampler carried forward genuine (bent) geometry that
                    // still found no charge.
                    if (before_pts.size() >= 3) {
                        const auto& a = before_pts.front();
                        const auto& b = before_pts.back();
                        const double ab = (b - a).magnitude();
                        double max_perp = 0, sum_perp = 0;
                        for (const auto& p : before_pts) {
                            double perp = ab > 0 ? ((p - a).cross(b - a)).magnitude() / ab : 0;
                            max_perp = std::max(max_perp, perp);
                            sum_perp += perp;
                        }
                        SPDLOG_LOGGER_DEBUG(s_log,
                            "do_multi_tracking: WCT_DQDX_DROP_DEBUG segment gi={} cluster={} "
                            "pre-drop shape: n={} chord={:.2f}cm max_perp_dev={:.3f}cm mean_perp_dev={:.3f}cm",
                            eb.segment->get_graph_index(), cid, before_pts.size(),
                            ab / units::cm, max_perp / units::cm, sum_perp / before_pts.size() / units::cm);
                    }
                }
            }
        }
        if (n_fits_after != n_fits_before) {
            SPDLOG_LOGGER_DEBUG(s_log,
                                "do_multi_tracking: pre-dQ/dx form_map_graph dropped {} of {} "
                                "trajectory point(s) with zero plane quantity",
                                n_fits_before - n_fits_after, n_fits_before);
        }
        // if (m_perf) std::cout << "do_multiple_tracking timing: form_map_graph took " << DST_MS(DST_Clock::now() - t_dst).count() << " ms" << std::endl; t_dst = DST_Clock::now();



        if (m_defer_dqdx && m_cluster_filter) {   // pr_ml doc 92 O851 (set_defer_dqdx): only the charge cells now, the fit when it is known to be the last
            dqdx_mark_shared_cells();
            m_waiting_dqdx = {m_cluster_filter, end_point_limit, flag_dQ_dx_fit_reg};
        }
        else dQ_dx_multi_fit(end_point_limit, flag_dQ_dx_fit_reg);
        traj_dump_fits("fit3");
        vtx_dump("fit3");
        // doc sbnd_xin/docs/pr/108 Test A -- DEBUG-ONLY self-check, enabled by
        // WCT_DQDX_ASSOC_CHECK=1 (no config, no knob; unset => no code path).
        // Claim under test: the dQ/dx fit depends on the exclusion fit only
        // through the trajectory point set/positions, never through the
        // association maps (the prototype never re-associates before its
        // dQ/dx fit).  Snapshot every fitted dQ/dx, rebuild the associations
        // with the OPPOSITE flag_exclusion on the SAME point set (keep-all
        // forced so no point is dropped), refit dQ/dx, report max |delta|,
        // then restore the snapshot bit-for-bit.
        {
            static const bool assoc_check = (getenv("WCT_DQDX_ASSOC_CHECK") != nullptr);
            if (assoc_check) {
                std::vector<std::pair<PR::SegmentPtr, std::vector<PR::Fit>>> snap_seg;
                std::vector<std::pair<PR::VertexPtr, PR::Fit>> snap_vtx;
                for (const auto& ed : get_segment_edges()) {
                    auto sg = (*m_graph)[ed].segment;
                    if (sg) snap_seg.emplace_back(sg, sg->fits());
                }
                for (auto vd : m_ordered_nodes_vec) {
                    auto vtx = (*m_graph)[vd].vertex;
                    if (vtx) snap_vtx.emplace_back(vtx, vtx->fit());
                }
                for (auto vd : m_ordered_nodes_vec) {
                    auto vtx = (*m_graph)[vd].vertex;
                    if (!vtx) continue;
                    bool ff = vtx->flag_fix(); vtx->reset_fit_prop(); vtx->flag_fix(ff);
                }
                for (const auto& ed : get_segment_edges()) {
                    auto sg = (*m_graph)[ed].segment;
                    if (sg) sg->reset_fit_prop();
                }
                m_keep_zero_quantity_points = true;
                form_map_graph(!flag_exclusion, m_params.end_point_factor, m_params.mid_point_factor, m_params.nlevel, m_params.time_tick_cut, m_params.charge_cut);
                m_keep_zero_quantity_points = false;
                dQ_dx_multi_fit(end_point_limit, flag_dQ_dx_fit_reg);
                size_t npts = 0, nmis = 0; double max_dq = 0, max_dx = 0, max_pos = 0;
                for (auto& [sg, fits0] : snap_seg) {
                    const auto& fits1 = sg->fits();
                    if (fits1.size() != fits0.size()) { nmis++; continue; }
                    for (size_t i = 0; i < fits0.size(); ++i) {
                        npts++;
                        max_dq  = std::max(max_dq,  std::abs(fits1[i].dQ - fits0[i].dQ));
                        max_dx  = std::max(max_dx,  std::abs(fits1[i].dx - fits0[i].dx));
                        max_pos = std::max(max_pos, (fits1[i].point - fits0[i].point).magnitude());
                    }
                }
                for (auto& [vtx, f0] : snap_vtx) {
                    max_dq = std::max(max_dq, std::abs(vtx->fit().dQ - f0.dQ));
                    max_dx = std::max(max_dx, std::abs(vtx->fit().dx - f0.dx));
                }
                s_log->info("dqdx_assoc_check: flag_exclusion={} -> refit with {}: {} segment points ({} segments with changed point count), max|dQ| {} max|dx| {} cm max|dpos| {} cm",
                          flag_exclusion, !flag_exclusion, npts, nmis, max_dq, max_dx / units::cm, max_pos / units::cm);
                for (auto& [sg, fits0] : snap_seg) sg->fits(fits0);
                for (auto& [vtx, f0] : snap_vtx) vtx->fit(f0);
            }
        }
        // if (m_perf) std::cout << "do_multiple_tracking timing: dQ/dx fitting took " << DST_MS(DST_Clock::now() - t_dst).count() << " ms" << std::endl; t_dst = DST_Clock::now();


        // for (auto e_it = edge_range.first; e_it != edge_range.second; ++e_it) {
        //     auto& edge_bundle = (*m_graph)[*e_it];
        //     if (edge_bundle.segment) {
        //         std::cout << "Segment fits size: " << edge_bundle.segment->fits().size() << std::endl;
        //         for (const auto& fit : edge_bundle.segment->fits()) {
        //             std::cout << "  Fit point: " << fit.point << " " << fit.index << " " << fit.dQ << " " << fit.dx/units::cm << " " << fit.reduced_chi2 << std::endl;
        //         }
        //     }
        // }
        // for (auto vp = boost::vertices(*m_graph); vp.first != vp.second; ++vp.first) {
        //     auto vd = *vp.first;
        //     auto& v_bundle = (*m_graph)[vd];
        //     if (v_bundle.vertex) {
        //         std::cout << v_bundle.vertex->fit().point << " VTX " << v_bundle.vertex->fit().index << " " << v_bundle.vertex->fit().dQ << " " << v_bundle.vertex->fit().dx/units::cm << " " << v_bundle.vertex->fit().reduced_chi2 << std::endl;
        //     }
        // }

    }

    // Update "fit" DynamicPointCloud for all segments after multi-tracking
    for (const auto& ed : get_segment_edges()) {
        auto& edge_bundle = (*m_graph)[ed];
        if (edge_bundle.segment && !edge_bundle.segment->fits().empty())
            PR::create_segment_fit_point_cloud(edge_bundle.segment, m_dv, "fit");
    }

    // if (m_perf) std::cout << "do_multiple_tracking timing: filling results took " << DST_MS(DST_Clock::now() - t_dst).count() << " ms" << std::endl; t_dst = DST_Clock::now(); m_perf = false;

    m_cluster_filter = nullptr;
}


void TrackFitting::do_single_tracking(std::shared_ptr<PR::Segment> segment, bool flag_dQ_dx_fit_reg, bool flag_dQ_dx_fit, bool flag_force_load_data, bool flag_hack, Facade::Cluster* cluster_filter) {
    m_cluster_filter = cluster_filter;
    // using DST_Clock = std::chrono::steady_clock;
    // using DST_MS = std::chrono::duration<double, std::milli>;
    // auto t_dst = DST_Clock::now();
    // m_perf = true;

      // Clear all internal tracking vectors
    fine_tracking_path.clear();
    dQ.clear();
    dx.clear();
    pu.clear();
    pv.clear();
    pw.clear();
    pt.clear();
    paf.clear();
    reduced_chi2.clear();
    
    bool flag_1st_tracking = true;
    bool flag_2nd_tracking = true;   // prototype always does 2nd pass; was wrongly disabled
    bool flag_dQ_dx = flag_dQ_dx_fit;
    
    // Prepare the data for the fit - collect charge information from 2D projections.
    // prepare_data() is only called when new clusters have been added (dirty flag).
    // fill_global_rb_map() only runs once (it self-guards internally).
    if (flag_force_load_data || m_charge_data_dirty) {
        prepare_data();
    }
    if (flag_force_load_data || global_rb_map.size() == 0){
        fill_global_rb_map();
    }
    // if (m_perf) std::cout << "do_single_tracking timing: prepare_data took " << DST_MS(DST_Clock::now() - t_dst).count() << " ms" << std::endl; t_dst = DST_Clock::now();

    // std::cout << "Global Blob Map: " << global_rb_map.size() << std::endl;

    // First round of organizing the path from the path_wcps (shortest path)
    double low_dis_limit = m_params.low_dis_limit;
    double end_point_limit = m_params.end_point_limit;

    if (m_segments.find(segment) == m_segments.end()) {
        // Handle empty segments case - could log warning or return
        return;
    }
    // auto segment = *m_segments.begin();
    
    if (stm_path_debug()) {
        std::vector<WireCell::Point> seed;
        for (const auto& w : segment->wcpts()) seed.emplace_back(w.point.x(), w.point.y(), w.point.z());
        stm_path_dump(m_path_debug_tag, "seed", seed);
    }

    auto pts = organize_orig_path(segment, low_dis_limit, end_point_limit); 
    stm_path_dump(m_path_debug_tag, "org1", pts);
    // doc pdvd/111 seed_recenter_sigma: C++ default 0 => not called => byte-identical.
    if (m_params.seed_recenter_sigma > 0 && pts.size() > 2) {
        recenter_seed_path(segment, pts, 0.5 * low_dis_limit);
        stm_path_dump(m_path_debug_tag, "org1r", pts);
    }
    if (pts.size() == 0) return;
    else if (pts.size() == 1) {
        const auto& segment_wcpts = segment->wcpts();
        if (!segment_wcpts.empty()) {
            const auto& last_segment_point = segment_wcpts.back().point;
            if (sqrt(pow(last_segment_point.x() - pts.back().x(), 2) + 
                     pow(last_segment_point.y() - pts.back().y(), 2) + 
                     pow(last_segment_point.z() - pts.back().z(), 2)) < 0.01*units::cm) {
                return;
            } else {
                WireCell::Point p2(last_segment_point.x(), last_segment_point.y(), last_segment_point.z());
                pts.push_back(p2);
            }
        }
    }

    // std::cout << "After organization " << pts.size() << std::endl;

    std::vector<std::pair<WireCell::Point, std::shared_ptr<PR::Segment>>> ptss;
    for (const auto& pt : pts) {
        ptss.emplace_back(pt, segment);
    }
    // if (m_perf) std::cout << "do_single_tracking timing: organize path " << DST_MS(DST_Clock::now() - t_dst).count() << " ms" << std::endl; t_dst = DST_Clock::now();


    if (flag_1st_tracking) {
        form_map(ptss, m_params.end_point_factor, m_params.mid_point_factor, m_params.nlevel, m_params.time_tick_cut, m_params.charge_cut);
        stm_path_dump(m_path_debug_tag, "map1", ptss);
        // if (m_perf) std::cout << "do_single_tracking timing: form_map took " << DST_MS(DST_Clock::now() - t_dst).count() << " ms" << std::endl; t_dst = DST_Clock::now();

        trajectory_fit(ptss, 1, m_params.div_sigma);
        stm_path_dump(m_path_debug_tag, "fit1", ptss);
        // if (m_perf) std::cout << "do_single_tracking timing: 1st trajectory_fit took " << DST_MS(DST_Clock::now() - t_dst).count() << " ms" << std::endl; t_dst = DST_Clock::now();
    }
    // Check for very close start/end points and reset if needed
    if (ptss.size() == 2) {
        if (sqrt(pow(ptss.front().first.x() - ptss.back().first.x(), 2) + 
                 pow(ptss.front().first.y() - ptss.back().first.y(), 2) + 
                 pow(ptss.front().first.z() - ptss.back().first.z(), 2)) < 0.1*units::cm) {
            ptss.clear();
            const auto& segment_wcpts = segment->wcpts();
            WireCell::Point p1(segment_wcpts.front().point.x(), segment_wcpts.front().point.y(), segment_wcpts.front().point.z());
            ptss.push_back(std::make_pair(p1,segment));
            WireCell::Point p2(segment_wcpts.back().point.x(), segment_wcpts.back().point.y(), segment_wcpts.back().point.z());
            ptss.push_back(std::make_pair(p2,segment));
        }
    } 
    
    if (ptss.size() <= 1) return;
    
    if (flag_2nd_tracking) {
        // Second round trajectory fit with tighter parameters
        low_dis_limit = m_params.low_dis_limit/2.;
        end_point_limit = m_params.end_point_limit/2.;

        pts.clear();
        for (const auto& pt_pair : ptss) {
            pts.push_back(pt_pair.first);
        }
        

        // // hack pts 
        // pts.resize(18);
        // pts[0] = WireCell::Point(2192.13, -873.682, 2094.73);
        // pts[1] = WireCell::Point(2190.05, -877.433, 2095.44);
        // pts[2] = WireCell::Point(2187.79, -882.693, 2096.37);
        // pts[3] = WireCell::Point(2181.57, -896.034, 2099.36);
        // pts[4] = WireCell::Point(2178.83, -904.709, 2100.54);
        // pts[5] = WireCell::Point(2173.46, -917.087, 2103.09);
        // pts[6] = WireCell::Point(2168.32, -927.231, 2105.47);
        // pts[7] = WireCell::Point(2162.27, -938.16, 2108.49);
        // pts[8] = WireCell::Point(2158.9, -946.832, 2110.14);
        // pts[9] = WireCell::Point(2153.28, -958.607, 2113.05);
        // pts[10] = WireCell::Point(2147.69, -966.479, 2115.99);
        // pts[11] = WireCell::Point(2143.06, -977.06, 2118.02);
        // pts[12] = WireCell::Point(2139.68, -984.335, 2119.6);
        // pts[13] = WireCell::Point(2134.63, -997.786, 2121.84);
        // pts[14] = WireCell::Point(2127.28, -1006.52, 2125.44);
        // pts[15] = WireCell::Point(2123.03, -1016.8, 2127.48);
        // pts[16] = WireCell::Point(2121.65, -1024.26, 2128.3);
        // pts[17] = WireCell::Point(2122.02, -1026.47, 2128.18);
        // //

        organize_ps_path(segment, pts, low_dis_limit, end_point_limit);
        stm_path_dump(m_path_debug_tag, "org2", pts);
        // if (m_perf) std::cout << "do_single_tracking timing: organize path " << DST_MS(DST_Clock::now() - t_dst).count() << " ms" << std::endl; t_dst = DST_Clock::now();

        
        // std::cout << pts.size() << std::endl;
        // for (size_t i = 0; i < pts.size(); ++i) {
        //     std::cout << "pts[" << i << "] = (" << pts[i].x() << ", " << pts[i].y() << ", " << pts[i].z() << ")" << std::endl;
        // }

        ptss.clear();
        for (const auto& pt : pts) {
            ptss.emplace_back(pt, segment);
        }
        form_map(ptss, m_params.end_point_factor, m_params.mid_point_factor, m_params.nlevel, m_params.time_tick_cut, m_params.charge_cut);
        stm_path_dump(m_path_debug_tag, "map2", ptss);
        // if (m_perf) std::cout << "do_single_tracking timing: form_map took " << DST_MS(DST_Clock::now() - t_dst).count() << " ms" << std::endl; t_dst = DST_Clock::now();

        trajectory_fit(ptss, 2, m_params.div_sigma);
        stm_path_dump(m_path_debug_tag, "fit2", ptss);
        // if (m_perf) std::cout << "do_single_tracking timing: 2nd trajectory_fit took " << DST_MS(DST_Clock::now() - t_dst).count() << " ms" << std::endl;t_dst = DST_Clock::now();

        pts.clear();
        for (const auto& pt_pair : ptss) {
            pts.push_back(pt_pair.first);
        }
        
        // Final path organization
        organize_ps_path(segment, pts, low_dis_limit, 0);
        stm_path_dump(m_path_debug_tag, "org3", pts);

        // doc pdhd/11: charge-test what that fill just inserted.  The middle
        // resample above interpolates a straight line across every gap, and it is
        // the LAST thing to touch positions -- no form_map, no
        // examine_point_association and no skip_trajectory_point runs between here
        // and the PR::Fit construction -- so points the chain already rejected for
        // having no charge on any plane come back and reach the output.  Re-apply
        // form_map's own keep rule (qU + qV + qW > 0); it is the same test, the
        // same thresholds and the same code the two earlier stages used.
        // The size guard mirrors the degenerate handling below: never hand the
        // projection loop a path this test emptied.
        // m_params.traj_final_fill_charge_test <= 0 (default) => not called =>
        // byte-identical.
        if (m_params.traj_final_fill_charge_test > 0 && pts.size() > 1) {
            std::vector<std::pair<WireCell::Point, std::shared_ptr<PR::Segment>>> ptss_final;
            ptss_final.reserve(pts.size());
            for (const auto& pt : pts) ptss_final.emplace_back(pt, segment);
            form_map(ptss_final, m_params.end_point_factor, m_params.mid_point_factor,
                     m_params.nlevel, m_params.time_tick_cut, m_params.charge_cut);
            if (ptss_final.size() > 1) {
                pts.clear();
                pts.reserve(ptss_final.size());
                for (const auto& pr : ptss_final) pts.push_back(pr.first);
            }
            stm_path_dump(m_path_debug_tag, "org3f", pts);
        }
        // if (m_perf) std::cout << "do_single_tracking timing: organize path " << DST_MS(DST_Clock::now() - t_dst).count() << " ms" << std::endl; t_dst = DST_Clock::now();


        // Check for very close start/end points and reset if needed
        if (pts.size() == 2) {
            if (sqrt(pow(pts.front().x() - pts.back().x(), 2) + 
                 pow(pts.front().y() - pts.back().y(), 2) + 
                 pow(pts.front().z() - pts.back().z(), 2)) < 0.1*units::cm) {
            pts.clear();
            const auto& segment_wcpts = segment->wcpts();
            WireCell::Point p1(segment_wcpts.front().point.x(), segment_wcpts.front().point.y(), segment_wcpts.front().point.z());
            pts.push_back(p1);
            WireCell::Point p2(segment_wcpts.back().point.x(), segment_wcpts.back().point.y(), segment_wcpts.back().point.z());
            pts.push_back(p2);
            }
        }

        // std::cout << pts.size() << std::endl;
        // for (size_t i = 0; i < pts.size(); ++i) {
        //     std::cout << "pts[" << i << "] = (" << pts[i].x() << ", " << pts[i].y() << ", " << pts[i].z() << ")" << std::endl;
        // }

        // if (flag_hack){
        //     // hack pts ...
        //     pts.clear();
        //     pts.push_back(WireCell::Point(219.209*units::cm, -87.2848*units::cm, 209.453*units::cm));
        //     pts.push_back(WireCell::Point(219.011*units::cm, -87.8189*units::cm, 209.55*units::cm));
        //     pts.push_back(WireCell::Point(218.613*units::cm, -88.663*units::cm, 209.722*units::cm));
        //     pts.push_back(WireCell::Point(218.329*units::cm, -89.169*units::cm, 209.853*units::cm));
        //     pts.push_back(WireCell::Point(218.09*units::cm, -89.8885*units::cm, 209.969*units::cm));
        //     pts.push_back(WireCell::Point(217.858*units::cm, -90.3128*units::cm, 210.076*units::cm));
        //     pts.push_back(WireCell::Point(217.627*units::cm, -90.7371*units::cm, 210.184*units::cm));
        //     pts.push_back(WireCell::Point(217.423*units::cm, -91.4211*units::cm, 210.266*units::cm));
        //     pts.push_back(WireCell::Point(217.111*units::cm, -91.8551*units::cm, 210.423*units::cm));
        //     pts.push_back(WireCell::Point(216.84*units::cm, -92.3369*units::cm, 210.55*units::cm));
        //     pts.push_back(WireCell::Point(216.248*units::cm, -92.7898*units::cm, 210.798*units::cm));
            
        //     // pts.clear();
        //     // pts.push_back(WireCell::Point(216.165*units::cm, -93.8529*units::cm, 210.894*units::cm));
        //     // pts.push_back(WireCell::Point(215.996*units::cm, -94.3005*units::cm, 210.942*units::cm));
        //     // pts.push_back(WireCell::Point(215.888*units::cm, -94.8903*units::cm, 211.002*units::cm));
        //     // pts.push_back(WireCell::Point(215.38*units::cm, -95.4503*units::cm, 211.276*units::cm));
        //     // pts.push_back(WireCell::Point(215.128*units::cm, -96.2677*units::cm, 211.414*units::cm));
        //     // pts.push_back(WireCell::Point(214.801*units::cm, -96.7483*units::cm, 211.583*units::cm));
        //     // pts.push_back(WireCell::Point(214.429*units::cm, -97.4961*units::cm, 211.745*units::cm));
        //     // pts.push_back(WireCell::Point(214.225*units::cm, -98.0668*units::cm, 211.862*units::cm));
        //     // pts.push_back(WireCell::Point(213.766*units::cm, -98.833*units::cm, 212.054*units::cm));
        //     // pts.push_back(WireCell::Point(213.401*units::cm, -99.5325*units::cm, 212.199*units::cm));
        //     // pts.push_back(WireCell::Point(213.182*units::cm, -100.042*units::cm, 212.303*units::cm));
        //     // pts.push_back(WireCell::Point(212.763*units::cm, -100.63*units::cm, 212.518*units::cm));
        //     // pts.push_back(WireCell::Point(212.414*units::cm, -101.107*units::cm, 212.697*units::cm));
        //     // pts.push_back(WireCell::Point(212.25*units::cm, -101.563*units::cm, 212.785*units::cm));
        //     // pts.push_back(WireCell::Point(212.086*units::cm, -102.018*units::cm, 212.872*units::cm));
        //     // pts.push_back(WireCell::Point(212.224*units::cm, -102.854*units::cm, 212.839*units::cm));
        //     //

        //     // pts.clear();
        //     // pts.push_back(WireCell::Point(219.209 * units::cm, -87.2848 * units::cm, 209.453 * units::cm));
        //     // pts.push_back(WireCell::Point(218.997 * units::cm, -87.8182 * units::cm, 209.557 * units::cm));
        //     // pts.push_back(WireCell::Point(218.806 * units::cm, -88.253 * units::cm, 209.641 * units::cm));
        //     // pts.push_back(WireCell::Point(218.615 * units::cm, -88.6879 * units::cm, 209.725 * units::cm));
        //     // pts.push_back(WireCell::Point(218.337 * units::cm, -89.1079 * units::cm, 209.836 * units::cm));
        //     // pts.push_back(WireCell::Point(218.051 * units::cm, -89.8565 * units::cm, 209.978 * units::cm));
        //     // pts.push_back(WireCell::Point(217.77 * units::cm, -90.5317 * units::cm, 210.12 * units::cm));
        //     // pts.push_back(WireCell::Point(217.472 * units::cm, -91.2331 * units::cm, 210.25 * units::cm));
        //     // pts.push_back(WireCell::Point(217.058 * units::cm, -91.8449 * units::cm, 210.441 * units::cm));
        //     // pts.push_back(WireCell::Point(216.822 * units::cm, -92.5268 * units::cm, 210.548 * units::cm));
        //     // pts.push_back(WireCell::Point(216.61 * units::cm, -92.9509 * units::cm, 210.65 * units::cm));
        //     // pts.push_back(WireCell::Point(216.308 * units::cm, -93.6788 * units::cm, 210.81 * units::cm));
        //     // pts.push_back(WireCell::Point(215.992 * units::cm, -94.2301 * units::cm, 210.939 * units::cm));
        //     // pts.push_back(WireCell::Point(215.791 * units::cm, -94.7826 * units::cm, 211.062 * units::cm));
        //     // pts.push_back(WireCell::Point(215.532 * units::cm, -95.1674 * units::cm, 211.193 * units::cm));
        //     // pts.push_back(WireCell::Point(215.274 * units::cm, -95.8492 * units::cm, 211.346 * units::cm));
        //     // pts.push_back(WireCell::Point(215.038 * units::cm, -96.3231 * units::cm, 211.467 * units::cm));
        //     // pts.push_back(WireCell::Point(214.741 * units::cm, -96.7608 * units::cm, 211.604 * units::cm));
        //     // pts.push_back(WireCell::Point(214.444 * units::cm, -97.1985 * units::cm, 211.741 * units::cm));
        //     // pts.push_back(WireCell::Point(214.282 * units::cm, -97.8976 * units::cm, 211.824 * units::cm));
        //     // pts.push_back(WireCell::Point(214.026 * units::cm, -98.3316 * units::cm, 211.943 * units::cm));
        //     // pts.push_back(WireCell::Point(213.682 * units::cm, -99.0357 * units::cm, 212.085 * units::cm));
        //     // pts.push_back(WireCell::Point(213.368 * units::cm, -99.7199 * units::cm, 212.216 * units::cm));
        //     // pts.push_back(WireCell::Point(213.101 * units::cm, -100.164 * units::cm, 212.341 * units::cm));
        //     // pts.push_back(WireCell::Point(212.742 * units::cm, -100.639 * units::cm, 212.527 * units::cm));
        //     // pts.push_back(WireCell::Point(212.514 * units::cm, -101.179 * units::cm, 212.647 * units::cm));
        //     // pts.push_back(WireCell::Point(212.117 * units::cm, -101.817 * units::cm, 212.831 * units::cm));
        //     // pts.push_back(WireCell::Point(211.977 * units::cm, -102.455 * units::cm, 212.891 * units::cm));
        // }    

        // A degenerate candidate can be whittled down to a single point by the
        // 2nd trajectory_fit (doc 60; SBND evt 278794, a 4.7 cm 5-point steiner
        // stub from TaggerCheckSTM::search_other_tracks went 5 -> 3 -> 1).
        // dQ_dx_fit and dQ_dx_fill then both bail out at their
        // fine_tracking_path.size() <= 1 guard -- prototype
        // (PR3DCluster_dQ_dx_fit.h lines 267, 369) does the same -- leaving
        // dQ/dx/reduced_chi2 empty while pu..paf below would get one entry
        // each, which trips the consistency check at the end of this function.
        // The prototype carries the empty dQ and lets its caller drop the track
        // (`if (dQ.size() > 1)`, PR3DCluster_pattern_recognition.h line 262);
        // our caller already tests fits().size() > 1 (TaggerCheckSTM.cxx), so
        // return with every output vector still cleared and let it filter.
        // Mirrors the ptss.size() <= 1 guard after the 1st pass above.  Must
        // sit inside the flag_2nd_tracking block: the projection loop is here,
        // not after it.
        if (pts.size() <= 1) return;

        // Generate 2D projections
        pu.clear();
        pv.clear();
        pw.clear();
        pt.clear();
        ptss.clear();
        paf.clear();
        size_t n_unmapped_skipped = 0;                                   // doc pdvd/45 sec 13
        std::tuple<int, int, WireCell::Point> unmapped_first{-1, -1, WireCell::Point()};
        for (const auto& p : pts) {
            auto cluster = segment->cluster();
            const auto transform = m_pcts->pc_transform(cluster->get_scope_transform(cluster->get_default_scope()));
            double cluster_t0 = cluster->get_cluster_t0();

            auto test_wpid = m_dv->contained_by(p);

            if (test_wpid.apa()==-1) continue;
            int apa = test_wpid.apa();
            int face = test_wpid.face();

            auto p_raw = transform->backward(p, cluster_t0, face, apa);
            WirePlaneId wpid(kAllLayers, face, apa);
            auto offset_it = wpid_offsets.find(wpid);
            auto slope_it = wpid_slopes.find(wpid);
            // doc pdvd/45 sec 13: contained_by() can name an (apa, face) that has
            // no wire planes -- PDVD 039253/16 cluster 37's gap-bridging points at
            // y ~ 1 cm land in apa 2 face 0, which wpid_offsets/wpid_slopes never
            // received (the face is not in the grouping's geometry) -- and the
            // std::get<0>(end()->second) below then reads garbage: pu/pv/pw/pt of
            // those 61 points are denormals that differ run to run, the dQ/dx fit
            // sees no cells for them and leaves the 50000 e initial guess.  The
            // first-pass loop (trajectory_fit) already skips such a point with a
            // WARN; proj_skip_unmapped_face > 0 does the same here.  Default 0 =
            // legacy = byte-identical (the UB path, kept for the gate).
            if (offset_it == wpid_offsets.end() || slope_it == wpid_slopes.end()) {
                if (m_params.proj_skip_unmapped_face > 0) {
                    ++n_unmapped_skipped;
                    if (n_unmapped_skipped == 1) unmapped_first = std::make_tuple(apa, face, p);
                    continue;
                }
            }

            auto offset_t = std::get<0>(offset_it->second);
            auto offset_u = std::get<1>(offset_it->second);
            auto offset_v = std::get<2>(offset_it->second);
            auto offset_w = std::get<3>(offset_it->second);
            auto slope_x = std::get<0>(slope_it->second);
            auto slope_yu = std::get<1>(slope_it->second).first;
            auto slope_zu = std::get<1>(slope_it->second).second;
            auto slope_yv = std::get<2>(slope_it->second).first;
            auto slope_zv = std::get<2>(slope_it->second).second;
            auto slope_yw = std::get<3>(slope_it->second).first;
            auto slope_zw = std::get<3>(slope_it->second).second;

            ptss.emplace_back(p, segment);
            pu.push_back(offset_u + (slope_yu * p_raw.y() + slope_zu * p_raw.z()));
            pv.push_back(offset_v + (slope_yv * p_raw.y() + slope_zv * p_raw.z()));
            pw.push_back(offset_w + (slope_yw * p_raw.y() + slope_zw * p_raw.z()));
            pt.push_back(offset_t + slope_x * p_raw.x());
            paf.push_back(std::make_pair(apa, face));

        }
        if (n_unmapped_skipped) {
            const auto& [ua, uf, up] = unmapped_first;
            SPDLOG_LOGGER_WARN(s_log, "do_single_tracking: skipped {} of {} 2nd-pass path point(s) in a volume with no wire planes (apa={} face={}; first at ({:.2f},{:.2f},{:.2f}) cm) -- proj_skip_unmapped_face",
                               n_unmapped_skipped, pts.size(), ua, uf, up.x()/units::cm, up.y()/units::cm, up.z()/units::cm);
        }
    }
    
    
    fine_tracking_path = ptss;
    // if (m_perf) std::cout << "do_single_tracking timing: organize data " << DST_MS(DST_Clock::now() - t_dst).count() << " ms" << std::endl; t_dst = DST_Clock::now();


    if (flag_dQ_dx) {
        // Store the fine tracking path as pairs of (Point, Segment)
        // Perform dQ/dx fit using the prepared charge data
        dQ_dx_fit(end_point_limit, flag_dQ_dx_fit_reg);
    } else {
        dQ_dx_fill(end_point_limit);
    }
    // if (m_perf) std::cout << "do_single_tracking timing: dQ_dx fit/fill took " << DST_MS(DST_Clock::now() - t_dst).count() << " ms" << std::endl; t_dst = DST_Clock::now();

    // Now put the results back into the
    // Create vector of Fit objects from the internal tracking results
    std::vector<PR::Fit> segment_fits;
    segment_fits.reserve(fine_tracking_path.size());
    
    // Check that all vectors have consistent sizes.
    //
    // This is reachable on well-formed input and must not kill the job.  The
    // doc-60 guard above catches the degenerate case where the *input* is
    // whittled to <=1 point, but the 2nd-pass projection loop also drops
    // points on its own, via the `if (test_wpid.apa()==-1) continue;` at
    // :8533 -- a fit point outside every detector volume.  That can leave
    // ptss (hence fine_tracking_path) at <=1 entry even though pts.size() > 1,
    // whereupon dQ_dx_fit/dQ_dx_fill bail at their own
    // fine_tracking_path.size() <= 1 guard and leave dQ/dx/reduced_chi2
    // empty against a non-empty pu..paf -- exactly this mismatch.  Seen on
    // SBND MCP2025C evt 386354 (a 2.2 cm main cluster), which aborted the
    // whole job with an uncaught std::runtime_error.
    //
    // Response follows the contract doc 60 already established for the
    // sibling case (prototype PR3DCluster_pattern_recognition.h:262 carries
    // the empty dQ and lets the caller drop the track): clear every output
    // and return, so the callers' own `fine_path.size() > 1` /
    // `fits().size() > 1` filters (NeutrinoPatternBase.cxx:449,
    // TaggerCheckSTM.cxx) discard this segment.  Strictly scoped: this path
    // is only entered where the old code threw, so every fit that used to
    // succeed is untouched.
    size_t npoints = fine_tracking_path.size();
    if (dQ.size() != npoints || dx.size() != npoints ||
        pu.size() != npoints || pv.size() != npoints ||
        pw.size() != npoints || pt.size() != npoints ||
        reduced_chi2.size() != npoints) {
        SPDLOG_LOGGER_WARN(s_log,
            "TrackFitting::do_single_tracking: inconsistent fit-output sizes "
            "(path={} dQ={} dx={} pu={} pv={} pw={} pt={} chi2={}); dropping this "
            "segment's fit", npoints, dQ.size(), dx.size(), pu.size(), pv.size(),
            pw.size(), pt.size(), reduced_chi2.size());
        fine_tracking_path.clear();
        dQ.clear(); dx.clear();
        pu.clear(); pv.clear(); pw.clear(); pt.clear();
        reduced_chi2.clear(); paf.clear();
        return;
    }
    
    stm_path_dump(m_path_debug_tag, "final", fine_tracking_path);

    // Calculate cumulative range (distance along track)
    std::vector<double> cumulative_range(npoints, 0.0);
    if (npoints > 1) {
        for (size_t i = 1; i < npoints; ++i) {
            const auto& p1 = fine_tracking_path[i-1].first;
            const auto& p2 = fine_tracking_path[i].first;
            double step_distance = sqrt(pow(p2.x() - p1.x(), 2) + 
                                      pow(p2.y() - p1.y(), 2) + 
                                      pow(p2.z() - p1.z(), 2));
            cumulative_range[i] = cumulative_range[i-1] + step_distance;
        }
    }
    
    // Convert internal results to PR::Fit objects
    std::vector<geo_point_t> path_points;
    path_points.reserve(fine_tracking_path.size());
    for (size_t i = 0; i < npoints; ++i) {
        PR::Fit fit;
        
        // Set the fitted 3D point
        fit.point = fine_tracking_path[i].first;
        path_points.push_back(fit.point);

        // Set physics quantities
        fit.dQ =  dQ[i];
        fit.dx = dx[i];
        fit.pu = pu[i];
        fit.pv = pv[i];
        fit.pw = pw[i];
        fit.pt = pt[i];
        fit.paf = paf[i];
        // std::cout <<"test " << fit.paf.first << " " << fit.paf.second << " " << paf[i].first << " " << paf[i].second << std::endl;
        fit.reduced_chi2 = reduced_chi2[i];

        // doc pdvd/56 T4: writer-only per-plane dead-channel flags, already
        // computed by dQ_dx_fit's regulariser.  Bounds-guarded, not .at(i):
        // dQ_dx_fill's placeholder path resizes these to fine_tracking_path's
        // size (all 0), but a caller that skips both leaves them empty, and
        // "no information" (Fit's own false default) is the correct read then.
        if (i < reg_flag_u.size()) fit.reg_flag_u = reg_flag_u[i];
        if (i < reg_flag_v.size()) fit.reg_flag_v = reg_flag_v[i];
        if (i < reg_flag_w.size()) fit.reg_flag_w = reg_flag_w[i];

        // Set trajectory information
        fit.index = static_cast<int>(i);
        fit.range = cumulative_range[i];

        // Set fix flags (typically fix endpoints for track fitting)
        fit.flag_fix = false;
        segment_fits.push_back(fit);
    }

    // Assign the fits to the segment
    segment->fits(segment_fits);

    // replace point cloud after track fitting ...
    PR::create_segment_point_cloud(segment, path_points, m_dv, "main");
    PR::create_segment_fit_point_cloud(segment, m_dv, "fit");
    // if (m_perf) std::cout << "do_single_tracking timing: fill data " << DST_MS(DST_Clock::now() - t_dst).count() << " ms" << std::endl; t_dst = DST_Clock::now(); m_perf = false;

    m_cluster_filter = nullptr;
}
