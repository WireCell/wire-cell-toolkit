
#include "improvecluster_1.h"
#include <chrono>

WIRECELL_FACTORY(ImproveCluster_1, WireCell::Clus::ImproveCluster_1,
                 WireCell::INamed, WireCell::IConfigurable, WireCell::IPCTreeMutate)

using namespace WireCell;
using namespace WireCell::Clus;
using namespace WireCell::Clus::Facade;
using namespace WireCell::PointCloud::Tree;

// Segregate this weird choice for namespace.
namespace WCF = WireCell::Clus::Facade;

// Nick name for less typing.
namespace WRG = WireCell::RayGrid;

namespace WireCell::Clus {

    ImproveCluster_1::ImproveCluster_1()
        : Aux::Logger("ImproveCluster_1", "clus")
    {
    }

    ImproveCluster_1::~ImproveCluster_1() 
    {
    }

    void ImproveCluster_1::configure(const WireCell::Configuration& cfg)
    {
        // Base class configure() handles NeedDV, NeedPCTS, samplers, and anodes.
        RetileCluster::configure(cfg);
        // doc pdvd/40 round 3.  Both default to the historical filter; a config
        // that never mentions the keys runs bit-for-bit as before.
        m_bad_blob_max_run = get(cfg, "bad_blob_max_run", m_bad_blob_max_run);
        m_bad_blob_report = get(cfg, "bad_blob_report", m_bad_blob_report);
        // doc pdhd/08.  Both default 0 = OFF; a config that never mentions the
        // keys runs bit-for-bit as before.
        m_hack_max_bridge = get(cfg, "hack_max_bridge", m_hack_max_bridge);
        m_bad_blob_run_merge = get(cfg, "bad_blob_run_merge", m_bad_blob_run_merge);
        // pr_ml doc 34 sec 8.9.  Default false = the legacy tiling, bit-for-bit.
        m_tiling_exact_center = get(cfg, "tiling_exact_center", m_tiling_exact_center);
    }

    Configuration ImproveCluster_1::default_configuration() const
    {
        Configuration cfg = RetileCluster::default_configuration();
        cfg["bad_blob_max_run"] = m_bad_blob_max_run;
        cfg["bad_blob_report"] = m_bad_blob_report;
        cfg["hack_max_bridge"] = m_hack_max_bridge;
        cfg["bad_blob_run_merge"] = m_bad_blob_run_merge;
        cfg["tiling_exact_center"] = m_tiling_exact_center;
        return cfg;
    }


    std::unique_ptr<ImproveCluster_1::node_t> ImproveCluster_1::mutate(node_t& node) const
    {
        using Clock = std::chrono::steady_clock;
        using MS = std::chrono::duration<double, std::milli>;
        auto t_mutate_start = Clock::now();
        auto t0 = Clock::now();

        // get the original cluster
        auto* orig_cluster = reinitialize(node);
        SPDLOG_LOGGER_TRACE(log, "timing: reinitialize took {} ms", MS(Clock::now()-t0).count());
        

        // std::cout << m_grouping->get_name() << " " << m_wpid_angles.size() << std::endl;

        const auto wpid_set = orig_cluster->wpids_blob_set();

        // // Needed in hack_activity() but call it here to avoid call overhead.
        // // find the highest and lowest points
        // auto pair_points = orig_cluster->get_two_boundary_wcps();
        // auto first_index  =   orig_cluster->get_closest_point_index(pair_points.first);
        // auto second_index =   orig_cluster->get_closest_point_index(pair_points.second);
        // std::vector<size_t> path_wcps = orig_cluster->graph_algorithms("basic_pid").shortest_path(first_index, second_index);


        // make a new node from the existing grouping
        auto& new_cluster = m_grouping->make_child(); // make a new cluster inside the existing grouping ...


        // std::cout << "Xin3: " << path_wcps.size() << " " << pair_points.first.x() << " " 
        //         << pair_points.first.y() << " " 
        //         << pair_points.first.z() << " | "
        //         << pair_points.second.x() << " " 
        //         << pair_points.second.y() << " " 
        //         << pair_points.second.z() << std::endl;
            

        for (auto it = wpid_set.begin(); it != wpid_set.end(); ++it) {
            int apa = it->apa();
            int face = it->face();
            const auto& angles = m_wpid_angles.at(*it);

            std::map<std::pair<int, int>, std::vector<WRG::measure_t> > map_slices_measures;
            
            // std::map<std::pair<int, int>, std::vector<WRG::measure_t> > map_slices_measures_orig;
            // get_activity(*orig_cluster, map_slices_measures_orig, apa, face);

            t0 = Clock::now();
            get_activity_improved(*orig_cluster, map_slices_measures, apa, face);
            SPDLOG_LOGGER_TRACE(log, "timing: get_activity_improved (apa={},face={}) took {} ms", apa, face, MS(Clock::now()-t0).count());

            // Step 2 (hack_activity_improved) is intentionally NOT called here.
            // The prototype's Improve_PR3DCluster_1 adds dead/good channels only — it
            // has no path-tube logic.  Path-tube hacking is performed exclusively by
            // ImproveCluster_2::mutate, which calls hack_activity_improved twice.

            // test ...
            // std::cout << "Test: Improved: " << map_slices_measures.size() << " " << orig_cluster->children().size() << std::endl;
            // for (const auto& [slice_key, measures] : map_slices_measures) {
            //     std::cout << "Slice: [" << slice_key.first << ", " << slice_key.second << ") ";
            //     for (size_t i = 2; i < 5; ++i) {
            //         bool in_range = false;
            //         int start_idx = -1;
            //         std::cout << "Layer " << i << " ";
            //         for (size_t idx = 0; idx < measures[i].size(); ++idx) {
            //             if (measures[i][idx] > 0.0) {
            //                 if (!in_range) {
            //                     start_idx = idx;
            //                     in_range = true;
            //                 }
            //             } else {
            //                 if (in_range) {
            //                     std::cout << "[" << start_idx << ", " << idx-1 << ") ";
            //                     in_range = false;
            //                 }
            //             }
            //         }
            //         if (in_range) {
            //             std::cout << "[" << start_idx << ", " << measures[i].size()-1 << ") ";
            //         }
            //     }
            //     std::cout << std::endl;
            // }



            // Step 3.
            t0 = Clock::now();
            auto iblobs = make_iblobs_improved(map_slices_measures, apa, face);
            SPDLOG_LOGGER_TRACE(log, "timing: make_iblobs_improved (apa={},face={}) took {} ms", apa, face, MS(Clock::now()-t0).count());
            SPDLOG_LOGGER_TRACE(log, "{} blobs -> {} iblobs for apa {} face {}", orig_cluster->nchildren(), iblobs.size(), apa, face);

            auto niblobs = iblobs.size();
            
            // start to sampling points 
            int npoints = 0;
            t0 = Clock::now();
            for (size_t bind=0; bind<niblobs; ++bind) {
          
                const IBlob::pointer iblob = iblobs[bind];
                auto sampler = m_samplers.at(apa).at(face);
                const double tick = m_grouping->get_tick().at(apa).at(face);

                auto pcs = Aux::sample_live(sampler, iblob, angles, tick, bind);
                // DO NOT EXTEND FURTHER! see #426, #430

                if (pcs["3d"].size()==0) continue; // no points ...
                // Access 3D coordinates
                auto pc3d = pcs["3d"];  // Get the 3D point cloud dataset
                auto x_coords = pc3d.get("x")->elements<double>();  // Get X coordinates
                // auto y_coords = pc3d.get("y")->elements<double>();  // Get Y coordinates  
                // auto z_coords = pc3d.get("z")->elements<double>();  // Get Z coordinates
                // auto ucharge_val = pc3d.get("ucharge_val")->elements<double>();  // Get U charge
                // auto vcharge_val = pc3d.get("vcharge_val")->elements<double>();  // Get V charge
                // auto wcharge_val = pc3d.get("wcharge_val")->elements<double>();  // Get W charge
                // auto ucharge_err = pc3d.get("ucharge_unc")->elements<double>();  // Get U charge error
                // auto vcharge_err = pc3d.get("vcharge_unc")->elements<double>();  // Get V charge error
                // auto wcharge_err = pc3d.get("wcharge_unc")->elements<double>();  // Get W charge error

                // std::cout << "ImproveCluster_1 PCS: " << pcs.size() << " " 
                //           << pcs["3d"].size() << " " 
                //           << x_coords.size() << std::endl;     

                npoints +=x_coords.size();
                if (pcs.empty()) {
                    SPDLOG_DEBUG("ImproveCluster_1: skipping blob {} with no points", iblob->ident());
                    continue;
                }
                new_cluster.node()->insert(Tree::Points(std::move(pcs)));

            }
            SPDLOG_LOGGER_TRACE(log, "timing: sample_live loop (apa={},face={}) took {} ms", apa, face, MS(Clock::now()-t0).count());
            SPDLOG_LOGGER_TRACE(log, "{} points sampled for apa {} face {} Blobs {}", npoints, apa, face, niblobs);

            // doc pdvd/27: the blobs being retiled must lie inside the face
            // volume they are retiled into.  They do not when the point tree
            // was sampled with a different wires file than this job's anodes:
            // PDVD v6 -> v7-uvwfit swapped the face idents of anodes 2,3,6,7,
            // and every retile on those anodes then landed one face height off
            // (039349/53's "isolated piece" and chords).  Log-only diagnostic;
            // outputs are unchanged.
            {
                double oy0 = 1e9, oy1 = -1e9, oz0 = 1e9, oz1 = -1e9;
                for (int pi = 0; pi < orig_cluster->npoints(); ++pi) {
                    const auto w = orig_cluster->wire_plane_id(pi);
                    if (w.apa() != apa || w.face() != face) continue;
                    const auto pp = orig_cluster->point3d_raw(pi);
                    oy0 = std::min(oy0, pp.y()); oy1 = std::max(oy1, pp.y());
                    oz0 = std::min(oz0, pp.z()); oz1 = std::max(oz1, pp.z());
                }
                const auto bb = m_face.at(apa).at(face)->sensitive().bounds();  // copy: sensitive() returns by value
                const double tol = 1 * units::cm;
                const double sy0 = std::min(bb.first.y(), bb.second.y()) - tol, sy1 = std::max(bb.first.y(), bb.second.y()) + tol;
                const double sz0 = std::min(bb.first.z(), bb.second.z()) - tol, sz1 = std::max(bb.first.z(), bb.second.z()) + tol;
                if (oy0 <= oy1 && (oy0 < sy0 || oy1 > sy1 || oz0 < sz0 || oz1 > sz1)) {
                    SPDLOG_LOGGER_WARN(log, "ImproveCluster_1: cluster {} apa {} face {}: its points span y=[{:.1f},{:.1f}] z=[{:.1f},{:.1f}] cm but this face's sensitive volume is y=[{:.1f},{:.1f}] z=[{:.1f},{:.1f}] cm -- the point tree and this job's anode geometry disagree (point tree sampled with another wires file?); the retile lands in the wrong face (doc pdvd/27)",
                                       orig_cluster->ident(), apa, face, oy0/units::cm, oy1/units::cm, oz0/units::cm, oz1/units::cm,
                                       sy0/units::cm, sy1/units::cm, sz0/units::cm, sz1/units::cm);
                }
            }


            // remove bad blobs ...
            t0 = Clock::now();
            if (map_slices_measures.empty()) continue; // no tiled blobs for this face
            int tick_span = map_slices_measures.begin()->first.second -  map_slices_measures.begin()->first.first;
            auto blobs_to_remove = remove_bad_blobs(*orig_cluster, new_cluster, tick_span, apa, face);
            for (const Blob* blob : blobs_to_remove) {
                Blob& b = const_cast<Blob&>(*blob);
                new_cluster.remove_child(b);
            }
            SPDLOG_LOGGER_TRACE(log, "timing: remove_bad_blobs (apa={},face={}) took {} ms", apa, face, MS(Clock::now()-t0).count());
            SPDLOG_LOGGER_TRACE(log, "{} blobs removed for apa {} face {} remaining {}", blobs_to_remove.size(), apa, face, new_cluster.children().size());
        }


        auto& default_scope = orig_cluster->get_default_scope();
        auto& raw_scope = orig_cluster->get_raw_scope();

        SPDLOG_LOGGER_TRACE(log, "Scope: {} {}", default_scope.hash(), raw_scope.hash());
        if (default_scope.hash()!=raw_scope.hash()){
            t0 = Clock::now();
            auto correction_name = orig_cluster->get_scope_transform(default_scope);
            // add_corrected_points builds x_t0cor from get_cluster_t0(); a
            // freshly-retiled cluster's T0 defaults to 0 until from() copies it
            // below, so running the correction first produced an UNCORRECTED
            // x_t0cor (raw drift-x, off by v_drift*T0).  Set the real T0 first.
            // See clus/docs/tgm/fc_steiner_sp_bugfix.md (bug 1).
            new_cluster.set_cluster_t0(orig_cluster->get_cluster_t0());
            new_cluster.add_corrected_points(m_pcts, correction_name);
            new_cluster.from(*orig_cluster); // copy remaining state from original cluster
            SPDLOG_LOGGER_TRACE(log, "timing: add_corrected_points took {} ms", MS(Clock::now()-t0).count());
        }


        // auto retiled_node = new_cluster.node();

        // std::cout << m_grouping->get_name() << " " << m_grouping->children().size() << std::endl;

        SPDLOG_LOGGER_TRACE(log, "timing: mutate() TOTAL took {} ms", MS(Clock::now()-t_mutate_start).count());
        return m_grouping->remove_child(new_cluster);
    }






void ImproveCluster_1::get_activity_improved(const Cluster& cluster, std::map<std::pair<int, int>,std::vector<WireCell::RayGrid::measure_t>>& map_slices_measures, int apa, int face, bool extend) const{

    auto uvwt_min = cluster.get_uvwt_min(apa, face);
    auto uvwt_max = cluster.get_uvwt_max(apa, face);
    // Track the bounds for optimization
    int min_time = std::get<3>(uvwt_min);
    int max_time = std::get<3>(uvwt_max) + 1;
    int min_uch = std::get<0>(uvwt_min), max_uch = std::get<0>(uvwt_max) + 1;
    int min_vch = std::get<1>(uvwt_min), max_vch = std::get<1>(uvwt_max) + 1;
    int min_wch = std::get<2>(uvwt_min), max_wch = std::get<2>(uvwt_max) + 1;

    // get grouping information
    auto grouping = cluster.grouping();

    // Note: In toolkit, grouping provides methods to get dead channels
    // although this is cham actually wire index ...
    auto dead_uchs_range  = grouping->get_overlap_dead_chs(min_time, max_time, min_uch, max_uch, apa, face, 0, 0);
    auto dead_vchs_range  = grouping->get_overlap_dead_chs(min_time, max_time, min_vch, max_vch, apa, face, 1, 0);
    auto dead_wchs_range  = grouping->get_overlap_dead_chs(min_time, max_time, min_wch, max_wch, apa, face, 2, 0);

    // auto dead_uchs_all = grouping->get_all_dead_chs(apa, face, 0);
    // std::cout << "dead_uchs_all: ";
    // for (const auto& [ch, ranges ]: dead_uchs_all) {
    //     std::cout << ch << " " << ranges.first << " " << ranges.second << std::endl;
    // }
    // std::cout << std::endl;

    // std::cout << "dead_uch_ranges: " << std::endl;
    // for (const auto& [start, end] : dead_uchs_range) {
    //     std::cout << "[" << start << ", " << end << ") " << std::endl;
    // }
    // std::cout << "dead_vch_ranges: " << std::endl;
    // for (const auto& [start, end] : dead_vchs_range) {
    //     std::cout << "[" << start << ", " << end << ") " << std::endl;
    // }
    // std::cout << "dead_wch_ranges: " << std::endl;
    // for (const auto& [start, end] : dead_wchs_range) {
    //     std::cout << "[" << start << ", " << end << ") " << std::endl;
    // }


    // althoguh ch, but wire index ...
    std::map<std::pair<int,int>, std::pair<double,double>> map_u_tcc = grouping->get_overlap_good_ch_charge(min_time, max_time, min_uch, max_uch, apa, face, 0);
    std::map<std::pair<int,int>, std::pair<double,double>> map_v_tcc = grouping->get_overlap_good_ch_charge(min_time, max_time, min_vch, max_vch, apa, face, 1);
    std::map<std::pair<int,int>, std::pair<double,double>> map_w_tcc = grouping->get_overlap_good_ch_charge(min_time, max_time, min_wch, max_wch, apa, face, 2);


    // for (const auto& [time_ch, charge_info] : map_u_tcc) {
    //     std::cout << "U plane: time_slice=" << time_ch.first 
    //               << ", ch=" << time_ch.second 
    //               << ", charge=" << charge_info.first 
    //               << ", error=" << charge_info.second << std::endl;
    // }

    // //print out for debug ...
    // std::cout << min_time << " " << max_time << " "
    //           << min_uch << " " << max_uch << " "
    //           << min_vch << " " << max_vch << " "
    //           << min_wch << " " << max_wch << " " << dead_uchs_range.size() << " " << dead_vchs_range.size() << " " << dead_wchs_range.size() << " " << map_u_tcc.size() << " " << map_v_tcc.size() << " " << map_w_tcc.size() << std::endl;


    // Maps for tracking time slices and channels for each wire plane
    std::map<int, std::set<int>> u_time_chs; // U plane time-channel map
    std::map<int, std::set<int>> v_time_chs; // V plane time-channel map  
    std::map<int, std::set<int>> w_time_chs; // W plane time-channel map

    // Derive tick_span from face metadata rather than blob geometry so that it
    // is stable even if no blobs exist yet for this face, and to avoid the
    // "last-blob wins" bug that occurred before Bug #3 was fixed.
    const int tick_span = m_grouping->get_nticks_per_slice().at(apa).at(face);

    // Step 1: Fill maps according to existing blobs in cluster (this face only).
    auto children = cluster.children();
    for (auto child : children) {
        auto blob = child->value().facade<Blob>();
        if (!blob) continue;

        // Skip blobs belonging to a different (apa, face) — wire indices are
        // face-local and must not be mixed across faces.
        auto blob_wpid = blob->wpid();
        if (blob_wpid.apa() != apa || blob_wpid.face() != face) continue;

        // Get the time slice bounds for this blob
        int time_slice_min = blob->slice_index_min();
        int time_slice_max = blob->slice_index_max();
        
        // Process each time slice in the blob
        for (int time_slice = time_slice_min; time_slice < time_slice_max; time_slice = time_slice + tick_span) {
            // Initialize channel sets if not present
            if (u_time_chs.find(time_slice) == u_time_chs.end()) {
                u_time_chs[time_slice] = std::set<int>();
                v_time_chs[time_slice] = std::set<int>();
                w_time_chs[time_slice] = std::set<int>();
            }
            // Process each wire plane (U=0, V=1, W=2)
            for (int plane = 0; plane < 3; ++plane) {
                // Get wire bounds for this plane in the blob
                int wire_min = (plane == 0) ? blob->u_wire_index_min() :
                              (plane == 1) ? blob->v_wire_index_min() : blob->w_wire_index_min();
                int wire_max = (plane == 0) ? blob->u_wire_index_max() :
                              (plane == 1) ? blob->v_wire_index_max() : blob->w_wire_index_max();
                
                // Process each wire in the range
                for (int wire_ch = wire_min; wire_ch < wire_max; ++wire_ch) {
                    
                    // Store in appropriate plane map
                    if (plane == 0) { // U plane
                        u_time_chs[time_slice].insert(wire_ch);
                    } else if (plane == 1) { // V plane  
                        v_time_chs[time_slice].insert(wire_ch);
                    } else { // W plane
                        w_time_chs[time_slice].insert(wire_ch);
                    }
                }
            }
        }
    }


    //  std::cout << u_time_chs.size() << " " << v_time_chs.size() << " " << w_time_chs.size() << " " << u_time_chs.begin()->second.size() << " " << v_time_chs.begin()->second.size() << " " << w_time_chs.begin()->second.size() << std::endl;

    // Distance cut for dead channel inclusion (20 cm as in original code)
    const double dis_cut = 20 * units::cm;

    // NOTE: ch values here are wire indices, not channel IDs.  On MicroBooNE
    // they coincide; on detectors with non-trivial wire→channel mappings (e.g.
    // wrapped wires) the dead/good-channel fill will be incorrect until
    // get_overlap_dead_chs / get_overlap_good_ch_charge are updated to accept
    // wire indices natively.  See §6.5 of the port review.

    // Convenience aliases indexed by plane (0=U, 1=V, 2=W).
    const std::vector<std::pair<int,int>>* dead_ch_ranges[3] = {
        &dead_uchs_range, &dead_vchs_range, &dead_wchs_range
    };
    std::map<int, std::set<int>>* time_chs[3] = {
        &u_time_chs, &v_time_chs, &w_time_chs
    };
    const std::map<std::pair<int,int>, std::pair<double,double>>* tcc_maps[3] = {
        &map_u_tcc, &map_v_tcc, &map_w_tcc
    };

    // Steps 2 and 3 only add channels: one that stands in its slice already needs no search for the nearest point.
    auto listed = [&](int pl, int time_slice, int ch) {
        const auto it = time_chs[pl]->find(time_slice);
        return it != time_chs[pl]->end() && it->second.count(ch) > 0;
    };

    // The nearest point of the cluster in a plane's view; the view is looked up once per plane.
    const Cluster::kd2d_t* views[3] = {nullptr, nullptr, nullptr};
    auto nearest = [&](int pl, const std::vector<float_t>& query_point) {
        if (!views[pl]) views[pl] = &cluster.kd2d(apa, face, pl);
        return views[pl]->knn(1, query_point);
    };

    // Step 2: Handle dead channels — one loop over planes replaces three identical blocks.
    // doc pdvd/113: extend=false (retile_mode "footprint") skips Steps 2 and 3.
    for (int pl = 0; extend && pl < 3; ++pl) {
        for (const auto& [start, end] : *dead_ch_ranges[pl]) {
            for (int ch = start; ch < end; ++ch) {
                for (int time_slice = min_time; time_slice < max_time; time_slice += tick_span) {
                    if (listed(pl, time_slice, ch)) continue;
                    auto [x_pos, y_pos] = grouping->convert_time_wire_2Dpoint(time_slice, ch, apa, face, pl);
                    std::vector<float_t> query_point = {static_cast<float_t>(x_pos), static_cast<float_t>(y_pos)};
                    auto ret_matches = nearest(pl, query_point);
                    if (sqrt(ret_matches[0].second) < dis_cut) (*time_chs[pl])[time_slice].insert(ch);
                }
            }
        }
    }

    // Step 3: Handle good channels from CTPC — one loop over planes.
    for (int pl = 0; extend && pl < 3; ++pl) {
        for (const auto& [time_ch, charge_info] : *tcc_maps[pl]) {
            int time_slice = time_ch.first;
            int ch = time_ch.second;
            if (listed(pl, time_slice, ch)) continue;
            auto [x_pos, y_pos] = grouping->convert_time_wire_2Dpoint(time_slice, ch, apa, face, pl);
            std::vector<float_t> query_point = {static_cast<float_t>(x_pos), static_cast<float_t>(y_pos)};
            auto ret_matches = nearest(pl, query_point);
            if (sqrt(ret_matches[0].second) > dis_cut) continue;
            (*time_chs[pl])[time_slice].insert(ch);
        }
    }

    // Step 4: Convert to toolkit activity format (RayGrid measures).
    // Layers 0 and 1 are the geometric (non-wire) ray layers in the RayGrid
    // scheme; layers 2, 3, 4 carry U, V, W wire activity respectively.
    const int nlayers = 2 + 3;
    for (int pl = 0; pl < 3; ++pl) {
        for (const auto& [time_slice, ch_set] : *time_chs[pl]) {
            auto slice_key = std::make_pair(time_slice, time_slice + tick_span);
            auto& measures = map_slices_measures[slice_key];
            if (measures.empty()) {
                measures.resize(nlayers);
                measures[0].push_back(1);
                measures[1].push_back(1);
                for (int i = 0; i < 3; ++i)
                    measures[2+i].resize(m_plane_infos.at(apa).at(face)[i].total_wires, 0);
            }
            WRG::measure_t& m = measures[2 + pl];
            for (int ch : ch_set) {
                double charge = 1e-3; // sentinel: dead/forced channel, converted to (0, large_err) in make_iblobs_improved
                auto it = tcc_maps[pl]->find(std::make_pair(time_slice, ch));
                if (it != tcc_maps[pl]->end()) charge = it->second.first;
                m[ch] = charge;
            }
        }
    }

 
}


// Step 2. Modify activity to suit.
void ImproveCluster_1::hack_activity_improved(const Cluster& cluster, std::map<std::pair<int, int>, std::vector<WRG::measure_t> >& map_slices_measures, const std::vector<size_t>& path_wcps, int apa, int face, const char* which, bridge_cells_t* bridge_cells) const
{

    const double low_dis_limit = 0.3 * units::cm;

    // doc pdhd/08 stage 1.  Report-only bridge accounting.  A "bridge" is one
    // gap between consecutive path points that this function fills with
    // int(dis/0.3)+1 invented points (prototype ImprovePR3DCluster.cxx:973-990,
    // uncapped there and here).  bridge_of[i] is the bridge that invented path
    // point i, -1 for a real one.
    const bool rep = m_bad_blob_report;
    std::vector<int> bridge_of;
    std::vector<double> bridge_gap;
    std::vector<int> bridge_ncount;
    long n_capped = 0;
    // Get path points
    // auto path_wcps = cluster.get_path_wcps();
    std::vector<std::pair<geo_point_t, WirePlaneId>> path_pts;

    // Convert list points to vector with interpolation
    for (const auto& wcp : path_wcps) {
        geo_point_t p= cluster.point3d_raw(wcp); // index ... // raw data points ...
        auto wpid_p = cluster.wire_plane_id(wcp); // wpid ...
        // std::cerr << "retile: path:" << wcp << " p:" << p << " wpid:" << wpid_p << "\n";
        if (path_pts.empty()) {
            path_pts.push_back(std::make_pair(p, wpid_p));
            if (rep) bridge_of.push_back(-1);
        } else {
            double dis = (p - path_pts.back().first).magnitude();
            if (dis < low_dis_limit) {
                path_pts.push_back(std::make_pair(p, wpid_p));
                if (rep) bridge_of.push_back(-1);
            } else if (m_hack_max_bridge > 0 && dis > m_hack_max_bridge) {
                // doc pdhd/08.  Refuse to invent a bridge longer than the cap.
                // The prototype (ImprovePR3DCluster.cxx:973-990) has no cap and
                // neither does the knob-off path.  The real endpoint is kept, so
                // the path is not shortened -- only its invented interior is
                // dropped.  Note this is NOT a subset of the uncapped path: the
                // kept point carries wpid_p rather than the interpolated
                // get_wireplaneid, and path_pts is shorter, which shifts the
                // i+-1 coverage test below.
                path_pts.push_back(std::make_pair(p, wpid_p));
                if (rep) { bridge_of.push_back(-1); ++n_capped; }
            } else {
                int ncount = int(dis/low_dis_limit) + 1;
                auto p2 = path_pts.back().first;
                auto wpid2 = path_pts.back().second;
                int bid = -1;
                if (rep) {
                    bid = int(bridge_gap.size());
                    bridge_gap.push_back(dis);
                    bridge_ncount.push_back(ncount);
                }
                for (int i=0; i < ncount; i++) {
                    Point p1 = p2 + (p - p2) * (i+1)/ncount;
                    auto wpid_p1 = get_wireplaneid(p1, wpid_p, wpid2, m_dv);
                    path_pts.push_back(std::make_pair(p1, wpid_p1));
                    if (rep) bridge_of.push_back(bid);
                }
            }
        }
    }


    std::vector<std::pair<int,int>> wire_limits;
    for (int i=0; i!=3; i++){
        wire_limits.push_back(std::make_pair(m_plane_infos.at(apa).at(face)[i].start_index, m_plane_infos.at(apa).at(face)[i].end_index));
        // std::cout << "Test: " << apa << " " << face << " " << wire_limits[i].first << " " << wire_limits[i].second << std::endl;
    }

    // Guard: if activity is empty there is nothing to hack.
    if (map_slices_measures.empty()) return;

    // this is to get the end of the time tick range = start_tick + tick_span
    const int tick_span = map_slices_measures.begin()->first.second -  map_slices_measures.begin()->first.first;

    // std::cout << "Test:  " << apa << " " << face << " " << tick_span << std::endl;

    // Flag points that have sufficient activity around them
    std::vector<bool> path_pts_flag(path_pts.size(), false);
    for (size_t i = 0; i < path_pts.size(); i++) {
        if (path_pts[i].second.apa() != apa || path_pts[i].second.face() != face) continue;
        auto [time_tick_u, u_wire] = cluster.grouping()->convert_3Dpoint_time_ch(path_pts[i].first, apa, m_face.at(apa).at(face)->which(), 0);
        auto [time_tick_v, v_wire] = cluster.grouping()->convert_3Dpoint_time_ch(path_pts[i].first, apa, m_face.at(apa).at(face)->which(), 1);
        auto [time_tick_w, w_wire] = cluster.grouping()->convert_3Dpoint_time_ch(path_pts[i].first, apa, m_face.at(apa).at(face)->which(), 2);
        //std::cout << time_tick_u <<  " " << u_wire << " " << v_wire << " " << w_wire << std::endl;

        int aligned_tick = std::round(time_tick_u *1.0/ tick_span) * tick_span;
        std::pair<int, int> tick_range = std::make_pair(aligned_tick, aligned_tick + tick_span);

        // Check for activity in neighboring wires/time
        // For each plane (U,V,W), count activity in current and adjacent wires
        std::vector<int> wire_hits = {0,0,0}; // counts for U,V,W planes
        std::vector<int> wires = {u_wire, v_wire, w_wire};
        
        for (size_t plane = 0; plane < 3; plane++) {
            // Check activity in current and adjacent wires
            for (int delta : {-1, 0, 1}) {
                int wire = wires[plane] + delta;
                if (wire < wire_limits[plane].first || wire > wire_limits[plane].second) 
                    continue;
                    
                int layer = plane + 2;
                if (map_slices_measures.find(tick_range) != map_slices_measures.end()) {
                    if (map_slices_measures[tick_range][layer][wire] > 0) {
                        wire_hits[plane] += (delta == 0) ? 2 : 1;
                    }
                }
            }
        }
        
        // Set flag if sufficient activity found
        if (wire_hits[0] >=2 && wire_hits[1] >=2 && wire_hits[2] >=2) {
            path_pts_flag[i] = true;
        }
        
        // std::cout << i << " " << path_pts[i].first << " " << path_pts_flag[i] << std::endl;

        //std::cout << path_pts[i] << " " << wire_hits[0] << " " << wire_hits[1] << " " << wire_hits[2] << " " << path_pts_flag[i] << " " << aligned_tick/tick_span << " " << u_wire << " " << v_wire << " " << w_wire << " " << time_tick_u << " " << std::round(time_tick_u / tick_span) << std::endl;
        // std::cout << wire_hits[0] << " " << wire_hits[1] << " " << wire_hits[2] << " " << path_pts_flag[i] << std::endl;    
    }

    // doc pdhd/08 stage 1: per-bridge cell accounting.
    const size_t nbridge = bridge_gap.size();
    std::vector<long> b_new(nbridge, 0), b_sreal(nbridge, 0), b_sdead(nbridge, 0), b_sprior(nbridge, 0);
    long n_onface = 0;

    // Add missing activity based on path points
    for (size_t i = 0; i < path_pts.size(); i++) {
        if (path_pts[i].second.apa() != apa || path_pts[i].second.face() != face) continue;
        const int bid = rep ? bridge_of[i] : -1;
        if (rep) ++n_onface;

        // Skip if point is well-covered by existing activity
        if (i == 0) {
            if (path_pts_flag[i] && path_pts_flag[i+1]) continue;
        } else if (i+1 == path_pts.size()) {
            if (path_pts_flag[i] && path_pts_flag[i-1]) continue;
        } else {
            if (path_pts_flag[i-1] && path_pts_flag[i] && path_pts_flag[i+1]) continue;
        }

        auto [time_tick_u, u_wire] = cluster.grouping()->convert_3Dpoint_time_ch(path_pts[i].first, apa, m_face.at(apa).at(face)->which(), 0);
        auto [time_tick_v, v_wire] = cluster.grouping()->convert_3Dpoint_time_ch(path_pts[i].first, apa, m_face.at(apa).at(face)->which(), 1);
        auto [time_tick_w, w_wire] = cluster.grouping()->convert_3Dpoint_time_ch(path_pts[i].first, apa, m_face.at(apa).at(face)->which(), 2);

        int aligned_tick = std::round(time_tick_u *1.0/ tick_span) * tick_span;

        // Add activity around this point
        for (int dt = -3; dt <= 3; dt++) {
            int time_slice = aligned_tick + dt * tick_span;
            if (time_slice < 0) continue;

            // Find or create time slice in measures map
            auto slice_key = std::make_pair(time_slice, time_slice+tick_span);  
            if (map_slices_measures.find(slice_key) == map_slices_measures.end()) {
                auto& measures = map_slices_measures[slice_key];
                measures = std::vector<WRG::measure_t>(5);  // 2+3 layers
                measures[0].push_back(1);  // First layer measurement 
                measures[1].push_back(1);  // Second layer measurement
                measures[2].resize(m_plane_infos.at(apa).at(face)[0].total_wires, 0);
                measures[3].resize(m_plane_infos.at(apa).at(face)[1].total_wires, 0); 
                measures[4].resize(m_plane_infos.at(apa).at(face)[2].total_wires, 0);
            }

            // Add activity for each plane
            std::vector<int> wires = {u_wire, v_wire, w_wire};
            for (size_t plane = 0; plane < 3; plane++) {
                auto& measures = map_slices_measures[slice_key][plane+2]; // +2 to skip first two layers
                
                for (int dw = -3; dw <= 3; dw++) {
                    int wire = wires[plane] + dw;
                    if (wire < wire_limits[plane].first || wire > wire_limits[plane].second ||
                         pow(dw,2) + pow(dt,2)>3*3) 
                        continue;
                    if (measures.at(wire) > 0.0) {
                        // doc pdhd/08 stage 1: classify the skip.  A cell already
                        // painted BY A BRIDGE is the same fabrication counted twice
                        // (the second hack_activity_improved call retraces the
                        // first's ghost); a dead sentinel (:441) or real charge
                        // means the bridge was riding on activity that already
                        // existed, i.e. it was harmless here.
                        if (rep && bid >= 0) {
                            if (bridge_cells && bridge_cells->count(std::make_tuple(time_slice, int(plane), wire)))
                                ++b_sprior[bid];
                            else if (measures.at(wire) == 1.0e-3) ++b_sdead[bid];
                            else ++b_sreal[bid];
                        }
                        continue; // Already has activity
                    }
                    measures.at(wire) = 1.0e-3;  // Set activity
                    if (rep) {
                        if (bid >= 0) ++b_new[bid];
                        if (bridge_cells) bridge_cells->insert(std::make_tuple(time_slice, int(plane), wire));
                    }
                }
            }

        }
    }


   // Loop through the map and remove slices with no activity in any plane view
    auto it = map_slices_measures.begin();
    while (it != map_slices_measures.end()) {
        bool missing_activity = false;
        
        // For each wire plane (U, V, W)
        for (int pind = 0; pind < 3; pind++) {
            const auto& measures = it->second[pind + 2]; // +2 to skip first two layers
            
            // Check if this plane has NO activity
            if (std::none_of(measures.begin(), measures.end(), [](double val) { return val > 0.0; })) {
                missing_activity = true;
                break;
            }
        }
        
        // If any plane has no activity, remove this slice
        if (missing_activity) {
            it = map_slices_measures.erase(it);
        } else {
            ++it;
        }
    }

    // doc pdhd/08 stage 1.  One report line per call.  new_cells is what this
    // call's bridges actually invented; skip_prior is what an earlier bridge had
    // already invented at the same cell (the same ghost, painted twice);
    // skip_dead / skip_real are cells the bridge found already covered by an
    // admitted dead channel or by charge, where the bridge did nothing.
    // new_frac = (new + sprior) / (all cells the segment touched) is the number
    // that says whether a LENGTH cap on the gap is the right knob.
    if (rep) {
        long tot_new = 0, tot_sreal = 0, tot_sdead = 0, tot_sprior = 0;
        for (size_t b = 0; b < nbridge; ++b) {
            tot_new += b_new[b]; tot_sreal += b_sreal[b];
            tot_sdead += b_sdead[b]; tot_sprior += b_sprior[b];
        }
        std::vector<size_t> order(nbridge);
        for (size_t b = 0; b < nbridge; ++b) order[b] = b;
        std::stable_sort(order.begin(), order.end(),
                         [&](size_t a, size_t b) { return bridge_gap[a] > bridge_gap[b]; });
        std::string line = fmt::format(
            "BRIDGE cid={} ident={} apa={} face={} which={} npath={} npath_face={} nbridge={} capped={} new_cells={} skip_real={} skip_dead={} skip_prior={}",
            cluster.get_cluster_id(), cluster.ident(), apa, face, which,
            path_pts.size(), n_onface, nbridge, n_capped, tot_new, tot_sreal, tot_sdead, tot_sprior);
        int shown = 0;
        for (size_t b : order) {
            if (shown >= 12) break;
            const long touched = b_new[b] + b_sreal[b] + b_sdead[b] + b_sprior[b];
            line += fmt::format(" | seg {}: gap_cm={:.2f} ncount={} new={} sprior={} sreal={} sdead={} new_frac={:.3f}",
                                shown, bridge_gap[b] / units::cm, bridge_ncount[b],
                                b_new[b], b_sprior[b], b_sreal[b], b_sdead[b],
                                touched > 0 ? double(b_new[b] + b_sprior[b]) / double(touched) : 0.0);
            ++shown;
        }
        SPDLOG_LOGGER_DEBUG(log, "{}", line);
    }

}


std::vector<const WireCell::Clus::Facade::Blob*>
ImproveCluster_1::remove_bad_blobs(const Cluster& cluster, Cluster& shad_cluster, int tick_span, int apa, int face,
                                   const BadBlobOpts* opts) const
{
    const double max_run = opts ? opts->max_run : m_bad_blob_max_run;   // pdvd doc 130: per-call settings
    // Get time-organized maps of original and new blobs.  A multi-APA
    // (cathode-crossing) cluster can retile to a shadow with blobs on only
    // one APA -- a missing (apa,face) entry on either side means there is
    // nothing to filter for this pair.
    static const std::map<int, BlobSet> empty_tbm;
    // doc pdvd/40 round 3.  The shadow cluster's ClusterCache (time_blob_map,
    // npoints, ...) is filled on first use and is NOT invalidated when blob
    // children are inserted or removed (Mixins::Cached has no child-change
    // hook; Cluster::on_insert/on_remove clear only the sv3d memo).  The
    // caller inserts one (apa, face)'s blobs, calls this, removes some, then
    // inserts the next face's blobs and calls again -- so from the second
    // face on, the cached map has no entry for the face being filtered and
    // the filter silently returns nothing (PDVD 039252/2: 80 of 493 retiled
    // clusters span >1 face; cluster 119's 122 cm column sits on its second
    // face and was never examined).  With the run bound ON the cache is
    // refreshed here; OFF keeps the historical behaviour byte-for-byte.
    if (max_run > 0 || opts) {
        shad_cluster.invalidate_cache();
    }
    auto tbm_at = [](const auto& tbm, int apa, int face) -> const auto& {
        auto ait = tbm.find(apa);
        if (ait == tbm.end()) return empty_tbm;
        auto fit = ait->second.find(face);
        if (fit == ait->second.end()) return empty_tbm;
        return fit->second;
    };
    const auto& orig_time_blob_map = tbm_at(cluster.time_blob_map(), apa, face);
    const auto& new_time_blob_map = tbm_at(shad_cluster.time_blob_map(), apa, face);

    // Build index mappings for new blobs.  Sort by (time_slice, blob->ident())
    // so vertex IDs are deterministic across runs regardless of heap layout.
    std::map<int, const Blob*> map_index_blob;
    std::map<const Blob*, int> map_blob_index;
    std::vector<const Blob*> all_new_blobs;

    int index = 0;
    for (const auto& [time_slice, new_blobs] : new_time_blob_map) {
        // Sort within each time slice by blob ident for determinism.
        std::vector<const Blob*> sorted_blobs(new_blobs.begin(), new_blobs.end());
        // Sort by wire-range corners for a deterministic, geometry-based order that
        // is independent of heap-allocated pointer values.
        std::sort(sorted_blobs.begin(), sorted_blobs.end(),
                  [](const Blob* a, const Blob* b) {
                      if (a->u_wire_index_min() != b->u_wire_index_min()) return a->u_wire_index_min() < b->u_wire_index_min();
                      if (a->v_wire_index_min() != b->v_wire_index_min()) return a->v_wire_index_min() < b->v_wire_index_min();
                      return a->w_wire_index_min() < b->w_wire_index_min();
                  });
        for (const Blob* blob : sorted_blobs) {
            map_index_blob[index] = blob;
            map_blob_index[blob]  = index;
            all_new_blobs.push_back(blob);
            index++;
        }
    }
    
    // If no new blobs or only one blob, nothing to filter.
    if (all_new_blobs.size() <= 1) {
        if (m_bad_blob_report) {
            // census: how often the stale cache (see above) hides a face
            size_t nchildren_face = 0;
            for (const Blob* b : shad_cluster.children())
                if (b->wpid().apa() == apa && b->wpid().face() == face) ++nchildren_face;
            SPDLOG_LOGGER_DEBUG(log, "BADBLOBSKIP ident={} apa={} face={} cached_nnew={} children_on_face={}",
                                cluster.ident(), apa, face, all_new_blobs.size(), nchildren_face);
        }
        return {};
    }

    // doc pdvd/40 round 3: the historical filter is kept textually intact
    // below; the knob-ON path and the log-only census live in
    // remove_bad_blobs_runs().  Either knob routes through it (the census must
    // see the legacy vote next to the run structure), and with bad_blob_max_run
    // <= 0 it returns exactly the legacy vote -- asserted in
    // doctest_bad_blob_runs.cxx.
    if (max_run > 0 || m_bad_blob_report || opts) {
        return remove_bad_blobs_runs(cluster, all_new_blobs, orig_time_blob_map, new_time_blob_map, tick_span, apa, face, opts);
    }
    
    // Create graph for new blobs - establish connectivity between adjacent time slices
    const int N = all_new_blobs.size();
    boost::adjacency_list<boost::setS, boost::vecS, boost::undirectedS,
                         boost::no_property, boost::property<boost::edge_weight_t, double>>
        temp_graph(N);
    
    // Build graph edges between blobs in adjacent time slices that overlap spatially
    for (const auto& [time_slice, current_blobs] : new_time_blob_map) {
        // Connect to next time slice
        auto next_it = new_time_blob_map.find(time_slice + tick_span);
        if (next_it != new_time_blob_map.end()) {
            for (const Blob* blob1 : current_blobs) {
                for (const Blob* blob2 : next_it->second) {
                    // Add edge if blobs overlap spatially (similar to prototype's Overlap_fast)
                    if (blob1->overlap_fast(*blob2, 1)) {
                        add_edge(map_blob_index[blob1], map_blob_index[blob2], 1.0, temp_graph);
                    }
                }
            }
        }
    }
    
    // Find connected components (groups of spatially/temporally connected blobs)
    std::vector<int> component(num_vertices(temp_graph));
    const int num_components = connected_components(temp_graph, &component[0]);
    
    std::vector<const Blob*> blobs_to_remove;

    // If we have multiple disconnected components, validate each component
    if (num_components > 1) {
        std::set<int> good_components;
        
        // Examine each connected component to determine if it's "good"
        for (int i = 0; i < static_cast<int>(component.size()); ++i) {
            int comp_id = component[i];
            
            // Skip if we've already validated this component
            if (good_components.find(comp_id) != good_components.end()) {
                continue;
            }
            
            const Blob* blob = map_index_blob[i];
            int time_slice = blob->slice_index_min(); // Get time slice for this blob
            bool flag_good = false;
            
            // Check overlap with original blobs in previous time slice
            if (!flag_good) {
                auto prev_it = orig_time_blob_map.find(time_slice - tick_span);
                if (prev_it != orig_time_blob_map.end()) {
                    for (const Blob* orig_blob : prev_it->second) {
                        if (blob->overlap_fast(*orig_blob, 1)) {
                            flag_good = true;
                            break;
                        }
                    }
                }
            }
            
            // Check overlap with original blobs in same time slice
            if (!flag_good) {
                auto same_it = orig_time_blob_map.find(time_slice);
                if (same_it != orig_time_blob_map.end()) {
                    for (const Blob* orig_blob : same_it->second) {
                        if (blob->overlap_fast(*orig_blob, 1)) {
                            flag_good = true;
                            break;
                        }
                    }
                }
            }
            
            // Check overlap with original blobs in next time slice
            if (!flag_good) {
                auto next_it = orig_time_blob_map.find(time_slice + tick_span);
                if (next_it != orig_time_blob_map.end()) {
                    for (const Blob* orig_blob : next_it->second) {
                        if (blob->overlap_fast(*orig_blob, 1)) {
                            flag_good = true;
                            break;
                        }
                    }
                }
            }
            
            // If this component representative blob has good overlap, mark entire component as good
            if (flag_good) {
                good_components.insert(comp_id);
            }
        }
        
        // Collect blobs from bad components for removal.
        // Iterate in deterministic vertex-ID order (assigned from sorted blobs above).
        for (int i = 0; i < static_cast<int>(component.size()); ++i) {
            int comp_id = component[i];
            if (good_components.find(comp_id) == good_components.end()) {
                const Blob* blob = map_index_blob[i];
                blobs_to_remove.push_back(blob);
            }
        }
    }

    return blobs_to_remove;
}


// doc pdvd/40 round 3.  Knob-ON path and census for remove_bad_blobs.  See
// BadBlobRuns.h for the decision semantics; this function only builds the
// inputs (adjacency, per-blob support, centers) from the two blob maps.
std::vector<const WireCell::Clus::Facade::Blob*>
ImproveCluster_1::remove_bad_blobs_runs(const Cluster& cluster,
                                        const std::vector<const Blob*>& all_new_blobs,
                                        const std::map<int, BlobSet>& orig_time_blob_map,
                                        const std::map<int, BlobSet>& new_time_blob_map,
                                        int tick_span, int apa, int face, const BadBlobOpts* opts) const
{
    const int N = all_new_blobs.size();
    // pdvd doc 130: per-call settings (nullptr = the members)
    const double max_run = opts ? opts->max_run : m_bad_blob_max_run;
    const double run_merge = opts ? opts->run_merge : m_bad_blob_run_merge;
    std::vector<bool> run_eligible;
    if (opts && opts->run_eligible) {
        run_eligible.assign(N, false);
        for (int i = 0; i < N; ++i) {
            auto it = opts->run_eligible->find(all_new_blobs[i]);
            run_eligible[i] = (it != opts->run_eligible->end()) && it->second;
        }
    }
    std::map<const Blob*, int> map_blob_index;
    for (int i = 0; i < N; ++i) map_blob_index[all_new_blobs[i]] = i;

    // Per-blob support: the historical +-1 slice overlap test, applied to EVERY blob.
    auto supported_by_orig = [&](const Blob* blob) {
        const int ts = blob->slice_index_min();
        for (int dts : {-tick_span, 0, tick_span}) {
            auto it = orig_time_blob_map.find(ts + dts);
            if (it == orig_time_blob_map.end()) continue;
            for (const Blob* ob : it->second)
                if (blob->overlap_fast(*ob, 1)) return true;
        }
        return false;
    };
    std::vector<bool> supported(N, false);
    std::vector<Point> centers(N);
    std::vector<int> slice(N, 0);
    int nsup = 0;
    for (int i = 0; i < N; ++i) {
        supported[i] = supported_by_orig(all_new_blobs[i]);
        nsup += supported[i] ? 1 : 0;
        centers[i] = all_new_blobs[i]->center_pos();
        slice[i] = all_new_blobs[i]->slice_index_min();
    }

    // Adjacency.  Legacy = adjacent-slice overlap; the round-3 graph adds
    // same-slice overlap (a column at fixed drift time is many blobs in ONE
    // slice, with no adjacent-slice edge between them).  Blob sets iterate in
    // pointer order, so edges are collected as index pairs and sorted.
    std::vector<std::pair<int, int>> edges_legacy, edges_ss;
    for (const auto& [time_slice, current_blobs] : new_time_blob_map) {
        auto next_it = new_time_blob_map.find(time_slice + tick_span);
        if (next_it != new_time_blob_map.end()) {
            for (const Blob* b1 : current_blobs)
                for (const Blob* b2 : next_it->second)
                    if (b1->overlap_fast(*b2, 1))
                        edges_legacy.emplace_back(map_blob_index[b1], map_blob_index[b2]);
        }
        for (const Blob* b1 : current_blobs)
            for (const Blob* b2 : current_blobs) {
                const int i1 = map_blob_index[b1], i2 = map_blob_index[b2];
                if (i1 < i2 && b1->overlap_fast(*b2, 1)) edges_ss.emplace_back(i1, i2);
            }
    }
    std::sort(edges_legacy.begin(), edges_legacy.end());
    std::sort(edges_ss.begin(), edges_ss.end());
    std::vector<std::pair<int, int>> edges_all(edges_legacy);
    edges_all.insert(edges_all.end(), edges_ss.begin(), edges_ss.end());
    std::sort(edges_all.begin(), edges_all.end());

    const auto legacy_rm = BadBlobRuns::legacy_component_vote(N, edges_legacy, supported);
    const auto res = BadBlobRuns::analyze(N, edges_all, supported, centers, max_run, slice,
                                          run_merge, run_eligible);

    if (m_bad_blob_report) {
        // cid = the Bee / calib-dump cluster id (get_cluster_id), the key the
        // offline census joins on; ident = the node ident used in other log
        // lines.  Run centers are in the RAW drift frame (blob center_pos), not
        // x_t0cor: match to the 3D census on (y, z) within a cluster.
        size_t norig = 0;
        for (const auto& kv : orig_time_blob_map) norig += kv.second.size();
        std::vector<int> comp_legacy;
        const int ncomp_legacy = BadBlobRuns::label_components(N, edges_legacy, comp_legacy);
        std::string line = fmt::format(
            "BADBLOB cid={} ident={} apa={} face={} nnew={} norig={} ncomp={} ncomp_ss={} nsup={} legacy_rm={} run_rm={} nruns={} maxrun_cm={:.1f} merge_rm={}",
            cluster.get_cluster_id(), cluster.ident(), apa, face, N, norig,
            ncomp_legacy, res.ncomp, nsup, legacy_rm.size(), res.removed_by_run.size(),
            res.runs.size(), res.runs.empty() ? 0.0 : res.runs.front().span / units::cm,
            res.removed_by_merge.size());
        int shown = 0;
        for (const auto& run : res.runs) {
            if (shown >= 12) break;
            if (run.span < 3 * units::cm && shown > 0) break;   // longest first; stop at the short tail
            // bb = the run's raw-frame bounding box of blob centers (x0,x1,y0,y1,z0,z1)
            Point lo = centers[run.blobs.front()], hi = lo;
            for (int i : run.blobs) {
                const auto& c = centers[i];
                lo = Point(std::min(lo.x(), c.x()), std::min(lo.y(), c.y()), std::min(lo.z(), c.z()));
                hi = Point(std::max(hi.x(), c.x()), std::max(hi.y(), c.y()), std::max(hi.z(), c.z()));
            }
            // comp= appended (not inserted) so the doc pdhd/07 parser's RE_RUN
            // still matches this line unchanged.
            line += fmt::format(" | run {}: nb={} nslices={} span_cm={:.1f} craw=({:.1f},{:.1f},{:.1f}) bb=({:.1f},{:.1f},{:.1f},{:.1f},{:.1f},{:.1f}) comp={}",
                                shown, run.blobs.size(), run.nslices, run.span / units::cm,
                                run.center.x() / units::cm, run.center.y() / units::cm, run.center.z() / units::cm,
                                lo.x() / units::cm, hi.x() / units::cm, lo.y() / units::cm, hi.y() / units::cm,
                                lo.z() / units::cm, hi.z() / units::cm, run.component);
            ++shown;
        }
        SPDLOG_LOGGER_DEBUG(log, "{}", line);

        // doc pdhd/08 stage 1: the SAME runs again, one machine line each and
        // UNTRUNCATED, carrying the component id.  The human line above stops at
        // 12 entries / 3 cm, which is why doc 07 could not tell whether a
        // fabrication broken into several runs was broken WITHIN one component
        // (so a per-component bound would rejoin it) or ACROSS components (so it
        // would not).  Run::component is already computed (BadBlobRuns.h:50).
        for (size_t k = 0; k < res.runs.size(); ++k) {
            const auto& run = res.runs[k];
            if (run.blobs.empty()) continue;
            Point lo = centers[run.blobs.front()], hi = lo;
            for (int i : run.blobs) {
                const auto& c = centers[i];
                lo = Point(std::min(lo.x(), c.x()), std::min(lo.y(), c.y()), std::min(lo.z(), c.z()));
                hi = Point(std::max(hi.x(), c.x()), std::max(hi.y(), c.y()), std::max(hi.z(), c.z()));
            }
            SPDLOG_LOGGER_DEBUG(log,
                "BADBLOBRUN cid={} ident={} apa={} face={} k={} comp={} nb={} nslices={} span_cm={:.2f} bb=({:.2f},{:.2f},{:.2f},{:.2f},{:.2f},{:.2f})",
                cluster.get_cluster_id(), cluster.ident(), apa, face, k, run.component,
                run.blobs.size(), run.nslices, run.span / units::cm,
                lo.x() / units::cm, hi.x() / units::cm, lo.y() / units::cm, hi.y() / units::cm,
                lo.z() / units::cm, hi.z() / units::cm);
        }
        // Per-blob detail at TRACE (PDVD_LOG_LEVEL=trace): the offline census
        // labels every Steiner point by the retiled blob it came from.
        // run = index into the longest-first run list, -1 = supported or voted out.
        if (log->should_log(spdlog::level::trace)) {
            std::vector<int> run_of(N, -1);
            for (size_t k = 0; k < res.runs.size(); ++k)
                for (int i : res.runs[k].blobs) run_of[i] = int(k);
            std::vector<char> voted(N, 0);
            for (int i : res.removed_by_vote) voted[i] = 1;
            for (int i = 0; i < N; ++i) {
                SPDLOG_LOGGER_TRACE(log, "BADBLOBPT ident={} apa={} face={} i={} slice={} sup={} comp={} voted={} run={} craw=({:.2f},{:.2f},{:.2f})",
                                    cluster.ident(), apa, face, i, slice[i], supported[i] ? 1 : 0, res.component[i],
                                    int(voted[i]), run_of[i],
                                    centers[i].x() / units::cm, centers[i].y() / units::cm, centers[i].z() / units::cm);
            }
        }
    }

    std::vector<const Blob*> blobs_to_remove;
    if (max_run > 0 || opts) {
        // with opts and max_run <= 0: analyze's vote alone (removed_by_run is empty)
        std::vector<int> rm(res.removed_by_vote);
        rm.insert(rm.end(), res.removed_by_run.begin(), res.removed_by_run.end());
        std::sort(rm.begin(), rm.end());
        rm.erase(std::unique(rm.begin(), rm.end()), rm.end());
        for (int i : rm) blobs_to_remove.push_back(all_new_blobs[i]);
    } else {
        // report-only: the legacy vote, unchanged
        for (int i : legacy_rm) blobs_to_remove.push_back(all_new_blobs[i]);
    }
    return blobs_to_remove;
}

std::vector<IBlob::pointer> ImproveCluster_1::make_iblobs_improved(std::map<std::pair<int, int>, std::vector<WRG::measure_t> >& map_slices_measures, int apa, int face) const
{
    std::vector<IBlob::pointer> ret;

    const auto& coords = m_face.at(apa).at(face)->raygrid();
    int blob_ident=0;
    int slice_ident = 0;

    const double tick = m_grouping->get_tick().at(apa).at(face);


    for (auto it = map_slices_measures.begin(); it != map_slices_measures.end(); it++){
        // Do the actual tiling.
        WRG::activities_t activities = RayGrid::make_activities(m_face.at(apa).at(face)->raygrid(), it->second);
        auto bshapes = m_tiling_exact_center ? WRG::make_blobs(coords, activities, 1e-3, true)
                                             : WRG::make_blobs(coords, activities);

    
        // {
        //     std::cerr << "abc: "
        //               << " s:"<<slice_ident<<" b:"<<blob_ident << " "
        //               << bshapes.size() << " " << activities.size() << " " << std::endl;
        //     for (const auto& activity : activities) {
        //         std::cerr <<"act: "
        //                   << " s:"<<slice_ident<<" b:"<<blob_ident << " "
        //                   << activity.as_string() << std::endl;
        //     }
        // }

        // Convert RayGrid blob shapes into IBlobs 
        const float blob_value = 0.0;  // tiling doesn't consider particular charge
        const float blob_error = 0.0;  // tiling doesn't consider particular charge
    
        // Convert measures to ISlice activity map
        // Layers 2, 3, 4 correspond to U, V, W wire planes

        IFrame::pointer sframe = nullptr;

         // Create the slice with activity
        auto sslice = std::make_shared<Aux::SimpleSlice>(sframe, slice_ident++, it->first.first*tick, (it->first.second - it->first.first)*tick);
        // Copy the prepared activity map into the slice
        auto& slice_activity = sslice->activity();

        for (int plane_idx = 0; plane_idx < 3; ++plane_idx) {
            const int layer = plane_idx + 2;
            const auto& plane_measures = it->second[layer];
            
            // Get the wire plane for this face and plane
            auto face_ptr = m_face.at(apa).at(face);
            auto planes = face_ptr->planes();
            if (static_cast<size_t>(plane_idx) >= planes.size()) continue;
            
            auto wire_plane = planes[plane_idx];
            const auto& channels = wire_plane->channels();
            const auto& pwires = wire_plane->wires();

            // doc pdvd/31 round 5.  `plane_measures` is indexed by WIRE index
            // (it is sized total_wires and filled that way by
            // get_activity_improved from the wind-keyed ctpc clouds), but
            // `channels` is Gen::AnodePlane's channel LIST, built by walking the
            // plane's wires and SKIPPING every segment>0 wire
            // (AnodePlane.cxx:242-256).  So
            //     channels[i]->ident() == wires[i]->channel()
            // holds only until the first continuation is skipped, and
            // channels.size() == wires.size() - n_seg_gt0.  On the 16 PDVD
            // planes carrying continuations the legacy lookup below therefore
            // writes each slice's activity under the WRONG channel -- shifted by
            // the whole 98-wire band on the 8 planes whose band starts at wire
            // index 0 -- and drops the top band outright.  Measured consequence
            // (doc 31 section 8.2): along the starved stretch of PDVD 039349/14
            // the retiled cluster holds U != 0 on 0.000 and V != 0 on 0.004 of
            // its points, so 99.8% carry fewer than the two non-zero planes
            // Cluster::calc_charge_wcp requires and can never be Steiner
            // terminal candidates at any threshold.
            //
            // The fix resolves the channel by IDENT through the anode, which
            // knows every channel of both its faces.  The "round5" doctest pins
            // its precondition: every continuation's channel has a segment-0
            // wire somewhere in the SAME anode, on all four production
            // geometries, so channel() never returns nullptr for one.
            //
            // SBND and uBooNE have no segment>0 wire at all, so both branches
            // agree there by construction, not merely by gate.
            IAnodePlane::pointer ianode = nullptr;
            if (m_wrapped_channel_activity) {
                auto ait = m_anode.find(apa);
                if (ait != m_anode.end()) ianode = ait->second;
            }

            // Map wire indices to channels and populate activity
            for (size_t wire_idx = 0; wire_idx < plane_measures.size(); ++wire_idx) {
                if (plane_measures[wire_idx] <= 0.0) continue;

                IChannel::pointer ichan = nullptr;
                if (ianode) {
                    // Two wires of one plane may share a channel (PDHD has 5568
                    // such strips; PDVD none -- there every continuation's
                    // partner is in the sibling face).  The second write is
                    // benign: PointTreeBuilding::add_ctpc walks the activity
                    // forward and writes the SAME channel charge into both
                    // wires' ctpc rows, so the two measures agree.
                    if (wire_idx < pwires.size()) {
                        ichan = ianode->channel(pwires[wire_idx]->channel());
                    }
                }
                else if (wire_idx < channels.size()) {
                    // Legacy, reproduced exactly: positional index into the
                    // channel list, and wires past its end contribute nothing.
                    ichan = channels[wire_idx];
                }
                if (!ichan) continue;

                // Set activity with value and zero uncertainty
                if (plane_measures[wire_idx]==1e-3){
                    slice_activity[ichan] = ISlice::value_t(0.0, 1e12);
                } else {
                    slice_activity[ichan] = ISlice::value_t(plane_measures[wire_idx], 0.0);
                }
            }
        }


        for (const auto& bshape : bshapes) {

            // {
            //     std::cerr << "blob: "
            //               << " s:"<<slice_ident<<" b:"<<blob_ident << " "
            //               << bshape << std::endl;
            //     for (const auto& strip : bshape.strips()) {
            //         std::cerr << "strip: "
            //                   << " s:"<<slice_ident<<" b:"<<blob_ident << " "
            //                   << strip << std::endl;
            //     }
            // }
            // ISlice::pointer slice = sslice;

            IBlob::pointer iblob = std::make_shared<Aux::SimpleBlob>(blob_ident++, blob_value,
                                                                 blob_error, bshape, sslice, m_face.at(apa).at(face));
            ret.push_back(iblob);

        }
    }

    // std::cout << "Test: Blobs: " << ret.size() << std::endl;

    return ret;
}


} // namespace WireCell::Clus

