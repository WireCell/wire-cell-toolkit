#include "WireCellClus/ClusteringFuncs.h"
#include "WireCellClus/Facade_Cluster.h"
#include "WireCellClus/Facade_Blob.h"
#include "WireCellClus/Facade_Grouping.h"
#include "WireCellUtil/Logging.h"

#include "WireCellClus/ShortLinks.h"
#include "connect_graphs.h"
#include <sstream>

static auto s_log = WireCell::Log::logger("clus.NeutrinoPattern");

using namespace WireCell;
using namespace WireCell::Clus;
using namespace WireCell::Clus::Facade;

void Graphs::connect_graph(const Cluster& cluster, Weighted::Graph& graph)
{
    // This used to be the body of Cluster::Connect_graph().

    // now form the connected components
    std::vector<int> component(num_vertices(graph));
    const size_t num = connected_components(graph, &component[0]);

    if (num <= 1) return;

    // Allocate exactly num point clouds (one per component)
    std::vector<std::shared_ptr<Simple3DPointCloud>> pt_clouds(num);
    std::vector<std::vector<size_t>> pt_clouds_global_indices(num);
    for (size_t c = 0; c < num; ++c) {
        pt_clouds[c] = std::make_shared<Simple3DPointCloud>();
    }

    // use this to link the global index to the local index
    const auto& points = cluster.points();
    for (size_t i = 0; i < component.size(); ++i) {
        size_t c = component[i];
        pt_clouds[c]->add({points[0][i], points[1][i], points[2][i]});
        pt_clouds_global_indices[c].push_back(i);
    }

    /// DEBUGONLY:
    if (0) {
        for (size_t i = 0; i != num; i++) {
            { std::ostringstream oss; oss << *pt_clouds.at(i); SPDLOG_LOGGER_TRACE(s_log, "connect_graph: {}", oss.str()); }
            std::string idx_str;
            for (size_t j = 0; j != pt_clouds_global_indices.at(i).size(); j++) {
                idx_str += std::to_string(pt_clouds_global_indices.at(i).at(j)) + " ";
            }
            SPDLOG_LOGGER_TRACE(s_log, "connect_graph: global indices: {}", idx_str);
        }
    }

     // Initiate dist. metrics
    std::vector<std::vector<std::tuple<int, int, double>>> index_index_dis(
        num, std::vector<std::tuple<int, int, double>>(num));
    std::vector<std::vector<std::tuple<int, int, double>>> index_index_dis_mst(
        num, std::vector<std::tuple<int, int, double>>(num));

    std::vector<std::vector<std::tuple<int, int, double>>> index_index_dis_dir1(
        num, std::vector<std::tuple<int, int, double>>(num));
    std::vector<std::vector<std::tuple<int, int, double>>> index_index_dis_dir2(
        num, std::vector<std::tuple<int, int, double>>(num));
    std::vector<std::vector<std::tuple<int, int, double>>> index_index_dis_dir_mst(
        num, std::vector<std::tuple<int, int, double>>(num));

    for (size_t j = 0; j != num; j++) {
        for (size_t k = 0; k != num; k++) {
            index_index_dis[j][k] = std::make_tuple(-1, -1, 1e9);
            index_index_dis_mst[j][k] = std::make_tuple(-1, -1, 1e9);

            index_index_dis_dir1[j][k] = std::make_tuple(-1, -1, 1e9);
            index_index_dis_dir2[j][k] = std::make_tuple(-1, -1, 1e9);
            index_index_dis_dir_mst[j][k] = std::make_tuple(-1, -1, 1e9);
        }
    }

    Weighted::Graph temp_graph(num);

    for (size_t j=0;j!=num;j++){
      for (size_t k=j+1;k!=num;k++){
            index_index_dis[j][k] = pt_clouds.at(j)->get_closest_points(*pt_clouds.at(k));

            int index1 = j;
            int index2 = k;

            if (!boost::edge(index1, index2, temp_graph).second) 
            /*auto edge =*/ add_edge(index1,index2, std::get<2>(index_index_dis[j][k]), temp_graph);
      }
    }

    process_mst_deterministically(temp_graph, index_index_dis, index_index_dis_mst);

    for (size_t j = 0; j != num; j++) {
        for (size_t k = j + 1; k != num; k++) {
            if (std::get<2>(index_index_dis[j][k])<3*units::cm){
                index_index_dis_mst[j][k] = index_index_dis[j][k];
            }

            if (num < 100)
            if (pt_clouds.at(j)->get_num_points()>100 && pt_clouds.at(k)->get_num_points()>100 &&
                (pt_clouds.at(j)->get_num_points()+pt_clouds.at(k)->get_num_points()) > 400){
                geo_point_t p1 = pt_clouds.at(j)->point(std::get<0>(index_index_dis[j][k]));
                geo_point_t p2 = pt_clouds.at(k)->point(std::get<1>(index_index_dis[j][k]));
            
                geo_point_t dir1 = cluster.vhough_transform(p1, 30 * units::cm, Cluster::HoughParamSpace::theta_phi, pt_clouds.at(j), pt_clouds_global_indices.at(j));
                geo_point_t dir2 = cluster.vhough_transform(p2, 30 * units::cm, Cluster::HoughParamSpace::theta_phi, pt_clouds.at(k), pt_clouds_global_indices.at(k));
                dir1 = dir1 * -1;
                dir2 = dir2 * -1;

                std::pair<int, double> result1 = pt_clouds.at(k)->get_closest_point_along_vec(
                    p1, dir1, 80 * units::cm, 5 * units::cm, 7.5, 3 * units::cm);

                if (result1.first >= 0) {
                    index_index_dis_dir1[j][k] =
                        std::make_tuple(std::get<0>(index_index_dis[j][k]), result1.first, result1.second);
                }

                std::pair<int, double> result2 = pt_clouds.at(j)->get_closest_point_along_vec(
                    p2, dir2, 80 * units::cm, 5 * units::cm, 7.5, 3 * units::cm);

                if (result2.first >= 0) {
                    index_index_dis_dir2[j][k] =
                        std::make_tuple(result2.first, std::get<1>(index_index_dis[j][k]), result2.second);
                }
            }
        }
    }

    // MST for the directionality ...
    {
        Weighted::Graph temp_graph(num);

        for (size_t j = 0; j != num; j++) {
            for (size_t k = j + 1; k != num; k++) {
                int index1 = j;
                int index2 = k;
                if (std::get<0>(index_index_dis_dir1[j][k]) >= 0 || std::get<0>(index_index_dis_dir2[j][k]) >= 0) {
                    
                    if (!boost::edge(index1, index2, temp_graph).second) 
                    add_edge(
                        index1, index2,
                        std::min(std::get<2>(index_index_dis_dir1[j][k]), std::get<2>(index_index_dis_dir2[j][k])),
                        temp_graph);
                }
            }
        }

        process_mst_deterministically(temp_graph, index_index_dis, index_index_dis_dir_mst);
    
    }

    // now complete graph according to the direction
    // according to direction ...
    for (size_t j = 0; j != num; j++) {
        for (size_t k = j + 1; k != num; k++) {
            if (std::get<0>(index_index_dis_mst[j][k]) >= 0) {
                const int gind1 = pt_clouds_global_indices.at(j).at(std::get<0>(index_index_dis_mst[j][k]));
                const int gind2 = pt_clouds_global_indices.at(k).at(std::get<1>(index_index_dis_mst[j][k]));

                float dis;
                if (std::get<2>(index_index_dis_mst[j][k]) > 5 * units::cm) {
                    dis = std::get<2>(index_index_dis_mst[j][k]);
                }
                else {
                    dis = std::get<2>(index_index_dis_mst[j][k]);
                }
                if (!boost::edge(gind1, gind2, graph).second) {
                    /*auto edge =*/ add_edge(gind1, gind2, dis, graph);
                }
            }

            if (std::get<0>(index_index_dis_dir_mst[j][k]) >= 0) {
                if (std::get<0>(index_index_dis_dir1[j][k]) >= 0) {
                    const int gind1 = pt_clouds_global_indices.at(j).at(std::get<0>(index_index_dis_dir1[j][k]));
                    const int gind2 = pt_clouds_global_indices.at(k).at(std::get<1>(index_index_dis_dir1[j][k]));

                    float dis;
                    if (std::get<2>(index_index_dis_dir1[j][k]) > 5 * units::cm) {
                        dis = std::get<2>(index_index_dis_dir1[j][k]) * 1.2;
                    }
                    else {
                        dis = std::get<2>(index_index_dis_dir1[j][k]);
                    }
                    if (!boost::edge(gind1, gind2, graph).second) {
                        /*auto edge =*/ add_edge(gind1, gind2, dis, graph);
                    }
                }
                if (std::get<0>(index_index_dis_dir2[j][k]) >= 0) {
                    const int gind1 = pt_clouds_global_indices.at(j).at(std::get<0>(index_index_dis_dir2[j][k]));
                    const int gind2 = pt_clouds_global_indices.at(k).at(std::get<1>(index_index_dis_dir2[j][k]));

                    float dis;
                    if (std::get<2>(index_index_dis_dir2[j][k]) > 5 * units::cm) {
                        dis = std::get<2>(index_index_dis_dir2[j][k]) * 1.2;
                    }
                    else {
                        dis = std::get<2>(index_index_dis_dir2[j][k]);
                    }
                    if (!boost::edge(gind1, gind2, graph).second) {
                        /*auto edge =*/ add_edge(gind1, gind2, dis, graph);
                    }
                }
            }

        }
    }


}


using namespace WireCell::Clus::Facade;


void Graphs::connect_graph_with_reference(
    const Facade::Cluster& cluster,
    const Facade::Cluster& ref_cluster,
    Weighted::Graph& graph)
{
    // Drift direction (used in prototype for angle checks)
    geo_vector_t drift_dir_abs(1, 0, 0);
    
    // now form the connected components
    std::vector<int> component(num_vertices(graph));
    const size_t num = connected_components(graph, &component[0]);

    if (num <= 1) return;

    // Allocate exactly num point clouds (one per component)
    std::vector<std::shared_ptr<Simple3DPointCloud>> pt_clouds(num);
    std::vector<std::vector<size_t>> pt_clouds_global_indices(num);
    for (size_t c = 0; c < num; ++c) {
        pt_clouds[c] = std::make_shared<Simple3DPointCloud>();
    }
    
    const auto& points = cluster.points();
    std::set<size_t> excluded_points;  // Track excluded points
    
    // Check if reference cluster is empty
    bool use_reference_filtering = (ref_cluster.is_valid() && ref_cluster.npoints() > 0);
    
    // Hoist KD-tree reference and query_point allocation out of the per-point loop
    const auto* ref_kd_ptr = use_reference_filtering ? &ref_cluster.kd3d() : nullptr;
    std::vector<double> query_point(3);

    // Process each point with reference filtering (matches prototype exactly)
    for (size_t i = 0; i < component.size(); ++i) {
        bool should_exclude = false;
        
        // Check if point is good (equivalent to prototype's mcell->IsPointGood)
        if (!is_point_good(cluster, i, 2)) {
            should_exclude = true;
        } else if (use_reference_filtering) {
            // Only check distance to reference cluster if it's not empty
            double temp_min_dis = 0;
            query_point[0] = points[0][i];
            query_point[1] = points[1][i];
            query_point[2] = points[2][i];
            auto knn_result = ref_kd_ptr->knn(1, query_point);
            
            if (!knn_result.empty()) {
                temp_min_dis = std::sqrt(knn_result[0].second);  // knn returns squared distance
            }
            
            // Key filtering criterion from prototype: >= 1.0 cm means exclude
            if (temp_min_dis >= 1.0 * units::cm) {
                should_exclude = true;
            }
        }
        // If ref_cluster is empty, we skip the distance check and only use the point quality check
        
        if (should_exclude) {
            excluded_points.insert(i);
        } else {
            // Add to appropriate component cloud
            size_t comp_idx = component[i];
            pt_clouds.at(comp_idx)->add({points[0][i], points[1][i], points[2][i]});
            pt_clouds_global_indices.at(comp_idx).push_back(i);
        }
    }
    
    // Store excluded points in cluster cache (matches prototype's excluded_points)
    // Note: When ref_cluster is empty, excluded_points will only contain points that fail the quality check
    const_cast<Cluster&>(cluster).set_excluded_points(excluded_points);

    // doc pdvd/138: the reference-bridge cap (Grouping::set_ref_bridge_cap, default
    // 0/0 = OFF).  With the cap on and a reference cluster in use, an MST bridge
    // longer than cap_cm whose smaller component (all its points, before the
    // exclusion above) holds fewer than cap_pts points is not added below.  This is
    // the only place the knob is read; with it off every line below is the legacy
    // path unchanged.
    const auto* grouping = cluster.grouping();
    const double cap_cm = (grouping && use_reference_filtering) ? grouping->ref_bridge_cap_cm() : 0.0;
    const int cap_pts = (grouping && use_reference_filtering) ? grouping->ref_bridge_cap_pts() : 0;
    const bool cap_on = cap_cm > 0 && cap_pts > 0;
    // doc pdvd/141 sec 4: the 3D support test of a reference bridge (Grouping::set_ref_bridge_3d_support, default
    // 0 = OFF).  Read here only; with it off no line below changes.
    const double refb_r = (grouping && use_reference_filtering) ? grouping->ref_bridge_3d_support() : 0.0;
    const int refb_exempt = (grouping && use_reference_filtering) ? grouping->ref_bridge_3d_exempt_pts() : 0;
    const bool refb_on = refb_r > 0;
    std::vector<int> comp_size(num, 0);
    if (cap_on || refb_on) {
        for (size_t i = 0; i < component.size(); ++i) ++comp_size[component[i]];
    }

    // pr_ml doc 44 sec 8 (3e4 FD-HD nc 20022 e14, SDCC 5157.7192: ~13,600 components, the five num x num tables
    // below held 14.7 GB at the job's peak).  As in connect_graph_ctpc_with_reference: every pair with a component
    // that the filter above emptied is skipped, so its table entries stay invalid and nothing reads them.  The
    // per-component clouds are compacted in place, order kept, and j < k below index the components that kept
    // points; the same pairs are visited in the same order, the same edges reach both MST graphs and `graph` in the
    // same order, and an MST graph without the isolated (emptied) vertices has the same spanning trees
    // (doctest_ctpc_compact_mst).  `orig[j]` is the original component id, for comp_size (doc pdvd/138, 141), and
    // `num`, the original count, is kept for the directional-analysis test and the logs.
    std::vector<size_t> orig;
    orig.reserve(num);
    size_t nlive = 0;
    for (size_t c = 0; c < num; ++c) {
        if (pt_clouds[c]->get_num_points() == 0) continue;
        if (nlive != c) {
            pt_clouds[nlive] = std::move(pt_clouds[c]);
            pt_clouds_global_indices[nlive] = std::move(pt_clouds_global_indices[c]);
        }
        orig.push_back(c);
        ++nlive;
    }
    pt_clouds.resize(nlive);
    pt_clouds_global_indices.resize(nlive);
    SPDLOG_LOGGER_DEBUG(s_log, "connect_graph_with_reference: cluster {} components {} with points {}",
                        cluster.ident(), num, nlive);

    int refb_skipped = 0;
    // true = refuse the bridge between global points g1 (component j) and g2 (component k)
    auto unsupported3d = [&](size_t j, size_t k, int g1, int g2) -> bool {
        if (!refb_on) return false;
        if (refb_exempt > 0 && std::min(comp_size[orig[j]], comp_size[orig[k]]) >= refb_exempt) return false;
        const geo_point_t p1 = cluster.point3d(g1);
        const geo_point_t p2 = cluster.point3d(g2);
        const double dis = std::sqrt(std::pow(p1.x() - p2.x(), 2) + std::pow(p1.y() - p2.y(), 2) + std::pow(p1.z() - p2.z(), 2));
        if (dis <= 3 * units::cm) return false;
        const double step_dis = 1.0 * units::cm;
        const int num_steps = dis / step_dis + 1;
        int num_bad = 0;
        for (int ii = 0; ii != num_steps; ii++) {
            const geo_point_t test_p(p1.x() + (p2.x() - p1.x()) / num_steps * (ii + 1),
                                     p1.y() + (p2.y() - p1.y()) / num_steps * (ii + 1),
                                     p1.z() + (p2.z() - p1.z()) / num_steps * (ii + 1));
            if (cluster.get_closest_dis(test_p) > refb_r) num_bad++;
        }
        if (num_bad > 7 || (num_bad > 2 && num_bad >= 0.75 * num_steps)) { ++refb_skipped; return true; }
        return false;
    };
    int cap_skipped = 0;
    auto capped = [&](size_t j, size_t k, double dis) -> bool {
        if (!cap_on) return false;
        if (dis <= cap_cm) return false;
        if (std::min(comp_size[orig[j]], comp_size[orig[k]]) >= cap_pts) return false;
        ++cap_skipped;
        return true;
    };


    // Initiate dist. metrics (same as baseline)
    std::vector<std::vector<std::tuple<int, int, double>>> index_index_dis(
        nlive, std::vector<std::tuple<int, int, double>>(nlive));
    std::vector<std::vector<std::tuple<int, int, double>>> index_index_dis_mst(
        nlive, std::vector<std::tuple<int, int, double>>(nlive));

    std::vector<std::vector<std::tuple<int, int, double>>> index_index_dis_dir1(
        nlive, std::vector<std::tuple<int, int, double>>(nlive));
    std::vector<std::vector<std::tuple<int, int, double>>> index_index_dis_dir2(
        nlive, std::vector<std::tuple<int, int, double>>(nlive));
    std::vector<std::vector<std::tuple<int, int, double>>> index_index_dis_dir_mst(
        nlive, std::vector<std::tuple<int, int, double>>(nlive));

    for (size_t j = 0; j != nlive; j++) {
        for (size_t k = 0; k != nlive; k++) {
            index_index_dis[j][k] = std::make_tuple(-1, -1, 1e9);
            index_index_dis_mst[j][k] = std::make_tuple(-1, -1, 1e9);

            index_index_dis_dir1[j][k] = std::make_tuple(-1, -1, 1e9);
            index_index_dis_dir2[j][k] = std::make_tuple(-1, -1, 1e9);
            index_index_dis_dir_mst[j][k] = std::make_tuple(-1, -1, 1e9);
        }
    }

    // Distance calculation (same as baseline)
    // pr_ml doc 92 O851: the closest points are looked for only where they can matter: pairs that may be closer than 3 cm, pairs of two large
    // pieces (the directions below), and what the minimum spanning tree needs (ShortLinks.h).  At a tie all pairs are measured, as before.
    auto both_large = [&](size_t j, size_t k) {
        return num < 100 && pt_clouds.at(j)->get_num_points() > 100 && pt_clouds.at(k)->get_num_points() > 100 &&
               (pt_clouds.at(j)->get_num_points() + pt_clouds.at(k)->get_num_points()) > 400;
    };
    auto measure = [&](size_t j, size_t k) {
        if (std::get<0>(index_index_dis[j][k]) < 0) index_index_dis[j][k] = pt_clouds.at(j)->get_closest_points(*pt_clouds.at(k));
        return std::get<2>(index_index_dis[j][k]);
    };
    std::vector<PieceBox> boxes;
    boxes.reserve(nlive);
    for (const auto& c : pt_clouds) boxes.emplace_back(c->points());
    for (size_t j = 0; j != nlive; j++) {
        for (size_t k = j + 1; k != nlive; k++) {
            if (both_large(j, k) || boxes[j].least_distance(boxes[k]) < 3 * units::cm) measure(j, k);
        }
    }
    std::vector<std::pair<size_t, size_t>> links;
    if (short_links(boxes, measure, [](size_t, size_t) { return true; }, links)) {
        for (const auto& [j, k] : links) index_index_dis_mst[j][k] = index_index_dis[j][k];
    }
    else {
        Weighted::Graph temp_graph(nlive);
        for (size_t j = 0; j != nlive; j++) {
            for (size_t k = j + 1; k != nlive; k++) add_edge(j, k, measure(j, k), temp_graph);
        }
        process_mst_deterministically(temp_graph, index_index_dis, index_index_dis_mst);
    }

    for (size_t j = 0; j != nlive; j++) {
        for (size_t k = j + 1; k != nlive; k++) {
            // Skip pairs where reference filtering emptied a component
            if (pt_clouds[j]->get_num_points() == 0 || pt_clouds[k]->get_num_points() == 0) continue;

            if (std::get<2>(index_index_dis[j][k])<3*units::cm){
                index_index_dis_mst[j][k] = index_index_dis[j][k];
            }

            if (num < 100)
            if (pt_clouds.at(j)->get_num_points()>100 && pt_clouds.at(k)->get_num_points()>100 &&
                (pt_clouds.at(j)->get_num_points()+pt_clouds.at(k)->get_num_points()) > 400){
                geo_point_t p1 = pt_clouds.at(j)->point(std::get<0>(index_index_dis[j][k]));
                geo_point_t p2 = pt_clouds.at(k)->point(std::get<1>(index_index_dis[j][k]));
            
                // Use cluster's vhough_transform method with drift direction awareness
                geo_vector_t dir1 = cluster.vhough_transform(p1, 30 * units::cm, Cluster::HoughParamSpace::theta_phi, pt_clouds.at(j), pt_clouds_global_indices.at(j));
                geo_vector_t dir2 = cluster.vhough_transform(p2, 30 * units::cm, Cluster::HoughParamSpace::theta_phi, pt_clouds.at(k), pt_clouds_global_indices.at(k));
                dir1 = dir1 * -1;
                dir2 = dir2 * -1;

                std::pair<int, double> result1 = pt_clouds.at(k)->get_closest_point_along_vec(
                    p1, dir1, 80 * units::cm, 5 * units::cm, 7.5, 3 * units::cm);
                
                    // If no result and direction is nearly perpendicular to drift, try longer hough transform as in prototype
                    double angle_deg = dir1.angle(drift_dir_abs) * 180.0 / M_PI;
                    if (result1.first < 0 && std::abs(angle_deg - 90.0) < 10.0) {
                        if (std::abs(angle_deg - 90.0) < 5.0)
                            dir1 = cluster.vhough_transform(p1, 80 * units::cm, Cluster::HoughParamSpace::theta_phi, pt_clouds.at(j), pt_clouds_global_indices.at(j));
                        else if (std::abs(angle_deg - 90.0) < 10.0)
                            dir1 = cluster.vhough_transform(p1, 50 * units::cm, Cluster::HoughParamSpace::theta_phi, pt_clouds.at(j), pt_clouds_global_indices.at(j));
                        dir1 = dir1 * -1;
                        result1 = pt_clouds.at(k)->get_closest_point_along_vec(
                            p1, dir1, 80 * units::cm, 5 * units::cm, 7.5, 3 * units::cm);
                    }

                if (result1.first >= 0) {
                    index_index_dis_dir1[j][k] =
                        std::make_tuple(std::get<0>(index_index_dis[j][k]), result1.first, result1.second);
                }

                std::pair<int, double> result2 = pt_clouds.at(j)->get_closest_point_along_vec(
                    p2, dir2, 80 * units::cm, 5 * units::cm, 7.5, 3 * units::cm);

                // Additional drift direction check (from prototype, though isochronous search was commented out)
                // If no result and direction is nearly perpendicular to drift, try longer hough transform as in prototype
                double angle_deg2 = dir2.angle(drift_dir_abs) * 180.0 / M_PI;
                if (result2.first < 0 && std::abs(angle_deg2 - 90.0) < 10.0) {
                    if (std::abs(angle_deg2 - 90.0) < 5.0)
                        dir2 = cluster.vhough_transform(p2, 80 * units::cm, Cluster::HoughParamSpace::theta_phi, pt_clouds.at(k), pt_clouds_global_indices.at(k));
                    else if (std::abs(angle_deg2 - 90.0) < 10.0)
                        dir2 = cluster.vhough_transform(p2, 50 * units::cm, Cluster::HoughParamSpace::theta_phi, pt_clouds.at(k), pt_clouds_global_indices.at(k));
                    dir2 = dir2 * -1;
                    result2 = pt_clouds.at(j)->get_closest_point_along_vec(
                        p2, dir2, 80 * units::cm, 5 * units::cm, 7.5, 3 * units::cm);
                }

              

                if (result2.first >= 0) {
                    index_index_dis_dir2[j][k] =
                        std::make_tuple(result2.first, std::get<1>(index_index_dis[j][k]), result2.second);
                }
            }
        }
    }

    // MST for the directionality ... (same as baseline)
    {
        Weighted::Graph temp_graph(nlive);

        for (size_t j = 0; j != nlive; j++) {
            for (size_t k = j + 1; k != nlive; k++) {
                int index1 = j;
                int index2 = k;
                if (std::get<0>(index_index_dis_dir1[j][k]) >= 0 || std::get<0>(index_index_dis_dir2[j][k]) >= 0) {
                    
                    if (!boost::edge(index1, index2, temp_graph).second) 
                    add_edge(
                        index1, index2,
                        std::min(std::get<2>(index_index_dis_dir1[j][k]), std::get<2>(index_index_dis_dir2[j][k])),
                        temp_graph);
                }
            }
        }

        process_mst_deterministically(temp_graph, index_index_dis, index_index_dis_dir_mst);
    
    }

    // now complete graph according to the direction (same as baseline)
    for (size_t j = 0; j != nlive; j++) {
        for (size_t k = j + 1; k != nlive; k++) {
            if (std::get<0>(index_index_dis_mst[j][k]) >= 0 &&
                !capped(j, k, std::get<2>(index_index_dis_mst[j][k]))) {   // doc pdvd/138 cap (off => never true)
                const int gind1 = pt_clouds_global_indices.at(j).at(std::get<0>(index_index_dis_mst[j][k]));
                const int gind2 = pt_clouds_global_indices.at(k).at(std::get<1>(index_index_dis_mst[j][k]));

                float dis;
                if (std::get<2>(index_index_dis_mst[j][k]) > 5 * units::cm) {
                    dis = std::get<2>(index_index_dis_mst[j][k]);
                }
                else {
                    dis = std::get<2>(index_index_dis_mst[j][k]);
                }
                if (!boost::edge(gind1, gind2, graph).second && !unsupported3d(j, k, gind1, gind2)) {   // doc pdvd/141 (off => never true)
                    /*auto edge =*/ add_edge(gind1, gind2, dis, graph);
                }
            }

            if (std::get<0>(index_index_dis_dir_mst[j][k]) >= 0 &&
                !capped(j, k, std::min(std::get<2>(index_index_dis_dir1[j][k]), std::get<2>(index_index_dis_dir2[j][k])))) {   // doc pdvd/138
                if (std::get<0>(index_index_dis_dir1[j][k]) >= 0) {
                    const int gind1 = pt_clouds_global_indices.at(j).at(std::get<0>(index_index_dis_dir1[j][k]));
                    const int gind2 = pt_clouds_global_indices.at(k).at(std::get<1>(index_index_dis_dir1[j][k]));

                    float dis;
                    if (std::get<2>(index_index_dis_dir1[j][k]) > 5 * units::cm) {
                        dis = std::get<2>(index_index_dis_dir1[j][k]) * 1.2;
                    }
                    else {
                        dis = std::get<2>(index_index_dis_dir1[j][k]);
                    }
                    if (!boost::edge(gind1, gind2, graph).second && !unsupported3d(j, k, gind1, gind2)) {   // doc pdvd/141
                        /*auto edge =*/ add_edge(gind1, gind2, dis, graph);
                    }
                }
                if (std::get<0>(index_index_dis_dir2[j][k]) >= 0) {
                    const int gind1 = pt_clouds_global_indices.at(j).at(std::get<0>(index_index_dis_dir2[j][k]));
                    const int gind2 = pt_clouds_global_indices.at(k).at(std::get<1>(index_index_dis_dir2[j][k]));

                    float dis;
                    if (std::get<2>(index_index_dis_dir2[j][k]) > 5 * units::cm) {
                        dis = std::get<2>(index_index_dis_dir2[j][k]) * 1.2;
                    }
                    else {
                        dis = std::get<2>(index_index_dis_dir2[j][k]);
                    }
                    if (!boost::edge(gind1, gind2, graph).second && !unsupported3d(j, k, gind1, gind2)) {   // doc pdvd/141
                        /*auto edge =*/ add_edge(gind1, gind2, dis, graph);
                    }
                }
            }
        }
    }
    if (cap_on && cap_skipped) {
        SPDLOG_LOGGER_DEBUG(s_log, "connect_graph_with_reference: ref_bridge_cap skipped {} MST bridge(s) > {:.1f} cm to components < {} pts (cluster {}, {} components)",
                            cap_skipped, cap_cm / units::cm, cap_pts, cluster.ident(), num);
    }
    if (refb_on) {
        SPDLOG_LOGGER_DEBUG(s_log, "pdvd141 ref_bridge_3d: cluster {} radius {:.1f} cm exempt {} pts, {} components, {} bridge(s) refused",
                            cluster.ident(), refb_r / units::cm, refb_exempt, num, refb_skipped);
    }
}

// Helper function equivalent to prototype's mcell->IsPointGood
bool Graphs::is_point_good(const Cluster& cluster, size_t point_index, int ncut) {
    double charge_u = cluster.charge_value(point_index, 0);
    double charge_v = cluster.charge_value(point_index, 1); 
    double charge_w = cluster.charge_value(point_index, 2);
    
    int ncount = 0;
    if (charge_u > 10) ncount++;
    if (charge_v > 10) ncount++;
    if (charge_w > 10) ncount++;
    
    return ncount >= ncut;
}

std::vector<bool> Graphs::check_direction(const Facade::Cluster& cluster, Facade::geo_vector_t& v1, int apa, int face, double angle_cut_1, double angle_cut_2){
    // Get grouping to access wire geometry
    auto grouping = cluster.grouping();
    if (!grouping) {
        // Return all false if no grouping available
        return std::vector<bool>(4, false);
    }
    
    // Get wire angles from grouping for this APA and face
    auto [angle_u, angle_v, angle_w] = grouping->wire_angles(apa, face);
    
    // Get drift direction from grouping
    int drift_dirx = grouping->get_drift_dir().at(apa).at(face);
    Facade::geo_vector_t drift_dir_abs(std::fabs(drift_dirx), 0, 0);
    
    // Construct wire direction vectors
    // U wire: angle_u from Y axis in YZ plane
    Facade::geo_vector_t U_dir(0, std::cos(angle_u), std::sin(angle_u));
    // V wire: angle_v from Y axis in YZ plane  
    Facade::geo_vector_t V_dir(0, std::cos(angle_v), std::sin(angle_v));
    // W wire: angle_w from Y axis in YZ plane
    Facade::geo_vector_t W_dir(0, std::cos(angle_w), std::sin(angle_w));
    
    // Project v1 onto YZ plane
    Facade::geo_vector_t tempV1(0, v1.y(), v1.z());
    Facade::geo_vector_t tempV5;
    
    // Prolonged U - project onto plane perpendicular to U wire direction
    double angle1 = tempV1.angle(U_dir);
    tempV5 = Facade::geo_vector_t(
        std::fabs(v1.x()),
        std::sqrt(v1.y()*v1.y() + v1.z()*v1.z()) * std::sin(angle1),
        0
    );
    angle1 = tempV5.angle(drift_dir_abs);
    
    // Prolonged V - project onto plane perpendicular to V wire direction
    double angle2 = tempV1.angle(V_dir);
    tempV5 = Facade::geo_vector_t(
        std::fabs(v1.x()),
        std::sqrt(v1.y()*v1.y() + v1.z()*v1.z()) * std::sin(angle2),
        0
    );
    angle2 = tempV5.angle(drift_dir_abs);
    
    // Prolonged W - project onto plane perpendicular to W wire direction
    double angle3 = tempV1.angle(W_dir);
    tempV5 = Facade::geo_vector_t(
        std::fabs(v1.x()),
        std::sqrt(v1.y()*v1.y() + v1.z()*v1.z()) * std::sin(angle3),
        0
    );
    angle3 = tempV5.angle(drift_dir_abs);
    
    // Parallel - angle with respect to drift direction
    double angle4 = v1.angle(drift_dir_abs);
    
    std::vector<bool> results(4, false);
    
    // Check if prolonged along U wire (< 12.5 degrees)
    if (angle1 < angle_cut_1 / 180.0 * M_PI) results.at(0) = true;
    // Check if prolonged along V wire (< 12.5 degrees)
    if (angle2 < angle_cut_1 / 180.0 * M_PI) results.at(1) = true;
    // Check if prolonged along W wire (< 12.5 degrees)
    if (angle3 < angle_cut_1 / 180.0 * M_PI) results.at(2) = true;
    // Check if perpendicular to drift (within 10 degrees of 90 degrees)
    if (std::fabs(angle4 - M_PI/2.0) < angle_cut_2 / 180.0 * M_PI) results.at(3) = true;
    
    return results;
}
