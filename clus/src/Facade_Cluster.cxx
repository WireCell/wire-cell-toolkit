#include "WireCellClus/Facade_Blob.h"
#include "WireCellClus/Facade_Cluster.h"
#include "WireCellClus/Facade_Grouping.h"
#include "WireCellClus/ClusteringConsts.h"
#include "WireCellClus/Graphs.h"

#include "WireCellUtil/Array.h"

#include <boost/container_hash/hash.hpp>

#include "WireCellUtil/Logging.h"

#include "make_graphs.h"

// The original developers do not care.
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wparentheses"


using namespace WireCell;
using namespace WireCell::Clus;
using namespace WireCell::Clus::Graphs;
using namespace WireCell::PointCloud;
using namespace WireCell::Clus::Facade;
// using WireCell::PointCloud::Dataset;
using namespace WireCell::PointCloud::Tree;  // for "Points" node value type
// using WireCell::PointCloud::Tree::named_pointclouds_t;
using WireCell::Clus::Graphs::Weighted::GraphAlgorithms;

using spdlog::debug;

// #define __DEBUG__
#ifdef __DEBUG__
#define LogDebug(x) std::cout << "[yuhw]: " << __LINE__ << " : " << x << std::endl
#else
#define LogDebug(x)
#endif




static WireCell::Log::logptr_t s_log = WireCell::Log::logger("clus.Cluster");

std::ostream& Facade::operator<<(std::ostream& os, const Facade::Cluster& cluster)
{
    const auto uvwt_min = cluster.get_uvwt_min();
    const auto uvwt_max = cluster.get_uvwt_max();
    std::cout << "uvwt_min " << std::get<0>(uvwt_min) << " " << std::get<1>(uvwt_min) << " " << std::get<2>(uvwt_min) << " " << std::get<3>(uvwt_min) << std::endl;
    std::cout << "uvwt_max " << std::get<0>(uvwt_max) << " " << std::get<1>(uvwt_max) << " " << std::get<2>(uvwt_max) << " " << std::get<3>(uvwt_max) << std::endl;
    os << "<Cluster [" << (void*) cluster.hash() << "]:" << " npts=" << cluster.npoints()
       << " nblobs=" << cluster.nchildren() << ">"
       << " u " << std::get<0>(uvwt_min) << " " << std::get<0>(uvwt_max)
       << " v " << std::get<1>(uvwt_min) << " " << std::get<1>(uvwt_max)
       << " w " << std::get<2>(uvwt_min) << " " << std::get<2>(uvwt_max)
       << " t " << std::get<3>(uvwt_min) << " " << std::get<3>(uvwt_max);
    return os;
}

Grouping* Cluster::grouping()
{
    return this->m_node->parent->value.template facade<Grouping>();
}

const Grouping* Cluster::grouping() const
{ 
    return this->m_node->parent->value.template facade<Grouping>();
}

void Cluster::set_default_scope(const Tree::Scope& scope)
{
    // We can not simply return if scope is unchanged as that will cause a
    // crash in connect_graph_closely() functions due to bad map_mcell_* lookup.
    //
    // if (m_default_scope == scope) {
    //     return;
    // }

    m_default_scope = scope;

    // The memoized default-scope view follows the scope.
    m_sv3d_memo = nullptr;
    m_sv3d_valid = nullptr;

    // Clear caches that depend on the scope
    clear_cache(); // Why is this here???  It does not do what the comment says.
                   // It clears all cache.  This side-effect is needed even if
                   // the default scope is unchanged.

    

    // The PCA cache is only thing that directly depends on scope but it is not
    // enough to just clear that...
    // cache().pca.reset();
    // ... as connect_graph_closely() still breaks.
    // For now, we leave the mystery unsolved.

}

void Cluster::set_scope_filter(const Tree::Scope& scope, bool flag)
{
    // Set the scope filter for the given scope
    m_map_scope_filter[scope.hash()] = flag;
}

bool Cluster::get_scope_filter(const Tree::Scope& scope) const
{
    auto it = m_map_scope_filter.find(scope.hash());
    if (it == m_map_scope_filter.end()){
        return false;
    }
    return it->second;
}


void Cluster::set_scope_transform(const Tree::Scope& scope, const std::string& transform_name)
{
    // Set the scope transform for the given scope
    m_map_scope_transform[scope.hash()] = transform_name;
}

std::string Cluster::get_scope_transform(Tree::Scope scope) const
{
    Scope the_scope;
    if (scope == the_scope) { // no scope given
        scope = m_default_scope;
    }
    auto it = m_map_scope_transform.find(scope.hash());
    if (it == m_map_scope_transform.end()){
        return "Unity";
    }
    return it->second;
}

const Tree::Scope& Cluster::get_scope(const std::string& scope_name) const
{
    if (m_scopes.find(scope_name) == m_scopes.end()) {
        raise<RuntimeError>("Cluster::scope: no such scope: %s", scope_name);
    }
    return m_scopes.at(scope_name);
}


void Cluster::set_cluster_id(int cid)
{
    this->set_ident(cid);
}

int Cluster::get_cluster_id() const
{
    return this->ident();
}

void Cluster::default_scope_from(const Cluster& other)
{
    auto scope = other.get_default_scope();
    this->set_default_scope(scope);
    if (other.get_scope_filter(scope)) {
        this->set_scope_filter(scope, other.get_scope_filter(scope));
    }
    this->set_scope_transform(scope, other.get_scope_transform(scope));
}

void Cluster::from(const Cluster& other)
{
    this->default_scope_from(other);
    this->flags_from(other);
    
    // Copy scalar data from cluster_scalar point cloud
    const auto& other_lpcs = other.value().local_pcs();
    auto it = other_lpcs.find("cluster_scalar");
    if (it != other_lpcs.end()) {
        const auto& other_scalar_pc = it->second;
        auto& this_lpcs = this->value().local_pcs();
        auto& this_scalar_pc = this_lpcs["cluster_scalar"];
        
        // Copy all arrays from the other cluster's scalar data
        for (const auto& key : other_scalar_pc.keys()) {
            auto arr = other_scalar_pc.get(key);
            auto arr1 = this_scalar_pc.get(key);
            if (arr && !arr1) {
                this_scalar_pc.add(key, *arr);
            }
        }
    }
}


void Cluster::set_cluster_t0(double t0)
{
    this->set_scalar<double>("cluster_t0", t0);
}
double Cluster::get_cluster_t0() const
{
    return this->get_scalar<double>("cluster_t0", 0);
}


std::vector<int> Cluster::add_corrected_points(
    Clus::IPCTransformSet::pointer pcts,
    const std::string &correction_name) 
{
    const double t0 = this->get_cluster_t0();

    // std::cout << "T0: " << t0 << " " << this->get_flash().time() << std::endl;

    const auto& pct = pcts->pc_transform(correction_name);
    if (!pct) {
        raise<RuntimeError>("Cluster::add_corrected_points: no such correction: %s", correction_name);
    }

    // Ask the transform what scope it produces and which arrays to persist.
    const auto out_scope = pct->output_scope();
    const auto store_names = pct->stored_array_names();

    const auto blobs = this->children();
    std::vector<int> blob_passed(blobs.size(), 0); // not passed by default

    for (size_t iblob = 0; iblob < blobs.size(); ++iblob) {
        Blob* blob = blobs[iblob];
        auto& lpc_3d = blob->local_pcs().at("3d");

        // Apply the correction. The transform reads {"x","y","z"} and produces
        // the arrays named by out_scope.coords.
        auto corrected_points = pct->forward(lpc_3d, {"x", "y", "z"},
                                             out_scope.coords, t0,
                                             blob->wpid().face(), blob->wpid().apa());

        // Persist only the arrays that actually changed (per the transform).
        // erase first: on a tree reloaded from disk the corrected arrays may
        // already exist (they persist through the tensor round trip) and
        // add() throws on duplicates.
        for (const auto& name : store_names) {
            lpc_3d.erase(name);
            lpc_3d.add(name, *corrected_points.get(name));
        }

        // Filter: did any corrected point fall inside the active detector volume?
        auto filter_result = pct->filter(corrected_points, out_scope.coords,
                                         t0, blob->wpid().face(), blob->wpid().apa());
        auto arr_filter = filter_result.get("filter")->elements<int>();
        for (size_t ipt = 0; ipt < arr_filter.size(); ++ipt) {
            if (arr_filter[ipt] == 1) {
                blob_passed[iblob] = 1;
                break; // one passing point is enough
            }
        }
    }

    // Register the output scope so callers can retrieve it via get_scope(correction_name).
    m_scopes[correction_name] = out_scope;
    return blob_passed;
}



// Called first time cache() is called and the cache is invalid.
void Cluster::fill_cache(ClusterCache& cache) const
{
    // There is nothing generic to "pre fill".  Instead, each individual method
    // will fill the cache as needed.
}

// blob wpids ...
std::vector<WireCell::WirePlaneId> Cluster::wpids_blob() const
{
    auto& wpids = cache().blob_wpids;
    if (wpids.empty()) {
        for (const Blob* blob : this->children()) {
            wpids.push_back(blob->wpid());
        }
    }
    return wpids;
}

std::set<WireCell::WirePlaneId> Cluster::wpids_blob_set() const
{
    const auto& vec = wpids_blob();
    return std::set<WireCell::WirePlaneId>(vec.begin(), vec.end());
}

WirePlaneId Cluster::wpid(const geo_point_t& point) const
{
    // find the closest point_index to this point
    auto point_index = get_closest_point_index(point);

    // std::cout << "point_index " << point_index << " " << points()[0].size() << " " << wpids().size() << std::endl;

    // return the wpid for this point_index
    return wire_plane_id(point_index);
}


void Cluster::print_blobs_info() const
{
    for (const Blob* blob : children()) {
        std::cout << "U: " << blob->u_wire_index_min() << " " << blob->u_wire_index_max() 
        << " V: " << blob->v_wire_index_min() << " " << blob->v_wire_index_max() 
        << " W: " << blob->w_wire_index_min() << " " << blob->w_wire_index_max() 
        << " T: " << blob->slice_index_min() << " " << blob->slice_index_max()
        << std::endl;


    }
}

std::string Cluster::dump() const
{
    const auto [u_min, v_min, w_min, t_min] = get_uvwt_min();
    const auto [u_max, v_max, w_max, t_max] = get_uvwt_max();
    std::stringstream ss;
    ss << " blobs " << children().size() << " points " << npoints()
    << " [" << t_min << " " << t_max << "] " << children().size()
    << " uvw " << u_min << " " << u_max << " " << v_min << " " << v_max << " " << w_min << " " << w_max;
    return ss.str();
}

const Cluster::time_blob_map_t& Cluster::time_blob_map() const
{
    auto& tbm = cache().time_blob_map;
    if (tbm.empty()) {
        for (const Blob* blob : children()) {
            auto wpid = blob->wpid();
            tbm[wpid.apa()][wpid.face()][blob->slice_index_min()].insert(blob);
        }
    }
    return tbm;
}

geo_point_t Cluster::get_furthest_wcpoint(geo_point_t old_wcp, geo_point_t dir, const double step,
                                          const int allowed_nstep) const
{
    dir = dir.norm();
    geo_point_t test_point;
    bool flag_continue = true;
    geo_point_t orig_point(old_wcp.x(), old_wcp.y(), old_wcp.z());
    geo_point_t orig_dir = dir;
    orig_dir = orig_dir.norm();
    int counter = 0;
    geo_point_t drift_dir_abs(1, 0, 0);

    double old_dis = 15 * units::cm;

    while (flag_continue && counter < 400) {
        counter++;

        // first step
        test_point.set(old_wcp.x() + dir.x() * step, old_wcp.y() + dir.y() * step, old_wcp.z() + dir.z() * step);
        // geo_point_t new_wcp = point_cloud->get_closest_wcpoint(test_point);
        auto [new_wcp, new_wcp_blob] = get_closest_point_blob(test_point);

        geo_point_t dir1(new_wcp.x() - old_wcp.x(), new_wcp.y() - old_wcp.y(), new_wcp.z() - old_wcp.z());
        double dis = dir1.magnitude();                      // distance change
        double angle = dir1.angle(dir) / 3.1415926 * 180.;  // local angle change

        geo_point_t dir2(new_wcp.x() - orig_point.x(), new_wcp.y() - orig_point.y(),
                         new_wcp.z() - orig_point.z());  // start from the original point
        double dis1 = dir2.magnitude();
        double angle1 = dir2.angle(orig_dir) / 3.1415926 * 180.;

        geo_point_t dir3(old_wcp.x() - orig_point.x(), old_wcp.y() - orig_point.y(),
                         old_wcp.z() - orig_point.z());  // start from the original point

        bool flag_para = false;

        double angle_1 = fabs(dir1.angle(drift_dir_abs) - 3.1415926 / 2.) * 180. / 3.1415926;
        double angle_2 = fabs(dir.angle(drift_dir_abs) - 3.1415926 / 2.) / 3.1415926 * 180.;
        double angle_3 = fabs(dir2.angle(drift_dir_abs) - 3.1415926 / 2.) / 3.1415926 * 180.;
        double angle_4 = fabs(dir3.angle(drift_dir_abs) - 3.1415926 / 2.) / 3.1415926 * 180.;

        if (angle_1 < 5 && angle_2 < 5 || angle_3 < 2.5 && angle_4 < 2.5) flag_para = true;

        bool flag_forward = false;
        if (flag_para) {
            // parallel case
            if (angle < 60 && dis > 0.2 * units::cm && (angle < 45 || angle1 <= 5)) {
                flag_forward = true;
            }
        }
        else {
            // non-parallel case
            if ((angle < 25 || dis < 1.2 * units::cm && angle < 60) &&                   // loose cut
                (angle < 15 || dis * sin(angle / 180. * 3.1415926) < 1.2 * units::cm ||  // tight cut
                 (angle < 21 && angle1 <= 2) ||
                 (angle1 <= 3 || dis1 * sin(angle1 / 180. * 3.1415926) < 3.6 * units::cm) && dis1 < 50 * units::cm) &&
                dis > 0.2 * units::cm) {  // in case of good direction
                flag_forward = true;
            }
            else if ((angle_1 < 5 || angle_2 < 5) && (angle_1 + angle_2) < 15 && dis > 0.2 * units::cm &&
                     (angle < 60) && (angle < 45 || angle1 <= 5)) {
                flag_forward = true;
            }
        }

        if (flag_forward) {
            old_wcp = new_wcp;

            if (dis > 3 * units::cm) {
                if (flag_para) {
                    dir = dir * old_dis + dir1 +
                          orig_dir * 15 * units::cm;  // if parallel, taking into account original direction ...
                }
                else {
                    dir = dir * old_dis + dir1;
                }
                dir = dir.norm();
                old_dis = dis;  //(old_dis*old_dis+dis*dis)/(old_dis + dis);
            }
        }
        else {
            //  failure & update direction
            flag_continue = false;

            test_point.set(old_wcp.x(), old_wcp.y(), old_wcp.z());

            geo_point_t dir4;
            double eff_dis;
            if (flag_para) {
                dir4 = vhough_transform(test_point, 100 * units::cm);
                eff_dis = 5 * units::cm;
            }
            else {
                dir4 = vhough_transform(test_point, 30 * units::cm);
                eff_dis = 15 * units::cm;
            }
            dir4 = dir4.norm();
            if (dir4.angle(dir) > 3.1415926 / 2.) dir4 = dir4 * -1;

            if (flag_para) {
                dir = dir * old_dis + dir4 * eff_dis + orig_dir * 15 * units::cm;
                dir = dir.norm();
                old_dis = eff_dis;
            }
            else {
                //	non-parallel case
                if (dir4.angle(dir) < 25 / 180. * 3.1415926) {
                    dir = dir * old_dis + dir4 * eff_dis;
                    dir = dir.norm();
                    old_dis = eff_dis;
                }
            }

            // start jump gaps
            for (int i = 0; i != allowed_nstep * 5; i++) {
                test_point.set(old_wcp.x() + dir.x() * step * (1 + 1. / 5. * i), old_wcp.y() + dir.y() * step * (1 + 1. / 5. * i),
                               old_wcp.z() + dir.z() * step * (1 + 1. / 5. * i));
                new_wcp = get_closest_point_blob(test_point).first;
                double dis2 = sqrt(pow(new_wcp.x() - test_point.x(), 2) + pow(new_wcp.y() - test_point.y(), 2) +
                                   pow(new_wcp.z() - test_point.z(), 2));
                dir1.set(new_wcp.x() - old_wcp.x(), new_wcp.y() - old_wcp.y(), new_wcp.z() - old_wcp.z());
                dis = dir1.magnitude();
                angle = dir1.angle(dir) / 3.1415926 * 180.;

                dir2.set(new_wcp.x() - orig_point.x(), new_wcp.y() - orig_point.y(), new_wcp.z() - orig_point.z());
                dis1 = dir2.magnitude();
                angle1 = dir2.angle(orig_dir) / 3.1415926 * 180.;

                dir3.set(old_wcp.x() - orig_point.x(), old_wcp.y() - orig_point.y(), old_wcp.z() - orig_point.z());

                flag_para = false;
                double angle_1 = fabs(dir1.angle(drift_dir_abs) - 3.1415926 / 2.) * 180. / 3.1415926;
                double angle_2 = fabs(dir.angle(drift_dir_abs) - 3.1415926 / 2.) / 3.1415926 * 180.;
                double angle_3 = fabs(dir2.angle(drift_dir_abs) - 3.1415926 / 2.) / 3.1415926 * 180.;
                double angle_4 = fabs(dir3.angle(drift_dir_abs) - 3.1415926 / 2.) / 3.1415926 * 180.;

                if (angle_1 < 7.5 && angle_2 < 7.5 || angle_3 < 5 && angle_4 < 5 && (angle_1 < 12.5 && angle_2 < 12.5))
                    flag_para = true;

                flag_forward = false;
                if (dis2 < 0.75 * step / 5. && dis > 0.2 * units::cm) flag_forward = true;

                if (flag_para) {
                    if (dis > step * 0.8 && (angle < 45 || angle1 <= 5.5) && (angle < 60)) flag_forward = true;
                }
                else {
                    if (((angle < 20 && dis < 30 * units::cm || dis * sin(angle / 180. * 3.1415926) < 1.2 * units::cm ||
                          angle < 15 && dis < 45 * units::cm || angle < 10 ||
                          (angle <= 28 && angle_1 < 2 && dis < 10 * units::cm) || (angle <= 28 && angle1 <= 2)) ||
                         (angle1 <= 3 || dis1 * sin(angle1 / 180. * 3.1415926) < 6.0 * units::cm) &&
                             dis1 < 100 * units::cm) &&
                        dis > step * 0.8 && (angle < 30)) {
                        flag_forward = true;
                    }
                    else if ((angle_1 < 5 || angle_2 < 5) && (angle_1 + angle_2) < 15 && dis > step * 0.8 &&
                             (angle < 60) && (angle < 45 || angle1 <= 5)) {
                        flag_forward = true;
                    }
                }

                if (flag_forward) {
                    old_wcp = new_wcp;

                    if (dis > 3 * units::cm) {
                        if (flag_para) {
                            dir = dir * old_dis + dir1 + orig_dir * 15 * units::cm;
                        }
                        else {
                            dir = dir * old_dis + dir1;
                        }
                        dir = dir.norm();
                        old_dis = (old_dis * old_dis + dis * dis) / (old_dis + dis);
                        if (old_dis > 15 * units::cm) old_dis = 15 * units::cm;
                    }

                    flag_continue = true;
                    break;
                }
            }
        }
    }

    return old_wcp;
}

// This function works with raw points internally, different from most of the functions ...
void Cluster::adjust_wcpoints_parallel(size_t& start_idx, size_t& end_idx) const
{
    const auto& winds = wire_indices();

    geo_point_t start_p = point3d_raw(start_idx);
    geo_point_t end_p = point3d_raw(end_idx);

    WirePlaneId start_wpid = wire_plane_id(start_idx);
    WirePlaneId end_wpid = wire_plane_id(end_idx);

    double low_x = start_p.x() - 1 * units::cm;
    if (end_p.x() - 1 * units::cm < low_x) low_x = end_p.x() - 1 * units::cm;
    double high_x = start_p.x() + 1 * units::cm;
    if (end_p.x() + 1 * units::cm > high_x) high_x = end_p.x() + 1 * units::cm;


    // Create map to track lowest wire indices for each wire plane ID
    std::map<WirePlaneId, std::array<size_t, 3>> map_wpid_low_indices;
    std::map<WirePlaneId, std::array<size_t, 3>> map_wpid_high_indices;

    // Initialize all elements in the arrays
    map_wpid_low_indices[start_wpid] = {start_idx, start_idx, start_idx};
    map_wpid_high_indices[start_wpid] = {start_idx, start_idx, start_idx};
    if (end_wpid != start_wpid){
        map_wpid_low_indices[end_wpid] = {end_idx,end_idx,end_idx};
        map_wpid_high_indices[end_wpid] = {end_idx,end_idx,end_idx};
    }

    

    // assumes u, v, w, need to expand to includ wpid ???
    for (int pt_idx = 0; pt_idx != npoints(); pt_idx++) {
        geo_point_t current = point3d_raw(pt_idx);
        WirePlaneId wpid = wire_plane_id(pt_idx);
        // WirePlaneId wpid = start_wpid;

        if (pt_idx % 1000 == 0)
        // std::cout << "Test: " << pt_idx << " " << wpid << npoints() << std::endl;

        if (current.x() > high_x || current.x() < low_x) continue;

        if (map_wpid_low_indices.find(wpid) == map_wpid_low_indices.end()) {
            for (size_t pind = 0; pind != 3; ++pind) {
                map_wpid_low_indices[wpid][pind] = pt_idx;
            }
        }else {
            for (size_t pind = 0; pind != 3; ++pind) {
                if (winds[pind][pt_idx] < winds[pind][map_wpid_low_indices[wpid][pind]]) {
                    map_wpid_low_indices[wpid][pind] = pt_idx;
                }
            }
        }
        if(map_wpid_high_indices.find(wpid) == map_wpid_high_indices.end()) {
            for (size_t pind = 0; pind != 3; ++pind) {
                map_wpid_high_indices[wpid][pind] = pt_idx;
            }
        }else {
            for (size_t pind = 0; pind != 3; ++pind) {
                if (winds[pind][pt_idx] > winds[pind][map_wpid_high_indices[wpid][pind]]) {
                    map_wpid_high_indices[wpid][pind] = pt_idx;
                }
            }
        }  
    }

    bool flags[3] = {true, true, true};
    {
        // Calculate the size of the range for each wire plane across all WPIDs
        int index_diff_sum[3] = {0, 0, 0};
        // Find minimum and maximum indices for each plane across all WPIDs
        for (auto it = map_wpid_low_indices.begin(); it != map_wpid_low_indices.end(); ++it) {
            const WirePlaneId& wpid = it->first;
            const auto& low_indices = it->second;
            const auto& high_indices = map_wpid_high_indices[wpid];
            
            for (size_t pind = 0; pind < 3; ++pind) {
                index_diff_sum[pind] += winds[pind][high_indices[pind]] - winds[pind][low_indices[pind]];
            }
        }

        // Create pairs of (index_difference, plane_index) for sorting
        std::vector<std::pair<int, int>> plane_diffs;
        for (int i = 0; i < 3; ++i) {
            plane_diffs.push_back({index_diff_sum[i], i});
        }
        // Sort by index difference (ascending)
        std::sort(plane_diffs.begin(), plane_diffs.end());
        // Set flag to false for the plane with smallest difference
        // (keeping the two planes with largest differences)
        flags[plane_diffs[0].second] = false;
    }
    

    std::vector<size_t> indices, temp_indices;
    std::set<size_t> indices_set;
    geo_point_t test_p;

    for (size_t pind = 0; pind != 3; ++pind) {
        for (auto it = map_wpid_low_indices.begin(); it != map_wpid_low_indices.end(); ++it) {
            const WirePlaneId& wpid = it->first;
            const auto& low_idxes = it->second;
            const auto& high_idxes = map_wpid_high_indices[wpid];
            if (flags[pind]) {
                // raw data points ... 
                geo_point_t low_p = point3d_raw(low_idxes[pind]);
                geo_point_t high_p = point3d_raw(high_idxes[pind]);
                std::vector<geo_point_t> test_points = {low_p, high_p};
                for (const auto& test_point : test_points) {
                    temp_indices = get_closest_2d_index(test_point, 0.5 * units::cm, wpid.apa(), wpid.face(), pind);
                    std::copy(temp_indices.begin(), temp_indices.end(), inserter(indices_set, indices_set.begin()));
                }
            }
        }
        {
            auto wpid = start_wpid;
            if (flags[pind]) {
                auto test_point = start_p;                
                temp_indices = get_closest_2d_index(test_point, 0.5 * units::cm, wpid.apa(), wpid.face(), pind);
                std::copy(temp_indices.begin(), temp_indices.end(), inserter(indices_set, indices_set.begin()));
            }
        }
        {
            auto wpid = end_wpid;
            if (flags[pind]) {
                auto test_point = end_p;
                temp_indices = get_closest_2d_index(test_point, 0.5 * units::cm, wpid.apa(), wpid.face(), pind);
                std::copy(temp_indices.begin(), temp_indices.end(), inserter(indices_set, indices_set.begin()));
            }
        }
    }

    std::copy(indices_set.begin(), indices_set.end(), std::back_inserter(indices));

    size_t new_start_idx = start_idx;
    size_t new_end_idx = end_idx;

    //  std::cout << start_p.index << " " << end_p.index << std::endl;
    double sum_value = 0;
    for (size_t i = 0; i != indices.size(); i++) {
        //  std::cout << indices.at(i) << std::endl;
        for (size_t j = i + 1; j != indices.size(); j++) {
            // double value = pow(winds[0][indices.at(i)] - winds[0][indices.at(j)], 2) +
            //                pow(winds[1][indices.at(i)] - winds[1][indices.at(j)], 2) +
            //                pow(winds[2][indices.at(i)] - winds[2][indices.at(j)], 2);
            double value = pow(point3d_raw(indices.at(i)).x() - point3d_raw(indices.at(j)).x(), 2) +
                           pow(point3d_raw(indices.at(i)).y() - point3d_raw(indices.at(j)).y(), 2) +
                           pow(point3d_raw(indices.at(i)).z() - point3d_raw(indices.at(j)).z(), 2);

            if (value > sum_value) {
                // old_dis = dis;
                if (point3d(indices.at(i)).y() > point3d(indices.at(j)).y()) {
                    new_start_idx = indices.at(i);
                    new_end_idx = indices.at(j);
                }
                else {
                    new_start_idx = indices.at(j);
                    new_end_idx = indices.at(i);
                }
                geo_point_t new_start_p = point3d_raw(new_start_idx);
                geo_point_t new_end_p = point3d_raw(new_end_idx);

                if (sqrt(pow(new_start_p.x() - start_p.x(), 2) + pow(new_start_p.y() - start_p.y(), 2) +
                         pow(new_start_p.z() - start_p.z(), 2)) < 30 * units::cm &&
                    sqrt(pow(new_end_p.x() - end_p.x(), 2) + pow(new_end_p.y() - end_p.y(), 2) +
                         pow(new_end_p.z() - end_p.z(), 2)) < 30 * units::cm) {
                    start_idx = new_start_idx;
                    start_p = new_start_p;
                    end_idx = new_end_idx;
                    end_p = new_end_p;
                    sum_value = value;
                }
            }
        }
    }


}

const Cluster::sv2d_t& Cluster::sv2d(const int apa, const int face, const size_t plane) const
{
    // if (wpid.layer()!=kAllLayers) {
    //     raise<RuntimeError>("Cluster::sv2d() wpid.layer() {} != kAllLayers");
    // }
    const WirePlaneId wpid(kAllLayers, face, apa);
    const Tree::Scope scope = {"3d", {m_scope2ds_prefix[plane]+"_x", m_scope2ds_prefix[plane]+"_y"}, 0, wpid.name()};
    return m_node->value.scoped_view(scope,
        [&](const Points::node_t& node) {
            const auto& lpcs = node.value.local_pcs();
            const auto& it = lpcs.find("scalar");
            if (it == lpcs.end()) {
                return false;
            }
            const auto& pc = it->second;
            const auto& wpida = pc.get("wpid");
            const auto wpidv = wpida->elements<int>();
            if (wpidv[0] == wpid.ident()) {
                return true;
            }
            // std::cerr << "Cluster::sv2d() wpid mismatch: " << wpidv[0] << " != " << wpid.ident() << std::endl;
            return false;
        }
    );
}

const Cluster::kd2d_t& Cluster::kd2d(const int apa, const int face, const size_t plane) const
{
    const auto& sv = sv2d(apa, face, plane);
    return sv.kd();
}

// this point p needs to be raw point, since this is 2D PC ...
std::vector<size_t> Cluster::get_closest_2d_index(const geo_point_t& p, const double search_radius, const int apa, const int face, const int plane) const {

    auto angles = grouping()->wire_angles(apa,face);
    double angle_uvw[3];
    angle_uvw[0] = std::get<0>(angles);
    angle_uvw[1] = std::get<1>(angles);
    angle_uvw[2] = std::get<2>(angles);
    double x = p.x();
    double y = cos(angle_uvw[plane]) * p.z() - sin(angle_uvw[plane]) * p.y();
    std::vector<float_t> query_pt = {x, y};
    const auto& skd = kd2d(apa, face, plane);
    auto ret_matches = skd.radius(search_radius * search_radius, query_pt);

    // local indices ...
    std::vector<size_t> ret_index(ret_matches.size());
    // 2d scoped view ...
    const auto& sv2 = sv2d(apa, face, plane);
    // 3d scoped view
    const auto& sv3 = sv3d();

    const auto error_index = std::numeric_limits<size_t>::max();

    // use 2D local idx --> global-->idx --> 3D local index
    for (size_t i = 0; i != ret_matches.size(); i++)
    {
        size_t global_index = sv2.local_to_global(ret_matches.at(i).first);
        ret_index.at(i) = sv3.global_to_local(global_index);
        if (global_index == error_index || ret_index.at(i) == error_index) {
            throw std::runtime_error("Failed to convert from local to global index");
        }
        
        // std::cout << "Test: " << ret_index.at(i) << " " << global_index << " " << ret_index.at(i) << std::endl;
        // ret_index.at(i) = ret_matches.at(i).first;
    }

    return ret_index;
}

std::vector<const Blob*> Cluster::is_connected(const Cluster& c, const int offset) const
{
    auto& time_blob_map1 = c.time_blob_map();
    auto& time_blob_map2 = time_blob_map();
    std::vector<const Blob*> ret;

    for (auto it = time_blob_map1.begin(); it != time_blob_map1.end(); it++){
        int apa = it->first;
        if (time_blob_map2.find(apa) == time_blob_map2.end()) continue; // if the second one does not contain it ...
        for (auto it1 = it->second.begin(); it1 != it->second.end(); it1++){
            int face = it1->first; // face
            if (time_blob_map2.at(apa).find(face) == time_blob_map2.at(apa).end()) continue;

            for (const auto& [bad_start, badblobs] : time_blob_map1.at(apa).at(face)) {
                for (const auto* badblob : badblobs) {
                    auto bad_end = badblob->slice_index_max();  // not inclusive
                    for (const auto& [good_start, goodblobs] : time_blob_map2.at(apa).at(face)) {
                        for (const auto* goodblob : goodblobs) {
                            auto good_end = goodblob->slice_index_max();  // not inclusive
                            if (good_end <= bad_start || good_start >= bad_end) {  
                                continue;
                            }
                            if (goodblob->overlap_fast(*badblob, offset)) {
                                ret.push_back(goodblob);
                            }
                        }
        
                    }
                }
            }
        }
    }
    
    return ret;
}


std::pair<geo_point_t, double> Cluster::get_closest_point_along_vec(geo_point_t& p_test1, geo_point_t dir,
                                                                    double test_dis, double dis_step, double angle_cut,
                                                                    double dis_cut) const
{
    geo_point_t p_test;

    double min_dis = 1e9;
    double min_dis1 = 1e9;
    geo_point_t min_point = p_test1;

    for (int i = 0; i != int(test_dis / dis_step) + 1; i++) {
        p_test.set(p_test1.x() + dir.x() * i * dis_step, p_test1.y() + dir.y() * i * dis_step,
                   p_test1.z() + dir.z() * i * dis_step);

        auto pts = get_closest_point_blob(p_test);

        double dis = sqrt(pow(p_test.x() - pts.first.x(), 2) + pow(p_test.y() - pts.first.y(), 2) +
                          pow(p_test.z() - pts.first.z(), 2));
        double dis1 = sqrt(pow(p_test1.x() - pts.first.x(), 2) + pow(p_test1.y() - pts.first.y(), 2) +
                           pow(p_test1.z() - pts.first.z(), 2));

        if (dis < std::min(dis1 * tan(angle_cut / 180. * 3.1415926), dis_cut)) {
            if (dis < min_dis) {
                min_dis = dis;
                min_point = pts.first;
                min_dis1 = dis1;
            }
            if (dis < 3 * units::cm) return std::make_pair(pts.first, dis1);
        }
    }

    return std::make_pair(min_point, min_dis1);
}

const Cluster::sv3d_t& Cluster::sv3d() const {
    // Memoized: see m_sv3d_memo in the header.  When the validity flag has
    // dropped (node insert), scoped_view() re-syncs the same view object and
    // restores the flag; node removal resets the memo via on_remove().
    if (m_sv3d_memo && m_sv3d_valid && *m_sv3d_valid) {
        return *m_sv3d_memo;
    }
    const auto& view = sv();  //  m_node->value.scoped_view(m_default_scope);
    m_sv3d_memo = &view;
    m_sv3d_valid = m_node->value.scoped_indices_valid(m_default_scope);
    return view;
}
const Cluster::kd3d_t& Cluster::kd3d() const { return sv3d().kd(); }
const Cluster::kd3d_t& Cluster::kd() const { return kd3d(); }
geo_point_t Cluster::point3d(size_t point_index) const { return kd3d().point3d(point_index); }


const Cluster::sv3d_t& Cluster::sv3d_raw() const {
    return sv(m_scope_3d_raw);
    // return m_node->value.scoped_view(m_scope_3d_raw);
}
const Cluster::kd3d_t& Cluster::kd3d_raw() const { return sv3d_raw().kd(); }
geo_point_t Cluster::point3d_raw(size_t point_index) const { return kd3d_raw().point3d(point_index); }

const Cluster::points_type& Cluster::points() const { return kd3d().points(); }
const Cluster::points_type& Cluster::points_raw() const { return kd3d_raw().points(); }


WirePlaneId Cluster::wire_plane_id(size_t point_index) const {  
    auto& wpids = cache().point_wpids;
    if (wpids.empty()) {
        wpids = points_property<int>("wpid");
    }
    return WirePlaneId(wpids[point_index]);
}

std::vector<int> Cluster::segment_ids() const {
    auto& seg_ids = cache().point_segment_ids;
    if (seg_ids.empty()) {
        auto& lpcs = const_cast<Cluster*>(this)->local_pcs();
        auto it = lpcs.find("3d");
        if (it != lpcs.end()) {
            auto arr = it->second.get("point_segment_id");
            if (arr) {
                auto span = arr->elements<int>();
                seg_ids.assign(span.begin(), span.end());
            }
        }
        if (seg_ids.empty()) {
            seg_ids.resize(npoints(), -1);
        }
    }
    return seg_ids;
}

std::vector<int> Cluster::shower_flags() const {
    auto& flags = cache().point_shower_flags;
    if (flags.empty()) {
        auto& lpcs = const_cast<Cluster*>(this)->local_pcs();
        auto it = lpcs.find("3d");
        if (it != lpcs.end()) {
            auto arr = it->second.get("point_flag_shower");
            if (arr) {
                auto span = arr->elements<int>();
                flags.assign(span.begin(), span.end());
            }
        }
        if (flags.empty()) {
            flags.resize(npoints(), 0);
        }
    }
    return flags;
}

int Cluster::segment_id(size_t point_index) const {
    const auto& seg_ids = segment_ids();
    if (point_index < seg_ids.size()) {
        return seg_ids[point_index];
    }
    return -1;
}

int Cluster::shower_flag(size_t point_index) const {
    const auto& flags = shower_flags();
    if (point_index < flags.size()) {
        return flags[point_index];
    }
    return 0;
}

int Cluster::wire_index(size_t point_index, int plane) const {
    auto& cache_ref = cache();
    
    switch(plane) {
        case 0: {
            if (cache_ref.point_u_wire_indices.empty()) {
                cache_ref.point_u_wire_indices = points_property<int>("uwire_index");
            }
            return cache_ref.point_u_wire_indices[point_index];
        }
        case 1: {
            if (cache_ref.point_v_wire_indices.empty()) {
                cache_ref.point_v_wire_indices = points_property<int>("vwire_index");
            }
            return cache_ref.point_v_wire_indices[point_index];
        }
        case 2: {
            if (cache_ref.point_w_wire_indices.empty()) {
                cache_ref.point_w_wire_indices = points_property<int>("wwire_index");
            }
            return cache_ref.point_w_wire_indices[point_index];
        }
        default: 
            raise<ValueError>("Invalid plane index: %d (must be 0, 1, or 2)", plane);
    }
    std::terminate(); // this is here mostly to quell compiler warnings about not returning a value.
}

double Cluster::charge_value(size_t point_index, int plane) const {
    auto& cache_ref = cache();

    switch(plane) {
        case 0: {
            if (cache_ref.point_u_charges.empty()) {
                cache_ref.point_u_charges = points_property<double>("ucharge_val");
                if (cache_ref.point_u_charges.empty()) {
                    raise<ValueError>("'ucharge_val' missing from 3d point cloud — add '.*charge_val' to BlobSampler extra config");
                }
            }
            return cache_ref.point_u_charges[point_index];
        }
        case 1: {
            if (cache_ref.point_v_charges.empty()) {
                cache_ref.point_v_charges = points_property<double>("vcharge_val");
                if (cache_ref.point_v_charges.empty()) {
                    raise<ValueError>("'vcharge_val' missing from 3d point cloud — add '.*charge_val' to BlobSampler extra config");
                }
            }
            return cache_ref.point_v_charges[point_index];
        }
        case 2: {
            if (cache_ref.point_w_charges.empty()) {
                cache_ref.point_w_charges = points_property<double>("wcharge_val");
                if (cache_ref.point_w_charges.empty()) {
                    raise<ValueError>("'wcharge_val' missing from 3d point cloud — add '.*charge_val' to BlobSampler extra config");
                }
            }
            return cache_ref.point_w_charges[point_index];
        }
        default:
            raise<ValueError>("Invalid plane index: %d (must be 0, 1, or 2)", plane);
    }
    std::terminate(); // this is here mostly to quell compiler warnings about not returning a value.
}

double Cluster::charge_uncertainty(size_t point_index, int plane) const {
    auto& cache_ref = cache();

    switch(plane) {
        case 0: {
            if (cache_ref.point_u_charge_uncs.empty()) {
                cache_ref.point_u_charge_uncs = points_property<double>("ucharge_unc");
                if (cache_ref.point_u_charge_uncs.empty()) {
                    raise<ValueError>("'ucharge_unc' missing from 3d point cloud — add '.*charge_unc' to BlobSampler extra config");
                }
            }
            return cache_ref.point_u_charge_uncs[point_index];
        }
        case 1: {
            if (cache_ref.point_v_charge_uncs.empty()) {
                cache_ref.point_v_charge_uncs = points_property<double>("vcharge_unc");
                if (cache_ref.point_v_charge_uncs.empty()) {
                    raise<ValueError>("'vcharge_unc' missing from 3d point cloud — add '.*charge_unc' to BlobSampler extra config");
                }
            }
            return cache_ref.point_v_charge_uncs[point_index];
        }
        case 2: {
            if (cache_ref.point_w_charge_uncs.empty()) {
                cache_ref.point_w_charge_uncs = points_property<double>("wcharge_unc");
                if (cache_ref.point_w_charge_uncs.empty()) {
                    raise<ValueError>("'wcharge_unc' missing from 3d point cloud — add '.*charge_unc' to BlobSampler extra config");
                }
            }
            return cache_ref.point_w_charge_uncs[point_index];
        }
        default:
            raise<ValueError>("Invalid plane index: %d (must be 0, 1, or 2)", plane);
    }
    std::terminate(); // this is here mostly to quell compiler warnings about not returning a value.
}

bool Cluster::is_wire_dead(size_t point_index, int plane, double dead_threshold) const {
    return charge_uncertainty(point_index, plane) > dead_threshold;
}

std::pair<bool, double> Cluster::calc_charge_wcp(
    size_t point_index,
    double charge_cut,
    bool disable_dead_mix_cell) const {
    
    const double dead_threshold = 1e10; // Same as PointTreeBuilding
    
    double charge = 0;
    int ncharge = 0;
    
    // Get exact charges for u,v,w wires using cached data
    double charge_u = charge_value(point_index, 0);
    double charge_v = charge_value(point_index, 1);
    double charge_w = charge_value(point_index, 2);
    
   
    
    // int wire_index_u = wire_index(point_index, 0);
    // int wire_index_v = wire_index(point_index, 1);
    // int wire_index_w = wire_index(point_index, 2);

    bool flag_charge_u = false;
    bool flag_charge_v = false;
    bool flag_charge_w = false;

    // Initial flag setting based on charge threshold
    if (charge_u > charge_cut) flag_charge_u = true;
    if (charge_v > charge_cut) flag_charge_v = true;
    if (charge_w > charge_cut) flag_charge_w = true;
    
        // std::cout << "Charge values: " << wire_index_u << " " << wire_index_v << " " << wire_index_w << " " << charge_u << ", " << charge_v << ", " << charge_w << " " << is_dead_u << " " << is_dead_v << " " << is_dead_w << " " << flag_charge_u << " " << flag_charge_v << " " << flag_charge_w << std::endl;

    if (disable_dead_mix_cell) {
        // Add all charges first
        charge += charge_u * charge_u; ncharge++;
        charge += charge_v * charge_v; ncharge++;
        charge += charge_w * charge_w; ncharge++;

         // Check for dead wires
        bool is_dead_u = is_wire_dead(point_index, 0, dead_threshold);
        bool is_dead_v = is_wire_dead(point_index, 1, dead_threshold);
        bool is_dead_w = is_wire_dead(point_index, 2, dead_threshold);
        
        // Deal with bad planes - subtract dead wire contributions
        if (is_dead_u) {
            flag_charge_u = true;
            charge -= charge_u * charge_u; ncharge--;
        }
        if (is_dead_v) {
            flag_charge_v = true;
            charge -= charge_v * charge_v; ncharge--;
        }
        if (is_dead_w) {
            flag_charge_w = true;
            charge -= charge_w * charge_w; ncharge--;
        }
    } else {
        // Only use non-zero charges
        if (charge_u == 0) flag_charge_u = true;
        if (charge_v == 0) flag_charge_v = true;
        if (charge_w == 0) flag_charge_w = true;

        if (charge_u != 0) {
            charge += charge_u * charge_u; ncharge++;
        }
        if (charge_v != 0) {
            charge += charge_v * charge_v; ncharge++;
        }
        if (charge_w != 0) {
            charge += charge_w * charge_w; ncharge++;
        }
    }
    
    // Require more than one plane to be good 
    if (ncharge > 1) {
        charge = sqrt(charge / ncharge);
    } else {
        charge = 0;
    }
    
    return std::make_pair(flag_charge_u && flag_charge_v && flag_charge_w, charge);
}




int Cluster::npoints() const
{
    auto& n = cache().npoints;
    if (!n) {
        const auto& sv = sv3d();
        n = sv.npoints();
    }
    return n;
}



// size_t Cluster::nbpoints() const
// {
//     size_t ret = 0;
//     for (const auto* blob : children()) {
//         ret += blob->nbpoints();
//     }
//     return ret;
// }

const Cluster::wire_indices_t& Cluster::wire_indices() const
{
    const auto& sv = m_node->value.scoped_view<int_t>(m_scope_wire_index);
    const auto& skd = sv.kd();
    const auto& points = skd.points();
    LogDebug("points size: " << points.size() << " points[0] size: " << points[0].size());
    return points;
}

int Cluster::nnearby(const geo_point_t& point, double radius) const
{
    auto res = kd_radius(radius, point);
    return res.size();
}

std::pair<int, int> Cluster::ndipole(const geo_point_t& point, const geo_point_t& dir, const double dis) const
{
    const auto& points = this->points();
    const size_t npoints = points[0].size();

    int num_p1 = 0;
    int num_p2 = 0;

    for (size_t ind = 0; ind < npoints; ++ind) {
        geo_point_t dir1(points[0][ind] - point.x(), points[1][ind] - point.y(), points[2][ind] - point.z());
        if (dis > 0 && dir1.magnitude() > dis) continue;
        if (dir1.dot(dir) >= 0) {
            ++num_p1;
        }
        else {
            ++num_p2;
        }
    }

    return std::make_pair(num_p1, num_p2);
}


Cluster::kd_results_t Cluster::kd_knn(int nn, const geo_point_t& query_point) const
{
    const auto& skd = kd3d();
    return skd.knn(nn, query_point);
}

Cluster::kd_results_t Cluster::kd_radius(double radius, const geo_point_t& query_point) const
{
    const auto& skd = kd3d();
    return skd.radius(radius * radius, query_point);
}

std::vector<geo_point_t> Cluster::kd_points(const Cluster::kd_results_t& res)
{
    return const_cast<const Cluster*>(this)->kd_points(res);
}
std::vector<geo_point_t> Cluster::kd_points(const Cluster::kd_results_t& res) const
{
    std::vector<geo_point_t> ret;
    const auto& points = this->points();
    for (const auto& [point_index, _] : res) {
        ret.emplace_back(points[0][point_index], points[1][point_index], points[2][point_index]);
    }
    return ret;
}

// std::vector<geo_point_t> Cluster::kd_points_raw(const Cluster::kd_results_t& res)
// {
//     return const_cast<const Cluster*>(this)->kd_points_raw(res);
// }
// std::vector<geo_point_t> Cluster::kd_points_raw(const Cluster::kd_results_t& res) const
// {
//     std::vector<geo_point_t> ret;
//     const auto& points = this->points_raw();
//     for (const auto& [point_index, _] : res) {
//         ret.emplace_back(points[0][point_index], points[1][point_index], points[2][point_index]);
//     }
//     return ret;
// }

// can't const_cast a vector.
template <typename T>
std::vector<T*> mutify(const std::vector<const T*>& c)
{
    size_t n = c.size();
    std::vector<T*> ret(n);
    for (size_t ind = 0; ind < n; ++ind) {
        ret[ind] = const_cast<T*>(c[ind]);
    }
    return ret;
}

std::vector<Blob*> Cluster::kd_blobs() { return mutify(const_cast<const Cluster*>(this)->kd_blobs()); }
std::vector<const Blob*> Cluster::kd_blobs() const
{
    std::vector<const Blob*> ret;
    const auto& sv = sv3d();
    for (const auto* node : sv.nodes()) {
        ret.push_back(node->value.facade<Blob>());
    }
    return ret;
}



Blob* Cluster::blob_with_point(size_t point_index)
{
    return const_cast<Blob*>(const_cast<const Cluster*>(this)->blob_with_point(point_index));
}

const Blob* Cluster::blob_with_point(size_t point_index) const
{
    const auto& sv = sv3d();
    const auto* node = sv.node_with_point(point_index);
    return node->value.facade<Blob>();
}

std::vector<Blob*> Cluster::blobs_with_points(const kd_results_t& res)
{
    return mutify(const_cast<const Cluster*>(this)->blobs_with_points(res));
}
std::vector<const Blob*> Cluster::blobs_with_points(const kd_results_t& res) const
{
    const size_t npts = res.size();
    std::vector<const Blob*> ret(npts);
    const auto& sv = sv3d();

    for (size_t ind = 0; ind < npts; ++ind) {
        const size_t point_index = res[ind].first;
        const auto* node = sv.node_with_point(point_index);
        ret[ind] = node->value.facade<Blob>();
    }
    return ret;
}

Cluster::const_blob_point_map_t Cluster::get_closest_blob(const geo_point_t& point, double radius) const
{
    struct Best {
        size_t point_index;
        double metric;
    };
    std::unordered_map<size_t, Best> best_blob_point;

    const auto& kd = kd3d();
    auto results = kd.radius(radius * radius, point);
    for (const auto& [point_index, metric] : results) {
        const size_t major_index = kd.major_index(point_index);
        auto it = best_blob_point.find(major_index);
        if (it == best_blob_point.end()) {  // first time seen
            best_blob_point[major_index] = {point_index, metric};
            continue;
        }
        if (metric < it->second.metric) {
            it->second.point_index = point_index;
            it->second.metric = metric;
        }
    }
    const_blob_point_map_t ret;
    for (const auto& [mi, bb] : best_blob_point) {
        ret[blob_with_point(bb.point_index)] = point3d(bb.point_index);
    }
    return ret;
}

Cluster::const_blob_point_map_t Cluster::get_closest_blob(const geo_point_t& point, int N) const
{
    struct Best {
        size_t point_index;
        double metric;
    };
    std::unordered_map<size_t, Best> best_blob_point;

    const auto& kd = kd3d();
    auto results = kd.knn(N, point);
    for (const auto& [point_index, metric] : results) {
        const size_t major_index = kd.major_index(point_index);
        auto it = best_blob_point.find(major_index);
        if (it == best_blob_point.end()) {  // first time seen
            best_blob_point[major_index] = {point_index, metric};
            continue;
        }
        if (metric < it->second.metric) {
            it->second.point_index = point_index;
            it->second.metric = metric;
        }
    }

    const_blob_point_map_t ret;
    for (const auto& [mi, bb] : best_blob_point) {
        ret[blob_with_point(bb.point_index)] = point3d(bb.point_index);
    }
    return ret;
}

std::pair<geo_point_t, const Blob*> Cluster::get_closest_point_blob(const geo_point_t& point) const
{
    // Hot path (Find_Closest_Points convergence loops): resolve the scoped
    // view once and use the allocation-free single-NN query.
    const auto& skd = kd3d();
    size_t point_index = 0;
    double metric = 0;
    if (!skd.knn1(point, point_index, metric)) {
        return std::make_pair(geo_point_t(), nullptr);
    }
    return std::make_pair(skd.point3d(point_index), blob_with_point(point_index));
}

std::pair<size_t, geo_point_t> Cluster::get_closest_wcpoint(const geo_point_t& point) const
{
    const auto& skd = kd3d();
    size_t point_index = 0;
    double metric = 0;
    if (!skd.knn1(point, point_index, metric)) {
        return std::make_pair(-1, nullptr);
    }
    return std::make_pair(point_index, skd.point3d(point_index));
}

size_t Cluster::get_closest_point_index(const geo_point_t& point) const
{
    size_t point_index = 0;
    double metric = 0;
    if (!kd3d().knn1(point, point_index, metric)) {
        raise<ValueError>("no points in cluster");
    }
    return point_index;
}

double Cluster::get_closest_dis(const geo_point_t& point) const
{
    size_t point_index = 0;
    double metric = 0;
    if (!kd3d().knn1(point, point_index, metric)) {
        raise<ValueError>("no points in cluster");
    }
    return sqrt(metric);
}

std::tuple<int, int, double> Cluster::get_closest_points(const Cluster& other) const{

    double min_dis = 1e9;
    int p1_save = 0, p2_save = 0;

    // Sample points from this cluster at regular intervals 
    // Using ~20 sample points as initial probes
    int stride = std::max(1, (int)(npoints() / 20)); 

    for(int i = 0; i < npoints(); i += stride) {
        // Get initial point from this cluster
        geo_point_t p1 = point3d(i);
        
        // Get K nearest neighbors from other cluster using its kd-tree
        auto knn_results = other.kd3d().knn(5, p1); // Get 5 nearest candidates
        
        // Refine search around these neighbors
        for(const auto& [idx2, dist2] : knn_results) {
            if(sqrt(dist2) > min_dis) continue; // Skip if already farther than best found

            int curr_idx1 = i;
            geo_point_t p2 = other.point3d(idx2);
            int curr_idx2 = idx2;
            // Local refinement by alternating closest point lookups
            // This is similar to the original algorithm's refinement
            // but starts from better initial positions
            int prev_idx1 = -1, prev_idx2 = -1;
            const int max_iterations = 3; // Limit refinement iterations
            int iter = 0;

            while(iter++ < max_iterations && 
                  (curr_idx1 != prev_idx1 || curr_idx2 != prev_idx2)) {
                prev_idx1 = curr_idx1;
                prev_idx2 = curr_idx2;

                // Alternating closest point refinement
                curr_idx2 = other.get_closest_point_index(p1);
                p2 = other.point3d(curr_idx2);
                curr_idx1 = get_closest_point_index(p2);
                p1 = point3d(curr_idx1);

                double dis = sqrt(pow(p1.x()-p2.x(),2) + 
                                pow(p1.y()-p2.y(),2) + 
                                pow(p1.z()-p2.z(),2));

                if(dis < min_dis) {
                    min_dis = dis;
                    p1_save = curr_idx1;
                    p2_save = curr_idx2;
                // Early termination if we find a very close pair
                    if(dis < 0.5*units::cm) { // Threshold can be adjusted
                        return std::make_tuple(p1_save, p2_save, min_dis);
                    }
                }
            }
        }
    }

    return std::make_tuple(p1_save, p2_save, min_dis);

    // int p1_index = 0;
    // int p2_index = 0;
    // geo_point_t p1 = point3d(p1_index);
    // geo_point_t p2 = other.point3d(p2_index);
    // int p1_save = 0;
    // int p2_save = 0;
    // double min_dis = 1e9;

    // int prev_index1 = -1;
    // int prev_index2 = -1;
    // while (p1_index != prev_index1 || p2_index != prev_index2) {
    //     prev_index1 = p1_index;
    //     prev_index2 = p2_index;
    //     p2_index = other.get_closest_point_index(p1);
    //     p2 = other.point3d(p2_index);
    //     p1_index = get_closest_point_index(p2);
    //     p1 = point3d(p1_index);
    // }
    // // std::cout << "get_closest_points: " << p1_index << " " << p2_index << std::endl;
    // double dis = sqrt(pow(p1.x() - p2.x(), 2) + pow(p1.y() - p2.y(), 2) + pow(p1.z() - p2.z(), 2));
    // if (dis < min_dis) {
    //     min_dis = dis;
    //     p1_save = p1_index;
    //     p2_save = p2_index;
    // }

    // prev_index1 = -1;
    // prev_index2 = -1;
    // p1_index = npoints() - 1;
    // p2_index = 0;
    // p1 = point3d(p1_index);
    // p2 = other.point3d(p2_index);
    // while (p1_index != prev_index1 || p2_index != prev_index2) {
    //     prev_index1 = p1_index;
    //     prev_index2 = p2_index;
    //     p2_index = other.get_closest_point_index(p1);
    //     p2 = other.point3d(p2_index);
    //     p1_index = get_closest_point_index(p2);
    //     p1 = point3d(p1_index);
    // }
    // // std::cout << "get_closest_points: " << p1_index << " " << p2_index << std::endl;
    // dis = sqrt(pow(p1.x() - p2.x(), 2) + pow(p1.y() - p2.y(), 2) + pow(p1.z() - p2.z(), 2));
    // if (dis < min_dis) {
    //     min_dis = dis;
    //     p1_save = p1_index;
    //     p2_save = p2_index;
    // }

    // prev_index1 = -1;
    // prev_index2 = -1;
    // p1_index = 0;
    // p2_index = other.npoints() - 1;
    // p1 = point3d(p1_index);
    // p2 = other.point3d(p2_index);
    // while (p1_index != prev_index1 || p2_index != prev_index2) {
    //     prev_index1 = p1_index;
    //     prev_index2 = p2_index;
    //     p2_index = other.get_closest_point_index(p1);
    //     p2 = other.point3d(p2_index);
    //     p1_index = get_closest_point_index(p2);
    //     p1 = point3d(p1_index);
    // }
    // // std::cout << "get_closest_points: " << p1_index << " " << p2_index << std::endl;
    // dis = sqrt(pow(p1.x() - p2.x(), 2) + pow(p1.y() - p2.y(), 2) + pow(p1.z() - p2.z(), 2));
    // if (dis < min_dis) {
    //     min_dis = dis;
    //     p1_save = p1_index;
    //     p2_save = p2_index;
    // }

    // prev_index1 = -1;
    // prev_index2 = -1;
    // p1_index = npoints() - 1;
    // p2_index = other.npoints() - 1;
    // p1 = point3d(p1_index);
    // p2 = other.point3d(p2_index);
    // while (p1_index != prev_index1 || p2_index != prev_index2) {
    //     prev_index1 = p1_index;
    //     prev_index2 = p2_index;
    //     p2_index = other.get_closest_point_index(p1);
    //     p2 = other.point3d(p2_index);
    //     p1_index = get_closest_point_index(p2);
    //     p1 = point3d(p1_index);
    // }
    // // std::cout << "get_closest_points: " << p1_index << " " << p2_index << std::endl;
    // dis = sqrt(pow(p1.x() - p2.x(), 2) + pow(p1.y() - p2.y(), 2) + pow(p1.z() - p2.z(), 2));
    // if (dis < min_dis) {
    //     min_dis = dis;
    //     p1_save = p1_index;
    //     p2_save = p2_index;
    // }

    // return std::make_tuple(p1_save, p2_save, min_dis);
}

geo_point_t Cluster::calc_ave_pos(const geo_point_t& origin, const double dis) const
{
    // average position
    geo_point_t ret(0, 0, 0);
    double charge = 0;

    auto blob_pts = get_closest_blob(origin, dis);
    for (auto [blob, _] : blob_pts) {
        double q = blob->charge();
        if (q == 0) q = 1;
        ret += blob->center_pos() * q;
        charge += q;
    }

    if (charge != 0) {
        ret = ret / charge;
    }

    return ret;
}

geo_point_t Cluster::calc_ave_pos(const geo_point_t& origin, int N) const
{
    // average position
    geo_point_t ret(0, 0, 0);
    double charge = 0;

    auto blob_pts = get_closest_blob(origin, N);
    for (auto [blob, _] : blob_pts) {
        double q = blob->charge(); 
        if (q == 0) q = 1;  // protection against zero charge
        ret += blob->center_pos() * q;
        charge += q;
    }

    if (charge != 0) {
        ret = ret / charge;
    }

    return ret;
}

geo_vector_t Cluster::calc_dir(const geo_point_t& p_test, const geo_point_t& p, double dis) const
{
    // Initialize direction vector
    geo_vector_t dir(0, 0, 0);
    
    // Get nearby blobs using existing interface
    auto blob_pts = get_closest_blob(p, dis);
    
    // Calculate weighted direction
    for (const auto& [blob, _] : blob_pts) {
        const geo_point_t point = blob->center_pos();
        const double q = blob->charge();
        
        // Calculate direction vector from p_test to point
        geo_vector_t dir1(point.x() - p_test.x(),
                         point.y() - p_test.y(), 
                         point.z() - p_test.z());
                         
        // Add weighted contribution
        dir += dir1 * q;
    }

    // Normalize if non-zero
    if (dir.magnitude() != 0) {
        dir = dir.norm();
    }
    
    return dir;
}


#include <boost/histogram.hpp>
#include <boost/histogram/algorithm/sum.hpp>
namespace bh = boost::histogram;
namespace bha = boost::histogram::algorithm;

// Example parameter calculating functions used by directional hough
// transforms.
static double theta_angle(const Vector& dir)
{
    const Vector Z(0, 0, 1);
    return acos(Z.dot(dir));
}
static double theta_cosine(const Vector& dir)
{
    const Vector Z(0, 0, 1);
    return Z.dot(dir);
}
static double phi_angle(const Vector& dir)
{
    const Vector X(1, 0, 0);
    const Vector Y(0, 1, 0);
    return atan2(Y.dot(dir), X.dot(dir));
}

std::pair<double, double> Cluster::hough_transform(const geo_point_t& origin, const double dis,
                                                   HoughParamSpace param_space,
                                                   std::shared_ptr<const Simple3DPointCloud> s3dpc,
                                                   const std::vector<size_t>& global_indices) const
{
    constexpr double pi = 3.141592653589793;

    using direction_parameter_function_f = std::function<double(const Vector& dir)>;

    // Parameter axis 1 is some measure of theta angle (angle or cosine)
    const int nbins1 = 180;
    // param_space == costh_phi
    direction_parameter_function_f theta_param = theta_cosine;
    double min1 = -1.0, max1 = 1.0;
    if (param_space == HoughParamSpace::theta_phi) {
        theta_param = theta_angle;
        min1 = 0;
        max1 = pi;
    }

    // Parameter axis 2 is only supported by phi angle
    const int nbins2 = 360;
    const double min2 = -pi;
    const double max2 = +pi;
    direction_parameter_function_f phi_param = phi_angle;

    // The Hough histogram is nbins1*nbins2 (= 64 800) bins but SPARSE: only the few
    // in-radius points are ever filled.  Building a dense grid cost a 64 800-double
    // zero-fill on construction plus an O(64 800) std::max_element scan per call (the top
    // clustering hotspot once the kd2d format cost was removed; see
    // clustering-timing-profile.md §3).  Instead, accumulate the weights sparsely keyed
    // by the inner-bin linear index and take the peak over only the touched bins.
    //
    // Bit-identical to the previous `boost::histogram + bh::indexed + std::max_element`:
    //  - bin assignment uses the same `axis::regular::index()` boost uses internally;
    //  - points landing in under/overflow are skipped, matching bh::indexed's default
    //    coverage::inner (which the old max_element scanned over);
    //  - weights accumulate in the same fill order, so per-bin sums are identical;
    //  - the peak tie-break (max value, then first in iteration order) is reproduced as
    //    "smallest linear index" with lin = i + j*nbins1, because bh::indexed advances the
    //    first axis fastest (axis-0 innermost);
    //  - an empty/all-zero grid yields bin (0,0), as max_element over all-equal bins does.
    const bh::axis::regular<> ax1(nbins1, min1, max1);
    const bh::axis::regular<> ax2(nbins2, min2, max2);

    // Sparse accumulation, but into a generation-stamped dense scratch grid
    // instead of an unordered_map: a bin is "live" when its stamp matches the
    // current call's generation, so there is no per-call zero-fill of the
    // 64 800-bin grid and no per-fill hashing/allocation.  Per-bin sums see
    // the same values added in the same order as the map version, and the
    // peak criterion (max value, then smallest linear index) is a total
    // order, so the result is bit-identical regardless of how touched bins
    // are visited.
    constexpr long ngrid = (long)180 * 360;  // nbins1 * nbins2
    static thread_local std::vector<double> s_val;
    static thread_local std::vector<uint32_t> s_gen;
    static thread_local std::vector<long> s_touched;
    static thread_local uint32_t s_cur = 0;
    if (s_val.empty()) {
        s_val.assign(ngrid, 0.0);
        s_gen.assign(ngrid, 0u);
    }
    if (++s_cur == 0) {  // generation counter wrapped: reset all stamps
        std::fill(s_gen.begin(), s_gen.end(), 0u);
        s_cur = 1;
    }
    s_touched.clear();

    // Identical per-point work and fill order to the previous version; the
    // intermediate pts/blobs vectors are gone (iterate the kd results
    // directly).
    auto fill = [&](const Blob* blob, const geo_point_t& pt) {
        auto charge = blob->charge();
        // protection against the charge=0 case ...
        if (charge == 0) charge = 1;
        if (charge <= 0) return;

        const auto npoints = blob->npoints();
        const Vector dir = (pt - origin).norm();

        const double p1 = theta_param(dir);
        const double p2 = phi_param(dir);
        const int i = ax1.index(p1);
        const int j = ax2.index(p2);
        if (i < 0 || i >= nbins1 || j < 0 || j >= nbins2) return;  // inner bins only
        const long lin = i + (long)j * nbins1;  // axis-0 fastest
        if (s_gen[lin] != s_cur) {
            s_gen[lin] = s_cur;
            s_val[lin] = 0.0;
            s_touched.push_back(lin);
        }
        s_val[lin] += charge / npoints;
    };

    if (s3dpc == nullptr) {
        auto results = kd_radius(dis, origin);
        if (results.size() == 0) {
            return {0, 0};
        }
        const auto& points = this->points();
        for (const auto& [point_index, _] : results) {
            const geo_point_t pt(points[0][point_index], points[1][point_index],
                                 points[2][point_index]);
            fill(blob_with_point(point_index), pt);
        }
    } else {
        if (s3dpc->get_num_points() != global_indices.size()) {
            raise<ValueError>("global indices size mismatch");
        }
        auto results = s3dpc->kd().radius(dis * dis, origin);
        for (const auto& [point_index, _] : results) {
            fill(blob_with_point(global_indices[point_index]), s3dpc->point(point_index));
        }
    }

    long best_lin = 0;       // default bin (0,0) for the empty/all-zero case
    double best_val = 0.0;
    for (const long lin : s_touched) {
        const double val = s_val[lin];
        if (val > best_val || (val == best_val && lin < best_lin)) {
            best_val = val;
            best_lin = lin;
        }
    }
    const int best_i = (int)(best_lin % nbins1);
    const int best_j = (int)(best_lin / nbins1);
    return {ax1.bin(best_i).center(), ax2.bin(best_j).center()};
}

geo_point_t Cluster::vhough_transform(const geo_point_t& origin, const double dis, HoughParamSpace param_space,
                                      std::shared_ptr<const Simple3DPointCloud> s3dpc,
                                      const std::vector<size_t>& global_indices) const
{
    if (param_space == HoughParamSpace::theta_phi) {
        const auto [th, phi] = hough_transform(origin, dis, param_space, s3dpc, global_indices);
        return {sin(th) * cos(phi), sin(th) * sin(phi), cos(th)};
    }
    // costh_phi
    const auto [cth, phi] = hough_transform(origin, dis, param_space, s3dpc, global_indices);
    const double sth = sqrt(1 - cth * cth);
    return {sth * cos(phi), sth * sin(phi), cth};
}

std::tuple<int, int, int, int> Cluster::get_uvwt_min(int apa, int face) const
{
    std::set<int> u_set, v_set, w_set, t_set;

    for (const auto* blob : children()) {
        auto wpid = blob->wpid();
        if (wpid.apa() != apa || wpid.face() != face) {
            continue; // skip blobs not in the specified APA and face
        }
        
        for (int i = blob->u_wire_index_min(); i < blob->u_wire_index_max(); ++i) {
            u_set.insert(i);
        }
        for (int i = blob->v_wire_index_min(); i < blob->v_wire_index_max(); ++i) {
            v_set.insert(i);
        }
        for (int i = blob->w_wire_index_min(); i < blob->w_wire_index_max(); ++i) {
            w_set.insert(i);
        }
        for (int i = blob->slice_index_min(); i < blob->slice_index_max(); ++i) {
            t_set.insert(i);
        }
    }
    
    std::tuple<int, int, int, int> ret;
    if (!u_set.empty())
        ret = { *u_set.begin(), *v_set.begin(), *w_set.begin(), *t_set.begin() };
    else
        ret = { -1, -1, -1, -1 };

    return ret;
}
std::tuple<int, int, int, int> Cluster::get_uvwt_max(int apa, int face) const
{
    std::set<int> u_set, v_set, w_set, t_set;

    for (const auto* blob : children()) {
        auto wpid = blob->wpid();
        if (wpid.apa() != apa || wpid.face() != face) {
            continue; // skip blobs not in the specified APA and face
        }
        
        for (int i = blob->u_wire_index_min(); i < blob->u_wire_index_max(); ++i) {
            u_set.insert(i);
        }
        for (int i = blob->v_wire_index_min(); i < blob->v_wire_index_max(); ++i) {
            v_set.insert(i);
        }
        for (int i = blob->w_wire_index_min(); i < blob->w_wire_index_max(); ++i) {
            w_set.insert(i);
        }
        for (int i = blob->slice_index_min(); i < blob->slice_index_max(); ++i) {
            t_set.insert(i);
        }
    }
    
    std::tuple<int, int, int, int> ret;
    if (!u_set.empty())
        ret = { *u_set.rbegin(), *v_set.rbegin(), *w_set.rbegin(), *t_set.rbegin() };
    else
        ret = { -1, -1, -1, -1 };
    return ret;
}

// FIXME: Is this actually correct?  It does not return "ranges" but rather the
// number of unique wires/ticks in the cluster.  A sparse but large cluster will
// be "smaller" than a small but dense cluster.
std::map<WirePlaneId, std::tuple<int, int, int, int> > Cluster::get_uvwt_range() const
{
    std::map<WirePlaneId, std::set<int> > map_wpid_u_set;
    std::map<WirePlaneId, std::set<int> > map_wpid_v_set;
    std::map<WirePlaneId, std::set<int> > map_wpid_w_set;
    std::map<WirePlaneId, std::set<int> > map_wpid_t_set;
    for (const auto* blob : children()) {
        for (int i = blob->u_wire_index_min(); i < blob->u_wire_index_max(); ++i) {
            map_wpid_u_set[blob->wpid()].insert(i);
        }
        for (int i = blob->v_wire_index_min(); i < blob->v_wire_index_max(); ++i) {
            map_wpid_v_set[blob->wpid()].insert(i);
        }
        for (int i = blob->w_wire_index_min(); i < blob->w_wire_index_max(); ++i) {
            map_wpid_w_set[blob->wpid()].insert(i);
        }
        for (int i = blob->slice_index_min(); i < blob->slice_index_max(); ++i) {
            map_wpid_t_set[blob->wpid()].insert(i);
        }
    }
    std::map<WirePlaneId, std::tuple<int, int, int, int> > ret;
    for (auto it = map_wpid_u_set.begin(); it != map_wpid_u_set.end(); ++it) {
        const WirePlaneId wpid = it->first;
        const auto& u_set = it->second;
        const auto& v_set = map_wpid_v_set[wpid];
        const auto& w_set = map_wpid_w_set[wpid];
        const auto& t_set = map_wpid_t_set[wpid];
        ret[wpid] = {u_set.size(), v_set.size(), w_set.size(), t_set.size()};
    }
    return ret;
    // return {u_set.size(), v_set.size(), w_set.size(), t_set.size()};
}

double Cluster::get_length() const
{
    auto& length = cache().length;
    if (length != 0) {
        return length;
    }

    const auto& grouping = this->grouping();

    auto map_wpid_uvwt = this->get_uvwt_range();
    for (const auto& [wpid, uvwt] : map_wpid_uvwt) {

        const double tick = grouping->get_tick().at(wpid.apa()).at(wpid.face());
        const double drift_speed = grouping->get_drift_speed().at(wpid.apa()).at(wpid.face());

        // std::cout << "Test: " << wpid.apa() << " " << wpid.face() << " " << tp.tick_drift << " " << tick * drift_speed << std::endl;

        const auto [u, v, w, t] = uvwt;
        auto face = grouping->get_anode(wpid.apa())->faces()[wpid.face()];
        const double pu = u * face->plane(0)->pimpos()->pitch() ;
        const double pv = v * face->plane(1)->pimpos()->pitch();
        const double pw = w * face->plane(2)->pimpos()->pitch();
        const double pt = t * tick * drift_speed;
        length += std::sqrt(2. / 3. * (pu * pu + pv * pv + pw * pw) + pt * pt);
    }

    return length;
}

std::map<WirePlaneId, std::tuple<int, int, int, int> > Facade::get_uvwt_range(const Cluster* cluster, const std::vector<int>& b2id, const int id)
{
    std::map<WirePlaneId, std::set<int> > map_wpid_u_set;
    std::map<WirePlaneId, std::set<int> > map_wpid_v_set;
    std::map<WirePlaneId, std::set<int> > map_wpid_w_set;
    std::map<WirePlaneId, std::set<int> > map_wpid_t_set;

    for (size_t i = 0; i != b2id.size(); i++) {
        if (b2id.at(i) != id) continue;
        const auto* blob = cluster->children().at(i);
        for (int wi = blob->u_wire_index_min(); wi < blob->u_wire_index_max(); ++wi) {
            map_wpid_u_set[blob->wpid()].insert(wi);
        }
        for (int wi = blob->v_wire_index_min(); wi < blob->v_wire_index_max(); ++wi) {
            map_wpid_v_set[blob->wpid()].insert(wi);
        }
        for (int wi = blob->w_wire_index_min(); wi < blob->w_wire_index_max(); ++wi) {
            map_wpid_w_set[blob->wpid()].insert(wi);
        }
        for (int ti = blob->slice_index_min(); ti < blob->slice_index_max(); ++ti) {
            map_wpid_t_set[blob->wpid()].insert(ti);
        }
    }

    std::map<WirePlaneId, std::tuple<int, int, int, int> > ret;
    for (auto it = map_wpid_u_set.begin(); it != map_wpid_u_set.end(); ++it) {
        const WirePlaneId wpid = it->first;
        const auto& u_set = it->second;
        const auto& v_set = map_wpid_v_set[wpid];
        const auto& w_set = map_wpid_w_set[wpid];
        const auto& t_set = map_wpid_t_set[wpid];
        ret[wpid] = {u_set.size(), v_set.size(), w_set.size(), t_set.size()};
    }
    return ret;

    // return {u_set.size(), v_set.size(), w_set.size(), t_set.size()};
}

double Facade::get_length(const Cluster* cluster, const std::vector<int>& b2id, const int id)
{
    // const auto& tp = cluster->grouping()->get_params();
    auto map_wpid_uvwt = Facade::get_uvwt_range(cluster, b2id, id);
    double length = 0;
    for (const auto& [wpid, uvwt] : map_wpid_uvwt) {
        const double tick = cluster->grouping()->get_tick().at(wpid.apa()).at(wpid.face());
        const double drift_speed = cluster->grouping()->get_drift_speed().at(wpid.apa()).at(wpid.face());

        const auto [u, v, w, t] = uvwt;
        const double pu = u * cluster->grouping()->get_anode(wpid.apa())->faces()[wpid.face()]->plane(0)->pimpos()->pitch();
        const double pv = v * cluster->grouping()->get_anode(wpid.apa())->faces()[wpid.face()]->plane(1)->pimpos()->pitch();
        const double pw = w * cluster->grouping()->get_anode(wpid.apa())->faces()[wpid.face()]->plane(2)->pimpos()->pitch();
        const double pt = t * tick * drift_speed;
        length += std::sqrt(2. / 3. * (pu * pu + pv * pv + pw * pw) + pt * pt);
    }
    return length;
}


std::pair<geo_point_t, geo_point_t> Cluster::get_highest_lowest_points(size_t axis) const
{
    const auto& points = this->points();
    const size_t npoints = points[0].size();

    geo_point_t lowest_point, highest_point;
    bool initialized = false;

    for (size_t ind = 0; ind < npoints; ++ind) {
        if (is_point_excluded(ind)) continue;

        geo_point_t pt(points[0][ind], points[1][ind], points[2][ind]);
        if (!initialized) {
            lowest_point = highest_point = pt;
            initialized = true;
            continue;
        }
        if (pt[axis] > highest_point[axis]) {
            highest_point = pt;
        }
        if (pt[axis] < lowest_point[axis]) {
            lowest_point = pt;
        }
    }

    return std::make_pair(highest_point, lowest_point);
}

std::pair<geo_point_t, geo_point_t> Cluster::get_earliest_latest_points() const
{
    auto backwards = get_highest_lowest_points(0);
    return std::make_pair(backwards.second, backwards.first);
}

std::pair<geo_point_t, geo_point_t> Cluster::get_front_back_points() const
{
    return get_highest_lowest_points(2);
}

std::pair<geo_point_t, geo_point_t> Cluster::get_main_axis_points() const
{
   // Get main axis and ensure consistent direction (y>0)
    geo_point_t main_axis = get_pca().axis.at(0);
    if (main_axis.y() < 0) {
        main_axis = main_axis * -1;
    }
    
    geo_point_t highest_point, lowest_point;
    double high_value, low_value;
    bool initialized = false;
    
    // Loop through all points to find extremes along main axis
    for (int i = 0; i < npoints(); i++) {
        if (is_point_excluded(i)) continue;
        
        geo_point_t current = point3d(i);
        double value = current.dot(main_axis);
        
        if (!initialized) {
            highest_point = lowest_point = current;
            high_value = low_value = value;
            initialized = true;
            continue;
        }
        
        if (value > high_value) {
            highest_point = current;
            high_value = value;
        }
        if (value < low_value) {
            lowest_point = current;
            low_value = value;
        }
    }

    if (!initialized && npoints() > 0) {
        // Every point excluded is a legal state, not a programmer error:
        // connect_graph.cxx marks should_exclude for any point >= 1 cm from
        // its reference cluster and nothing guarantees a non-empty
        // complement.  Fall back to the unfiltered extremes (real points of
        // this cluster) instead of aborting the job -- the throw below now
        // fires only for a truly point-less cluster.
        SPDLOG_LOGGER_WARN(s_log, "get_main_axis_points: all {} points excluded; falling back to unfiltered extremes (cluster {})", npoints(), get_cluster_id());
        for (int i = 0; i < npoints(); i++) {
            geo_point_t current = point3d(i);
            double value = current.dot(main_axis);
            if (!initialized) {
                highest_point = lowest_point = current;
                high_value = low_value = value;
                initialized = true;
                continue;
            }
            if (value > high_value) { highest_point = current; high_value = value; }
            if (value < low_value)  { lowest_point = current;  low_value = value; }
        }
    }
    if (!initialized) {
        throw std::runtime_error("No valid points available for get_main_axis_points");
    }

    return std::make_pair(highest_point, lowest_point);
}

std::pair<geo_point_t,geo_point_t> Cluster::get_two_extreme_points() const
{
    geo_point_t extreme_wcp[6];
     bool initialized = false;
    
    // Find extreme points in each coordinate direction
    for (int i = 0; i < npoints(); i++) {
        if (is_point_excluded(i)) continue;
        
        geo_point_t current = point3d(i);
        
        if (!initialized) {
            // Initialize all extremes to first valid point
            for (int j = 0; j < 6; j++) {
                extreme_wcp[j] = current;
            }
            initialized = true;
            continue;
        }
        
        // Check for new extremes
        if (current.y() > extreme_wcp[0].y()) extreme_wcp[0] = current;
        if (current.y() < extreme_wcp[1].y()) extreme_wcp[1] = current;
        
        if (current.x() > extreme_wcp[2].x()) extreme_wcp[2] = current;
        if (current.x() < extreme_wcp[3].x()) extreme_wcp[3] = current;
        
        if (current.z() > extreme_wcp[4].z()) extreme_wcp[4] = current;
        if (current.z() < extreme_wcp[5].z()) extreme_wcp[5] = current;
    }

    if (!initialized && npoints() > 0) {
        // Same all-points-excluded fallback (and reason) as
        // get_main_axis_points above.
        SPDLOG_LOGGER_WARN(s_log, "get_two_extreme_points: all {} points excluded; falling back to unfiltered extremes (cluster {})", npoints(), get_cluster_id());
        for (int i = 0; i < npoints(); i++) {
            geo_point_t current = point3d(i);
            if (!initialized) {
                for (int j = 0; j < 6; j++) extreme_wcp[j] = current;
                initialized = true;
                continue;
            }
            if (current.y() > extreme_wcp[0].y()) extreme_wcp[0] = current;
            if (current.y() < extreme_wcp[1].y()) extreme_wcp[1] = current;
            if (current.x() > extreme_wcp[2].x()) extreme_wcp[2] = current;
            if (current.x() < extreme_wcp[3].x()) extreme_wcp[3] = current;
            if (current.z() > extreme_wcp[4].z()) extreme_wcp[4] = current;
            if (current.z() < extreme_wcp[5].z()) extreme_wcp[5] = current;
        }
    }
    if (!initialized) {
        throw std::runtime_error("No valid points available for get_two_extreme_points");
    }

    double max_dis = -1;
    geo_point_t wcp1, wcp2;
    for (int i = 0; i != 6; i++) {
        for (int j = i + 1; j != 6; j++) {
            double dis =
                sqrt(pow(extreme_wcp[i].x() - extreme_wcp[j].x(), 2) + pow(extreme_wcp[i].y() - extreme_wcp[j].y(), 2) +
                     pow(extreme_wcp[i].z() - extreme_wcp[j].z(), 2));
            if (dis > max_dis) {
                max_dis = dis;
                wcp1 = extreme_wcp[i];
                wcp2 = extreme_wcp[j];
            }
        }
    }
    geo_point_t p1(wcp1.x(), wcp1.y(), wcp1.z());
    geo_point_t p2(wcp2.x(), wcp2.y(), wcp2.z());
    p1 = calc_ave_pos(p1, 5 * units::cm);
    p2 = calc_ave_pos(p2, 5 * units::cm);

    return std::make_pair(p1, p2);
}

bool Cluster::sanity(Log::logptr_t log) const
{
    {
        const auto* svptr = m_node->value.get_scoped(m_default_scope);
        if (!svptr) {
            SPDLOG_LOGGER_TRACE(s_log,"cluster sanity: note, not yet a scoped view {}", m_default_scope);
        }
    }
    if (!nchildren()) {
        SPDLOG_LOGGER_TRACE(s_log,"cluster sanity: no children blobs");
        return false;
    }

    const auto& sv = m_node->value.scoped_view(m_default_scope);
    const auto& snodes = sv.nodes();
    if (snodes.empty()) {
        SPDLOG_LOGGER_TRACE(s_log,"cluster sanity: no scoped nodes");
        return false;
    }
    if (sv.npoints() == 0) {  // triggers a scoped view cache fill
        SPDLOG_LOGGER_TRACE(s_log,"cluster sanity: no scoped points");
        return false;
    }
    // sv.force_invalid();
    const auto& skd = sv.kd();

    const auto& fblobs = children();

    for (const Blob* blob : fblobs) {
        if (!blob->sanity(log)) return false;
    }

    if (skd.nblocks() != snodes.size()) {
        SPDLOG_LOGGER_TRACE(s_log,"cluster sanity: k-d blocks={} scoped nodes={}", skd.nblocks(), fblobs.size());
        return false;
    }

    if (skd.nblocks() != fblobs.size()) {
        SPDLOG_LOGGER_TRACE(s_log,"cluster sanity: k-d blocks={} cluster blobs={}", skd.nblocks(), fblobs.size());
        return false;
    }

    for (size_t ind = 0; ind < snodes.size(); ++ind) {
        /// In general, the depth-first order of scoped view nodes is always the
        /// same as k-d tree blocks but is not (again in general) expected to be
        /// the same order as the children blobs of a parent cluster.  After
        /// all, a scoped view may span multiple essentially any subset of tree
        /// nodes.  However, in the special case of the "3d" SV and how the PC
        /// tree is constructed, the depth-first and children blobs ordering
        /// should be "accidentally" the same.
        const auto* fblob = fblobs[ind];
        const auto* sblob = snodes[ind]->value.facade<Blob>();
        if (fblob != sblob) {
            SPDLOG_LOGGER_TRACE(s_log,"cluster sanity: scoped node facade Blob differs from cluster child at {}", ind);
            SPDLOG_LOGGER_TRACE(s_log,"cluster sanity: \tscoped blob: {}", *fblob);
            SPDLOG_LOGGER_TRACE(s_log,"cluster sanity: \tfacade blob: {}", *sblob);
            // return false;
        }
    }

    const auto& majs = skd.major_indices();
    const auto& mins = skd.minor_indices();
    const size_t npts = skd.npoints();

    const Blob* sblob = nullptr;
    std::vector<geo_point_t> spoints;


    for (size_t ind = 0; ind < npts; ++ind) {
        auto kdpt = skd.point3d(ind);

        const size_t majind = majs[ind];
        const size_t minind = mins[ind];

        // scoped consistency
        const node_t* tnode = sv.node_with_point(ind);
        if (!tnode) {
            SPDLOG_LOGGER_TRACE(s_log,"cluster sanity: scoped node facade not a Blob at majind={}", majind);
            return false;
        }
        const auto* tblob = tnode->value.facade<Blob>();
        if (tblob != sblob) {
            sblob = tblob;
            spoints = sblob->points(get_default_scope().pcname, get_default_scope().coords);
        }

        if (minind >= spoints.size()) {
            SPDLOG_LOGGER_TRACE(s_log,"cluster sanity: minind={} is beyond scoped blob npts={} majind={}, blob is: {}", minind,
                           spoints.size(), majind, *sblob);
            return false;
        }
        auto spt = spoints[minind];
        if (spt != kdpt) {
            SPDLOG_LOGGER_TRACE(s_log,"cluster sanity: scoped point mismatch at minind={} majind={} spt={} kdpt={}, blob is: {}",
                           minind, majind, spt, kdpt, *sblob);
            return false;
        }
    }
    return true;
}

size_t Cluster::hash() const
{
    std::size_t h = 0;
    boost::hash_combine(h, (size_t) (get_length() / units::mm));
    auto blobs = children();  // copy vector
    // sort_blobs(blobs);
    for (const Blob* blob : blobs) {
        boost::hash_combine(h, blob->hash());
    }
    return h;
}

std::vector<int> Cluster::get_blob_indices(const Blob* blob) const
{
    auto& mmi = cache().map_mcell_indices;
    if (mmi.empty()) {
        const auto& skd = kd3d();
        for (size_t ind = 0; ind < skd.npoints(); ++ind) {
            const auto* bwp = blob_with_point(ind);
            mmi[bwp].push_back(ind);
        }
    }
    return mmi[blob];
}

std::vector<geo_point_t> Cluster::indices_to_points(const std::vector<size_t>& path_indices) const 
{
    std::vector<geo_point_t> points;
    points.reserve(path_indices.size());
    for (size_t idx : path_indices) {
        points.push_back(point3d(idx));
    }
    return points;
}

// void Cluster::organize_points_path_vec(std::vector<geo_point_t>& path_points, double low_dis_limit) const
// {
//     std::vector<geo_point_t> temp_points = path_points;
//     path_points.clear();

//     // First pass: filter based on distance
//     for (size_t i = 0; i != temp_points.size(); i++) {
//         if (path_points.empty()) {
//             path_points.push_back(temp_points[i]);
//         }
//         else if (i + 1 == temp_points.size()) {
//             double dis = (temp_points[i] - path_points.back()).magnitude();
//             if (dis > low_dis_limit * 0.75) {
//                 path_points.push_back(temp_points[i]);
//             }
//         }
//         else {
//             double dis = (temp_points[i] - path_points.back()).magnitude();
//             double dis1 = (temp_points[i + 1] - path_points.back()).magnitude();

//             if (dis > low_dis_limit || (dis1 > low_dis_limit * 1.7 && dis > low_dis_limit * 0.75)) {
//                 path_points.push_back(temp_points[i]);
//             }
//         }
//     }

//     // Second pass: filter based on angle
//     temp_points = path_points;
//     std::vector<double> angles;
//     for (size_t i = 0; i != temp_points.size(); i++) {
//         if (i == 0 || i + 1 == temp_points.size()) {
//             angles.push_back(M_PI);
//         }
//         else {
//             geo_vector_t v1 = temp_points[i] - temp_points[i - 1];
//             geo_vector_t v2 = temp_points[i] - temp_points[i + 1];
//             angles.push_back(v1.angle(v2));
//         }
//     }

//     path_points.clear();
//     for (size_t i = 0; i != temp_points.size(); i++) {
//         if (angles[i] * 180.0 / M_PI >= 75) {
//             path_points.push_back(temp_points[i]);
//         }
//     }
// }

// // this is different from WCP implementation, the path_points is the input ...
// void Cluster::organize_path_points(std::vector<geo_point_t>& path_points, double low_dis_limit) const
// {
//     //    std::vector<geo_point_t> temp_points = path_points;
//     path_points.clear();
//     auto indices = get_path_wcps();
//     auto temp_points = indices_to_points(indices);

//     for (size_t i = 0; i != temp_points.size(); i++) {
//         if (path_points.empty()) {
//             path_points.push_back(temp_points[i]);
//         }
//         else if (i + 1 == temp_points.size()) {
//             double dis = (temp_points[i] - path_points.back()).magnitude();
//             if (dis > low_dis_limit * 0.5) {
//                 path_points.push_back(temp_points[i]);
//             }
//         }
//         else {
//             double dis = (temp_points[i] - path_points.back()).magnitude();
//             double dis1 = (temp_points[i + 1] - path_points.back()).magnitude();

//             if (dis > low_dis_limit || (dis1 > low_dis_limit * 1.7 && dis > low_dis_limit * 0.5)) {
//                 path_points.push_back(temp_points[i]);
//             }
//         }
//     }
// }


std::vector<geo_point_t> Cluster::get_hull(int max_points) const
{
    auto& hull_points = cache().hull_points;

    if (hull_points.size()) {
        return hull_points;
    }

    const int cap = (max_points < 0)
                        ? (int)WireCell::Clus::Facade::Constants::MaxHullPoints
                        : max_points;
    if (npoints() > cap) {
        SPDLOG_LOGGER_WARN(s_log,"Cluster::get_hull number of points is too large: {} (cap {}) return cached points", npoints(), cap);
        return hull_points;
    }

    quickhull::QuickHull<float> qh;
    std::vector<quickhull::Vector3<float>> pc;
    const auto& points = this->points();
    for (int i = 0; i != npoints(); i++) {
        pc.emplace_back(points[0][i], points[1][i], points[2][i]);
    }
    try {
        quickhull::ConvexHull<float> hull = qh.getConvexHull(pc, false, true);
        std::set<int> indices;
    
        for (size_t i = 0; i != hull.getIndexBuffer().size(); i++) {
            indices.insert(hull.getIndexBuffer().at(i));
        }
    
        for (auto i : indices) {
            hull_points.push_back({points[0][i], points[1][i], points[2][i]});
        }
    } catch (const std::exception& e) {
        std::cerr << "QuickHull exception: " << e.what() << std::endl;
    }
        
    return hull_points;
}

Cluster::PCA& Cluster::get_pca() const
{
    auto& pcaptr = cache().pca;
    if (pcaptr) {
        return *pcaptr;
    }

    const auto& pcname = this->get_default_scope().pcname;
    const auto& coords = this->get_default_scope().coords;

    pcaptr = std::make_unique<PCA>();
    pcaptr->axis.resize(3);
    pcaptr->values.resize(3,0);

    // The points of all blobs, asked for once: the sums below run over them in the same order.
    std::vector<geo_point_t> points;
    for (const Blob* blob : children()) {
        const auto& own = blob->points(pcname, coords);
        points.insert(points.end(), own.begin(), own.end());
    }
    for (const geo_point_t& p : points) pcaptr->center += p;
    const int nsum = points.size();

    // Not enough points to perform PCA.
    if (nsum < 3) {
        return *pcaptr;
    }

    pcaptr->center /= nsum;

    Eigen::MatrixXd cov_matrix(3, 3);

    for (int i = 0; i != 3; i++) {
        for (int j = i; j != 3; j++) {
            double sum = 0;
            for (const geo_point_t& p : points) {
                sum += (p[i] - pcaptr->center[i]) * (p[j] - pcaptr->center[j]);
            }
            cov_matrix(i, j) = sum;
        }
    }
    cov_matrix(1, 0) = cov_matrix(0, 1);
    cov_matrix(2, 0) = cov_matrix(0, 2);
    cov_matrix(2, 1) = cov_matrix(1, 2);
    // std::cout << cov_matrix << std::endl;

    // const auto eigenSolver = WireCell::Array::pca(cov_matrix);
    Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> eigenSolver(cov_matrix);
    auto eigen_values = eigenSolver.eigenvalues();
    auto eigen_vectors = eigenSolver.eigenvectors();

    // ascending order from Eigen, we want descending
    for (int i = 0; i != 3; i++) {
        pcaptr->values[2-i] = eigen_values(i);
        double norm = sqrt(eigen_vectors(0, i) * eigen_vectors(0, i) + eigen_vectors(1, i) * eigen_vectors(1, i) +
                             eigen_vectors(2, i) * eigen_vectors(2, i));
        pcaptr->axis[2-i].set(eigen_vectors(0, i) / norm, eigen_vectors(1, i) / norm, eigen_vectors(2, i) / norm);
    }

    return *pcaptr;
}


// std::unordered_map<int, Cluster*> 
std::vector<int> Cluster::examine_x_boundary(const double low_limit, const double high_limit)
// designed to run for single face ... limits are for per face only ...
{
    double num_points[3] = {0, 0, 0};
    double x_max = -1e9;
    double x_min = 1e9;
    auto& mcells = this->children();
    const auto& pcname = this->get_default_scope().pcname;
    const auto& coords = this->get_default_scope().coords;

    for (Blob* mcell : mcells) {
        /// TODO: no caching, could be slow
        std::vector<geo_point_t> pts = mcell->points(pcname, coords);
        for (size_t i = 0; i != pts.size(); i++) {
            if (pts.at(i).x() < low_limit) {
                num_points[0]++;
                if (pts.at(i).x() > x_max) x_max = pts.at(i).x();
            }
            else if (pts.at(i).x() > high_limit) {
                num_points[2]++;
                if (pts.at(i).x() < x_min) x_min = pts.at(i).x();
            }
            else {
                num_points[1]++;
            }
        }
    }

    // std::cout
    // << "npoints() " << npoints()
    // << " xmax " << x_max << " xmin " << x_min
    // << " low_limit " << low_limit << " high_limit " << high_limit
    // << " num_points: " << num_points[0] << " " << num_points[1] << " " << num_points[2] << std::endl;

    std::vector<Cluster*> clusters;
    std::vector<int> b2groupid(mcells.size(), 0);
    std::set<int> groupids;

    // if (true) {
    if (num_points[0] + num_points[2] < num_points[1] * 0.075) {
        // PR3DCluster* cluster_1 = 0;
        // PR3DCluster* cluster_2 = 0;
        // PR3DCluster* cluster_3 = 0;
        /// FIXME: does tolerance need to be configurable?
        if (x_max < low_limit - 1.0 * units::cm && x_max > -1e8) {
            // fill the small one ...
            // cluster_1 = new PR3DCluster(1);
            groupids.insert(1);
        }
        if (x_min > high_limit + 1.0 * units::cm && x_min < 1e8) {
            // fill the large one ...
            // cluster_3 = new PR3DCluster(3);
            groupids.insert(3);
        }
        // std::cout << "groupids size: " << groupids.size() << std::endl;
        if (!groupids.empty()) {
            // cluster_2 = new PR3DCluster(2);
            groupids.insert(2);
            for (size_t idx=0; idx < mcells.size(); idx++) {
                Blob *mcell = mcells.at(idx);
                if (mcell->points(pcname, coords)[0].x() < low_limit) {
                    if (groupids.find(1) != groupids.end()) {
                        // cluster_1->AddCell(mcell, mcell->GetTimeSlice());
                        b2groupid[idx] = 1;
                    }
                    else {
                        // cluster_2->AddCell(mcell, mcell->GetTimeSlice());
                        b2groupid[idx] = 2;
                    }
                }
                else if (mcell->points(pcname, coords)[0].x() > high_limit) {
                    if (groupids.find(3) != groupids.end()) {
                        // cluster_3->AddCell(mcell, mcell->GetTimeSlice());
                        b2groupid[idx] = 3;
                    }
                    else {
                        // cluster_2->AddCell(mcell, mcell->GetTimeSlice());
                        b2groupid[idx] = 2;
                    }
                }
                else {
                    // cluster_2->AddCell(mcell, mcell->GetTimeSlice());
                    b2groupid[idx] = 2;
                }
            }
            // if (cluster_1 != 0) clusters.push_back(cluster_1);
            // clusters.push_back(cluster_2);
            // if (cluster_3 != 0) clusters.push_back(cluster_3);
        }
    }
    return b2groupid;
}

bool Cluster::judge_vertex(geo_point_t& p_test, IDetectorVolumes::pointer dv, const double asy_cut, const double occupied_cut)
{
    p_test = this->calc_ave_pos(p_test, 3 * units::cm);

    geo_point_t dir = this->vhough_transform(p_test, 15 * units::cm);

    // judge if this is end points
    std::pair<int, int> num_pts = this->ndipole(p_test, dir, 25 * units::cm);

    if ((num_pts.first + num_pts.second) == 0) return false;

    double asy = std::abs(num_pts.first - num_pts.second) / (num_pts.first + num_pts.second);

    if (asy > asy_cut) {
        return true;
    }
    else {
   
        // it might be better to directly use the closest point to find the wire plane id ...
        auto wpid = dv->contained_by(p_test);
        // what if the point is not found ... 
        if (wpid.apa()==-1){
            auto idx = this->get_closest_point_index(p_test); 
            // Given the idx, one can directly find the wpid actually ... 
            wpid = dv->contained_by(point3d(idx)); 
        }
         
         // Create wpids for all three planes with the same APA and face
         WirePlaneId wpid_u(kUlayer, wpid.face(), wpid.apa());
         WirePlaneId wpid_v(kVlayer, wpid.face(), wpid.apa());
         WirePlaneId wpid_w(kWlayer, wpid.face(), wpid.apa());
         // Get wire directions for all planes
         Vector wire_dir_u = dv->wire_direction(wpid_u);
         Vector wire_dir_v = dv->wire_direction(wpid_v);
         Vector wire_dir_w = dv->wire_direction(wpid_w);
         // Calculate angles
         double angle_u = std::atan2(wire_dir_u.z(), wire_dir_u.y());
         double angle_v = std::atan2(wire_dir_v.z(), wire_dir_v.y());
         double angle_w = std::atan2(wire_dir_w.z(), wire_dir_w.y());

        auto temp_point_cloud = std::make_shared<Multi2DPointCloud>(angle_u, angle_v, angle_w);
        dir = dir.norm();
        // PointVector pts;
        std::vector<geo_point_t> pts;
        for (size_t i = 0; i != 40; i++) {
            geo_point_t pt(p_test.x() + i * 0.5 * units::cm * dir.x(), p_test.y() + i * 0.5 * units::cm * dir.y(),
                     p_test.z() + i * 0.5 * units::cm * dir.z());
            // WCP::WCPointCloud<double>::WCPoint& wcp = point_cloud->get_closest_wcpoint(pt);
            auto [_, wcp] = get_closest_wcpoint(pt);

            if (sqrt(pow(wcp.x() - pt.x(), 2) + pow(wcp.y() - pt.y(), 2) + pow(wcp.z() - pt.z(), 2)) <
                std::max(1.8 * units::cm, i * 0.5 * units::cm * sin(18. / 180. * 3.1415926))) {
                pt = wcp;
            }
            pts.push_back(pt);
            if (i != 0) {
                geo_point_t pt1(p_test.x() - i * 0.5 * units::cm * dir.x(), p_test.y() - i * 0.5 * units::cm * dir.y(),
                          p_test.z() - i * 0.5 * units::cm * dir.z());
                // WCP::WCPointCloud<double>::WCPoint& wcp1 = point_cloud->get_closest_wcpoint(pt1);
                auto [_, wcp1] = get_closest_wcpoint(pt1);
                if (sqrt(pow(wcp1.x() - pt1.x(), 2) + pow(wcp1.y() - pt1.y(), 2) + pow(wcp1.z() - pt1.z(), 2)) <
                    std::max(1.8 * units::cm, i * 0.5 * units::cm * sin(18. / 180. * 3.1415926))) {
                    pt1 = wcp1;
                }
                pts.push_back(pt1);
            }
        }
        // temp_point_cloud.AddPoints(pts);
        for (auto& pt : pts) {
            temp_point_cloud->add(pt);
        }
        // temp_point_cloud.build_kdtree_index();

        int temp_num_total_points = 0;
        int temp_num_occupied_points = 0;

        // const int N = point_cloud->get_num_points();
        const int N = this->npoints();
        // WCP::WCPointCloud<double>& cloud = point_cloud->get_cloud();
        for (int i = 0; i != N; i++) {
            // geo_point_t dir1(cloud.pts[i].x() - p_test.x(), cloud.pts[i].y() - p_test.y(), cloud.pts[i].z() - p_test.z());
            geo_point_t dir1 = this->point3d(i) - p_test;

            if (dir1.magnitude() < 15 * units::cm) {
                geo_point_t test_p1 = point3d(i);
                temp_num_total_points++;
                double dis[3];
                dis[0] = temp_point_cloud->get_closest_2d_dis(test_p1, 0).second;
                dis[1] = temp_point_cloud->get_closest_2d_dis(test_p1, 1).second;
                dis[2] = temp_point_cloud->get_closest_2d_dis(test_p1, 2).second;
                if (dis[0] <= 1.5 * units::cm && dis[1] <= 1.5 * units::cm && dis[2] <= 2.4 * units::cm ||
                    dis[0] <= 1.5 * units::cm && dis[2] <= 1.5 * units::cm && dis[1] <= 2.4 * units::cm ||
                    dis[2] <= 1.5 * units::cm && dis[1] <= 1.5 * units::cm && dis[0] <= 2.4 * units::cm)
                    temp_num_occupied_points++;
            }
        }

        if (temp_num_occupied_points < temp_num_total_points * occupied_cut) return true;
    }

    // judge if there

    return false;
}

bool Facade::cluster_less(const Cluster* a, const Cluster* b)
{
    if (a == b) return false;

    {
        const double la = a->get_length();
        const double lb = b->get_length();
        if (la < lb) return true;
        if (lb < la) return false;
    }
    {
        const int na = a->nchildren();
        const int nb = b->nchildren();
        if (na < nb) return true;
        if (nb < na) return false;
    }
    
    const int na = a->npoints();
    const int nb = b->npoints();
    if (na < nb) return true;
    if (nb < na) return false;

    // std::cout << "Cluster::cluster_less: na=" << na << " nb=" << nb << std::endl;
    
    auto wpids_a = a->wpids_blob();
    auto wpids_b = b->wpids_blob();
    std::set<WireCell::WirePlaneId> wpids_set;
    wpids_set.insert(wpids_a.begin(), wpids_a.end());
    wpids_set.insert(wpids_b.begin(), wpids_b.end());

    for (const auto& wpid : wpids_set) {
        auto ar = a->get_uvwt_min(wpid.apa(), wpid.face());
        auto br = b->get_uvwt_min(wpid.apa(), wpid.face());
        if (get<0>(ar) < get<0>(br)) return true;
        if (get<0>(br) < get<0>(ar)) return false;
        if (get<1>(ar) < get<1>(br)) return true;
        if (get<1>(br) < get<1>(ar)) return false;
        if (get<2>(ar) < get<2>(br)) return true;
        if (get<2>(br) < get<2>(ar)) return false;
        if (get<3>(ar) < get<3>(br)) return true;
        if (get<3>(br) < get<3>(ar)) return false;
    }

    for (const auto& wpid : wpids_set) {
        auto ar = a->get_uvwt_max(wpid.apa(), wpid.face());
        auto br = b->get_uvwt_max(wpid.apa(), wpid.face());
        if (get<0>(ar) < get<0>(br)) return true;
        if (get<0>(br) < get<0>(ar)) return false;
        if (get<1>(ar) < get<1>(br)) return true;
        if (get<1>(br) < get<1>(ar)) return false;
        if (get<2>(ar) < get<2>(br)) return true;
        if (get<2>(br) < get<2>(ar)) return false;
        if (get<3>(ar) < get<3>(br)) return true;
        if (get<3>(br) < get<3>(ar)) return false;
    }

    if (na !=0){
        auto ac = a->get_pca().center;
        auto bc = b->get_pca().center;
        if (ac[0] < bc[0]) return true;
        if (bc[0] < ac[0]) return false;
        if (ac[1] < bc[1]) return true;
        if (bc[1] < ac[1]) return false;
        if (ac[2] < bc[2]) return true;
        if (bc[2] < ac[2]) return false;
    }

    // After exhausting all "content" comparison, we are left with the question,
    // are these two clusters really different or not.  We have two choices.  We
    // may compare on pointer value which will surely "break the tie" but will
    // introduce randomness.  We may return "false" which says "these are equal"
    // in which case any unordered set/map will not hold both.  Randomness is
    // the better choice as we would have a better chance to detect that in some
    // future bug.
    return a < b;    
}
void Facade::sort_clusters(std::vector<const Cluster*>& clusters)
{
    std::sort(clusters.rbegin(), clusters.rend(), cluster_less);
}
void Facade::sort_clusters(std::vector<Cluster*>& clusters)
{
    std::sort(clusters.rbegin(), clusters.rend(), cluster_less);
}


Facade::Cluster::Flash Facade::Cluster::get_flash() const
{
    // The flashlight-join walk lives in Grouping::flash_at() (shared with
    // Grouping::flashes()); here we only resolve this cluster's matched flash
    // index (the per-cluster "flash" scalar) and delegate.
    const auto* p = this->node()->parent;
    if (!p)  return Flash{};
    const auto* g = p->value.facade<Grouping>();
    if (!g)  return Flash{};

    const int flash_index = this->get_scalar("flash", -1);
    return g->flash_at(flash_index);
}


Facade::Cluster::Flash Facade::Cluster::get_matched_flash() const
{
    // Same delegation shape as get_flash(), but keyed on the globally-unique
    // "matched_flash_gid" QLMatching stamps alongside the per-input "flash" row
    // index -- the one of the two that survives the multi-input merge.
    const auto* p = this->node()->parent;
    if (!p)  return Flash{};
    const auto* g = p->value.facade<Grouping>();
    if (!g)  return Flash{};

    const int gid = this->get_scalar("matched_flash_gid", -1);
    return g->flash_by_gid(gid);
}


const Facade::Cluster::graph_type& Facade::Cluster::find_graph(const std::string& flavor) const
{
    return const_cast<const graph_type&>(const_cast<Cluster*>(this)->find_graph(flavor));
}
Facade::Cluster::graph_type& Facade::Cluster::find_graph(const std::string& flavor)
{
    if (this->has_graph(flavor)) {
        return get_graph(flavor);
    }
    if (flavor == "basic") {
        return this->give_graph(flavor, make_graph_basic(*this));
    }
    if (flavor == "basic_pid"){
        return this->give_graph(flavor, make_graph_basic_pid(*this));
    }
    // We did our best....
    raise<KeyError>("unknown graph flavor " + flavor);
    std::terminate(); // this is here mostly to quell compiler warnings about not returning a value.
}


const Facade::Cluster::graph_type& Facade::Cluster::find_graph(const std::string& flavor, const Cluster& ref_cluster) const
{
    return const_cast<const graph_type&>(const_cast<Cluster*>(this)->find_graph(flavor, ref_cluster));
}

Facade::Cluster::graph_type& Facade::Cluster::find_graph(const std::string& flavor, const Cluster& ref_cluster)
{
    if (this->has_graph(flavor)) {
        return get_graph(flavor);
    }
    if (flavor == "basic") {
        return this->give_graph(flavor, make_graph_basic(*this));
    }
    if (flavor == "basic_ref_pid"){
        return this->give_graph(flavor, make_graph_basic_pid(*this, ref_cluster));
    }
    // We did our best....
    raise<KeyError>("unknown graph flavor " + flavor);
    std::terminate(); // this is here mostly to quell compiler warnings about not returning a value.
}


const Facade::Cluster::graph_type& Facade::Cluster::find_graph(
    const std::string& flavor,
    IDetectorVolumes::pointer dv, 
    IPCTransformSet::pointer pcts) const
{
    return const_cast<const graph_type&>(const_cast<Cluster*>(this)->find_graph(flavor, dv, pcts));
}

Facade::Cluster::graph_type& Facade::Cluster::find_graph(
    const std::string& flavor,
    IDetectorVolumes::pointer dv, 
    IPCTransformSet::pointer pcts)
{
    if (this->has_graph(flavor)) {
        return get_graph(flavor);
    }

    // Factory of known graph flavors relying on detector info:

    if (flavor == "ctpc") {
        return this->give_graph(flavor, make_graph_ctpc(*this, dv, pcts));
    }
    if (flavor == "ctpc_pid") {
        return this->give_graph(flavor, make_graph_ctpc_pid(*this, Cluster{},dv, pcts));
    }

    if (flavor == "relaxed") {
        return this->give_graph(flavor, make_graph_relaxed(*this, dv, pcts));
    }
    if (flavor == "relaxed_fast") {
        // doc 78 round 2: busy-cluster lazy-walk variant (make_graphs.h).
        return this->give_graph(flavor, make_graph_relaxed_fast(*this, dv, pcts));
    }
    if (flavor == "ctpc_fast") {
        // doc 79 round 2: busy-cluster lazy-walk variant of ctpc (make_graphs.h).
        return this->give_graph(flavor, make_graph_ctpc_fast(*this, dv, pcts));
    }
    if (flavor == "relaxed_pid") {
        return this->give_graph(flavor, make_graph_relaxed_pid(*this, dv, pcts));
    }
    if (flavor == "relaxed_strict") {
        return this->give_graph(flavor, make_graph_relaxed_strict(*this, dv, pcts));
    }
    if (flavor == "relaxed_strict_img") {
        return this->give_graph(flavor, make_graph_relaxed_strict_img(*this, dv, pcts));
    }
    if (flavor == "relaxed_strict_img_2d") {
        return this->give_graph(flavor, make_graph_relaxed_strict_img_2d(*this, dv, pcts));
    }
    if (flavor == "relaxed_strict_img_2d_wfloor") {
        return this->give_graph(flavor, make_graph_relaxed_strict_img_2d_wfloor(*this, dv, pcts));
    }
    if (flavor == "relaxed_strict_img_2d_rescue") {
        return this->give_graph(flavor, make_graph_relaxed_strict_img_2d_rescue(*this, dv, pcts));
    }
    if (flavor == "relaxed_strict_img_2d_rescue_long") {
        return this->give_graph(flavor, make_graph_relaxed_strict_img_2d_rescue_long(*this, dv, pcts));
    }
    if (flavor == "relaxed_strict_img_2d_rescue_long2") {
        return this->give_graph(flavor, make_graph_relaxed_strict_img_2d_rescue_long2(*this, dv, pcts));
    }
    if (flavor == "relaxed_strict_img_2d_rescue_long_wtrack") {
        return this->give_graph(flavor, make_graph_relaxed_strict_img_2d_rescue_long_wtrack(*this, dv, pcts));
    }
    // doc clus/connect-graph-strict-perf round 2: same connector, busy-gated
    // lazy walk (RelaxedFastCfg defaults).  Distinct name => a job that does
    // not select it is byte-identical by construction.
    if (flavor == "relaxed_strict_img_2d_rescue_long_wtrack_fast") {
        return this->give_graph(flavor, make_graph_relaxed_strict_img_2d_rescue_long_wtrack_fast(*this, dv, pcts));
    }

    // Do a hail mary, maybe user made a mistake by passing dv/pcts and really
    // wants a flavor that we can make implicitly.
    return find_graph(flavor);
}


const Facade::Cluster::graph_type& Facade::Cluster::find_graph(
    const std::string& flavor,
    const Cluster& ref_cluster,
    IDetectorVolumes::pointer dv, 
    IPCTransformSet::pointer pcts) const
{
    return const_cast<const graph_type&>(const_cast<Cluster*>(this)->find_graph(flavor, ref_cluster, dv, pcts));
}

Facade::Cluster::graph_type& Facade::Cluster::find_graph(
    const std::string& flavor,
    const Cluster& ref_cluster,
    IDetectorVolumes::pointer dv, 
    IPCTransformSet::pointer pcts)
{
    if (this->has_graph(flavor)) {
        return get_graph(flavor);
    }

    // Factory of known graph flavors relying on detector info:
     if (flavor == "ctpc") {
        return this->give_graph(flavor, make_graph_ctpc(*this, dv, pcts));
    }
    if (flavor == "ctpc_ref_pid") {
        return this->give_graph(flavor, make_graph_ctpc_pid(*this, ref_cluster, dv, pcts));
    }
    if (flavor == "relaxed") {
        return this->give_graph(flavor, make_graph_relaxed(*this, dv, pcts));
    }
    if (flavor == "relaxed_fast") {
        // doc 78 round 2: busy-cluster lazy-walk variant (make_graphs.h).
        return this->give_graph(flavor, make_graph_relaxed_fast(*this, dv, pcts));
    }
    if (flavor == "ctpc_fast") {
        // doc 79 round 2: busy-cluster lazy-walk variant of ctpc (make_graphs.h).
        return this->give_graph(flavor, make_graph_ctpc_fast(*this, dv, pcts));
    }
    if (flavor == "relaxed_pid") {
        return this->give_graph(flavor, make_graph_relaxed_pid(*this, dv, pcts));
    }
    if (flavor == "relaxed_strict") {
        return this->give_graph(flavor, make_graph_relaxed_strict(*this, dv, pcts));
    }
    if (flavor == "relaxed_strict_img") {
        return this->give_graph(flavor, make_graph_relaxed_strict_img(*this, dv, pcts));
    }
    if (flavor == "relaxed_strict_img_2d") {
        return this->give_graph(flavor, make_graph_relaxed_strict_img_2d(*this, dv, pcts));
    }
    if (flavor == "relaxed_strict_img_2d_wfloor") {
        return this->give_graph(flavor, make_graph_relaxed_strict_img_2d_wfloor(*this, dv, pcts));
    }
    if (flavor == "relaxed_strict_img_2d_rescue") {
        return this->give_graph(flavor, make_graph_relaxed_strict_img_2d_rescue(*this, dv, pcts));
    }
    if (flavor == "relaxed_strict_img_2d_rescue_long") {
        return this->give_graph(flavor, make_graph_relaxed_strict_img_2d_rescue_long(*this, dv, pcts));
    }
    if (flavor == "relaxed_strict_img_2d_rescue_long2") {
        return this->give_graph(flavor, make_graph_relaxed_strict_img_2d_rescue_long2(*this, dv, pcts));
    }
    if (flavor == "relaxed_strict_img_2d_rescue_long_wtrack") {
        return this->give_graph(flavor, make_graph_relaxed_strict_img_2d_rescue_long_wtrack(*this, dv, pcts));
    }
    // doc clus/connect-graph-strict-perf round 2: same connector, busy-gated
    // lazy walk (RelaxedFastCfg defaults).  Distinct name => a job that does
    // not select it is byte-identical by construction.
    if (flavor == "relaxed_strict_img_2d_rescue_long_wtrack_fast") {
        return this->give_graph(flavor, make_graph_relaxed_strict_img_2d_rescue_long_wtrack_fast(*this, dv, pcts));
    }

    // Do a hail mary, maybe user made a mistake by passing dv/pcts and really
    // wants a flavor that we can make implicitly.
    return find_graph(flavor);
}



const GraphAlgorithms& Facade::Cluster::graph_algorithms(const std::string& flavor) const
{
    auto it = m_galgs.find(flavor);
    if (it != m_galgs.end()) {
        return it->second;      // we have it already
    }

    if (this->has_graph(flavor)) {    // if graph exists, make the GA
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(get_graph(flavor)));
        return got.first->second;
    }
        
    // We failed to find an existing graph of the given flavor, but we there are
    // some flavors we know how to construct on the fly:

    if (flavor == "basic") {
        // we are caching, so const cast is "okay".
        auto& gr = const_cast<Cluster*>(this)->give_graph(flavor, make_graph_basic(*this));
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(gr));
        return got.first->second;
    }

    if (flavor == "basic_pid") {
        auto& gr = const_cast<Cluster*>(this)->give_graph(flavor, make_graph_basic_pid(*this));
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(gr));
        return got.first->second;
    }

    // We did our best....
    raise<KeyError>("unknown graph flavor " + flavor);
    std::terminate(); // this is here mostly to quell compiler warnings about not returning a value.
}

const GraphAlgorithms& Facade::Cluster::graph_algorithms(const std::string& flavor, const Cluster& ref_cluster) const
{
    auto it = m_galgs.find(flavor);
    if (it != m_galgs.end()) {
        return it->second;      // we have it already
    }

    if (this->has_graph(flavor)) {    // if graph exists, make the GA
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(get_graph(flavor)));
        return got.first->second;
    }
        
    // We failed to find an existing graph of the given flavor, but we there are
    // some flavors we know how to construct on the fly:

    if (flavor == "basic") {
        // we are caching, so const cast is "okay".
        auto& gr = const_cast<Cluster*>(this)->give_graph(flavor, make_graph_basic(*this));
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(gr));
        return got.first->second;
    }

    if (flavor == "basic_ref_pid") {
        auto& gr = const_cast<Cluster*>(this)->give_graph(flavor, make_graph_basic_pid(*this, ref_cluster));
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(gr));
        return got.first->second;
    }

    // We did our best....
    raise<KeyError>("unknown graph flavor " + flavor);
    std::terminate(); // this is here mostly to quell compiler warnings about not returning a value.
}

const GraphAlgorithms& Facade::Cluster::graph_algorithms(const std::string& flavor,
                                                                   IDetectorVolumes::pointer dv, 
                                                                   IPCTransformSet::pointer pcts) const
{
    auto it = m_galgs.find(flavor);
    if (it != m_galgs.end()) {
        return it->second;
    }

    // Factory of known graph flavors relying on detector info:

    if (flavor == "ctpc") {
        auto& gr = const_cast<Cluster*>(this)->give_graph(flavor, make_graph_ctpc(*this, dv, pcts));
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(gr));
        return got.first->second;
    }

    if (flavor == "ctpc_pid") {
        auto& gr = const_cast<Cluster*>(this)->give_graph(flavor, make_graph_ctpc_pid(*this, Cluster{}, dv, pcts));
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(gr));
        return got.first->second;
    }

    if (flavor == "relaxed") {
        auto& gr = const_cast<Cluster*>(this)->give_graph(flavor, make_graph_relaxed(*this, dv, pcts));
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(gr));
        return got.first->second;
    }

    if (flavor == "relaxed_fast") {
        // doc 78 round 2: busy-cluster lazy-walk variant (make_graphs.h).
        auto& gr = const_cast<Cluster*>(this)->give_graph(flavor, make_graph_relaxed_fast(*this, dv, pcts));
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(gr));
        return got.first->second;
    }

    if (flavor == "ctpc_fast") {
        // doc 79 round 2: busy-cluster lazy-walk variant of ctpc (make_graphs.h).
        auto& gr = const_cast<Cluster*>(this)->give_graph(flavor, make_graph_ctpc_fast(*this, dv, pcts));
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(gr));
        return got.first->second;
    }

    if (flavor == "relaxed_pid") {
        auto& gr = const_cast<Cluster*>(this)->give_graph(flavor, make_graph_relaxed_pid(*this, dv, pcts));
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(gr));
        return got.first->second;
    }

    if (flavor == "relaxed_strict") {
        auto& gr = const_cast<Cluster*>(this)->give_graph(flavor, make_graph_relaxed_strict(*this, dv, pcts));
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(gr));
        return got.first->second;
    }

    if (flavor == "relaxed_strict_img") {
        auto& gr = const_cast<Cluster*>(this)->give_graph(flavor, make_graph_relaxed_strict_img(*this, dv, pcts));
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(gr));
        return got.first->second;
    }
    if (flavor == "relaxed_strict_img_2d") {
        auto& gr = const_cast<Cluster*>(this)->give_graph(flavor, make_graph_relaxed_strict_img_2d(*this, dv, pcts));
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(gr));
        return got.first->second;
    }
    if (flavor == "relaxed_strict_img_2d_wfloor") {
        auto& gr = const_cast<Cluster*>(this)->give_graph(flavor, make_graph_relaxed_strict_img_2d_wfloor(*this, dv, pcts));
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(gr));
        return got.first->second;
    }
    if (flavor == "relaxed_strict_img_2d_rescue") {
        auto& gr = const_cast<Cluster*>(this)->give_graph(flavor, make_graph_relaxed_strict_img_2d_rescue(*this, dv, pcts));
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(gr));
        return got.first->second;
    }
    if (flavor == "relaxed_strict_img_2d_rescue_long") {
        auto& gr = const_cast<Cluster*>(this)->give_graph(flavor, make_graph_relaxed_strict_img_2d_rescue_long(*this, dv, pcts));
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(gr));
        return got.first->second;
    }
    if (flavor == "relaxed_strict_img_2d_rescue_long2") {
        auto& gr = const_cast<Cluster*>(this)->give_graph(flavor, make_graph_relaxed_strict_img_2d_rescue_long2(*this, dv, pcts));
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(gr));
        return got.first->second;
    }
    if (flavor == "relaxed_strict_img_2d_rescue_long_wtrack") {
        auto& gr = const_cast<Cluster*>(this)->give_graph(flavor, make_graph_relaxed_strict_img_2d_rescue_long_wtrack(*this, dv, pcts));
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(gr));
        return got.first->second;
    }
    // doc clus/connect-graph-strict-perf round 2 (see above).
    if (flavor == "relaxed_strict_img_2d_rescue_long_wtrack_fast") {
        auto& gr = const_cast<Cluster*>(this)->give_graph(flavor, make_graph_relaxed_strict_img_2d_rescue_long_wtrack_fast(*this, dv, pcts));
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(gr));
        return got.first->second;
    }

    // Do a hail mary, maybe user made a mistake by passing dv/pcts and really
    // wants a flavor that we can make implicitly.
    return graph_algorithms(flavor);
}

const GraphAlgorithms& Facade::Cluster::graph_algorithms(const std::string& flavor,
    const Cluster& ref_cluster,
                                                                   IDetectorVolumes::pointer dv, 
                                                                   IPCTransformSet::pointer pcts) const
{
    auto it = m_galgs.find(flavor);
    if (it != m_galgs.end()) {
        return it->second;
    }

    // Factory of known graph flavors relying on detector info:

    if (flavor == "ctpc") {
        auto& gr = const_cast<Cluster*>(this)->give_graph(flavor, make_graph_ctpc(*this, dv, pcts));
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(gr));
        return got.first->second;
    }

    if (flavor == "ctpc_ref_pid") {
        auto& gr = const_cast<Cluster*>(this)->give_graph(flavor, make_graph_ctpc_pid(*this, ref_cluster, dv, pcts));
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(gr));
        return got.first->second;
    }

    if (flavor == "relaxed") {
        auto& gr = const_cast<Cluster*>(this)->give_graph(flavor, make_graph_relaxed(*this, dv, pcts));
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(gr));
        return got.first->second;
    }

    if (flavor == "relaxed_fast") {
        // doc 78 round 2: busy-cluster lazy-walk variant (make_graphs.h).
        auto& gr = const_cast<Cluster*>(this)->give_graph(flavor, make_graph_relaxed_fast(*this, dv, pcts));
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(gr));
        return got.first->second;
    }

    if (flavor == "ctpc_fast") {
        // doc 79 round 2: busy-cluster lazy-walk variant of ctpc (make_graphs.h).
        auto& gr = const_cast<Cluster*>(this)->give_graph(flavor, make_graph_ctpc_fast(*this, dv, pcts));
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(gr));
        return got.first->second;
    }

    if (flavor == "relaxed_pid") {
        auto& gr = const_cast<Cluster*>(this)->give_graph(flavor, make_graph_relaxed_pid(*this, dv, pcts));
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(gr));
        return got.first->second;
    }

    if (flavor == "relaxed_strict") {
        auto& gr = const_cast<Cluster*>(this)->give_graph(flavor, make_graph_relaxed_strict(*this, dv, pcts));
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(gr));
        return got.first->second;
    }

    if (flavor == "relaxed_strict_img") {
        auto& gr = const_cast<Cluster*>(this)->give_graph(flavor, make_graph_relaxed_strict_img(*this, dv, pcts));
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(gr));
        return got.first->second;
    }
    if (flavor == "relaxed_strict_img_2d") {
        auto& gr = const_cast<Cluster*>(this)->give_graph(flavor, make_graph_relaxed_strict_img_2d(*this, dv, pcts));
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(gr));
        return got.first->second;
    }
    if (flavor == "relaxed_strict_img_2d_wfloor") {
        auto& gr = const_cast<Cluster*>(this)->give_graph(flavor, make_graph_relaxed_strict_img_2d_wfloor(*this, dv, pcts));
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(gr));
        return got.first->second;
    }
    if (flavor == "relaxed_strict_img_2d_rescue") {
        auto& gr = const_cast<Cluster*>(this)->give_graph(flavor, make_graph_relaxed_strict_img_2d_rescue(*this, dv, pcts));
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(gr));
        return got.first->second;
    }
    if (flavor == "relaxed_strict_img_2d_rescue_long") {
        auto& gr = const_cast<Cluster*>(this)->give_graph(flavor, make_graph_relaxed_strict_img_2d_rescue_long(*this, dv, pcts));
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(gr));
        return got.first->second;
    }
    if (flavor == "relaxed_strict_img_2d_rescue_long2") {
        auto& gr = const_cast<Cluster*>(this)->give_graph(flavor, make_graph_relaxed_strict_img_2d_rescue_long2(*this, dv, pcts));
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(gr));
        return got.first->second;
    }
    if (flavor == "relaxed_strict_img_2d_rescue_long_wtrack") {
        auto& gr = const_cast<Cluster*>(this)->give_graph(flavor, make_graph_relaxed_strict_img_2d_rescue_long_wtrack(*this, dv, pcts));
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(gr));
        return got.first->second;
    }
    // doc clus/connect-graph-strict-perf round 2 (see above).
    if (flavor == "relaxed_strict_img_2d_rescue_long_wtrack_fast") {
        auto& gr = const_cast<Cluster*>(this)->give_graph(flavor, make_graph_relaxed_strict_img_2d_rescue_long_wtrack_fast(*this, dv, pcts));
        auto got = m_galgs.emplace(flavor, GraphAlgorithms(gr));
        return got.first->second;
    }

    // Do a hail mary, maybe user made a mistake by passing dv/pcts and really
    // wants a flavor that we can make implicitly.
    return graph_algorithms(flavor);
}


// These methods implement the cache management functionality

void Facade::Cluster::clear_graph_algorithms_cache(const std::string& graph_name)
{
    auto it = m_galgs.find(graph_name);
    if (it != m_galgs.end()) {
        it->second.clear_cache();
        SPDLOG_LOGGER_TRACE(s_log,"Cleared cache for GraphAlgorithms '{}'", graph_name);
    }
}

void Facade::Cluster::remove_graph_algorithms(const std::string& graph_name)
{
    auto it = m_galgs.find(graph_name);
    if (it != m_galgs.end()) {
        m_galgs.erase(it);
        SPDLOG_LOGGER_TRACE(s_log,"Removed GraphAlgorithms '{}'", graph_name);
    }
}

void Facade::Cluster::clear_all_graph_algorithms_caches()
{
    for (auto& [name, ga] : m_galgs) {
        ga.clear_cache();
    }
    SPDLOG_LOGGER_TRACE(s_log,"Cleared all GraphAlgorithms caches");
}

std::vector<std::string> Facade::Cluster::get_cached_graph_algorithms() const
{
    std::vector<std::string> names;
    names.reserve(m_galgs.size());
    for (const auto& [name, ga] : m_galgs) {
        names.push_back(name);
    }
    return names;
}


// ne' examine_graph
std::vector<int> Cluster::connected_blobs(IDetectorVolumes::pointer dv, IPCTransformSet::pointer pcts, const std::string& flavor) const 
{
    const auto& ga = graph_algorithms(flavor, dv, pcts);
    const auto& component = ga.connected_components();

    // Create mapping from blob indices to component groups
    std::vector<int> b2groupid(nchildren(), -1);
    
    // For each point in the graph
    for (size_t i = 0; i < component.size(); ++i) {
        // Get the blob index for this point
        const int bind = kd3d().major_index(i);
        // Map the blob to its component
        b2groupid.at(bind) = (int)component[i];
    }

    return b2groupid;
}


std::vector<std::vector<geo_point_t>> Cluster::get_extreme_wcps(const Cluster* reference_cluster) const
{
    std::vector<std::vector<geo_point_t>> out_vec_wcps;
    
    if (npoints() == 0) {
        return out_vec_wcps;
    }
    
    // Create list of valid point indices based on spatial filtering
    // This directly corresponds to prototype's all_indices creation
    std::vector<size_t> valid_indices;
    
    if (reference_cluster == nullptr) {
        // No filtering - use all points (equivalent to old_time_mcells_map==0)
        for (int i = 0; i < npoints(); ++i) {
            valid_indices.push_back(i);
        }
    } else {
        // Get reference cluster's time_blob_map (equivalent to old_time_mcells_map)
        const auto& ref_time_blob_map = reference_cluster->time_blob_map();
        
        // Filter points based on spatial relationship with reference cluster
        // This implements the exact same logic as prototype's old_time_mcells_map filtering
        for (int i = 0; i < npoints(); ++i) {
            if (is_point_spatially_related_to_time_blobs(i, ref_time_blob_map, false)) {
                valid_indices.push_back(i);
            }
        }
    }
    
    if (valid_indices.empty()) {
        return out_vec_wcps;
    }
    
    // Get main axis and ensure consistent direction (y>0)
    // Equivalent to prototype's Calc_PCA() and get_PCA_axis(0)
    geo_point_t main_axis = get_pca().axis.at(0);
    if (main_axis.y() < 0) {
        main_axis = main_axis * -1;
    }
    
    // Find 8 extreme points: 2 along main axis + 6 along coordinate axes
    // Equivalent to prototype's wcps[8] array
    geo_point_t extreme_points[8];
    std::vector<double> extreme_values(8);  // Track the extreme values for comparison
    bool initialized = false;
    

    
    // Scan through all valid points to find extremes
    // Equivalent to prototype's scanning loop through all_indices
    for (size_t idx : valid_indices) {
        if (is_point_excluded(idx)) continue;

        geo_point_t current_point = point3d(idx);

         if (!initialized) {
            // Initialize all extreme points to the first valid point
            for (int i = 0; i < 8; ++i) {
                extreme_points[i] = current_point;
            }
            
            // Initialize extreme values
            extreme_values[0] = extreme_values[1] = current_point.dot(main_axis);  // main axis projections
            extreme_values[2] = extreme_values[3] = current_point.y();            // Y values
            extreme_values[4] = extreme_values[5] = current_point.z();            // Z values  
            extreme_values[6] = extreme_values[7] = current_point.x();            // X values
            
            initialized = true;
            continue;
        }
        
        // Main axis extremes (along PCA axis)
        double main_projection = current_point.dot(main_axis);
        if (main_projection > extreme_values[0]) {
            extreme_points[0] = current_point;  // high along main axis
            extreme_values[0] = main_projection;
        }
        if (main_projection < extreme_values[1]) {
            extreme_points[1] = current_point;  // low along main axis
            extreme_values[1] = main_projection;
        }
        
        // Y-axis extremes (top/bottom)
        if (current_point.y() > extreme_values[2]) {
            extreme_points[2] = current_point;  // highest Y
            extreme_values[2] = current_point.y();
        }
        if (current_point.y() < extreme_values[3]) {
            extreme_points[3] = current_point;  // lowest Y
            extreme_values[3] = current_point.y();
        }
        
        // Z-axis extremes (front/back)
        if (current_point.z() > extreme_values[4]) {
            extreme_points[4] = current_point;  // furthest Z
            extreme_values[4] = current_point.z();
        }
        if (current_point.z() < extreme_values[5]) {
            extreme_points[5] = current_point;  // nearest Z
            extreme_values[5] = current_point.z();
        }
        
        // X-axis extremes (earliest/latest)
        if (current_point.x() > extreme_values[6]) {
            extreme_points[6] = current_point;  // latest X
            extreme_values[6] = current_point.x();
        }
        if (current_point.x() < extreme_values[7]) {
            extreme_points[7] = current_point;  // earliest X
            extreme_values[7] = current_point.x();
        }
    }

    if (!initialized) {
        return std::vector<std::vector<geo_point_t>>();  // No valid points found
    }
    
    // Group the extreme points into result vectors
    // Following the prototype's grouping strategy exactly
    
    // First extreme along the main axis
    std::vector<geo_point_t> main_axis_high;
    main_axis_high.push_back(extreme_points[0]);
    out_vec_wcps.push_back(main_axis_high);
    
    // Second extreme along the main axis  
    std::vector<geo_point_t> main_axis_low;
    main_axis_low.push_back(extreme_points[1]);
    out_vec_wcps.push_back(main_axis_low);
    
    // Add other extremes if they are significantly different from main axis extremes
    // This prevents duplicate points in the output (same as prototype logic)
    const double min_separation = 5.0 * units::cm;  // Minimum distance to be considered distinct
    
    for (int i = 2; i < 8; i++) {
        bool is_distinct = true;
        
        // Check if this extreme is too close to already added points
        for (auto& added_group : out_vec_wcps) {
            double distance = (extreme_points[i] - added_group[0]).magnitude();
            if (distance < min_separation) {
                added_group.push_back(extreme_points[i]);  // Add to existing group
                is_distinct = false;
                break;
            }
            
            if (!is_distinct) break;
        }
        
        // If distinct enough, add as a new extreme group
        if (is_distinct) {
            std::vector<geo_point_t> coord_extreme;
            coord_extreme.push_back(extreme_points[i]);
            out_vec_wcps.push_back(coord_extreme);
        }
    }
    
    return out_vec_wcps;
}
// Updated is_point_spatially_related_to_time_blobs to match prototype exactly
bool Cluster::is_point_spatially_related_to_time_blobs(
    size_t point_index,
    const time_blob_map_t& ref_time_blob_map,
    bool flag_nearby_timeslice,
    int wire_tol,
    int slice_stride
) const {
    
    // Get current point's time slice information
    // Equivalent to: int time_slice = cloud.pts[i].mcell->GetTimeSlice();
    const Blob* current_blob = blob_with_point(point_index);
    auto wpid = current_blob->wpid();
    auto apa = wpid.apa();
    auto face = wpid.face();
    int current_time_slice = current_blob->slice_index_min();
    
    // Check ONLY current time slice (exact prototype logic, no ±1 offset)
    // This is the exact prototype logic:
    // if (old_time_mcells_map->find(time_slice)!=old_time_mcells_map->end())
    //  tbm[wpid.apa()][wpid.face()][blob->slice_index_min()].insert(blob);
        
    auto apa_it = ref_time_blob_map.find(apa);
    if (apa_it == ref_time_blob_map.end()) return false;

    auto face_it = apa_it->second.find(face);
    if (face_it == apa_it->second.end()) return false;

    auto time_it = face_it->second.find(current_time_slice);
    if (time_it != face_it->second.end()) {

        // Iterate through apa/face maps in this time slice
        // time_blob_map_t is std::map<int, std::map<int, std::map<int, BlobSet>>>
        // Structure: apa -> face -> time -> blobset
        // Now iterate through blobs in the BlobSet
        for (const Blob* ref_blob : time_it->second) {
            
                //  std::cout << "Test: " << point_index << " " << ref_blob->u_wire_index_min() << " " << ref_blob->u_wire_index_max() << " "
                //         << ref_blob->v_wire_index_min() << " " << ref_blob->v_wire_index_max() << " "
                //         << ref_blob->w_wire_index_min() << " " << ref_blob->w_wire_index_max() << std::endl;

            // if (flag_nearby_timeslice)
            //    std::cout << wire_index(point_index, 0) << " " << wire_index(point_index, 1) << " " << wire_index(point_index, 2) << " "
            //              << ref_blob->u_wire_index_min() << " " << ref_blob->u_wire_index_max() << " "
            //              << ref_blob->v_wire_index_min() << " " << ref_blob->v_wire_index_max() << " "
            //              << ref_blob->w_wire_index_min() << " " << ref_blob->w_wire_index_max() << " " 
            //              << check_wire_ranges_match(point_index, ref_blob) << std::endl;

           


            if (check_wire_ranges_match(point_index, ref_blob, wire_tol)) {
                return true;  // Equivalent to flag_add = true; break;
            }
        }
    }

    if (flag_nearby_timeslice) {
        // Check adjacent time slices if flag_nearby_timeslice is true.
        // Equivalent to: if (old_time_mcells_map->find(time_slice-1)!=old_time_mcells_map->end())
        // and old_time_mcells_map->find(time_slice+1)!=old_time_mcells_map->end()
        //
        // The prototype's map is keyed by SLICE NUMBER, so its +-1 is the
        // neighbouring slice.  This map is keyed by blob->slice_index_min(),
        // which is in TICKS (Facade_Blob.h "unit: tick"), and slice starts are
        // one nticks-per-slice apart.  So slice_stride must be that tick span
        // for this branch to resolve at all; the default of 1 reproduces the
        // historical behaviour, in which it never does.  See doc pr/29 D12 and
        // the caller in SteinerGrapher::filter_by_reference_cluster.
        const int stride = slice_stride > 0 ? slice_stride : 1;
        for (int offset : {-stride, stride}) {
            int adjacent_time_slice = current_time_slice + offset;
            auto time_it_adj = face_it->second.find(adjacent_time_slice);
            if (time_it_adj != face_it->second.end()) {
                for (const Blob* ref_blob : time_it_adj->second) {
                    if (check_wire_ranges_match(point_index, ref_blob, wire_tol)) {
                        return true;  // Equivalent to flag_add = true; break;
                    }
                }
            }
        }
    }

    // if (flag_nearby_timeslice) {
    //     std::cout << "No match found " << wire_index(point_index, 0) << " " << wire_index(point_index, 1) << " " << wire_index(point_index, 2) << " " << std::endl;
    // }

    return false;  // Equivalent to flag_add remains false
}

// Updated check_wire_ranges_match to match prototype exactly
bool Cluster::check_wire_ranges_match(size_t point_index, const Blob* ref_blob,
                                      int wire_tol) const
{
    try {
        // Get current point's wire indices (equivalent to cloud.pts[i].index_u, index_v, index_w)
        int current_wire_u = wire_index(point_index, 0);  // U plane
        int current_wire_v = wire_index(point_index, 1);  // V plane  
        int current_wire_w = wire_index(point_index, 2);  // W plane
        
        // Get reference blob's wire ranges (exact prototype logic, no tolerance)
        // Equivalent to: 
        // int u1_low_index = mcell->get_uwires().front()->index();
        // int u1_high_index = mcell->get_uwires().back()->index();
        int u_min = ref_blob->u_wire_index_min();
        int u_max = ref_blob->u_wire_index_max();
        int v_min = ref_blob->v_wire_index_min();
        int v_max = ref_blob->v_wire_index_max();
        int w_min = ref_blob->w_wire_index_min();
        int w_max = ref_blob->w_wire_index_max();
        


        // Apply the caller's slack.  wire_tol == 0 (the default, and what
        // get_extreme_wcps wants) leaves the bounds untouched, so that path is
        // bit-for-bit what it was before this parameter existed.
        //
        // THE CONVENTION TRAP, spelled out because it is invisible in a diff.
        // Blob ranges here are half-open [min, max); the prototype's are
        // inclusive [low, high] with high == max - 1.  The prototype's slack of
        // one wire is
        //     index <= high + 1   and   index >= low - 1
        // which, substituting high = max - 1 and low = min, is
        //     index <  max + 1    and   index >= min - 1
        // i.e. the HIGH bound gains exactly wire_tol, the same as the low bound
        // loses.  Writing `<= max + wire_tol` instead would be one wire too
        // loose on the high side only -- an asymmetric band, and the mistake
        // this comment exists to prevent.  See CLAUDE.md M7 and doc pr/29 D1.
        u_min -= wire_tol;  u_max += wire_tol;
        v_min -= wire_tol;  v_max += wire_tol;
        w_min -= wire_tol;  w_max += wire_tol;

        // Check if current point's wire indices fall within ALL THREE ranges
        // This is the exact prototype condition (with wire_tol == 0):
        // if (cloud.pts[i].index_u <= u1_high_index && cloud.pts[i].index_u >= u1_low_index &&
        //     cloud.pts[i].index_v <= v1_high_index && cloud.pts[i].index_v >= v1_low_index &&
        //     cloud.pts[i].index_w <= w1_high_index && cloud.pts[i].index_w >= w1_low_index)
        if (current_wire_u >= u_min && current_wire_u < u_max &&
            current_wire_v >= v_min && current_wire_v < v_max &&
            current_wire_w >= w_min && current_wire_w < w_max) {
            return true;  // Equivalent to flag_add = true; break;
        }

    } catch (...) {
        // If wire information is not available, continue
    }
    
    return false;
}


std::pair<int, int> Cluster::get_two_boundary_steiner_graph_idx(const std::string& steiner_graph_name, const std::string& steiner_pc_name, bool flag_cosmic) const{
    if (!has_pc(steiner_pc_name)) {
        throw std::runtime_error("Steiner point cloud not found");
    }
    auto& steiner_pc = get_pc(steiner_pc_name);
    const auto& coords = get_default_scope().coords;
    // An EMPTY steiner point cloud carries no arrays at all (Dataset::get
    // returns null) -- report it as the empty-cloud error below instead of
    // dereferencing null (segfault seen on SBND MC evt 11, whose main cluster
    // yields zero steiner points).
    const auto xa = steiner_pc.get(coords.at(0));
    const auto ya = steiner_pc.get(coords.at(1));
    const auto za = steiner_pc.get(coords.at(2));
    const auto fa = steiner_pc.get("flag_steiner_terminal");
    if (!xa || !ya || !za || !fa) {
        throw std::runtime_error("Empty Steiner point cloud");
    }
    const auto& x_coords = xa->elements<double>();
    const auto& y_coords = ya->elements<double>();
    const auto& z_coords = za->elements<double>();
    const auto& flag_terminal = fa->elements<int>();

    const size_t npts = x_coords.size();
    if (npts == 0) {
        throw std::runtime_error("Empty Steiner point cloud");
    }
    if (npts == 1) {
        return std::make_pair(0, 0);
    }

    // Step 1: use the existing physics-based boundary scoring (regular PC) to find
    // the two best boundary positions.  This replicates the prototype's scoring:
    //   score = |x_diff|/(2.22 mm) + ncount_live_U + ncount_live_V + ncount_live_W
    // which accounts for drift separation and dead-wire regions — information that
    // is not available per Steiner-PC point.
    auto pair_points = get_two_boundary_wcps(flag_cosmic);

    // Step 2: snap each physics-scored boundary position to the nearest Steiner
    // terminal.  Terminals are the original cluster data points (mcell != null in
    // the prototype); intermediate Steiner nodes are auxiliary connectivity points
    // that should not be used as track endpoints.
    // We scan all Steiner points once; the Steiner PC is typically small (O(100)).
    auto nearest_terminal_idx = [&](const geo_point_t& target) -> int {
        double best_d2 = std::numeric_limits<double>::max();
        int best_idx = -1;
        for (size_t i = 0; i < npts; ++i) {
            if (!flag_terminal[i]) continue;
            double dx = x_coords[i] - target.x();
            double dy = y_coords[i] - target.y();
            double dz = z_coords[i] - target.z();
            double d2 = dx*dx + dy*dy + dz*dz;
            if (d2 < best_d2) { best_d2 = d2; best_idx = static_cast<int>(i); }
        }
        if (best_idx >= 0) return best_idx;
        // Fallback: no terminals found — return nearest Steiner point of any kind
        for (size_t i = 0; i < npts; ++i) {
            double dx = x_coords[i] - target.x();
            double dy = y_coords[i] - target.y();
            double dz = z_coords[i] - target.z();
            double d2 = dx*dx + dy*dy + dz*dz;
            if (d2 < best_d2) { best_d2 = d2; best_idx = static_cast<int>(i); }
        }
        return (best_idx >= 0) ? best_idx : 0;
    };

    int idx1 = nearest_terminal_idx(pair_points.first);
    int idx2 = nearest_terminal_idx(pair_points.second);

    // If both snapped to the same terminal (degenerate cluster), return 0 and 1
    if (idx1 == idx2 && npts > 1) {
        idx2 = (idx1 == 0) ? 1 : 0;
    }

    return std::make_pair(idx1, idx2);
}


std::pair<geo_point_t, geo_point_t> Cluster::get_two_boundary_wcps(bool flag_cosmic) const 
{
    // Early exit for an EMPTY cluster (doc pdvd/25 M3): a retile can yield a
    // cluster with no points (PDVD run 039252 evt 4, a protect_bundle
    // fragment); point3d(0) on it threw std::out_of_range and aborted the
    // job.  A defined, degenerate answer lets the caller decide.
    if (npoints() == 0) {
        return std::make_pair(geo_point_t(0, 0, 0), geo_point_t(0, 0, 0));
    }
    // Early exit for single point
    if (npoints() <= 1) {
        geo_point_t single_point = point3d(0);
        return std::make_pair(single_point, single_point);
    }
    
    // Get PCA info
    const auto& pca = get_pca();
    geo_vector_t main_axis = pca.axis.at(0);
    geo_vector_t second_axis = pca.axis.at(1);
    

    // Use maps to store 14 extreme points, their indices, and values for each (apa, face) pair
    using ApaFace = std::pair<int, int>; // apa, face
    std::map<ApaFace, std::array<geo_point_t, 14>> extreme_points_map;
    std::map<ApaFace, std::array<int, 14>> extreme_point_indices_map;
    std::map<ApaFace, std::array<double, 14>> extreme_values_map;
    std::map<ApaFace, bool> initialized_map;
    std::map<ApaFace, std::pair<geo_point_t, geo_point_t>> boundary_points_map;


    // find all the wpids ...
    // Get unique wpids from wpids_blob()
    std::vector<WireCell::WirePlaneId> wpids_vec = wpids_blob();
    std::set<WireCell::WirePlaneId> wpids_set(wpids_vec.begin(), wpids_vec.end());
    std::vector<WireCell::WirePlaneId> wpids(wpids_set.begin(), wpids_set.end());

    for (auto& wpid : wpids) {
        auto apa = wpid.apa();
        auto face = wpid.face();

        auto key = std::make_pair(apa, face);
        if (extreme_points_map.find(key) == extreme_points_map.end()) {
            extreme_points_map[key] = {};
            extreme_point_indices_map[key] = {};
            extreme_values_map[key] = {};
            initialized_map[key] = false;
        }
    }

   


    
    // Memoize the per-blob charge estimate: estimate_total_charge() is a pure
    // function of the blob and the grouping's static CTPC data, but it walks
    // every wire of the blob through hash lookups.  Recomputing it for every
    // POINT of the blob dominated this function (doc 54 round 2).  Keyed
    // lookups only -- the map is never iterated, so pointer keys are
    // determinism-safe.
    std::unordered_map<const Blob*, double> blob_total_charge;

    // Find extreme points
    for (int i = 0; i < npoints(); i++) {
         // Skip excluded points
         if (is_point_excluded(i)) continue;

        // Get blob and check charge threshold
        const Blob* blob = blob_with_point(i);
        auto bc_it = blob_total_charge.find(blob);
        if (bc_it == blob_total_charge.end()) {
            bc_it = blob_total_charge.emplace(blob, blob->estimate_total_charge()).first;
        }
        if (bc_it->second < 1500) continue;
        auto wpid = blob->wpid();
        auto apa = wpid.apa();
        auto face = wpid.face();
        auto key = std::make_pair(apa, face);

        geo_point_t current_point = point3d(i);
        
        auto& extreme_points = extreme_points_map[key];
        auto& extreme_point_indices = extreme_point_indices_map[key];
        auto& extreme_values = extreme_values_map[key];
        bool& initialized = initialized_map[key];

        // Now you can use wpid, apa, face, and the per-(apa,face) arrays for this point.
        
        if (!initialized) {
            // Initialize all extremes to first valid point
            for (int j = 0; j < 14; j++) {
                extreme_points[j] = current_point;
                extreme_point_indices[j] = i;
            }
            // Initialize projection values
            extreme_values[0] = extreme_values[1] = current_point.dot(main_axis);
            extreme_values[2] = extreme_values[3] = current_point.dot(second_axis);
            // Initialize coordinate values
            extreme_values[4] = extreme_values[5] = current_point.x();
            extreme_values[6] = extreme_values[7] = current_point.y();
            extreme_values[8] = extreme_values[9] = current_point.z();
            // Initialize wire index values
            extreme_values[10] = extreme_values[11] = wire_index(i, 0); // U
            extreme_values[12] = extreme_values[13] = wire_index(i, 1); // V
            
            initialized = true;
            continue;
        }
        
        // Main axis projections
        double main_proj = current_point.dot(main_axis);
        if (main_proj > extreme_values[0]) {
            extreme_values[0] = main_proj;
            extreme_points[0] = current_point;
            extreme_point_indices[0] = i;
        }
        if (main_proj < extreme_values[1]) {
            extreme_values[1] = main_proj;
            extreme_points[1] = current_point;
            extreme_point_indices[1] = i;
        }
        
        // Second axis projections
        double second_proj = current_point.dot(second_axis);
        if (second_proj > extreme_values[2]) {
            extreme_values[2] = second_proj;
            extreme_points[2] = current_point;
            extreme_point_indices[2] = i;
        }
        if (second_proj < extreme_values[3]) {
            extreme_values[3] = second_proj;
            extreme_points[3] = current_point;
            extreme_point_indices[3] = i;
        }
        
        // X extremes (early/late)
        if (current_point.x() > extreme_values[4]) {
            extreme_values[4] = current_point.x();
            extreme_points[4] = current_point;
            extreme_point_indices[4] = i;
        }
        if (current_point.x() < extreme_values[5]) {
            extreme_values[5] = current_point.x();
            extreme_points[5] = current_point;
            extreme_point_indices[5] = i;
        }
        
        // Y extremes (top/bottom)
        if (current_point.y() > extreme_values[6]) {
            extreme_values[6] = current_point.y();
            extreme_points[6] = current_point;
            extreme_point_indices[6] = i;
        }
        if (current_point.y() < extreme_values[7]) {
            extreme_values[7] = current_point.y();
            extreme_points[7] = current_point;
            extreme_point_indices[7] = i;
        }
        
        // Z extremes (left/right)
        if (current_point.z() > extreme_values[8]) {
            extreme_values[8] = current_point.z();
            extreme_points[8] = current_point;
            extreme_point_indices[8] = i;
        }
        if (current_point.z() < extreme_values[9]) {
            extreme_values[9] = current_point.z();
            extreme_points[9] = current_point;
            extreme_point_indices[9] = i;
        }
        
        // U wire index extremes
        int u_wire = wire_index(i, 0);
        if (u_wire > extreme_values[10]) {
            extreme_values[10] = u_wire;
            extreme_points[10] = current_point;
            extreme_point_indices[10] = i;
        }
        if (u_wire < extreme_values[11]) {
            extreme_values[11] = u_wire;
            extreme_points[11] = current_point;
            extreme_point_indices[11] = i;
        }
        
        // V wire index extremes
        int v_wire = wire_index(i, 1);
        if (v_wire > extreme_values[12]) {
            extreme_values[12] = v_wire;
            extreme_points[12] = current_point;
            extreme_point_indices[12] = i;
        }
        if (v_wire < extreme_values[13]) {
            extreme_values[13] = v_wire;
            extreme_points[13] = current_point;
            extreme_point_indices[13] = i;
        }
    }
    
    // Get live channel sets for each plane
    auto live_u_index_map = get_live_wire_indices(0);
    auto live_v_index_map = get_live_wire_indices(1);
    auto live_w_index_map = get_live_wire_indices(2);



    // Calculate constants for distance normalization
    const Grouping* grouping = this->grouping();
    auto nticks_map = grouping->get_nticks_per_slice();
    auto drift_speed_map = grouping->get_drift_speed();
    auto tick_map = grouping->get_tick();


    for (auto & [key, extreme_points] : extreme_points_map) {
        auto apa = key.first;
        auto face = key.second;

        double nrebin = nticks_map[apa][face];
        double drift_speed = drift_speed_map[apa][face];
        double tick = tick_map[apa][face];
        double distance_norm = nrebin * tick * drift_speed;

        auto& extreme_point_indices = extreme_point_indices_map[key];
        // auto& extreme_values = extreme_values_map[key];
        // bool& initialized = initialized_map[key];

        auto& live_u_index = live_u_index_map[key];
        auto& live_v_index = live_v_index_map[key];
        auto& live_w_index = live_w_index_map[key];

        boundary_points_map[key] = std::make_pair(extreme_points[0], extreme_points[1]);
        auto& boundary_points = boundary_points_map[key];

        double boundary_value = calculate_boundary_metric(
        extreme_point_indices[0], extreme_point_indices[1],
        live_u_index, live_v_index, live_w_index,
        distance_norm, flag_cosmic);

        // Test all pairs of extreme points
        for (int i = 0; i < 14; i++) {
            for (int j = i + 1; j < 14; j++) {
                double value = calculate_boundary_metric(
                    extreme_point_indices[i], extreme_point_indices[j],
                    live_u_index, live_v_index, live_w_index,
                    distance_norm, flag_cosmic);
                
                if (value > boundary_value) {
                    boundary_value = value;
                    if (extreme_points[i].y() > extreme_points[j].y()) {
                        boundary_points.first = extreme_points[i];
                        boundary_points.second = extreme_points[j];
                    } else {
                        boundary_points.first = extreme_points[j];
                        boundary_points.second = extreme_points[i];
                    }
                }
            }
        }
        
       

    }

    // Collect all points, avoiding duplicates.  Skip (apa,face) keys that
    // never saw a qualifying point (no blob above the charge cut): their
    // extreme points are still default-constructed (0,0,0), and letting the
    // origin into the farthest-pair scan below fabricates a boundary point
    // outside the detector (SBND evt285999 main 18: the origin beat both real
    // track endpoints and, snapped to a steiner terminal, became an interior
    // "exit" that failed cluster_fc_check).
    std::vector<geo_point_t> all_points;
    for (const auto& entry : boundary_points_map) {
        if (!initialized_map[entry.first]) continue;
        all_points.push_back(entry.second.first);
        all_points.push_back(entry.second.second);
    }

    double max_dist_sq = -1;
    geo_point_t best_p1, best_p2;
    
    // Compare all pairs
    for (size_t i = 0; i < all_points.size(); ++i) {
        for (size_t j = i + 1; j < all_points.size(); ++j) {
            double dist_sq = (all_points[i] - all_points[j]).magnitude2();
            if (dist_sq > max_dist_sq) {
                max_dist_sq = dist_sq;
                best_p1 = all_points[i];
                best_p2 = all_points[j];
            }
        }
    }
    
    if (best_p1.y() < best_p2.y()) {
        std::swap(best_p1, best_p2);
    }

    return {best_p1, best_p2};
    
}




// Helper function to get live wire indices for a given plane
std::map<std::pair<int, int>, std::set<int>> Cluster::get_live_wire_indices(int plane) const
{
    using ApaFace = std::pair<int, int>; // apa, face
    std::map<ApaFace, std::set<int>> apa_face_live_indices;
    
    for (const Blob* blob : children()) {
        const Grouping* grouping = this->grouping();
        auto wpid = blob->wpid();
        int time_slice = blob->slice_index_min();
        
        // Create ApaFace key for this blob
        ApaFace apa_face_key = std::make_pair(wpid.apa(), wpid.face());
        
        int wire_min, wire_max;
        switch (plane) {
            case 0: // U plane
                wire_min = blob->u_wire_index_min();
                wire_max = blob->u_wire_index_max();
                break;
            case 1: // V plane
                wire_min = blob->v_wire_index_min();
                wire_max = blob->v_wire_index_max();
                break;
            case 2: // W plane
                wire_min = blob->w_wire_index_min();
                wire_max = blob->w_wire_index_max();
                break;
            default:
                continue;
        }
        
        // Check for bad planes using charge error threshold
        bool plane_is_bad = false;
        int dead_wire_count = 0;
        int total_wire_count = wire_max - wire_min;
        
        for (int wire_index = wire_min; wire_index < wire_max; wire_index++) {
            if (grouping->is_wire_dead(wpid.apa(), wpid.face(), plane, wire_index, time_slice) ||
                blob->get_wire_charge_error(plane, wire_index) > 1e10) {
                dead_wire_count++;
            }
        }
        
        // If more than half the wires are dead, consider the plane bad
        if (dead_wire_count > total_wire_count / 2) {
            plane_is_bad = true;
        }
        
        if (!plane_is_bad) {
            for (int wire_index = wire_min; wire_index < wire_max; wire_index++) {
                if (!grouping->is_wire_dead(wpid.apa(), wpid.face(), plane, wire_index, time_slice)) {
                    apa_face_live_indices[apa_face_key].insert(wire_index);
                }
            }
        }
    }
    
    return apa_face_live_indices;
}

// Helper function to count live channels between two wire indices (assuming everything are already with one APA/face)
int Cluster::count_live_channels_between(int wire_min, int wire_max, const std::set<int>& live_indices) const
{
    int count = 0;
    for (int wire_index = wire_min; wire_index < wire_max; wire_index++) {
        if (live_indices.find(wire_index) != live_indices.end()) {
            count++;
        }
    }
    return count;
}

// Helper function to calculate boundary metric between two points (assuming everything are already with one APA/face)
double Cluster::calculate_boundary_metric(
    int point_idx1, int point_idx2,
    const std::set<int>& live_u_index,
    const std::set<int>& live_v_index, 
    const std::set<int>& live_w_index,
    double distance_norm, bool flag_cosmic) const
{
    geo_point_t p1 = point3d(point_idx1);
    geo_point_t p2 = point3d(point_idx2);
    
    // Get wire indices for both points
    int p1_u = wire_index(point_idx1, 0);
    int p1_v = wire_index(point_idx1, 1);
    int p1_w = wire_index(point_idx1, 2);
    
    int p2_u = wire_index(point_idx2, 0);
    int p2_v = wire_index(point_idx2, 1);  
    int p2_w = wire_index(point_idx2, 2);
    
    // Count live channels between points
    int ncount_live_u = count_live_channels_between(
        std::min(p1_u, p2_u), std::max(p1_u, p2_u), live_u_index);
    int ncount_live_v = count_live_channels_between(
        std::min(p1_v, p2_v), std::max(p1_v, p2_v), live_v_index);
    int ncount_live_w = count_live_channels_between(
        std::min(p1_w, p2_w), std::max(p1_w, p2_w), live_w_index);
    
    // Calculate boundary metric
    double value;
    if (flag_cosmic) {
        value = fabs(p1.x() - p2.x()) / units::mm
            + std::abs(p1_u - p2_u) * 1.0 + ncount_live_u * 1.0
            + std::abs(p1_v - p2_v) * 1.0 + ncount_live_v * 1.0
            + std::abs(p1_w - p2_w) * 1.0 + ncount_live_w * 1.0
            + sqrt(pow(p1.x() - p2.x(), 2) + pow(p1.y() - p2.y(), 2) + pow(p1.z() - p2.z(), 2)) / units::mm;
    } else {
        value = std::abs(p1.x() - p2.x()) / distance_norm
            + std::abs(p1_u - p2_u) * 0.0 + ncount_live_u * 1.0
            + std::abs(p1_v - p2_v) * 0.0 + ncount_live_v * 1.0
            + std::abs(p1_w - p2_w) * 0.0 + ncount_live_w * 1.0;
    }
    
    return value;
}


void Cluster::build_steiner_kd_cache(const std::string& steiner_pc_name) const 
{
    // Get the steiner point cloud
    if (!has_pc(steiner_pc_name)) {
        raise<RuntimeError>("Steiner point cloud '%s' not found", steiner_pc_name);
    }
    
    auto& steiner_pc = get_pc(steiner_pc_name);
    auto& cache_ref = const_cast<ClusterCache&>(cache());
    
    // Create a MultiQuery from the dataset - this builds the k-d tree internally
    // Note: const_cast is needed because MultiQuery constructor requires non-const reference
    // but query operations don't modify the dataset
    cache_ref.steiner_kd = std::make_unique<KDTree::MultiQuery>(const_cast<PointCloud::Dataset&>(steiner_pc));
    
    const auto& coords = get_default_scope().coords;
    // Get a 3D query object for x,y,z coordinates and cache it
    cache_ref.steiner_query3d = cache_ref.steiner_kd->get<double>(coords);
    
    // Cache the name and mark as built
    cache_ref.cached_steiner_pc_name = steiner_pc_name;
    cache_ref.steiner_kd_built = true;
}

void Cluster::ensure_steiner_kd_cache(const std::string& steiner_pc_name) const 
{
    const auto& cache_ref = cache();
    
    // Check if cache is valid for this steiner_pc_name
    if (cache_ref.steiner_kd_built && cache_ref.steiner_kd && cache_ref.steiner_query3d && 
        cache_ref.cached_steiner_pc_name == steiner_pc_name) {
        return; // Cache is valid
    }
    
    // Rebuild the cache
    build_steiner_kd_cache(steiner_pc_name);
}

Cluster::steiner_kd_results_t Cluster::kd_steiner_radius(double radius_not_squared, 
                                                        const geo_point_t& query_point,
                                                        const std::string& steiner_pc_name) const 
{
    ensure_steiner_kd_cache(steiner_pc_name);
    
    const auto& cache_ref = cache();
    
    // Convert geo_point_t to std::vector<double> for the query
    std::vector<double> query_vec = {query_point.x(), query_point.y(), query_point.z()};
    
    // Perform radius query using cached query3d (note: radius expects squared radius)
    auto kd_results = cache_ref.steiner_query3d->radius(radius_not_squared * radius_not_squared, query_vec);
    
    // Convert Results<double> to std::vector<std::pair<size_t, double>>
    steiner_kd_results_t results;
    results.reserve(kd_results.index.size());
    for (size_t i = 0; i < kd_results.index.size(); ++i) {
        results.emplace_back(kd_results.index[i], kd_results.distance[i]);
    }
    
    return results;
}

Cluster::steiner_kd_results_t Cluster::kd_steiner_knn(int nnearest, 
                                                     const geo_point_t& query_point,
                                                     const std::string& steiner_pc_name) const 
{
    ensure_steiner_kd_cache(steiner_pc_name);
    
    const auto& cache_ref = cache();
    
    // Convert geo_point_t to std::vector<double> for the query
    std::vector<double> query_vec = {query_point.x(), query_point.y(), query_point.z()};
    
    // std::cout << "Performing k-NN query for " << nnearest << " nearest neighbors to point: "
    //           << query_vec[0] << ", " << query_vec[1] << ", " << query_vec[2] << std::endl;

    // Perform k-NN query using cached query3d
    auto kd_results = cache_ref.steiner_query3d->knn(nnearest, query_vec);
    
    // Convert Results<double> to std::vector<std::pair<size_t, double>>
    steiner_kd_results_t results;
    results.reserve(kd_results.index.size());
    for (size_t i = 0; i < kd_results.index.size(); ++i) {
        results.emplace_back(kd_results.index[i], kd_results.distance[i]);
    }
    
    return results;
}

std::vector<std::pair<geo_point_t, std::pair<WirePlaneId, int> >> Cluster::kd_steiner_points(const steiner_kd_results_t& res,
                                                   const std::string& steiner_pc_name) const 
{
    if (!has_pc(steiner_pc_name)) {
        raise<RuntimeError>("Steiner point cloud '%s' not found", steiner_pc_name);
    }
    
    auto& steiner_pc = get_pc(steiner_pc_name);
    const auto& scope = get_default_scope();
    auto x_array = steiner_pc.get(scope.coords.at(0));
    auto y_array = steiner_pc.get(scope.coords.at(1));
    auto z_array = steiner_pc.get(scope.coords.at(2));

    auto wpid_array = steiner_pc.get("wpid");
    auto flag_steiner_terminal_array = steiner_pc.get("flag_steiner_terminal");

    std::vector<std::pair<geo_point_t, std::pair<WirePlaneId, int> >> points;
    points.reserve(res.size());

    // std::cout << x_array->size_major() << " " << wpid_array->size_major() << " " << flag_steiner_terminal_array->size_major() << std::endl;

    for (const auto& [index, distance] : res) {
        double x = x_array->element<double>(index);
        double y = y_array->element<double>(index);
        double z = z_array->element<double>(index);
        auto wpid = wpid_array->element<WirePlaneId>(index);
        int flag_steiner_terminal = flag_steiner_terminal_array->element<int>(index);

        points.emplace_back(geo_point_t{x, y, z}, std::make_pair(wpid, flag_steiner_terminal));
    }
    
    return points;
}



// Local Variables:
// mode: c++
// c-basic-offset: 4
// End:
