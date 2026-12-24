#include "WireCellClus/Facade_Blob.h"
#include "WireCellClus/Facade_Cluster.h"
#include "WireCellClus/Facade_Grouping.h"
#include "WireCellClus/CtpcAnisoMetric.h"
#include "WireCellClus/TrackFitting.h"
#include "WireCellAux/PlaneTools.h"
#include <boost/container_hash/hash.hpp>
#include <algorithm>

using namespace WireCell;
using namespace WireCell::Clus;
using namespace WireCell::Clus::Facade;
using namespace WireCell::PointCloud;
// using WireCell::PointCloud::Dataset;
using namespace WireCell::PointCloud::Tree;  // for "Points" node value type
// using WireCell::PointCloud::Tree::named_pointclouds_t;

#include "WireCellUtil/Logging.h"
using spdlog::debug;

// #define __DEBUG__
#ifdef __DEBUG__
#define LogDebug(x) std::cout << "[yuhw]: " << __LINE__ << " : " << x << std::endl
#else
#define LogDebug(x)
#endif

std::ostream& Facade::operator<<(std::ostream& os, const Facade::Grouping& grouping)
{
    os << "<Grouping [" << (void*) &grouping << "]:" << " nclusters=" << grouping.nchildren() << ">";
    return os;
}

std::string Facade::dump(const Facade::Grouping& grouping, int level)
{
    std::stringstream ss;

    ss << grouping;
    if (level == 0) {
        return ss.str();
    }
    ss << "\n";
    size_t nc = 0;
    for (const auto* cluster : grouping.children()) {
        ss << nc++ << "\t" << *cluster << "\n";
        if (level == 1) {
            continue;
        }
        size_t nb = 0;
        for (const auto* blob : cluster->children()) {
            ss << nb++ << "\t\t" << *blob << "\n";
        }
    }
    return ss.str();
}


// static std::tuple<int, int, int> parse_dead_winds(const std::string& ds_name) {
//     int apa, face;
//     char plane;
//     // Use sscanf to extract the numbers and the plane letter.
//     // The format string must match the structure of ds_name.
//     if (std::sscanf(ds_name.c_str(), "dead_winds_a%df%dp%c", &apa, &face, &plane) != 3) {
//         throw std::runtime_error("Failed to parse string: " + ds_name);
//     }
//     // Convert the plane letter to an index.
//     int plane_index = -1;
//     switch (plane) {
//         case 'U': plane_index = 0; break;
//         case 'V': plane_index = 1; break;
//         case 'W': plane_index = 2; break;
//         default: 
//             throw std::runtime_error("Unexpected plane letter in: " + ds_name);
//     }
//     return std::make_tuple(apa, face, plane_index);
// }

std::shared_ptr<WireCell::Clus::PR::Graph> Grouping::get_pr_graph() const
{
    return m_track_fitting ? m_track_fitting->get_graph() : nullptr;
}

void Grouping::on_construct(node_type* node)
{
    this->NaryTree::Facade<points_t>::on_construct(node);


    // const auto& lpcs = m_node->value.local_pcs();
    // for (const auto& [name, pc_dead_winds] : lpcs) {
    //     // std::cout << "Grouping::on_construct: name=" << name << std::endl;
    //     if (name.find("dead_winds") != std::string::npos) {
    //         const auto& xbeg = pc_dead_winds.get("xbeg")->elements<float_t>();
    //         const auto& xend = pc_dead_winds.get("xend")->elements<float_t>();
    //         const auto& wind = pc_dead_winds.get("wind")->elements<int_t>();
    //         auto [apa, face, plane] = parse_dead_winds(name);
    //         for (size_t i = 0; i < xbeg.size(); ++i) {
    //             m_dead_winds[apa][face][plane][wind[i]] = {xbeg[i], xend[i]};
    //         }
    //         // std::cout << "Xin on construct " << nchildren() << " " << apa << " " << face << " " << plane << " "
    //         //           << xbeg.size() << " " << xend.size() << " " << wind.size() << std::endl;
    //     }
    // }

    // for (const int face : faces) {
    //     for (const int plane : planes) {
    //         const std::string ds_name = String::format("dead_winds_f%dp%d", face, plane);
    //         if (lpcs.find(ds_name) == lpcs.end()) continue;
    //         const auto& pc_dead_winds = lpcs.at(ds_name);
    //         const auto& xbeg = pc_dead_winds.get("xbeg")->elements<float_t>();
    //         const auto& xend = pc_dead_winds.get("xend")->elements<float_t>();
    //         const auto& wind = pc_dead_winds.get("wind")->elements<int_t>();
    //         for (size_t i = 0; i < xbeg.size(); ++i) {
    //             m_dead_winds[face][plane][wind[i]] = {xbeg[i], xend[i]};
    //         }
    //     }
    // }
}


void Facade::Grouping::from(const Grouping& other)
{
    m_anodes = other.m_anodes;
    m_dv = other.m_dv;
    // doc pdvd/36: a derived grouping (retile's shadow grouping) must answer
    // the same metric as its source, or the connectors built on it disagree
    // with the good-point tests on the original.
    m_ctpc_aniso_metric = other.m_ctpc_aniso_metric;
    // doc pdvd/138: the reference-bridge cap travels the same way.
    m_ref_bridge_cap_cm = other.m_ref_bridge_cap_cm;
    m_ref_bridge_cap_pts = other.m_ref_bridge_cap_pts;
}


void Facade::Grouping::enumerate_idents(const std::string& sort_order, int id)
{
    if (sort_order.empty() or sort_order == "none") {
        return;
    }

    auto clusters = children();
    
    if (sort_order == "size") {
        sort_clusters(clusters);
        std::reverse(clusters.begin(), clusters.end()); // largest first
    }
    // Other order is "tree" which means, leave as-is.

    // Count IDs starting with initial value of "id".
    for (auto* cluster : children()) {
        cluster->set_ident(id++);
    }
}


std::map<int, Cluster*> Grouping::separate(
    Cluster*& cluster,
    const std::vector<int> groups,
    bool remove,
    bool notify_value)
{
    const int ident = cluster->ident();

    // Perblob row-order invariant (clus/docs/perblob_invariant.md): the base
    // separate() moves blob children but knows nothing of the cluster-level
    // N-row "perblob" Dataset whose row i must describe child i.  Snapshot it
    // here and carve it across the survivor and the splits below, so every
    // caller gets consistent per-part provenance for free.  Clusters without
    // the Dataset (the overwhelmingly common case, e.g. the whole pre-isolated
    // clustering stage) pay one map lookup.
    Dataset pb_snap;
    bool pb_entry = false, pb_ok = false;
    {
        const auto& lpcs = cluster->value().local_pcs();
        auto it = lpcs.find("perblob");
        if (it != lpcs.end()) {
            pb_entry = true;
            pb_ok = !it->second.empty()
                && it->second.size_major() == (size_t) cluster->nchildren();
            if (pb_ok) pb_snap = it->second;  // copy
        }
    }

    auto ret = this->NaryTree::FacadeParent<Cluster, points_t>::separate(cluster, groups, false, notify_value);

    // Clear cache of original cluster after separation
    if (!remove) {
        cluster->invalidate_cache();
    }

    for (auto& [_, c] : ret) {
        c->set_ident(ident);
        c->from(*cluster);
    }

    if (pb_entry && !ret.empty()) {
        static auto pblog = Log::logger("clus");
        if (!pb_ok) {
            // Rows already disagreed with the children on the way in -- a
            // truthful carve is impossible.  Drop it loudly rather than let a
            // misaligned array propagate (a loud absence beats a silent lie).
            pblog->warn("Grouping::separate: cluster {} 'perblob' rows do not "
                        "match its children -- dropping the dataset",
                        ident);
            if (!remove) cluster->value().local_pcs().erase("perblob");
        }
        else {
            auto rows_of = [&groups](int want) {
                std::vector<size_t> rows;
                for (size_t i = 0; i < groups.size(); ++i) {
                    if (want < 0 ? groups[i] < 0 : groups[i] == want) {
                        rows.push_back(i);
                    }
                }
                return rows;
            };
            if (!remove) {
                auto kept = rows_of(-1);
                auto& lpcs = cluster->value().local_pcs();
                if (kept.empty()) {
                    // subset({}) would be a keyless Dataset; an absent entry
                    // is the cleaner representation of "no rows".
                    lpcs.erase("perblob");
                }
                else {
                    lpcs["perblob"] = pb_snap.subset(kept);
                }
            }
            for (auto& [gid, c] : ret) {
                c->value().local_pcs()["perblob"] = pb_snap.subset(rows_of(gid));
            }
        }
    }

    if(remove){
        // Remove the original cluster from the grouping.
        this->destroy_child(cluster, notify_value);
    }
    return ret;
}

namespace {
    // Snapshot of one merge participant's "perblob" state, taken BEFORE the
    // base merge moves children / destroys shells.
    struct PBPart {
        Facade::Cluster* c{nullptr};
        size_t nkids{0};
        bool entry{false};   // has a "perblob" entry at all
        bool usable{false};  // entry with non-empty keys and rows == children
        Dataset ds;          // copy, only when usable
    };

    PBPart pb_snap_of(Facade::Cluster* c)
    {
        PBPart p;
        p.c = c;
        if (!c) return p;
        p.nkids = (size_t) c->nchildren();
        const auto& lpcs = c->value().local_pcs();
        auto it = lpcs.find("perblob");
        if (it == lpcs.end()) return p;
        p.entry = true;
        if (!it->second.empty() && it->second.size_major() == p.nkids) {
            p.usable = true;
            p.ds = it->second;  // copy
        }
        return p;
    }

    // After the base merge: concatenate the parts' datasets onto the target's
    // in adoption order, or drop the target's dataset loudly when a truthful
    // concatenation is impossible.  See the Grouping::merge() header docs.
    void pb_concat(PBPart& tsnap, std::vector<PBPart>& psnaps,
                   Facade::Cluster* target, bool keep)
    {
        static auto pblog = WireCell::Log::logger("clus");

        // keep=true leaves the emptied part shells alive; a retained
        // "perblob" entry there would be rows without children.
        if (keep) {
            for (auto& p : psnaps) {
                if (p.entry) p.c->value().local_pcs().erase("perblob");
            }
        }

        // Contributors are the participants that brought children (and hence
        // must bring rows).  Zero-child participants have nothing to say.
        size_t nwith = 0, nwithout = 0;
        if (tsnap.c && tsnap.nkids > 0) (tsnap.usable ? ++nwith : ++nwithout);
        for (const auto& p : psnaps) {
            if (p.nkids > 0) (p.usable ? ++nwith : ++nwithout);
        }

        if (!target) {
            // Base merge made its own fresh target which we cannot reach from
            // here; any carried provenance died with the shells.
            if (nwith) {
                pblog->warn("Grouping::merge: {} part(s) carried 'perblob' but "
                            "no target was given -- provenance dropped",
                            nwith);
            }
            return;
        }

        if (nwith == 0) {
            // Nothing carried.  If the target holds a stale entry (e.g. rows
            // that disagreed with its children on the way in) drop it now
            // that the child list changed.
            if (tsnap.entry && !tsnap.usable) {
                target->value().local_pcs().erase("perblob");
                if (tsnap.nkids > 0) {
                    pblog->warn("Grouping::merge: target cluster {} 'perblob' "
                                "rows did not match its children -- dropped",
                                target->ident());
                }
            }
            return;
        }

        bool ok = (nwithout == 0);
        if (ok) {
            // Key sets must agree for a truthful row-wise concatenation.
            const PBPart* ref = (tsnap.c && tsnap.nkids > 0 && tsnap.usable)
                                    ? &tsnap : nullptr;
            for (const auto& p : psnaps) {
                if (!(p.nkids > 0 && p.usable)) continue;
                if (!ref) { ref = &p; continue; }
                if (p.ds.keys() != ref->ds.keys()) { ok = false; break; }
            }
        }
        if (ok) {
            Dataset out;
            if (tsnap.c && tsnap.nkids > 0) out = tsnap.ds;  // copy
            for (const auto& p : psnaps) {
                if (p.nkids > 0) out.append(p.ds);
            }
            if (out.size_major() == (size_t) target->nchildren()) {
                target->value().local_pcs()["perblob"] = std::move(out);
                return;
            }
            ok = false;
        }

        // Could not concatenate truthfully: loud absence beats silent lie.
        target->value().local_pcs().erase("perblob");
        pblog->warn("Grouping::merge: cluster {} 'perblob' could not be "
                    "carried through the merge ({} with / {} without usable "
                    "rows) -- dropped",
                    target->ident(), nwith, nwithout);
    }
}

std::vector<int> Grouping::merge(std::map<int, Cluster*>& splits, Cluster* target,
                                 bool keep, int existingID)
{
    PBPart tsnap = pb_snap_of(target);
    std::vector<PBPart> psnaps;
    psnaps.reserve(splits.size());
    for (auto& [gid, c] : splits) {  // ascending gid == base adoption order
        (void) gid;
        psnaps.push_back(pb_snap_of(c));
    }
    auto cc = this->NaryTree::FacadeParent<Cluster, points_t>::merge(
        splits.begin(), splits.end(), target, keep, existingID);
    pb_concat(tsnap, psnaps, target, keep);
    return cc;
}

std::vector<int> Grouping::merge(std::vector<Cluster*>& parts, Cluster* target,
                                 bool keep, int existingID)
{
    PBPart tsnap = pb_snap_of(target);
    std::vector<PBPart> psnaps;
    psnaps.reserve(parts.size());
    for (auto* c : parts) {  // vector order == base adoption order
        psnaps.push_back(pb_snap_of(c));
    }
    auto cc = this->NaryTree::FacadeParent<Cluster, points_t>::merge(
        parts.begin(), parts.end(), target, keep, existingID);
    pb_concat(tsnap, psnaps, target, keep);
    return cc;
}

void Grouping::fill_cache(GroupingCache& gc) const
{
    {
        // In pre-cached code this was Grouping::fill_proj_centers_pitch_mags() const

        const int ndummy_layers = 2;
        if (m_anodes.size()==0) {
            raise<ValueError>("anode is null");
        }
        for (const auto& [ident, anode] : m_anodes) {
            for (const auto& face : anode->faces()) {
                // std::cout << "DEBUG Grouping::fill_cache anode " << anode->ident() << " face " << face->ident() << " which " << face->which() << std::endl;
                const auto& coords = face->raygrid();
                // skip dummy layers so the vector matches 0, 1, 2 plane order
                for (int layer=ndummy_layers; layer<coords.nlayers(); ++layer) {
                    const auto& pitch_dir = coords.pitch_dirs()[layer];
                    const auto& center = coords.centers()[layer];
                    double proj_center = center.dot(pitch_dir);
                    gc.proj_centers[anode->ident()][face->which()][layer - ndummy_layers] = proj_center;
                    gc.pitch_mags[anode->ident()][face->which()][layer - ndummy_layers] = coords.pitch_mags()[layer];
                }
            }
        }
    }

    {
        for (size_t iclus = 0; iclus != children().size(); iclus++) {
            const Cluster* cluster = children().at(iclus);
            const auto& wpids = cluster->wpids_blob();
            gc.cluster_wpids.insert(wpids.begin(), wpids.end());
        }
        // for (const auto wpid : gc.cluster_wpids) {
        //     std::cout << "Grouping::fill_cache wpid: " << wpid.name() << std::endl;
        // }
    }

    // fill cache related to the detector volume
    // for (const auto wpid : gc.dv_wpids) {
    //     std::cout << "DEBUG Grouping::fill_cache wpid: " << wpid.name() << std::endl;
    // }
    fill_dv_cache(gc);
    // for (const auto wpid : gc.dv_wpids) {
    //     std::cout << "DEBUG Grouping::fill_cache wpid: " << wpid.name() << std::endl;
    // }

}

void Grouping::fill_dv_cache(GroupingCache& gc) const
{
    if (m_dv != nullptr) {
        for (auto& [wpid_ident, iface] : m_dv->wpident_faces()) {
            const WirePlaneId wpid(wpid_ident);
            // std::cout << "DEBUG Grouping::fill_dv_cache wpid: " << wpid.name() << std::endl;
            gc.dv_wpids.insert(wpid);
            // std::cout << "DEBUG Grouping::fill_dv_cache gc.dv_wpids.size() " << gc.dv_wpids.size() << std::endl;
            int face = wpid.face();
            int apa = wpid.apa();
            // int plane = wpid.index();
            // std::cout << "Test: " << apa << " " << face << " " << plane << " " << kAllLayers << " " << m_dv << std::endl;
            WirePlaneId wpid_all(kAllLayers, face, apa);
            gc.map_time_offset[apa][face] = m_dv->metadata(wpid_all)["time_offset"].asDouble();
            gc.map_drift_speed[apa][face] = m_dv->metadata(wpid_all)["drift_speed"].asDouble();
            gc.map_tick[apa][face] = m_dv->metadata(wpid_all)["tick"].asDouble();

            // Create wpids for all three planes with the same APA and face
            WirePlaneId wpid_u(kUlayer, face, apa);
            WirePlaneId wpid_v(kVlayer, face, apa);
            WirePlaneId wpid_w(kWlayer, face, apa);
            
            // Get wire directions for all planes
            Vector wire_dir_u = m_dv->wire_direction(wpid_u);
            Vector wire_dir_v = m_dv->wire_direction(wpid_v);
            Vector wire_dir_w = m_dv->wire_direction(wpid_w);
            
            // Calculate angles
            gc.map_wire_angles[apa][face][0] = std::atan2(wire_dir_u.z(), wire_dir_u.y());
            gc.map_wire_angles[apa][face][1] = std::atan2(wire_dir_v.z(), wire_dir_v.y());
            gc.map_wire_angles[apa][face][2] = std::atan2(wire_dir_w.z(), wire_dir_w.y());

            gc.map_drift_dir[apa][face] = m_dv->face_dirx(wpid);

            gc.map_nticks_per_slice[apa][face] = m_dv->metadata(wpid_all)["nticks_live_slice"].asInt();

            // std::cout << "Test: " << gc.map_time_offset[apa][face] << " " << gc.map_drift_speed[apa][face] << " " << gc.map_tick[apa][face] << " " << gc.map_drift_dir[apa][face]  << std::endl;
        }
        // for (auto wpid : gc.dv_wpids) {
        //     std::cout << "DEBUG Grouping::fill_dv_cache gc.dv_wpids wpid: " << wpid.name() << std::endl;
        // }
        // double time_offset = m_dv->metadata(wpid_all)["time_offset"].asDouble(); 
        // std::map<int, std::map<int, std::map<string, double> > > map_time_offset;
        // std::map<int, std::map<int, std::map<string, double> > > map_drift_speed;
        // std::map<int, std::map<int, std::map<string, double> > > map_tick;
    }
}




void Grouping::set_anodes(const std::vector<IAnodePlane::pointer>& anodes) {
    for (auto anode : anodes) {
        m_anodes[anode->ident()] = anode;
    }
}

const IAnodePlane::pointer Grouping::get_anode(const int ident) const {
    if (m_anodes.find(ident) == m_anodes.end()) {
        raise<ValueError>("anode %d not found", ident);
    }
    return m_anodes.at(ident);
}

size_t Grouping::hash() const
{
    std::size_t h = 0;
    for (auto wpid : cache().dv_wpids) {
        boost::hash_combine(h, wpid.ident());
    }
    auto clusters = children();  // copy vector
    // sort_clusters(clusters);
    for (const Cluster* cluster : clusters) {
        boost::hash_combine(h, cluster->hash());
    }
    return h;
}

const Grouping::kd2d_t& Grouping::kd2d(const int apa, const int face, const int pind) const
{
    // kd2d() is called per-point-per-plane inside the graph-building good-point tests
    // (millions of times per event), but the (apa,face,pind) -> Scope mapping is
    // data-independent.  Memoize the Scope so the expensive boost::format scope-key build
    // runs once per key instead of on every call (it was ~40% of clustering CPU; see
    // clustering-timing-profile.md §2).
    auto& by_face = m_kd2d_scope_cache[apa][face];
    auto it = by_face.find(pind);
    if (it == by_face.end()) {
        std::vector<std::string> plane_names = {"U", "V", "W"};
        const auto sname = String::format("ctpc_a%df%dp%d", apa, face, plane_names[pind]);
        it = by_face.emplace(pind, kd2d_cache_t{Tree::Scope{sname, {"x", "y"}, 1}, nullptr, nullptr}).first;
    }
    auto& entry = it->second;

    // Fast path: the scoped view's indices are still valid, i.e. no node has been
    // inserted or removed in this scope since we last resolved it (on_insert/on_remove
    // unconditionally clear the flag).  Its k-d tree is therefore current, so return it
    // directly and skip the scoped_view() Scope hash-lookup + dynamic_cast (~16% of
    // clustering; see clustering-timing-profile.md §4).  Safe because the ctpc scoped
    // views are never erased, so the cached pointers stay valid for the tree's lifetime.
    if (entry.sv && entry.valid && *entry.valid) {
        return entry.sv->kd();
    }

    // Slow path: (re)resolve via scoped_view(), which rebuilds the indices and revalidates
    // as needed; then cache the (stable) view pointer and validity flag for the fast path.
    const auto& sv = m_node->value.scoped_view(entry.scope);
    entry.sv = &sv;
    if (!entry.valid) {
        entry.valid = m_node->value.scoped_indices_valid(entry.scope);
    }
    return sv.kd();
}


bool Grouping::is_good_point(const geo_point_t& point, const int apa, const int face, double radius, int ch_range, int allowed_bad, const double pitch_frac) const {
    // doc icarus/04 sec 8: a 3-D dead region counts as dead on all planes (same
    // verdict as the dead gap below, tested first: no wire cache is needed).
    // Null region (default) -> no-op.
    if (in_dead_region(point)) return true;
    // Hand-declared dead gap: the full vertical W-defect column counts as dead on
    // all planes (generalizes the y~0 center patch).  Default-empty -> no-op.
    if (in_dead_gap(point, ch_range, apa, face)) return true;
    const int nplanes = 3;
    const int needed = nplanes - allowed_bad;
    int matched_planes = 0;
    // doc pdvd/32 round 3: the per-plane pitch floor (see the header for why).
    // This function runs per point per plane in the clustering good-point
    // tests, so the legacy path must cost nothing: with pitch_frac == 0 the
    // fastgeom lookup is skipped entirely and `r` folds back to `radius`.
    const fastgeom_t* fg = (pitch_frac > 0.0) ? &fastgeom(apa, face) : nullptr;
    for (int pind = 0; pind < nplanes; ++pind) {
        const double r = fg ? std::max(radius, pitch_frac * fg->pitch[pind]) : radius;
        if (has_closest_point(point, r, apa, face, pind)) {
            matched_planes++;
        } else if (get_closest_dead_chs(point, ch_range, apa, face, pind)) {
            matched_planes++;
        }
        // Short-circuit: the per-plane tests are pure queries, so once the
        // verdict is decided the remaining planes' kd descents can be skipped.
        if (matched_planes >= needed) return true;
        if (matched_planes + (nplanes - 1 - pind) < needed) return false;
    }
    return matched_planes >= needed;
}

bool Grouping::is_good_point_wc(const geo_point_t& point, const int apa, const int face, double radius, int ch_range, int allowed_bad) const
{
    // doc icarus/04 sec 8: a 3-D dead region counts as dead on all planes (same
    // verdict as the dead gap below, tested first: no wire cache is needed).
    // Null region (default) -> no-op.
    if (in_dead_region(point)) return true;
    // Hand-declared dead gap: the full vertical W-defect column counts as dead on
    // all planes (generalizes the y~0 center patch).  Default-empty -> no-op.
    if (in_dead_gap(point, ch_range, apa, face)) return true;
    const int nplanes = 3;
    const int needed = 4 - allowed_bad;
    int matched_planes = 0;

    // Loop through U,V,W planes.  Weights remaining after each plane: after U
    // it is V+W = 3, after V it is W = 2.
    static const int remaining_weight[3] = {3, 2, 0};
    for (int pind = 0; pind < nplanes; pind++) {
        int weight = (pind == 2) ? 2 : 1; // W plane counts double
        if (has_closest_point(point, radius, apa, face, pind)) {
            matched_planes += weight;
        }
        else if (get_closest_dead_chs(point, ch_range, apa, face, pind)) {
            matched_planes += weight;
        }
        // Short-circuit on a decided verdict (pure queries, no side effects).
        if (matched_planes >= needed) return true;
        if (matched_planes + remaining_weight[pind] < needed) return false;
    }

    return matched_planes >= needed;
}

std::vector<int> Grouping::test_good_point(const geo_point_t& point, const int apa, const int face, 
    double radius, int ch_range) const 
{
    int scratch[6];
    test_good_point(point, apa, face, scratch, radius, ch_range);
    return std::vector<int>(scratch, scratch + 6);
}

void Grouping::test_good_point(const geo_point_t& point, const int apa, const int face,
    int (&num_planes)[6], double radius, int ch_range) const
{
    for (int i = 0; i < 6; ++i) num_planes[i] = 0;   // was vector(6, 0)
    // doc icarus/04 sec 8: a 3-D dead region is dead on all three planes (slots
    // 3,4,5), like the dead gap below; tested first, no wire cache needed.
    // Null (default) -> no-op.
    if (in_dead_region(point)) {
        num_planes[3] = num_planes[4] = num_planes[5] = 1;
        return;
    }
    // Hand-declared dead gap: the full vertical W-defect column counts as dead on
    // all three planes (slots 3,4,5).  Default-empty -> falls through to normal check.
    if (in_dead_gap(point, ch_range, apa, face)) {
        num_planes[3] = num_planes[4] = num_planes[5] = 1;
        return;
    }
    // std::cout << "abc: " << point << " " << radius << " " << ch_range << std::endl;
    // Check each plane (0,1,2)
    for (int pind = 0; pind < 3; ++pind) {
        // Only existence matters here (size() > 0), so use the cheaper nearest-1 query.
        if (has_closest_point(point, radius, apa, face, pind)) {
            // Has hits in this plane
            num_planes[pind]++;
        }
        else {
            // No hits, check if it's in dead region
            if (get_closest_dead_chs(point, ch_range, apa, face, pind)) {
                num_planes[pind + 3]++;
            }
        }
        // std::cout << closest_pts.size() << " " << get_closest_dead_chs(point, ch_range, face, pind) << " " << num_planes[pind] << " " << num_planes[pind+3] << std::endl;
    }
}

double Facade::Grouping::get_ave_3d_charge(const geo_point_t& point, const int apa, const int face,  const double radius) const {
    double charge = 0;
    int ncount = 0;
    const int nplanes = 3;
    // Check all three planes
    for (int pind = 0; pind < nplanes; ++pind) {
        if (!get_closest_dead_chs(point, 1, apa, face, pind)) {
            charge += get_ave_charge(point, apa, face, pind, radius);
            ncount++;
        }
    }

    if (ncount != 0) {
        charge /= ncount;
    }
    return charge;
}

double Facade::Grouping::get_ave_charge(const geo_point_t& point, const int apa, const int face, const int pind, const double radius) const {
    double sum_charge = 0;
    double ncount = 0;

    // Get closest points within radius
    auto nearby_points = get_closest_points(point, radius, apa, face, pind);

    // Access the charge information from ctpc dataset
    std::vector<std::string> plane_names = {"U", "V", "W"};
    const std::string ds_name = String::format("ctpc_a%df%dp%d",apa, face, plane_names[pind]);
    // const std::string ds_name = String::format("ctpc_f%dp%d", face, pind);
    const auto& local_pcs = m_node->value.local_pcs();
    
    if (local_pcs.find(ds_name) == local_pcs.end()) {
        return 0.0;
    }

    const auto& ds = local_pcs.at(ds_name);
    const auto& charges = ds.get("charge")->elements<float_t>();
    
    // Sum charges for nearby points
    for (const auto& [ind, dist] : nearby_points) {
        sum_charge += charges[ind];
        ncount++;
    }

    if (ncount != 0) {
        sum_charge /= ncount;
    }
    return sum_charge;
}



Grouping::kd_results_t Grouping::get_closest_points(const geo_point_t& point, const double radius, const int apa, const int face,
                                                    int pind) const
{
    double x = point[0];
    const fastgeom_t& fg = fastgeom(apa, face);
    const double angle = fg.angle[pind];
    double y = cos(angle) * point[2] - sin(angle) * point[1];
    const auto& skd = kd2d(apa, face, pind);
    // Stack query (std::array) instead of a 2-element heap vector; this helper
    // runs per-point-per-plane in the clustering good-point tests.
    const std::array<double, 2> query{x, y};
    // doc pdvd/36: the lattice-normalised ellipse (CtpcAnisoMetric.h), exact
    // by a circumscribe-and-filter two-level query.  OFF => the legacy
    // statement below, unchanged.
    if (m_ctpc_aniso_metric) {
        return ctpc_radius_aniso(skd, query, radius, fg.yscale[pind]);
    }
    return skd.radius<std::array<double, 2>>(radius * radius, query);
}

bool Grouping::has_closest_point(const geo_point_t& point, const double radius, const int apa, const int face,
                                 int pind) const
{
    double x = point[0];
    const fastgeom_t& fg = fastgeom(apa, face);
    const double angle = fg.angle[pind];
    double y = cos(angle) * point[2] - sin(angle) * point[1];
    const auto& skd = kd2d(apa, face, pind);
    // Existence-only query: boolean-identical to knn(1) + strict dist <
    // radius^2 test (and to !get_closest_points(...).empty()), but the
    // k-d search terminates at the first in-radius point instead of
    // resolving the true nearest neighbor.  Distances are squared (L2).
    // Stack query (std::array) to avoid a 2-element heap vector.
    const std::array<double, 2> query{x, y};
    // doc pdvd/36: the lattice-normalised ellipse (CtpcAnisoMetric.h).  Two
    // exact brackets (inscribed circle hit => true, circumscribed circle
    // empty => false) keep the early exit for the common cases; only the
    // in-between case enumerates.  OFF => the legacy statement, unchanged.
    if (m_ctpc_aniso_metric) {
        return ctpc_exists_within_aniso(skd, query, radius, fg.yscale[pind]);
    }
    return skd.exists_within(radius * radius, query);
}

bool Grouping::get_closest_dead_chs(const geo_point_t& point, const int ch_range, const int apa, const int face, int pind) const {
    // doc icarus/04 sec 8: every plane is dead inside a 3-D dead region.
    // Null region (default) -> no-op.
    if (in_dead_region(point)) return true;
    const auto& ch2xrange = get_dead_winds(apa, face, pind);
    if (ch2xrange.empty()) return false;
    const auto [tind, wind] = convert_3Dpoint_time_ch(point, apa, face, pind);
    (void)tind;
    // One ordered-map descent for the whole [wind-ch_range, wind+ch_range]
    // window instead of a find() per channel; same ascending visit order.
    for (auto it = ch2xrange.lower_bound(wind - ch_range);
         it != ch2xrange.end() && it->first <= wind + ch_range; ++it) {
        const auto [xmin, xmax] = it->second;
        if (point[0] >= xmin && point[0] <= xmax) {
            return true;
        }
    }
    return false;
}

bool Grouping::in_dead_gap(const geo_point_t& point, const int ch_range, const int apa, const int face) const {
    // Project to the W (collection) wind.  A dead W wind spans the full vertical
    // column, so a hit here flags the whole defect band as dead on all planes.
    const auto& gap = get_dead_gap_winds(apa, face);
    if (gap.empty()) return false;  // default builds: no gap -> no behavior change
    const auto [tind, wind] = convert_3Dpoint_time_ch(point, apa, face, 2);
    (void)tind;
    for (int ch = wind - ch_range; ch <= wind + ch_range; ++ch) {
        const auto it = gap.find(ch);
        if (it == gap.end()) continue;
        const auto [xmin, xmax] = it->second;
        if (point[0] >= xmin && point[0] <= xmax) {
            return true;
        }
    }
    return false;
}

const Grouping::fastgeom_t& Grouping::fastgeom(const int apa, const int face) const
{
    const size_t key = apa * 2 + face;
    if (key < m_fastgeom.size() && m_fastgeom[key]) return *m_fastgeom[key];

    if (m_anodes.size()==0) {
        raise<ValueError>("Anode is null");
    }
    auto fgp = std::make_unique<fastgeom_t>();
    auto& fg = *fgp;
    fg.iface = m_anodes.at(apa)->faces()[face];
    if (fg.iface == nullptr) {
        raise<ValueError>("anode %d has no face %d", m_anodes.at(apa)->ident(), face);
    }
    const auto [angle_u,angle_v,angle_w] = wire_angles(apa, face);
    fg.angle = {angle_u, angle_v, angle_w};
    for (int pind = 0; pind < 3; ++pind) {
        fg.pitch[pind] = pitch_mags().at(apa).at(face).at(pind);
        fg.center[pind] = proj_centers().at(apa).at(face).at(pind);
        // doc sbnd_xin/119 round 3: hoisted out of point2wind, which called both per point.
        fg.cos_angle[pind] = std::cos(fg.angle[pind]);
        fg.sin_angle[pind] = std::sin(fg.angle[pind]);
    }
    // doc sbnd_xin/119 round 3: hoisted out of drift2time, which walked the face's plane and wire
    // containers (both returned BY VALUE) on every projected point to recover these two.
    fg.xsign = fg.iface->dirx();
    fg.xorig = fg.iface->planes()[2]->wires().front()->center().x();
    fg.time_offset = cache().map_time_offset.at(apa).at(face);
    fg.drift_speed = cache().map_drift_speed.at(apa).at(face);
    fg.tick = cache().map_tick.at(apa).at(face);
    // doc pdvd/36: the ctpc lattice constants.  nticks_live_slice comes from
    // the same DetectorVolumes metadata loop as tick and drift_speed
    // (fill_dv_cache), so the .at() precondition is unchanged.  An absent
    // key reads as 0 => drift_step 0 => yscale 1 on every plane, i.e. the
    // knob is silently inert; that is reported loudly below when it is on.
    {
        const int nticks = cache().map_nticks_per_slice.at(apa).at(face);
        fg.drift_step = nticks * fg.tick * fg.drift_speed;
        for (int pind = 0; pind < 3; ++pind) {
            fg.yscale[pind] = ctpc_yscale(fg.drift_step, fg.pitch[pind]);
        }
        if (m_ctpc_aniso_metric) {
            static auto alog = Log::logger("clus");
            if (fg.drift_step <= 0.0) {
                alog->warn("Grouping ctpc_aniso_metric ON but apa {} face {} has drift_step {} "
                           "(nticks_live_slice {} tick {} drift_speed {}): metric is the legacy "
                           "isotropic one on this face -- an inert knob, check the DetectorVolumes metadata",
                           apa, face, fg.drift_step, nticks, fg.tick, fg.drift_speed);
            }
            else {
                alog->info("Grouping ctpc_aniso_metric ON: apa {} face {} drift_step {:.4f} mm, "
                           "pitch U/V/W {:.4f}/{:.4f}/{:.4f} mm, yscale U/V/W {:.4f}/{:.4f}/{:.4f}",
                           apa, face, fg.drift_step / units::mm,
                           fg.pitch[0] / units::mm, fg.pitch[1] / units::mm, fg.pitch[2] / units::mm,
                           fg.yscale[0], fg.yscale[1], fg.yscale[2]);
            }
        }
    }
    if (key >= m_fastgeom.size()) m_fastgeom.resize(key + 1);
    m_fastgeom[key] = std::move(fgp);
    return *m_fastgeom[key];
}

std::tuple<int, int> Grouping::convert_3Dpoint_time_ch(const geo_point_t& point, const int apa, const int face, const int pind) const {
    const auto& fg = fastgeom(apa, face);

    // doc sbnd_xin/119 round 3: the _cs / (xsign, xorig) forms take the per-(apa,face) constants
    // from the memo instead of re-deriving them here, per point.  Same expressions, same values.
    const int wind = point2wind_cs(point, fg.cos_angle[pind], fg.sin_angle[pind], fg.pitch[pind], fg.center[pind]);

    const double time = drift2time(fg.xsign, fg.xorig, fg.time_offset, fg.drift_speed, point[0]);
    const int tind = std::round(time / fg.tick);

    return {tind, wind};
}

double Grouping::convert_3Dpoint_time_cont(const geo_point_t& point, const int apa, const int face) const {
    const auto& fg = fastgeom(apa, face);
    return drift2time(fg.xsign, fg.xorig, fg.time_offset, fg.drift_speed, point[0]) / fg.tick;
}

double Grouping::convert_3Dpoint_wire_cont(const geo_point_t& point, const int apa, const int face, const int pind) const {
    const auto& fg = fastgeom(apa, face);
    return point2wind_cont_cs(point, fg.cos_angle[pind], fg.sin_angle[pind], fg.pitch[pind], fg.center[pind]);
}

std::pair<double,double> Grouping::convert_time_wire_2Dpoint(const int timeslice, const int wire, const int apa, const int face, const int plane) const
{
    const int nplanes = 3;
    const auto& fg = fastgeom(apa, face);

    // Convert time to x position
    const double x = time2drift(fg.iface, fg.time_offset, fg.drift_speed, timeslice * fg.tick);

    // Get y position based on channel and plane
    double y;
    if (plane >= 0 && plane < nplanes) {
        y = fg.pitch[plane] * (wire+0.5) + fg.center[plane];
    }
    else {
        raise<ValueError>("invalid plane index %d", plane);
    }

    return std::make_pair(x, y);
}


size_t Grouping::get_num_points(const int apa, const int face, const int pind) const {
    std::vector<std::string> plane_names = {"U", "V", "W"};
    const auto sname = String::format("ctpc_a%df%dp%d",apa, face, plane_names[pind]);
    // const auto sname = String::format("ctpc_f%dp%d", face, pind);
    Tree::Scope scope = {sname, {"x", "y"}, 1};
    const auto& sv = m_node->value.scoped_view(scope);
    return sv.npoints();
}

std::vector<std::pair<int, int> > Facade::Grouping::get_overlap_dead_chs(const int min_time, const int max_time,
    const int min_ch, const int max_ch, const int apa, const int face, const int pind, const bool flag_ignore_time) const 
{
    auto results = get_all_dead_chs(apa, face, pind);
    std::set<int> overlap_results;

    for (auto& [ch, xrange] : results) {
        int min_time_ch = xrange.first;
        int max_time_ch = xrange.second;

        // Check if the channel is within the specified range
        if (ch < min_ch || ch >= max_ch) {
            continue;
        }

        // Check if the time range overlaps with the specified time range
        if (flag_ignore_time || (min_time_ch < max_time && max_time_ch > min_time)) {
            // Adjust time range to be within the specified bounds
            // int overlap_min = std::max(min_time, min_time_ch);
            // int overlap_max = std::min(max_time, max_time_ch);
            // if (flag_ignore_time) {
            //     // If ignoring time, just use the channel range
            //     overlap_min = min_time;
            //     overlap_max = max_time;
            // }
            // overlap_results[ch] = std::make_pair(overlap_min, overlap_max);
            overlap_results.insert(ch);  // Store the channel that overlaps
        }
    }

    std::vector<std::pair<int, int>> overlap_ranges;
    if (!overlap_results.empty()) {
        int range_start = -1;
        int prev_ch = -2;
        for (int ch : overlap_results) {
            if (range_start == -1) {
                range_start = ch;
            }
            else if (ch != prev_ch + 1) {
                overlap_ranges.emplace_back(range_start, prev_ch + 1);
                range_start = ch;
            }
            prev_ch = ch;
        }
        overlap_ranges.emplace_back(range_start, prev_ch + 1);
    }
    return overlap_ranges;

}

// channel -> [min_time, max_time)
std::map<int, std::pair<int, int>> Facade::Grouping::get_all_dead_chs(const int apa, const int face, const int pind, int expand) const
{
    std::map<int, std::pair<int, int>> results;
    
    const auto& dead_winds = get_dead_winds(apa, face, pind);
    
    double time_offset = cache().map_time_offset.at(apa).at(face);
    double drift_speed = cache().map_drift_speed.at(apa).at(face);

    double tick = cache().map_tick.at(apa).at(face);

    // Add entries for this face/plane's dead channels
    for (const auto& [wind, xrange] : dead_winds) {
        int temp_ch = wind;
        
        // Convert position range to time ticks using drift parameters
        int min_time = std::round(drift2time(m_anodes.at(apa)->faces()[face], 
                                           time_offset,
                                           drift_speed, 
                                           xrange.first)/tick);
        int max_time = std::round(drift2time(m_anodes.at(apa)->faces()[face],
                                           time_offset,
                                           drift_speed,
                                           xrange.second)/tick);
        
        results[temp_ch] = std::make_pair(std::min(min_time, max_time)-expand, std::max(min_time, max_time)+1+expand);
    }
    
    return results;
}

std::map<std::pair<int,int>, std::pair<double,double>> Facade::Grouping::get_overlap_good_ch_charge(
    int min_time, int max_time, int min_ch, int max_ch, const int apa, 
    const int face, const int pind) const 
{
    std::map<std::pair<int,int>, std::pair<double,double>> map_time_ch_charge;
    
    // Get the point cloud for this face/plane
    std::vector<std::string> plane_names = {"U", "V", "W"};
    const std::string ds_name = String::format("ctpc_a%df%dp%d",apa, face, plane_names[pind]);

    // std::cout << "Xin1: " << apa << " " << face << " " << ds_name << std::endl;
           

    // const std::string ds_name = String::format("ctpc_f%dp%d", face, pind);
    if (m_node->value.local_pcs().find(ds_name) == m_node->value.local_pcs().end()) {
        return map_time_ch_charge; // Return empty if dataset not found
    }
    
    const auto& ctpc = m_node->value.local_pcs().at(ds_name);
    const auto& slice_index = ctpc.get("slice_index")->elements<int_t>();
    const auto& wind = ctpc.get("wind")->elements<int_t>();
    const auto& charge = ctpc.get("charge")->elements<float_t>();
    const auto& charge_err = ctpc.get("charge_err")->elements<float_t>();

    // std::cout << "Xin1: " << slice_index.size() << " " << wind.size() << " " 
            // << charge.size() << " " << charge_err.size() << std::endl;

    // Fill the map for points within the specified window
    for (size_t i = 0; i < slice_index.size(); ++i) {
        if (slice_index[i] >= min_time && slice_index[i] < max_time &&
            wind[i] >= min_ch && wind[i] < max_ch) {
            map_time_ch_charge[std::make_pair(slice_index[i], wind[i])] = 
                std::make_pair(charge[i], charge_err[i]);
        }
    }

    return map_time_ch_charge;
}


void Grouping::build_wire_cache(int apa, int face, int plane) const {
    auto& gc = this->cache();
    auto& cache = gc.wire_caches[apa][face];

    if (cache.cached[plane]) return; // Already built

    // Build charge cache from CTPC data
    std::vector<std::string> plane_names = {"U", "V", "W"};
    const std::string ctpc_name = String::format("ctpc_a%df%dp%d", apa, face, plane_names[plane]);

    // std::cout << "Xin: " << apa << " " << face << " " << plane << " " << ctpc_name << std::endl;

    const auto& local_pcs = m_node->value.local_pcs();
    if (local_pcs.find(ctpc_name) != local_pcs.end()) {
        const auto& ctpc = local_pcs.at(ctpc_name);
        const auto& slice_indices = ctpc.get("slice_index")->elements<int_t>();
        const auto& wire_indices = ctpc.get("wind")->elements<int_t>();
        const auto& charges = ctpc.get("charge")->elements<float_t>();
        const auto& charge_errs = ctpc.get("charge_err")->elements<float_t>();
        
        // std::cout << "Xin: " << slice_indices.size() << " " << wire_indices.size() << " " << charges.size() << " " << charge_errs.size() << std::endl;

        // Populate charge cache
        for (size_t i = 0; i < slice_indices.size(); ++i) {
            int time_slice = slice_indices[i];
            int wire_index = wire_indices[i];
            double charge = charges[i];
            double uncertainty = charge_errs[i];
            
            cache.charge_data[plane][time_slice][wire_index] = {charge, uncertainty};
        }
    }

    // Build dead wires cache from dead_winds data using x positions
    std::vector<std::string> plane_chars = {"U", "V", "W"};
    const std::string dead_name = String::format("dead_winds_a%df%dp%d", apa, face, plane_chars[plane]);
    
    if (local_pcs.find(dead_name) != local_pcs.end()) {
        const auto& dead_winds = local_pcs.at(dead_name);
        const auto& xbeg = dead_winds.get("xbeg")->elements<float_t>();
        const auto& xend = dead_winds.get("xend")->elements<float_t>();
        const auto& wind = dead_winds.get("wind")->elements<int_t>();
        

        // std::cout << "Xin: " << dead_name << " " << xbeg.size() << " " << xend.size() << " " << wind.size() << std::endl;

        // Populate dead wires cache with x positions
        for (size_t i = 0; i < xbeg.size(); ++i) {
            int wire_index = wind[i];
            double start_x = xbeg[i];
            double end_x = xend[i];
            cache.dead_wires[plane][wire_index] = {start_x, end_x};
        }
    }

    // Dead-gap registry (W plane only): the hand-declared W winds whose full
    // vertical column is treated as dead on all planes (see in_dead_gap).  Empty
    // unless PointTreeBuilding serialized a dead_gap_a*f*pW PC (gap-flagged region).
    if (plane == 2) {
        const std::string gap_name = String::format("dead_gap_a%df%dpW", apa, face);
        if (local_pcs.find(gap_name) != local_pcs.end()) {
            const auto& gap = local_pcs.at(gap_name);
            const auto& xbeg = gap.get("xbeg")->elements<float_t>();
            const auto& xend = gap.get("xend")->elements<float_t>();
            const auto& wind = gap.get("wind")->elements<int_t>();
            for (size_t i = 0; i < wind.size(); ++i) {
                cache.dead_gap_w[wind[i]] = {xbeg[i], xend[i]};
            }
        }
    }

    cache.cached[plane] = true;
}

std::pair<double, double> Grouping::get_wire_charge(int apa, int face, int plane, 
                                                   int wire_index, int time_slice) const {
    // Ensure cache is built for this APA/face/plane
    build_wire_cache(apa, face, plane);
    
    auto& gc = this->cache();
    const auto& cache = gc.wire_caches[apa][face];
    
    // Look up charge data
    auto time_it = cache.charge_data[plane].find(time_slice);
    if (time_it == cache.charge_data[plane].end()) {
        return {0.0, 1e12}; // No data for this time slice
    }
    
    auto wire_it = time_it->second.find(wire_index);
    if (wire_it == time_it->second.end()) {
        return {0.0, 1e12}; // No data for this wire
    }
    
    return wire_it->second;
}

const std::unordered_map<int, std::pair<double, double>>*
Grouping::wire_charge_row(int apa, int face, int plane, int time_slice) const {
    build_wire_cache(apa, face, plane);
    auto& gc = this->cache();
    const auto& cache = gc.wire_caches[apa][face];
    auto time_it = cache.charge_data[plane].find(time_slice);
    if (time_it == cache.charge_data[plane].end()) {
        return nullptr;
    }
    return &time_it->second;
}

bool Grouping::is_wire_dead(int apa, int face, int plane,
                           int wire_index, int time_slice) const {
    // Ensure cache is built for this APA/face/plane
    build_wire_cache(apa, face, plane);
    
    auto& gc = this->cache();
    const auto& cache = gc.wire_caches[apa][face];
    
    


    // Look up dead wire x position range
    auto wire_it = cache.dead_wires[plane].find(wire_index);
    if (wire_it == cache.dead_wires[plane].end()) {
        return false; // No dead x range for this wire
    }

    // std::cout << "apa: " << apa << " face: " << face << " plane: " << plane  << " wire_index: " << wire_index << " time_slice: " << time_slice << " " << cache.dead_wires[plane].size() << " " << cache.dead_wires[plane].begin()->first << " " << cache.dead_wires[plane].rbegin()->first << std::endl;
    
    // Convert time_slice to x position
    double time_offset = gc.map_time_offset.at(apa).at(face);
    double drift_speed = gc.map_drift_speed.at(apa).at(face);
    double tick = gc.map_tick.at(apa).at(face);
    auto iface = m_anodes.at(apa)->faces()[face];
    
    double time = time_slice * tick;
    double x_position = time2drift(iface, time_offset, drift_speed, time);
    
    // std::cout << "Wire dead check: apa=" << apa << ", face=" << face 
    //           << ", plane=" << plane << ", wire_index=" << wire_index 
    //           << ", time_slice=" << time_slice 
    //           << ", x_position=" << x_position 
    //           << ", range=(" << wire_it->second.first 
    //           << ", " << wire_it->second.second << ")" << std::endl;

    // Check if x position falls within dead wire range
    const auto& [start_x, end_x] = wire_it->second;
    return (x_position >= start_x && x_position <= end_x);
}


const std::map<int, mapfp_t<std::map<int, std::pair<double, double>>>>& Grouping::all_dead_winds() const {
    // Since we can't return a reference to a temporary, we need a static/member variable
    // Option 1: Use a mutable member to cache the reconstructed data
    static thread_local std::map<int, mapfp_t<std::map<int, std::pair<double, double>>>> reconstructed_dead_winds;
    reconstructed_dead_winds.clear();
    
    // Get all known APA/face combinations from existing cache data
    auto& gc = this->cache();
    
    // First, build cache for all known APA/face/plane combinations
    // We can get these from cluster_wpids or dv_wpids
    for (const auto& wpid : gc.cluster_wpids) {
        int apa = wpid.apa();
        int face = wpid.face();
        int plane = wpid.index();
        if (plane < 3) { // Skip kAllLayers
            build_wire_cache(apa, face, plane);
        }
    }
    
    // Now reconstruct the old format from cached data
    for (const auto& [apa, face_map] : gc.wire_caches) {
        for (const auto& [face, cache] : face_map) {
            for (int plane = 0; plane < 3; ++plane) {
                if (cache.cached[plane]) {
                    // Convert unordered_map to map for compatibility
                    for (const auto& [wire_idx, wire_range] : cache.dead_wires[plane]) {
                        reconstructed_dead_winds[apa][face][plane][wire_idx] = wire_range;
                    }
                }
            }
        }
    }
    
    return reconstructed_dead_winds;
}

// Updated get_dead_winds() function
std::map<int, std::pair<double, double>>& Grouping::get_dead_winds(const int apa, const int face, const int pind) const {
    // Build cache for this specific APA/face/plane
    build_wire_cache(apa, face, pind);
    
    auto& gc = this->cache();
    auto& cache = gc.wire_caches[apa][face];
    
    // Return reference to the cached dead wires for this plane
    return cache.dead_wires[pind];
}

std::map<int, std::pair<double, double>>& Grouping::get_dead_gap_winds(const int apa, const int face) const {
    // The gap registry is loaded alongside the W (plane 2) dead-winds cache.
    build_wire_cache(apa, face, 2);
    return this->cache().wire_caches[apa][face].dead_gap_w;
}


void Grouping::clear_cache() const
{
    this->Mixins::Cached<Grouping, GroupingCache>::clear_cache();

    // This is utterly broken.  #381.
    // m_dead_winds.clear(); 


}

bool Grouping::is_blob_plane_bad(const Blob* blob, int plane, double cut_ratio) const {
    const Cluster* cluster_ptr = blob->cluster();
    if (!cluster_ptr) return true;
    
    const Grouping* grouping = cluster_ptr->grouping();
    if (!grouping) return true;
    
    const auto wpid_val = blob->wpid();
    const int apa = wpid_val.apa();
    const int face = wpid_val.face();
    const int time_slice = blob->slice_index_min();
    
    // Get wire ranges
    int wire_min, wire_max;
    switch (plane) {
        case 0: wire_min = blob->u_wire_index_min(); wire_max = blob->u_wire_index_max(); break;
        case 1: wire_min = blob->v_wire_index_min(); wire_max = blob->v_wire_index_max(); break;
        case 2: wire_min = blob->w_wire_index_min(); wire_max = blob->w_wire_index_max(); break;
        default: return true;
    }
    
    if (wire_min >= wire_max) return true;
    
    // Count dead wires
    int num_dead_wire = 0;
    for (int wire_index = wire_min; wire_index < wire_max; wire_index++) {
        if (grouping->is_wire_dead(apa, face, plane, wire_index, time_slice)) {
            num_dead_wire++;
            if (num_dead_wire > 1 && num_dead_wire >= cut_ratio * (wire_max - wire_min)) {
                // If too many dead wires, consider the plane bad
                return true;
            }
        }
    }
    
    return false;
}


Facade::Flash Facade::Grouping::flash_at(int flash_index) const
{
    Flash flash;                // starts invalid
    if (flash_index < 0) {
        return flash;
    }
    if (! this->has_pc("flash")) {
        return flash;
    }

    // The index must address a row that exists.  Without this, the reads below
    // ran off the end of the arrays: get_element() (Facade_Mixins.h) forwards to
    // Array::element(), an UNCHECKED pointer offset, so a stale index returned
    // raw memory while operator bool() still said "true".  In SBND production
    // 758 of 50699 matched clusters did exactly that (sbnd_xin/docs/99).
    //
    // Bound on the SAME array flashes() sizes its loop with, deliberately: every
    // flash_at() call made from flashes() then passes by construction, so the
    // enumeration path (and with it QLMatching) cannot move -- only a caller
    // resolving a STORED index, i.e. Cluster::get_flash(), can.
    const auto ftime = this->get_pcarray<double>("time", "flash");
    if ((size_t) flash_index >= ftime.size()) {
        return flash;           // stale/foreign index: addresses no flash
    }
    flash.m_valid = true;

    // Read the singular values straight off their spans rather than through
    // get_element().  Validity stays keyed on "time" alone (above), so a PC that
    // omits a companion array -- as a legacy archive may -- still enumerates
    // every flash and merely defaults that one field, exactly as the old
    // get_element(..., def) call did.
    const auto fvalue = this->get_pcarray<double>("value", "flash");
    const auto fident = this->get_pcarray<int>("ident", "flash");
    const auto ftype  = this->get_pcarray<int>("type", "flash");
    const size_t fi = (size_t) flash_index;
    flash.m_time  = ftime[fi];
    flash.m_value = fi < fvalue.size() ? fvalue[fi] : 0.0;
    flash.m_ident = fi < fident.size() ? fident[fi] : -1;
    flash.m_type  = fi < ftype.size()  ? ftype[fi]  : -1;

    if (!(this->has_pc("light") && this->has_pc("flashlight"))) {
        return flash;           // valid, but no per-OpDet info.
    }

    // Spans.  Walk the flashlight join to look up rows in the light PC.
    const auto fl_flash = this->get_pcarray<int>("flash", "flashlight");
    const auto fl_light = this->get_pcarray<int>("light", "flashlight");
    const auto l_idents = this->get_pcarray<int>("ident", "light");
    const auto l_times  = this->get_pcarray<double>("time", "light");
    const auto l_values = this->get_pcarray<double>("value", "light");
    const auto l_errors = this->get_pcarray<double>("error", "light");

    const size_t nfl = fl_light.size();
    for (size_t ifl = 0; ifl < nfl; ++ifl) {
        if (fl_flash[ifl] != flash_index) continue;
        const int light_index = fl_light[ifl];

        flash.m_idents.push_back(l_idents[light_index]);
        flash.m_times.push_back(l_times[light_index]);
        flash.m_values.push_back(l_values[light_index]);
        flash.m_errors.push_back(l_errors[light_index]);
    }

    // Sparse readout-coverage rows (channels with coverage < 1 of this
    // flash's window).  Absent PC (legacy archives) => empty, fully covered.
    if (this->has_pc("flashcov")) {
        const auto c_flash = this->get_pcarray<int>("flash", "flashcov");
        const auto c_chan  = this->get_pcarray<int>("channel", "flashcov");
        const auto c_cov   = this->get_pcarray<double>("cov", "flashcov");
        for (size_t r = 0; r < c_flash.size(); ++r) {
            if (c_flash[r] != flash_index) continue;
            flash.m_cov_idents.push_back(c_chan[r]);
            flash.m_covs.push_back(c_cov[r]);
        }
    }
    return flash;
}

std::vector<Facade::Flash> Facade::Grouping::flashes() const
{
    std::vector<Flash> out;
    if (! this->has_pc("flash")) {
        return out;
    }
    const auto ftime = this->get_pcarray<double>("time", "flash");
    const size_t nflash = ftime.size();
    out.reserve(nflash);
    for (size_t i = 0; i < nflash; ++i) {
        out.push_back(flash_at((int)i));
    }
    return out;
}

Facade::Flash Facade::Grouping::flash_by_gid(int gid) const
{
    Flash flash;                // starts invalid
    if (gid < 0) {
        return flash;
    }
    if (! this->has_pc("opflash")) {
        return flash;           // detector/config that emits no merged flash PC
    }
    const auto ogid  = this->get_pcarray<int>("gid", "opflash");
    const auto otime = this->get_pcarray<double>("time", "opflash");
    const auto och   = this->get_pcarray<int>("ch", "opflash");
    const auto ope   = this->get_pcarray<double>("pe", "opflash");
    const size_t nrow = ogid.size();
    // Every column must cover every row: these are written together, but a
    // hand-built or partially-merged PC need not be, and get_pcarray hands back
    // an UNCHECKED span (see the range guard in flash_at()).
    if (nrow == 0 || otime.size() < nrow || och.size() < nrow || ope.size() < nrow) {
        return flash;
    }

    std::vector<size_t> rows;
    for (size_t i = 0; i < nrow; ++i) {
        if (ogid[i] == gid) rows.push_back(i);
    }
    if (rows.empty()) {
        return flash;           // no such flash in this grouping
    }

    // Sum in ASCENDING CHANNEL order, not row order.  The "value" of the
    // canonical flash PC is FlashTensorToOpticalPCs' `sum += pe` over channels
    // 0..nchan-1, so summing this way reproduces it BIT-EXACTLY; summing in row
    // order does not survive the merge's row interleaving (measured: 27.5%
    // agreement, worst error 1.5e-10, vs 100% in channel order).  Skipped zero
    // channels cannot change a double sum, so dropping them below is safe.
    std::stable_sort(rows.begin(), rows.end(),
                     [&och](size_t a, size_t b) { return och[a] < och[b]; });

    double sum = 0.0;
    std::vector<int> idents;
    std::vector<double> times, values;
    int last_ch = -1;
    for (size_t r : rows) {
        if (och[r] == last_ch) {
            // Two rows for one (gid, channel) => this gid names more than one
            // flash (see the gid-uniqueness precondition in the header).  Refuse
            // rather than return a doubled PE sum from a Frankenstein flash.
            return Flash{};
        }
        last_ch = och[r];
        sum += ope[r];
        if (ope[r] != 0.0) {    // the "light" PC likewise stores only fired channels
            idents.push_back(och[r]);
            times.push_back(otime[r]);
            values.push_back(ope[r]);
        }
    }

    flash.m_valid = true;
    flash.m_time  = otime[rows.front()];   // one time per flash; all rows equal
    flash.m_value = sum;
    // The ident is the GID, not a row index: that is the whole point of this
    // path, and it is what joins a consumer's output back to the "opflash" PC.
    flash.m_ident = gid;
    flash.m_type  = 0;                     // opflash carries no type column
    flash.m_idents = std::move(idents);
    flash.m_times  = std::move(times);
    flash.m_values = std::move(values);
    flash.m_errors.assign(flash.m_idents.size(), 0.0);  // no per-channel error here
    // m_cov_idents / m_covs stay empty: "opflash" carries no coverage column,
    // and empty means "fully covered" by the Flash contract.
    return flash;
}


// Local Variables:
// mode: c++
// c-basic-offset: 4
// End:
