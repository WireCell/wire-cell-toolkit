// pr_ml docs 92 (O825, O829) and 109: see WireCellRoot/ShowerTrees.h.  write_table is PdvdPrMagnifyTrackingVisitor::write_pc_tree, duplicated so
// that the writer in production stays as it is.
#include "WireCellRoot/ShowerTrees.h"
#include "WireCellClus/Facade_Cluster.h"

#include "TFile.h"
#include "TTree.h"

#include <algorithm>
#include <vector>

using namespace WireCell;

namespace {
void write_table(TFile* output_tf, WireCell::Clus::Facade::Grouping& grouping, const std::string& pcname, const std::string& treename)
{
    namespace PC = WireCell::PointCloud;
    // pass 1: does any cluster carry it, and with which columns?
    std::vector<std::string> cols;
    bool any = false;
    for (const auto* cluster : grouping.children()) {
        if (!cluster->has_pc(pcname)) continue;
        const auto& pc = cluster->get_pc(pcname);
        if (pc.empty()) continue;
        any = true;
        if (cols.empty()) {
            cols = pc.keys();
            std::sort(cols.begin(), cols.end());
        }
    }
    if (!any || cols.empty()) return;

    TTree* tree = new TTree(treename.c_str(), treename.c_str());
    tree->SetDirectory(output_tf);
    int cluster_id{0};
    tree->Branch("cluster_id", &cluster_id, "cluster_id/I");
    // Branch buffers: fixed addresses for the tree's lifetime.
    std::vector<int> ibuf(cols.size(), 0);
    std::vector<double> dbuf(cols.size(), 0.0);
    std::vector<int> is_int(cols.size(), 0);
    {
        // dtype from the first carrier
        const Clus::Facade::Cluster* first = nullptr;
        for (const auto* cluster : grouping.children()) {
            if (cluster->has_pc(pcname) && !cluster->get_pc(pcname).empty()) { first = cluster; break; }
        }
        const auto& pc = first->get_pc(pcname);
        for (size_t i = 0; i < cols.size(); ++i) {
            const auto arr = pc.get(cols[i]);
            is_int[i] = (arr && arr->is_type<int>()) ? 1 : 0;
            if (cols[i] == "cluster_id") { is_int[i] = -1; continue; }  // already a branch
            if (is_int[i]) tree->Branch(cols[i].c_str(), &ibuf[i], (cols[i] + "/I").c_str());
            else           tree->Branch(cols[i].c_str(), &dbuf[i], (cols[i] + "/D").c_str());
        }
    }
    for (const auto* cluster : grouping.children()) {
        if (!cluster->has_pc(pcname)) continue;
        const auto& pc = cluster->get_pc(pcname);
        if (pc.empty()) continue;
        cluster_id = cluster->get_cluster_id();
        const size_t nrows = pc.size_major();
        for (size_t r = 0; r < nrows; ++r) {
            for (size_t i = 0; i < cols.size(); ++i) {
                if (is_int[i] < 0) continue;
                const auto arr = pc.get(cols[i]);
                if (!arr || arr->size_major() <= r) { ibuf[i] = 0; dbuf[i] = 0; continue; }
                if (is_int[i]) ibuf[i] = arr->elements<int>()[r];
                else if (arr->is_type<double>()) dbuf[i] = arr->elements<double>()[r];
                else if (arr->is_type<float>()) dbuf[i] = arr->elements<float>()[r];
                else if (arr->is_type<int>()) dbuf[i] = arr->elements<int>()[r];
                else dbuf[i] = 0;
            }
            tree->Fill();
        }
    }
}
}

void Root::write_shower_trees(TFile* output_tf, Clus::Facade::Grouping& grouping)
{
    write_table(output_tf, grouping, "shower_body", "T_shower_body");
    write_table(output_tf, grouping, "shower_body_profile", "T_shower_body_profile");
    write_table(output_tf, grouping, "segment_body", "T_segment_body");
    write_table(output_tf, grouping, "shower_trunk", "T_shower_trunk");
}
