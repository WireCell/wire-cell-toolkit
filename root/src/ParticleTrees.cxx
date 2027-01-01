// See WireCellRoot/ParticleTrees.h.
#include "WireCellRoot/ParticleTrees.h"

#include "WireCellUtil/Exceptions.h"

#include "TFile.h"
#include "TTree.h"

#include <algorithm>
#include <memory>
#include <string>
#include <vector>

using namespace WireCell;

namespace {
    void write_table(TFile* file, const Clus::Facade::Grouping& grouping, const std::string& table, const std::string& name)
    {
        if (!grouping.has_pc(table)) return;
        const auto& pc = grouping.get_pc(table);
        auto cols = pc.keys();
        if (cols.empty()) return;
        std::sort(cols.begin(), cols.end());
        const size_t rows = pc.size_major(), n = cols.size();
        auto* tree = new TTree(name.c_str(), name.c_str());
        tree->SetDirectory(file);    // the file owns it
        std::vector<int> whole(n, 0);
        std::vector<double> number(n, 0);
        std::vector<char> is_whole(n, 0);
        for (size_t i = 0; i < n; ++i) {
            const auto a = pc.get(cols[i]);
            is_whole[i] = a->is_type<int>();
            if (!is_whole[i] && !a->is_type<double>()) raise<ValueError>("ParticleTrees: column %s of %s is neither int nor double", cols[i], table);
            if (is_whole[i]) tree->Branch(cols[i].c_str(), &whole[i], (cols[i] + "/I").c_str());
            else tree->Branch(cols[i].c_str(), &number[i], (cols[i] + "/D").c_str());
        }
        for (size_t r = 0; r < rows; ++r) {
            for (size_t i = 0; i < n; ++i) {
                const auto a = pc.get(cols[i]);
                if (is_whole[i]) whole[i] = a->elements<int>()[r];
                else number[i] = a->elements<double>()[r];
            }
            tree->Fill();
        }
        tree->ResetBranchAddresses();    // the tree lives on in the file, the numbers above do not
    }
}  // namespace

void Root::write_particle_trees(TFile* output_tf, const Clus::Facade::Grouping& grouping)
{
    write_table(output_tf, grouping, "pf_pieces", "T_particle_tree");
    write_table(output_tf, grouping, "ia_starts", "T_particle_start");
    write_table(output_tf, grouping, "stopping_muons", "T_stopping_muons");
}
