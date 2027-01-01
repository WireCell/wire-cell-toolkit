// write_particle_trees (pr_ml doc 123, O1133): the tables of the particle networks as trees of the fit file; nothing without them.
#include "WireCellClus/Facade.h"
#include "WireCellClus/ParticleTable.h"
#include "WireCellClus/StoppingMuons.h"
#include "WireCellRoot/ParticleTrees.h"
#include "WireCellUtil/PointTree.h"
#include "WireCellUtil/doctest.h"

#include "TMemFile.h"
#include "TTree.h"

#include <memory>

using namespace WireCell;
using namespace WireCell::Clus;

TEST_CASE("particle trees: a row per piece and per interaction, and nothing without the tables")
{
    PointCloud::Tree::Points::node_t root;
    auto& g = root.value.facade<Facade::Ensemble>()->make_grouping("live");
    TMemFile file("particle_trees.root", "RECREATE");
    Root::write_particle_trees(&file, g);
    CHECK(file.GetListOfKeys()->GetEntries() == 0);
    CHECK(file.Get("T_particle_tree") == nullptr);

    std::vector<ParticleTable::Row> rows(3);
    for (int i = 0; i < 3; ++i) {
        rows[i].piece = i;
        rows[i].group = 0;
        rows[i].q = 10.5 * i;
    }
    rows[0].parent = -1;
    rows[0].link = 5;
    rows[1].parent = 0;
    rows[1].link = 1;
    ParticleTable::store(g, rows);
    g.local_pcs()["ia_starts"] = PointCloud::Dataset({{"group", PointCloud::Array(std::vector<int>{0})}, {"x", PointCloud::Array(std::vector<double>{-12.5})}});
    Root::write_particle_trees(&file, g);

    auto* tree = dynamic_cast<TTree*>(file.Get("T_particle_tree"));
    REQUIRE(tree);
    CHECK(tree->GetEntries() == 3);
    CHECK(tree->GetListOfBranches()->GetEntries() == 14);
    int parent = 9, link = 9;
    double q = 0;
    tree->SetBranchAddress("parent", &parent);
    tree->SetBranchAddress("link", &link);
    tree->SetBranchAddress("q", &q);
    tree->GetEntry(1);
    CHECK(parent == 0);
    CHECK(link == 1);
    CHECK(q == 10.5);
    tree->GetEntry(2);
    CHECK(parent == -2);
    CHECK(link == 8);
    auto* start = dynamic_cast<TTree*>(file.Get("T_particle_start"));
    REQUIRE(start);
    CHECK(start->GetEntries() == 1);
    double x = 0;
    start->SetBranchAddress("x", &x);
    start->GetEntry(0);
    CHECK(x == -12.5);
    CHECK(file.Get("T_stopping_muons") == nullptr);    // no such table, no such tree
}

TEST_CASE("particle trees: the stopping muons")
{
    PointCloud::Tree::Points::node_t root;
    auto& g = root.value.facade<Facade::Ensemble>()->make_grouping("live");
    std::vector<StoppingMuons::Row> rows(2);
    rows[0].muon = 3;
    rows[1].muon = 4;
    rows[1].electron = 7;
    rows[1].face = 40.5;
    StoppingMuons::store(g, rows);
    TMemFile file("stopping_muons.root", "RECREATE");
    Root::write_particle_trees(&file, g);
    CHECK(file.Get("T_particle_tree") == nullptr);
    auto* tree = dynamic_cast<TTree*>(file.Get("T_stopping_muons"));
    REQUIRE(tree);
    CHECK(tree->GetEntries() == 2);
    int electron = 0;
    double face = 0;
    tree->SetBranchAddress("electron", &electron);
    tree->SetBranchAddress("face", &face);
    tree->GetEntry(0);
    CHECK(electron == -1);
    tree->GetEntry(1);
    CHECK(electron == 7);
    CHECK(face == 40.5);
    tree->ResetBranchAddresses();
}
