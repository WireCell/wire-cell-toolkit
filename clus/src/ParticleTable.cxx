// See ParticleTable.h.
#include "WireCellClus/ParticleTable.h"
#include "WireCellClus/ParticleTree.h"
#include "WireCellUtil/Exceptions.h"

#include <map>
#include <utility>

using namespace WireCell;
using namespace WireCell::Clus;
using ParticleTable::Row;

namespace {
    const std::vector<std::pair<std::string, int Row::*>> kWhole{{"piece", &Row::piece}, {"old", &Row::old}, {"group", &Row::group}, {"kind", &Row::kind}, {"volume", &Row::volume}, {"line", &Row::line},
                                                                 {"parent", &Row::parent}, {"link", &Row::link}, {"parent1", &Row::parent1}, {"link1", &Row::link1}, {"chain", &Row::chain}};
    const std::vector<std::pair<std::string, double Row::*>> kNumber{{"arc0", &Row::arc0}, {"arc1", &Row::arc1}, {"q", &Row::q}};

    void check(const std::vector<Row>& rows, int Row::*parent, int Row::*link)
    {
        const int n = rows.size();
        std::vector<char> done(n, 0);
        for (int i = 0; i < n; ++i) {
            const int p = rows[i].*parent, l = rows[i].*link;
            if (p < ParticleTree::kNone || p >= n || p == i) raise<ValueError>("ParticleTable: piece %d hangs from %d, which is no other piece", i, p);
            if (l < 0 || l >= ParticleTree::kNumLinks) raise<ValueError>("ParticleTable: piece %d has the link %d", i, l);
            if (p >= 0 && rows[p].group != rows[i].group) raise<ValueError>("ParticleTable: piece %d hangs from another interaction", i);
        }
        for (int i = 0; i < n; ++i) {
            std::vector<int> way;
            int x = i;
            while (x >= 0 && !done[x]) {
                if (static_cast<int>(way.size()) > n) raise<ValueError>("ParticleTable: a loop at piece %d", i);
                way.push_back(x);
                x = rows[x].*parent;
            }
            for (int w : way) done[w] = 1;
        }
    }
}  // namespace

void ParticleTable::store(Facade::Grouping& grouping, const std::vector<Row>& rows, const std::string& name)
{
    for (size_t i = 0; i < rows.size(); ++i) {
        if (rows[i].piece != static_cast<int>(i)) raise<ValueError>("ParticleTable: row %d holds piece %d", i, rows[i].piece);
    }
    check(rows, &Row::parent, &Row::link);
    check(rows, &Row::parent1, &Row::link1);
    std::map<std::string, PointCloud::Array> columns;
    for (const auto& [key, member] : kWhole) {
        std::vector<int> v;
        for (const auto& r : rows) v.push_back(r.*member);
        columns.emplace(key, PointCloud::Array(v));
    }
    for (const auto& [key, member] : kNumber) {
        std::vector<double> v;
        for (const auto& r : rows) v.push_back(r.*member);
        columns.emplace(key, PointCloud::Array(v));
    }
    grouping.local_pcs()[name] = PointCloud::Dataset(columns);
}

std::vector<Row> ParticleTable::load(const Facade::Grouping& grouping, const std::string& name)
{
    if (!grouping.has_pc(name)) return {};
    const auto& pc = grouping.get_pc(name);
    std::vector<Row> rows(pc.size_major());
    const auto column = [&](const std::string& key) {
        const auto a = pc.get(key);
        if (!a) raise<ValueError>("ParticleTable: '%s' has no column %s", name, key);
        return a;
    };
    for (const auto& [key, member] : kWhole) {
        const auto v = column(key)->elements<int>();
        for (size_t i = 0; i < rows.size(); ++i) rows[i].*member = v[i];
    }
    for (const auto& [key, member] : kNumber) {
        const auto v = column(key)->elements<double>();
        for (size_t i = 0; i < rows.size(); ++i) rows[i].*member = v[i];
    }
    return rows;
}
