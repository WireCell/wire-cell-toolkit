// ClusteringParticleTree -- what every piece of charge hangs from, inside the job (pr_ml doc 123, O1139, step 17 of the port; steps 8 to 16
// joined: InterCut.h, FitValues.h, InterPieces.h, ParticleNet.h, ParticleTree.h, SecondPass.h, ParticleTable.h).
//
// Runs after ClusteringInteractions (ia_points, ia_pieces), the track fit, and ClusteringVertexFinder (ia_starts).
//   Interactions with a found start: finer pieces, near the start finer still, if its column "finer" does not say 0 (an entry point, O1121),
//     or near the lower end of a cosmic, if the table of starts names one (O1187);
//     values of the fit; possible parents; the first network and the
//     best tree of its answers; parts, the second network, and the tree of the parts put back onto the pieces.       chain = 1
//   All others: the fallback network, which knows no start, once, on the pieces of ClusteringInteractions.           chain = 0
// Result, lengths in mm, x in the frame of the graph and the fit:
//   on every cluster with ia_points a cloud (default "pf_points"), rows as there: piece
//   on the grouping the table of ParticleTable.h (default "pf_pieces"), first the pieces of chain 1, then those of chain 0
//
// The values of pieces and rows are made with all pieces of the event, as in the training; then only the interactions of the chain are given
// to its networks.  Rows never lead from one interaction to another.
//
// A NEW component: absent from every existing pipeline => no output changes unless a config names it.  It changes nothing in the event but for
// its two results.  Deterministic: points in the order of InterImage::read, pieces by number.

#include "WireCellClus/ClusteringFuncs.h"
#include "WireCellClus/Facade_Cluster.h"
#include "WireCellClus/Facade_Grouping.h"
#include "WireCellClus/FitTables.h"
#include "WireCellClus/FitValues.h"
#include "WireCellClus/IEnsembleVisitor.h"
#include "WireCellClus/InterCut.h"
#include "WireCellClus/InterImage.h"
#include "WireCellClus/InterPieces.h"
#include "WireCellClus/MlprInput.h"
#include "WireCellClus/ParticleNet.h"
#include "WireCellClus/ParticleTable.h"
#include "WireCellClus/ParticleTree.h"
#include "WireCellClus/SecondPass.h"

#include "WireCellAux/Logger.h"
#include "WireCellAux/SimpleTensor.h"
#include "WireCellAux/SimpleTensorSet.h"
#include "WireCellIface/IConfigurable.h"
#include "WireCellIface/ITensorForward.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/cnpy.h"

#include <algorithm>
#include <array>
#include <memory>
#include <optional>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

class ClusteringParticleTree;
WIRECELL_FACTORY(ClusteringParticleTree, ClusteringParticleTree, WireCell::INamed, WireCell::IConfigurable,
                 WireCell::Clus::IEnsembleVisitor)

using namespace WireCell;
using namespace WireCell::Clus;
using namespace WireCell::Clus::Facade;
using InterPieces::Point3;

class ClusteringParticleTree : public Aux::Logger, public IConfigurable, public Clus::IEnsembleVisitor {
  public:
    ClusteringParticleTree()
      : Aux::Logger("ClusteringParticleTree", "clus")
    {
    }
    virtual ~ClusteringParticleTree() {}

    virtual Configuration default_configuration() const
    {
        Configuration cfg;
        cfg["grouping"] = m_grouping;
        cfg["graph"] = m_graph;
        cfg["ia_points"] = m_ia_points;
        cfg["ia_pieces"] = m_ia_pieces;
        cfg["ia_starts"] = m_ia_starts;
        cfg["points"] = m_points;
        cfg["pieces"] = m_pieces;
        cfg["cloud"] = m_names.cloud;
        cfg["corrected_x"] = m_names.corrected_x;
        cfg["first"] = "";
        cfg["second"] = "";
        cfg["near"] = static_cast<int>(m_near);
        cfg["near_fallback"] = static_cast<int>(m_near_fallback);
        cfg["dump"] = m_dump;
        return cfg;
    }

    // grouping    name of the grouping
    // graph, volumes, past_cathode, cloud, corrected_x    the same as ClusteringInteractions'
    // ia_points, ia_pieces, ia_starts    the results of the two components before; without the last one no interaction has a start
    // first, second   type:name of the two networks for interactions with a start, each an ITensorForward; both or none
    // fallback        type:name of the network without a start; needed
    // near, near_fallback   neighbours of a piece that may be its parent; they belong to the networks
    // points, pieces   names of the two results
    // dump        npz file with the networks' questions and answers, for tests; empty = none
    virtual void configure(const Configuration& cfg)
    {
        m_grouping = get(cfg, "grouping", m_grouping);
        m_graph = get(cfg, "graph", m_graph);
        m_ia_points = get(cfg, "ia_points", m_ia_points);
        m_ia_pieces = get(cfg, "ia_pieces", m_ia_pieces);
        m_ia_starts = get(cfg, "ia_starts", m_ia_starts);
        m_points = get(cfg, "points", m_points);
        m_pieces = get(cfg, "pieces", m_pieces);
        m_names.cloud = get(cfg, "cloud", m_names.cloud);
        m_names.corrected_x = get(cfg, "corrected_x", m_names.corrected_x);
        m_dump = get(cfg, "dump", m_dump);
        const int near = get(cfg, "near", static_cast<int>(m_near)), other = get(cfg, "near_fallback", static_cast<int>(m_near_fallback));
        if (near < 1 || other < 1) raise<ValueError>("ClusteringParticleTree: near and near_fallback are at least 1");
        m_near = near;
        m_near_fallback = other;
        if (m_graph.empty()) raise<ValueError>("ClusteringParticleTree: no graph file");
        m_detector = InterImage::detector(cfg);
        const auto first = get<std::string>(cfg, "first", ""), second = get<std::string>(cfg, "second", ""), fallback = get<std::string>(cfg, "fallback", "");
        if (fallback.empty()) raise<ValueError>("ClusteringParticleTree: the network \"fallback\" is needed");
        if (first.empty() != second.empty()) raise<ValueError>("ClusteringParticleTree: \"first\" and \"second\" go together");
        m_first = m_second = nullptr;
        if (!first.empty()) {
            m_first = Factory::find_tn<ITensorForward>(first);
            m_second = Factory::find_tn<ITensorForward>(second);
        }
        m_fallback = Factory::find_tn<ITensorForward>(fallback);
    }

    virtual void visit(Ensemble& ensemble) const
    {
        auto vec = ensemble.with_name(m_grouping);
        if (vec.empty()) {
            log->warn("no '{}' grouping, skipping", m_grouping);
            return;
        }
        auto& grouping = *vec.at(0);
        if (!grouping.has_pc(m_ia_pieces)) {
            log->debug("no '{}' on the grouping, nothing to do", m_ia_pieces);
            return;
        }
        Work w;
        w.event = InterImage::read(grouping, m_detector, m_names);
        w.graph = InterImage::read_graph(m_graph);
        const auto whole = InterPieces::make_pieces(w.event.image, m_detector.geometry, w.graph);
        const auto group = column<int>(grouping.get_pc(m_ia_pieces), m_ia_pieces, "group");
        check(whole, w.event, group);
        const auto starts = found_starts(grouping, group);
        {
            const auto t = FitValues::tables(grouping);
            w.fits = FitValues::line_fits(t.segments, t.members, w.graph.lines);
            w.profiles = t.profiles;
        }

        std::vector<char> with(starts.size()), without(starts.size());
        for (size_t g = 0; g < starts.size(); ++g) {
            with[g] = starts[g].has_value();
            without[g] = !with[g];
        }
        std::vector<ParticleTable::Row> rows;
        std::vector<int> point_piece(w.event.cluster.size(), -1);
        if (std::count(with.begin(), with.end(), 1)) {
            if (!m_first) raise<ValueError>("ClusteringParticleTree: an interaction has a start, but there are no networks \"first\" and \"second\"");
            std::vector<std::optional<Point3>> start;
            const auto finer_near = near_starts(grouping, starts.size());
            for (int g : group) start.push_back(finer_near.at(g) ? starts.at(g) : std::nullopt);
            auto finer = InterPieces::cut_pieces(whole, w.event.image, start);
            if (const auto places = cut_places(grouping, starts.size()); !places.empty()) {
                std::vector<std::optional<Point3>> place;
                for (int o : finer.old) place.push_back(places.at(group.at(o)));
                auto again = InterPieces::cut_again(finer, w.event.image, place);
                log->debug("finer near the lower ends of cosmics: {} pieces in place of {}", again.old.size(), finer.old.size());
                finer = std::move(again);
            }
            std::vector<int> of;
            for (int o : finer.old) of.push_back(group.at(o));
            const auto pass = first_pass(w, finer.pieces, of, with, starts, m_near, m_first);
            const auto parts = SecondPass::make_parts(pass.pieces, pass.rows, pass.tree);
            const auto q = SecondPass::question(parts);
            const auto a = ask(m_second, "second",
                               {tensor<float>({q.parts, SecondPass::kPartValues}, q.xn), tensor<int64_t>({q.parts}, q.kind), tensor<float>({q.rows, SecondPass::kRowValues}, q.xe), tensor<int64_t>({q.rows}, q.c),
                                tensor<int64_t>({q.rows}, q.p), tensor<int64_t>({q.rows}, q.ck), tensor<int64_t>({1}, {q.interactions})},
                               q.rows);
            const auto tree = SecondPass::put_back(parts, pass.tree, a.first, a.second);
            log->debug("with a start: {} interactions, {} pieces, {} rows, {} parts, {} rows of parts", pass.pieces.starts.size(), pass.number.size(), pass.rows.child.size(), q.parts, q.rows);
            add(rows, point_piece, finer.pieces, finer.old, of, pass, tree, 1);
            dump("first", pass, true);
            if (!m_dump.empty()) {
                save("second_sp", a.first, {a.first.size()});
                save("second_sl", a.second, {a.second.size()});
            }
        }
        if (std::count(without.begin(), without.end(), 1)) {
            std::vector<int> old(whole.pieces.size());
            for (size_t i = 0; i < old.size(); ++i) old[i] = static_cast<int>(i);
            const auto pass = first_pass(w, whole, group, without, starts, m_near_fallback, m_fallback);
            log->debug("without a start: {} interactions, {} pieces, {} rows", pass.pieces.starts.size(), pass.number.size(), pass.rows.child.size());
            const bool first = rows.empty();
            add(rows, point_piece, whole, old, group, pass, pass.tree, 0);
            dump("fallback", pass, first);
        }

        ParticleTable::store(grouping, rows, m_pieces);
        size_t at = 0;
        for (const auto& [cluster, n] : w.event.parts) {
            PointCloud::Dataset ds;
            ds.add("piece", PointCloud::Array(std::vector<int>(point_piece.begin() + at, point_piece.begin() + at + n)));
            cluster->local_pcs()[m_points] = std::move(ds);
            at += n;
        }
        if (!m_dump.empty()) save("point_piece", point_piece, {point_piece.size()});
    }

  private:
    struct Work {
        InterImage::Event event;
        InterPieces::Graph graph;
        std::vector<FitValues::LineFit> fits;
        std::vector<FitValues::Profile> profiles;
    };
    // the interactions of one chain: their pieces and rows, numbered from 0, and the first tree
    struct Pass {
        std::vector<int> number;    // of each piece here: its number among all pieces
        SecondPass::Pieces pieces;
        SecondPass::Rows rows;
        ParticleTree::Tree tree;
    };

    template <class T>
    static std::vector<T> column(const PointCloud::Dataset& ds, const std::string& cloud, const std::string& name)
    {
        const auto arr = ds.get(name);
        if (!arr || !arr->is_type<T>()) raise<ValueError>("ClusteringParticleTree: \"%s\" has no column \"%s\" of the right type", cloud, name);
        const auto v = arr->elements<T>();
        return std::vector<T>(v.begin(), v.end());
    }

    // the pieces made here must be those that ClusteringInteractions numbered
    void check(const InterPieces::Pieces& p, const InterImage::Event& ev, const std::vector<int>& group) const
    {
        if (group.size() != p.pieces.size()) raise<ValueError>("ClusteringParticleTree: %d pieces, but \"%s\" has %d", p.pieces.size(), m_ia_pieces, group.size());
        size_t at = 0;
        for (const auto& [cluster, n] : ev.parts) {
            if (!cluster->has_pc(m_ia_points)) raise<ValueError>("ClusteringParticleTree: cluster %d has points, but no \"%s\"", cluster->get_cluster_id(), m_ia_points);
            const auto piece = column<int>(cluster->get_pc(m_ia_points), m_ia_points, "piece");
            if (piece.size() != n || !std::equal(piece.begin(), piece.end(), p.point_piece.begin() + at)) {
                raise<ValueError>("ClusteringParticleTree: cluster %d: its points stand in other pieces than in \"%s\"", cluster->get_cluster_id(), m_ia_points);
            }
            at += n;
        }
    }

    // by number of the interaction
    std::vector<std::optional<Point3>> found_starts(const Grouping& grouping, const std::vector<int>& group) const
    {
        std::vector<std::optional<Point3>> out(group.empty() ? 0 : 1 + *std::max_element(group.begin(), group.end()));
        if (!grouping.has_pc(m_ia_starts)) return out;
        const auto& ds = grouping.get_pc(m_ia_starts);
        const auto g = column<int>(ds, m_ia_starts, "group"), found = column<int>(ds, m_ia_starts, "found");
        const auto x = column<double>(ds, m_ia_starts, "x"), y = column<double>(ds, m_ia_starts, "y"), z = column<double>(ds, m_ia_starts, "z");
        for (size_t i = 0; i < g.size(); ++i) {
            if (!found[i]) continue;
            if (g[i] < 0 || size_t(g[i]) >= out.size()) raise<ValueError>("ClusteringParticleTree: \"%s\" names interaction %d of %d", m_ia_starts, g[i], out.size());
            out[g[i]] = Point3{x[i], y[i], z[i]};
        }
        return out;
    }

    // Is the image cut finer near the start of an interaction?  Yes, where a neutrino was found; an entry point of a cosmic muon or a beam particle
    // is known to the networks only (O1121).  The column "finer" of the starts says so; without it every start is a neutrino's.
    std::vector<char> near_starts(const Grouping& grouping, size_t interactions) const
    {
        std::vector<char> out(interactions, 1);
        if (!grouping.has_pc(m_ia_starts)) return out;
        const auto& ds = grouping.get_pc(m_ia_starts);
        if (!ds.has("finer")) return out;
        const auto g = column<int>(ds, m_ia_starts, "group"), finer = column<int>(ds, m_ia_starts, "finer");
        for (size_t i = 0; i < g.size(); ++i) {
            if (g[i] >= 0 && size_t(g[i]) < out.size()) out[g[i]] = finer[i] != 0;
        }
        return out;
    }

    // By number of the interaction: another place near which its clumps are cut finer, a cosmic's lower end (O1187).  Empty if the table of starts
    // has no column "cut", that is unless ClusteringEntryPoints was asked for it.
    std::vector<std::optional<Point3>> cut_places(const Grouping& grouping, size_t interactions) const
    {
        if (!grouping.has_pc(m_ia_starts)) return {};
        const auto& ds = grouping.get_pc(m_ia_starts);
        if (!ds.has("cut")) return {};
        std::vector<std::optional<Point3>> out(interactions);
        const auto g = column<int>(ds, m_ia_starts, "group"), cut = column<int>(ds, m_ia_starts, "cut");
        const auto x = column<double>(ds, m_ia_starts, "cut_x"), y = column<double>(ds, m_ia_starts, "cut_y"), z = column<double>(ds, m_ia_starts, "cut_z");
        for (size_t i = 0; i < g.size(); ++i) {
            if (g[i] >= 0 && size_t(g[i]) < out.size() && cut[i]) out[g[i]] = Point3{x[i], y[i], z[i]};
        }
        return out;
    }

    template <class T>
    static ITensor::pointer tensor(const ITensor::shape_t& shape, std::vector<T> v)
    {
        v.resize(v.size() + 1);    // an empty vector may have no address
        return std::make_shared<Aux::SimpleTensor>(shape, v.data());
    }
    // for each row the score of its parent, and kNumLinks scores of its link
    std::pair<std::vector<float>, std::vector<float>> ask(const ITensorForward::pointer& net, const char* name, const ITensor::vector& in, size_t rows) const
    {
        const auto got = net->forward(std::make_shared<Aux::SimpleTensorSet>(0, Configuration(), std::make_shared<ITensor::vector>(in)));
        Mlpr::clear_wide_registers();
        if (!got || got->tensors()->size() != 2) raise<RuntimeError>("ClusteringParticleTree: the network \"%s\" gave no answer of two arrays", name);
        std::array<std::vector<float>, 2> out;
        for (int k = 0; k < 2; ++k) {
            const auto t = got->tensors()->at(k);
            const size_t want = rows * (k ? ParticleTree::kNumLinks : 1);
            if (t->element_type() != typeid(float) || t->size() != want * sizeof(float)) raise<RuntimeError>("ClusteringParticleTree: answer %d of the network \"%s\" has another type or size", k, name);
            const auto* a = reinterpret_cast<const float*>(t->data());
            out[k].assign(a, a + want);
        }
        return {out[0], out[1]};
    }

    Pass first_pass(const Work& w, const InterPieces::Pieces& p, const std::vector<int>& group, const std::vector<char>& wanted, const std::vector<std::optional<Point3>>& starts, size_t near,
                    const ITensorForward::pointer& net) const
    {
        const auto& im = w.event.image;
        const auto& geo = m_detector.geometry;
        std::vector<FitValues::Part> part;
        // In 32 bits, as the trained programs store the ends of a piece: a fit point exactly 30 mm from an end belongs to that end or not by the
        // last digit, and the median charge of the end then moves by some per cent
        for (const auto& a : p.pieces) part.push_back({a.line, {Mlpr::through_float(a.arc[0]), Mlpr::through_float(a.arc[1])}});
        const auto fit = FitValues::piece_values(part, w.fits, w.profiles, w.graph.lines, w.graph.trunks);
        const auto parents = InterPieces::possible_parents(p, im, geo, w.graph, group, near);
        const auto values = InterPieces::particle_input(p, im, geo, w.graph, parents, fit.trunk_piece);

        // only the wanted interactions, everything numbered anew
        Pass out;
        InterPieces::Pieces few;
        InterPieces::ParticleInput in;
        std::vector<ParticleNet::FitRow> fit_few;
        std::vector<InterPieces::Parent> rows;
        std::vector<std::array<float, 3>> place;
        std::vector<int> here(p.pieces.size(), -1), ia(wanted.size(), -1), ia_few;
        for (size_t g = 0; g < wanted.size(); ++g) {
            if (!wanted[g]) continue;
            ia[g] = place.size();
            const Point3 s = starts[g].value_or(Point3{0, 0, 0});
            place.push_back({static_cast<float>(s[0]), static_cast<float>(s[1]), static_cast<float>(s[2])});
            out.pieces.starts.push_back({place.back()[0], place.back()[1], place.back()[2]});
        }
        for (size_t i = 0; i < p.pieces.size(); ++i) {
            const int g = group[i];
            if (!wanted[g]) continue;
            here[i] = out.number.size();
            out.number.push_back(i);
            const auto& a = p.pieces[i];
            InterPieces::Piece b;    // without its points
            b.kind = a.kind;
            b.volume = a.volume;
            b.line = a.line;
            b.arc = a.arc;
            b.q = a.q;
            few.pieces.push_back(b);
            in.pieces.push_back(values.pieces[i]);
            fit_few.push_back(fit.pieces[i]);
            ia_few.push_back(ia[g]);
            out.pieces.kind.push_back(a.kind);
            out.pieces.volume.push_back(a.volume);
            out.pieces.charge.push_back(static_cast<float>(a.q));
        }
        out.pieces.interaction = ia_few;
        out.pieces.fit = fit_few;
        for (size_t r = 0; r < parents.size(); ++r) {
            auto a = parents[r];
            if (here[a.piece] < 0) continue;
            a.piece = here[a.piece];
            if (a.parent >= 0) a.parent = here[a.parent];    // of the same interaction
            rows.push_back(a);
            in.rows.push_back(values.rows[r]);
            out.rows.child.push_back(a.piece);
            out.rows.parent.push_back(a.parent);
        }
        for (size_t c = 0; c < values.cells.size(); ++c) {
            const int i = here[values.cell_piece[c]];
            if (i < 0) continue;
            in.cell_piece.push_back(i);
            in.cells.push_back(values.cells[c]);
            out.pieces.cell_piece.push_back(i);
            out.pieces.cells.push_back({values.cells[c][0], values.cells[c][1], values.cells[c][2]});
        }
        for (size_t e = 0; e < values.end_piece.size(); ++e) {
            const int i = here[values.end_piece[e]];
            if (i < 0) continue;
            in.end_piece.push_back(i);
            in.end_point.push_back(values.end_point[e]);
            in.end_direction.push_back(values.end_direction[e]);
        }

        const auto q = ParticleNet::first_input(few, in, fit_few, rows, ia_few, place);
        const size_t n = q.pieces, m = q.rows;
        const size_t known = ParticleNet::kKnownFitValues;
        std::tie(out.rows.parent_score, out.rows.link_score) =
            ask(net, near == m_near && net == m_first ? "first" : "fallback",
                {tensor<float>({n, InterPieces::kParticlePieceValues}, q.xn), tensor<float>({n, known}, q.g), tensor<float>({n, known}, q.gk), tensor<int64_t>({n}, q.kind),
                 tensor<float>({n, ParticleNet::kStartValues}, q.s), tensor<float>({m, InterPieces::kParticleRowValues}, q.xe), tensor<int64_t>({m}, q.c), tensor<int64_t>({m}, q.p), tensor<int64_t>({m}, q.ck),
                 tensor<float>({m}, q.rk), tensor<float>({m}, q.ds), tensor<int64_t>({1}, {static_cast<int64_t>(q.interactions)})},
                m);
        out.tree = ParticleTree::decode(n, out.rows.child, out.rows.parent, out.rows.parent_score, out.rows.link_score);
        return out;
    }

    static void add(std::vector<ParticleTable::Row>& rows, std::vector<int>& point_piece, const InterPieces::Pieces& p, const std::vector<int>& old, const std::vector<int>& group, const Pass& pass,
                    const ParticleTree::Tree& last, int chain)
    {
        const int base = rows.size();
        const auto at = [&](int parent) { return parent < 0 ? parent : base + parent; };
        for (size_t k = 0; k < pass.number.size(); ++k) {
            const int i = pass.number[k];
            const auto& a = p.pieces[i];
            ParticleTable::Row r;
            r.piece = base + k;
            r.old = old[i];
            r.group = group[i];
            r.kind = a.kind;
            r.volume = a.volume;
            r.line = a.line;
            r.arc0 = a.arc[0];
            r.arc1 = a.arc[1];
            r.q = a.q;
            r.parent = at(last.parent[k]);
            r.link = last.link[k];
            r.parent1 = at(pass.tree.parent[k]);
            r.link1 = pass.tree.link[k];
            r.chain = chain;
            rows.push_back(r);
            for (size_t row : a.points) point_piece[row] = r.piece;
        }
    }

    template <class T>
    void save(const std::string& name, const std::vector<T>& v, const std::vector<size_t>& shape, bool first = false) const
    {
        static const T none{};
        cnpy::npz_save(m_dump, name, v.empty() ? &none : v.data(), shape, first ? "w" : "a");
    }
    void dump(const std::string& which, const Pass& a, bool first) const
    {
        if (m_dump.empty()) return;
        std::vector<float> fit;
        for (const auto& f : a.pieces.fit) fit.insert(fit.end(), f.begin(), f.end());
        save(which + "_number", a.number, {a.number.size()}, first);
        save(which + "_fit", fit, {a.pieces.fit.size(), FitValues::kFitValues});
        save(which + "_child", a.rows.child, {a.rows.child.size()});
        save(which + "_parent", a.rows.parent, {a.rows.parent.size()});
        save(which + "_sp", a.rows.parent_score, {a.rows.parent_score.size()});
        save(which + "_sl", a.rows.link_score, {a.rows.child.size(), static_cast<size_t>(ParticleTree::kNumLinks)});
    }

    std::string m_grouping{"live"}, m_graph, m_ia_points{"ia_points"}, m_ia_pieces{"ia_pieces"}, m_ia_starts{"ia_starts"}, m_points{"pf_points"}, m_pieces{"pf_pieces"}, m_dump;
    InterImage::Names m_names;
    InterImage::Detector m_detector;
    ITensorForward::pointer m_first, m_second, m_fallback;
    size_t m_near{20}, m_near_fallback{12};
};
