/** This is a private header local to clus/src/.

    It defines an "ensemble visitor" that will add a "steiner graph" to certain
    clusters in a grouping.

    The Steiner::Grapher class does the work for each cluster.
 */

#ifndef WIRECELLCLUS_CREATESTEINERGRAPH
#define WIRECELLCLUS_CREATESTEINERGRAPH

#include "SteinerGrapher.h"

#include <fstream>
#include <memory>
#include <string>

#include "WireCellClus/IEnsembleVisitor.h"
#include "WireCellClus/Facade_Cluster.h"
#include "WireCellClus/Facade_Grouping.h"
#include "WireCellClus/Facade_Ensemble.h"
#include "WireCellClus/ClusteringFuncsMixins.h"

#include "WireCellAux/Logger.h"

#include "WireCellIface/IConfigurable.h"

#include "WireCellUtil/NamedFactory.h"



namespace WireCell::Clus::Steiner {

    class CreateSteinerGraph : public Aux::Logger, public IConfigurable, public Clus::IEnsembleVisitor,
                               private Clus::NeedDV, private Clus::NeedPCTS{
        std::string m_grouping_name{"live"};
        std::string m_graph_name{"steiner"};
        bool m_replace{true};
        bool m_perf{false};
        // doc pdvd/140 sec 3: 3D support radius (cm) of the CTPC bridge validation, applied while THIS stage processes a
        // cluster, its retile included (Grouping::set_ctpc_3d_support, set and reset per cluster).  0 = off = legacy.
        double m_ctpc_3d_support_cm{0};
        // doc pdvd/141 sec 2: which graph builds of this stage see the radius above: "both" (default = the doc 140
        // behaviour), "retile" (only the retile's internal ctpc_ref_pid graph) or "steiner" (only the base graph of
        // the Steiner tree, with the env-gated dump rebuild).
        std::string m_ctpc_3d_support_scope{"both"};
        // doc pdvd/141 sec 4: 3D support test of the reference-layer bridges (connect_graph_with_reference), set on
        // the grouping for the Steiner base graph only (after the retile).  radius cm, 0 = off = legacy; exempt_pts:
        // a bridge whose smaller component holds at least this many points is never refused (0 = no exemption).
        double m_ref_bridge_3d_support_cm{0};
        int m_ref_bridge_3d_exempt_pts{20};
        // When true (default, uBooNE) only clusters flagged beam_flash are
        // processed.  Post-QL-matching detectors (e.g. SBND) have no
        // beam_flash flag: set false to process every scope-passing cluster,
        // with each flagged main cluster getting the main treatment.
        bool m_require_beam_flash{true};
        // Beam-window gate on the matched flash time (cluster_t0), the same
        // [low, high) test TaggerCheckNeutrino/TaggerCheckTGM use.  When
        // m_beam_window_only is false (default) or the window is empty
        // (low >= high) every cluster selected by the rule above is processed,
        // i.e. legacy behavior.  When on, only the beam-coincident bundle is
        // retiled/graphed: its in-window main clusters plus the companions
        // sharing their matched_flash_gid.  The downstream taggers
        // (TGM/STM/FC) carry the same gate, so the clusters that lose their
        // steiner graph are exactly the ones no tagger evaluates.
        bool m_beam_window_only{false};
        double m_beam_window_low{0};
        double m_beam_window_high{0};
        // doc pdvd/39: skip clusters already carrying any of these tagger
        // flags (Facade flag_<NAME> scalars; names in the Flags namespace).
        // Empty (the default) processes every cluster the rules above kept,
        // i.e. legacy behavior, so configs without the key are byte-identical.
        // PDVD passes ["TGM"] with tagger_check_tgm moved ahead of this stage:
        // a through-going muon can never reach the STM tagger
        // (TaggerCheckSTM.cxx:566 skips TGM-flagged mains), so building its
        // Steiner graph is pure cost.  NB whoever sets this must set it on the
        // steiner_refresh pass too -- that pass runs replace=false, i.e. it
        // builds exactly the clusters that have no graph yet.
        std::vector<std::string> m_skip_flags;

        Grapher::Config m_grapher_config;

        // pr_ml doc 36 sec 2.2: Phase-1 terminals from a file (WireCellClus/SteinerTerminalInjection.h) and a dump of the retiled
        // cluster and of the terminals of each phase.  Empty = off.
        std::string m_terminals_inject_file;
        TerminalInjection m_terminal_injection;
        std::string m_terminals_dump_file;
        std::shared_ptr<std::ofstream> m_terminals_dump;

        // pr_ml doc 71: persist the retiled cloud the Steiner graph is built on, and its base graph ("ctpc_ref_pid" after the
        // same-blob Steiner edges are removed), as three local point clouds on the source cluster: graph_pc (one row per base-graph
        // vertex), graph_blobs (one row per retiled blob), graph_edges (one row per base-graph edge).  C++ default false = nothing is
        // built or attached, so a config without the key is byte-identical.
        bool m_graph_export{false};

        // pr_ml doc 87b O180 / O192: reuse the input tree's Steiner products instead of the retile + Steiner build.  A processed
        // cluster that carries "steiner_pc" and "steiner_edges" (put there by ClusteringSwitchScope's carry_steiner) gets its
        // steiner_graph rebuilt from steiner_edges in row order -- the input build's add_edge sequence, so the same edge order,
        // per-vertex adjacency order, orientation and float64 weights -- plus the src basic_pid graph the retile would have built
        // (and with it src's excluded_points); the retile, the terminal dump, graph_export and the main probe are skipped for it.
        // A cluster without valid carried products is built as before, after any carried cloud is erased (the transfer_pc trap).
        // C++ default false = nothing is read, erased or skipped, so a config without the key is byte-identical.
        bool m_reuse_steiner{false};

    public:
        CreateSteinerGraph();
        virtual ~CreateSteinerGraph();

        // IConfigurable 
        virtual void configure(const WireCell::Configuration& cfg);
        virtual Configuration default_configuration() const;

        // IEnsembleVisitor
        /// Loops over each cluster in the chosen grouping.
        /// See SteinerCluster per-cluster operations.
        virtual void visit(Facade::Ensemble& ensemble) const;

    private:

        /* Xin,

           No per-cluster stuff here.  See SteinerGrapher.h for that

        */



    };
}

#endif
