# Pattern Recognition Documentation

This directory contains documentation for the `clus/` Pattern Recognition (PR)
codebase. Start with the overview, then follow the links to each deep-dive document.

## Documents

| File | Contents |
|---|---|
| [overview.md](overview.md) | Architecture, visitor pattern, data model, pipeline summary |
| [pipeline_stages.md](pipeline_stages.md) | Each of the 6 IEnsembleVisitor stages in detail |
| [steiner_graph.md](steiner_graph.md) | Steiner tree construction from blob point clouds |
| [pattern_recognition.md](pattern_recognition.md) | `find_proto_vertex` and the full PR loop |
| [particle_identification.md](particle_identification.md) | Segment-level PID: topology/trajectory tests, direction, PDG assignment, map consistency fixers |
| [examine_direction.md](examine_direction.md) | BFS direction propagation from the primary vertex outward |
| [vertex_determination.md](vertex_determination.md) | Per-cluster and global vertex selection; DL vertex refinement |
| [shower_clustering.md](shower_clustering.md) | `PR::Shower` objects, BFS grouping, kinematics, π0 handling |
| [track_fitting.md](track_fitting.md) | Calorimetry, dE/dx, wire-coordinate fitting |
| [data_structures.md](data_structures.md) | Facade layer, PR::Graph, PR::Vertex, PR::Segment |
| [bee_output.md](bee_output.md) | Bee ZIP format: point-cloud dumps and particle-flow tree |
| [magnify_tracking_output.md](magnify_tracking_output.md) | ROOT tracking output, conversion tool, Magnify-tracking viewer |
| [external_graph_network.md](external_graph_network.md) | The external graph network: `ClusteringMlpr`, `ClusteringNoFlashT0`, settings and limits |
| [vertex_tracks.md](vertex_tracks.md) | Input points of the neutrino vertex network with the numbers of the fitted tracks: `ClusteringVertexTracks` |
| [particle_tree.md](particle_tree.md) | One particle tree from the scores of a network: `ParticleTree`, pure functions, not called yet |
| [inter_pieces.md](inter_pieces.md) | Pieces of an event and their numbers for the interaction network: `InterPieces`, pure functions |
| [fit_values.md](fit_values.md) | what the track fit says about a piece: the 32 fit numbers of the particle tree network (pr_ml doc 123, O1139) |
| [second_pass.md](second_pass.md) | the second pass over the particle tree: parts, their numbers and rows, and the way back to the pieces (pr_ml doc 123, O1139) |
| [vertex_finder.md](vertex_finder.md) | where the neutrino starts: what the two vertex networks read and what is made of their answers (pr_ml doc 123, O1139) |
| [clustering_particle_tree.md](clustering_particle_tree.md) | What every piece hangs from, inside the job: `ClusteringParticleTree`, the two passes and the fallback |
| [entry_points.md](entry_points.md) | where a cosmic muon or a beam particle enters a ProtoDUNE, from the image alone |
| [stopping_muons.md](stopping_muons.md) | stopping muons for the calibration, with and without their electron, from the particle tree |
| [particle_table.md](particle_table.md) | the particle tree as a table in the clusters' data, and as trees in the ROOT file of the fit (pr_ml doc 123, O1133) |
| [inter_groups.md](inter_groups.md) | From pieces to interactions: links, bundles by time, grouping search: `InterGroups`, pure functions |
| [interactions.md](interactions.md) | Which points belong to one interaction, inside the job: `ClusteringInteractions`, and the points' order that all later steps keep (`InterImage`) |
| [inter_cut.md](inter_cut.md) | Finer pieces near the found vertex, for the network that groups pieces into particles: `cut_pieces`, pure function, not called yet |
| [particle_net.md](particle_net.md) | What the particle network is asked: start values and arrays, `ParticleNet`, pure functions, not called yet |
| [external_graph_builder.md](external_graph_builder.md) | From the network to the track fit: `ClusteringEgBuild`, the path of held track ends, which clusters are fitted |
| [trajectory_tie.md](trajectory_tie.md) | Smoothing of the fitted path (`traj_tie_len_2nd`) |

## Quick Reference: Pipeline Stages

```
Input: PointTree blobs (wire charge depositions)
    │
    ▼ ClusteringTaggerFlagTransfer   transfer upstream tagger metadata to cluster flags
    ▼ ClusteringRecoveringBundle     undo over-merging from beam-flash association
    ▼ ClusteringSwitchScope          apply T0/space-charge coordinate correction
    ▼ CreateSteinerGraph             build minimal spanning tree skeleton per cluster
    ▼ MakeFiducialUtils              attach fiducial/dead-wire geometry queries
    ▼ TaggerCheckNeutrino            find vertex, classify particles, compute kinematics
    │
    ▼
Output: PR::Graph (vertices + track/shower segments with kinematics)
```

## Key Source Directories

```
clus/inc/WireCellClus/     C++ headers (interfaces, data types)
clus/src/                  C++ implementations
cfg/pgrapher/common/       jsonnet factory (clus.jsonnet defines the cm object)
cfg/pgrapher/experiment/   detector-specific configurations
```
