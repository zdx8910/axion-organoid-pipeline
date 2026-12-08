# BCT Network Metrics for MEA Within-Well Graphs

This note documents the BCT-style network metrics used by [`scripts/compute_network_metrics_bct.py`](../scripts/compute_network_metrics_bct.py) for MEA-NAP-style within-well analyses.

## Distance Convention

Weighted shortest-path metrics use a distance transform of `D = 1 / W` for edges with `W > 0`; absent edges are treated as `inf`. This matches the common Brain Connectivity Toolbox convention that stronger edges correspond to shorter effective paths.

## Node Degree

- Definition: number of undirected neighbors for each electrode.
- BCT function: `bct.degrees_und`.
- Units/range: count, `0..N-1`.
- Gotcha: computed on the binarized adjacency, so it ignores edge magnitude.

## Node Strength

- Definition: sum of undirected edge weights incident on each electrode.
- BCT function: `bct.strengths_und`.
- Units/range: same arbitrary units as the connectivity `weight` column; non-negative.
- Gotcha: directly reflects the edge weights emitted by the connectivity stage.

## Clustering Coefficient (Node)

- Definition: weighted triangle intensity around each electrode.
- BCT function: `bct.clustering_coef_wu`.
- Units/range: unitless, typically `0..1`.
- Gotcha: values depend on both triangle count and edge weight balance.

## Betweenness Centrality (Node)

- Definition: fraction of weighted shortest paths that traverse each electrode.
- BCT function: `bct.betweenness_wei` on `D = 1 / W`.
- Units/range: non-negative centrality score.
- Gotcha: disconnected graphs can yield strong hub-like contrasts and `0` for many nodes.

## Local Efficiency (Node)

- Definition: weighted efficiency of each electrode's neighborhood after removing the electrode itself.
- BCT function: `bct.efficiency_wei(W, local=True)`.
- Units/range: unitless, typically `0..1`.
- Gotcha: behaves like a robustness-aware local clustering measure.

## Participation Coefficient (Normalized)

- Definition: diversity of a node's inter-modular connectivity, normalized to `0..1`.
- BCT function: `bct.participation_coef`; normalization is applied manually because `bctpy` does not expose `participation_coef_norm`.
- Units/range: unitless, `0..1`.
- Gotcha: depends on the consensus community partition, so unstable modular structure will move this metric.

## Within-Module Degree Z-Score

- Definition: standardized within-community strength for each electrode.
- BCT function: `bct.module_degree_zscore`.
- Units/range: z-score; hubs often exceed `2.5`.
- Gotcha: values are only meaningful relative to the current module assignment.

## Node Cartography Role

- Definition: Guimera and Amaral role label derived from normalized participation (`P`) and within-module z-score (`Z`).
- Source: derived from `P` and `Z`, not a direct BCT function.
- Units/range: categorical role plus raw `P` and `Z`.
- Gotcha: role boundaries are heuristic; they are most useful for comparing electrodes within the same analysis pipeline.

## Edge Weight

- Definition: undirected within-well connectivity strength between two electrodes.
- Source: existing `weight` column from the connectivity edge table.
- Units/range: depends on method (`coincidence` or `cross_correlation`), non-negative.
- Gotcha: this is already the BCT-style weighted adjacency entry; no extra edge computation is added here.

## Network Size

- Definition: number of connected electrodes in the analyzed within-well graph.
- Source: derived from node degree.
- Units/range: count, `0..N`.
- Gotcha: wells with fewer than 3 connected nodes are QC-skipped and emitted with `qc_reason`.

## Network Density

- Definition: fraction of present undirected edges out of all possible edges.
- BCT function: `bct.density_und`.
- Units/range: unitless, `0..1`.
- Gotcha: computed on the observed active-electrode graph for each well/method.

## Characteristic Path Length

- Definition: average weighted shortest-path distance across the graph.
- BCT functions: `bct.distance_wei(1/W)` followed by `bct.charpath(...)[0]`.
- Units/range: distance in inverse-weight units; can be `inf` for disconnected graphs.
- Gotcha: because distances are `1/W`, stronger connectivity lowers path length.

## Global Efficiency

- Definition: average inverse weighted shortest-path length over all node pairs.
- BCT function: `bct.efficiency_wei(W, local=False)`.
- Units/range: unitless, typically `0..1`.
- Gotcha: often stays finite even when characteristic path length becomes infinite.

## Mean Clustering

- Definition: graph-average weighted clustering coefficient.
- BCT source: mean of `bct.clustering_coef_wu`.
- Units/range: unitless, typically `0..1`.
- Gotcha: it is sensitive to both local triangles and the distribution of weights within them.

## Modularity Score (Q)

- Definition: consensus modularity estimate for the within-well graph.
- BCT functions: repeated `bct.community_louvain`, `bct.agreement`, `bct.consensus_und`, then `bct.modularity_und`.
- Units/range: unitless; often `0..1` in practice.
- Gotcha: single Louvain runs are stochastic, so this workflow uses consensus clustering across repeated runs to stabilize `Q` and the affiliation vector.

## Number of Modules

- Definition: number of unique community labels in the consensus partition.
- Source: derived from the consensus affiliation vector.
- Units/range: count, `>= 1`.
- Gotcha: small changes in weakly modular graphs can change the module count.

## Affiliation Vector

- Definition: consensus community label for each electrode in the exported electrode order.
- Source: consensus partition from repeated Louvain clustering.
- Units/range: integer labels.
- Gotcha: labels are arbitrary identifiers; compare module membership patterns, not absolute label numbers, across runs.

## Effective Rank

- Definition: `ER(W) = exp(H(p))`, where `p_i = sigma_i / sum(sigma)` and `sigma` are the singular values of the weighted adjacency matrix.
- Source: custom implementation of the Roy and Vetterli definition.
- Units/range: effective dimensionality, `>= 1`.
- Gotcha: higher values indicate a less redundant weight spectrum, not necessarily more edges.

## NMF Rank Components

- Definition: low-rank non-negative factorization of the weighted adjacency matrix, with rank chosen by an elbow in reconstruction error up to `k = 8` by default.
- Source: `sklearn.decomposition.NMF`.
- Units/range: chosen component count plus per-electrode loading values.
- Gotcha: NMF can be unstable on tiny graphs, so it is optional via `--skip-nmf`.

## References

- Rubinov M, Sporns O. 2010. Complex network measures of brain connectivity: uses and interpretations. *NeuroImage*.
- Brain Connectivity Toolbox: https://sites.google.com/site/bctnet/
- Guimera R, Amaral LAN. 2005. Functional cartography of complex metabolic networks. *Nature*.
- Roy O, Vetterli M. 2007. The effective rank: a measure of effective dimensionality.

## Canonical commands

### BCT network metrics (MEA-NAP style)

```bash
python scripts/compute_network_metrics_bct.py `
  --input-csv "path\\to\\connectivity_out\\div72_run01_connectivity_edges.csv" `
  --output-dir "path\\to\\network_metrics_out" `
  --prefix "div72_run01" `
  --methods "coincidence,cross_correlation,sttc" `
  --louvain-reps 100 `
  --random-seed 42 `
  --nmf-max-k 8

python scripts/aggregate_network_metrics_longitudinal.py `
  --input-dir "path\\to\\network_metrics_out" `
  --output-dir "path\\to\\network_metrics_longitudinal" `
  --prefix "maturation"

python scripts/plot_network_metrics_trajectories.py `
  --graph-csv "path\\to\\network_metrics_longitudinal\\maturation_graph_metrics_longitudinal.csv" `
  --node-csv "path\\to\\network_metrics_longitudinal\\maturation_node_metrics_longitudinal.csv" `
  --output-dir "path\\to\\network_metrics_longitudinal\\plots" `
  --prefix "maturation"
```

### Older heuristic topology workflow

Use when you only want the topology panel without the full BCT metric set.

```bash
python scripts/compute_topology_from_connectivity.py `
  --input-csv "path\\to\\connectivity_out\\div72_run01_connectivity_edges.csv" `
  --metadata-json "path\\to\\connectivity_out\\div72_run01_connectivity_metadata.json" `
  --output-dir "path\\to\\topology_out" `
  --prefix "div72_run01"

python scripts/aggregate_topology_longitudinal.py `
  --input-csv "path\\to\\merged_topology_metrics.csv" `
  --output-dir "path\\to\\topology_longitudinal" `
  --prefix "maturation"

python scripts/classify_network_from_topology.py `
  --topology-csv "path\\to\\topology_out\\div72_run01_topology_metrics.csv" `
  --output-dir "path\\to\\topology_out" `
  --prefix "div72_run01" `
  --group-cols "recording_id,div,method"

python scripts/plot_topology_longitudinal.py `
  --input-csv "path\\to\\topology_longitudinal\\maturation_topology_longitudinal.csv" `
  --output-dir "path\\to\\topology_longitudinal\\plots" `
  --prefix "maturation"
```

## Primary outputs

BCT workflow:

- `<prefix>_node_metrics.csv`
- `<prefix>_graph_metrics.csv`
- `<prefix>_affiliation.json` — consensus community vector
- `<prefix>_nmf_components.csv` (unless `--skip-nmf`)
- `<prefix>_network_metrics_metadata.json`
- `<prefix>_graph_metrics_longitudinal.csv`
- `<prefix>_node_metrics_longitudinal.csv`
- `<prefix>_<method>_network_trajectories.png`
- `<prefix>_<method>_network_heatmaps.png`
- `<prefix>_<method>_cartography_latest.png`

Topology workflow:

- `<prefix>_topology_metrics.csv`
- `<prefix>_topology_metrics.json`
- `<prefix>_topology_longitudinal.csv`
- `<prefix>_network_classification.csv`
- `<prefix>_network_classification_summary.json`
- `<prefix>_<method>_topology_heatmaps.png`
- `<prefix>_<method>_topology_trajectories.png`

## Metric → BCT function mapping

| Metric | Source | BCT function / implementation |
| --- | --- | --- |
| node_degree | Node-level | `bct.degrees_und` |
| node_strength | Node-level | `bct.strengths_und` |
| clustering_coefficient_node | Node-level | `bct.clustering_coef_wu` |
| betweenness_centrality_node | Node-level | `bct.betweenness_wei` on `D = 1 / W` |
| local_efficiency_node | Node-level | `bct.efficiency_wei(W, local=True)` |
| participation_coefficient_norm | Node-level | `bct.participation_coef` with normalization fallback |
| within_module_degree_zscore | Node-level | `bct.module_degree_zscore` |
| node_cartography_role | Node-level | derived from normalized `P` and `Z` |
| hub_score | Node-level | percentile-rank rule across 4 features |
| edge_weight | Edge-level | existing connectivity `weight` column |
| network_size | Graph-level | derived from connected node count |
| network_density | Graph-level | `bct.density_und` |
| characteristic_path_length | Graph-level | `bct.distance_wei(1 / W)` + `bct.charpath` |
| global_efficiency | Graph-level | `bct.efficiency_wei(W, local=False)` |
| mean_clustering | Graph-level | mean of `bct.clustering_coef_wu` |
| modularity_score (Q) | Graph-level | repeated Louvain + agreement + consensus |
| n_modules | Graph-level | derived from consensus community labels |
| small_world_sigma | Graph-level | `bct.randmio_und` nulls (Humphries & Gurney 2008) |
| small_world_omega | Graph-level | `randmio` + `latmio` nulls (Telesford et al. 2011) |
| affiliation_vector | Graph-level sidecar | consensus community vector stored as JSON |
| effective_rank | Graph-level | Roy & Vetterli definition on singular values of `W` |
| nmf_rank_components | Graph-level + sidecar | `sklearn.decomposition.NMF` with elbow-selected rank |

## Notes

- Weighted shortest-path metrics use `D = 1 / W` for `W > 0`, else `inf`.
- Modularity uses consensus clustering because a single Louvain run is stochastic; use `--louvain-reps` to control repetitions.
- If a Stage 3 edge table includes `kept`, Stage 4 automatically filters to `kept == True`.
