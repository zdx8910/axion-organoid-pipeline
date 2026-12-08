# Network Raincloud Panels (J-M)

This note documents the four-panel network raincloud figure used by [`scripts/plot_network_raincloud.py`](../scripts/plot_network_raincloud.py).

## Panel J - Network Density

- Definition: fraction of realized undirected edges among all possible within-well edges for the accepted recording graph.
- Source column: `network_density`.
- Units/range: unitless fraction, typically `0..1`.
- Expected developmental direction: the MEA-NAP paper reports denser functional connectivity with maturation before later stabilization or pruning.

## Panel K - Mean Of Top 10% Of Edge Weights

- Definition: mean of the strongest `ceil(n_edges * 0.10)` kept edge weights within each recording, after sorting descending.
- Source column: `mean_top10_edge_weight`.
- Units/range: method-specific edge weight units; expected to stay non-negative for the thresholded outputs used here.
- Expected developmental direction: the MEA-NAP paper reports stronger high-weight edges as coordinated activity consolidates across development.

## Panel L - Number Of Modules

- Definition: number of consensus Louvain communities detected in the within-well graph.
- Source column: `n_modules`.
- Units/range: count, typically `1..network_size`.
- Expected developmental direction: the MEA-NAP paper describes modular organization becoming more structured with development, often increasing before later consolidation.

## Panel M - Mean Of Top 10% Of Participation Coefficient

- Definition: mean of the strongest `ceil(n_nodes * 0.10)` normalized participation coefficients across electrodes within each recording.
- Source column: `mean_top10_participation`.
- Units/range: unitless fraction, typically `0..1`.
- Expected developmental direction: the MEA-NAP paper reports higher participation among top connector nodes as inter-module integration emerges during maturation.

## Statistics

- Definition: pairwise two-sided Mann-Whitney U tests between DIV groups within each panel.
- Implementation: Benjamini-Hochberg correction is applied within each panel; only corrected pairs below `--alpha` receive brackets and stars.
- Units/range: corrected `p_bh` values plus `*`, `**`, `***`.
- Gotcha: groups with fewer than 3 wells are still plotted but excluded from inferential brackets and flagged in the stats CSV.

## Canonical commands

Recording-level network metrics across DIVs in the C–H raincloud style.

| Panel | Metric | Source column |
| --- | --- | --- |
| J | Network Density | `network_density` |
| K | Mean of Top 10% of Edge Weights | `mean_top10_edge_weight` |
| L | Number of Modules | `n_modules` |
| M | Mean of Top 10% of Participation Coefficient | `mean_top10_participation` |

```bash
python scripts/build_network_raincloud_metrics.py `
  --graph-metrics "path\\to\\maturation_graph_metrics_longitudinal.csv" `
  --node-metrics "path\\to\\maturation_node_metrics_longitudinal.csv" `
  --connectivity "path\\to\\maturation_connectivity_all.csv" `
  --output-csv "path\\to\\network_raincloud_metrics.csv"

python scripts/plot_network_raincloud.py `
  --metrics-csv "path\\to\\network_raincloud_metrics.csv" `
  --output-dir "path\\to\\plots" `
  --prefix "maturation" `
  --rng-seed 42
```

## Primary outputs

- `<prefix>_<method>_network_raincloud.png`
- `<prefix>_<method>_network_raincloud.svg`
- `<prefix>_<method>_network_raincloud_stats.csv`
