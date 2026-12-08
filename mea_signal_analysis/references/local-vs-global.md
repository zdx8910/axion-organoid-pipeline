# Local Versus Global Metrics

`compare_local_vs_global_metrics.py` joins Stage 4 graph metrics with Stage 6 motif and spatial-subnetwork outputs to make local/global comparisons explicit.

Canonical command:

```bash
python scripts/compare_local_vs_global_metrics.py --bct-metrics-csv outputs/DIV21_network_metrics_graph.csv --motif-csv outputs/advanced/DIV21_motif_metrics.csv --spatial-subnetwork-csv outputs/advanced/DIV21_spatial_subnetwork_metrics.csv --output-dir outputs/stage7 --prefix DIV21 --method sttc
python scripts/plot_local_vs_global.py --local-vs-global-csv outputs/stage7/DIV21_local_vs_global.csv --correlation-csv outputs/stage7/DIV21_local_vs_global_correlations.csv --output-dir figures/stage7 --prefix DIV21
```

Definitions: tables are joined on `recording_id`, `div`, and `well`. Global columns include small-world `sigma`, `omega`, global efficiency, and modularity. Local columns include motif z-scores, k-core/local-efficiency fields when supplied upstream, and short/long-range density or integration proxies. Numeric values receive within-DIV z-scores to reduce age-related scale effects.

Outputs:

- `<prefix>_local_vs_global.csv`: joined per-well table with raw metrics and `<metric>_z_within_div` columns.
- `<prefix>_local_vs_global_correlations.csv`: Spearman correlation matrix across numeric local/global metrics.
- `<prefix>_local_vs_global_metadata.json`: input paths, method, version, and output counts.
- `<prefix>_local_vs_global.png`: correlation heatmap plus four local/global scatter panels.

Sensitivity caveats: missing upstream metrics are retained as blank columns rather than imputed. Correlations are descriptive and can be unstable for small numbers of wells per DIV. Interpret local metrics alongside density and connected-component QC.

Primary references: Watts and Strogatz (1998); Achard and Bullmore (2007); Bassett and Sporns (2017).
