# Spatial Short-Range / Long-Range Topology

Use `classify_spatial_edges.py` after connectivity, preferably after STTC surrogate/FDR thresholding. The script respects `kept == True` when present and writes a new edge table rather than mutating the source CSV.

Canonical command:

```bash
python scripts/classify_spatial_edges.py --connectivity-csv outputs/DIV21_connectivity.csv --output-dir outputs/advanced --prefix DIV21 --coordinate-source plate_layout --short-quantile 0.33 --long-quantile 0.67
python scripts/compute_spatial_subnetwork_metrics.py --spatial-edges-csv outputs/advanced/DIV21_connectivity_spatial_edges.csv --output-dir outputs/advanced --prefix DIV21 --include-mid-range
python scripts/plot_spatial_topology_panels.py --spatial-edges-csv outputs/advanced/DIV21_connectivity_spatial_edges.csv --subnetwork-metrics outputs/advanced/DIV21_spatial_subnetwork_metrics.csv --output-dir figures/advanced --prefix DIV21
```

Spatial classes are based on all possible within-well electrode-pair distances recoverable from electrode labels or `electrodes_json`, not only observed edges. This avoids a condition-dependent bias where sparse or hyperconnected wells redefine what "long range" means.

Outputs:

- `<prefix>_connectivity_spatial_edges.csv`
- `<prefix>_spatial_edge_summary.csv`
- `<prefix>_node_coordinates.csv`
- `<prefix>_spatial_edge_metadata.json`
- `<prefix>_spatial_subnetwork_metrics.csv`
- `<prefix>_spatial_subnetwork_metadata.json`

Distances are in grid units by default. Pass `--electrode-spacing-um` to report micrometer distances when the plate geometry is known.

Interpretation guardrails: these are functional edge distances, not structural axon lengths. Report short/long strength, efficiency, and clustering as measured network properties; do not infer direct anatomical wiring without independent structural data.
