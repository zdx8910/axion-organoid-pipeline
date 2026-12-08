# Structure-Function Coupling

`compute_structure_function_coupling.py` compares functional STTC weights against simple structural priors available from MEA geometry and firing-rate summaries.

Canonical command:

```bash
python scripts/compute_structure_function_coupling.py --input-csv outputs/DIV21_connectivity.csv --plate-layout-csv outputs/advanced/DIV21_node_coordinates.csv --channel-summary-csv outputs/DIV21_channel_summary.csv --output-dir outputs/stage7 --prefix DIV21 --methods sttc --n-perm 1000 --random-seed 42
python scripts/plot_structure_function.py --structure-function-csv outputs/stage7/DIV21_structure_function.csv --output-dir figures/stage7 --prefix DIV21
```

Definitions: the script vectorizes upper-triangle functional weights and tests three priors: inverse Euclidean distance, electrode 8-neighborhood adjacency, and firing-rate co-activity `1 / (|r_i - r_j| + epsilon)`. It reports Spearman `rho`, Pearson `r`, and a two-sided permutation p-value for Spearman correlation.

Outputs:

- `<prefix>_structure_function.csv`: `recording_id`, `div`, `well`, `method`, `prior`, `rho_spearman`, `r_pearson`, `p_perm`, `n_edges`, `seed`.
- `<prefix>_structure_function_metadata.json`: input paths, permutation count, seed, version, and filter settings.
- `<prefix>_structure_function.png`: bar plot of Spearman coupling by prior and well, with p < 0.05 markers.

Sensitivity caveats: MEA geometry is a spatial prior, not a measured anatomical connectome. Firing-rate co-activity can be dominated by silent or saturated channels. Coupling estimates require enough finite pairwise edges and should be compared across thresholds and DIVs.

Primary references: Honey et al. (2009); Bassett and Sporns (2017); Achard and Bullmore (2007).
