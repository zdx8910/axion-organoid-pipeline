# Auxiliary workflows

Convenience wrappers and one-off utilities that don't fit the five-stage pipeline. Each section is independent.

## Connectivity network plot (well-layout aware)

Render a connectivity edge table on the full well layout, including silent electrodes as zero-degree nodes. Node IDs can be channel IDs (`11..44`), channel indices (`1..16`), or labels like `C3_32` (the script extracts `32`).

```bash
python scripts/plot_connectivity_network.py \
  --input-csv "/path/to/connectivity.csv" \
  --output "/path/to/network_C3_50ms.png" \
  --source-col source \
  --target-col target \
  --weight-col weight \
  --well-col well --well C3 \
  --method-col method --method coincidence \
  --window-col lag_ms --window 50 \
  --title "01062025DIV99A45minpoststimulation(000)C3 50 ms lag"
```

## Electrode firing-rate heatmaps (Axion geometry)

Render channel-summary firing rates on the inferred Axion well-plate layout. Each output page uses the plate's well positions, and each well contains the inferred electrode grid (`4x4` for 16-electrode wells, `8x8` for 64-electrode wells). Missing or silent electrodes remain visible in light gray.

```bash
python scripts/plot_electrode_firing_heatmaps.py \
  --channel-summary "/path/to/combined_channel_summary.csv" \
  --output-dir "/path/to/plots/electrode_heatmaps" \
  --prefix "combined" \
  --page-cols recording_prefix,condition,div
```

Useful options:

- `--well C3` filters to one well; repeat for multiple wells.
- `--plate-wells 6` or `--electrodes-per-well 64` forces layouts when metadata are missing.
- `--annotate` writes firing-rate values inside electrode dots.
- `--svg` writes vector copies alongside PNG files.

## Connectivity + topology batch pipeline (legacy)

Stage 3 coincidence/xcorr plus the older heuristic topology workflow in one command. Use this when you want a quick reproducible run without invoking the full BCT metric panel.

```bash
python scripts/run_connectivity_topology_pipeline.py \
  --input-dir "/path/to/spike_csv_folder" \
  --output-dir "/path/to/connectivity_topology_run" \
  --pattern "*_spike_list*.csv" \
  --recursive \
  --methods "coincidence,cross_correlation" \
  --lag-ms 50 \
  --bin-ms 10 \
  --prefix "maturation_networks"
```

## Notebook-quality full pipeline (Linux/WSL)

Full Stage 1 → Stage 5a pipeline producing matplotlib/seaborn PNG figures. Install dependencies (`python -m pip install -r requirements.txt`) inside your conda/venv environment first.

```bash
python scripts/run_all_mea_pipeline.py \
  --input-dir "/path/to/spike_csv_folder" \
  --output-dir "/path/to/output" \
  --pattern "*_spike_list.csv" \
  --combined-prefix "div99_1h_combined" \
  --skip-existing
```

Outputs:

- Batch per-recording: `*_channel_summary.csv`, `*_well_summary.csv`, metadata JSONs
- Combined: `<prefix>_well_summary.csv`, `<prefix>_channel_summary.csv`, `<prefix>_recording_manifest.csv`
- Comparison: `<prefix>_well_delta_from_baseline.csv`, `<prefix>_paired_condition_stats.csv`
- Plots (in `<output-dir>/plots/`): `<prefix>_condition_heatmaps.png`, `<prefix>_condition_distribution.png`, `<prefix>_top_electrodes.png`
- Electrode heatmaps (in `<output-dir>/plots/electrode_heatmaps/`): `<prefix>_*_electrode_firing_heatmaps.png` plus `<prefix>_electrode_firing_heatmap_manifest.csv`

## Multi-dataset post-stim group comparison

For many post-stimulation spike lists (one folder per dataset):

```bash
python scripts/analyze_post_stim_group.py \
  --input-dir "/path/to/post_stim_csvs" \
  --output-root "/path/to/group_analysis_out" \
  --pattern "*post_stimulation*_spike_list*.csv" \
  --target-well C3 \
  --recursive \
  --skip-existing

python scripts/plot_post_stim_group_comparison.py \
  --group-csv "/path/to/group_comparison/group_well_comparison.csv" \
  --output-dir "/path/to/group_comparison/plots" \
  --prefix "c3_post_stim"
```

Outputs:

- `datasets/<dataset_name>/...` — per-dataset analysis outputs
- `group_comparison/group_well_comparison.csv` — one row per dataset for the target well
- `group_comparison/group_well_summary_stats.csv` — aggregate stats across datasets
- `group_comparison/dataset_manifest.csv` — processing manifest
- Trend plots, distribution plots, channels-vs-rate scatter, outlier list CSV in `plots/`

## Handling corrected / re-exported files

When a recording is re-exported with fixes (e.g. corrected electrode labels):

1. Move the broken file out of the main input directory.
2. Delete the old per-recording outputs that match the original prefix.
3. Re-run batch processing with `--skip-existing`.
4. Re-run aggregation so the corrected export replaces the older one.

## Well-level deltas and paired condition statistics

`compute_well_deltas_and_stats.py` computes per-well deltas from baseline and paired condition statistics from a combined well summary (this is the comparison step `run_all_mea_pipeline.py` runs internally; use it standalone to re-run stats without re-processing spikes). Wilcoxon-style paired sign-flip tests use an exact enumeration for n ≤ 16 pairs and a seeded Monte Carlo permutation otherwise.

```bash
python scripts/compute_well_deltas_and_stats.py \
  --well-summary "/path/to/combined_well_summary.csv" \
  --output-dir "/path/to/stats_out" \
  --prefix combined \
  --min-pairs 3 \
  --mc-iterations 20000 \
  --seed 42
```

Outputs: `<prefix>_well_delta_from_baseline.csv`, `<prefix>_paired_condition_stats.csv`. `--include-review` also pairs QC REVIEW wells (excluded by default).

## Summary plots from aggregated tables

Two renderers for the same combined well/channel summary tables:

- `plot_axion_summaries_mpl.py` — publication-style matplotlib/seaborn PNGs (`--dpi`, `--annotate-heatmap`, optional `--font-dir`). Preferred.
- `plot_axion_summaries.py` — zero-dependency SVG fallback (no matplotlib required); useful in minimal environments.

```bash
python scripts/plot_axion_summaries_mpl.py \
  --well-summary "/path/to/combined_well_summary.csv" \
  --channel-summary "/path/to/combined_channel_summary.csv" \
  --output-dir "/path/to/plots" \
  --prefix combined
```

## Report and slide-deck builders

- `build_mea_report_artifacts.py` — builds QC-enriched summary tables and a designed connectivity figure from Stage 1 outputs plus a connectivity CSV (`--spike-csv`, `--channel-summary`, `--well-summary`, `--connectivity-csv`, `--network-well`, `--lag-ms`).
- `build_group_comparison_pptx.py` — assembles a PPTX report from `analyze_post_stim_group.py` outputs (`--group-dir`, `--plots-dir`, optional `--connectivity-dir`). Requires `python-pptx`.
- `build_longitudinal_topology_pptx.py` — short PPTX summary for longitudinal topology plots (`--input-csv`, `--plots-dir`). Requires `python-pptx`.

## Shared plate-layout helpers

`axion_layouts.py` is an importable module (no CLI): Axion plate-layout inference and channel/well label parsing shared by the heatmap, raster, and network plotting scripts. Import it; do not run it.

## Predictive metrics for network evolution

For coincidence-based within-well networks, the most useful empirical predictors of the next recording are usually current `sum_weight`, `edge_count`, and `active_channels`. Treat these as forecasting heuristics, not causal proof.
