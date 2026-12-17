---
name: mea-signal-analysis
description: "Seven-stage analysis pipeline (LINDA-MEA) for Axion Maestro / AxIS Navigator MEA spike-export CSVs. Computes QC, firing-rate and burst summaries, within-well functional connectivity (coincidence, cross-correlation, STTC), BCT network metrics with node cartography, longitudinal / group comparisons across DIVs, and advanced topology extensions on 6- to 96-well CytoView plates."
allowed-tools: Read, Write, Edit, Bash, Glob, Grep
---

# LINDA-MEA: MEA Signal Analysis (CSV-First)

CSV-first, deterministic pipeline for Axion spike exports. Every stage writes explicit tables so later stages can be rerun without mutating earlier outputs. This is the pipeline that the methods paper describes as LINDA-MEA. The paper uses STTC at the defaults of `compute_connectivity_sttc.py` as its connectivity measure: lag 50 ms, 100 circular-shift surrogates, per-pair alpha 0.01, at least 50 spikes per electrode.

Install first:

```bash
python -m pip install -r requirements.txt
```

## Pipeline overview

| Stage | Goal | Primary scripts | Reference |
| --- | --- | --- | --- |
| 1 | Load & QC spike data | `process_axion_spikes_csv.py`, `batch_process_axion_spikes.py`, `aggregate_axion_summaries.py` | [axion-spike-csv.md](references/axion-spike-csv.md) |
| 2 | Spike & network burst properties | `detect_network_bursts.py` (pooled ISI_N network bursts), `detect_bursts_isi_threshold.py` (AxIS-style per-channel ISI-threshold bursts) | [network-bursts.md](references/network-bursts.md), [isi-threshold-bursts.md](references/isi-threshold-bursts.md) |
| 3 | Functional connectivity | `compute_axion_connectivity.py` (coincidence, cross-correlation), `compute_connectivity_sttc.py` (STTC + thresholding) | [connectivity-methods.md](references/connectivity-methods.md), [sttc-thresholding.md](references/sttc-thresholding.md) |
| 4 | Network properties (BCT) | `compute_network_metrics_bct.py`, `aggregate_network_metrics_longitudinal.py`, `plot_network_metrics_trajectories.py`, `classify_network_from_topology.py` | [network-metrics.md](references/network-metrics.md) |
| 5 | Age & group comparisons | `plot_maturation_trajectories.py`, `plot_developmental_raincloud.py`, `plot_network_raincloud.py`, `plot_cartography_*.py`, `compare_groups_statistics.py`, `classify_groups_features.py` | [developmental-raincloud.md](references/developmental-raincloud.md), [network-raincloud.md](references/network-raincloud.md), [cartography.md](references/cartography.md), [group-comparisons.md](references/group-comparisons.md) |
| 6 | Advanced topology extensions | `classify_spatial_edges.py`, `compute_spatial_subnetwork_metrics.py`, `sweep_topology_regime.py`, `compute_sliding_window_networks.py`, `compute_motif_metrics.py`, `compute_pareto_tradeoffs.py`, `plot_*topology*`, `plot_sliding_window_states.py`, `plot_motif_metrics.py`, `plot_pareto_fronts.py` | [spatial-topology.md](references/spatial-topology.md), [topology-sweep.md](references/topology-sweep.md), [sliding-window-dynamics.md](references/sliding-window-dynamics.md), [motif-analysis.md](references/motif-analysis.md), [pareto-tradeoffs.md](references/pareto-tradeoffs.md) |
| 7 | Structure, control, and regime characterization | `sweep_rewiring_probability.py`, `compute_controllability.py`, `compute_structure_function_coupling.py`, `compare_local_vs_global_metrics.py`, `simulate_network_robustness.py`, `plot_rewiring_sweep.py`, `plot_controllability.py`, `plot_structure_function.py`, `plot_local_vs_global.py`, `plot_robustness.py` | [rewiring-sweep.md](references/rewiring-sweep.md), [controllability.md](references/controllability.md), [structure-function.md](references/structure-function.md), [local-vs-global.md](references/local-vs-global.md), [robustness.md](references/robustness.md) |

For detached long-running launches, see [detached-long-runs.md](references/detached-long-runs.md). For batch wrappers, electrode firing-rate heatmaps on Axion well-plate geometry, the well-layout connectivity plot, re-export handling, the notebook-quality full pipeline runner, well-delta paired statistics, summary plotting, PPTX report builders, and multi-dataset post-stim comparisons, see [auxiliary-workflows.md](references/auxiliary-workflows.md).

Default long-run launch pattern for folders of spike CSVs is detached 10-file
recording parallelism:

```bash
python scripts/launch_detached.py --output-dir outputs/full_run -- python scripts/run_full_pipeline.py --input-dir data --output-root outputs/full_run --skip-existing --recording-jobs 10 --sttc-n-jobs 1
```

An optional `--progress-window` flag opens a separate tkinter file monitor that
watches `pipeline_manifest.json`, `run_status.json`, and a short log tail
without attaching the agent to the compute process. It requires a desktop
display; do not use it in headless sessions (it will fail without an X
server). After launching a detached heavy job, return control immediately.
Later status checks should read `run_status.json`, `run_summary.txt`, and only
small table headers/key rows unless the user points to a specific file and
rows.

## Stage summaries

**Stage 1 — Load & QC.** Parse Axion spike CSVs into channel- and well-level summaries with QC flags (`qc_low_active_channels`, `qc_short_duration`, `qc_outlier_rate`, `qc_status`, `qc_reasons`). Column aliases for time, electrode, and well are auto-mapped. Plate layouts from 6-well through 96-well CytoView are supported. Channel summaries can be rendered as Axion-geometry electrode firing-rate heatmaps with `plot_electrode_firing_heatmaps.py`.

**Stage 2 — Network bursts.** Pool spikes across active electrodes per well; apply a Bakkum-style `ISI_N` rule (N = 10) in log space. In this version the limit is the 0.1 quantile of log `ISI_N` within each well-recording (`--isi-n-threshold-quantile`), so it is relative to that recording's own firing: the densest tenth of the 10-spike windows is marked whether or not the spikes are grouped. On random spike trains at high pooled rates it reports bursts, and it can shorten real ones. Report the rule and its quantile, compare burst rate, duration and recruitment across recordings with that in mind, and run the same detector on random trains with the same spike counts before interpreting burst counts in fast-firing wells. `detect_bursts_isi_threshold.py` applies AxIS-style criteria instead. By default it counts the participation percentage against the electrodes that have spikes; `--total-electrodes` set to the electrodes per well (64 on a 6-well CytoView plate) counts it against all electrodes, which is what matched the Neural Metric Tool exports in the paper's data. Outputs burst events plus per-well burst summary (rate, duration, channel recruitment, fraction in bursts, CV of inter-burst interval).

**Stage 3 — Functional connectivity.** Three methods, all writing a shared edge schema (`recording_id`, `div`, `well`, `source`, `target`, `method`, `weight`). STTC additionally produces `p_value`, `null_threshold`, `kept`, with optional Benjamini–Hochberg FDR.

**Stage 4 — Network properties.** Weighted BCT metrics on within-well graphs: node-level (degree, strength, clustering, betweenness, local efficiency, participation, within-module Z, cartography role, hub score), edge-level (weight), graph-level (density, characteristic path length, global efficiency, mean clustering, modularity Q with consensus Louvain, n_modules, small-world sigma/omega, effective rank, NMF rank). Weighted shortest-path metrics use `D = 1/W`. If a Stage 3 edge table contains `kept`, Stage 4 filters to `kept == True` unconditionally; when no edges pass the null threshold the loaders raise a clear `ValueError` (topology instead emits zero-edge rows) rather than falling back to unthresholded edges — use `--ignore-kept` where offered for a deliberate unthresholded analysis. The older heuristic topology panel also emits per-well network structure labels, and `classify_network_from_topology.py` summarizes those labels into recording/DIV/method-level network classifications. These labels are heuristic descriptors for exploration, not established network classes.

**Stage 5 — Age & group comparisons.** Longitudinal trajectories and deep-dive panels; developmental raincloud panels (C–H) and network raincloud panels (J–M); node-cartography spatial, circular, and role-trajectory figures; per-DIV non-parametric group statistics; predictive feature selection via classification.

**Stage 6 — Advanced topology extensions.** Translate recent network-topology concepts into deterministic CSV-first MEA analyses. STTC remains the primary connectivity method because it is spike-train-specific and already supports circular-shift nulls, p-values, `null_threshold`, `kept`, and optional BH-FDR. Coincidence and cross-correlation remain sensitivity methods. Downstream advanced scripts respect `kept == True` when present.

Canonical advanced pipeline:

```bash
python scripts/classify_spatial_edges.py --connectivity-csv outputs/DIV21_connectivity.csv --output-dir outputs/advanced --prefix DIV21 --coordinate-source plate_layout --short-quantile 0.33 --long-quantile 0.67
python scripts/compute_spatial_subnetwork_metrics.py --spatial-edges-csv outputs/advanced/DIV21_connectivity_spatial_edges.csv --output-dir outputs/advanced --prefix DIV21 --include-mid-range
python scripts/sweep_topology_regime.py --input-csv outputs/DIV21_connectivity.csv --output-dir outputs/advanced --prefix DIV21 --methods sttc --density-grid 0.05,0.075,0.10,0.125,0.15,0.20,0.25,0.30 --random-seed 42 --n-nulls 100
python scripts/compute_sliding_window_networks.py --spike-csv data/DIV21_spike_list.csv --output-dir outputs/advanced --prefix DIV21 --window-size-s 60 --step-size-s 20 --lag-ms 50 --density 0.15 --random-seed 42
python scripts/compute_motif_metrics.py --input-csv outputs/advanced/DIV21_connectivity_spatial_edges.csv --output-dir outputs/advanced --prefix DIV21 --methods sttc --density 0.15 --n-nulls 100 --random-seed 42
python scripts/compute_pareto_tradeoffs.py --metrics-csv outputs/advanced/DIV21_topology_sweep.csv --output-dir outputs/advanced --prefix DIV21 --group-cols condition,div --sync-proxy global_efficiency --control-proxy effective_rank --random-seed 42
python scripts/plot_spatial_topology_panels.py --spatial-edges-csv outputs/advanced/DIV21_connectivity_spatial_edges.csv --subnetwork-metrics outputs/advanced/DIV21_spatial_subnetwork_metrics.csv --output-dir figures/advanced --prefix DIV21
python scripts/plot_topology_sweep.py --sweep-csv outputs/advanced/DIV21_topology_sweep.csv --output-dir figures/advanced --prefix DIV21
python scripts/plot_sliding_window_states.py --metrics-csv outputs/advanced/DIV21_sliding_window_metrics.csv --output-dir figures/advanced --prefix DIV21
python scripts/plot_motif_metrics.py --motif-csv outputs/advanced/DIV21_motif_metrics.csv --output-dir figures/advanced --prefix DIV21
python scripts/plot_pareto_fronts.py --pareto-metrics-csv outputs/advanced/DIV21_pareto_metrics.csv --output-dir figures/advanced --prefix DIV21
```

Stage 6 outputs include spatially classified edge tables, node coordinate tables, spatial subnetwork metrics, topology sweep metrics, compressed `.npz` adjacency matrices, Watts-Strogatz references, sliding-window metrics/states/edges, motif and community metrics, Pareto front tables, metadata JSON sidecars, and publication-ready PNG panels. Transfer entropy is intentionally deferred: it is computationally heavier, directed, sample-size-sensitive, and should be introduced later as an optional experimental module with explicit binning/history controls rather than mixed into the primary undirected STTC workflow.

**Stage 7 — Structure, control, and regime characterization.** Address brain-network topology feedback by making the small-world rewiring rationale explicit, separating local from global topology metrics, and adding graph-theoretic structure-function and controllability proxies. These scripts remain downstream of STTC edge tables and Stage 4/6 outputs; they do not mutate upstream CSVs.

Canonical Stage 7 pipeline:

```bash
python scripts/sweep_rewiring_probability.py --input-csv outputs/DIV21_connectivity.csv --output-dir outputs/stage7 --prefix DIV21 --methods sttc --n-graphs 100 --random-seed 42
python scripts/compute_controllability.py --input-csv outputs/DIV21_connectivity.csv --output-dir outputs/stage7 --prefix DIV21 --methods sttc --top-k 5 --random-seed 42
python scripts/compute_structure_function_coupling.py --input-csv outputs/DIV21_connectivity.csv --plate-layout-csv outputs/advanced/DIV21_node_coordinates.csv --channel-summary-csv outputs/DIV21_channel_summary.csv --output-dir outputs/stage7 --prefix DIV21 --methods sttc --n-perm 1000 --random-seed 42
python scripts/compare_local_vs_global_metrics.py --bct-metrics-csv outputs/DIV21_network_metrics_graph.csv --motif-csv outputs/advanced/DIV21_motif_metrics.csv --spatial-subnetwork-csv outputs/advanced/DIV21_spatial_subnetwork_metrics.csv --output-dir outputs/stage7 --prefix DIV21 --method sttc
python scripts/simulate_network_robustness.py --input-csv outputs/DIV21_connectivity.csv --output-dir outputs/stage7 --prefix DIV21 --methods sttc --top-percentile 95 --strategy random,degree,betweenness --step 0.05 --random-seed 42
python scripts/plot_rewiring_sweep.py --sweep-csv outputs/stage7/DIV21_rewiring_sweep.csv --output-dir figures/stage7 --prefix DIV21
python scripts/plot_controllability.py --nodes-csv outputs/stage7/DIV21_controllability_nodes.csv --output-dir figures/stage7 --prefix DIV21
python scripts/plot_structure_function.py --structure-function-csv outputs/stage7/DIV21_structure_function.csv --output-dir figures/stage7 --prefix DIV21
python scripts/plot_local_vs_global.py --local-vs-global-csv outputs/stage7/DIV21_local_vs_global.csv --correlation-csv outputs/stage7/DIV21_local_vs_global_correlations.csv --output-dir figures/stage7 --prefix DIV21
python scripts/plot_robustness.py --robustness-csv outputs/stage7/DIV21_robustness.csv --output-dir figures/stage7 --prefix DIV21
```

Stage 7 outputs include Watts-Strogatz rewiring reference curves, node-level controllability tables, structure-function coupling summaries, local/global joined metrics with within-DIV z-scores, node-removal robustness curves, metadata JSON sidecars, and PNG panels.

**Vector figure output.** All plotting scripts save figures through `save_figure()` in `scripts/_figure_style.py`. By default only PNG is written. Set `MEA_FIG_FORMATS=png,svg,pdf` in the environment to also emit editable SVG and PDF siblings beside every PNG (use for publication figures; leave unset for routine per-recording diagnostics, which would otherwise triple the file count).

## Guardrails

- Seed every RNG call from a CLI flag for deterministic outputs.
- Label all rows with `recording_id`, `well`, and `method` where applicable.
- Preserve input rows; write new summaries instead of mutating source CSVs.
- Do not claim biological interpretation from a single metric; report the measured quantities first.
- Treat functional connectivity as functional, not structural.
- Treat controllability as a graph-theoretic proxy unless a causal stimulation model is explicitly fitted.
- Stage 7 controllability is Gramian-based on a normalized weighted STTC matrix and is a graph-theoretic proxy, not proof of causal control.
- The Watts-Strogatz rewiring sweep is a reference model for interpreting small-world trade-offs, not a generative model of the measured MEA network.
- Robustness curves require a connected starting graph for clean interpretation; always report initial density and largest connected component size.
- Report sensitivity to threshold/density, window size, and STTC lag; sparse or disconnected graphs can make global metrics unstable.
- Use multiple-comparison correction for group tests and avoid overclaiming synchronized/seizure-like candidate windows.
- Launch long STTC, surrogate, batch, and full-pipeline jobs detached with logs redirected; for folders of CSVs, prefer `--recording-jobs 10 --sttc-n-jobs 1` on a powerful CPU; add `--progress-window` only when the user wants real-time visual progress AND a desktop display is available (it opens a tkinter window and fails headless). After launch, end the turn. Later inspect `run_status.json` and small summaries before reading any large log or result table.
- Small-world sigma/omega use 10 degree-preserving random and 10 lattice references per graph by default (`--n-null-networks`). On dense graphs (density near 1) rewiring changes little, so sigma stays near 1 and omega near 0 whatever the wiring. Do not report small-world organization from these indices on dense STTC graphs.
- Cartography roles depend on the detected modules. When consensus Louvain returns a single module, every participation coefficient is 0 and every node is labelled ultra-peripheral. Check `n_modules` before interpreting roles, and do not call nodes hubs from `hub_score` alone.
- STTC edge rule: with 100 surrogates, a pair above the interpolated 99th percentile of its own surrogates passes for about 2 of 101 independent pairs (about 2%). Describe `alpha = 0.01` as a nominal label, and use `--bh-fdr` when a corrected edge set is needed.
- Firing rate per electrode is its spike count divided by the time between that electrode's own first and last spike, not by the recording length. State this definition with any rate; an electrode with few, closely spaced spikes gets a high rate.
- No script fits repeated-measures models. `compare_groups_statistics.py` runs per-DIV non-parametric group tests only. For recordings of the same wells over time, fit mixed-effects models (random intercept per well) outside the pipeline and save that code next to its output. The same holds for weight-shuffled or size-matched reference models of effective rank.
- Wells of one plate and one differentiation batch are repeated measures of one preparation, not independent replicates.
- NMF rank can differ between package versions and is exploratory; the LINDA-MEA paper does not use it.
- Validated configuration: the LINDA-MEA paper tested one 6-well CytoView plate with 64 electrodes per well. Other plate layouts parse, but were not validated there.

## Topology Paper Pipeline

This is a separate, earlier workflow, kept for reference. It is not the analysis of the LINDA-MEA methods paper, which uses the Stage 1 to 7 scripts above. Do not carry its settings (20 ms primary window, top-5% edges, small-world indices against ER and WS nulls, rich-club, power-law fits) into text about the LINDA-MEA paper.

The bioRxiv-style topology paper workflow adds five scripts under `scripts/` and writes a CSV-first output tree for "Functional network topology of human brain organoids on multielectrode arrays: a graph-theoretic and motif-level characterization."

```bash
python scripts/run_topology_paper_pipeline.py --input-dir /path/to/spike_csvs --output-dir /path/to/topology_paper_out --pattern "*_spike_list.csv" --recursive --representative-well B2 --seed 42
```

| Script | Role | Main outputs |
| --- | --- | --- |
| `compute_functional_connectivity.py` | Computes per-recording/per-well STTC edge tables from one spike CSV or a directory/glob. Supports `--dt-ms` values of 5, 10, 20, and 50 ms, and `--shuffle` jitter nulls. | `connectivity_<recording>_<well>_dt<ms>.csv`, `_matrix.npz`, and `_shuffled` companions |
| `compute_graph_metrics.py` | Thresholds STTC graphs by absolute threshold or top-percentile edge weight and computes graph/node metrics, degree power-law fit, Louvain modularity, assortativity, betweenness, and small-world sigma/omega against ER and WS-lattice nulls. | `graph_metrics_<recording>_<well>.csv`, `node_metrics_<recording>_<well>.csv` |
| `compute_motifs_richclub.py` | Treats STTC as an undirected functional graph, enumerates connected 3-node motifs plus undirected 4-node edge-count graphlets, compares motif counts against degree-preserving rewiring nulls, and computes normalized rich-club coefficients. | `motif_<recording>_<well>.csv`, `richclub_<recording>_<well>.csv` |
| `make_paper_figures.py` | Reads batch summaries, connectivity, graph, motif, and rich-club tables to create the four main paper figures plus a Delta-t sweep supplement. | `fig1_activity`, `fig2_connectivity`, `fig3_graph`, `fig4_motifs_richclub`, `figs1_dt_sweep` as PNG/SVG |
| `run_topology_paper_pipeline.py` | Chains `run_all_mea_pipeline.py`, STTC connectivity at 5/10/20/50 ms, graph metrics at top-5% threshold, motif/rich-club analysis, figure generation, and manifest/QC summaries. | `batch/`, `connectivity/`, `graph/`, `motifs/`, `figures/`, `pipeline_manifest.json`, `topology_summary_table.csv`, `qc_flags.csv` |

Write Methods text for any paper from the settings files (metadata JSON sidecars) and the tables of the run it describes, not from a template.

## Out of scope

- Raw Axion proprietary file parsing
- Re-running spike detection on raw traces
- EEG, calcium imaging, flow cytometry, spike sorting with Neo/Elephant