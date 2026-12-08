# mea_signal_analysis: seven-stage analysis scripts

Standalone Python scripts for the seven-stage, CSV-first MEA network analysis described in
"A CSV-first, seven-stage Python pipeline for longitudinal MEA network analysis: reproducing and
extending MEA-NAP". They read Axion AxIS spike-list CSV exports directly; no .raw to .mat
conversion or MATLAB is needed.

These scripts sit beside the `meaorganoid` package in `src/`. They are run one by one or through
the pipeline runners below; they are not yet part of the installable package.

## Install

```bash
cd mea_signal_analysis
python -m pip install -r requirements.txt
```

Two report builders (`build_group_comparison_pptx.py`, `build_longitudinal_topology_pptx.py`)
also need `python-pptx`.

## The seven stages

| Stage | What it does | Main scripts |
|---|---|---|
| 1 | Load and QC spike data | `process_axion_spikes_csv.py`, `batch_process_axion_spikes.py`, `aggregate_axion_summaries.py` |
| 2 | Spike and network burst properties | `detect_network_bursts.py`, `detect_bursts_isi_threshold.py` |
| 3 | Functional connectivity (coincidence, cross-correlation, STTC) | `compute_axion_connectivity.py`, `compute_connectivity_sttc.py` |
| 4 | Network properties (BCT) across DIVs | `compute_network_metrics_bct.py`, `aggregate_network_metrics_longitudinal.py`, `classify_network_from_topology.py` |
| 5 | Age and group comparisons | `plot_maturation_trajectories.py`, `plot_developmental_raincloud.py`, `compare_groups_statistics.py` |
| 6 | Advanced topology (spatial edges, regime sweep, sliding windows, motifs, Pareto) | `compute_spatial_subnetwork_metrics.py`, `sweep_topology_regime.py`, `compute_motif_metrics.py`, `compute_pareto_tradeoffs.py` |
| 7 | Structure, control and regime characterization | `sweep_rewiring_probability.py`, `compute_controllability.py`, `compute_structure_function_coupling.py`, `simulate_network_robustness.py` |

Full commands, options and guardrails for every stage are in [SKILL.md](SKILL.md); method notes are
in [references/](references/).

## Pipeline runners

- `run_topology_paper_pipeline.py`: batch summaries, STTC connectivity at 5/10/20/50 ms, graph
  metrics, motif and rich-club analysis, then the main paper figures (`make_paper_figures.py`).
- `run_full_pipeline.py`: stages 1 to 6 end to end.
- `run_all_mea_pipeline.py`, `run_connectivity_topology_pipeline.py`: shorter chains.

Run any script with `--help` for its options.
