# Changes

- Fixed a silent all-edges fallback when no STTC edges pass the surrogate
  null threshold (`kept==True`). Three loaders applied the `kept` filter only
  when at least one row passed, so a recording whose every edge failed the
  null test was analysed with the full unthresholded edge list:
  - `scripts/_advanced_topology.py` `load_connectivity()` (shared by
    `compute_motif_metrics.py`, `compute_controllability.py`,
    `simulate_network_robustness.py`, `compute_spatial_subnetwork_metrics.py`,
    `compute_structure_function_coupling.py`, `classify_spatial_edges.py`)
    now filters unconditionally and raises a `ValueError` naming the cause
    when nothing passes; `--ignore-kept` remains the explicit opt-out.
  - `scripts/compute_network_metrics_bct.py` `load_connectivity()` likewise
    now raises instead of skipping the filter.
  - `scripts/compute_topology_from_connectivity.py` `parse_edge_rows()` now
    returns the (possibly empty) kept set with a warning; zero-kept
    recordings flow to the existing zero-edge topology path (density 0 rows
    when metadata nodes are supplied) instead of being scored on all edges.
  Note: `compute_graph_metrics.py` / `compute_motifs_richclub.py` use their
  own weight-percentile thresholding and never read `kept`; their top-1
  fallback is declared via `qc_reason` and is unchanged.
- Added `CytoView MEA 12` (12 wells, 3 rows x 4 cols, 64 electrodes/well) to
  `PLATE_LAYOUTS` in `scripts/axion_layouts.py`. Without it, a 12-well plate
  (wells A1-C4) fell through `detect_plate_layout()` to `CytoView MEA 24`,
  which declares 16 electrodes/well and so mismatched the actual 64-electrode
  geometry. Verified additive: 6-well organoid plates (A1-A3/B1-B3) still
  resolve to `CytoView MEA 6`, and 24-/48-well plates are unaffected.
- Fixed a `NameError` in `scripts/plot_axion_summaries_mpl.py`: the font-search
  candidate list contained an unquoted placeholder, `Path(r/path/to/canvas-fonts)`,
  so `setup_canvas_typography()` raised on every invocation and the
  `05_plots_summaries` stage failed for any dataset. Removed the placeholder
  entry and a folder path that existed on one computer only. Fonts now come
  from `--font-dir`, the `MEA_FONT_DIR` environment variable, or a
  `canvas-fonts` folder next to the repo; otherwise matplotlib uses its
  default font.
- Known third-party issue (no repo change): `bctpy` 0.6.1's
  `bct.utils.dummyvar()` calls `np.sum(<generator>)`, which NumPy >= 2 rejects,
  so `compute_network_metrics_bct.py` fails at the consensus-Louvain step.
  Either pin `numpy<2` or patch `dummyvar` in-process before running Stage 4.
- Performance note for Stage 4 on 64-electrode plates: the small-world null
  models dominate runtime. On 12 wells of a CytoView MEA 12 plate, STTC graph
  metrics took 38 s with small-world nulls and 4 s with `--no-small-world`
  (~10x). Prefer `--no-small-world` for 64-electrode plates, as
  `small_world_notes` in the stage metadata already advises.
- Vector figure output: added `save_figure()` to `scripts/_figure_style.py` and
  routed every direct `fig.savefig()` call in the plotting scripts through it
  (24 scripts). Default behaviour is unchanged (PNG only). Setting the
  environment variable `MEA_FIG_FORMATS=png,svg,pdf` makes every PNG figure
  also emit editable SVG and PDF siblings next to it (`dpi` dropped for vector
  outputs; explicit non-PNG saves are never expanded). Use for publication
  runs; leave unset for routine per-recording diagnostics to avoid tripling
  file counts.
- Review fixes: relabeled all doc code fences from PowerShell to bash with
  POSIX example paths; normalized CRLF to LF across docs and scripts and added
  `.gitattributes`; removed `--progress-window` from the default detached
  launch pattern and documented it as desktop-only (tkinter, fails headless);
  linked `isi-threshold-bursts.md` and `detect_bursts_isi_threshold.py` from
  the Stage 2 pipeline row; documented previously orphaned scripts
  (`compute_well_deltas_and_stats.py`, `plot_axion_summaries*.py`,
  `build_*_pptx.py`, `build_mea_report_artifacts.py`, `axion_layouts.py`) in
  `auxiliary-workflows.md`; added a `--seed` flag to
  `compute_well_deltas_and_stats.py` replacing the hardcoded RNG seed; removed
  the `Agent skill/` dev-prompt folder and generated `outputs/` from the
  published skill package.

- Added Stage 7 structure/control/regime analyses:
  `sweep_rewiring_probability.py`, `compute_controllability.py`,
  `compute_structure_function_coupling.py`,
  `compare_local_vs_global_metrics.py`, and `simulate_network_robustness.py`.
- Added matching plot scripts for rewiring sweeps, controllability,
  structure-function coupling, local/global comparisons, and robustness curves.
- Added five reference docs under `references/` and updated `SKILL.md` with the
  Stage 7 pipeline row, canonical commands, and guardrails.
- Design decisions: all scripts remain CSV-first, respect `kept == True` where
  connectivity inputs expose it, write JSON metadata sidecars, and use only the
  existing numpy/scipy/networkx/pandas/matplotlib/seaborn stack.
- Optimized the STTC surrogate path by preserving the original surrogate loop
  behind `--reference-surrogates`, precomputing per-electrode observed tiling
  fractions, reusing the unshifted source tiling term during surrogate scoring,
  and expanding `--benchmark` timing breakdowns.
- Added `scripts/test_sttc_surrogate_equivalence.py` and
  `scripts/benchmark_sttc_surrogates.py` to prove reference/optimized
  equivalence and benchmark one real spike CSV without committing data.
- Added `--n-jobs` to `batch_process_axion_spikes.py` for optional
  recording-level parallelism while preserving the sequential default.
- Added detached-run support for long jobs: `scripts/launch_detached.py`,
  shared `run_status.json` / `run_summary.txt` helpers, STTC `--skip-existing`,
  full-pipeline and batch completion markers, detached-run documentation, and
  Makefile targets for repeatable no-agent compute launches.
- Updated detached-run guidance and Makefile defaults so folders of spike CSVs
  run up to 10 recordings concurrently with `--recording-jobs 10 --sttc-n-jobs 1`,
  while the agent launches and then detaches from heavy computation.
- Added `scripts/monitor_pipeline_progress.py` and `launch_detached.py --progress-window`
  so detached runs can show a real-time progress window without keeping the
  agent attached to the compute process.
