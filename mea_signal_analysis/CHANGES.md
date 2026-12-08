# Changes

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
