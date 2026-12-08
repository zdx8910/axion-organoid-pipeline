#!/usr/bin/env python3
"""Run batch processing, aggregation, and plotting for Axion spike CSV workflows."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from _subprocess_utils import run_hidden_console


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run full MEA CSV pipeline")
    parser.add_argument("--input-dir", required=True, help="Directory containing spike CSV files")
    parser.add_argument("--pattern", default="*_spike_list.csv", help="Glob for input CSV files")
    parser.add_argument("--recursive", action="store_true", help="Search input directory recursively")
    parser.add_argument("--output-dir", help="Base output directory (default: <input-dir>/analysis_out_pipeline)")
    parser.add_argument("--skip-existing", action="store_true", help="Skip per-file processing when outputs exist")
    parser.add_argument("--combined-prefix", default="combined", help="Prefix for combined aggregated outputs")
    parser.add_argument("--plots-subdir", default="plots", help="Subdirectory for generated plots")
    parser.add_argument("--top-n-electrodes", type=int, default=30, help="Top N electrodes for plot")
    parser.add_argument("--dpi", type=int, default=240, help="Plot DPI")
    parser.add_argument("--annotate-heatmap", action="store_true", help="Annotate heatmap cells with values")
    parser.add_argument("--font-dir", help="Directory containing custom .ttf fonts for plot styling")
    parser.add_argument("--stats-include-review", action="store_true", help="Include QC REVIEW wells in paired stats")
    parser.add_argument("--stats-min-pairs", type=int, default=3, help="Minimum paired wells required for stats")
    parser.add_argument("--min-active-channels", type=int, default=4)
    parser.add_argument("--min-duration-s", type=float, default=300.0)
    parser.add_argument("--outlier-z-threshold", type=float, default=3.5)
    parser.add_argument("--min-outlier-delta-hz", type=float, default=2.0)
    parser.add_argument("--min-wells-for-outlier", type=int, default=8)
    return parser.parse_args()


def run(cmd: list[str], cwd: Path) -> None:
    print("$ " + " ".join(cmd))
    proc = run_hidden_console(cmd, cwd=str(cwd))
    if proc.returncode != 0:
        raise RuntimeError(f"Command failed with exit code {proc.returncode}: {' '.join(cmd)}")


def main() -> None:
    args = parse_args()
    script_dir = Path(__file__).resolve().parent
    input_dir = Path(args.input_dir).resolve()
    output_dir = Path(args.output_dir).resolve() if args.output_dir else (input_dir / "analysis_out_pipeline").resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    batch_script = script_dir / "batch_process_axion_spikes.py"
    aggregate_script = script_dir / "aggregate_axion_summaries.py"
    mpl_plot_script = script_dir / "plot_axion_summaries_mpl.py"
    electrode_heatmap_script = script_dir / "plot_electrode_firing_heatmaps.py"
    delta_stats_script = script_dir / "compute_well_deltas_and_stats.py"
    if not (
        batch_script.exists()
        and aggregate_script.exists()
        and mpl_plot_script.exists()
        and electrode_heatmap_script.exists()
        and delta_stats_script.exists()
    ):
        raise FileNotFoundError("Required scripts are missing in the scripts directory.")

    py = sys.executable

    batch_cmd = [
        py,
        str(batch_script),
        "--input-dir",
        str(input_dir),
        "--output-dir",
        str(output_dir),
        "--pattern",
        args.pattern,
    ]
    if args.recursive:
        batch_cmd.append("--recursive")
    if args.skip_existing:
        batch_cmd.append("--skip-existing")
    run(batch_cmd, cwd=script_dir)

    agg_cmd = [
        py,
        str(aggregate_script),
        "--summary-dir",
        str(output_dir),
        "--prefix",
        args.combined_prefix,
        "--min-active-channels",
        str(args.min_active_channels),
        "--min-duration-s",
        str(args.min_duration_s),
        "--outlier-z-threshold",
        str(args.outlier_z_threshold),
        "--min-outlier-delta-hz",
        str(args.min_outlier_delta_hz),
        "--min-wells-for-outlier",
        str(args.min_wells_for_outlier),
    ]
    run(agg_cmd, cwd=script_dir)

    well_summary = output_dir / f"{args.combined_prefix}_well_summary.csv"
    channel_summary = output_dir / f"{args.combined_prefix}_channel_summary.csv"

    delta_stats_cmd = [
        py,
        str(delta_stats_script),
        "--well-summary",
        str(well_summary),
        "--output-dir",
        str(output_dir),
        "--prefix",
        args.combined_prefix,
        "--min-pairs",
        str(args.stats_min_pairs),
    ]
    if args.stats_include_review:
        delta_stats_cmd.append("--include-review")
    run(delta_stats_cmd, cwd=script_dir)

    plots_dir = output_dir / args.plots_subdir
    plots_dir.mkdir(parents=True, exist_ok=True)

    plot_cmd = [
        py,
        str(mpl_plot_script),
        "--well-summary",
        str(well_summary),
        "--channel-summary",
        str(channel_summary),
        "--output-dir",
        str(plots_dir),
        "--prefix",
        args.combined_prefix,
        "--top-n-electrodes",
        str(args.top_n_electrodes),
        "--dpi",
        str(args.dpi),
    ]
    if args.annotate_heatmap:
        plot_cmd.append("--annotate-heatmap")
    if args.font_dir:
        plot_cmd.extend(["--font-dir", args.font_dir])
    run(plot_cmd, cwd=script_dir)

    electrode_heatmap_cmd = [
        py,
        str(electrode_heatmap_script),
        "--channel-summary",
        str(channel_summary),
        "--output-dir",
        str(plots_dir / "electrode_heatmaps"),
        "--prefix",
        args.combined_prefix,
        "--dpi",
        str(args.dpi),
    ]
    if args.annotate_heatmap:
        electrode_heatmap_cmd.append("--annotate")
    run(electrode_heatmap_cmd, cwd=script_dir)

    print("\nPipeline completed.")
    print(f"Output directory: {output_dir}")
    print(f"Combined well summary: {well_summary}")
    print(f"Combined channel summary: {channel_summary}")
    print(f"Plots directory: {plots_dir}")


if __name__ == "__main__":
    main()
