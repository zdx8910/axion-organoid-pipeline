#!/usr/bin/env python3
"""Run the Axion connectivity + topology pipeline across a folder of spike CSVs."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from _subprocess_utils import run_hidden_console


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run connectivity + topology pipeline for Axion spike CSVs")
    parser.add_argument("--input-dir", required=True, help="Directory containing spike-list CSVs")
    parser.add_argument("--output-dir", required=True, help="Directory for all outputs")
    parser.add_argument("--pattern", default="*_spike_list*.csv", help="Glob pattern for input CSVs")
    parser.add_argument("--recursive", action="store_true", help="Search recursively")
    parser.add_argument("--methods", default="coincidence,cross_correlation", help="Connectivity methods")
    parser.add_argument("--lag-ms", type=float, default=50.0)
    parser.add_argument("--bin-ms", type=float, default=10.0)
    parser.add_argument("--min-weight", type=float, default=0.01)
    parser.add_argument("--prefix", default="connectivity_topology", help="Prefix for longitudinal outputs")
    parser.add_argument("--dpi", type=int, default=220)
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
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    py = sys.executable
    connectivity_script = script_dir / "compute_axion_connectivity.py"
    topology_script = script_dir / "compute_topology_from_connectivity.py"
    aggregate_script = script_dir / "aggregate_topology_longitudinal.py"
    plot_script = script_dir / "plot_topology_longitudinal.py"

    csv_files = sorted(input_dir.rglob(args.pattern) if args.recursive else input_dir.glob(args.pattern))
    if not csv_files:
        raise FileNotFoundError(f"No CSV files found for pattern '{args.pattern}' in {input_dir}")

    topology_csvs = []
    for csv_path in csv_files:
        recording_prefix = csv_path.stem.replace("(", "_").replace(")", "_").replace(" ", "_")
        recording_dir = output_dir / recording_prefix
        recording_dir.mkdir(parents=True, exist_ok=True)

        run(
            [
                py,
                str(connectivity_script),
                "--input-csv",
                str(csv_path),
                "--output-dir",
                str(recording_dir),
                "--prefix",
                recording_prefix,
                "--methods",
                args.methods,
                "--lag-ms",
                str(args.lag_ms),
                "--bin-ms",
                str(args.bin_ms),
                "--min-weight",
                str(args.min_weight),
            ],
            script_dir,
        )

        edges_csv = recording_dir / f"{recording_prefix}_connectivity_edges.csv"
        metadata_json = recording_dir / f"{recording_prefix}_connectivity_metadata.json"
        run(
            [
                py,
                str(topology_script),
                "--input-csv",
                str(edges_csv),
                "--output-dir",
                str(recording_dir),
                "--prefix",
                recording_prefix,
                "--metadata-json",
                str(metadata_json),
            ],
            script_dir,
        )
        topology_csvs.append(recording_dir / f"{recording_prefix}_topology_metrics.csv")

    merged_dir = output_dir / "longitudinal"
    merged_dir.mkdir(parents=True, exist_ok=True)
    merged_csv = merged_dir / f"{args.prefix}_topology_metrics.csv"

    header_written = False
    with merged_csv.open("w", encoding="utf-8", newline="") as out_handle:
        for csv_path in topology_csvs:
            with csv_path.open("r", encoding="utf-8-sig", newline="") as in_handle:
                lines = in_handle.readlines()
            if not lines:
                continue
            if header_written:
                out_handle.writelines(lines[1:])
            else:
                out_handle.writelines(lines)
                header_written = True

    run(
        [
            py,
            str(aggregate_script),
            "--input-csv",
            str(merged_csv),
            "--output-dir",
            str(merged_dir),
            "--prefix",
            args.prefix,
        ],
        script_dir,
    )
    run(
        [
            py,
            str(plot_script),
            "--input-csv",
            str(merged_dir / f"{args.prefix}_topology_longitudinal.csv"),
            "--output-dir",
            str(merged_dir / "plots"),
            "--prefix",
            args.prefix,
            "--dpi",
            str(args.dpi),
        ],
        script_dir,
    )

    print(f"Pipeline completed. Output directory: {output_dir}")


if __name__ == "__main__":
    main()
