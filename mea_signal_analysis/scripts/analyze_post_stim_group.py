#!/usr/bin/env python3
"""Run per-dataset analysis and group comparison for many post-stimulation spike lists."""

from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path
from typing import Dict, List, Optional

from _subprocess_utils import run_hidden_console


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Analyze many post-stimulation datasets and compare them")
    parser.add_argument("--input-dir", required=True, help="Directory containing spike-list CSV files")
    parser.add_argument("--output-root", required=True, help="Root output directory")
    parser.add_argument("--pattern", default="*post_stimulation*_spike_list*.csv", help="Input glob pattern")
    parser.add_argument("--target-well", default="C3", help="Well used for group comparison metrics")
    parser.add_argument("--lag-ms", type=float, default=50.0, help="Lag for optional connectivity computation")
    parser.add_argument("--compute-connectivity", action="store_true", help="Compute connectivity CSV per dataset")
    parser.add_argument("--recursive", action="store_true", help="Search input directory recursively")
    parser.add_argument("--skip-existing", action="store_true", help="Skip dataset if well summary already exists")
    return parser.parse_args()


def sanitize_name(text: str) -> str:
    out = re.sub(r"[^A-Za-z0-9._-]+", "_", text).strip("_")
    return out or "dataset"


def parse_dataset_index(filename: str) -> Optional[int]:
    m = re.search(r"\((\d+)\)", filename)
    if not m:
        return None
    return int(m.group(1))


def run_cmd(cmd: List[str], cwd: Path) -> None:
    proc = run_hidden_console(cmd, cwd=str(cwd), capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f"Command failed: {' '.join(cmd)}\n{proc.stdout}\n{proc.stderr}")


def read_well_metrics(well_summary_csv: Path, target_well: str) -> Dict[str, str]:
    target = target_well.upper()
    with well_summary_csv.open("r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            if (row.get("well") or "").strip().upper() == target:
                return row
    return {}


def write_csv(path: Path, rows: List[Dict[str, str]]) -> None:
    if not rows:
        with path.open("w", encoding="utf-8", newline="") as f:
            csv.writer(f).writerow(["empty"])
        return
    fields: List[str] = []
    seen = set()
    for r in rows:
        for k in r.keys():
            if k not in seen:
                seen.add(k)
                fields.append(k)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def summarize_numeric(rows: List[Dict[str, str]], cols: List[str]) -> List[Dict[str, str]]:
    out = []
    for c in cols:
        vals = []
        for r in rows:
            try:
                vals.append(float(r.get(c, "")))
            except ValueError:
                pass
        if not vals:
            continue
        vals_sorted = sorted(vals)
        n = len(vals)
        mean = sum(vals) / n
        med = vals_sorted[n // 2] if n % 2 else (vals_sorted[n // 2 - 1] + vals_sorted[n // 2]) / 2.0
        out.append(
            {
                "metric": c,
                "n": str(n),
                "min": f"{vals_sorted[0]:.6f}",
                "median": f"{med:.6f}",
                "mean": f"{mean:.6f}",
                "max": f"{vals_sorted[-1]:.6f}",
            }
        )
    return out


def main() -> None:
    args = parse_args()
    input_dir = Path(args.input_dir)
    output_root = Path(args.output_root)
    datasets_dir = output_root / "datasets"
    group_dir = output_root / "group_comparison"
    datasets_dir.mkdir(parents=True, exist_ok=True)
    group_dir.mkdir(parents=True, exist_ok=True)

    script_dir = Path(__file__).resolve().parent
    process_script = script_dir / "process_axion_spikes_csv.py"
    conn_script = script_dir / "compute_connectivity_from_spikes.py"
    py = sys.executable

    finder = input_dir.rglob(args.pattern) if args.recursive else input_dir.glob(args.pattern)
    files = sorted(p for p in finder if p.is_file())
    if not files:
        print("No files found.")
        return

    compare_rows: List[Dict[str, str]] = []
    manifest_rows: List[Dict[str, str]] = []

    for p in files:
        dataset_name = sanitize_name(p.stem)
        dataset_dir = datasets_dir / dataset_name
        dataset_dir.mkdir(parents=True, exist_ok=True)

        well_summary = dataset_dir / f"{dataset_name}_well_summary.csv"
        if args.skip_existing and well_summary.exists():
            status = "skipped_existing"
        else:
            run_cmd(
                [
                    py,
                    str(process_script),
                    "--input",
                    str(p),
                    "--output-dir",
                    str(dataset_dir),
                    "--prefix",
                    dataset_name,
                ],
                cwd=script_dir,
            )
            status = "processed"

        if args.compute_connectivity:
            conn_csv = dataset_dir / f"{dataset_name}_connectivity_{int(args.lag_ms)}ms.csv"
            run_cmd(
                [
                    py,
                    str(conn_script),
                    "--input-csv",
                    str(p),
                    "--output-csv",
                    str(conn_csv),
                    "--well",
                    args.target_well,
                    "--lag-ms",
                    str(args.lag_ms),
                    "--min-weight",
                    "0.01",
                ],
                cwd=script_dir,
            )

        row = read_well_metrics(well_summary, args.target_well)
        if row:
            compare_rows.append(
                {
                    "dataset_name": dataset_name,
                    "dataset_index": "" if parse_dataset_index(p.name) is None else str(parse_dataset_index(p.name)),
                    "input_csv": str(p),
                    "target_well": args.target_well.upper(),
                    "spike_count": row.get("spike_count", ""),
                    "active_channels": row.get("active_channels", ""),
                    "start_time_s": row.get("start_time_s", ""),
                    "end_time_s": row.get("end_time_s", ""),
                    "duration_s": row.get("duration_s", ""),
                    "well_firing_rate_hz": row.get("well_firing_rate_hz", ""),
                    "mean_channel_firing_rate_hz": row.get("mean_channel_firing_rate_hz", ""),
                }
            )

        manifest_rows.append(
            {
                "dataset_name": dataset_name,
                "dataset_index": "" if parse_dataset_index(p.name) is None else str(parse_dataset_index(p.name)),
                "input_csv": str(p),
                "dataset_folder": str(dataset_dir),
                "status": status,
            }
        )

    # sort by numeric dataset index if available
    def sort_key(r: Dict[str, str]) -> tuple:
        idx = r.get("dataset_index", "").strip()
        return (0, int(idx)) if idx.isdigit() else (1, r.get("dataset_name", ""))

    compare_rows.sort(key=sort_key)
    manifest_rows.sort(key=sort_key)

    compare_csv = group_dir / "group_well_comparison.csv"
    manifest_csv = group_dir / "dataset_manifest.csv"
    summary_csv = group_dir / "group_well_summary_stats.csv"
    write_csv(compare_csv, compare_rows)
    write_csv(manifest_csv, manifest_rows)
    stats_rows = summarize_numeric(
        compare_rows,
        ["spike_count", "active_channels", "duration_s", "well_firing_rate_hz", "mean_channel_firing_rate_hz"],
    )
    write_csv(summary_csv, stats_rows)

    print(f"Wrote: {compare_csv}")
    print(f"Wrote: {manifest_csv}")
    print(f"Wrote: {summary_csv}")
    print(f"Datasets processed: {len(manifest_rows)}")


if __name__ == "__main__":
    main()
