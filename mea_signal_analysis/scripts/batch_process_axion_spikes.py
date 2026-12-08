#!/usr/bin/env python3
"""Batch-run Axion spike CSV processing across a directory."""

from __future__ import annotations

import argparse
import csv
import re
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Iterable, List

from _run_status import write_run_status
from _subprocess_utils import run_hidden_console


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Batch process Axion spike CSV files")
    parser.add_argument("--input-dir", required=True, help="Directory containing spike CSV files")
    parser.add_argument("--output-dir", help="Directory for all generated outputs (default: <input-dir>/analysis_out)")
    parser.add_argument("--pattern", default="*_spike_list.csv", help="Glob pattern for spike CSV files")
    parser.add_argument("--recursive", action="store_true", help="Search recursively with rglob")
    parser.add_argument(
        "--skip-existing",
        action="store_true",
        help="Skip files when all expected outputs already exist",
    )
    parser.add_argument(
        "--manifest-name",
        default="batch_manifest.csv",
        help="Name of output manifest CSV in output-dir",
    )
    parser.add_argument("--n-jobs", type=int, default=1, help="Parallel file workers (default: 1)")
    return parser.parse_args()


def sanitize_prefix(file_path: Path) -> str:
    stem = file_path.stem
    stem = re.sub(r"_spike_list$", "", stem, flags=re.IGNORECASE)
    stem = re.sub(r"[^A-Za-z0-9._-]+", "_", stem).strip("_")
    return stem or "mea"


def find_inputs(input_dir: Path, pattern: str, recursive: bool) -> List[Path]:
    paths: Iterable[Path] = input_dir.rglob(pattern) if recursive else input_dir.glob(pattern)
    return sorted(p for p in paths if p.is_file())


def process_one(payload: dict[str, object]) -> dict[str, str]:
    csv_path = Path(str(payload["csv_path"]))
    output_dir = Path(str(payload["output_dir"]))
    process_script = Path(str(payload["process_script"]))
    skip_existing = bool(payload["skip_existing"])
    prefix = sanitize_prefix(csv_path)
    channel_out = output_dir / f"{prefix}_channel_summary.csv"
    well_out = output_dir / f"{prefix}_well_summary.csv"
    run_meta_out = output_dir / f"{prefix}_run_metadata.json"
    input_meta_out = output_dir / f"{prefix}_input_metadata.json"

    if skip_existing and channel_out.exists() and well_out.exists() and run_meta_out.exists() and input_meta_out.exists():
        return {
            "input_csv": str(csv_path),
            "prefix": prefix,
            "status": "skipped_existing",
            "message": "Expected output files already exist",
        }

    cmd = [
        sys.executable,
        str(process_script),
        "--input",
        str(csv_path),
        "--output-dir",
        str(output_dir),
        "--prefix",
        prefix,
    ]
    proc = run_hidden_console(cmd, capture_output=True, text=True)
    status = "ok" if proc.returncode == 0 else "error"
    message = (proc.stdout or proc.stderr).strip().replace("\r\n", " | ")
    return {
        "input_csv": str(csv_path),
        "prefix": prefix,
        "status": status,
        "message": message,
    }


def main() -> None:
    run_started = time.perf_counter()
    args = parse_args()
    if args.n_jobs < 1:
        raise ValueError("--n-jobs must be >= 1")
    input_dir = Path(args.input_dir)
    if not input_dir.exists():
        raise FileNotFoundError(f"Input directory not found: {input_dir}")

    output_dir = Path(args.output_dir) if args.output_dir else input_dir / "analysis_out"
    output_dir.mkdir(parents=True, exist_ok=True)

    process_script = Path(__file__).with_name("process_axion_spikes_csv.py")
    if not process_script.exists():
        raise FileNotFoundError(f"Processing script not found: {process_script}")

    inputs = find_inputs(input_dir, args.pattern, args.recursive)
    if not inputs:
        print(f"No files found for pattern '{args.pattern}' in {input_dir}")
        return

    payloads = [
        {
            "csv_path": str(csv_path),
            "output_dir": str(output_dir),
            "process_script": str(process_script),
            "skip_existing": bool(args.skip_existing),
        }
        for csv_path in inputs
    ]
    if args.n_jobs == 1 or len(payloads) <= 1:
        manifest_rows = [process_one(payload) for payload in payloads]
    else:
        with ProcessPoolExecutor(max_workers=min(int(args.n_jobs), len(payloads))) as executor:
            manifest_rows = list(executor.map(process_one, payloads))
    for row in manifest_rows:
        print(f"[{row['status']}] {Path(row['input_csv']).name} -> {row['prefix']}")

    manifest_path = output_dir / args.manifest_name
    with manifest_path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["input_csv", "prefix", "status", "message"])
        writer.writeheader()
        writer.writerows(manifest_rows)

    ok_count = sum(1 for r in manifest_rows if r["status"] == "ok")
    err_count = sum(1 for r in manifest_rows if r["status"] == "error")
    skip_count = sum(1 for r in manifest_rows if r["status"] == "skipped_existing")
    print(f"Wrote: {manifest_path}")
    print(f"Processed={ok_count} Errors={err_count} Skipped={skip_count}")
    status = "success" if err_count == 0 else "error"
    status_path = write_run_status(
        output_dir,
        status=status,
        started_perf=run_started,
        n_wells=0,
        n_pairs=0,
        output_paths=[manifest_path],
        summary=(
            f"status={status} runtime_seconds={round(time.perf_counter() - run_started, 6)} "
            f"processed={ok_count} errors={err_count} skipped={skip_count} manifest={manifest_path}"
        ),
        error=f"{err_count} file(s) failed" if err_count else "",
    )
    print(f"Wrote: {status_path}")


if __name__ == "__main__":
    main()
