#!/usr/bin/env python3
"""Benchmark reference versus optimized STTC surrogate scoring on a real CSV.

The benchmark invokes compute_connectivity_sttc.py twice with the same seed:
once through the preserved reference surrogate loop and once through the
optimized precomputed-tiling path. It then compares output CSVs and reports the
timing breakdown stored by --benchmark.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd

from _subprocess_utils import run_hidden_console


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Benchmark STTC reference and optimized surrogate paths")
    parser.add_argument("--input-csv", required=True, help="Real Axion spike-list CSV")
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--lag-ms", type=float, default=50.0)
    parser.add_argument("--n-surrogates", type=int, default=100)
    parser.add_argument("--alpha", type=float, default=0.01)
    parser.add_argument("--rng-seed", type=int, default=42)
    parser.add_argument("--wells", help="Optional comma-separated wells")
    parser.add_argument("--min-spikes-per-train", type=int, default=50)
    parser.add_argument("--pair-jobs", type=int, default=1, help="Optional pair workers passed to compute_connectivity_sttc.py")
    parser.add_argument("--encoding", default="utf-8-sig")
    return parser.parse_args()


def run_once(args: argparse.Namespace, prefix: str, reference: bool, output_dir: Path) -> tuple[Path, Path]:
    script = Path(__file__).with_name("compute_connectivity_sttc.py")
    cmd = [
        sys.executable,
        str(script),
        "--input-csv",
        str(Path(args.input_csv).resolve()),
        "--output-dir",
        str(output_dir),
        "--prefix",
        prefix,
        "--lag-ms",
        str(args.lag_ms),
        "--n-surrogates",
        str(args.n_surrogates),
        "--alpha",
        str(args.alpha),
        "--rng-seed",
        str(args.rng_seed),
        "--min-spikes-per-train",
        str(args.min_spikes_per_train),
        "--encoding",
        str(args.encoding),
        "--n-jobs",
        "1",
        "--pair-jobs",
        str(args.pair_jobs),
        "--benchmark",
    ]
    if args.wells:
        cmd.extend(["--wells", str(args.wells)])
    if reference:
        cmd.append("--reference-surrogates")
    run_hidden_console(cmd, check=True)
    return output_dir / f"{prefix}_connectivity.csv", output_dir / f"{prefix}_connectivity_metadata.json"


def compare_outputs(reference_csv: Path, optimized_csv: Path) -> Dict[str, object]:
    ref = pd.read_csv(reference_csv).sort_values(["well", "source", "target"]).reset_index(drop=True)
    opt = pd.read_csv(optimized_csv).sort_values(["well", "source", "target"]).reset_index(drop=True)
    if list(ref.columns) != list(opt.columns):
        raise AssertionError("Output columns differ.")
    key_cols = ["well", "source", "target", "method", "n_source", "n_target", "lag_ms", "kept"]
    for col in key_cols:
        if not ref[col].astype(str).equals(opt[col].astype(str)):
            raise AssertionError(f"Column differs: {col}")
    numeric_cols = ["weight", "p_value", "p_bh", "null_threshold"]
    for col in numeric_cols:
        if not np.allclose(ref[col].to_numpy(dtype=float), opt[col].to_numpy(dtype=float), rtol=0.0, atol=1e-12, equal_nan=True):
            raise AssertionError(f"Numeric column differs: {col}")
    return {"rows": int(len(ref)), "numeric_atol": 1e-12, "kept_identical": True}


def load_benchmark(path: Path) -> Dict[str, object]:
    metadata = json.loads(path.read_text(encoding="utf-8"))
    return dict(metadata.get("benchmark", {}))


def main() -> None:
    args = parse_args()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    ref_csv, ref_meta = run_once(args, "sttc_reference", True, output_dir)
    opt_csv, opt_meta = run_once(args, "sttc_optimized", False, output_dir)
    equivalence = compare_outputs(ref_csv, opt_csv)
    ref_bench = load_benchmark(ref_meta)
    opt_bench = load_benchmark(opt_meta)
    ref_time = float(ref_bench.get("wallclock_seconds", float("nan")))
    opt_time = float(opt_bench.get("wallclock_seconds", float("nan")))
    report = {
        "input_csv": str(Path(args.input_csv).resolve()),
        "reference_seconds": ref_time,
        "optimized_seconds": opt_time,
        "speedup": ref_time / opt_time if opt_time > 0 else float("nan"),
        "equivalence": equivalence,
        "reference_benchmark": ref_bench,
        "optimized_benchmark": opt_bench,
    }
    report_path = output_dir / "sttc_surrogate_benchmark_report.json"
    report_path.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps(report, indent=2))
    print(f"Wrote: {report_path}")


if __name__ == "__main__":
    main()
