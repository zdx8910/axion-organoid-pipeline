#!/usr/bin/env python3
"""Compute pairwise electrode connectivity from spike times."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
from typing import Dict, List, Tuple


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Compute connectivity (source,target,weight) from spike list CSV")
    parser.add_argument("--input-csv", required=True, help="Spike list CSV path")
    parser.add_argument("--output-csv", required=True, help="Output connectivity CSV")
    parser.add_argument("--lag-ms", type=float, default=50.0, help="Coincidence window in ms")
    parser.add_argument("--well", help="Well filter (e.g., C3). If omitted, infer from electrode prefixes.")
    parser.add_argument("--start-s", type=float, default=None, help="Optional start time (s)")
    parser.add_argument("--end-s", type=float, default=None, help="Optional end time (s)")
    parser.add_argument("--min-weight", type=float, default=0.01, help="Minimum normalized weight to keep")
    parser.add_argument("--time-col", default="Time (s)", help="Time column name")
    parser.add_argument("--electrode-col", default="Electrode", help="Electrode column name")
    return parser.parse_args()


def count_coincidences(a: List[float], b: List[float], lag_s: float) -> int:
    i = 0
    j = 0
    n = len(a)
    m = len(b)
    c = 0
    while i < n and j < m:
        dt = a[i] - b[j]
        if abs(dt) <= lag_s:
            c += 1
            if a[i] <= b[j]:
                i += 1
            else:
                j += 1
        elif dt < -lag_s:
            i += 1
        else:
            j += 1
    return c


def main() -> None:
    args = parse_args()
    lag_s = args.lag_ms / 1000.0
    by_electrode: Dict[str, List[float]] = {}

    with open(args.input_csv, "r", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        if not reader.fieldnames:
            raise ValueError("CSV has no header row.")
        if args.time_col not in reader.fieldnames or args.electrode_col not in reader.fieldnames:
            raise ValueError(
                f"Expected columns '{args.time_col}' and '{args.electrode_col}'. "
                f"Available: {reader.fieldnames}"
            )
        for row in reader:
            try:
                t = float((row.get(args.time_col) or "").strip())
            except ValueError:
                continue
            if args.start_s is not None and t < args.start_s:
                continue
            if args.end_s is not None and t > args.end_s:
                continue
            elec = (row.get(args.electrode_col) or "").strip()
            if not elec:
                continue
            if args.well:
                prefix = f"{args.well.upper()}_"
                if not elec.upper().startswith(prefix):
                    continue
            by_electrode.setdefault(elec, []).append(t)

    for k in by_electrode:
        by_electrode[k].sort()

    electrodes = sorted(by_electrode.keys())
    rows: List[Dict[str, str]] = []
    for i in range(len(electrodes)):
        for j in range(i + 1, len(electrodes)):
            e1 = electrodes[i]
            e2 = electrodes[j]
            s1 = by_electrode[e1]
            s2 = by_electrode[e2]
            if not s1 or not s2:
                continue
            coinc = count_coincidences(s1, s2, lag_s)
            denom = (len(s1) * len(s2)) ** 0.5
            weight = coinc / denom if denom > 0 else 0.0
            if weight < args.min_weight:
                continue
            rows.append(
                {
                    "source": e1,
                    "target": e2,
                    "weight": f"{weight:.6f}",
                    "coincidences": str(coinc),
                    "n_source": str(len(s1)),
                    "n_target": str(len(s2)),
                    "lag_ms": f"{args.lag_ms:.3f}",
                    "well": args.well.upper() if args.well else "",
                    "window_start_s": "" if args.start_s is None else f"{args.start_s:.3f}",
                    "window_end_s": "" if args.end_s is None else f"{args.end_s:.3f}",
                }
            )

    output_path = Path(args.output_csv)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="") as f:
        fieldnames = [
            "source",
            "target",
            "weight",
            "coincidences",
            "n_source",
            "n_target",
            "lag_ms",
            "well",
            "window_start_s",
            "window_end_s",
        ]
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    print(f"Wrote: {output_path}")
    print(f"Electrodes used: {len(electrodes)}")
    print(f"Edges kept: {len(rows)}")


if __name__ == "__main__":
    main()
