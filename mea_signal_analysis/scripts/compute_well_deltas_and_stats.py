#!/usr/bin/env python3
"""Compute per-well deltas from baseline and paired condition statistics."""

from __future__ import annotations

import argparse
import csv
import math
import random
import re
from pathlib import Path
from typing import Dict, Iterable, List, Tuple


CONDITION_ALIASES = {
    "base": "baseline",
    "baseline": "baseline",
    "stim": "stimulation",
    "stimulation": "stimulation",
    "during": "stimulation",
    "during_stimulation": "stimulation",
    "post": "post",
    "post_stimulation": "post",
}
COMPARE_CONDITIONS = ("stimulation", "post")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Compute well-level deltas and paired stats from combined well summary")
    parser.add_argument("--well-summary", required=True, help="Path to combined well summary CSV")
    parser.add_argument("--output-dir", help="Output directory (default: same directory as well summary)")
    parser.add_argument("--prefix", default="combined", help="Prefix for output files")
    parser.add_argument(
        "--include-review",
        action="store_true",
        help="Include QC REVIEW wells in statistical pairing (default excludes them)",
    )
    parser.add_argument(
        "--min-pairs",
        type=int,
        default=3,
        help="Minimum number of paired wells required for statistical output",
    )
    parser.add_argument(
        "--mc-iterations",
        type=int,
        default=20000,
        help="Monte Carlo iterations for paired permutation p-values when exact test is too large",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=42,
        help="RNG seed for the Monte Carlo sign-flip permutation test",
    )
    return parser.parse_args()


def normalize_condition(value: str) -> str:
    key = (value or "").strip().lower()
    return CONDITION_ALIASES.get(key, key if key else "unknown")


def try_float(value: str) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return 0.0


def mean(values: Iterable[float]) -> float:
    vals = list(values)
    if not vals:
        return 0.0
    return sum(vals) / len(vals)


def stdev_sample(values: List[float]) -> float:
    n = len(values)
    if n < 2:
        return 0.0
    m = mean(values)
    var = sum((x - m) ** 2 for x in values) / (n - 1)
    return math.sqrt(var)


def median(values: List[float]) -> float:
    if not values:
        return 0.0
    vals = sorted(values)
    n = len(vals)
    mid = n // 2
    if n % 2 == 1:
        return vals[mid]
    return (vals[mid - 1] + vals[mid]) / 2.0


def infer_experiment_group(recording_prefix: str) -> str:
    txt = recording_prefix.lower()
    txt = re.sub(r"(?:_during_stimulation|_post_stimulation|_stimulation|_baseline|_stim|_post|_base)", "", txt)
    txt = re.sub(r"_\d+$", "", txt)
    txt = re.sub(r"[^a-z0-9]+", "_", txt).strip("_")
    return txt or "group"


def paired_permutation_pvalue(diffs: List[float], mc_iterations: int, seed: int = 42) -> float:
    n = len(diffs)
    if n == 0:
        return 1.0
    observed = abs(mean(diffs))
    if observed == 0:
        return 1.0

    # Exact sign-flip test for small n.
    if n <= 16:
        total = 1 << n
        extreme = 0
        for mask in range(total):
            signed = []
            for i, d in enumerate(diffs):
                sign = -1.0 if ((mask >> i) & 1) else 1.0
                signed.append(sign * d)
            if abs(mean(signed)) >= observed - 1e-12:
                extreme += 1
        return extreme / total

    rng = random.Random(seed)
    extreme = 0
    for _ in range(mc_iterations):
        signed = [d if rng.random() < 0.5 else -d for d in diffs]
        if abs(mean(signed)) >= observed - 1e-12:
            extreme += 1
    return (extreme + 1) / (mc_iterations + 1)


def write_csv(path: Path, rows: List[Dict[str, str]]) -> None:
    if not rows:
        with path.open("w", encoding="utf-8", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["empty"])
        return
    fields: List[str] = []
    seen = set()
    for r in rows:
        for k in r.keys():
            if k not in seen:
                seen.add(k)
                fields.append(k)
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    args = parse_args()
    well_summary_path = Path(args.well_summary)
    if not well_summary_path.exists():
        raise FileNotFoundError(f"Well summary not found: {well_summary_path}")
    output_dir = Path(args.output_dir) if args.output_dir else well_summary_path.parent
    output_dir.mkdir(parents=True, exist_ok=True)

    rows: List[Dict[str, str]] = []
    with well_summary_path.open("r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            row["condition_norm"] = normalize_condition(row.get("condition", ""))
            row["rate"] = f"{try_float(row.get('well_firing_rate_hz', '')):.12f}"
            row["experiment_group"] = infer_experiment_group(row.get("recording_prefix", ""))
            row["div"] = (row.get("div") or "").strip()
            row["target_well"] = (row.get("target_well") or "").strip().upper()
            row["well"] = (row.get("well") or "").strip().upper()
            row["qc_status"] = (row.get("qc_status") or "PASS").strip().upper()
            rows.append(row)

    # Build baseline lookup by experiment_group + well.
    baseline_map: Dict[Tuple[str, str], Dict[str, str]] = {}
    for r in rows:
        if r["condition_norm"] != "baseline":
            continue
        key = (r["experiment_group"], r["well"])
        baseline_map[key] = r

    delta_rows: List[Dict[str, str]] = []
    paired_by_group_cond: Dict[Tuple[str, str], List[Tuple[float, float, str]]] = {}

    for r in rows:
        cond = r["condition_norm"]
        if cond not in COMPARE_CONDITIONS:
            continue
        key = (r["experiment_group"], r["well"])
        base = baseline_map.get(key)
        if not base:
            continue

        base_rate = try_float(base["rate"])
        cond_rate = try_float(r["rate"])
        delta = cond_rate - base_rate
        pct = (delta / base_rate * 100.0) if abs(base_rate) > 1e-12 else 0.0

        delta_rows.append(
            {
                "experiment_group": r["experiment_group"],
                "comparison": f"{cond}_vs_baseline",
                "condition_name": cond,
                "recording_prefix_baseline": base.get("recording_prefix", ""),
                "recording_prefix_condition": r.get("recording_prefix", ""),
                "div": r.get("div", ""),
                "target_well": r.get("target_well", ""),
                "well": r.get("well", ""),
                "qc_status_baseline": base.get("qc_status", ""),
                "qc_status_condition": r.get("qc_status", ""),
                "baseline_rate_hz": f"{base_rate:.6f}",
                "condition_rate_hz": f"{cond_rate:.6f}",
                "delta_hz": f"{delta:.6f}",
                "pct_change_from_baseline": f"{pct:.6f}",
            }
        )

        include_pair = args.include_review or (base.get("qc_status", "PASS") == "PASS" and r.get("qc_status", "PASS") == "PASS")
        if include_pair:
            paired_by_group_cond.setdefault((r["experiment_group"], cond), []).append((base_rate, cond_rate, r["well"]))

    stat_rows: List[Dict[str, str]] = []
    for (group, cond), pairs in sorted(paired_by_group_cond.items()):
        if len(pairs) < args.min_pairs:
            continue
        base_vals = [p[0] for p in pairs]
        cond_vals = [p[1] for p in pairs]
        diffs = [c - b for b, c in zip(base_vals, cond_vals)]

        mean_base = mean(base_vals)
        mean_cond = mean(cond_vals)
        mean_diff = mean(diffs)
        med_diff = median(diffs)
        sd_diff = stdev_sample(diffs)
        cohens_dz = (mean_diff / sd_diff) if sd_diff > 0 else 0.0
        p_perm = paired_permutation_pvalue(diffs, args.mc_iterations, seed=args.seed)

        stat_rows.append(
            {
                "experiment_group": group,
                "comparison": f"{cond}_vs_baseline",
                "condition_name": cond,
                "n_pairs": str(len(pairs)),
                "mean_baseline_hz": f"{mean_base:.6f}",
                "mean_condition_hz": f"{mean_cond:.6f}",
                "mean_delta_hz": f"{mean_diff:.6f}",
                "median_delta_hz": f"{med_diff:.6f}",
                "sd_delta_hz": f"{sd_diff:.6f}",
                "cohens_dz": f"{cohens_dz:.6f}",
                "permutation_pvalue_two_sided": f"{p_perm:.6g}",
                "wells_used": ";".join(p[2] for p in pairs),
                "qc_filter": "include_review" if args.include_review else "pass_only",
            }
        )

    deltas_out = output_dir / f"{args.prefix}_well_delta_from_baseline.csv"
    stats_out = output_dir / f"{args.prefix}_paired_condition_stats.csv"
    write_csv(deltas_out, delta_rows)
    write_csv(stats_out, stat_rows)

    print(f"Wrote: {deltas_out}")
    print(f"Wrote: {stats_out}")
    print(f"Counts: delta_rows={len(delta_rows)} stat_rows={len(stat_rows)}")


if __name__ == "__main__":
    main()
