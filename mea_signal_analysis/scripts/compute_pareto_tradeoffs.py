#!/usr/bin/env python3
"""Compute Pareto fronts for synchronizability vs controllability proxies."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import List

import numpy as np
import pandas as pd

from _advanced_topology import canonical_prefix, non_dominated_mask, stable_seed


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Compute MEA Pareto trade-off metrics")
    parser.add_argument("--metrics-csv", required=True, help="Graph, spatial, or sliding-window metrics CSV")
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--prefix", help="Output prefix")
    parser.add_argument("--group-cols", default="condition,div", help="Comma-separated grouping columns if present")
    parser.add_argument("--sync-proxy", default="global_efficiency", help="Primary x-axis proxy")
    parser.add_argument("--control-proxy", default="effective_rank", help="Primary y-axis proxy")
    parser.add_argument("--bootstrap-iters", type=int, default=1000)
    parser.add_argument("--random-seed", type=int, default=42)
    return parser.parse_args()


def first_available(df: pd.DataFrame, candidates: List[str]) -> str | None:
    for col in candidates:
        if col in df.columns:
            return col
    return None


def main() -> None:
    args = parse_args()
    input_path = Path(args.metrics_csv).resolve()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    prefix = canonical_prefix(input_path, args.prefix)
    df = pd.read_csv(input_path)

    sync_col = args.sync_proxy if args.sync_proxy in df.columns else first_available(df, ["global_efficiency", "mean_weight", "synchrony_index", "density"])
    control_col = args.control_proxy if args.control_proxy in df.columns else first_available(df, ["effective_rank", "modularity_Q", "participation_diversity", "local_efficiency", "short_range_segregation_index"])
    if sync_col is None or control_col is None:
        raise ValueError("Could not resolve synchronizability and controllability proxy columns.")

    out = df.copy()
    out["synchronizability_proxy"] = pd.to_numeric(out[sync_col], errors="coerce")
    out["controllability_proxy"] = pd.to_numeric(out[control_col], errors="coerce")
    if "laplacian_eigenratio" in out.columns:
        out["synchronizability_eigenratio_inverse"] = 1.0 / pd.to_numeric(out["laplacian_eigenratio"], errors="coerce")
    if "density" in out.columns:
        out["synchronizability_density_proxy"] = pd.to_numeric(out["density"], errors="coerce")
    if "modularity_Q" in out.columns:
        out["controllability_modularity_proxy"] = pd.to_numeric(out["modularity_Q"], errors="coerce")
    if "effective_rank" in out.columns:
        out["controllability_dimensionality_proxy"] = pd.to_numeric(out["effective_rank"], errors="coerce")

    requested_groups = [col.strip() for col in args.group_cols.split(",") if col.strip()]
    group_cols = [col for col in requested_groups if col in out.columns]
    if not group_cols:
        group_cols = [col for col in ["condition", "div", "well", "recording_id"] if col in out.columns][:1]
    if not group_cols:
        out["_pareto_group"] = "all"
        group_cols = ["_pareto_group"]

    group_values = out[group_cols].copy()
    for column in group_cols:
        group_values[column] = group_values[column].fillna("").map(str)
    out["pareto_group"] = group_values.apply(lambda row: "|".join(row.tolist()), axis=1)
    out["is_pareto_optimal"] = False
    for group_name, idx in out.groupby("pareto_group").groups.items():
        group = out.loc[idx]
        mask = non_dominated_mask(group["synchronizability_proxy"].to_numpy(), group["controllability_proxy"].to_numpy())
        out.loc[idx, "is_pareto_optimal"] = mask

    front = out[out["is_pareto_optimal"]].copy()
    summary_rows = []
    rng = np.random.default_rng(int(args.random_seed))
    for group_name, group in out.groupby("pareto_group", sort=False):
        front_group = group[group["is_pareto_optimal"]]
        area = float(np.trapz(np.sort(front_group["controllability_proxy"].dropna()), dx=1.0)) if len(front_group) >= 2 else float("nan")
        boot_values = []
        values = group[["synchronizability_proxy", "controllability_proxy"]].dropna().to_numpy(dtype=float)
        for _ in range(int(args.bootstrap_iters)):
            if values.shape[0] < 2:
                break
            sample = values[rng.integers(0, values.shape[0], size=values.shape[0])]
            mask = non_dominated_mask(sample[:, 0], sample[:, 1])
            boot_values.append(float(np.mean(sample[mask, 1])) if mask.any() else float("nan"))
        boot = np.asarray([value for value in boot_values if np.isfinite(value)], dtype=float)
        summary_rows.append(
            {
                "pareto_group": group_name,
                "group_cols": ",".join(group_cols),
                "n_points": int(len(group)),
                "n_front_points": int(len(front_group)),
                "mean_sync_proxy": float(group["synchronizability_proxy"].mean()),
                "mean_control_proxy": float(group["controllability_proxy"].mean()),
                "front_mean_sync_proxy": float(front_group["synchronizability_proxy"].mean()) if len(front_group) else float("nan"),
                "front_mean_control_proxy": float(front_group["controllability_proxy"].mean()) if len(front_group) else float("nan"),
                "front_area_proxy": area,
                "bootstrap_front_control_mean": float(boot.mean()) if boot.size else float("nan"),
                "bootstrap_front_control_ci_low": float(np.quantile(boot, 0.025)) if boot.size else float("nan"),
                "bootstrap_front_control_ci_high": float(np.quantile(boot, 0.975)) if boot.size else float("nan"),
            }
        )

    metrics_path = output_dir / f"{prefix}_pareto_metrics.csv"
    front_path = output_dir / f"{prefix}_pareto_front.csv"
    summary_path = output_dir / f"{prefix}_pareto_summary_by_group.csv"
    metadata_path = output_dir / f"{prefix}_pareto_metadata.json"
    out.to_csv(metrics_path, index=False)
    front.to_csv(front_path, index=False)
    pd.DataFrame(summary_rows).to_csv(summary_path, index=False)
    metadata = {
        "input_csv": str(input_path),
        "outputs_prefix": prefix,
        "proxy_columns": {
            "synchronizability_proxy": sync_col,
            "controllability_proxy": control_col,
        },
        "parameters": {
            "group_cols": group_cols,
            "bootstrap_iters": int(args.bootstrap_iters),
            "random_seed": int(args.random_seed),
        },
        "interpretation_note": "Controllability values are graph-theoretic proxies for functional networks, not direct causal controllability estimates.",
    }
    metadata_path.write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    print(f"Wrote: {metrics_path}")
    print(f"Wrote: {front_path}")
    print(f"Wrote: {summary_path}")
    print(f"Wrote: {metadata_path}")


if __name__ == "__main__":
    main()
