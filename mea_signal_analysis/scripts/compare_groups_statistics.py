#!/usr/bin/env python3
"""Run per-DIV and trajectory-level group comparisons on longitudinal MEA metrics."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Dict, List, Sequence

import numpy as np
import pandas as pd

try:
    from scipy import stats
except ImportError as exc:  # pragma: no cover - user-facing failure path
    raise SystemExit(
        "scipy is required for compare_groups_statistics.py. "
        "Install it with `python -m pip install -r requirements.txt`."
    ) from exc


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Compare longitudinal MEA metrics across groups")
    parser.add_argument("--metrics-csv", required=True, help="Longitudinal metrics CSV")
    parser.add_argument("--groups-csv", required=True, help="CSV with columns well,group")
    parser.add_argument("--output-dir", required=True, help="Directory for group-comparison outputs")
    parser.add_argument("--prefix", default="groups", help="Output prefix")
    parser.add_argument("--metric-cols", help="Optional comma-separated metric subset")
    parser.add_argument("--id-cols", default="recording_id,div,well,method", help="Comma-separated identifier columns")
    return parser.parse_args()


def parse_cols(raw: str | None) -> List[str]:
    if not raw:
        return []
    return [token.strip() for token in raw.split(",") if token.strip()]


def bh_adjust(p_values: Sequence[float]) -> np.ndarray:
    array = np.asarray(p_values, dtype=float)
    if array.size == 0:
        return array
    order = np.argsort(array)
    ranked = array[order]
    adjusted = np.empty_like(ranked)
    running = 1.0
    for idx in range(array.size - 1, -1, -1):
        rank = idx + 1
        candidate = ranked[idx] * array.size / rank
        running = min(running, candidate)
        adjusted[idx] = running
    out = np.empty_like(adjusted)
    out[order] = np.clip(adjusted, 0.0, 1.0)
    return out


def cliffs_delta(values_a: Sequence[float], values_b: Sequence[float]) -> float:
    arr_a = np.asarray(values_a, dtype=float)
    arr_b = np.asarray(values_b, dtype=float)
    if arr_a.size == 0 or arr_b.size == 0:
        return float("nan")
    diff = np.sign(arr_a[:, None] - arr_b[None, :])
    return float(np.sum(diff) / (arr_a.size * arr_b.size))


def cliffs_label(delta: float) -> str:
    magnitude = abs(delta)
    if magnitude < 0.147:
        return "negligible"
    if magnitude < 0.33:
        return "small"
    if magnitude < 0.474:
        return "medium"
    return "large"


def epsilon_squared(h_value: float, n_total: int, n_groups: int) -> float:
    if n_total <= n_groups:
        return float("nan")
    return float(max(0.0, (h_value - n_groups + 1.0) / (n_total - n_groups)))


def epsilon_label(value: float) -> str:
    if not math.isfinite(value):
        return "na"
    if value < 0.01:
        return "negligible"
    if value < 0.08:
        return "small"
    if value < 0.26:
        return "medium"
    return "large"


def dunn_posthoc(groups: Dict[str, np.ndarray]) -> List[Dict[str, object]]:
    labels = sorted(groups.keys())
    values = np.concatenate([groups[label] for label in labels])
    group_tags = np.concatenate([[label] * len(groups[label]) for label in labels])
    ranks = stats.rankdata(values, method="average")
    n_total = values.size
    tie_counts = pd.Series(values).value_counts().to_numpy(dtype=float)
    tie_correction = 1.0
    if n_total > 1:
        tie_correction -= float(np.sum(tie_counts**3 - tie_counts) / (n_total**3 - n_total))

    mean_ranks = {label: float(np.mean(ranks[group_tags == label])) for label in labels}
    rows: List[Dict[str, object]] = []
    for idx_a in range(len(labels)):
        for idx_b in range(idx_a + 1, len(labels)):
            label_a = labels[idx_a]
            label_b = labels[idx_b]
            n_a = len(groups[label_a])
            n_b = len(groups[label_b])
            variance = (n_total * (n_total + 1.0) / 12.0) * tie_correction * ((1.0 / n_a) + (1.0 / n_b))
            z_value = 0.0 if variance <= 0 else (mean_ranks[label_a] - mean_ranks[label_b]) / math.sqrt(variance)
            p_value = float(2.0 * (1.0 - stats.norm.cdf(abs(z_value))))
            rows.append({"group_a": label_a, "group_b": label_b, "stat": float(z_value), "p_raw": p_value})
    if rows:
        adjusted = bh_adjust([row["p_raw"] for row in rows])
        for row, adjusted_p in zip(rows, adjusted):
            row["p_bh"] = float(adjusted_p)
    return rows


def auc_per_well(df: pd.DataFrame, metric: str, method_value: str) -> pd.DataFrame:
    work = df.copy()
    if "method" in work.columns:
        work = work[work["method"].fillna("") == method_value].copy()
    work[metric] = pd.to_numeric(work[metric], errors="coerce")
    work["div"] = pd.to_numeric(work["div"], errors="coerce")
    work = work.dropna(subset=["well", "group", metric, "div"])

    rows: List[Dict[str, object]] = []
    for (well, group), subset in work.groupby(["well", "group"]):
        subset = subset.sort_values("div")
        x_values = subset["div"].to_numpy(dtype=float)
        y_values = subset[metric].to_numpy(dtype=float)
        auc_value = float(np.trapezoid(y_values, x_values)) if len(subset) >= 2 else float(y_values[0])
        rows.append({"well": well, "group": group, "auc": auc_value})
    return pd.DataFrame(rows)


def main() -> None:
    args = parse_args()
    metrics_df = pd.read_csv(args.metrics_csv)
    groups_df = pd.read_csv(args.groups_csv, dtype=str, keep_default_na=False)
    if not {"well", "group"}.issubset(groups_df.columns):
        raise ValueError("groups CSV must contain columns: well, group")

    metrics_df["well"] = metrics_df["well"].astype(str).str.upper()
    groups_df["well"] = groups_df["well"].astype(str).str.upper()
    groups_df["group"] = groups_df["group"].astype(str).str.strip()
    if "group" in metrics_df.columns:
        metrics_df["group"] = metrics_df["group"].where(metrics_df["group"].notna(), "")
        metrics_df["group"] = metrics_df["group"].astype(str).str.strip()
        merged = metrics_df.copy()
        missing_group = merged["group"] == ""
        merged.loc[missing_group, "group"] = merged.loc[missing_group, "well"].map(groups_df.set_index("well")["group"])
    else:
        merged = metrics_df.merge(groups_df[["well", "group"]], on="well", how="left")
    if merged["group"].isna().all():
        raise ValueError("No wells in metrics CSV matched the provided groups CSV.")

    id_cols = parse_cols(args.id_cols)
    default_exclude = set(id_cols + ["group", "qc_reason"])
    if args.metric_cols:
        metric_cols = parse_cols(args.metric_cols)
    else:
        metric_cols = []
        for column in merged.columns:
            if column in default_exclude:
                continue
            numeric = pd.to_numeric(merged[column], errors="coerce")
            if numeric.notna().any():
                metric_cols.append(column)

    per_div_rows: List[Dict[str, object]] = []
    trajectory_rows: List[Dict[str, object]] = []
    method_values = sorted(merged["method"].dropna().astype(str).unique().tolist()) if "method" in merged.columns else [""]

    merged["div"] = pd.to_numeric(merged["div"], errors="coerce")

    for method_value in method_values:
        method_df = merged if "method" not in merged.columns else merged[merged["method"].fillna("") == method_value].copy()
        if method_df.empty:
            continue

        for metric in metric_cols:
            method_df[metric] = pd.to_numeric(method_df[metric], errors="coerce")
            for div_value, div_df in method_df.dropna(subset=["div"]).groupby("div"):
                div_df = div_df.dropna(subset=["group", metric])
                if div_df.empty:
                    continue
                groups = {
                    group_name: subset[metric].to_numpy(dtype=float)
                    for group_name, subset in div_df.groupby("group")
                    if subset[metric].notna().any()
                }
                if len(groups) < 2:
                    continue
                n_per_group = {group_name: int(len(values)) for group_name, values in groups.items()}
                median_per_group = {group_name: float(np.median(values)) for group_name, values in groups.items()}
                base_row = {
                    "analysis_scope": "cell_test",
                    "metric": metric,
                    "div": int(div_value),
                    "method": method_value,
                    "n_per_group": json.dumps(n_per_group),
                    "median_per_group": json.dumps(median_per_group),
                }

                if len(groups) == 2:
                    labels = sorted(groups.keys())
                    stat_value, p_value = stats.mannwhitneyu(groups[labels[0]], groups[labels[1]], alternative="two-sided")
                    effect_value = cliffs_delta(groups[labels[0]], groups[labels[1]])
                    per_div_rows.append(
                        {
                            **base_row,
                            "test_name": "mannwhitneyu",
                            "group_a": labels[0],
                            "group_b": labels[1],
                            "stat": float(stat_value),
                            "p_raw": float(p_value),
                            "p_bh": float("nan"),
                            "effect_size": effect_value,
                            "effect_size_label": cliffs_label(effect_value),
                        }
                    )
                else:
                    stat_value, p_value = stats.kruskal(*groups.values())
                    effect_value = epsilon_squared(float(stat_value), sum(len(values) for values in groups.values()), len(groups))
                    per_div_rows.append(
                        {
                            **base_row,
                            "test_name": "kruskal",
                            "group_a": "ALL",
                            "group_b": "ALL",
                            "stat": float(stat_value),
                            "p_raw": float(p_value),
                            "p_bh": float("nan"),
                            "effect_size": effect_value,
                            "effect_size_label": epsilon_label(effect_value),
                        }
                    )
                    for posthoc in dunn_posthoc(groups):
                        per_div_rows.append(
                            {
                                **base_row,
                                "analysis_scope": "posthoc",
                                "test_name": "dunn",
                                "group_a": posthoc["group_a"],
                                "group_b": posthoc["group_b"],
                                "stat": posthoc["stat"],
                                "p_raw": posthoc["p_raw"],
                                "p_bh": posthoc["p_bh"],
                                "effect_size": effect_value,
                                "effect_size_label": epsilon_label(effect_value),
                            }
                        )

            auc_df = auc_per_well(method_df, metric, method_value)
            if auc_df.empty or auc_df["group"].nunique() < 2:
                continue

            auc_groups = {group_name: subset["auc"].to_numpy(dtype=float) for group_name, subset in auc_df.groupby("group")}
            if len(auc_groups) == 2:
                labels = sorted(auc_groups.keys())
                auc_stat, auc_p = stats.mannwhitneyu(auc_groups[labels[0]], auc_groups[labels[1]], alternative="two-sided")
                auc_effect = cliffs_delta(auc_groups[labels[0]], auc_groups[labels[1]])
                auc_effect_label = cliffs_label(auc_effect)
                auc_test_name = "mannwhitneyu_auc"
            else:
                auc_stat, auc_p = stats.kruskal(*auc_groups.values())
                auc_effect = epsilon_squared(float(auc_stat), sum(len(values) for values in auc_groups.values()), len(auc_groups))
                auc_effect_label = epsilon_label(auc_effect)
                auc_test_name = "kruskal_auc"

            for group_name, group_div_df in method_df.dropna(subset=[metric, "div", "group"]).groupby(["group", "div"]):
                group_label, div_value = group_name
                values = group_div_df[metric].to_numpy(dtype=float)
                mean_value = float(np.mean(values))
                if len(values) > 1:
                    ci_half = float(1.96 * np.std(values, ddof=1) / math.sqrt(len(values)))
                else:
                    ci_half = float("nan")
                trajectory_rows.append(
                    {
                        "metric": metric,
                        "method": method_value,
                        "group": group_label,
                        "div": int(div_value),
                        "n_wells": int(len(values)),
                        "group_mean": mean_value,
                        "ci95_low": mean_value - ci_half if math.isfinite(ci_half) else float("nan"),
                        "ci95_high": mean_value + ci_half if math.isfinite(ci_half) else float("nan"),
                        "auc_test_name": auc_test_name,
                        "auc_stat": float(auc_stat),
                        "auc_p_raw": float(auc_p),
                        "auc_p_bh": float("nan"),
                        "auc_effect_size": float(auc_effect),
                        "auc_effect_size_label": auc_effect_label,
                    }
                )

    per_div_df = pd.DataFrame(per_div_rows)
    if not per_div_df.empty:
        mask = per_div_df["analysis_scope"] == "cell_test"
        for key, idx in per_div_df[mask].groupby(["method", "div"]).groups.items():
            adjusted = bh_adjust(per_div_df.loc[list(idx), "p_raw"].astype(float).tolist())
            per_div_df.loc[list(idx), "p_bh"] = adjusted

    trajectory_df = pd.DataFrame(trajectory_rows)
    if not trajectory_df.empty:
        unique_tests = trajectory_df[["metric", "method", "auc_p_raw"]].drop_duplicates()
        for method_value, subset in unique_tests.groupby("method"):
            adjusted = bh_adjust(subset["auc_p_raw"].astype(float).tolist())
            mapping = {(row.metric, row.method): adjusted[idx] for idx, row in enumerate(subset.itertuples())}
            trajectory_df["auc_p_bh"] = trajectory_df.apply(
                lambda row: mapping.get((row["metric"], row["method"]), float("nan")),
                axis=1,
            )

    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    pairwise_path = output_dir / f"{args.prefix}_group_pairwise_stats.csv"
    trajectory_path = output_dir / f"{args.prefix}_group_trajectory_summary.csv"
    metadata_path = output_dir / f"{args.prefix}_group_stats_metadata.json"

    per_div_df.to_csv(pairwise_path, index=False)
    trajectory_df.to_csv(trajectory_path, index=False)
    metadata = {
        "metrics_csv": str(Path(args.metrics_csv).resolve()),
        "groups_csv": str(Path(args.groups_csv).resolve()),
        "metric_cols": metric_cols,
        "id_cols": id_cols,
        "rows_written": {
            "pairwise": int(len(per_div_df)),
            "trajectory": int(len(trajectory_df)),
        },
    }
    metadata_path.write_text(json.dumps(metadata, indent=2), encoding="utf-8")

    print(f"Wrote: {pairwise_path}")
    print(f"Wrote: {trajectory_path}")
    print(f"Wrote: {metadata_path}")


if __name__ == "__main__":
    main()
