#!/usr/bin/env python3
"""Build a wide per-well feature matrix for group comparisons and classification."""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd

from axion_layouts import extract_div_number


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Build a per-well feature matrix from longitudinal MEA summaries")
    parser.add_argument("--well-summary", required=True, help="Longitudinal well-summary CSV")
    parser.add_argument("--burst-summary", help="Optional burst-summary CSV")
    parser.add_argument("--graph-metrics", help="Optional graph-metrics longitudinal CSV")
    parser.add_argument("--node-metrics", help="Optional node-metrics longitudinal CSV")
    parser.add_argument("--groups-csv", required=True, help="CSV with columns well,group")
    parser.add_argument("--output-csv", required=True, help="Output wide feature CSV")
    parser.add_argument("--top-n", type=int, default=3, help="Top-N node values to average when node metrics are provided")
    return parser.parse_args()


KEY_COLUMNS = ["well", "div"]


def load_csv(path: str) -> pd.DataFrame:
    df = pd.read_csv(path)
    if "well" in df.columns:
        df["well"] = df["well"].astype(str).str.upper()
    if "div" not in df.columns:
        if "recording_id" in df.columns:
            df["div"] = df["recording_id"].map(lambda value: extract_div_number(value))
        else:
            df["div"] = np.nan
    df["div"] = pd.to_numeric(df["div"], errors="coerce")
    return df


def aggregate_base(df: pd.DataFrame, prefix: str) -> pd.DataFrame:
    work = df.copy()
    numeric_columns: List[str] = []
    for column in work.columns:
        if column in {"well", "div", "recording_id", "method", "qc_reason", "group"}:
            continue
        numeric = pd.to_numeric(work[column], errors="coerce")
        if numeric.notna().any():
            work[column] = numeric
            numeric_columns.append(column)
    for column in numeric_columns:
        work[column] = pd.to_numeric(work[column], errors="coerce")

    agg_dict = {column: "mean" for column in numeric_columns}
    if "recording_id" in work.columns:
        agg_dict["recording_id"] = "first"
    if "qc_reason" in work.columns:
        agg_dict["qc_reason"] = "first"

    out = work.groupby(KEY_COLUMNS, dropna=False, as_index=False).agg(agg_dict)
    rename_map = {column: f"{prefix}__{column}" for column in numeric_columns}
    if "recording_id" in out.columns:
        rename_map["recording_id"] = f"{prefix}__recording_id"
    if "qc_reason" in out.columns:
        rename_map["qc_reason"] = f"{prefix}__qc_reason"
    return out.rename(columns=rename_map)


def aggregate_graph_metrics(df: pd.DataFrame) -> pd.DataFrame:
    work = df.copy()
    if "method" not in work.columns:
        return aggregate_base(work, "graph")

    numeric_columns: List[str] = []
    for column in work.columns:
        if column in {"well", "div", "recording_id", "method", "qc_reason", "electrodes_json", "affiliation_vector_json"}:
            continue
        numeric = pd.to_numeric(work[column], errors="coerce")
        if numeric.notna().any():
            work[column] = numeric
            numeric_columns.append(column)

    grouped = work.groupby(KEY_COLUMNS + ["method"], dropna=False)[numeric_columns].mean().reset_index()
    pivot = grouped.pivot_table(index=KEY_COLUMNS, columns="method", values=numeric_columns)
    pivot.columns = [f"graph__{method}__{metric}" for metric, method in pivot.columns]
    return pivot.reset_index()


def aggregate_node_metrics(df: pd.DataFrame, top_n: int) -> pd.DataFrame:
    work = df.copy()
    if "method" not in work.columns:
        work["method"] = "default"
    numeric_columns: List[str] = []
    for column in work.columns:
        if column in {"well", "div", "recording_id", "method", "electrode", "cartography_role", "qc_reason"}:
            continue
        numeric = pd.to_numeric(work[column], errors="coerce")
        if numeric.notna().any():
            work[column] = numeric
            numeric_columns.append(column)

    rows: List[Dict[str, object]] = []
    for (well, div, method), group in work.groupby(["well", "div", "method"], dropna=False):
        row: Dict[str, object] = {"well": well, "div": div, "method": method}
        for column in numeric_columns:
            values = pd.to_numeric(group[column], errors="coerce").dropna().sort_values(ascending=False)
            if values.empty:
                row[f"node__{method}__{column}_top{top_n}_mean"] = np.nan
                row[f"node__{method}__{column}_p90"] = np.nan
                continue
            row[f"node__{method}__{column}_top{top_n}_mean"] = float(values.head(max(1, int(top_n))).mean())
            row[f"node__{method}__{column}_p90"] = float(np.nanpercentile(values.to_numpy(dtype=float), 90))
        rows.append(row)

    out = pd.DataFrame(rows)
    if out.empty:
        return pd.DataFrame(columns=KEY_COLUMNS)
    return out.drop(columns=["method"]).groupby(KEY_COLUMNS, dropna=False, as_index=False).mean(numeric_only=True)


def main() -> None:
    args = parse_args()
    well_df = aggregate_base(load_csv(args.well_summary), "well")
    merged = well_df.copy()

    if args.burst_summary:
        burst_df = aggregate_base(load_csv(args.burst_summary), "burst")
        merged = merged.merge(burst_df, on=KEY_COLUMNS, how="left")

    if args.graph_metrics:
        graph_df = aggregate_graph_metrics(load_csv(args.graph_metrics))
        merged = merged.merge(graph_df, on=KEY_COLUMNS, how="left")

    if args.node_metrics:
        node_df = aggregate_node_metrics(load_csv(args.node_metrics), int(args.top_n))
        merged = merged.merge(node_df, on=KEY_COLUMNS, how="left")

    groups_df = pd.read_csv(args.groups_csv, dtype=str, keep_default_na=False)
    if not {"well", "group"}.issubset(groups_df.columns):
        raise ValueError("groups CSV must contain columns: well, group")
    groups_df["well"] = groups_df["well"].astype(str).str.upper()
    groups_df["group"] = groups_df["group"].astype(str).str.strip()

    merged["well"] = merged["well"].astype(str).str.upper()
    merged["div"] = pd.to_numeric(merged["div"], errors="coerce")
    out = merged.merge(groups_df[["well", "group"]], on="well", how="left")

    output_path = Path(args.output_csv).resolve()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(output_path, index=False)
    print(f"Wrote: {output_path}")
    print(f"Rows written: {len(out)}")
    print(f"Columns written: {len(out.columns)}")


if __name__ == "__main__":
    main()
