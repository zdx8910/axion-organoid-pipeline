#!/usr/bin/env python3
"""Build longitudinal network-metric inputs for J-M raincloud panels."""

from __future__ import annotations

import argparse
import math
from pathlib import Path
from typing import Dict, Iterable, List, Tuple

import numpy as np
import pandas as pd

from axion_layouts import extract_div_number, well_sort_key


KEY_COLUMNS = ["recording_id", "div", "well", "method"]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Build network-raincloud longitudinal metrics from graph, node, and connectivity tables")
    parser.add_argument("--graph-metrics", required=True, help="Longitudinal graph metrics CSV")
    parser.add_argument("--node-metrics", required=True, help="Longitudinal node metrics CSV")
    parser.add_argument("--connectivity", required=True, help="Merged connectivity_all CSV")
    parser.add_argument("--output-csv", required=True, help="Output longitudinal CSV")
    parser.add_argument("--top-fraction", type=float, default=0.10, help="Top fraction to average (default: 0.10)")
    parser.add_argument("--min-edges-for-top", type=int, default=10, help="Minimum kept edges required for top-edge mean")
    parser.add_argument("--min-nodes-for-top", type=int, default=10, help="Minimum nodes required for top-participation mean")
    parser.add_argument("--skip-existing", action="store_true", help="Skip work when the output CSV already exists")
    return parser.parse_args()


def normalize_method(series: pd.Series) -> pd.Series:
    return series.fillna("").astype(str).str.strip()


def normalize_keys(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    for column in KEY_COLUMNS:
        if column not in out.columns:
            out[column] = ""
    out["recording_id"] = out["recording_id"].fillna("").astype(str).str.strip()
    out["div"] = out["div"].fillna("").astype(str).str.strip()
    out["well"] = out["well"].fillna("").astype(str).str.strip().str.upper()
    out["method"] = normalize_method(out["method"])
    return out


def parse_div_numeric_from_row(row: pd.Series) -> float:
    for column in ("div_numeric", "div"):
        if column in row.index:
            value = pd.to_numeric(pd.Series([row[column]]), errors="coerce").iloc[0]
            if pd.notna(value):
                return float(value)
    inferred = extract_div_number(row.get("recording_id", ""))
    return float("nan") if inferred is None else float(inferred)


def kept_mask(df: pd.DataFrame) -> pd.Series:
    if "kept" not in df.columns:
        return pd.Series(True, index=df.index)
    raw = df["kept"].fillna("").astype(str).str.strip().str.lower()
    false_tokens = {"0", "false", "no", "n"}
    return ~raw.isin(false_tokens)


def top_fraction_mean(values: np.ndarray, fraction: float) -> float:
    if values.size == 0:
        return float("nan")
    top_n = max(1, int(math.ceil(values.size * fraction)))
    sorted_values = np.sort(values)[::-1]
    return float(np.mean(sorted_values[:top_n]))


def append_qc_reason(existing: Iterable[str], *reasons: str) -> str:
    ordered: List[str] = []
    for reason in list(existing) + list(reasons):
        text = "" if reason is None else str(reason).strip()
        if not text or text.lower() == "nan":
            continue
        if text not in ordered:
            ordered.append(text)
    return ";".join(ordered)


def summarize_node_metrics(df: pd.DataFrame, top_fraction: float, min_nodes: int) -> Dict[Tuple[str, str, str, str], Dict[str, object]]:
    if df.empty:
        return {}
    out: Dict[Tuple[str, str, str, str], Dict[str, object]] = {}
    df = normalize_keys(df)
    df["_participation"] = pd.to_numeric(df.get("participation_coef_norm"), errors="coerce")
    grouped = df.groupby(KEY_COLUMNS, dropna=False, sort=False)
    for key, group in grouped:
        values = group["_participation"].dropna().to_numpy(dtype=float)
        reason = ""
        mean_value = float("nan")
        if values.size < int(min_nodes):
            reason = "few_nodes"
        else:
            mean_value = top_fraction_mean(values, top_fraction)
        out[key] = {
            "mean_top10_participation": mean_value,
            "n_nodes": int(values.size),
            "qc_reason": reason,
            "div_numeric": parse_div_numeric_from_row(group.iloc[0]),
            "recording_order": group.iloc[0].get("recording_order", np.nan),
            "div": group.iloc[0].get("div", ""),
        }
    return out


def summarize_connectivity(df: pd.DataFrame, top_fraction: float, min_edges: int) -> Dict[Tuple[str, str, str, str], Dict[str, object]]:
    if df.empty:
        return {}
    out: Dict[Tuple[str, str, str, str], Dict[str, object]] = {}
    df = normalize_keys(df)
    df = df[kept_mask(df)].copy()
    df["_weight"] = pd.to_numeric(df.get("weight"), errors="coerce")
    df = df[df["_weight"].notna()].copy()
    grouped = df.groupby(KEY_COLUMNS, dropna=False, sort=False)
    for key, group in grouped:
        values = group["_weight"].to_numpy(dtype=float)
        reason = ""
        mean_value = float("nan")
        if values.size < int(min_edges):
            reason = "few_edges"
        else:
            mean_value = top_fraction_mean(values, top_fraction)
        out[key] = {
            "mean_top10_edge_weight": mean_value,
            "n_edges": int(values.size),
            "qc_reason": reason,
            "div_numeric": parse_div_numeric_from_row(group.iloc[0]),
            "div": group.iloc[0].get("div", ""),
        }
    return out


def sort_key(row: pd.Series) -> Tuple[float, Tuple[int, int, str], str, str]:
    div_numeric = pd.to_numeric(pd.Series([row.get("div_numeric")]), errors="coerce").iloc[0]
    div_part = float(div_numeric) if pd.notna(div_numeric) else float("inf")
    return (
        div_part,
        well_sort_key(str(row.get("well", ""))),
        str(row.get("recording_id", "")),
        str(row.get("method", "")),
    )


def derive_div_text(value: object, div_numeric: float, recording_id: str) -> str:
    numeric = pd.to_numeric(pd.Series([value]), errors="coerce").iloc[0]
    if pd.notna(numeric):
        return str(int(numeric))
    if pd.notna(div_numeric):
        return str(int(div_numeric))
    inferred = extract_div_number(recording_id)
    return "" if inferred is None else str(int(inferred))


def main() -> None:
    args = parse_args()
    output_path = Path(args.output_csv).resolve()
    if args.skip_existing and output_path.exists():
        print(f"Skipping existing output: {output_path}")
        return

    graph_df = normalize_keys(pd.read_csv(args.graph_metrics))
    node_df = normalize_keys(pd.read_csv(args.node_metrics))
    connectivity_df = normalize_keys(pd.read_csv(args.connectivity))

    graph_keep = [column for column in ("recording_id", "div", "well", "method", "density", "n_modules", "div_numeric", "recording_order", "qc_reason") if column in graph_df.columns]
    graph_df = graph_df[graph_keep].copy()
    if "density" in graph_df.columns:
        graph_df["network_density"] = pd.to_numeric(graph_df["density"], errors="coerce")
    else:
        graph_df["network_density"] = float("nan")
    if "n_modules" in graph_df.columns:
        graph_df["n_modules"] = pd.to_numeric(graph_df["n_modules"], errors="coerce")
    else:
        graph_df["n_modules"] = float("nan")

    node_summary = summarize_node_metrics(node_df, float(args.top_fraction), int(args.min_nodes_for_top))
    connectivity_summary = summarize_connectivity(connectivity_df, float(args.top_fraction), int(args.min_edges_for_top))

    graph_records: Dict[Tuple[str, str, str, str], Dict[str, object]] = {}
    for row in graph_df.to_dict(orient="records"):
        key = (str(row.get("recording_id", "")), str(row.get("div", "")), str(row.get("well", "")), str(row.get("method", "")))
        graph_records[key] = row

    all_keys = set(graph_records) | set(node_summary) | set(connectivity_summary)
    rows: List[Dict[str, object]] = []
    for key in sorted(all_keys, key=lambda item: (extract_div_number(item[1], item[0]) or 10**9, well_sort_key(item[2]), item[0], item[3])):
        recording_id, div, well, method = key
        graph_row = graph_records.get(key)
        node_row = node_summary.get(key)
        connectivity_row = connectivity_summary.get(key)
        reasons: List[str] = []

        if graph_row is None:
            reasons.append("missing_graph_metrics")
        if node_row is None:
            reasons.append("missing_node_metrics")
        if connectivity_row is None:
            reasons.append("missing_connectivity")

        div_numeric = float("nan")
        recording_order = np.nan
        if graph_row is not None:
            div_numeric = pd.to_numeric(pd.Series([graph_row.get("div_numeric")]), errors="coerce").iloc[0]
            recording_order = graph_row.get("recording_order", np.nan)
        if pd.isna(div_numeric) and node_row is not None:
            div_numeric = pd.to_numeric(pd.Series([node_row.get("div_numeric")]), errors="coerce").iloc[0]
        if pd.isna(div_numeric) and connectivity_row is not None:
            div_numeric = pd.to_numeric(pd.Series([connectivity_row.get("div_numeric")]), errors="coerce").iloc[0]
        if pd.isna(div_numeric):
            inferred_div = extract_div_number(div, recording_id)
            div_numeric = float("nan") if inferred_div is None else float(inferred_div)
        div = derive_div_text(div, div_numeric, recording_id)

        if graph_row is not None and graph_row.get("qc_reason"):
            reasons.append(str(graph_row.get("qc_reason")))
        if node_row is not None and node_row.get("qc_reason"):
            reasons.append(str(node_row.get("qc_reason")))
        if connectivity_row is not None and connectivity_row.get("qc_reason"):
            reasons.append(str(connectivity_row.get("qc_reason")))

        rows.append(
            {
                "recording_id": recording_id,
                "div": div,
                "div_numeric": div_numeric,
                "well": well,
                "method": method,
                "recording_order": recording_order,
                "network_density": float("nan") if graph_row is None else graph_row.get("network_density", float("nan")),
                "n_modules": float("nan") if graph_row is None else graph_row.get("n_modules", float("nan")),
                "mean_top10_edge_weight": float("nan") if connectivity_row is None else connectivity_row["mean_top10_edge_weight"],
                "mean_top10_participation": float("nan") if node_row is None else node_row["mean_top10_participation"],
                "n_edges": 0 if connectivity_row is None else int(connectivity_row["n_edges"]),
                "n_nodes": 0 if node_row is None else int(node_row["n_nodes"]),
                "qc_reason": append_qc_reason([], *reasons),
            }
        )

    out_df = pd.DataFrame(rows)
    if not out_df.empty:
        out_df["_sort_key"] = out_df.apply(sort_key, axis=1)
        out_df = out_df.sort_values("_sort_key").drop(columns="_sort_key").reset_index(drop=True)
        out_df = out_df[
            [
                "recording_id",
                "div",
                "div_numeric",
                "well",
                "method",
                "recording_order",
                "network_density",
                "n_modules",
                "mean_top10_edge_weight",
                "mean_top10_participation",
                "n_edges",
                "n_nodes",
                "qc_reason",
            ]
        ]
    output_path.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(output_path, index=False)
    print(f"Wrote: {output_path}")
    print(f"Rows written: {len(out_df)}")


if __name__ == "__main__":
    main()
