#!/usr/bin/env python3
"""Aggregate BCT network metrics across recordings into longitudinal tables."""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import List

import pandas as pd

from axion_layouts import extract_div_number, well_sort_key


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Aggregate BCT network metrics across recordings")
    parser.add_argument("--input-dir", required=True, help="Directory containing *_graph_metrics.csv and *_node_metrics.csv")
    parser.add_argument("--output-dir", required=True, help="Directory for aggregated outputs")
    parser.add_argument("--prefix", default="network", help="Output prefix")
    parser.add_argument(
        "--exclude-pattern",
        action="append",
        default=[],
        help="Optional substring to exclude from discovered input paths; may be repeated",
    )
    return parser.parse_args()


def gather_metric_files(input_dir: Path, suffix: str, exclude_patterns: List[str]) -> List[Path]:
    files = []
    for path in sorted(input_dir.rglob(f"*{suffix}")):
        raw_path = str(path)
        if "_longitudinal" in path.name:
            continue
        if any(pattern and pattern in raw_path for pattern in exclude_patterns):
            continue
        files.append(path)
    if not files:
        raise ValueError(f"No files found matching *{suffix} in {input_dir}")
    return files


def load_metric_table(paths: List[Path]) -> pd.DataFrame:
    frames = [pd.read_csv(path, dtype=str, keep_default_na=False) for path in paths]
    df = pd.concat(frames, ignore_index=True)
    if df.empty:
        raise ValueError("Metric inputs are empty.")
    for column in ("recording_id", "well", "method", "div"):
        if column in df.columns:
            df[column] = df[column].astype(str).str.strip()
    if "well" in df.columns:
        df["well"] = df["well"].str.upper()
    return df


def annotate_longitudinal_order(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    if "div" not in out.columns:
        out["div"] = ""
    out["div"] = out["div"].fillna("").astype(str).str.strip()
    div_numeric = pd.to_numeric(out["div"], errors="coerce")
    missing_div = div_numeric.isna()
    if "recording_id" in out.columns:
        inferred = out.loc[missing_div, "recording_id"].map(lambda value: extract_div_number(value))
        div_numeric.loc[missing_div] = pd.to_numeric(inferred, errors="coerce")
    out["div_numeric"] = div_numeric

    sort_keys = out["well"].map(well_sort_key) if "well" in out.columns else pd.Series([(999, 999, "")] * len(out))
    sort_frame = pd.DataFrame(sort_keys.tolist(), columns=["_well_row", "_well_col", "_well_label"], index=out.index)
    out = pd.concat([out, sort_frame], axis=1)

    sort_columns = ["method", "_well_row", "_well_col"]
    if out["div_numeric"].notna().any():
        sort_columns.append("div_numeric")
    sort_columns.append("recording_id")
    out = out.sort_values(sort_columns).reset_index(drop=True)
    out["recording_order"] = out.groupby(["method", "well"]).cumcount() + 1
    return out.drop(columns=["_well_row", "_well_col", "_well_label"], errors="ignore")


def main() -> None:
    args = parse_args()
    input_dir = Path(args.input_dir).resolve()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    graph_files = gather_metric_files(input_dir, "_graph_metrics.csv", list(args.exclude_pattern))
    node_files = gather_metric_files(input_dir, "_node_metrics.csv", list(args.exclude_pattern))

    graph_df = annotate_longitudinal_order(load_metric_table(graph_files))
    node_df = annotate_longitudinal_order(load_metric_table(node_files))

    graph_path = output_dir / f"{args.prefix}_graph_metrics_longitudinal.csv"
    node_path = output_dir / f"{args.prefix}_node_metrics_longitudinal.csv"
    graph_df.to_csv(graph_path, index=False)
    node_df.to_csv(node_path, index=False)

    print(f"Wrote: {graph_path}")
    print(f"Wrote: {node_path}")


if __name__ == "__main__":
    main()
