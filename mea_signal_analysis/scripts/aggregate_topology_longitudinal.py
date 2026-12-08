#!/usr/bin/env python3
"""Aggregate topology metrics into a longitudinal, plotting-friendly table."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Aggregate topology metrics across recordings")
    parser.add_argument("--input-csv", required=True, help="Topology metrics CSV")
    parser.add_argument("--output-dir", required=True, help="Directory for aggregated outputs")
    parser.add_argument("--prefix", default="topology", help="Output prefix")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    input_path = Path(args.input_csv).resolve()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(input_path)
    if df.empty:
        raise ValueError("Topology CSV is empty.")

    if "div" in df.columns:
        df["div_numeric"] = pd.to_numeric(df["div"], errors="coerce")
    else:
        df["div_numeric"] = pd.NA

    sort_cols = ["method", "well"]
    if df["div_numeric"].notna().any():
        sort_cols.append("div_numeric")
    sort_cols.append("recording_id")
    df = df.sort_values(sort_cols).reset_index(drop=True)
    df["recording_order"] = df.groupby(["method", "well"]).cumcount() + 1

    long_csv = output_dir / f"{args.prefix}_topology_longitudinal.csv"
    df.to_csv(long_csv, index=False)

    class_probability_columns = [column for column in df.columns if column.startswith("class_probability_")]
    class_rows = []
    for _, row in df.iterrows():
        for column in class_probability_columns:
            class_name = column.replace("class_probability_", "", 1)
            class_rows.append(
                {
                    "recording_id": row.get("recording_id"),
                    "div": row.get("div"),
                    "well": row.get("well"),
                    "method": row.get("method"),
                    "primary_class": row.get("network_structure_class"),
                    "class_name": class_name,
                    "class_probability": row.get(column),
                    "is_primary_class": "yes" if row.get("network_structure_class") == class_name else "no",
                }
            )

    class_scores_df = pd.DataFrame(
        class_rows,
        columns=[
            "recording_id",
            "div",
            "well",
            "method",
            "primary_class",
            "class_name",
            "class_probability",
            "is_primary_class",
        ],
    )
    class_scores_csv = output_dir / f"{args.prefix}_class_scores_longitudinal.csv"
    class_scores_df.to_csv(class_scores_csv, index=False)

    hub_rows = []
    for _, row in df.iterrows():
        hubs = json.loads(row.get("top_hub_electrodes_json", "[]") or "[]")
        for rank, hub in enumerate(hubs, start=1):
            hub_rows.append(
                {
                    "recording_id": row.get("recording_id"),
                    "div": row.get("div"),
                    "well": row.get("well"),
                    "method": row.get("method"),
                    "rank": rank,
                    "electrode": hub.get("electrode"),
                    "strength": hub.get("strength"),
                    "degree": hub.get("degree"),
                }
            )

    hubs_df = pd.DataFrame(
        hub_rows,
        columns=["recording_id", "div", "well", "method", "rank", "electrode", "strength", "degree"],
    )
    hub_csv = output_dir / f"{args.prefix}_hub_longitudinal.csv"
    hubs_df.to_csv(hub_csv, index=False)

    print(f"Wrote: {long_csv}")
    print(f"Wrote: {class_scores_csv}")
    print(f"Wrote: {hub_csv}")


if __name__ == "__main__":
    main()
