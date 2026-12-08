#!/usr/bin/env python3
"""Summarize per-well topology classes into network-level classifications."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Dict, List

import pandas as pd

from compute_topology_from_connectivity import CLASS_LABELS


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Classify recording/DIV/method networks from topology network_structure_class outputs"
    )
    parser.add_argument("--topology-csv", required=True, help="CSV from compute_topology_from_connectivity.py")
    parser.add_argument("--output-dir", required=True, help="Directory for network classification outputs")
    parser.add_argument("--prefix", default="network", help="Output prefix")
    parser.add_argument(
        "--group-cols",
        default="recording_id,div,method",
        help="Comma-separated columns defining one network summary group",
    )
    parser.add_argument(
        "--class-column",
        default="network_structure_class",
        help="Column containing per-well topology class labels",
    )
    parser.add_argument(
        "--min-dominant-fraction",
        type=float,
        default=0.5,
        help="Minimum row fraction required to mark a class as dominant",
    )
    parser.add_argument(
        "--min-confidence",
        type=float,
        default=0.4,
        help="Minimum mean class probability required for a high-confidence dominant call",
    )
    return parser.parse_args()


def probability_columns(df: pd.DataFrame) -> Dict[str, str]:
    columns: Dict[str, str] = {}
    for label in CLASS_LABELS:
        column = f"class_probability_{label}"
        if column in df.columns:
            columns[label] = column
    return columns


def normalize_group_cols(raw: str, df: pd.DataFrame) -> List[str]:
    requested = [token.strip() for token in raw.split(",") if token.strip()]
    present = [column for column in requested if column in df.columns]
    if not present:
        raise ValueError(f"None of the requested group columns are present: {requested}")
    return present


def infer_class_from_probabilities(df: pd.DataFrame, prob_cols: Dict[str, str]) -> pd.Series:
    if not prob_cols:
        return pd.Series(["mixed"] * len(df), index=df.index)
    numeric = df[[prob_cols[label] for label in prob_cols]].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    labels = list(prob_cols.keys())
    winners = numeric.to_numpy().argmax(axis=1)
    return pd.Series([labels[int(index)] for index in winners], index=df.index)


def classify_summary(dominant_fraction: float, dominant_probability: float, args: argparse.Namespace) -> str:
    if dominant_fraction >= float(args.min_dominant_fraction) and dominant_probability >= float(args.min_confidence):
        return "dominant"
    if dominant_fraction >= float(args.min_dominant_fraction):
        return "dominant_low_confidence"
    return "heterogeneous"


def main() -> None:
    args = parse_args()
    input_path = Path(args.topology_csv).resolve()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(input_path)
    if df.empty:
        raise ValueError("Topology CSV is empty.")

    prob_cols = probability_columns(df)
    class_column = str(args.class_column)
    if class_column not in df.columns:
        df[class_column] = infer_class_from_probabilities(df, prob_cols)

    group_cols = normalize_group_cols(str(args.group_cols), df)
    for column in group_cols:
        df[column] = df[column].astype(str).fillna("")
    df[class_column] = df[class_column].astype(str).str.strip().replace("", "mixed")

    rows: List[Dict[str, object]] = []
    groupby_key = group_cols[0] if len(group_cols) == 1 else group_cols
    for key, group in df.groupby(groupby_key, dropna=False, sort=True):
        if not isinstance(key, tuple):
            key = (key,)
        row: Dict[str, object] = {column: value for column, value in zip(group_cols, key)}
        n_networks = int(len(group))
        counts = group[class_column].value_counts()
        fractions = {label: float(counts.get(label, 0) / n_networks) for label in CLASS_LABELS}

        mean_probs: Dict[str, float] = {}
        for label in CLASS_LABELS:
            column = prob_cols.get(label)
            if column is None:
                mean_probs[label] = fractions[label]
            else:
                mean_probs[label] = float(pd.to_numeric(group[column], errors="coerce").fillna(0.0).mean())

        dominant_label = max(CLASS_LABELS, key=lambda label: (mean_probs[label], fractions[label], label))
        dominant_fraction = fractions[dominant_label]
        dominant_probability = mean_probs[dominant_label]
        classification = classify_summary(dominant_fraction, dominant_probability, args)

        row.update(
            {
                "n_well_networks": n_networks,
                "network_structure_class": dominant_label,
                "network_classification": classification,
                "dominant_class_fraction": dominant_fraction,
                "dominant_class_mean_probability": dominant_probability,
            }
        )
        for label in CLASS_LABELS:
            row[f"fraction_{label}"] = fractions[label]
            row[f"mean_probability_{label}"] = mean_probs[label]
        rows.append(row)

    output_csv = output_dir / f"{args.prefix}_network_classification.csv"
    output_json = output_dir / f"{args.prefix}_network_classification_summary.json"
    out_df = pd.DataFrame(rows)
    out_df.to_csv(output_csv, index=False)

    metadata = {
        "topology_csv": str(input_path),
        "group_cols": group_cols,
        "class_column": class_column,
        "probability_columns": prob_cols,
        "min_dominant_fraction": float(args.min_dominant_fraction),
        "min_confidence": float(args.min_confidence),
        "n_groups": int(len(out_df)),
        "class_labels": CLASS_LABELS,
    }
    output_json.write_text(json.dumps(metadata, indent=2), encoding="utf-8")

    print(f"Wrote: {output_csv}")
    print(f"Wrote: {output_json}")
    print(f"Network classification groups: {len(out_df)}")


if __name__ == "__main__":
    main()
