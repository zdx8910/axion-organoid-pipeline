#!/usr/bin/env python3
"""Compute all/short/long-range subnetwork metrics from classified MEA edges."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd

from _advanced_topology import (
    GraphData,
    base_graph_metrics,
    build_graph_data,
    canonical_prefix,
    load_connectivity,
    parse_subset,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Compute spatial subnetwork metrics by edge-distance class")
    parser.add_argument("--spatial-edges-csv", required=True, help="Output from classify_spatial_edges.py")
    parser.add_argument("--output-dir", required=True, help="Directory for metric outputs")
    parser.add_argument("--prefix", help="Output prefix (default: input file stem)")
    parser.add_argument("--methods", help="Comma-separated method subset")
    parser.add_argument("--wells", help="Comma-separated well subset")
    parser.add_argument("--include-mid-range", action="store_true", help="Also report mid-range-only subnetworks")
    parser.add_argument("--node-metrics", help="Optional node metrics CSV for cartography role proportions")
    parser.add_argument("--respect-kept", dest="respect_kept", action="store_true", default=True)
    parser.add_argument("--ignore-kept", dest="respect_kept", action="store_false")
    return parser.parse_args()


def subgraph_from_classes(base: GraphData, group: pd.DataFrame, classes: set[str] | None, label: str) -> GraphData:
    if classes is None:
        selected = group.copy()
    else:
        selected = group[group["spatial_class"].isin(classes)].copy()
    gd = build_graph_data(selected, nodes=base.nodes) if not selected.empty else GraphData(base.recording_id, base.div, base.well, base.method, base.nodes, np.zeros_like(base.weights))
    return GraphData(gd.recording_id, gd.div, gd.well, f"{gd.method}:{label}", gd.nodes, gd.weights)


def role_proportions(node_metrics: pd.DataFrame | None, recording_id: str, well: str, method: str) -> Dict[str, float]:
    if node_metrics is None or "cartography_role" not in node_metrics.columns:
        return {}
    rows = node_metrics[
        (node_metrics["recording_id"].astype(str) == str(recording_id))
        & (node_metrics["well"].astype(str).str.upper() == str(well).upper())
        & (node_metrics["method"].astype(str) == str(method))
    ]
    if rows.empty:
        return {}
    counts = rows["cartography_role"].fillna("unassigned").astype(str).value_counts(normalize=True)
    return {f"role_prop_{role}": float(value) for role, value in counts.items()}


def main() -> None:
    args = parse_args()
    input_path = Path(args.spatial_edges_csv).resolve()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    prefix = canonical_prefix(input_path, args.prefix)

    df = load_connectivity(
        input_path,
        methods=parse_subset(args.methods),
        wells=parse_subset(args.wells, upper=True),
        respect_kept=bool(args.respect_kept),
    )
    if "spatial_class" not in df.columns:
        raise ValueError("Input must contain spatial_class. Run classify_spatial_edges.py first.")
    distance_cols = [col for col in df.columns if col.startswith("edge_distance_")]
    distance_col = distance_cols[0] if distance_cols else None
    node_metrics = pd.read_csv(args.node_metrics) if args.node_metrics else None

    rows: List[Dict[str, object]] = []
    grouped = df.groupby(["recording_id", "well", "method"], sort=False)
    for key in sorted(grouped.groups.keys(), key=lambda item: (str(item[0]), str(item[1]), str(item[2]))):
        group = grouped.get_group(key).copy()
        base = build_graph_data(group)
        subnet_specs = [("all_edges", None), ("short_range", {"short_range"}), ("long_range", {"long_range"})]
        if args.include_mid_range:
            subnet_specs.append(("mid_range", {"mid_range"}))
        total_strength = float(base.weights.sum() / 2.0)
        all_metrics = base_graph_metrics(base)
        short_metrics: Dict[str, object] | None = None
        long_metrics: Dict[str, object] | None = None
        for label, classes in subnet_specs:
            subnet = subgraph_from_classes(base, group, classes, label)
            metrics = base_graph_metrics(subnet)
            selected = group if classes is None else group[group["spatial_class"].isin(classes)]
            weights = pd.to_numeric(selected["weight_numeric"], errors="coerce") if not selected.empty else pd.Series(dtype=float)
            distances = pd.to_numeric(selected[distance_col], errors="coerce") if distance_col and not selected.empty else pd.Series(dtype=float)
            row = {
                "recording_id": base.recording_id,
                "div": base.div,
                "well": base.well,
                "method": base.method,
                "subnetwork": label,
                **metrics,
                "mean_edge_distance": float(distances.mean()) if not distances.empty else float("nan"),
                "total_strength": float(subnet.weights.sum() / 2.0),
                "strength_fraction_of_all": float((subnet.weights.sum() / 2.0) / total_strength) if total_strength > 0 else float("nan"),
                "short_long_edge_weight_ratio": float("nan"),
                "long_range_integration_index": float("nan"),
                "short_range_segregation_index": float("nan"),
            }
            row.update(role_proportions(node_metrics, base.recording_id, base.well, base.method))
            rows.append(row)
            if label == "short_range":
                short_metrics = row
            elif label == "long_range":
                long_metrics = row

        if short_metrics is not None and long_metrics is not None:
            short_strength = float(short_metrics.get("total_strength", float("nan")))
            long_strength = float(long_metrics.get("total_strength", float("nan")))
            ratio = short_strength / long_strength if math.isfinite(short_strength) and math.isfinite(long_strength) and long_strength > 0 else float("nan")
            integration = long_strength / total_strength if total_strength > 0 else float("nan")
            segregation = (
                float(short_metrics["mean_weighted_clustering"]) / float(all_metrics["mean_weighted_clustering"])
                if math.isfinite(float(short_metrics["mean_weighted_clustering"])) and math.isfinite(float(all_metrics["mean_weighted_clustering"])) and float(all_metrics["mean_weighted_clustering"]) > 0
                else float("nan")
            )
            for row in rows[-len(subnet_specs) :]:
                row["short_long_edge_weight_ratio"] = ratio
                row["long_range_integration_index"] = integration
                row["short_range_segregation_index"] = segregation

    metrics_path = output_dir / f"{prefix}_spatial_subnetwork_metrics.csv"
    metadata_path = output_dir / f"{prefix}_spatial_subnetwork_metadata.json"
    pd.DataFrame(rows).to_csv(metrics_path, index=False)
    metadata = {
        "input_csv": str(input_path),
        "outputs_prefix": prefix,
        "parameters": {
            "methods": sorted(df["method"].unique().tolist()),
            "wells": sorted(df["well"].unique().tolist()),
            "include_mid_range": bool(args.include_mid_range),
            "node_metrics": args.node_metrics,
            "respect_kept": bool(args.respect_kept),
        },
        "notes": [
            "Long-range integration index is long-range strength divided by all-edge strength.",
            "Short-range segregation index is short-range weighted clustering divided by all-edge weighted clustering.",
        ],
        "records_written": {"metric_rows": len(rows)},
    }
    metadata_path.write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    print(f"Wrote: {metrics_path}")
    print(f"Wrote: {metadata_path}")


if __name__ == "__main__":
    main()
