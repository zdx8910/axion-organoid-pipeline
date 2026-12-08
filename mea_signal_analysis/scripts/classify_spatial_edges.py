#!/usr/bin/env python3
"""Classify MEA functional edges by within-well electrode distance."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd

from _advanced_topology import (
    canonical_prefix,
    classify_spatial_distance,
    coordinate_for_electrode,
    distance_quantile,
    load_connectivity,
    parse_subset,
    possible_electrodes_for_group,
    possible_pair_distances,
    require_columns,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Add spatial short/mid/long-range classes to connectivity edges")
    parser.add_argument("--connectivity-csv", required=True, help="Input connectivity edge table")
    parser.add_argument("--output-dir", required=True, help="Directory for classified edge outputs")
    parser.add_argument("--prefix", help="Output prefix (default: input file stem)")
    parser.add_argument("--methods", help="Comma-separated method subset, e.g. sttc")
    parser.add_argument("--wells", help="Comma-separated well subset")
    parser.add_argument("--coordinate-source", default="plate_layout", choices=["plate_layout", "columns"], help="Use parsed electrode labels or existing source_x/source_y columns")
    parser.add_argument("--short-quantile", type=float, default=0.33, help="Distance quantile cutoff for short-range edges")
    parser.add_argument("--long-quantile", type=float, default=0.67, help="Distance quantile cutoff for long-range edges")
    parser.add_argument("--electrode-spacing-um", type=float, help="Optional grid spacing in micrometers; otherwise distances are grid units")
    parser.add_argument("--respect-kept", dest="respect_kept", action="store_true", default=True, help="Filter kept==True when present")
    parser.add_argument("--ignore-kept", dest="respect_kept", action="store_false", help="Do not filter kept column")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    input_path = Path(args.connectivity_csv).resolve()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    prefix = canonical_prefix(input_path, args.prefix)

    df = load_connectivity(
        input_path,
        methods=parse_subset(args.methods),
        wells=parse_subset(args.wells, upper=True),
        respect_kept=bool(args.respect_kept),
    )
    require_columns(df, ["recording_id", "well", "source", "target", "method", "weight"])

    classified_groups: List[pd.DataFrame] = []
    summary_rows: List[Dict[str, object]] = []
    coordinate_rows: List[Dict[str, object]] = []
    distance_unit = "um" if args.electrode_spacing_um is not None else "grid_units"
    distance_col = f"edge_distance_{distance_unit}"

    for key, group in df.groupby(["recording_id", "well", "method"], sort=False):
        group = group.copy()
        coords = possible_electrodes_for_group(group, spacing_um=args.electrode_spacing_um)
        possible_distances = possible_pair_distances(coords)
        recording_id, well, method = key
        for electrode, (x_value, y_value) in coords.items():
            coordinate_rows.append(
                {
                    "recording_id": recording_id,
                    "div": str(group.iloc[0].get("div", "")),
                    "well": well,
                    "method": method,
                    "electrode": electrode,
                    "x": float(x_value),
                    "y": float(y_value),
                    "coordinate_unit": distance_unit,
                }
            )
        source_x: List[float] = []
        source_y: List[float] = []
        target_x: List[float] = []
        target_y: List[float] = []
        edge_distances: List[float] = []
        quantiles: List[float] = []
        classes: List[str] = []

        for row in group.itertuples(index=False):
            source = str(row.source)
            target = str(row.target)
            source_xy = coords.get(source) or coordinate_for_electrode(source, args.electrode_spacing_um)
            target_xy = coords.get(target) or coordinate_for_electrode(target, args.electrode_spacing_um)
            if source_xy is None or target_xy is None:
                sx = sy = tx = ty = distance = quantile = float("nan")
            else:
                sx, sy = source_xy
                tx, ty = target_xy
                distance = float(math.hypot(float(sx) - float(tx), float(sy) - float(ty)))
                quantile = distance_quantile(distance, possible_distances)
            source_x.append(float(sx))
            source_y.append(float(sy))
            target_x.append(float(tx))
            target_y.append(float(ty))
            edge_distances.append(float(distance))
            quantiles.append(float(quantile))
            classes.append(classify_spatial_distance(float(quantile), float(args.short_quantile), float(args.long_quantile)))

        group["source_x"] = source_x
        group["source_y"] = source_y
        group["target_x"] = target_x
        group["target_y"] = target_y
        group[distance_col] = edge_distances
        group["distance_quantile"] = quantiles
        group["spatial_class"] = classes
        classified_groups.append(group)

        for spatial_class, class_group in group.groupby("spatial_class", dropna=False):
            weights = pd.to_numeric(class_group["weight_numeric"], errors="coerce")
            distances = pd.to_numeric(class_group[distance_col], errors="coerce")
            summary_rows.append(
                {
                    "recording_id": recording_id,
                    "div": str(class_group.iloc[0].get("div", "")),
                    "well": well,
                    "method": method,
                    "spatial_class": spatial_class,
                    "edge_count": int(len(class_group)),
                    "mean_weight": float(weights.mean()) if not weights.empty else float("nan"),
                    "mean_edge_distance": float(distances.mean()) if not distances.empty else float("nan"),
                    "possible_pair_count": int(len(possible_distances)),
                    "coordinate_count": int(len(coords)),
                    "distance_unit": distance_unit,
                }
            )

    out_df = pd.concat(classified_groups, ignore_index=True) if classified_groups else pd.DataFrame()
    edge_path = output_dir / f"{prefix}_connectivity_spatial_edges.csv"
    summary_path = output_dir / f"{prefix}_spatial_edge_summary.csv"
    coordinate_path = output_dir / f"{prefix}_node_coordinates.csv"
    metadata_path = output_dir / f"{prefix}_spatial_edge_metadata.json"
    out_df.to_csv(edge_path, index=False)
    pd.DataFrame(summary_rows).to_csv(summary_path, index=False)
    pd.DataFrame(coordinate_rows).drop_duplicates().to_csv(coordinate_path, index=False)
    metadata = {
        "input_csv": str(input_path),
        "outputs_prefix": prefix,
        "parameters": {
            "methods": sorted(df["method"].unique().tolist()),
            "wells": sorted(df["well"].unique().tolist()),
            "coordinate_source": args.coordinate_source,
            "short_quantile": float(args.short_quantile),
            "long_quantile": float(args.long_quantile),
            "electrode_spacing_um": args.electrode_spacing_um,
            "respect_kept": bool(args.respect_kept),
        },
        "distance_unit": distance_unit,
        "classification_note": "Short/mid/long cutoffs are computed from all possible electrode-pair distances available for each well, not only observed edges.",
        "records_written": {"edges": int(len(out_df)), "summary_rows": int(len(summary_rows)), "coordinate_rows": int(len(coordinate_rows))},
    }
    metadata_path.write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    print(f"Wrote: {edge_path}")
    print(f"Wrote: {summary_path}")
    print(f"Wrote: {coordinate_path}")
    print(f"Wrote: {metadata_path}")


if __name__ == "__main__":
    main()
