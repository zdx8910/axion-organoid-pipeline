#!/usr/bin/env python3
"""Compute plate-aware Axion connectivity tables from spike-list CSV exports."""

from __future__ import annotations

import argparse
import csv
import json
import math
from collections import defaultdict
from pathlib import Path
from typing import DefaultDict, Dict, Iterable, List, Optional, Sequence

from axion_layouts import (
    ELECTRODE_ALIASES,
    TIME_ALIASES,
    WELL_ALIASES,
    coerce_text,
    detect_plate_layout,
    extract_div_number,
    generate_well_names,
    infer_well_from_electrode,
    resolve_column,
    sanitize_recording_id,
    try_parse_float,
    well_sort_key,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Compute Axion per-well connectivity from spike-list CSV")
    parser.add_argument("--input-csv", required=True, help="Input Axion spike-list CSV")
    parser.add_argument("--output-dir", required=True, help="Directory for output CSV/JSON files")
    parser.add_argument("--prefix", help="Output filename prefix (default: derived from input filename)")
    parser.add_argument(
        "--methods",
        default="coincidence,cross_correlation",
        help="Comma-separated list of methods: coincidence, cross_correlation, both",
    )
    parser.add_argument("--lag-ms", type=float, default=50.0, help="Coincidence window in ms")
    parser.add_argument("--bin-ms", type=float, default=10.0, help="Bin size in ms for cross-correlation")
    parser.add_argument("--min-weight", type=float, default=0.01, help="Minimum weight kept for any method")
    parser.add_argument("--start-s", type=float, default=None, help="Optional analysis start time")
    parser.add_argument("--end-s", type=float, default=None, help="Optional analysis end time")
    parser.add_argument("--plate-type", help="Optional override like 'CytoView MEA 24'")
    parser.add_argument("--wells", help="Optional comma-separated subset of wells")
    parser.add_argument("--encoding", default="utf-8-sig", help="CSV encoding")
    return parser.parse_args()


def parse_method_list(raw: str) -> List[str]:
    tokens = [token.strip().lower() for token in raw.split(",") if token.strip()]
    if not tokens:
        return ["coincidence", "cross_correlation"]
    if "both" in tokens:
        return ["coincidence", "cross_correlation"]
    valid = {"coincidence", "cross_correlation"}
    methods = [token for token in tokens if token in valid]
    if not methods:
        raise ValueError("No valid methods selected. Use coincidence, cross_correlation, or both.")
    return methods


def count_coincidences(a: Sequence[float], b: Sequence[float], lag_s: float) -> int:
    i = 0
    j = 0
    total = 0
    while i < len(a) and j < len(b):
        dt = a[i] - b[j]
        if abs(dt) <= lag_s:
            total += 1
            if a[i] <= b[j]:
                i += 1
            else:
                j += 1
        elif dt < -lag_s:
            i += 1
        else:
            j += 1
    return total


def build_binned_counts(times: Sequence[float], start_s: float, end_s: float, bin_s: float) -> List[int]:
    n_bins = max(1, int(math.ceil(max(0.0, end_s - start_s) / bin_s)))
    bins = [0 for _ in range(n_bins)]
    for t in times:
        if t < start_s or t > end_s:
            continue
        idx = int((t - start_s) / bin_s)
        if idx >= n_bins:
            idx = n_bins - 1
        bins[idx] += 1
    return bins


def normalized_dot(a: Sequence[int], b: Sequence[int]) -> float:
    dot = sum(x * y for x, y in zip(a, b))
    norm_a = math.sqrt(sum(x * x for x in a))
    norm_b = math.sqrt(sum(y * y for y in b))
    if norm_a <= 0 or norm_b <= 0:
        return 0.0
    return dot / (norm_a * norm_b)


def select_range(
    times_by_electrode: Dict[str, List[float]],
    requested_start: Optional[float],
    requested_end: Optional[float],
) -> tuple[float, float]:
    all_times = [t for series in times_by_electrode.values() for t in series]
    if not all_times:
        return (requested_start or 0.0, requested_end or 0.0)
    start_s = min(all_times) if requested_start is None else requested_start
    end_s = max(all_times) if requested_end is None else requested_end
    if end_s < start_s:
        end_s = start_s
    return start_s, end_s


def main() -> None:
    args = parse_args()
    input_path = Path(args.input_csv).resolve()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    prefix = args.prefix or sanitize_recording_id(input_path.name)
    methods = parse_method_list(args.methods)
    requested_wells = {
        token.strip().upper()
        for token in (args.wells or "").split(",")
        if token.strip()
    }

    total_rows = 0
    skipped_rows = 0
    inferred_well_rows = 0
    metadata_fields: Dict[str, object] = {}
    time_col: Optional[str] = None
    electrode_col: Optional[str] = None
    well_col: Optional[str] = None
    by_well_electrode: DefaultDict[str, DefaultDict[str, List[float]]] = defaultdict(lambda: defaultdict(list))

    with input_path.open("r", encoding=args.encoding, newline="") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames:
            raise ValueError("CSV has no header row.")

        time_col = resolve_column(reader.fieldnames, TIME_ALIASES, required=True)
        electrode_col = resolve_column(reader.fieldnames, ELECTRODE_ALIASES, required=True)
        well_col = resolve_column(reader.fieldnames, WELL_ALIASES, required=False)
        header_cols = list(reader.fieldnames)
        meta_key_col = header_cols[0] if header_cols else None
        meta_value_col = header_cols[1] if len(header_cols) > 1 else None

        for row in reader:
            total_rows += 1
            if meta_key_col and meta_value_col:
                meta_key = coerce_text(row.get(meta_key_col))
                meta_value = coerce_text(row.get(meta_value_col))
                if meta_key and meta_key not in metadata_fields:
                    metadata_fields[meta_key] = meta_value

            raw_time = coerce_text(row.get(time_col))
            time_s = try_parse_float(raw_time)
            if time_s is None:
                skipped_rows += 1
                continue
            if args.start_s is not None and time_s < args.start_s:
                continue
            if args.end_s is not None and time_s > args.end_s:
                continue

            electrode = coerce_text(row.get(electrode_col))
            if not electrode:
                skipped_rows += 1
                continue
            well = coerce_text(row.get(well_col)) if well_col else ""
            if not well:
                inferred = infer_well_from_electrode(electrode)
                if inferred:
                    well = inferred
                    inferred_well_rows += 1
            well = well.strip().upper()
            if not well:
                skipped_rows += 1
                continue
            if requested_wells and well not in requested_wells:
                continue
            by_well_electrode[well][electrode].append(time_s)

    observed_wells = sorted(by_well_electrode.keys(), key=well_sort_key)
    if not observed_wells:
        raise ValueError("No usable spike rows were found after filtering.")

    if args.plate_type:
        metadata_fields["Plate Type"] = args.plate_type
    plate_layout = detect_plate_layout(metadata_fields, observed_wells)
    recording_id = prefix
    div_number = extract_div_number(prefix, input_path.name, metadata_fields.get("Recording Name"))

    rows: List[Dict[str, str]] = []
    well_metadata: Dict[str, Dict[str, object]] = {}
    lag_s = args.lag_ms / 1000.0
    bin_s = args.bin_ms / 1000.0

    for well in observed_wells:
        electrode_times = by_well_electrode[well]
        for electrode in electrode_times:
            electrode_times[electrode].sort()

        well_start_s, well_end_s = select_range(electrode_times, args.start_s, args.end_s)
        electrode_names = sorted(electrode_times.keys())
        well_metadata[well] = {
            "electrodes": electrode_names,
            "electrode_count": len(electrode_names),
            "start_s": well_start_s,
            "end_s": well_end_s,
            "duration_s": max(0.0, well_end_s - well_start_s),
        }

        if len(electrode_names) < 2:
            continue

        binned_counts = {
            electrode: build_binned_counts(times, well_start_s, well_end_s, bin_s)
            for electrode, times in electrode_times.items()
        }

        for i in range(len(electrode_names)):
            for j in range(i + 1, len(electrode_names)):
                source = electrode_names[i]
                target = electrode_names[j]
                src_times = electrode_times[source]
                dst_times = electrode_times[target]
                n_source = len(src_times)
                n_target = len(dst_times)
                if n_source == 0 or n_target == 0:
                    continue

                for method in methods:
                    overlap_count = ""
                    bin_count = ""
                    if method == "coincidence":
                        overlap = count_coincidences(src_times, dst_times, lag_s)
                        denom = math.sqrt(n_source * n_target)
                        weight = overlap / denom if denom > 0 else 0.0
                        score_name = "normalized_coincidence"
                        method_params = {"lag_ms": args.lag_ms}
                        overlap_count = str(overlap)
                    else:
                        src_bins = binned_counts[source]
                        dst_bins = binned_counts[target]
                        weight = normalized_dot(src_bins, dst_bins)
                        score_name = "normalized_zero_lag_cross_correlation"
                        method_params = {"bin_ms": args.bin_ms}
                        bin_count = str(len(src_bins))

                    if weight < args.min_weight:
                        continue

                    rows.append(
                        {
                            "recording_id": recording_id,
                            "div": "" if div_number is None else str(div_number),
                            "plate_type": plate_layout.plate_type,
                            "plate_well_count": str(plate_layout.well_count),
                            "plate_rows": str(plate_layout.rows),
                            "plate_cols": str(plate_layout.cols),
                            "well": well,
                            "source": source,
                            "target": target,
                            "method": method,
                            "score_name": score_name,
                            "weight": f"{weight:.6f}",
                            "method_params_json": json.dumps(method_params, sort_keys=True),
                            "n_source": str(n_source),
                            "n_target": str(n_target),
                            "overlap_count": overlap_count,
                            "bin_count": bin_count,
                            "window_start_s": f"{well_start_s:.6f}",
                            "window_end_s": f"{well_end_s:.6f}",
                            "electrode_count": str(len(electrode_names)),
                            "electrodes_json": json.dumps(electrode_names),
                        }
                    )

    edge_csv = output_dir / f"{prefix}_connectivity_edges.csv"
    with edge_csv.open("w", encoding="utf-8", newline="") as handle:
        fieldnames = [
            "recording_id",
            "div",
            "plate_type",
            "plate_well_count",
            "plate_rows",
            "plate_cols",
            "well",
            "source",
            "target",
            "method",
            "score_name",
            "weight",
            "method_params_json",
            "n_source",
            "n_target",
            "overlap_count",
            "bin_count",
            "window_start_s",
            "window_end_s",
            "electrode_count",
            "electrodes_json",
        ]
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    metadata_json = output_dir / f"{prefix}_connectivity_metadata.json"
    metadata = {
        "input_csv": str(input_path),
        "recording_id": recording_id,
        "div": div_number,
        "methods": methods,
        "plate": {
            "plate_type": plate_layout.plate_type,
            "well_count": plate_layout.well_count,
            "rows": plate_layout.rows,
            "cols": plate_layout.cols,
            "expected_wells": generate_well_names(plate_layout.rows, plate_layout.cols),
            "observed_wells": observed_wells,
            "electrodes_per_well": plate_layout.electrodes_per_well,
        },
        "resolved_columns": {
            "time": time_col,
            "electrode": electrode_col,
            "well": well_col,
        },
        "rows": {
            "total": total_rows,
            "used": total_rows - skipped_rows,
            "skipped": skipped_rows,
            "wells_inferred_from_electrode": inferred_well_rows,
        },
        "parameters": {
            "lag_ms": args.lag_ms,
            "bin_ms": args.bin_ms,
            "min_weight": args.min_weight,
            "start_s": args.start_s,
            "end_s": args.end_s,
        },
        "well_electrodes": well_metadata,
        "input_metadata_fields": metadata_fields,
        "outputs": {
            "edge_csv": str(edge_csv),
        },
    }
    metadata_json.write_text(json.dumps(metadata, indent=2), encoding="utf-8")

    print(f"Wrote: {edge_csv}")
    print(f"Wrote: {metadata_json}")
    print(f"Detected wells: {len(observed_wells)}")
    print(f"Connectivity rows kept: {len(rows)}")


if __name__ == "__main__":
    main()
