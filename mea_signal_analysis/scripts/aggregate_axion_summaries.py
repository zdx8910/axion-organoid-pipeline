#!/usr/bin/env python3
"""Aggregate per-recording Axion summary outputs into combined tables."""

from __future__ import annotations

import argparse
import csv
import json
import re
from pathlib import Path
from typing import Dict, List, Tuple


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Aggregate Axion summary CSV outputs")
    parser.add_argument("--summary-dir", required=True, help="Directory with *_well_summary.csv and metadata files")
    parser.add_argument(
        "--output-dir",
        help="Directory for combined output files (default: summary-dir)",
    )
    parser.add_argument("--prefix", default="combined", help="Prefix for combined output files")
    parser.add_argument(
        "--min-active-channels",
        type=int,
        default=4,
        help="Flag well as low activity if active_channels < this value",
    )
    parser.add_argument(
        "--min-duration-s",
        type=float,
        default=300.0,
        help="Flag well as short recording if duration_s < this value",
    )
    parser.add_argument(
        "--outlier-z-threshold",
        type=float,
        default=3.5,
        help="Modified z-score threshold for firing-rate outlier flag",
    )
    parser.add_argument(
        "--min-outlier-delta-hz",
        type=float,
        default=2.0,
        help="Minimum absolute deviation from median required to flag outlier_rate",
    )
    parser.add_argument(
        "--min-wells-for-outlier",
        type=int,
        default=8,
        help="Minimum wells in a recording required to evaluate outlier_rate",
    )
    return parser.parse_args()


def read_json(path: Path) -> Dict[str, object]:
    if not path.exists():
        return {}
    return json.loads(path.read_text(encoding="utf-8"))


def infer_labels(text: str) -> Dict[str, str]:
    labels: Dict[str, str] = {"div": "", "target_well": "", "condition": ""}
    match_div = re.search(r"div(\d+)", text, re.IGNORECASE)
    if match_div:
        labels["div"] = match_div.group(1)
    match_well = re.search(r"(?:^|[^A-Za-z0-9])([A-H](?:[1-9]|1\d|2[1-4]))(?:$|[^A-Za-z0-9])", text, re.IGNORECASE)
    if match_well:
        labels["target_well"] = match_well.group(1).upper()
    condition_rules = [
        ("post_stimulation", "post"),
        ("during_stimulation", "stimulation"),
        ("baseline", "baseline"),
        ("post", "post"),
        ("stimulation", "stimulation"),
        ("stim", "stimulation"),
        ("drug", "drug"),
        ("wash", "wash"),
        ("pre", "pre"),
    ]
    for token, normalized in condition_rules:
        if re.search(rf"(?:^|[^A-Za-z0-9]){token}(?:$|[^A-Za-z0-9])", text, re.IGNORECASE):
            labels["condition"] = normalized
            break
    return labels


def try_float(value: str) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return 0.0


def median(values: List[float]) -> float:
    if not values:
        return 0.0
    ordered = sorted(values)
    n = len(ordered)
    mid = n // 2
    if n % 2 == 1:
        return ordered[mid]
    return (ordered[mid - 1] + ordered[mid]) / 2.0


def add_qc_flags(
    combined_well: List[Dict[str, str]],
    min_active_channels: int,
    min_duration_s: float,
    outlier_z_threshold: float,
    min_outlier_delta_hz: float,
    min_wells_for_outlier: int,
) -> None:
    by_recording: Dict[str, List[Dict[str, str]]] = {}
    for row in combined_well:
        by_recording.setdefault(row.get("recording_prefix", ""), []).append(row)

    for rows in by_recording.values():
        rates = [try_float(r.get("well_firing_rate_hz", "")) for r in rows]
        med = median(rates)
        abs_dev = [abs(v - med) for v in rates]
        mad = median(abs_dev)
        robust_scale = mad * 1.4826 if mad > 0 else 0.0
        evaluate_outlier = len(rows) >= min_wells_for_outlier

        for row in rows:
            active_channels = int(try_float(row.get("active_channels", "")))
            duration_s = try_float(row.get("duration_s", ""))
            rate = try_float(row.get("well_firing_rate_hz", ""))

            low_active = active_channels < min_active_channels
            short_duration = duration_s < min_duration_s
            if robust_scale > 0:
                modified_z = abs(rate - med) / robust_scale
                outlier_rate = (
                    evaluate_outlier
                    and modified_z > outlier_z_threshold
                    and abs(rate - med) >= min_outlier_delta_hz
                )
            else:
                modified_z = 0.0
                outlier_rate = False

            reasons: List[str] = []
            if low_active:
                reasons.append("low_active_channels")
            if short_duration:
                reasons.append("short_duration")
            if outlier_rate:
                reasons.append("outlier_rate")

            row["qc_low_active_channels"] = "1" if low_active else "0"
            row["qc_short_duration"] = "1" if short_duration else "0"
            row["qc_outlier_rate"] = "1" if outlier_rate else "0"
            row["qc_modified_z_rate"] = f"{modified_z:.6f}"
            row["qc_flag_count"] = str(len(reasons))
            row["qc_status"] = "REVIEW" if reasons else "PASS"
            row["qc_reasons"] = ";".join(reasons)


def merge_row(
    row: Dict[str, str],
    recording_prefix: str,
    source_file: Path,
    run_meta: Dict[str, object],
    input_meta: Dict[str, object],
) -> Dict[str, str]:
    extracted = input_meta.get("extracted_fields", {})
    extracted = extracted if isinstance(extracted, dict) else {}

    recording_name = str(extracted.get("Recording Name", ""))
    description = str(extracted.get("Description", ""))
    treatment = str(extracted.get("Treatment", ""))
    concentration = str(extracted.get("Concentration", ""))
    plate_type = str(extracted.get("Plate Type", ""))

    labels = infer_labels(" ".join([recording_prefix, recording_name, description, source_file.stem]))

    merged = {
        "recording_prefix": recording_prefix,
        "source_summary_file": str(source_file),
        "input_csv": str(run_meta.get("input_csv", "")),
        "recording_name": recording_name,
        "description": description,
        "treatment": treatment,
        "concentration": concentration,
        "plate_type": plate_type,
        "div": labels["div"],
        "target_well": labels["target_well"],
        "condition": labels["condition"],
    }
    merged.update(row)
    return merged


def collect_rows(summary_dir: Path) -> Tuple[List[Dict[str, str]], List[Dict[str, str]], List[Dict[str, str]]]:
    combined_well: List[Dict[str, str]] = []
    combined_channel: List[Dict[str, str]] = []
    recording_manifest: List[Dict[str, str]] = []

    well_files = sorted(summary_dir.glob("*_well_summary.csv"))
    for well_file in well_files:
        prefix = well_file.name[: -len("_well_summary.csv")]
        channel_file = summary_dir / f"{prefix}_channel_summary.csv"
        run_meta_file = summary_dir / f"{prefix}_run_metadata.json"
        input_meta_file = summary_dir / f"{prefix}_input_metadata.json"

        # Only aggregate raw per-recording outputs produced by process_axion_spikes_csv.py.
        if not run_meta_file.exists():
            continue

        run_meta = read_json(run_meta_file)
        input_meta = read_json(input_meta_file)

        if well_file.exists():
            with well_file.open("r", encoding="utf-8", newline="") as f:
                for row in csv.DictReader(f):
                    combined_well.append(merge_row(row, prefix, well_file, run_meta, input_meta))

        if channel_file.exists():
            with channel_file.open("r", encoding="utf-8", newline="") as f:
                for row in csv.DictReader(f):
                    combined_channel.append(merge_row(row, prefix, channel_file, run_meta, input_meta))

        wa = run_meta.get("well_assignment", {})
        wa = wa if isinstance(wa, dict) else {}
        recording_manifest.append(
            {
                "recording_prefix": prefix,
                "input_csv": str(run_meta.get("input_csv", "")),
                "rows_used": str(run_meta.get("rows_used", "")),
                "rows_skipped_non_numeric_time": str(run_meta.get("rows_skipped_non_numeric_time", "")),
                "rows_inferred_from_electrode": str(wa.get("rows_inferred_from_electrode", "")),
                "rows_unresolved_well": str(wa.get("rows_unresolved", "")),
            }
        )

    return combined_well, combined_channel, recording_manifest


def write_csv(path: Path, rows: List[Dict[str, str]]) -> None:
    if not rows:
        with path.open("w", encoding="utf-8", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["empty"])
        return
    fieldnames: List[str] = []
    seen = set()
    for row in rows:
        for key in row.keys():
            if key not in seen:
                seen.add(key)
                fieldnames.append(key)
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    args = parse_args()
    summary_dir = Path(args.summary_dir)
    if not summary_dir.exists():
        raise FileNotFoundError(f"Summary directory not found: {summary_dir}")
    output_dir = Path(args.output_dir) if args.output_dir else summary_dir
    output_dir.mkdir(parents=True, exist_ok=True)

    combined_well, combined_channel, recording_manifest = collect_rows(summary_dir)
    add_qc_flags(
        combined_well,
        min_active_channels=args.min_active_channels,
        min_duration_s=args.min_duration_s,
        outlier_z_threshold=args.outlier_z_threshold,
        min_outlier_delta_hz=args.min_outlier_delta_hz,
        min_wells_for_outlier=args.min_wells_for_outlier,
    )

    well_out = output_dir / f"{args.prefix}_well_summary.csv"
    channel_out = output_dir / f"{args.prefix}_channel_summary.csv"
    manifest_out = output_dir / f"{args.prefix}_recording_manifest.csv"
    write_csv(well_out, combined_well)
    write_csv(channel_out, combined_channel)
    write_csv(manifest_out, recording_manifest)

    print(f"Wrote: {well_out}")
    print(f"Wrote: {channel_out}")
    print(f"Wrote: {manifest_out}")
    print(
        "Counts: "
        f"recordings={len(recording_manifest)} "
        f"well_rows={len(combined_well)} "
        f"channel_rows={len(combined_channel)}"
    )
    review_count = sum(1 for row in combined_well if row.get("qc_status") == "REVIEW")
    print(f"QC: review_wells={review_count} pass_wells={len(combined_well) - review_count}")


if __name__ == "__main__":
    main()
