#!/usr/bin/env python3
"""Detect pooled within-well network bursts from Axion spike-list CSV files."""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

from axion_layouts import (
    ELECTRODE_ALIASES,
    TIME_ALIASES,
    WELL_ALIASES,
    extract_div_number,
    infer_well_from_electrode,
    resolve_column,
    sanitize_recording_id,
    try_parse_float,
    well_sort_key,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Detect pooled network bursts from Axion spike-list CSV files")
    parser.add_argument("--input-csv", required=True, help="Input Axion spike-list CSV")
    parser.add_argument("--output-dir", required=True, help="Directory for burst outputs")
    parser.add_argument("--prefix", help="Output prefix (default: derived from input filename)")
    parser.add_argument("--isi-n", type=int, default=10, help="Rolling N-spike interval size")
    parser.add_argument(
        "--isi-n-threshold-quantile",
        type=float,
        default=0.1,
        help="Lower-tail quantile applied in log(ISI_N) space",
    )
    parser.add_argument("--min-channels", type=int, default=3, help="Minimum channels required per burst")
    parser.add_argument("--min-spikes", type=int, default=50, help="Minimum spikes required per burst")
    parser.add_argument("--min-ibi-ms", type=float, default=100.0, help="Merge candidate bursts if IBI is below this threshold")
    parser.add_argument("--encoding", default="utf-8-sig", help="CSV encoding")
    return parser.parse_args()


def load_spikes(path: Path, encoding: str) -> tuple[pd.DataFrame, str, int | None]:
    rows: List[Dict[str, object]] = []
    with path.open("r", encoding=encoding, newline="") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames:
            raise ValueError("Spike CSV is empty.")

        time_col = resolve_column(reader.fieldnames, TIME_ALIASES, required=True)
        electrode_col = resolve_column(reader.fieldnames, ELECTRODE_ALIASES, required=True)
        well_col = resolve_column(reader.fieldnames, WELL_ALIASES, required=False)

        for row in reader:
            time_s = try_parse_float(str(row.get(time_col, "")).strip())
            if time_s is None:
                continue
            electrode = str(row.get(electrode_col, "")).strip()
            if not electrode:
                continue
            well = str(row.get(well_col, "")).strip().upper() if well_col else ""
            if not well:
                inferred = infer_well_from_electrode(electrode)
                well = inferred.upper() if inferred else ""
            if not well:
                continue
            rows.append({"time_s": float(time_s), "electrode": electrode, "well": well})

    if not rows:
        raise ValueError("No usable spike rows were found after parsing.")

    prefix = sanitize_recording_id(path.name)
    div_number = extract_div_number(prefix, path.name)
    return pd.DataFrame(rows), prefix, div_number


def rolling_isi_n(times: np.ndarray, isi_n: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    if times.size < isi_n:
        return np.array([], dtype=float), np.array([], dtype=float), np.array([], dtype=float)
    starts = times[: times.size - isi_n + 1]
    ends = times[isi_n - 1 :]
    intervals = ends - starts
    return starts, ends, intervals


def merge_intervals(intervals: List[Tuple[float, float]], min_gap_s: float) -> List[Tuple[float, float]]:
    if not intervals:
        return []
    ordered = sorted(intervals, key=lambda item: (item[0], item[1]))
    merged: List[Tuple[float, float]] = [ordered[0]]
    for start_s, end_s in ordered[1:]:
        last_start, last_end = merged[-1]
        if start_s <= last_end + min_gap_s:
            merged[-1] = (last_start, max(last_end, end_s))
        else:
            merged.append((start_s, end_s))
    return merged


def summarize_burst(
    pooled: pd.DataFrame,
    start_s: float,
    end_s: float,
    isi_n: int,
) -> Dict[str, float]:
    burst_df = pooled[(pooled["time_s"] >= start_s) & (pooled["time_s"] <= end_s)].copy()
    duration_s = max(0.0, float(end_s - start_s))
    n_spikes = int(len(burst_df))
    n_channels = int(burst_df["electrode"].nunique())
    mean_rate_hz = (n_spikes / duration_s) if duration_s > 0 else float("nan")

    burst_times = burst_df["time_s"].to_numpy(dtype=float)
    if burst_times.size >= isi_n:
        _starts, _ends, intervals = rolling_isi_n(burst_times, isi_n)
        positive_intervals = intervals[intervals > 0]
        if positive_intervals.size > 0:
            peak_rate_hz = float(isi_n / np.min(positive_intervals))
        else:
            peak_rate_hz = float("nan")
    else:
        peak_rate_hz = float("nan")

    return {
        "start_s": float(start_s),
        "end_s": float(end_s),
        "duration_s": duration_s,
        "n_spikes": n_spikes,
        "n_channels": n_channels,
        "peak_rate_hz": peak_rate_hz,
        "mean_rate_hz": mean_rate_hz,
    }


def mean_isi_ms_by_context(pooled: pd.DataFrame, bursts: List[Dict[str, float]]) -> tuple[float, float]:
    times = pooled["time_s"].to_numpy(dtype=float)
    if times.size < 2:
        return float("nan"), float("nan")

    burst_membership = np.full(times.shape, -1, dtype=int)
    for burst_idx, burst in enumerate(bursts):
        in_burst = (times >= float(burst["start_s"])) & (times <= float(burst["end_s"]))
        burst_membership[in_burst] = burst_idx

    within_isis_ms: List[float] = []
    outside_isis_ms: List[float] = []
    for idx in range(times.size - 1):
        dt_ms = float((times[idx + 1] - times[idx]) * 1000.0)
        if dt_ms < 0:
            continue
        current_membership = burst_membership[idx]
        next_membership = burst_membership[idx + 1]
        if current_membership >= 0 and current_membership == next_membership:
            within_isis_ms.append(dt_ms)
        elif current_membership < 0 and next_membership < 0:
            outside_isis_ms.append(dt_ms)

    within_mean = float(np.mean(within_isis_ms)) if within_isis_ms else float("nan")
    outside_mean = float(np.mean(outside_isis_ms)) if outside_isis_ms else float("nan")
    return within_mean, outside_mean


def detect_well_bursts(
    pooled: pd.DataFrame,
    isi_n: int,
    threshold_quantile: float,
    min_channels: int,
    min_spikes: int,
    min_ibi_s: float,
) -> tuple[List[Dict[str, float]], str]:
    if pooled.empty:
        return [], "no_spikes_in_well"
    active_channels = int(pooled["electrode"].nunique())
    if active_channels < min_channels:
        return [], "fewer_than_min_channels"
    if len(pooled) < max(min_spikes, isi_n):
        return [], "fewer_than_min_spikes"

    times = pooled["time_s"].to_numpy(dtype=float)
    starts, ends, intervals = rolling_isi_n(times, isi_n)
    positive_mask = intervals > 0
    if not np.any(positive_mask):
        return [], "non_positive_isi_n"

    log_intervals = np.log(intervals[positive_mask])
    threshold_log = float(np.quantile(log_intervals, threshold_quantile))
    dense_mask = np.zeros_like(intervals, dtype=bool)
    dense_mask[positive_mask] = np.log(intervals[positive_mask]) <= threshold_log
    candidate_windows = [(float(start_s), float(end_s)) for start_s, end_s in zip(starts[dense_mask], ends[dense_mask])]
    merged_windows = merge_intervals(candidate_windows, min_ibi_s)

    bursts: List[Dict[str, float]] = []
    for start_s, end_s in merged_windows:
        summary = summarize_burst(pooled, start_s, end_s, isi_n)
        if summary["n_channels"] < min_channels or summary["n_spikes"] < min_spikes:
            continue
        bursts.append(summary)

    if not bursts:
        return [], "no_bursts_detected"
    return bursts, ""


def qc_summary_row(recording_id: str, div: str, well: str, qc_reason: str) -> Dict[str, object]:
    return {
        "recording_id": recording_id,
        "div": div,
        "well": well,
        "n_bursts": float("nan"),
        "burst_rate_per_min": float("nan"),
        "mean_burst_duration_s": float("nan"),
        "mean_burst_n_channels": float("nan"),
        "mean_burst_peak_rate_hz": float("nan"),
        "fraction_spikes_in_bursts": float("nan"),
        "cv_inter_burst_interval": float("nan"),
        "mean_isi_within_bursts_ms": float("nan"),
        "mean_isi_outside_bursts_ms": float("nan"),
        "qc_reason": qc_reason,
    }


def well_summary_row(
    recording_id: str,
    div: str,
    well: str,
    pooled: pd.DataFrame,
    bursts: List[Dict[str, float]],
    qc_reason: str,
) -> Dict[str, object]:
    if qc_reason and qc_reason != "no_bursts_detected":
        return qc_summary_row(recording_id, div, well, qc_reason)

    total_duration_s = max(0.0, float(pooled["time_s"].max() - pooled["time_s"].min())) if not pooled.empty else 0.0
    burst_count = len(bursts)
    burst_rate_per_min = (burst_count / (total_duration_s / 60.0)) if total_duration_s > 0 else float("nan")
    burst_spikes = sum(int(burst["n_spikes"]) for burst in bursts)
    fraction_spikes = (burst_spikes / float(len(pooled))) if len(pooled) > 0 else float("nan")
    ibis = [max(0.0, bursts[idx + 1]["start_s"] - bursts[idx]["end_s"]) for idx in range(len(bursts) - 1)]
    ibi_cv = float(np.std(ibis, ddof=1) / np.mean(ibis)) if len(ibis) >= 2 and np.mean(ibis) > 0 else float("nan")
    mean_isi_within_ms, mean_isi_outside_ms = mean_isi_ms_by_context(pooled, bursts)

    return {
        "recording_id": recording_id,
        "div": div,
        "well": well,
        "n_bursts": burst_count,
        "burst_rate_per_min": burst_rate_per_min,
        "mean_burst_duration_s": float(np.mean([burst["duration_s"] for burst in bursts])) if bursts else float("nan"),
        "mean_burst_n_channels": float(np.mean([burst["n_channels"] for burst in bursts])) if bursts else float("nan"),
        "mean_burst_peak_rate_hz": float(np.nanmean([burst["peak_rate_hz"] for burst in bursts])) if bursts else float("nan"),
        "fraction_spikes_in_bursts": fraction_spikes if bursts else 0.0,
        "cv_inter_burst_interval": ibi_cv,
        "mean_isi_within_bursts_ms": mean_isi_within_ms,
        "mean_isi_outside_bursts_ms": mean_isi_outside_ms,
        "qc_reason": qc_reason if qc_reason != "no_bursts_detected" else "",
    }


def main() -> None:
    args = parse_args()
    input_path = Path(args.input_csv).resolve()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    spikes_df, inferred_prefix, inferred_div = load_spikes(input_path, args.encoding)
    recording_id = args.prefix or inferred_prefix
    div_value = extract_div_number(recording_id, inferred_div, input_path.name)
    div_text = "" if div_value is None else str(div_value)

    min_ibi_s = max(0.0, float(args.min_ibi_ms) / 1000.0)
    burst_rows: List[Dict[str, object]] = []
    well_rows: List[Dict[str, object]] = []
    metadata_wells: List[Dict[str, object]] = []

    for well in sorted(spikes_df["well"].dropna().unique().tolist(), key=well_sort_key):
        pooled = spikes_df[spikes_df["well"] == well].sort_values(["time_s", "electrode"]).reset_index(drop=True)
        bursts, qc_reason = detect_well_bursts(
            pooled=pooled,
            isi_n=int(args.isi_n),
            threshold_quantile=float(args.isi_n_threshold_quantile),
            min_channels=int(args.min_channels),
            min_spikes=int(args.min_spikes),
            min_ibi_s=min_ibi_s,
        )

        for burst_index, burst in enumerate(bursts, start=1):
            burst_rows.append(
                {
                    "recording_id": recording_id,
                    "div": div_text,
                    "well": well,
                    "burst_id": burst_index,
                    **burst,
                }
            )

        well_rows.append(well_summary_row(recording_id, div_text, well, pooled, bursts, qc_reason))
        metadata_wells.append(
            {
                "well": well,
                "n_spikes_total": int(len(pooled)),
                "n_channels_total": int(pooled["electrode"].nunique()),
                "n_bursts_detected": len(bursts),
                "qc_reason": qc_reason,
            }
        )

    burst_path = output_dir / f"{recording_id}_network_bursts.csv"
    summary_path = output_dir / f"{recording_id}_burst_well_summary.csv"
    metadata_path = output_dir / f"{recording_id}_burst_metadata.json"

    pd.DataFrame(
        burst_rows,
        columns=[
            "recording_id",
            "div",
            "well",
            "burst_id",
            "start_s",
            "end_s",
            "duration_s",
            "n_spikes",
            "n_channels",
            "peak_rate_hz",
            "mean_rate_hz",
        ],
    ).to_csv(burst_path, index=False)
    pd.DataFrame(well_rows).to_csv(summary_path, index=False)

    metadata = {
        "input_csv": str(input_path),
        "recording_id": recording_id,
        "div": div_value,
        "parameters": {
            "isi_n": int(args.isi_n),
            "isi_n_threshold_quantile": float(args.isi_n_threshold_quantile),
            "min_channels": int(args.min_channels),
            "min_spikes": int(args.min_spikes),
            "min_ibi_ms": float(args.min_ibi_ms),
        },
        "algorithm_note": "Single-channel pooled approximation of a Bakkum-style network-burst detector using log(ISI_N) thresholding.",
        "emitted_metrics": {
            "mean_isi_within_bursts_ms": "Mean ISI in milliseconds between consecutive pooled spikes that both fall inside the same detected burst window.",
            "mean_isi_outside_bursts_ms": "Mean ISI in milliseconds between consecutive pooled spikes that both fall outside every detected burst window.",
        },
        "wells": metadata_wells,
    }
    metadata_path.write_text(json.dumps(metadata, indent=2), encoding="utf-8")

    print(f"Wrote: {burst_path}")
    print(f"Wrote: {summary_path}")
    print(f"Wrote: {metadata_path}")
    print(f"Wells processed: {len(well_rows)}")
    print(f"Bursts detected: {len(burst_rows)}")


if __name__ == "__main__":
    main()
