#!/usr/bin/env python3
"""AxIS Navigator-style ISI-threshold burst detection for Axion spike-list CSVs.

This is a second, independent burst detector that mirrors the fixed-threshold
algorithm exposed in AxIS Navigator (see the "Single Electrode Bursts" and
"Network Bursts" panels), as opposed to the adaptive log(ISI_N) detector in
``detect_network_bursts.py``.

Algorithm
---------
Single-electrode burst (ISI Threshold method)
    For each electrode's time-sorted spikes, a burst is a maximal run of spikes
    in which every consecutive inter-spike interval is <= ``max_isi`` seconds.
    The run is accepted when it contains at least ``min_spikes`` spikes.

Network burst
    The same ISI-threshold run detection is applied to the *pooled* well spike
    train (all electrodes merged and time-sorted) using the network ``max_isi``
    and ``min_spikes``. A pooled run is accepted as a network burst only when the
    number of distinct participating electrodes is at least
    ``min_participation_frac`` of the electrode denominator (active electrodes by
    default, or a fixed ``--total-electrodes`` count).

The core ``detect_*`` functions take numpy arrays and are importable so the
raster plotter can reuse them for on-the-fly overlays.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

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

# AxIS Navigator defaults (from the Single Electrode / Network Bursts panels).
DEFAULT_SE_MAX_ISI_MS = 100.0
DEFAULT_SE_MIN_SPIKES = 5
DEFAULT_NET_MAX_ISI_MS = 100.0
DEFAULT_NET_MIN_SPIKES = 50
DEFAULT_MIN_PARTICIPATION_PCT = 35.0


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Detect single-electrode and network bursts with the AxIS ISI-threshold method"
    )
    parser.add_argument("--input-csv", required=True, help="Input Axion spike-list CSV")
    parser.add_argument("--output-dir", required=True, help="Directory for burst outputs")
    parser.add_argument("--prefix", help="Output prefix (default: derived from input filename)")
    parser.add_argument(
        "--se-max-isi-ms",
        type=float,
        default=DEFAULT_SE_MAX_ISI_MS,
        help="Single-electrode burst: maximum inter-spike interval (ms)",
    )
    parser.add_argument(
        "--se-min-spikes",
        type=int,
        default=DEFAULT_SE_MIN_SPIKES,
        help="Single-electrode burst: minimum number of spikes",
    )
    parser.add_argument(
        "--net-max-isi-ms",
        type=float,
        default=DEFAULT_NET_MAX_ISI_MS,
        help="Network burst: maximum inter-spike interval (ms) on the pooled train",
    )
    parser.add_argument(
        "--net-min-spikes",
        type=int,
        default=DEFAULT_NET_MIN_SPIKES,
        help="Network burst: minimum number of pooled spikes",
    )
    parser.add_argument(
        "--min-participation-pct",
        type=float,
        default=DEFAULT_MIN_PARTICIPATION_PCT,
        help="Network burst: minimum participating electrodes (%% of denominator)",
    )
    parser.add_argument(
        "--total-electrodes",
        type=int,
        default=None,
        help="Fixed participation denominator (e.g. 16). Default: active electrodes per well.",
    )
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


def detect_isi_threshold_runs(
    times: np.ndarray,
    max_isi_s: float,
    min_spikes: int,
) -> List[Tuple[int, int]]:
    """Return [start_idx, end_idx] index pairs (inclusive) of accepted ISI-threshold runs.

    ``times`` must be sorted ascending. A run grows while consecutive ISIs stay
    <= ``max_isi_s`` and is accepted when it spans at least ``min_spikes`` spikes.
    """
    n = times.size
    if n < max(2, min_spikes):
        return []
    runs: List[Tuple[int, int]] = []
    run_start = 0
    for i in range(1, n):
        if (times[i] - times[i - 1]) <= max_isi_s:
            continue
        # Gap too large: close the run [run_start, i-1].
        if (i - 1) - run_start + 1 >= min_spikes:
            runs.append((run_start, i - 1))
        run_start = i
    if (n - 1) - run_start + 1 >= min_spikes:
        runs.append((run_start, n - 1))
    return runs


def detect_single_electrode_bursts(
    times: np.ndarray,
    max_isi_s: float,
    min_spikes: int,
) -> List[Tuple[float, float, int]]:
    """Return (start_s, end_s, n_spikes) for accepted single-electrode bursts."""
    times = np.sort(np.asarray(times, dtype=float))
    return [
        (float(times[a]), float(times[b]), int(b - a + 1))
        for a, b in detect_isi_threshold_runs(times, max_isi_s, min_spikes)
    ]


def detect_network_bursts_isi(
    times: Sequence[float],
    electrodes: Sequence[str],
    *,
    max_isi_s: float,
    min_spikes: int,
    min_participation_frac: float,
    n_total_electrodes: Optional[int] = None,
) -> List[Dict[str, float]]:
    """Detect AxIS-style network bursts on a pooled well spike train.

    Parameters mirror the AxIS Network Bursts panel. ``n_total_electrodes`` sets
    the participation denominator; when ``None`` the count of active electrodes in
    this well is used. Returns one dict per accepted network burst.
    """
    times_arr = np.asarray(times, dtype=float)
    electrodes_arr = np.asarray(electrodes, dtype=object)
    if times_arr.size == 0:
        return []

    order = np.argsort(times_arr, kind="mergesort")
    times_arr = times_arr[order]
    electrodes_arr = electrodes_arr[order]

    denom = n_total_electrodes if n_total_electrodes else int(np.unique(electrodes_arr).size)
    if denom <= 0:
        return []
    min_channels = max(1, int(math.ceil(min_participation_frac * denom)))

    bursts: List[Dict[str, float]] = []
    for a, b in detect_isi_threshold_runs(times_arr, max_isi_s, min_spikes):
        burst_times = times_arr[a : b + 1]
        burst_channels = int(np.unique(electrodes_arr[a : b + 1]).size)
        if burst_channels < min_channels:
            continue
        start_s = float(burst_times[0])
        end_s = float(burst_times[-1])
        duration_s = max(0.0, end_s - start_s)
        n_spk = int(burst_times.size)
        diffs = np.diff(burst_times)
        positive = diffs[diffs > 0]
        peak_rate_hz = float(1.0 / np.min(positive)) if positive.size else float("nan")
        bursts.append(
            {
                "start_s": start_s,
                "end_s": end_s,
                "duration_s": duration_s,
                "n_spikes": n_spk,
                "n_channels": burst_channels,
                "participation_pct": 100.0 * burst_channels / denom,
                "mean_rate_hz": (n_spk / duration_s) if duration_s > 0 else float("nan"),
                "peak_rate_hz": peak_rate_hz,
            }
        )
    return bursts


def well_summary_row(
    recording_id: str,
    div: str,
    well: str,
    pooled: pd.DataFrame,
    net_bursts: List[Dict[str, float]],
    n_se_bursts: int,
    denom: int,
    qc_reason: str,
) -> Dict[str, object]:
    total_spikes = int(len(pooled))
    total_duration_s = (
        max(0.0, float(pooled["time_s"].max() - pooled["time_s"].min())) if not pooled.empty else 0.0
    )
    n_net = len(net_bursts)
    net_rate_per_min = (n_net / (total_duration_s / 60.0)) if total_duration_s > 0 else float("nan")
    spikes_in_bursts = sum(int(b["n_spikes"]) for b in net_bursts)
    fraction_in_bursts = (spikes_in_bursts / total_spikes) if total_spikes > 0 else float("nan")
    ibis = [
        max(0.0, net_bursts[i + 1]["start_s"] - net_bursts[i]["end_s"])
        for i in range(n_net - 1)
    ]
    mean_ibi_s = float(np.mean(ibis)) if ibis else float("nan")
    cv_ibi = (
        float(np.std(ibis, ddof=1) / np.mean(ibis))
        if len(ibis) >= 2 and np.mean(ibis) > 0
        else float("nan")
    )
    return {
        "recording_id": recording_id,
        "div": div,
        "well": well,
        "total_spikes": total_spikes,
        "active_electrodes": int(pooled["electrode"].nunique()) if not pooled.empty else 0,
        "participation_denominator": denom,
        "n_single_electrode_bursts": int(n_se_bursts),
        "n_network_bursts": n_net,
        "network_burst_rate_per_min": net_rate_per_min,
        "mean_duration_s": float(np.mean([b["duration_s"] for b in net_bursts])) if net_bursts else float("nan"),
        "mean_spikes_in_burst": float(np.mean([b["n_spikes"] for b in net_bursts])) if net_bursts else float("nan"),
        "mean_participation_pct": float(np.mean([b["participation_pct"] for b in net_bursts])) if net_bursts else float("nan"),
        "mean_inter_burst_interval_s": mean_ibi_s,
        "cv_inter_burst_interval": cv_ibi,
        "fraction_spikes_in_network_bursts": fraction_in_bursts if net_bursts else 0.0,
        "qc_reason": qc_reason,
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

    se_max_isi_s = max(0.0, float(args.se_max_isi_ms) / 1000.0)
    net_max_isi_s = max(0.0, float(args.net_max_isi_ms) / 1000.0)
    min_participation_frac = max(0.0, float(args.min_participation_pct) / 100.0)

    net_rows: List[Dict[str, object]] = []
    se_rows: List[Dict[str, object]] = []
    well_rows: List[Dict[str, object]] = []

    for well in sorted(spikes_df["well"].dropna().unique().tolist(), key=well_sort_key):
        pooled = spikes_df[spikes_df["well"] == well].sort_values(["time_s", "electrode"]).reset_index(drop=True)
        active_electrodes = int(pooled["electrode"].nunique())
        denom = int(args.total_electrodes) if args.total_electrodes else active_electrodes

        # Single-electrode bursts per channel.
        n_se = 0
        for electrode, grp in pooled.groupby("electrode"):
            for start_s, end_s, n_spk in detect_single_electrode_bursts(
                grp["time_s"].to_numpy(dtype=float), se_max_isi_s, int(args.se_min_spikes)
            ):
                n_se += 1
                se_rows.append(
                    {
                        "recording_id": recording_id,
                        "div": div_text,
                        "well": well,
                        "electrode": electrode,
                        "burst_id": n_se,
                        "start_s": start_s,
                        "end_s": end_s,
                        "duration_s": max(0.0, end_s - start_s),
                        "n_spikes": n_spk,
                    }
                )

        # Network bursts on the pooled train.
        net_bursts = detect_network_bursts_isi(
            pooled["time_s"].to_numpy(dtype=float),
            pooled["electrode"].to_numpy(dtype=object),
            max_isi_s=net_max_isi_s,
            min_spikes=int(args.net_min_spikes),
            min_participation_frac=min_participation_frac,
            n_total_electrodes=denom if args.total_electrodes else None,
        )
        for burst_index, burst in enumerate(net_bursts, start=1):
            net_rows.append(
                {
                    "recording_id": recording_id,
                    "div": div_text,
                    "well": well,
                    "burst_id": burst_index,
                    **burst,
                }
            )

        qc_reason = "" if active_electrodes > 0 else "no_spikes_in_well"
        well_rows.append(
            well_summary_row(recording_id, div_text, well, pooled, net_bursts, n_se, denom, qc_reason)
        )

    net_path = output_dir / f"{recording_id}_isi_network_bursts.csv"
    se_path = output_dir / f"{recording_id}_isi_single_electrode_bursts.csv"
    summary_path = output_dir / f"{recording_id}_isi_burst_well_summary.csv"
    metadata_path = output_dir / f"{recording_id}_isi_burst_metadata.json"

    pd.DataFrame(
        net_rows,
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
            "participation_pct",
            "mean_rate_hz",
            "peak_rate_hz",
        ],
    ).to_csv(net_path, index=False)
    pd.DataFrame(
        se_rows,
        columns=[
            "recording_id",
            "div",
            "well",
            "electrode",
            "burst_id",
            "start_s",
            "end_s",
            "duration_s",
            "n_spikes",
        ],
    ).to_csv(se_path, index=False)
    pd.DataFrame(well_rows).to_csv(summary_path, index=False)

    metadata = {
        "input_csv": str(input_path),
        "recording_id": recording_id,
        "div": div_value,
        "method": "axis-isi-threshold",
        "parameters": {
            "se_max_isi_ms": float(args.se_max_isi_ms),
            "se_min_spikes": int(args.se_min_spikes),
            "net_max_isi_ms": float(args.net_max_isi_ms),
            "net_min_spikes": int(args.net_min_spikes),
            "min_participation_pct": float(args.min_participation_pct),
            "total_electrodes": int(args.total_electrodes) if args.total_electrodes else None,
        },
        "algorithm_note": (
            "AxIS Navigator-style fixed ISI-threshold burst detection. Single-electrode "
            "bursts are maximal runs with consecutive ISI <= max_isi and >= min_spikes; "
            "network bursts apply the same rule to the pooled well train and require "
            ">= min participating electrodes."
        ),
    }
    metadata_path.write_text(json.dumps(metadata, indent=2), encoding="utf-8")

    print(f"Wrote: {net_path}")
    print(f"Wrote: {se_path}")
    print(f"Wrote: {summary_path}")
    print(f"Wrote: {metadata_path}")
    print(f"Wells processed: {len(well_rows)}")
    print(f"Network bursts detected: {len(net_rows)}")


if __name__ == "__main__":
    main()
