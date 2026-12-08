#!/usr/bin/env python3
"""Compute per-well STTC functional connectivity for topology paper figures."""

from __future__ import annotations

import argparse
import json
import math
import sys
from itertools import combinations
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd

from axion_layouts import sanitize_recording_id, well_sort_key
from compute_connectivity_sttc import compute_sttc, load_spikes, parse_subset


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Compute per-well STTC edge tables and adjacency matrices")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--input-csv", help="One Axion spike-list CSV")
    group.add_argument("--input-dir", help="Directory of Axion spike-list CSVs")
    parser.add_argument("--pattern", default="*_spike_list.csv", help="Glob for --input-dir")
    parser.add_argument("--recursive", action="store_true", help="Use recursive glob for --input-dir")
    parser.add_argument("--output-dir", required=True, help="Directory for connectivity outputs")
    parser.add_argument("--wells", help="Optional comma-separated well subset")
    parser.add_argument("--dt-ms", type=float, default=20.0, choices=[5.0, 10.0, 20.0, 50.0], help="STTC Delta t in ms")
    parser.add_argument("--min-spikes-per-train", type=int, default=50)
    parser.add_argument("--shuffle", action="store_true", help="Also write jitter-shuffled null connectivity")
    parser.add_argument("--jitter-window-ms", type=float, default=100.0, help="Uniform jitter window width in ms")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--encoding", default="utf-8-sig")
    return parser.parse_args()


def discover_inputs(args: argparse.Namespace) -> List[Path]:
    if args.input_csv:
        return [Path(args.input_csv).resolve()]
    root = Path(args.input_dir).resolve()
    paths = root.rglob(args.pattern) if args.recursive else root.glob(args.pattern)
    files = sorted(path for path in paths if path.is_file())
    if not files:
        raise FileNotFoundError(f"No files found for pattern {args.pattern!r} under {root}")
    return files


def signed_lag_ms(source: np.ndarray, target: np.ndarray, dt_s: float) -> float:
    if source.size == 0 or target.size == 0:
        return float("nan")
    lags: List[float] = []
    for t in source:
        left = np.searchsorted(target, t - dt_s, side="left")
        right = np.searchsorted(target, t + dt_s, side="right")
        if right > left:
            candidates = target[left:right] - t
            lags.append(float(candidates[np.argmin(np.abs(candidates))]))
    return float(np.median(lags) * 1000.0) if lags else float("nan")


def jitter_trains(trains: Dict[str, np.ndarray], jitter_window_ms: float, seed: int) -> Dict[str, np.ndarray]:
    all_times = np.concatenate([values for values in trains.values() if values.size]) if trains else np.zeros(0)
    if all_times.size == 0:
        return {key: values.copy() for key, values in trains.items()}
    start_s = float(np.min(all_times))
    end_s = float(np.max(all_times))
    half_window_s = max(0.0, float(jitter_window_ms) / 1000.0 / 2.0)
    rng = np.random.default_rng(int(seed))
    out: Dict[str, np.ndarray] = {}
    for electrode, values in trains.items():
        jitter = rng.uniform(-half_window_s, half_window_s, size=values.size)
        out[electrode] = np.sort(np.clip(values + jitter, start_s, end_s))
    return out


def compute_rows(
    recording_id: str,
    well: str,
    trains: Dict[str, np.ndarray],
    dt_ms: float,
    min_spikes: int,
) -> tuple[List[dict[str, object]], np.ndarray, List[str]]:
    filtered = {k: np.asarray(v, dtype=float) for k, v in trains.items() if np.asarray(v).size >= int(min_spikes)}
    electrodes = sorted(filtered.keys())
    weights = np.zeros((len(electrodes), len(electrodes)), dtype=float)
    rows: List[dict[str, object]] = []
    if len(electrodes) < 2:
        return rows, weights, electrodes
    all_times = np.concatenate([filtered[e] for e in electrodes])
    start_s = float(np.min(all_times))
    end_s = float(np.max(all_times))
    dt_s = float(dt_ms) / 1000.0
    for i, j in combinations(range(len(electrodes)), 2):
        source = electrodes[i]
        target = electrodes[j]
        train_a = filtered[source]
        train_b = filtered[target]
        weight = compute_sttc(train_a, train_b, dt_s, start_s, end_s)
        lag = signed_lag_ms(train_a, train_b, dt_s)
        if math.isfinite(weight):
            weights[i, j] = weight
            weights[j, i] = weight
        rows.append(
            {
                "recording_id": recording_id,
                "well": well,
                "source": source,
                "target": target,
                "weight": float(weight),
                "lag_ms": lag,
                "method": "sttc",
                "dt_ms": float(dt_ms),
                "n_source": int(train_a.size),
                "n_target": int(train_b.size),
            }
        )
    return rows, weights, electrodes


def write_outputs(
    out_dir: Path,
    recording_id: str,
    well: str,
    dt_ms: float,
    rows: List[dict[str, object]],
    weights: np.ndarray,
    electrodes: List[str],
    suffix: str = "",
) -> list[str]:
    dt_token = f"dt{int(dt_ms)}ms"
    stem = f"connectivity_{recording_id}_{well}_{dt_token}{suffix}"
    csv_path = out_dir / f"{stem}.csv"
    npz_path = out_dir / f"{stem}_matrix.npz"
    columns = ["recording_id", "well", "source", "target", "weight", "lag_ms", "method", "dt_ms", "n_source", "n_target"]
    pd.DataFrame(rows, columns=columns).to_csv(csv_path, index=False)
    np.savez_compressed(npz_path, weights=weights, electrodes=np.asarray(electrodes, dtype=object), recording_id=recording_id, well=well, dt_ms=float(dt_ms))
    print(f"Wrote: {csv_path}")
    print(f"Wrote: {npz_path}")
    return [str(csv_path), str(npz_path)]


def main() -> None:
    args = parse_args()
    out_dir = Path(args.output_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    selected_wells = parse_subset(args.wells)
    outputs: List[str] = []
    metadata_rows: List[dict[str, object]] = []
    for input_path in discover_inputs(args):
        spikes_by_well, inferred_prefix, _div = load_spikes(input_path, args.encoding, selected_wells)
        recording_id = sanitize_recording_id(inferred_prefix)
        for well in sorted(spikes_by_well.keys(), key=well_sort_key):
            rows, weights, electrodes = compute_rows(recording_id, well, spikes_by_well[well], args.dt_ms, args.min_spikes_per_train)
            outputs.extend(write_outputs(out_dir, recording_id, well, args.dt_ms, rows, weights, electrodes))
            metadata_rows.append({"input_csv": str(input_path), "recording_id": recording_id, "well": well, "dt_ms": float(args.dt_ms), "electrodes": len(electrodes), "edges": len(rows), "shuffle": False})
            if args.shuffle:
                shuffled = jitter_trains(spikes_by_well[well], args.jitter_window_ms, args.seed + len(metadata_rows))
                s_rows, s_weights, s_electrodes = compute_rows(recording_id, well, shuffled, args.dt_ms, args.min_spikes_per_train)
                outputs.extend(write_outputs(out_dir, recording_id, well, args.dt_ms, s_rows, s_weights, s_electrodes, suffix="_shuffled"))
                metadata_rows.append({"input_csv": str(input_path), "recording_id": recording_id, "well": well, "dt_ms": float(args.dt_ms), "electrodes": len(s_electrodes), "edges": len(s_rows), "shuffle": True})
    metadata_path = out_dir / f"connectivity_dt{int(args.dt_ms)}ms_manifest.json"
    metadata_path.write_text(json.dumps({"parameters": vars(args), "outputs": outputs, "records": metadata_rows}, indent=2), encoding="utf-8")
    print(f"Wrote: {metadata_path}")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise
