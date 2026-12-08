#!/usr/bin/env python3
"""Compute sliding-window MEA network metrics and state labels."""

from __future__ import annotations

import argparse
import csv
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
    classify_spatial_distance,
    coordinate_for_electrode,
    detect_states,
    distance_quantile,
    possible_pair_distances,
    stable_seed,
    threshold_graph_data,
)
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
from compute_connectivity_sttc import compute_sttc


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Compute sliding-window functional networks from spike CSVs")
    parser.add_argument("--spike-csv", required=True, help="Input Axion spike-list CSV")
    parser.add_argument("--output-dir", required=True, help="Directory for window metrics")
    parser.add_argument("--prefix", help="Output prefix")
    parser.add_argument("--method", default="sttc", choices=["sttc"], help="Window connectivity method")
    parser.add_argument("--window-size-s", type=float, default=60.0, help="Sliding window size in seconds")
    parser.add_argument("--step-size-s", type=float, default=20.0, help="Sliding step size in seconds")
    parser.add_argument("--lag-ms", type=float, default=50.0, help="STTC lag in ms")
    parser.add_argument("--min-spikes-per-train", type=int, default=10, help="Minimum spikes per electrode per window")
    parser.add_argument("--min-active-electrodes", type=int, default=4, help="Minimum active electrodes per valid window")
    parser.add_argument("--density", type=float, default=0.15, help="Fixed density used to threshold positive window edges")
    parser.add_argument("--wells", help="Comma-separated well subset")
    parser.add_argument("--random-seed", type=int, default=42, help="Deterministic state clustering seed")
    parser.add_argument("--max-states", type=int, default=4, help="Maximum window states")
    parser.add_argument("--electrode-spacing-um", type=float, help="Optional spacing for short/long edge distances")
    parser.add_argument("--encoding", default="utf-8-sig")
    return parser.parse_args()


def parse_wells(raw: str | None) -> set[str] | None:
    if not raw:
        return None
    values = {token.strip().upper() for token in raw.split(",") if token.strip()}
    return values or None


def load_spikes(path: Path, encoding: str, wells: set[str] | None) -> Dict[str, Dict[str, np.ndarray]]:
    grouped: Dict[str, Dict[str, List[float]]] = {}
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
            if not well or (wells is not None and well not in wells):
                continue
            grouped.setdefault(well, {}).setdefault(electrode, []).append(float(time_s))
    out: Dict[str, Dict[str, np.ndarray]] = {}
    for well, trains in grouped.items():
        out[well] = {electrode: np.asarray(sorted(values), dtype=float) for electrode, values in trains.items()}
    if not out:
        raise ValueError("No usable spikes remain after filtering.")
    return out


def sliced_train(train: np.ndarray, start_s: float, end_s: float) -> np.ndarray:
    left = np.searchsorted(train, start_s, side="left")
    right = np.searchsorted(train, end_s, side="right")
    return train[left:right]


def make_window_edges(
    recording_id: str,
    div_text: str,
    well: str,
    window_idx: int,
    start_s: float,
    end_s: float,
    trains: Dict[str, np.ndarray],
    lag_ms: float,
    density: float,
    spacing_um: float | None,
) -> tuple[List[Dict[str, object]], GraphData, Dict[str, float]]:
    active = {electrode: spikes for electrode, spikes in trains.items() if len(spikes) > 0}
    electrodes = sorted(active.keys())
    rows: List[Dict[str, object]] = []
    coords = {electrode: coordinate_for_electrode(electrode, spacing_um) for electrode in electrodes}
    coords = {key: value for key, value in coords.items() if value is not None}
    possible_distances = possible_pair_distances(coords)
    dt_s = lag_ms / 1000.0
    for i in range(len(electrodes)):
        for j in range(i + 1, len(electrodes)):
            source = electrodes[i]
            target = electrodes[j]
            value = compute_sttc(active[source], active[target], dt_s, start_s, end_s)
            if value <= 0 or not math.isfinite(value):
                continue
            source_xy = coords.get(source)
            target_xy = coords.get(target)
            if source_xy is not None and target_xy is not None:
                distance = float(math.hypot(source_xy[0] - target_xy[0], source_xy[1] - target_xy[1]))
                q = distance_quantile(distance, possible_distances)
                spatial_class = classify_spatial_distance(q, 0.33, 0.67)
            else:
                distance = q = float("nan")
                spatial_class = "unknown"
            rows.append(
                {
                    "recording_id": recording_id,
                    "div": div_text,
                    "well": well,
                    "window_idx": int(window_idx),
                    "window_start_s": float(start_s),
                    "window_end_s": float(end_s),
                    "source": source,
                    "target": target,
                    "method": "sttc",
                    "weight": float(value),
                    "edge_distance": distance,
                    "distance_quantile": q,
                    "spatial_class": spatial_class,
                }
            )
    edge_df = pd.DataFrame(rows)
    if edge_df.empty:
        graph = GraphData(recording_id, div_text, well, "sttc", electrodes, np.zeros((len(electrodes), len(electrodes))))
    else:
        edge_df["weight_numeric"] = pd.to_numeric(edge_df["weight"], errors="coerce")
        graph = build_graph_data(edge_df, nodes=electrodes)
        graph = threshold_graph_data(graph, density)
        kept = set()
        for a, b in zip(*np.where(np.triu(graph.weights, k=1) > 0)):
            kept.add(tuple(sorted((graph.nodes[int(a)], graph.nodes[int(b)]))))
        for row in rows:
            row["kept"] = tuple(sorted((str(row["source"]), str(row["target"])))) in kept
    short_strength = sum(float(row["weight"]) for row in rows if row.get("kept", False) and row.get("spatial_class") == "short_range")
    long_strength = sum(float(row["weight"]) for row in rows if row.get("kept", False) and row.get("spatial_class") == "long_range")
    return rows, graph, {"short_range_strength": float(short_strength), "long_range_strength": float(long_strength)}


def state_name(row: pd.Series) -> str:
    if bool(row.get("synchronized_state_candidate", False)):
        return "synchronized_state_candidate"
    if row.get("global_efficiency_rank", 0.0) >= 0.66 and row.get("modularity_rank", 1.0) <= 0.34:
        return "integrated_state"
    if row.get("modularity_rank", 0.0) >= 0.66:
        return "modular_state"
    return "intermediate_state"


def main() -> None:
    args = parse_args()
    input_path = Path(args.spike_csv).resolve()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    prefix = args.prefix or sanitize_recording_id(input_path.name)
    div_number = extract_div_number(prefix, input_path.name)
    div_text = "" if div_number is None else str(div_number)
    spikes = load_spikes(input_path, args.encoding, parse_wells(args.wells))

    metric_rows: List[Dict[str, object]] = []
    edge_rows: List[Dict[str, object]] = []
    for well in sorted(spikes.keys(), key=well_sort_key):
        trains = spikes[well]
        all_times = np.concatenate(list(trains.values()))
        start_global = float(np.min(all_times))
        end_global = float(np.max(all_times))
        window_idx = 0
        start = start_global
        while start + float(args.window_size_s) <= end_global + 1e-9:
            end = start + float(args.window_size_s)
            window_trains = {
                electrode: sliced_train(train, start, end)
                for electrode, train in trains.items()
            }
            active = {electrode: train for electrode, train in window_trains.items() if len(train) >= int(args.min_spikes_per_train)}
            total_spikes = int(sum(len(train) for train in window_trains.values()))
            active_electrodes = int(len(active))
            qc_reason = ""
            if active_electrodes < int(args.min_active_electrodes):
                qc_reason = "low_active_electrode_count"
                graph = GraphData(prefix, div_text, well, "sttc", sorted(window_trains.keys()), np.zeros((len(window_trains), len(window_trains))))
                spatial = {"short_range_strength": float("nan"), "long_range_strength": float("nan")}
                rows = []
            else:
                rows, graph, spatial = make_window_edges(prefix, div_text, well, window_idx, start, end, active, float(args.lag_ms), float(args.density), args.electrode_spacing_um)
                edge_rows.extend(rows)
            metrics = base_graph_metrics(graph)
            metric_rows.append(
                {
                    "recording_id": prefix,
                    "div": div_text,
                    "well": well,
                    "method": "sttc",
                    "window_idx": int(window_idx),
                    "window_start_s": float(start),
                    "window_end_s": float(end),
                    "window_center_s": float((start + end) / 2.0),
                    "window_size_s": float(args.window_size_s),
                    "step_size_s": float(args.step_size_s),
                    "total_spikes": total_spikes,
                    "firing_rate_hz": float(total_spikes / float(args.window_size_s)),
                    "active_electrodes": active_electrodes,
                    "recruited_fraction": float(active_electrodes / max(1, len(window_trains))),
                    **metrics,
                    **spatial,
                    "synchrony_index": float(metrics.get("mean_weight", float("nan"))),
                    "qc_reason": qc_reason,
                }
            )
            window_idx += 1
            start += float(args.step_size_s)

    metrics_df = pd.DataFrame(metric_rows)
    if not metrics_df.empty:
        feature_cols = ["firing_rate_hz", "density", "mean_weight", "global_efficiency", "mean_weighted_clustering", "modularity_Q", "long_range_strength"]
        metrics_df["state_id"] = -1
        for (recording_id, well), idx in metrics_df.groupby(["recording_id", "well"]).groups.items():
            features = metrics_df.loc[idx, [col for col in feature_cols if col in metrics_df.columns]].copy()
            labels = detect_states(features, stable_seed(args.random_seed, recording_id, well), max_states=int(args.max_states))
            metrics_df.loc[idx, "state_id"] = labels
        for col in ["firing_rate_hz", "density", "global_efficiency", "modularity_Q", "long_range_strength"]:
            if col in metrics_df.columns:
                metrics_df[f"{col}_rank"] = metrics_df.groupby(["recording_id", "well"])[col].rank(pct=True)
        metrics_df["synchronized_state_candidate"] = (
            (metrics_df.get("firing_rate_hz_rank", 0) >= 0.80)
            & (metrics_df.get("density_rank", 0) >= 0.70)
            & (metrics_df.get("recruited_fraction", 0) >= 0.70)
            & (metrics_df.get("modularity_Q_rank", 1) <= 0.35)
            & (metrics_df.get("global_efficiency_rank", 0) >= 0.70)
        )
        metrics_df["state_label"] = metrics_df.apply(state_name, axis=1)
        metrics_df["state_transition"] = metrics_df.groupby(["recording_id", "well"])["state_id"].diff().fillna(0).ne(0)
        metrics_df["metastability_sd_synchrony"] = metrics_df.groupby(["recording_id", "well"])["synchrony_index"].transform("std")
        metrics_df["metastability_sd_state_vector"] = metrics_df.groupby(["recording_id", "well"])["global_efficiency"].transform("std")
        metrics_df["transition_count"] = metrics_df.groupby(["recording_id", "well"])["state_transition"].transform("sum").astype(int)

    metrics_path = output_dir / f"{prefix}_sliding_window_metrics.csv"
    states_path = output_dir / f"{prefix}_sliding_window_states.csv"
    edges_path = output_dir / f"{prefix}_sliding_window_edges.csv"
    metadata_path = output_dir / f"{prefix}_sliding_window_metadata.json"
    metrics_df.to_csv(metrics_path, index=False)
    state_cols = [col for col in ["recording_id", "div", "well", "window_idx", "window_start_s", "window_end_s", "state_id", "state_label", "synchronized_state_candidate", "state_transition"] if col in metrics_df.columns]
    metrics_df[state_cols].to_csv(states_path, index=False)
    pd.DataFrame(edge_rows).to_csv(edges_path, index=False)
    metadata = {
        "input_csv": str(input_path),
        "outputs_prefix": prefix,
        "method": "sttc",
        "parameters": {
            "window_size_s": float(args.window_size_s),
            "step_size_s": float(args.step_size_s),
            "lag_ms": float(args.lag_ms),
            "min_spikes_per_train": int(args.min_spikes_per_train),
            "min_active_electrodes": int(args.min_active_electrodes),
            "density": float(args.density),
            "random_seed": int(args.random_seed),
        },
        "state_detection_note": "Window states are clustered from observed feature vectors and then labeled descriptively from their measured metrics; seizure-like labels are candidate flags, not diagnoses.",
        "records_written": {"metric_rows": len(metrics_df), "edge_rows": len(edge_rows)},
    }
    metadata_path.write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    print(f"Wrote: {metrics_path}")
    print(f"Wrote: {states_path}")
    print(f"Wrote: {edges_path}")
    print(f"Wrote: {metadata_path}")


if __name__ == "__main__":
    main()
