#!/usr/bin/env python3
"""Compute structure-function coupling against simple MEA structural priors.

Inputs are an STTC/connectivity edge CSV, optional electrode coordinate table,
and a Stage-1 channel summary containing firing-rate values. The script compares
upper-triangle functional weights against inverse distance, 8-neighborhood, and
firing-rate co-activity priors per recording/well/method.

Outputs:
  <prefix>_structure_function.csv
  <prefix>_structure_function_metadata.json
"""

from __future__ import annotations

import argparse
import json
import math
from itertools import combinations
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

from axion_layouts import channel_to_xy, parse_channel_id
from _advanced_topology import build_graph_data, canonical_prefix, load_connectivity, parse_subset, stable_seed


VERSION = "1.0"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Compute structure-function coupling for MEA STTC graphs")
    parser.add_argument("--input-csv", required=True, help="STTC/connectivity edge CSV")
    parser.add_argument("--plate-layout-csv", help="Optional node coordinate table with node/x/y or electrode/x/y")
    parser.add_argument("--channel-summary-csv", required=True, help="Stage-1 channel summary with firing-rate values")
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--prefix", help="Output prefix")
    parser.add_argument("--methods", default="sttc")
    parser.add_argument("--wells", help="Comma-separated well subset")
    parser.add_argument("--n-perm", type=int, default=1000)
    parser.add_argument("--random-seed", type=int, default=42)
    parser.add_argument("--respect-kept", dest="respect_kept", action="store_true", default=True)
    parser.add_argument("--ignore-kept", dest="respect_kept", action="store_false")
    return parser.parse_args()


def first_col(df: pd.DataFrame, candidates: List[str]) -> str | None:
    normalized = {col.lower().replace("_", " ").strip(): col for col in df.columns}
    for candidate in candidates:
        key = candidate.lower().replace("_", " ").strip()
        if key in normalized:
            return normalized[key]
    return None


def load_coords(path: str | None) -> Dict[Tuple[str, str], Tuple[float, float]]:
    coords: Dict[Tuple[str, str], Tuple[float, float]] = {}
    if not path:
        return coords
    df = pd.read_csv(path)
    well_col = first_col(df, ["well", "well_id"])
    node_col = first_col(df, ["node", "electrode", "channel", "source"])
    x_col = first_col(df, ["x", "x_coord", "col"])
    y_col = first_col(df, ["y", "y_coord", "row"])
    if node_col is None or x_col is None or y_col is None:
        return coords
    for _, row in df.iterrows():
        well = str(row.get(well_col, "")).upper() if well_col else ""
        node = str(row.get(node_col, "")).strip()
        try:
            coords[(well, node)] = (float(row.get(x_col)), float(row.get(y_col)))
            coords[("", node)] = coords[(well, node)]
        except (TypeError, ValueError):
            continue
    return coords


def node_xy(well: str, node: str, coords: Dict[Tuple[str, str], Tuple[float, float]]) -> Tuple[float, float] | None:
    if (well.upper(), node) in coords:
        return coords[(well.upper(), node)]
    if ("", node) in coords:
        return coords[("", node)]
    channel = parse_channel_id(node)
    if channel is None:
        return None
    return channel_to_xy(channel)


def load_rates(path: str) -> Dict[Tuple[str, str], float]:
    df = pd.read_csv(path)
    well_col = first_col(df, ["well", "well_id"])
    node_col = first_col(df, ["electrode", "channel", "node", "source"])
    rate_col = first_col(df, ["firing_rate_hz", "mean_firing_rate_hz", "spike_rate_hz", "firing rate hz", "rate_hz"])
    if node_col is None or rate_col is None:
        raise ValueError("Channel summary must contain an electrode/channel/node column and a firing-rate column.")
    rates: Dict[Tuple[str, str], float] = {}
    for _, row in df.iterrows():
        well = str(row.get(well_col, "")).upper() if well_col else ""
        node = str(row.get(node_col, "")).strip()
        try:
            rate = float(row.get(rate_col))
        except (TypeError, ValueError):
            continue
        if math.isfinite(rate):
            rates[(well, node)] = rate
            rates[("", node)] = rate
    return rates


def rate_for(well: str, node: str, rates: Dict[Tuple[str, str], float]) -> float | None:
    return rates.get((well.upper(), node), rates.get(("", node)))


def corr_values(functional: np.ndarray, prior: np.ndarray) -> tuple[float, float]:
    mask = np.isfinite(functional) & np.isfinite(prior)
    if int(mask.sum()) < 3 or np.nanstd(functional[mask]) == 0 or np.nanstd(prior[mask]) == 0:
        return float("nan"), float("nan")
    return float(spearmanr(functional[mask], prior[mask]).statistic), float(pearsonr(functional[mask], prior[mask]).statistic)


def permutation_p(functional: np.ndarray, prior: np.ndarray, observed: float, n_perm: int, seed: int) -> float:
    mask = np.isfinite(functional) & np.isfinite(prior)
    if int(mask.sum()) < 3 or not math.isfinite(observed):
        return float("nan")
    rng = np.random.default_rng(seed)
    values = []
    prior_valid = prior[mask].copy()
    functional_valid = functional[mask]
    for _ in range(int(n_perm)):
        rng.shuffle(prior_valid)
        values.append(float(spearmanr(functional_valid, prior_valid).statistic))
    values_arr = np.asarray([value for value in values if math.isfinite(value)])
    return float((1.0 + np.sum(np.abs(values_arr) >= abs(observed))) / (values_arr.size + 1.0)) if values_arr.size else float("nan")


def main() -> None:
    args = parse_args()
    input_path = Path(args.input_csv).resolve()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    prefix = canonical_prefix(input_path, args.prefix)
    df = load_connectivity(input_path, parse_subset(args.methods), parse_subset(args.wells, upper=True), bool(args.respect_kept))
    coords = load_coords(args.plate_layout_csv)
    rates = load_rates(args.channel_summary_csv)
    rows: List[Dict[str, object]] = []
    for key, group in df.groupby(["recording_id", "well", "method"], sort=False):
        graph_data = build_graph_data(group)
        node_index = {node: idx for idx, node in enumerate(graph_data.nodes)}
        functional: List[float] = []
        priors: Dict[str, List[float]] = {"inverse_distance": [], "eight_neighborhood": [], "firing_rate_coactivity": []}
        for source, target in combinations(graph_data.nodes, 2):
            i, j = node_index[source], node_index[target]
            functional.append(float(graph_data.weights[i, j]))
            xy_a = node_xy(graph_data.well, source, coords)
            xy_b = node_xy(graph_data.well, target, coords)
            if xy_a is None or xy_b is None:
                distance = float("nan")
            else:
                distance = math.hypot(xy_a[0] - xy_b[0], xy_a[1] - xy_b[1])
            priors["inverse_distance"].append(1.0 / (distance + 1e-9) if math.isfinite(distance) and distance > 0 else float("nan"))
            priors["eight_neighborhood"].append(1.0 if math.isfinite(distance) and 0 < distance <= math.sqrt(2.0) else 0.0)
            r_a = rate_for(graph_data.well, source, rates)
            r_b = rate_for(graph_data.well, target, rates)
            priors["firing_rate_coactivity"].append(1.0 / (abs(r_a - r_b) + 1e-9) if r_a is not None and r_b is not None else float("nan"))
        func_arr = np.asarray(functional, dtype=float)
        for prior_name, values in priors.items():
            prior_arr = np.asarray(values, dtype=float)
            rho, pearson = corr_values(func_arr, prior_arr)
            rows.append(
                {
                    "recording_id": graph_data.recording_id,
                    "div": graph_data.div,
                    "well": graph_data.well,
                    "method": graph_data.method,
                    "prior": prior_name,
                    "rho_spearman": rho,
                    "r_pearson": pearson,
                    "p_perm": permutation_p(func_arr, prior_arr, rho, int(args.n_perm), stable_seed(args.random_seed, graph_data.recording_id, graph_data.well, graph_data.method, prior_name)),
                    "n_edges": int(np.sum(np.isfinite(func_arr) & np.isfinite(prior_arr))),
                    "seed": int(args.random_seed),
                }
            )
    out_path = output_dir / f"{prefix}_structure_function.csv"
    metadata_path = output_dir / f"{prefix}_structure_function_metadata.json"
    pd.DataFrame(rows).to_csv(out_path, index=False)
    metadata = {
        "version": VERSION,
        "input_csv": str(input_path),
        "channel_summary_csv": str(Path(args.channel_summary_csv).resolve()),
        "plate_layout_csv": str(Path(args.plate_layout_csv).resolve()) if args.plate_layout_csv else None,
        "outputs_prefix": prefix,
        "parameters": {"n_perm": int(args.n_perm), "random_seed": int(args.random_seed), "methods": args.methods, "wells": args.wells, "respect_kept": bool(args.respect_kept)},
        "records_written": len(rows),
    }
    metadata_path.write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    print(f"Wrote: {out_path}")
    print(f"Wrote: {metadata_path}")


if __name__ == "__main__":
    main()
