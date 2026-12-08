#!/usr/bin/env python3
"""Sweep fixed density or threshold quantiles to identify topology regimes."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Dict, List

import networkx as nx
import numpy as np
import pandas as pd

from _advanced_topology import (
    GraphData,
    base_graph_metrics,
    build_graph_data,
    canonical_prefix,
    graph_from_weights,
    load_connectivity,
    null_summary,
    parse_float_grid,
    parse_subset,
    sanitize_token,
    stable_seed,
    threshold_graph_data,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Sweep MEA graph topology over fixed density or threshold quantiles")
    parser.add_argument("--input-csv", required=True, help="Input connectivity edge table")
    parser.add_argument("--output-dir", required=True, help="Directory for sweep outputs")
    parser.add_argument("--prefix", help="Output prefix (default: input stem)")
    parser.add_argument("--methods", default="sttc", help="Comma-separated methods to include")
    parser.add_argument("--wells", help="Comma-separated well subset")
    parser.add_argument("--mode", choices=["fixed_density", "threshold_quantile"], default="fixed_density", help="Sweep mode; fixed_density is recommended")
    parser.add_argument("--density-grid", default="0.05,0.075,0.10,0.125,0.15,0.20,0.25,0.30", help="Comma-separated fixed densities")
    parser.add_argument("--threshold-quantile-grid", default="0.70,0.75,0.80,0.85,0.90,0.95", help="Quantiles used when --mode threshold_quantile")
    parser.add_argument("--random-seed", type=int, default=42, help="Deterministic null-model seed")
    parser.add_argument("--n-nulls", type=int, default=100, help="Null graphs per sweep point")
    parser.add_argument("--ws-p-grid", default="0,0.001,0.003,0.01,0.03,0.10,0.30,1.0", help="Watts-Strogatz p grid")
    parser.add_argument("--skip-watts-strogatz", action="store_true", help="Skip p-reference output")
    parser.add_argument("--respect-kept", dest="respect_kept", action="store_true", default=True)
    parser.add_argument("--ignore-kept", dest="respect_kept", action="store_false")
    return parser.parse_args()


def threshold_by_quantile(graph: GraphData, quantile: float) -> GraphData:
    weights = graph.weights.copy()
    positive = weights[np.triu_indices(weights.shape[0], k=1)]
    positive = positive[positive > 0]
    if positive.size == 0:
        return GraphData(graph.recording_id, graph.div, graph.well, graph.method, graph.nodes, np.zeros_like(weights))
    cutoff = float(np.quantile(positive, float(quantile)))
    thresholded = np.where(weights >= cutoff, weights, 0.0)
    np.fill_diagonal(thresholded, 0.0)
    return GraphData(graph.recording_id, graph.div, graph.well, graph.method, graph.nodes, thresholded)


def watts_strogatz_rows(graph: GraphData, density_grid: List[float], p_grid: List[float], seed: int) -> List[Dict[str, object]]:
    rows: List[Dict[str, object]] = []
    n_nodes = len(graph.nodes)
    if n_nodes < 4:
        return rows
    weights = graph.weights[np.triu_indices(n_nodes, k=1)]
    weights = weights[weights > 0]
    for density in density_grid:
        target_edges = max(1, int(round(float(density) * n_nodes * (n_nodes - 1) / 2)))
        mean_degree = max(2, int(round((2 * target_edges) / n_nodes)))
        if mean_degree % 2 == 1:
            mean_degree += 1
        mean_degree = min(mean_degree, n_nodes - 1 if (n_nodes - 1) % 2 == 0 else n_nodes - 2)
        if mean_degree < 2:
            continue
        for p_value in p_grid:
            seed_i = stable_seed(seed, graph.recording_id, graph.well, graph.method, density, p_value)
            template = nx.watts_strogatz_graph(n_nodes, mean_degree, float(p_value), seed=seed_i)
            matrix = nx.to_numpy_array(template, dtype=float)
            if weights.size:
                rng = np.random.default_rng(seed_i)
                edge_values = weights.copy()
                rng.shuffle(edge_values)
                edge_positions = np.argwhere(np.triu(matrix, k=1) > 0)
                for idx, (i, j) in enumerate(edge_positions):
                    matrix[i, j] = matrix[j, i] = float(edge_values[idx % edge_values.size])
            ws_graph = GraphData(graph.recording_id, graph.div, graph.well, graph.method, graph.nodes, matrix)
            metrics = base_graph_metrics(ws_graph)
            rows.append(
                {
                    "recording_id": graph.recording_id,
                    "div": graph.div,
                    "well": graph.well,
                    "method": graph.method,
                    "density_target": float(density),
                    "ws_p": float(p_value),
                    **metrics,
                }
            )
    return rows


def main() -> None:
    args = parse_args()
    input_path = Path(args.input_csv).resolve()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    prefix = canonical_prefix(input_path, args.prefix)

    df = load_connectivity(
        input_path,
        methods=parse_subset(args.methods),
        wells=parse_subset(args.wells, upper=True),
        respect_kept=bool(args.respect_kept),
    )
    density_grid = parse_float_grid(args.density_grid)
    threshold_grid = parse_float_grid(args.threshold_quantile_grid)
    ws_p_grid = parse_float_grid(args.ws_p_grid)
    rows: List[Dict[str, object]] = []
    ws_rows: List[Dict[str, object]] = []
    adjacency_dir = output_dir / f"{prefix}_adjacency_npz"
    adjacency_dir.mkdir(parents=True, exist_ok=True)

    grouped = df.groupby(["recording_id", "well", "method"], sort=False)
    for key in sorted(grouped.groups.keys(), key=lambda item: (str(item[0]), str(item[1]), str(item[2]))):
        full_graph = build_graph_data(grouped.get_group(key))
        sweep_values = density_grid if args.mode == "fixed_density" else threshold_grid
        for value in sweep_values:
            graph = threshold_graph_data(full_graph, value) if args.mode == "fixed_density" else threshold_by_quantile(full_graph, value)
            seed = stable_seed(args.random_seed, graph.recording_id, graph.well, graph.method, args.mode, value)
            metrics = null_summary(graph, int(args.n_nulls), seed=seed)
            adjacency_path = adjacency_dir / (
                f"{sanitize_token(graph.recording_id)}_{sanitize_token(graph.well)}_"
                f"{sanitize_token(graph.method)}_{sanitize_token(args.mode)}_{sanitize_token(value)}.npz"
            )
            np.savez_compressed(
                adjacency_path,
                weights=graph.weights,
                nodes=np.asarray(graph.nodes, dtype=object),
                recording_id=np.asarray([graph.recording_id], dtype=object),
                well=np.asarray([graph.well], dtype=object),
                method=np.asarray([graph.method], dtype=object),
                sweep_mode=np.asarray([args.mode], dtype=object),
                sweep_value=np.asarray([float(value)], dtype=float),
            )
            row = {
                "recording_id": graph.recording_id,
                "div": graph.div,
                "well": graph.well,
                "method": graph.method,
                "sweep_mode": args.mode,
                "sweep_value": float(value),
                "density_target": float(value) if args.mode == "fixed_density" else float("nan"),
                "threshold_quantile": float(value) if args.mode == "threshold_quantile" else float("nan"),
                "adjacency_npz": str(adjacency_path),
                **metrics,
            }
            rows.append(row)
        if not args.skip_watts_strogatz:
            ws_rows.extend(watts_strogatz_rows(full_graph, density_grid, ws_p_grid, int(args.random_seed)))

    sweep_path = output_dir / f"{prefix}_topology_sweep.csv"
    metadata_path = output_dir / f"{prefix}_topology_sweep_metadata.json"
    pd.DataFrame(rows).to_csv(sweep_path, index=False)
    outputs = {"sweep_csv": str(sweep_path), "adjacency_npz_dir": str(adjacency_dir)}
    if ws_rows:
        ws_path = output_dir / f"{prefix}_watts_strogatz_reference.csv"
        pd.DataFrame(ws_rows).to_csv(ws_path, index=False)
        outputs["watts_strogatz_reference_csv"] = str(ws_path)
        print(f"Wrote: {ws_path}")
    metadata = {
        "input_csv": str(input_path),
        "outputs_prefix": prefix,
        "outputs": outputs,
        "parameters": {
            "methods": sorted(df["method"].unique().tolist()),
            "wells": sorted(df["well"].unique().tolist()),
            "mode": args.mode,
            "density_grid": density_grid,
            "threshold_quantile_grid": threshold_grid,
            "random_seed": int(args.random_seed),
            "n_nulls": int(args.n_nulls),
            "respect_kept": bool(args.respect_kept),
        },
        "recommendation": "Use fixed_density as the primary mode to reduce threshold bias between conditions; threshold_quantile is provided as a sensitivity analysis.",
        "optimal_small_world_definition": "sigma > 1, omega close to 0, clustering above random nulls, path length close to random nulls, largest component not dominated by disconnection, and stability across density/threshold range.",
    }
    metadata_path.write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    print(f"Wrote: {sweep_path}")
    print(f"Wrote: {metadata_path}")


if __name__ == "__main__":
    main()
