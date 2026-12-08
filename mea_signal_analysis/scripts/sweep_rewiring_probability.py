#!/usr/bin/env python3
"""Sweep Watts-Strogatz rewiring probability for reference small-world curves.

Inputs may be either an STTC/connectivity edge CSV, from which node count and
edge density are inferred per recording/well/method, or explicit --n-nodes and
--edge-density values for a standalone reference sweep.

Outputs:
  <prefix>_rewiring_sweep.csv
  <prefix>_rewiring_sweep_metadata.json
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Dict, List

import networkx as nx
import numpy as np
import pandas as pd

from _advanced_topology import build_graph_data, canonical_prefix, load_connectivity, parse_subset, stable_seed


VERSION = "1.0"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Sweep Watts-Strogatz rewiring probability for small-world reference curves")
    parser.add_argument("--input-csv", help="Optional STTC/connectivity edge CSV used to infer N and density per well")
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--prefix", help="Output prefix")
    parser.add_argument("--methods", default="sttc", help="Comma-separated method subset for edge CSV input")
    parser.add_argument("--wells", help="Comma-separated well subset")
    parser.add_argument("--n-nodes", type=int, help="Standalone node count when --input-csv is omitted")
    parser.add_argument("--edge-density", type=float, help="Standalone edge density when --input-csv is omitted")
    parser.add_argument("--n-graphs", type=int, default=100)
    parser.add_argument("--random-seed", type=int, default=42)
    parser.add_argument("--respect-kept", dest="respect_kept", action="store_true", default=True)
    parser.add_argument("--ignore-kept", dest="respect_kept", action="store_false")
    return parser.parse_args()


def ws_degree(n_nodes: int, density: float) -> int:
    if n_nodes < 3:
        return 0
    k = int(round(float(density) * float(n_nodes - 1)))
    k = max(2, min(k, n_nodes - 1))
    if k % 2 == 1:
        k = k + 1 if k < n_nodes - 1 else k - 1
    return max(2, min(k, n_nodes - 1))


def graph_path_length(graph: nx.Graph) -> float:
    if graph.number_of_nodes() < 2 or graph.number_of_edges() == 0:
        return float("nan")
    if nx.is_connected(graph):
        return float(nx.average_shortest_path_length(graph))
    largest = graph.subgraph(max(nx.connected_components(graph), key=len)).copy()
    if largest.number_of_nodes() < 2:
        return float("nan")
    return float(nx.average_shortest_path_length(largest))


def sweep_one(spec: Dict[str, object], n_graphs: int, base_seed: int) -> List[Dict[str, object]]:
    n_nodes = int(spec["n_nodes"])
    density = float(spec["edge_density"])
    k = ws_degree(n_nodes, density)
    if n_nodes < 3 or k < 2:
        raise ValueError("Watts-Strogatz reference requires at least 3 nodes and mean degree >= 2.")
    p_grid = np.logspace(-4, 0, 25)
    rows: List[Dict[str, object]] = []
    c0 = l0 = float("nan")
    for p in [0.0, *p_grid.tolist()]:
        c_values: List[float] = []
        l_values: List[float] = []
        for idx in range(int(n_graphs)):
            seed = stable_seed(base_seed, spec.get("recording_id", "reference"), spec.get("well", ""), spec.get("method", "ws"), p, idx)
            graph = nx.watts_strogatz_graph(n_nodes, k, float(p), seed=seed)
            c_values.append(float(nx.average_clustering(graph)))
            l_values.append(graph_path_length(graph))
        c_mean = float(np.nanmean(c_values))
        l_mean = float(np.nanmean(l_values))
        if p == 0.0:
            c0, l0 = c_mean, l_mean
            continue
        c_norm = c_mean / c0 if math.isfinite(c0) and c0 > 0 else float("nan")
        l_norm = l_mean / l0 if math.isfinite(l0) and l0 > 0 else float("nan")
        rows.append(
            {
                "recording_id": spec.get("recording_id", "reference"),
                "div": spec.get("div", ""),
                "well": spec.get("well", "reference"),
                "method": spec.get("method", "watts_strogatz"),
                "n_nodes": n_nodes,
                "edge_density": density,
                "mean_degree_k": k,
                "p": float(p),
                "C": c_mean,
                "L": l_mean,
                "C_norm": c_norm,
                "L_norm": l_norm,
                "sigma_ref": (c_norm / l_norm) if math.isfinite(c_norm) and math.isfinite(l_norm) and l_norm > 0 else float("nan"),
                "n_graphs": int(n_graphs),
                "seed": int(base_seed),
            }
        )
    return rows


def infer_specs(args: argparse.Namespace) -> tuple[List[Dict[str, object]], Path | None]:
    if args.input_csv:
        input_path = Path(args.input_csv).resolve()
        df = load_connectivity(input_path, parse_subset(args.methods), parse_subset(args.wells, upper=True), bool(args.respect_kept))
        specs: List[Dict[str, object]] = []
        for key, group in df.groupby(["recording_id", "well", "method"], sort=False):
            graph_data = build_graph_data(group)
            n_nodes = len(graph_data.nodes)
            possible = n_nodes * (n_nodes - 1) / 2
            density = float(np.count_nonzero(np.triu(graph_data.weights > 0, k=1)) / possible) if possible else float("nan")
            specs.append(
                {
                    "recording_id": graph_data.recording_id,
                    "div": graph_data.div,
                    "well": graph_data.well,
                    "method": graph_data.method,
                    "n_nodes": n_nodes,
                    "edge_density": density,
                }
            )
        return specs, input_path
    if args.n_nodes is None or args.edge_density is None:
        raise ValueError("Provide either --input-csv or both --n-nodes and --edge-density.")
    return [{"recording_id": "reference", "div": "", "well": "reference", "method": "watts_strogatz", "n_nodes": args.n_nodes, "edge_density": args.edge_density}], None


def main() -> None:
    args = parse_args()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    specs, input_path = infer_specs(args)
    prefix = canonical_prefix(input_path or Path("rewiring_sweep"), args.prefix)
    rows: List[Dict[str, object]] = []
    for spec in specs:
        rows.extend(sweep_one(spec, int(args.n_graphs), int(args.random_seed)))
    out_path = output_dir / f"{prefix}_rewiring_sweep.csv"
    metadata_path = output_dir / f"{prefix}_rewiring_sweep_metadata.json"
    pd.DataFrame(rows).to_csv(out_path, index=False)
    metadata = {
        "version": VERSION,
        "input_csv": str(input_path) if input_path else None,
        "outputs_prefix": prefix,
        "parameters": {
            "n_graphs": int(args.n_graphs),
            "random_seed": int(args.random_seed),
            "methods": args.methods,
            "wells": args.wells,
            "respect_kept": bool(args.respect_kept),
        },
        "notes": "Watts-Strogatz curves are reference null sweeps, not generative fits to MEA data.",
        "records_written": len(rows),
    }
    metadata_path.write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    print(f"Wrote: {out_path}")
    print(f"Wrote: {metadata_path}")


if __name__ == "__main__":
    main()
