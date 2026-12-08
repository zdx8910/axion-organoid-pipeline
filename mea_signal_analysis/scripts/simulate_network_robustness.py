#!/usr/bin/env python3
"""Simulate random and targeted node-removal robustness on STTC graphs.

Input is an STTC/connectivity edge CSV. Graphs are thresholded by absolute
weight or top-percentile before node removals. Rows report the largest
connected component, global efficiency, and mean clustering after each removal
fraction.

Outputs:
  <prefix>_robustness.csv
  <prefix>_robustness_metadata.json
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

from _advanced_topology import build_graph_data, canonical_prefix, global_efficiency_weighted, graph_from_weights, load_connectivity, parse_subset, stable_seed, threshold_graph_data


VERSION = "1.0"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Simulate MEA network robustness under node removal")
    parser.add_argument("--input-csv", required=True, help="STTC/connectivity edge CSV")
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--prefix", help="Output prefix")
    parser.add_argument("--methods", default="sttc")
    parser.add_argument("--wells", help="Comma-separated well subset")
    parser.add_argument("--threshold", type=float, help="Absolute weight threshold")
    parser.add_argument("--top-percentile", type=float, help="Retain strongest percentile of positive edges, e.g. 95")
    parser.add_argument("--strategy", default="random,degree,betweenness", help="Comma-separated: random,degree,betweenness")
    parser.add_argument("--step", type=float, default=0.05)
    parser.add_argument("--max-fraction", type=float, default=0.5)
    parser.add_argument("--random-seed", type=int, default=42)
    parser.add_argument("--respect-kept", dest="respect_kept", action="store_true", default=True)
    parser.add_argument("--ignore-kept", dest="respect_kept", action="store_false")
    return parser.parse_args()


def threshold_weights(weights: np.ndarray, threshold: float | None, top_percentile: float | None) -> np.ndarray:
    out = weights.copy()
    if threshold is not None:
        out[out < float(threshold)] = 0.0
    if top_percentile is not None:
        upper = out[np.triu_indices(out.shape[0], k=1)]
        positive = upper[upper > 0]
        if positive.size:
            cutoff = float(np.percentile(positive, float(top_percentile)))
            out[out < cutoff] = 0.0
    return out


def graph_metrics(graph: nx.Graph, n_start: int) -> Dict[str, float]:
    if graph.number_of_nodes() == 0:
        return {"lcc_size": 0.0, "lcc_fraction": 0.0, "global_efficiency": float("nan"), "mean_clustering": float("nan")}
    lcc_size = len(max(nx.connected_components(graph), key=len)) if graph.number_of_edges() else 1
    return {
        "lcc_size": float(lcc_size),
        "lcc_fraction": float(lcc_size / n_start) if n_start else float("nan"),
        "global_efficiency": global_efficiency_weighted(graph),
        "mean_clustering": float(nx.average_clustering(graph, weight="weight")) if graph.number_of_nodes() else float("nan"),
    }


def removal_order(graph: nx.Graph, strategy: str, seed: int) -> List[str]:
    nodes = list(graph.nodes)
    if strategy == "random":
        rng = np.random.default_rng(seed)
        return [nodes[idx] for idx in rng.permutation(len(nodes))]
    if strategy == "degree":
        return [node for node, _ in sorted(graph.degree(weight="weight"), key=lambda item: (-item[1], str(item[0])))]
    if strategy == "betweenness":
        values = nx.betweenness_centrality(graph, weight="distance") if graph.number_of_edges() else {node: 0.0 for node in nodes}
        return [node for node, _ in sorted(values.items(), key=lambda item: (-item[1], str(item[0])))]
    raise ValueError(f"Unknown removal strategy: {strategy}")


def main() -> None:
    args = parse_args()
    input_path = Path(args.input_csv).resolve()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    prefix = canonical_prefix(input_path, args.prefix)
    strategies = [token.strip().lower() for token in str(args.strategy).split(",") if token.strip()]
    df = load_connectivity(input_path, parse_subset(args.methods), parse_subset(args.wells, upper=True), bool(args.respect_kept))
    rows: List[Dict[str, object]] = []
    fractions = np.arange(0.0, float(args.max_fraction) + (float(args.step) / 2.0), float(args.step))
    for key, group in df.groupby(["recording_id", "well", "method"], sort=False):
        graph_data = build_graph_data(group)
        weights = threshold_weights(graph_data.weights, args.threshold, args.top_percentile)
        graph = graph_from_weights(graph_data.nodes, weights)
        n_start = graph.number_of_nodes()
        possible = n_start * (n_start - 1) / 2
        initial_density = graph.number_of_edges() / possible if possible else float("nan")
        initial_lcc = len(max(nx.connected_components(graph), key=len)) if n_start and graph.number_of_edges() else min(1, n_start)
        for strategy in strategies:
            order = removal_order(graph, strategy, stable_seed(args.random_seed, graph_data.recording_id, graph_data.well, graph_data.method, strategy))
            for fraction in fractions:
                n_remove = min(len(order), int(round(float(fraction) * n_start)))
                reduced = graph.copy()
                reduced.remove_nodes_from(order[:n_remove])
                metrics = graph_metrics(reduced, n_start)
                rows.append(
                    {
                        "recording_id": graph_data.recording_id,
                        "div": graph_data.div,
                        "well": graph_data.well,
                        "method": graph_data.method,
                        "strategy": strategy,
                        "fraction_removed": float(fraction),
                        **metrics,
                        "initial_density": float(initial_density),
                        "initial_lcc_size": int(initial_lcc),
                        "initial_connected": bool(initial_lcc == n_start),
                        "seed": int(args.random_seed),
                    }
                )
    out_path = output_dir / f"{prefix}_robustness.csv"
    metadata_path = output_dir / f"{prefix}_robustness_metadata.json"
    pd.DataFrame(rows).to_csv(out_path, index=False)
    metadata = {
        "version": VERSION,
        "input_csv": str(input_path),
        "outputs_prefix": prefix,
        "parameters": {
            "methods": args.methods,
            "wells": args.wells,
            "threshold": args.threshold,
            "top_percentile": args.top_percentile,
            "strategy": strategies,
            "step": float(args.step),
            "max_fraction": float(args.max_fraction),
            "random_seed": int(args.random_seed),
            "respect_kept": bool(args.respect_kept),
        },
        "notes": "Interpret robustness curves cautiously when initial_connected is false; initial_density and initial_lcc_size are reported in every row.",
        "records_written": len(rows),
    }
    metadata_path.write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    print(f"Wrote: {out_path}")
    print(f"Wrote: {metadata_path}")


if __name__ == "__main__":
    main()
