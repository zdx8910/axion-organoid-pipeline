#!/usr/bin/env python3
"""Compute motif and community-level metrics for thresholded MEA graphs."""

from __future__ import annotations

import argparse
import json
import math
from itertools import combinations
from pathlib import Path
from typing import Dict, List

import networkx as nx
import numpy as np
import pandas as pd

from _advanced_topology import (
    GraphData,
    build_graph_data,
    canonical_prefix,
    communities_greedy,
    fixed_density_null,
    graph_from_weights,
    load_connectivity,
    parse_subset,
    participation_by_node,
    possible_electrodes_for_group,
    random_degree_preserving_null,
    stable_seed,
    threshold_graph_data,
)

try:
    from compute_network_metrics_bct import community_consensus
except Exception:  # pragma: no cover - fallback for minimal environments
    community_consensus = None


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Compute triangle, wedge, rich-club, and community metrics")
    parser.add_argument("--input-csv", required=True, help="Connectivity or spatial edge table")
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--prefix", help="Output prefix")
    parser.add_argument("--methods", default="sttc")
    parser.add_argument("--wells", help="Comma-separated well subset")
    parser.add_argument("--density", type=float, default=0.15, help="Fixed density for binarized motif graph")
    parser.add_argument("--n-nulls", type=int, default=100)
    parser.add_argument("--louvain-reps", type=int, default=100, help="Consensus Louvain repetitions for community summaries")
    parser.add_argument("--random-seed", type=int, default=42)
    parser.add_argument("--respect-kept", dest="respect_kept", action="store_true", default=True)
    parser.add_argument("--ignore-kept", dest="respect_kept", action="store_false")
    return parser.parse_args()


def motif_values(graph: nx.Graph) -> Dict[str, float]:
    binary = nx.Graph()
    binary.add_nodes_from(graph.nodes)
    binary.add_edges_from(graph.edges)
    triangles = int(sum(nx.triangles(binary).values()) // 3)
    degrees = dict(binary.degree())
    connected_triples = int(sum(deg * (deg - 1) // 2 for deg in degrees.values()))
    wedges = int(max(0, connected_triples - 3 * triangles))
    strengths = dict(graph.degree(weight="weight"))
    if strengths:
        cutoff = float(np.quantile(list(strengths.values()), 0.80))
        hubs = [node for node, value in strengths.items() if value >= cutoff and value > 0]
    else:
        hubs = []
    possible_hub_edges = len(hubs) * (len(hubs) - 1) / 2
    hub_hub_edges = sum(1 for source, target in combinations(hubs, 2) if binary.has_edge(source, target))
    return {
        "triangle_count": float(triangles),
        "open_triad_wedge_count": float(wedges),
        "connected_triples": float(connected_triples),
        "transitivity": float(nx.transitivity(binary)) if binary.number_of_nodes() else float("nan"),
        "hub_count_top20_strength": float(len(hubs)),
        "hub_hub_edge_count": float(hub_hub_edges),
        "hub_hub_density": float(hub_hub_edges / possible_hub_edges) if possible_hub_edges > 0 else float("nan"),
    }


def empirical_p(observed: float, null_values: List[float]) -> float:
    values = np.asarray([value for value in null_values if math.isfinite(value)], dtype=float)
    if values.size == 0 or not math.isfinite(observed):
        return float("nan")
    return float((1.0 + np.sum(values >= observed)) / (values.size + 1.0))


def community_sets(graph_data: GraphData, seed: int, louvain_reps: int) -> tuple[List[set[str]], str, float]:
    if community_consensus is not None and graph_data.weights.shape[0] >= 3 and np.any(graph_data.weights > 0):
        try:
            labels, modularity_q = community_consensus(graph_data.weights, int(louvain_reps), int(seed))
            communities: List[set[str]] = []
            for label in sorted(set(int(value) for value in labels.tolist())):
                communities.append({graph_data.nodes[idx] for idx, value in enumerate(labels.tolist()) if int(value) == label})
            return communities, "consensus_louvain", float(modularity_q)
        except Exception:
            pass
    graph = graph_from_weights(graph_data.nodes, graph_data.weights)
    return communities_greedy(graph), "greedy_modularity_fallback", float("nan")


def community_rows(graph_data: GraphData, group: pd.DataFrame, seed: int, louvain_reps: int) -> List[Dict[str, object]]:
    graph = graph_from_weights(graph_data.nodes, graph_data.weights)
    communities, community_method, modularity_q = community_sets(graph_data, seed, louvain_reps)
    participation = participation_by_node(graph, communities)
    coords = possible_electrodes_for_group(group)
    rows: List[Dict[str, object]] = []
    module_by_node = {node: idx + 1 for idx, community in enumerate(communities) for node in community}
    for idx, community in enumerate(communities, start=1):
        nodes = sorted(community)
        within_strength = 0.0
        between_strength = 0.0
        short_edges = long_edges = total_edges = 0
        for source, target, data in graph.edges(data=True):
            if source in community and target in community:
                within_strength += float(data.get("weight", 1.0))
                total_edges += 1
                edge_rows = group[((group["source"].astype(str) == source) & (group["target"].astype(str) == target)) | ((group["source"].astype(str) == target) & (group["target"].astype(str) == source))]
                if not edge_rows.empty and "spatial_class" in edge_rows.columns:
                    cls = str(edge_rows.iloc[0]["spatial_class"])
                    short_edges += int(cls == "short_range")
                    long_edges += int(cls == "long_range")
            elif source in community or target in community:
                between_strength += float(data.get("weight", 1.0))
        compactness = float("nan")
        points = [coords[node] for node in nodes if node in coords]
        if len(points) >= 2:
            distances = [math.hypot(a[0] - b[0], a[1] - b[1]) for a, b in combinations(points, 2)]
            compactness = float(np.mean(distances))
        rows.append(
            {
                "recording_id": graph_data.recording_id,
                "div": graph_data.div,
                "well": graph_data.well,
                "method": graph_data.method,
                "module_id": int(idx),
                "module_size": int(len(nodes)),
                "within_module_strength": float(within_strength),
                "between_module_strength": float(between_strength),
                "module_participation_mean": float(np.mean([participation.get(node, 0.0) for node in nodes])) if nodes else float("nan"),
                "module_spatial_compactness": compactness,
                "module_short_edge_fraction": float(short_edges / total_edges) if total_edges else float("nan"),
                "module_long_edge_fraction": float(long_edges / total_edges) if total_edges else float("nan"),
                "community_detection_method": community_method,
                "graph_modularity_Q": modularity_q,
                "nodes_json": json.dumps(nodes),
            }
        )
    return rows


def main() -> None:
    args = parse_args()
    input_path = Path(args.input_csv).resolve()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    prefix = canonical_prefix(input_path, args.prefix)
    df = load_connectivity(input_path, parse_subset(args.methods), parse_subset(args.wells, upper=True), bool(args.respect_kept))

    motif_rows: List[Dict[str, object]] = []
    community_metric_rows: List[Dict[str, object]] = []
    grouped = df.groupby(["recording_id", "well", "method"], sort=False)
    for key in sorted(grouped.groups.keys(), key=lambda item: (str(item[0]), str(item[1]), str(item[2]))):
        group = grouped.get_group(key).copy()
        full = build_graph_data(group)
        graph_data = threshold_graph_data(full, float(args.density))
        graph = graph_from_weights(graph_data.nodes, graph_data.weights)
        observed = motif_values(graph)
        null_values: Dict[str, List[float]] = {metric: [] for metric in observed}
        failures: List[str] = []
        for idx in range(int(args.n_nulls)):
            seed = stable_seed(args.random_seed, graph_data.recording_id, graph_data.well, graph_data.method, "motif", idx)
            null_graph, reason = random_degree_preserving_null(graph, seed)
            if null_graph is None:
                null_graph, fallback = fixed_density_null(graph, seed)
                if null_graph is None:
                    failures.append(f"{reason};{fallback}")
                    continue
            values = motif_values(null_graph)
            for metric, value in values.items():
                null_values[metric].append(float(value))
        for metric, observed_value in observed.items():
            values = np.asarray(null_values[metric], dtype=float)
            valid = values[np.isfinite(values)]
            null_mean = float(valid.mean()) if valid.size else float("nan")
            null_std = float(valid.std(ddof=1)) if valid.size > 1 else float("nan")
            z_score = (observed_value - null_mean) / null_std if math.isfinite(null_std) and null_std > 0 else float("nan")
            motif_rows.append(
                {
                    "recording_id": graph_data.recording_id,
                    "div": graph_data.div,
                    "well": graph_data.well,
                    "method": graph_data.method,
                    "density": float(args.density),
                    "metric": metric,
                    "observed": float(observed_value),
                    "null_mean": null_mean,
                    "null_std": null_std,
                    "z_score": float(z_score),
                    "empirical_p_value": empirical_p(float(observed_value), null_values[metric]),
                    "n_nulls": int(valid.size),
                    "null_failure_qc_reason": ";".join(sorted(set(failures)))[:500],
                }
            )
        community_metric_rows.extend(
            community_rows(
                graph_data,
                group,
                seed=stable_seed(args.random_seed, graph_data.recording_id, graph_data.well, graph_data.method, "community"),
                louvain_reps=int(args.louvain_reps),
            )
        )

    motif_path = output_dir / f"{prefix}_motif_metrics.csv"
    community_path = output_dir / f"{prefix}_community_metrics.csv"
    metadata_path = output_dir / f"{prefix}_motif_metadata.json"
    pd.DataFrame(motif_rows).to_csv(motif_path, index=False)
    pd.DataFrame(community_metric_rows).to_csv(community_path, index=False)
    metadata = {
        "input_csv": str(input_path),
        "outputs_prefix": prefix,
        "parameters": {
            "methods": sorted(df["method"].unique().tolist()),
            "wells": sorted(df["well"].unique().tolist()),
            "density": float(args.density),
            "n_nulls": int(args.n_nulls),
            "louvain_reps": int(args.louvain_reps),
            "random_seed": int(args.random_seed),
        },
        "notes": "Motifs are computed on undirected thresholded graphs. Feed-forward motifs are deferred until a directed connectivity method such as TE is implemented.",
        "records_written": {"motif_rows": len(motif_rows), "community_rows": len(community_metric_rows)},
    }
    metadata_path.write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    print(f"Wrote: {motif_path}")
    print(f"Wrote: {community_path}")
    print(f"Wrote: {metadata_path}")


if __name__ == "__main__":
    main()
