#!/usr/bin/env python3
"""Compute per-well topology metrics from Axion connectivity edge tables."""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
from collections import defaultdict
from pathlib import Path
from statistics import mean, pstdev
from typing import Dict, Iterable, List, Tuple

import networkx as nx

from axion_layouts import extract_div_number, generate_well_electrode_labels, well_sort_key

CLASS_LABELS = [
    "disconnected",
    "small_world_like",
    "scale_free_like",
    "regular_like",
    "random_like",
    "modular_like",
    "hub_dominated",
    "mixed",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Compute topology metrics from Axion connectivity edges")
    parser.add_argument("--input-csv", required=True, help="Connectivity edge CSV")
    parser.add_argument("--output-dir", required=True, help="Directory for topology outputs")
    parser.add_argument("--prefix", default="topology", help="Output prefix")
    parser.add_argument("--metadata-json", help="Optional connectivity metadata JSON")
    parser.add_argument("--top-hubs", type=int, default=5, help="Number of hub electrodes to serialize")
    parser.add_argument(
        "--baseline-random-samples",
        type=int,
        default=5,
        help="Number of random-graph samples used for small-world baselines",
    )
    return parser.parse_args()


def load_metadata_nodes(path: Path | None) -> Dict[Tuple[str, str], List[str]]:
    if path is None or not path.exists():
        return {}
    payload = json.loads(path.read_text(encoding="utf-8-sig"))
    recording_id = str(payload.get("recording_id") or "")
    by_well = payload.get("well_electrodes") or {}
    plate = payload.get("plate") or {}
    electrodes_per_well = int(plate.get("electrodes_per_well") or 0)
    out: Dict[Tuple[str, str], List[str]] = {}
    for well, info in by_well.items():
        well_label = str(well)
        full_layout = generate_well_electrode_labels(well_label, electrodes_per_well) if electrodes_per_well > 0 else []
        electrodes = full_layout or [str(item) for item in (info.get("electrodes") or [])]
        out[(recording_id, well_label)] = electrodes
    return out


def load_metadata_observed_nodes(path: Path | None) -> Dict[Tuple[str, str], List[str]]:
    if path is None or not path.exists():
        return {}
    payload = json.loads(path.read_text(encoding="utf-8-sig"))
    recording_id = str(payload.get("recording_id") or "")
    by_well = payload.get("well_electrodes") or {}
    out: Dict[Tuple[str, str], List[str]] = {}
    for well, info in by_well.items():
        electrodes = [str(item) for item in (info.get("electrodes") or [])]
        out[(recording_id, str(well))] = electrodes
    return out


def load_metadata_methods(path: Path | None) -> List[str]:
    if path is None or not path.exists():
        return []
    payload = json.loads(path.read_text(encoding="utf-8-sig"))
    methods = payload.get("methods") or []
    return [str(item) for item in methods if str(item).strip()]


def load_metadata_payload(path: Path | None) -> Dict[str, object]:
    if path is None or not path.exists():
        return {}
    return json.loads(path.read_text(encoding="utf-8-sig"))


def parse_edge_rows(path: Path) -> List[Dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        rows = list(reader)
    if rows and "kept" in rows[0]:
        kept_rows = [row for row in rows if str(row.get("kept", "")).strip().lower() in {"1", "true", "yes"}]
        if not kept_rows:
            print(
                f"Warning: no edges passed the significance threshold (kept==True) in {path.name}; "
                "emitting zero-edge topology rows instead of falling back to unthresholded edges."
            )
        return kept_rows
    return rows


def characteristic_path_length(graph: nx.Graph) -> float:
    if graph.number_of_nodes() <= 1:
        return 0.0
    if graph.number_of_edges() == 0:
        return 0.0
    largest_nodes = max(nx.connected_components(graph), key=len)
    subgraph = graph.subgraph(largest_nodes).copy()
    if subgraph.number_of_nodes() <= 1:
        return 0.0
    return float(nx.average_shortest_path_length(subgraph))


def safe_slug(value: str) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", str(value or "").strip())
    return cleaned.strip("._") or "group"


def write_adjacency_csv(path: Path, nodes: List[str], matrix: List[List[float]], integer_mode: bool) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["node"] + nodes)
        for node, row in zip(nodes, matrix):
            if integer_mode:
                writer.writerow([node] + [int(value) for value in row])
            else:
                writer.writerow([node] + [f"{float(value):.6f}" for value in row])


def adjacency_matrices(graph: nx.Graph) -> Tuple[List[str], List[List[float]], List[List[int]]]:
    nodes = sorted(str(node) for node in graph.nodes())
    weighted: List[List[float]] = []
    binary: List[List[int]] = []
    for source in nodes:
        weighted_row: List[float] = []
        binary_row: List[int] = []
        for target in nodes:
            if source == target:
                weighted_row.append(0.0)
                binary_row.append(0)
                continue
            data = graph.get_edge_data(source, target, default=None) or {}
            weight = float(data.get("weight", 0.0) or 0.0)
            weighted_row.append(weight)
            binary_row.append(1 if weight > 0.0 else 0)
        weighted.append(weighted_row)
        binary.append(binary_row)
    return nodes, weighted, binary


def regular_reference_graph(node_count: int, edge_count: int) -> nx.Graph | None:
    if node_count < 3 or edge_count <= 0:
        return None
    target_degree = int(round((2 * edge_count) / node_count))
    target_degree = max(2, min(target_degree, node_count - 1))
    if target_degree % 2 == 1:
        if target_degree < node_count - 1:
            target_degree += 1
        else:
            target_degree -= 1
    if target_degree < 2:
        return None
    return nx.watts_strogatz_graph(node_count, target_degree, 0, seed=17)


def random_baseline_stats(node_count: int, edge_count: int, samples: int) -> Tuple[float | None, float | None]:
    if node_count < 3 or edge_count <= 0:
        return None, None
    clustering_values: List[float] = []
    path_values: List[float] = []
    for sample_idx in range(max(1, samples)):
        graph = nx.gnm_random_graph(node_count, edge_count, seed=1000 + sample_idx)
        clustering_values.append(float(nx.average_clustering(graph)) if graph.number_of_nodes() > 1 else 0.0)
        path_values.append(characteristic_path_length(graph))
    return (sum(clustering_values) / len(clustering_values), sum(path_values) / len(path_values))


def small_world_metrics(graph: nx.Graph, random_samples: int) -> Dict[str, float | None]:
    node_count = graph.number_of_nodes()
    edge_count = graph.number_of_edges()
    if node_count < 3 or edge_count <= 0:
        return {
            "small_world_sigma": None,
            "small_world_omega": None,
            "clustering_vs_random": None,
            "path_vs_random": None,
            "clustering_vs_regular": None,
        }

    binary_graph = nx.Graph()
    binary_graph.add_nodes_from(graph.nodes())
    binary_graph.add_edges_from(graph.edges())
    clustering = float(nx.average_clustering(binary_graph)) if node_count > 1 else 0.0
    path_length = characteristic_path_length(binary_graph)
    random_clustering, random_path = random_baseline_stats(node_count, edge_count, random_samples)
    regular_graph = regular_reference_graph(node_count, edge_count)
    regular_clustering = (
        float(nx.average_clustering(regular_graph))
        if regular_graph is not None and regular_graph.number_of_nodes() > 1
        else None
    )

    clustering_vs_random = (clustering / random_clustering) if random_clustering and random_clustering > 0 else None
    path_vs_random = (path_length / random_path) if random_path and random_path > 0 else None
    clustering_vs_regular = (clustering / regular_clustering) if regular_clustering and regular_clustering > 0 else None

    sigma = None
    if clustering_vs_random is not None and path_vs_random not in (None, 0):
        sigma = clustering_vs_random / path_vs_random

    omega = None
    if random_path and random_path > 0 and path_length > 0 and regular_clustering and regular_clustering > 0:
        omega = (random_path / path_length) - (clustering / regular_clustering)

    return {
        "small_world_sigma": sigma,
        "small_world_omega": omega,
        "clustering_vs_random": clustering_vs_random,
        "path_vs_random": path_vs_random,
        "clustering_vs_regular": clustering_vs_regular,
    }


def degree_distribution_fit(graph: nx.Graph) -> Tuple[float | None, float | None]:
    nonzero_degrees = [int(degree) for _, degree in graph.degree() if int(degree) > 0]
    if len(nonzero_degrees) < 3:
        return None, None
    counts: Dict[int, int] = defaultdict(int)
    for degree in nonzero_degrees:
        counts[degree] += 1
    if len(counts) < 3:
        return None, None

    x_vals = [math.log(float(degree)) for degree in sorted(counts.keys())]
    y_vals = [math.log(float(counts[degree]) / len(nonzero_degrees)) for degree in sorted(counts.keys())]
    x_mean = sum(x_vals) / len(x_vals)
    y_mean = sum(y_vals) / len(y_vals)
    denominator = sum((x - x_mean) ** 2 for x in x_vals)
    if denominator <= 0:
        return None, None
    slope = sum((x - x_mean) * (y - y_mean) for x, y in zip(x_vals, y_vals)) / denominator
    intercept = y_mean - slope * x_mean
    predictions = [intercept + slope * x for x in x_vals]
    ss_tot = sum((y - y_mean) ** 2 for y in y_vals)
    if ss_tot <= 0:
        return None, None
    ss_res = sum((y - y_hat) ** 2 for y, y_hat in zip(y_vals, predictions))
    r_squared = max(0.0, 1.0 - (ss_res / ss_tot))
    alpha = -slope
    if alpha <= 0:
        return None, None
    return alpha, r_squared


def degree_variation(graph: nx.Graph) -> Tuple[float, float, float]:
    degrees = [float(degree) for _, degree in graph.degree()]
    if not degrees:
        return 0.0, 0.0, 0.0
    mean_degree = mean(degrees)
    stdev_degree = pstdev(degrees) if len(degrees) > 1 else 0.0
    degree_cv = (stdev_degree / mean_degree) if mean_degree > 0 else 0.0
    return mean_degree, stdev_degree, degree_cv


def community_metrics(graph: nx.Graph) -> Tuple[int, float]:
    if graph.number_of_edges() <= 0 or graph.number_of_nodes() <= 1:
        return graph.number_of_nodes(), 0.0
    communities = list(nx.community.greedy_modularity_communities(graph, weight="weight"))
    if not communities:
        return 0, 0.0
    if len(communities) == 1:
        return 1, 0.0
    modularity = float(nx.community.modularity(graph, communities, weight="weight"))
    return len(communities), modularity


def clamp01(value: float) -> float:
    return max(0.0, min(1.0, float(value)))


def threshold_score_ge(value: float | None, threshold: float, width: float) -> float:
    if value is None:
        return 0.0
    safe_width = width if width > 0 else max(abs(threshold), 1.0)
    return clamp01((float(value) - threshold) / safe_width)


def threshold_score_le(value: float | None, threshold: float, width: float) -> float:
    if value is None:
        return 0.0
    safe_width = width if width > 0 else max(abs(threshold), 1.0)
    return clamp01((threshold - float(value)) / safe_width)


def band_score(value: float | None, low: float, high: float, width: float) -> float:
    if value is None:
        return 0.0
    numeric = float(value)
    if low <= numeric <= high:
        return 1.0
    safe_width = width if width > 0 else max(abs(high - low), 1.0)
    if numeric < low:
        return clamp01(1.0 - ((low - numeric) / safe_width))
    return clamp01(1.0 - ((numeric - high) / safe_width))


def normalize_class_probabilities(raw_scores: Dict[str, float]) -> Dict[str, float]:
    total = sum(max(0.0, float(value)) for value in raw_scores.values())
    if total <= 0:
        uniform = 1.0 / len(CLASS_LABELS)
        return {label: uniform for label in CLASS_LABELS}
    return {label: max(0.0, float(raw_scores.get(label, 0.0))) / total for label in CLASS_LABELS}


def compute_class_probabilities(
    graph: nx.Graph,
    largest_component_fraction: float,
    sw_metrics: Dict[str, float | None],
    alpha: float | None,
    power_law_r2: float | None,
    mean_degree: float,
    degree_cv: float,
    max_degree: int,
    community_count: int,
    modularity: float,
) -> Dict[str, float]:
    if graph.number_of_edges() == 0:
        return {label: (1.0 if label == "disconnected" else 0.0) for label in CLASS_LABELS}

    sigma = sw_metrics["small_world_sigma"]
    omega = sw_metrics["small_world_omega"]
    clustering_vs_random = sw_metrics["clustering_vs_random"]
    path_vs_random = sw_metrics["path_vs_random"]

    raw_scores = {label: 0.0 for label in CLASS_LABELS}
    raw_scores["disconnected"] = 0.0

    raw_scores["small_world_like"] = (
        0.40 * threshold_score_ge(sigma, 1.2, 1.0)
        + 0.35 * band_score(omega, -0.5, 0.5, 0.75)
        + 0.25 * threshold_score_ge(largest_component_fraction, 0.8, 0.2)
    )
    raw_scores["scale_free_like"] = (
        0.35 * band_score(alpha, 1.5, 3.5, 1.0)
        + 0.35 * threshold_score_ge(power_law_r2, 0.9, 0.1)
        + 0.30 * threshold_score_ge(degree_cv, 1.0, 0.75)
    )
    raw_scores["regular_like"] = (
        0.35 * threshold_score_le(degree_cv, 0.35, 0.35)
        + 0.35 * threshold_score_ge(clustering_vs_random, 1.5, 1.0)
        + 0.30 * threshold_score_ge(path_vs_random, 1.1, 0.9)
    )
    raw_scores["random_like"] = (
        0.50 * band_score(clustering_vs_random, 0.8, 1.2, 0.8)
        + 0.50 * band_score(path_vs_random, 0.8, 1.2, 0.8)
    )
    raw_scores["modular_like"] = (
        0.60 * threshold_score_ge(modularity, 0.3, 0.4)
        + 0.40 * threshold_score_ge(float(community_count), 3.0, 3.0)
    )
    max_degree_ratio = (float(max_degree) / mean_degree) if mean_degree > 0 else 0.0
    raw_scores["hub_dominated"] = (
        0.50 * threshold_score_ge(degree_cv, 1.0, 0.75)
        + 0.50 * threshold_score_ge(max_degree_ratio, 2.0, 1.5)
    )

    strongest_structured_signal = max(raw_scores[label] for label in CLASS_LABELS if label not in {"disconnected", "mixed"})
    raw_scores["mixed"] = clamp01(1.0 - strongest_structured_signal)

    return normalize_class_probabilities(raw_scores)


def classify_network_structure(
    graph: nx.Graph,
    largest_component_fraction: float,
    random_samples: int,
) -> Tuple[str, str, Dict[str, float | None], Dict[str, float]]:
    if graph.number_of_edges() == 0:
        metrics = {
            "small_world_sigma": None,
            "small_world_omega": None,
            "clustering_vs_random": None,
            "path_vs_random": None,
            "clustering_vs_regular": None,
            "degree_power_law_alpha": None,
            "degree_power_law_r2": None,
            "degree_cv": 0.0,
            "community_count": float(graph.number_of_nodes()),
            "modularity": 0.0,
        }
        probabilities = {label: (1.0 if label == "disconnected" else 0.0) for label in CLASS_LABELS}
        return "disconnected", "No surviving edges above the connectivity threshold.", metrics, probabilities

    sw_metrics = small_world_metrics(graph, random_samples)
    alpha, power_law_r2 = degree_distribution_fit(graph)
    mean_degree, _stdev_degree, degree_cv = degree_variation(graph)
    max_degree = max((degree for _, degree in graph.degree()), default=0)
    community_count, modularity = community_metrics(graph)

    sigma = sw_metrics["small_world_sigma"]
    omega = sw_metrics["small_world_omega"]
    clustering_vs_random = sw_metrics["clustering_vs_random"]
    path_vs_random = sw_metrics["path_vs_random"]

    structure = "mixed"
    notes = []
    if sigma is not None and omega is not None and sigma >= 1.2 and -0.5 <= omega <= 0.5 and largest_component_fraction >= 0.8:
        structure = "small_world_like"
        notes.append("High clustering with path length near the random baseline.")
    elif alpha is not None and power_law_r2 is not None and 1.5 <= alpha <= 3.5 and power_law_r2 >= 0.9 and degree_cv >= 1.0:
        structure = "scale_free_like"
        notes.append("Degree distribution shows a strong heavy-tail fit on log-log scale.")
    elif degree_cv <= 0.35 and (clustering_vs_random or 0.0) >= 1.5 and (path_vs_random or 0.0) >= 1.1:
        structure = "regular_like"
        notes.append("Degree spread is narrow and paths are longer than random.")
    elif clustering_vs_random is not None and path_vs_random is not None and 0.8 <= clustering_vs_random <= 1.2 and 0.8 <= path_vs_random <= 1.2:
        structure = "random_like"
        notes.append("Clustering and path length both stay close to random-graph baselines.")
    elif modularity >= 0.3 and community_count >= 3:
        structure = "modular_like"
        notes.append("Greedy modularity decomposition found multiple pronounced communities.")
    elif degree_cv >= 1.0 and mean_degree > 0 and max_degree >= (2.0 * mean_degree):
        structure = "hub_dominated"
        notes.append("A few electrodes dominate the degree distribution.")
    else:
        notes.append("Topology mixes features across canonical graph classes.")

    if largest_component_fraction < 0.8:
        notes.append("Largest connected component covers less than 80% of active nodes.")

    metrics = {
        **sw_metrics,
        "degree_power_law_alpha": alpha,
        "degree_power_law_r2": power_law_r2,
        "degree_cv": degree_cv,
        "community_count": float(community_count),
        "modularity": modularity,
    }
    probabilities = compute_class_probabilities(
        graph=graph,
        largest_component_fraction=largest_component_fraction,
        sw_metrics=sw_metrics,
        alpha=alpha,
        power_law_r2=power_law_r2,
        mean_degree=mean_degree,
        degree_cv=degree_cv,
        max_degree=max_degree,
        community_count=community_count,
        modularity=modularity,
    )
    return structure, " ".join(notes), metrics, probabilities


def serialize_hubs(graph: nx.Graph, limit: int) -> str:
    if graph.number_of_nodes() == 0:
        return "[]"
    weighted_degree = dict(graph.degree(weight="weight"))
    degree = dict(graph.degree())
    ordered = sorted(
        graph.nodes(),
        key=lambda node: (
            float(weighted_degree.get(node, 0.0)),
            int(degree.get(node, 0)),
            str(node),
        ),
        reverse=True,
    )
    payload = [
        {
            "electrode": str(node),
            "strength": round(float(weighted_degree.get(node, 0.0)), 6),
            "degree": int(degree.get(node, 0)),
        }
        for node in ordered[: max(1, limit)]
    ]
    return json.dumps(payload)


def compute_hub_metrics(graph: nx.Graph) -> Tuple[int, float]:
    """Return an unnormalized hub count and the weighted-strength threshold used."""
    if graph.number_of_nodes() == 0:
        return 0, 0.0
    strengths = [float(value) for _node, value in graph.degree(weight="weight")]
    if not strengths:
        return 0, 0.0
    mean_strength = mean(strengths)
    strength_stdev = pstdev(strengths) if len(strengths) > 1 else 0.0
    threshold = mean_strength + strength_stdev
    hub_count = sum(1 for value in strengths if value > 0.0 and value >= threshold)
    return hub_count, threshold


def main() -> None:
    args = parse_args()
    input_path = Path(args.input_csv).resolve()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    rows = parse_edge_rows(input_path)
    metadata_path = Path(args.metadata_json).resolve() if args.metadata_json else None
    metadata_payload = load_metadata_payload(metadata_path)
    metadata_nodes = load_metadata_nodes(metadata_path)
    metadata_observed_nodes = load_metadata_observed_nodes(metadata_path)
    metadata_methods = load_metadata_methods(metadata_path)

    grouped_edges: Dict[Tuple[str, str, str], List[Dict[str, str]]] = defaultdict(list)
    for row in rows:
        grouped_edges[(row.get("recording_id", ""), row.get("well", ""), row.get("method", ""))].append(row)

    if metadata_nodes:
        methods = metadata_methods or sorted({key[2] for key in grouped_edges.keys() if key[2]}) or ["coincidence"]
        for (recording_id, well), _nodes in metadata_nodes.items():
            for method in methods:
                grouped_edges.setdefault((recording_id, well, method), [])

    output_rows: List[Dict[str, str]] = []
    output_json_rows: List[Dict[str, object]] = []
    adjacency_dir = output_dir / f"{args.prefix}_adjacency_matrices"
    adjacency_dir.mkdir(parents=True, exist_ok=True)

    for (recording_id, well, method) in sorted(grouped_edges.keys(), key=lambda item: (item[0], well_sort_key(item[1]), item[2])):
        edge_rows = grouped_edges[(recording_id, well, method)]
        first_row = edge_rows[0] if edge_rows else {}

        graph = nx.Graph()
        known_nodes = metadata_nodes.get((recording_id, well), [])
        graph.add_nodes_from(known_nodes)
        classification_graph = nx.Graph()
        observed_nodes = metadata_observed_nodes.get((recording_id, well), [])
        classification_graph.add_nodes_from(observed_nodes)
        for row in edge_rows:
            source = row.get("source", "")
            target = row.get("target", "")
            if not source or not target or source == target:
                continue
            weight = float(row.get("weight", "0") or 0.0)
            graph.add_edge(source, target, weight=weight)
            classification_graph.add_edge(source, target, weight=weight)

        node_count = graph.number_of_nodes()
        edge_count = graph.number_of_edges()
        density = float(nx.density(graph)) if node_count > 1 else 0.0
        degrees = dict(graph.degree())
        strengths = dict(graph.degree(weight="weight"))
        mean_degree = sum(degrees.values()) / node_count if node_count else 0.0
        mean_strength = sum(strengths.values()) / node_count if node_count else 0.0
        clustering = float(nx.average_clustering(graph, weight="weight")) if node_count > 1 else 0.0
        component_count = nx.number_connected_components(graph) if node_count else 0
        largest_component_size = max((len(component) for component in nx.connected_components(graph)), default=0) if node_count else 0
        largest_component_fraction = (largest_component_size / node_count) if node_count else 0.0
        path_length = characteristic_path_length(graph)
        hub_density, hub_strength_threshold = compute_hub_metrics(graph)
        top_hubs_json = serialize_hubs(graph, args.top_hubs)
        div_number = extract_div_number(first_row.get("div"), recording_id)
        classification_node_count = classification_graph.number_of_nodes()
        classification_edge_count = classification_graph.number_of_edges()
        classification_largest_component_size = (
            max((len(component) for component in nx.connected_components(classification_graph)), default=0)
            if classification_node_count
            else 0
        )
        classification_largest_component_fraction = (
            classification_largest_component_size / classification_node_count if classification_node_count else 0.0
        )
        (
            network_structure_class,
            classification_notes,
            classification_metrics,
            class_probabilities,
        ) = classify_network_structure(
            classification_graph,
            largest_component_fraction=classification_largest_component_fraction,
            random_samples=args.baseline_random_samples,
        )

        adjacency_slug = safe_slug(f"{recording_id}_{well}_{method}")
        weighted_adjacency_csv = adjacency_dir / f"{adjacency_slug}_weighted_adjacency.csv"
        binary_adjacency_csv = adjacency_dir / f"{adjacency_slug}_binary_adjacency.csv"
        adjacency_nodes, weighted_matrix, binary_matrix = adjacency_matrices(graph)
        write_adjacency_csv(weighted_adjacency_csv, adjacency_nodes, weighted_matrix, integer_mode=False)
        write_adjacency_csv(binary_adjacency_csv, adjacency_nodes, binary_matrix, integer_mode=True)

        output_row = {
            "recording_id": recording_id,
            "div": "" if div_number is None else str(div_number),
            "well": well,
            "method": method,
            "plate_type": first_row.get("plate_type", "") or str(((metadata_payload.get("plate") or {}).get("plate_type")) or ""),
            "plate_well_count": first_row.get("plate_well_count", "") or str(((metadata_payload.get("plate") or {}).get("well_count")) or ""),
            "node_count": str(node_count),
            "edge_count": str(edge_count),
            "density": f"{density:.6f}",
            "hub_density": str(hub_density),
            "hub_strength_threshold": f"{hub_strength_threshold:.6f}",
            "mean_degree": f"{mean_degree:.6f}",
            "mean_strength": f"{mean_strength:.6f}",
            "clustering_coefficient": f"{clustering:.6f}",
            "connected_components": str(component_count),
            "largest_component_size": str(largest_component_size),
            "largest_component_fraction": f"{largest_component_fraction:.6f}",
            "characteristic_path_length": f"{path_length:.6f}",
            "classification_basis": "observed_active_electrode_subgraph",
            "classification_node_count": str(classification_node_count),
            "classification_edge_count": str(classification_edge_count),
            "classification_largest_component_fraction": f"{classification_largest_component_fraction:.6f}",
            "small_world_sigma": "" if classification_metrics["small_world_sigma"] is None else f"{float(classification_metrics['small_world_sigma']):.6f}",
            "small_world_omega": "" if classification_metrics["small_world_omega"] is None else f"{float(classification_metrics['small_world_omega']):.6f}",
            "clustering_vs_random": "" if classification_metrics["clustering_vs_random"] is None else f"{float(classification_metrics['clustering_vs_random']):.6f}",
            "path_vs_random": "" if classification_metrics["path_vs_random"] is None else f"{float(classification_metrics['path_vs_random']):.6f}",
            "clustering_vs_regular": "" if classification_metrics["clustering_vs_regular"] is None else f"{float(classification_metrics['clustering_vs_regular']):.6f}",
            "degree_power_law_alpha": "" if classification_metrics["degree_power_law_alpha"] is None else f"{float(classification_metrics['degree_power_law_alpha']):.6f}",
            "degree_power_law_r2": "" if classification_metrics["degree_power_law_r2"] is None else f"{float(classification_metrics['degree_power_law_r2']):.6f}",
            "degree_cv": f"{float(classification_metrics['degree_cv']):.6f}",
            "community_count": str(int(classification_metrics["community_count"] or 0)),
            "modularity": f"{float(classification_metrics['modularity'] or 0.0):.6f}",
            "network_structure_class": network_structure_class,
            "classification_notes": classification_notes,
            "class_probability_disconnected": f"{class_probabilities['disconnected']:.6f}",
            "class_probability_small_world_like": f"{class_probabilities['small_world_like']:.6f}",
            "class_probability_scale_free_like": f"{class_probabilities['scale_free_like']:.6f}",
            "class_probability_regular_like": f"{class_probabilities['regular_like']:.6f}",
            "class_probability_random_like": f"{class_probabilities['random_like']:.6f}",
            "class_probability_modular_like": f"{class_probabilities['modular_like']:.6f}",
            "class_probability_hub_dominated": f"{class_probabilities['hub_dominated']:.6f}",
            "class_probability_mixed": f"{class_probabilities['mixed']:.6f}",
            "weighted_adjacency_csv": str(weighted_adjacency_csv),
            "binary_adjacency_csv": str(binary_adjacency_csv),
            "top_hub_electrodes_json": top_hubs_json,
            "source_edge_csv": str(input_path),
        }
        output_rows.append(output_row)
        output_json_rows.append(
            {
                **output_row,
                "top_hub_electrodes": json.loads(top_hubs_json),
            }
        )

    csv_path = output_dir / f"{args.prefix}_topology_metrics.csv"
    json_path = output_dir / f"{args.prefix}_topology_metrics.json"

    with csv_path.open("w", encoding="utf-8", newline="") as handle:
        fieldnames = [
            "recording_id",
            "div",
            "well",
            "method",
            "plate_type",
            "plate_well_count",
            "node_count",
            "edge_count",
            "density",
            "hub_density",
            "hub_strength_threshold",
            "mean_degree",
            "mean_strength",
            "clustering_coefficient",
            "connected_components",
            "largest_component_size",
            "largest_component_fraction",
            "characteristic_path_length",
            "classification_basis",
            "classification_node_count",
            "classification_edge_count",
            "classification_largest_component_fraction",
            "small_world_sigma",
            "small_world_omega",
            "clustering_vs_random",
            "path_vs_random",
            "clustering_vs_regular",
            "degree_power_law_alpha",
            "degree_power_law_r2",
            "degree_cv",
            "community_count",
            "modularity",
            "network_structure_class",
            "classification_notes",
            "class_probability_disconnected",
            "class_probability_small_world_like",
            "class_probability_scale_free_like",
            "class_probability_regular_like",
            "class_probability_random_like",
            "class_probability_modular_like",
            "class_probability_hub_dominated",
            "class_probability_mixed",
            "weighted_adjacency_csv",
            "binary_adjacency_csv",
            "top_hub_electrodes_json",
            "source_edge_csv",
        ]
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(output_rows)

    json_path.write_text(json.dumps(output_json_rows, indent=2), encoding="utf-8")

    print(f"Wrote: {csv_path}")
    print(f"Wrote: {json_path}")
    print(f"Topology groups: {len(output_rows)}")


if __name__ == "__main__":
    main()
