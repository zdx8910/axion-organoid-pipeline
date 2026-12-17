#!/usr/bin/env python3
"""Shared helpers for advanced MEA topology analyses."""

from __future__ import annotations

import hashlib
import json
import math
import re
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path
from typing import Dict, Iterable, List, Sequence, Tuple

import networkx as nx
import numpy as np
import pandas as pd
from sklearn.cluster import KMeans
from sklearn.mixture import GaussianMixture

from axion_layouts import (
    channel_to_xy,
    extract_div_number,
    generate_well_electrode_labels,
    parse_channel_id,
    well_sort_key,
)


RANGE_CLASSES = ["short_range", "mid_range", "long_range"]


@dataclass(frozen=True)
class GraphData:
    recording_id: str
    div: str
    well: str
    method: str
    nodes: List[str]
    weights: np.ndarray


def require_columns(df: pd.DataFrame, columns: Sequence[str]) -> None:
    missing = [column for column in columns if column not in df.columns]
    if missing:
        raise ValueError(f"Missing required columns: {missing}")


def parse_subset(raw: str | None, upper: bool = False) -> set[str] | None:
    if not raw:
        return None
    values = {token.strip() for token in str(raw).split(",") if token.strip()}
    if upper:
        values = {value.upper() for value in values}
    return values or None


def parse_float_grid(raw: str) -> List[float]:
    values = [float(token.strip()) for token in str(raw).split(",") if token.strip()]
    if not values:
        raise ValueError("Grid argument must contain at least one value.")
    return values


def safe_float(value: object, default: float = float("nan")) -> float:
    try:
        numeric = float(value)
    except (TypeError, ValueError):
        return default
    return numeric if math.isfinite(numeric) else default


def canonical_prefix(path: Path, explicit_prefix: str | None) -> str:
    return explicit_prefix or path.stem


def sanitize_token(value: object) -> str:
    text = re.sub(r"[^A-Za-z0-9._-]+", "_", str(value)).strip("_")
    return text or "value"


def electrode_sort_key(electrode: str) -> Tuple[int, int, str]:
    parsed = parse_channel_id(electrode)
    if parsed is None:
        return (1, 0, str(electrode))
    return (0, int(parsed), str(electrode))


def stable_seed(base_seed: int, *parts: object) -> int:
    token = "|".join([str(base_seed), *[str(part) for part in parts]]).encode("utf-8")
    digest = hashlib.sha256(token).digest()
    return int.from_bytes(digest[:4], byteorder="big", signed=False)


def load_connectivity(
    path: Path,
    methods: set[str] | None = None,
    wells: set[str] | None = None,
    respect_kept: bool = True,
) -> pd.DataFrame:
    df = pd.read_csv(path, dtype=str, keep_default_na=False)
    if df.empty:
        raise ValueError("Connectivity CSV is empty.")
    require_columns(df, ["recording_id", "well", "source", "target", "method", "weight"])
    for column in ("recording_id", "well", "source", "target", "method", "div"):
        if column in df.columns:
            df[column] = df[column].astype(str).str.strip()
    df["well"] = df["well"].str.upper()
    if respect_kept and "kept" in df.columns:
        kept = df["kept"].astype(str).str.strip().str.lower().isin({"1", "true", "yes", "y"})
        df = df[kept].copy()
        if df.empty:
            raise ValueError(
                "No edges passed the significance threshold (kept==True) in "
                f"{path.name}; refusing to fall back to unthresholded edges. "
                "Pass --ignore-kept to analyse all edges deliberately."
            )
    df["weight_numeric"] = pd.to_numeric(df["weight"], errors="coerce")
    df = df[df["weight_numeric"].notna() & (df["weight_numeric"] > 0)].copy()
    if methods is not None:
        df = df[df["method"].isin(methods)].copy()
    if wells is not None:
        df = df[df["well"].isin({well.upper() for well in wells})].copy()
    if df.empty:
        raise ValueError("No usable connectivity rows remain after filtering.")
    return df.reset_index(drop=True)


def group_sort_key(key: Tuple[str, str, str]) -> Tuple[str, Tuple[int, int, str], str]:
    recording_id, well, method = key
    return (str(recording_id), well_sort_key(str(well)), str(method))


def build_graph_data(group: pd.DataFrame, nodes: Sequence[str] | None = None) -> GraphData:
    recording_id = str(group.iloc[0]["recording_id"])
    well = str(group.iloc[0]["well"]).upper()
    method = str(group.iloc[0]["method"])
    div = str(group.iloc[0].get("div", "") or "")
    if not div:
        div_number = extract_div_number(recording_id)
        div = "" if div_number is None else str(div_number)

    edge_map: Dict[Tuple[str, str], List[float]] = {}
    for row in group.itertuples(index=False):
        source = str(row.source).strip()
        target = str(row.target).strip()
        if not source or not target or source == target:
            continue
        weight = safe_float(getattr(row, "weight_numeric", getattr(row, "weight", float("nan"))))
        if not math.isfinite(weight) or weight <= 0:
            continue
        a, b = sorted((source, target))
        edge_map.setdefault((a, b), []).append(float(weight))

    if nodes is None:
        node_list = sorted({node for pair in edge_map for node in pair}, key=electrode_sort_key)
    else:
        node_list = sorted({str(node) for node in nodes if str(node)}, key=electrode_sort_key)
    index = {node: idx for idx, node in enumerate(node_list)}
    weights = np.zeros((len(node_list), len(node_list)), dtype=float)
    for (source, target), values in edge_map.items():
        if source not in index or target not in index:
            continue
        i = index[source]
        j = index[target]
        value = float(np.mean(values))
        weights[i, j] = value
        weights[j, i] = value
    return GraphData(recording_id, div, well, method, node_list, weights)


def threshold_graph_data(graph: GraphData, density: float) -> GraphData:
    n_nodes = len(graph.nodes)
    if n_nodes < 2:
        return graph
    upper = np.triu_indices(n_nodes, k=1)
    values = graph.weights[upper]
    positive_idx = np.where(values > 0)[0]
    max_edges = int(n_nodes * (n_nodes - 1) / 2)
    target_edges = max(1, min(len(positive_idx), int(round(float(density) * max_edges))))
    thresholded = np.zeros_like(graph.weights)
    if target_edges > 0 and len(positive_idx) > 0:
        order = positive_idx[np.argsort(values[positive_idx])[::-1]]
        keep = order[:target_edges]
        rows = upper[0][keep]
        cols = upper[1][keep]
        thresholded[rows, cols] = graph.weights[rows, cols]
        thresholded[cols, rows] = graph.weights[cols, rows]
    return GraphData(graph.recording_id, graph.div, graph.well, graph.method, graph.nodes, thresholded)


def graph_from_weights(nodes: Sequence[str], weights: np.ndarray) -> nx.Graph:
    graph = nx.Graph()
    graph.add_nodes_from([str(node) for node in nodes])
    for i, j in zip(*np.triu_indices(len(nodes), k=1)):
        weight = float(weights[i, j])
        if weight > 0 and math.isfinite(weight):
            graph.add_edge(str(nodes[i]), str(nodes[j]), weight=weight, distance=1.0 / weight)
    return graph


def global_efficiency_weighted(graph: nx.Graph) -> float:
    n_nodes = graph.number_of_nodes()
    if n_nodes < 2:
        return float("nan")
    lengths = dict(nx.all_pairs_dijkstra_path_length(graph, weight="distance"))
    total = 0.0
    count = 0
    for source in graph.nodes:
        for target in graph.nodes:
            if source == target:
                continue
            distance = lengths.get(source, {}).get(target, float("inf"))
            if math.isfinite(distance) and distance > 0:
                total += 1.0 / distance
            count += 1
    return float(total / count) if count else float("nan")


def characteristic_path_length(graph: nx.Graph) -> tuple[float, str, int, float]:
    n_nodes = graph.number_of_nodes()
    if n_nodes < 2 or graph.number_of_edges() == 0:
        return float("nan"), "no_edges", 0, 0.0
    components = sorted(nx.connected_components(graph), key=len, reverse=True)
    largest = graph.subgraph(components[0]).copy()
    largest_size = largest.number_of_nodes()
    fraction = largest_size / float(n_nodes) if n_nodes else 0.0
    if largest_size < 2:
        return float("nan"), "largest_component_too_small", largest_size, fraction
    reason = "" if nx.is_connected(graph) else "disconnected_largest_component_path"
    value = nx.average_shortest_path_length(largest, weight="distance")
    return float(value), reason, largest_size, float(fraction)


def communities_greedy(graph: nx.Graph) -> List[set[str]]:
    if graph.number_of_edges() == 0:
        return [{node} for node in graph.nodes]
    return [set(group) for group in nx.algorithms.community.greedy_modularity_communities(graph, weight="weight")]


def modularity_value(graph: nx.Graph, communities: Sequence[set[str]]) -> float:
    if graph.number_of_edges() == 0 or not communities:
        return float("nan")
    return float(nx.algorithms.community.modularity(graph, communities, weight="weight"))


def participation_by_node(graph: nx.Graph, communities: Sequence[set[str]]) -> Dict[str, float]:
    module_by_node = {node: idx for idx, community in enumerate(communities) for node in community}
    values: Dict[str, float] = {}
    for node in graph.nodes:
        strength = sum(float(data.get("weight", 1.0)) for _, _, data in graph.edges(node, data=True))
        if strength <= 0:
            values[node] = 0.0
            continue
        by_module: Dict[int, float] = {}
        for _, target, data in graph.edges(node, data=True):
            module = module_by_node.get(target, -1)
            by_module[module] = by_module.get(module, 0.0) + float(data.get("weight", 1.0))
        values[node] = float(1.0 - sum((weight / strength) ** 2 for weight in by_module.values()))
    return values


def local_efficiency_binary(graph: nx.Graph) -> float:
    if graph.number_of_nodes() < 3:
        return float("nan")
    binary = nx.Graph()
    binary.add_nodes_from(graph.nodes)
    binary.add_edges_from(graph.edges)
    return float(nx.local_efficiency(binary))


def laplacian_eigenratio(graph: nx.Graph) -> float:
    if graph.number_of_nodes() < 3 or graph.number_of_edges() == 0:
        return float("nan")
    matrix = nx.to_numpy_array(graph, weight="weight", dtype=float)
    degree = np.diag(matrix.sum(axis=1))
    eigvals = np.sort(np.real(np.linalg.eigvals(degree - matrix)))
    positive = eigvals[eigvals > 1e-9]
    if positive.size < 2:
        return float("nan")
    return float(positive[-1] / positive[0])


def effective_rank(matrix: np.ndarray) -> float:
    singular_values = np.linalg.svd(np.asarray(matrix, dtype=float), compute_uv=False)
    singular_values = singular_values[singular_values > 1e-12]
    if singular_values.size == 0:
        return float("nan")
    probabilities = singular_values / singular_values.sum()
    entropy = -np.sum(probabilities * np.log(probabilities))
    return float(np.exp(entropy))


def base_graph_metrics(graph_data: GraphData) -> Dict[str, object]:
    graph = graph_from_weights(graph_data.nodes, graph_data.weights)
    n_nodes = graph.number_of_nodes()
    n_edges = graph.number_of_edges()
    density = nx.density(graph) if n_nodes > 1 else float("nan")
    clustering = nx.average_clustering(graph, weight="weight") if n_nodes else float("nan")
    path_length, qc_reason, largest_size, largest_fraction = characteristic_path_length(graph)
    efficiency = global_efficiency_weighted(graph)
    communities = communities_greedy(graph)
    modularity = modularity_value(graph, communities)
    weights = [float(data.get("weight", 1.0)) for _, _, data in graph.edges(data=True)]
    return {
        "network_size": int(n_nodes),
        "edge_count": int(n_edges),
        "density": float(density),
        "mean_weight": float(np.mean(weights)) if weights else float("nan"),
        "mean_weighted_clustering": float(clustering) if math.isfinite(clustering) else float("nan"),
        "characteristic_path_length": float(path_length),
        "global_efficiency": float(efficiency),
        "modularity_Q": float(modularity) if math.isfinite(modularity) else float("nan"),
        "n_modules": int(len(communities)),
        "largest_component_size": int(largest_size),
        "largest_component_fraction": float(largest_fraction),
        "disconnected_qc_reason": qc_reason,
        "effective_rank": effective_rank(graph_data.weights),
        "laplacian_eigenratio": laplacian_eigenratio(graph),
    }


def assign_weights(template: nx.Graph, weights: Sequence[float], rng: np.random.Generator) -> nx.Graph:
    graph = nx.Graph()
    graph.add_nodes_from(template.nodes)
    edge_list = list(template.edges)
    shuffled = np.asarray(list(weights), dtype=float).copy()
    if shuffled.size:
        rng.shuffle(shuffled)
    for idx, (source, target) in enumerate(edge_list):
        weight = float(shuffled[idx % shuffled.size]) if shuffled.size else 1.0
        graph.add_edge(source, target, weight=weight, distance=1.0 / weight)
    return graph


def random_degree_preserving_null(graph: nx.Graph, seed: int, swaps_per_edge: int = 10) -> tuple[nx.Graph | None, str]:
    if graph.number_of_nodes() < 4 or graph.number_of_edges() < 3:
        return None, "too_small_for_degree_preserving_null"
    binary = nx.Graph()
    binary.add_nodes_from(graph.nodes)
    binary.add_edges_from(graph.edges)
    try:
        swapped = binary.copy()
        nx.double_edge_swap(
            swapped,
            nswap=max(1, swaps_per_edge * graph.number_of_edges()),
            max_tries=max(100, swaps_per_edge * graph.number_of_edges() * 25),
            seed=int(seed),
        )
    except Exception as exc:
        return None, f"degree_preserving_swap_failed:{type(exc).__name__}"
    rng = np.random.default_rng(seed)
    weights = [data["weight"] for _, _, data in graph.edges(data=True)]
    return assign_weights(swapped, weights, rng), ""


def fixed_density_null(graph: nx.Graph, seed: int) -> tuple[nx.Graph | None, str]:
    n_nodes = graph.number_of_nodes()
    n_edges = graph.number_of_edges()
    if n_nodes < 2 or n_edges < 1:
        return None, "too_small_for_fixed_density_null"
    rng = np.random.default_rng(seed)
    possible = list(combinations(list(graph.nodes), 2))
    if n_edges > len(possible):
        return None, "edge_count_exceeds_possible_edges"
    chosen_idx = rng.choice(len(possible), size=n_edges, replace=False)
    template = nx.Graph()
    template.add_nodes_from(graph.nodes)
    template.add_edges_from([possible[int(idx)] for idx in chosen_idx])
    weights = [data["weight"] for _, _, data in graph.edges(data=True)]
    return assign_weights(template, weights, rng), ""


def lattice_like_null(graph: nx.Graph, seed: int) -> tuple[nx.Graph | None, str]:
    n_nodes = graph.number_of_nodes()
    n_edges = graph.number_of_edges()
    if n_nodes < 4 or n_edges < n_nodes:
        return None, "too_sparse_for_lattice_null"
    mean_degree = max(2, int(round((2 * n_edges) / n_nodes)))
    if mean_degree % 2 == 1:
        mean_degree += 1
    mean_degree = min(mean_degree, n_nodes - 1 if (n_nodes - 1) % 2 == 0 else n_nodes - 2)
    if mean_degree < 2:
        return None, "invalid_lattice_degree"
    template = nx.watts_strogatz_graph(n_nodes, mean_degree, 0.0, seed=int(seed))
    mapping = {idx: node for idx, node in enumerate(graph.nodes)}
    template = nx.relabel_nodes(template, mapping)
    rng = np.random.default_rng(seed)
    weights = [data["weight"] for _, _, data in graph.edges(data=True)]
    return assign_weights(template, weights, rng), ""


def null_summary(graph_data: GraphData, n_nulls: int, seed: int) -> Dict[str, object]:
    observed = base_graph_metrics(graph_data)
    graph = graph_from_weights(graph_data.nodes, graph_data.weights)
    null_rows: List[Dict[str, float]] = []
    failure_reasons: List[str] = []
    for idx in range(max(0, int(n_nulls))):
        null_graph, reason = random_degree_preserving_null(graph, stable_seed(seed, graph_data.recording_id, graph_data.well, graph_data.method, "rand", idx))
        if null_graph is None:
            null_graph, fallback_reason = fixed_density_null(graph, stable_seed(seed, graph_data.recording_id, graph_data.well, graph_data.method, "fixed", idx))
            reason = reason if null_graph is None else f"degree_preserving_fallback_fixed_density:{reason}"
            if null_graph is None:
                failure_reasons.append(f"{reason};{fallback_reason}")
                continue
        gd = GraphData(graph_data.recording_id, graph_data.div, graph_data.well, graph_data.method, graph_data.nodes, nx.to_numpy_array(null_graph, nodelist=graph_data.nodes, weight="weight"))
        row = base_graph_metrics(gd)
        null_rows.append({key: safe_float(row.get(key)) for key in ("mean_weighted_clustering", "characteristic_path_length", "global_efficiency", "modularity_Q")})

    lattice_rows: List[Dict[str, float]] = []
    for idx in range(max(0, int(n_nulls))):
        lattice_graph, reason = lattice_like_null(graph, stable_seed(seed, graph_data.recording_id, graph_data.well, graph_data.method, "lattice", idx))
        if lattice_graph is None:
            failure_reasons.append(reason)
            continue
        gd = GraphData(graph_data.recording_id, graph_data.div, graph_data.well, graph_data.method, graph_data.nodes, nx.to_numpy_array(lattice_graph, nodelist=graph_data.nodes, weight="weight"))
        row = base_graph_metrics(gd)
        lattice_rows.append({key: safe_float(row.get(key)) for key in ("mean_weighted_clustering", "characteristic_path_length")})

    summary: Dict[str, object] = dict(observed)
    for metric in ("mean_weighted_clustering", "characteristic_path_length", "global_efficiency", "modularity_Q"):
        values = np.asarray([row[metric] for row in null_rows if math.isfinite(row[metric])], dtype=float)
        null_mean = float(np.mean(values)) if values.size else float("nan")
        null_std = float(np.std(values, ddof=1)) if values.size > 1 else float("nan")
        observed_value = safe_float(observed.get(metric))
        z_score = (observed_value - null_mean) / null_std if math.isfinite(observed_value) and math.isfinite(null_std) and null_std > 0 else float("nan")
        summary[f"{metric}_null_mean"] = null_mean
        summary[f"{metric}_null_std"] = null_std
        summary[f"{metric}_zscore"] = float(z_score)
    rand_c = safe_float(summary.get("mean_weighted_clustering_null_mean"))
    rand_l = safe_float(summary.get("characteristic_path_length_null_mean"))
    obs_c = safe_float(observed.get("mean_weighted_clustering"))
    obs_l = safe_float(observed.get("characteristic_path_length"))
    lattice_c_values = np.asarray([row["mean_weighted_clustering"] for row in lattice_rows if math.isfinite(row["mean_weighted_clustering"])], dtype=float)
    lattice_c = float(np.mean(lattice_c_values)) if lattice_c_values.size else float("nan")
    sigma = (obs_c / rand_c) / (obs_l / rand_l) if min(obs_c, rand_c, obs_l, rand_l) > 0 else float("nan")
    omega = (rand_l / obs_l) - (obs_c / lattice_c) if min(rand_l, obs_l, obs_c, lattice_c) > 0 else float("nan")
    summary.update(
        {
            "small_world_sigma": float(sigma),
            "small_world_omega": float(omega),
            "lattice_clustering_null_mean": lattice_c,
            "n_nulls_requested": int(n_nulls),
            "n_random_nulls_valid": int(len(null_rows)),
            "n_lattice_nulls_valid": int(len(lattice_rows)),
            "null_failure_qc_reason": ";".join(sorted(set(failure_reasons)))[:500],
            "optimal_small_world_regime": bool(
                math.isfinite(sigma)
                and sigma > 1.0
                and math.isfinite(omega)
                and abs(omega) <= 0.5
                and math.isfinite(safe_float(summary.get("mean_weighted_clustering_zscore")))
                and safe_float(summary.get("mean_weighted_clustering_zscore")) > 0
                and safe_float(observed.get("largest_component_fraction")) >= 0.8
            ),
        }
    )
    return summary


def coordinate_from_columns(row: pd.Series, prefix: str) -> tuple[float, float] | None:
    x_col = f"{prefix}_x"
    y_col = f"{prefix}_y"
    if x_col in row.index and y_col in row.index:
        x = safe_float(row[x_col])
        y = safe_float(row[y_col])
        if math.isfinite(x) and math.isfinite(y):
            return x, y
    return None


def coordinate_for_electrode(electrode: str, spacing_um: float | None = None) -> tuple[float, float] | None:
    parsed = parse_channel_id(electrode)
    if parsed is None:
        return None
    x, y = channel_to_xy(int(parsed))
    scale = 1.0 if spacing_um is None else float(spacing_um)
    return float(x * scale), float(y * scale)


def possible_electrodes_for_group(group: pd.DataFrame, spacing_um: float | None = None) -> Dict[str, tuple[float, float]]:
    observed = sorted(set(group["source"].astype(str)).union(set(group["target"].astype(str))), key=electrode_sort_key)
    well = str(group.iloc[0]["well"]).upper()
    candidates = list(observed)
    if "electrodes_json" in group.columns:
        for text in group["electrodes_json"].astype(str):
            try:
                decoded = json.loads(text)
            except Exception:
                continue
            if isinstance(decoded, list):
                candidates.extend([str(value) for value in decoded])
    if "electrode_count" in group.columns:
        counts = pd.to_numeric(group["electrode_count"], errors="coerce").dropna()
        if not counts.empty:
            generated = generate_well_electrode_labels(well, int(counts.max()))
            candidates.extend(generated)
    coords: Dict[str, tuple[float, float]] = {}
    for electrode in sorted(set(candidates), key=electrode_sort_key):
        xy = coordinate_for_electrode(electrode, spacing_um=spacing_um)
        if xy is not None:
            coords[electrode] = xy
    return coords


def distance_quantile(distance: float, possible_distances: np.ndarray) -> float:
    if possible_distances.size == 0 or not math.isfinite(distance):
        return float("nan")
    return float(np.searchsorted(np.sort(possible_distances), distance, side="right") / possible_distances.size)


def classify_spatial_distance(quantile: float, short_q: float, long_q: float) -> str:
    if not math.isfinite(quantile):
        return "unknown"
    if quantile <= short_q:
        return "short_range"
    if quantile >= long_q:
        return "long_range"
    return "mid_range"


def possible_pair_distances(coords: Dict[str, tuple[float, float]]) -> np.ndarray:
    values: List[float] = []
    for source, target in combinations(coords.keys(), 2):
        sx, sy = coords[source]
        tx, ty = coords[target]
        values.append(float(math.hypot(sx - tx, sy - ty)))
    return np.asarray(values, dtype=float)


def detect_states(features: pd.DataFrame, seed: int, max_states: int = 4) -> np.ndarray:
    numeric = features.select_dtypes(include=[np.number]).replace([np.inf, -np.inf], np.nan)
    numeric = numeric.dropna(axis=1, how="all")
    if numeric.empty or len(numeric) < 3:
        return np.zeros(len(features), dtype=int)
    filled = numeric.fillna(numeric.median(numeric_only=True)).to_numpy(dtype=float)
    std = filled.std(axis=0)
    keep = std > 1e-12
    if not keep.any():
        return np.zeros(len(features), dtype=int)
    x = (filled[:, keep] - filled[:, keep].mean(axis=0)) / filled[:, keep].std(axis=0)
    n_states = max(1, min(int(max_states), len(features), 4))
    if n_states <= 1:
        return np.zeros(len(features), dtype=int)
    try:
        model = GaussianMixture(n_components=n_states, random_state=int(seed), covariance_type="full", n_init=3)
        return model.fit_predict(x).astype(int)
    except Exception:
        model = KMeans(n_clusters=n_states, random_state=int(seed), n_init=10)
        return model.fit_predict(x).astype(int)


def non_dominated_mask(x: np.ndarray, y: np.ndarray, maximize_x: bool = True, maximize_y: bool = True) -> np.ndarray:
    x_eff = np.asarray(x, dtype=float) if maximize_x else -np.asarray(x, dtype=float)
    y_eff = np.asarray(y, dtype=float) if maximize_y else -np.asarray(y, dtype=float)
    mask = np.zeros(x_eff.shape[0], dtype=bool)
    for idx in range(x_eff.shape[0]):
        if not math.isfinite(x_eff[idx]) or not math.isfinite(y_eff[idx]):
            continue
        dominated = False
        for jdx in range(x_eff.shape[0]):
            if idx == jdx or not math.isfinite(x_eff[jdx]) or not math.isfinite(y_eff[jdx]):
                continue
            if x_eff[jdx] >= x_eff[idx] and y_eff[jdx] >= y_eff[idx] and (x_eff[jdx] > x_eff[idx] or y_eff[jdx] > y_eff[idx]):
                dominated = True
                break
        mask[idx] = not dominated
    return mask
