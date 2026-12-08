#!/usr/bin/env python3
"""Compute graph-theoretic metrics for topology paper connectivity CSVs."""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Dict, List, Sequence

import networkx as nx
import numpy as np
import pandas as pd

from axion_layouts import parse_channel_id, well_sort_key
from _advanced_topology import stable_seed

try:
    import powerlaw  # type: ignore
except Exception:  # pragma: no cover
    powerlaw = None


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Compute graph metrics from STTC connectivity CSVs")
    parser.add_argument("--input-csv", help="One connectivity CSV")
    parser.add_argument("--input-dir", help="Directory containing connectivity CSVs")
    parser.add_argument("--pattern", default="connectivity_*_dt20ms.csv")
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--threshold", type=float, help="Absolute STTC threshold")
    parser.add_argument("--percentile", type=float, default=95.0, help="Keep edges >= this percentile, default top 5 percent")
    parser.add_argument("--n-nulls", type=int, default=100)
    parser.add_argument("--seed", type=int, default=42)
    return parser.parse_args()


def require_columns(df: pd.DataFrame, columns: Sequence[str], path: Path) -> None:
    missing = [column for column in columns if column not in df.columns]
    if missing:
        raise ValueError(f"{path}: missing required columns {missing}")


def electrode_sort_key(electrode: str) -> tuple[int, int, str]:
    parsed = parse_channel_id(electrode)
    return (0, int(parsed), str(electrode)) if parsed is not None else (1, 0, str(electrode))


def discover_inputs(args: argparse.Namespace) -> List[Path]:
    if args.input_csv:
        return [Path(args.input_csv).resolve()]
    if not args.input_dir:
        raise ValueError("Either --input-csv or --input-dir is required")
    root = Path(args.input_dir).resolve()
    files = sorted(path for path in root.glob(args.pattern) if path.is_file() and "_shuffled" not in path.name)
    if not files:
        raise FileNotFoundError(f"No connectivity files found for pattern {args.pattern!r} in {root}")
    return files


def identity_from_path(path: Path) -> tuple[str, str]:
    stem = path.stem
    if stem.startswith("connectivity_") and "_dt" in stem:
        head = stem[len("connectivity_") :].rsplit("_dt", 1)[0]
        if "_" in head:
            recording, well = head.rsplit("_", 1)
            return recording, well.upper()
    return stem, "NA"


def threshold_edges(df: pd.DataFrame, threshold: float | None, percentile: float) -> tuple[pd.DataFrame, float, str]:
    weights = pd.to_numeric(df["weight"], errors="coerce")
    work = df.assign(weight_numeric=weights).dropna(subset=["weight_numeric"]).copy()
    work = work[work["weight_numeric"] > 0].copy()
    if work.empty:
        return work, float("nan"), "no_positive_edges"
    cutoff = float(threshold) if threshold is not None else float(np.percentile(work["weight_numeric"].to_numpy(float), float(percentile)))
    kept = work[work["weight_numeric"] >= cutoff].copy()
    if kept.empty:
        kept = work.sort_values("weight_numeric", ascending=False).head(1).copy()
        return kept, cutoff, "threshold_kept_no_edges_top1_fallback"
    return kept, cutoff, ""


def build_graph(df: pd.DataFrame) -> nx.Graph:
    graph = nx.Graph()
    for row in df.itertuples(index=False):
        source = str(row.source).strip()
        target = str(row.target).strip()
        if not source or not target or source == target:
            continue
        weight = float(row.weight_numeric)
        if weight <= 0 or not math.isfinite(weight):
            continue
        graph.add_edge(source, target, weight=weight, distance=1.0 / weight)
    return graph


def largest_component(graph: nx.Graph) -> nx.Graph:
    if graph.number_of_nodes() == 0:
        return graph.copy()
    nodes = max(nx.connected_components(graph), key=len)
    return graph.subgraph(nodes).copy()


def path_length(graph: nx.Graph) -> float:
    if graph.number_of_nodes() < 2 or graph.number_of_edges() == 0:
        return float("nan")
    comp = largest_component(graph)
    if comp.number_of_nodes() < 2:
        return float("nan")
    return float(nx.average_shortest_path_length(comp, weight="distance"))


def powerlaw_fit(degrees: List[int]) -> tuple[float, float, str]:
    values = np.asarray([d for d in degrees if d > 0], dtype=float)
    if values.size < 3 or len(set(values.tolist())) < 2:
        return float("nan"), float("nan"), "too_few_degree_values"
    if powerlaw is not None:
        try:
            fit = powerlaw.Fit(values, discrete=True, verbose=False)
            alpha = float(fit.power_law.alpha)
            ks = float(fit.power_law.KS())
            if math.isfinite(alpha) and math.isfinite(ks):
                return alpha, ks, "powerlaw"
        except Exception as exc:
            return float("nan"), float("nan"), f"powerlaw_failed:{type(exc).__name__}"
    xmin = float(values.min())
    alpha = 1.0 + values.size / float(np.sum(np.log(values / max(xmin - 0.5, 1e-9))))
    sorted_values = np.sort(values)
    empirical = np.arange(1, values.size + 1) / values.size
    theoretical = 1.0 - (sorted_values / xmin) ** (1.0 - alpha)
    ks = float(np.max(np.abs(empirical - theoretical)))
    return float(alpha), ks, "clauset_approx_no_powerlaw_package"


def louvain_communities(graph: nx.Graph, seed: int) -> tuple[List[set[str]], float]:
    if graph.number_of_edges() == 0:
        return [{node} for node in graph.nodes], float("nan")
    communities = list(nx.algorithms.community.louvain_communities(graph, weight="weight", seed=int(seed)))
    q = nx.algorithms.community.modularity(graph, communities, weight="weight")
    return [set(c) for c in communities], float(q)


def er_null(graph: nx.Graph, seed: int) -> nx.Graph:
    rng = np.random.default_rng(seed)
    nodes = list(graph.nodes)
    n = len(nodes)
    m = graph.number_of_edges()
    possible = [(nodes[i], nodes[j]) for i in range(n) for j in range(i + 1, n)]
    chosen = rng.choice(len(possible), size=min(m, len(possible)), replace=False) if possible else []
    out = nx.Graph()
    out.add_nodes_from(nodes)
    weights = np.asarray([data["weight"] for _, _, data in graph.edges(data=True)], dtype=float)
    if weights.size:
        rng.shuffle(weights)
    for idx, choice in enumerate(chosen):
        source, target = possible[int(choice)]
        weight = float(weights[idx % weights.size]) if weights.size else 1.0
        out.add_edge(source, target, weight=weight, distance=1.0 / weight)
    return out


def ws_lattice_null(graph: nx.Graph, seed: int) -> nx.Graph:
    nodes = list(graph.nodes)
    n = len(nodes)
    m = graph.number_of_edges()
    if n < 4 or m < 1:
        return er_null(graph, seed)
    k = max(2, int(round((2 * m) / n)))
    if k % 2:
        k += 1
    k = min(k, n - 1 if (n - 1) % 2 == 0 else n - 2)
    if k < 2:
        return er_null(graph, seed)
    template = nx.watts_strogatz_graph(n, k, 0.0, seed=int(seed))
    mapping = {idx: node for idx, node in enumerate(nodes)}
    template = nx.relabel_nodes(template, mapping)
    rng = np.random.default_rng(seed)
    weights = np.asarray([data["weight"] for _, _, data in graph.edges(data=True)], dtype=float)
    if weights.size:
        rng.shuffle(weights)
    out = nx.Graph()
    out.add_nodes_from(nodes)
    for idx, (source, target) in enumerate(template.edges):
        if idx >= m:
            break
        weight = float(weights[idx % weights.size]) if weights.size else 1.0
        out.add_edge(source, target, weight=weight, distance=1.0 / weight)
    return out


def graph_summary(graph: nx.Graph, seed: int) -> Dict[str, float]:
    degrees = dict(graph.degree())
    clustering_by_node = nx.clustering(graph, weight="weight")
    c = float(np.mean(list(clustering_by_node.values()))) if clustering_by_node else float("nan")
    l_value = path_length(graph)
    communities, q = louvain_communities(graph, seed)
    assort = float(nx.degree_assortativity_coefficient(graph)) if graph.number_of_edges() > 0 else float("nan")
    return {
        "n_nodes": float(graph.number_of_nodes()),
        "n_edges": float(graph.number_of_edges()),
        "density": float(nx.density(graph)) if graph.number_of_nodes() > 1 else float("nan"),
        "mean_degree": float(np.mean(list(degrees.values()))) if degrees else float("nan"),
        "clustering_C": c,
        "path_length_L": l_value,
        "modularity_Q": q,
        "assortativity": assort,
        "n_modules": float(len(communities)),
    }


def ci(values: List[float]) -> tuple[float, float, float]:
    arr = np.asarray([v for v in values if math.isfinite(v)], dtype=float)
    if arr.size == 0:
        return float("nan"), float("nan"), float("nan")
    return float(np.mean(arr)), float(np.percentile(arr, 2.5)), float(np.percentile(arr, 97.5))


def small_world(graph: nx.Graph, observed: Dict[str, float], n_nulls: int, seed: int) -> Dict[str, float]:
    er_c: List[float] = []
    er_l: List[float] = []
    lat_c: List[float] = []
    lat_l: List[float] = []
    for idx in range(max(1, int(n_nulls))):
        er = er_null(graph, stable_seed(seed, "er", idx))
        lat = ws_lattice_null(graph, stable_seed(seed, "ws", idx))
        er_s = graph_summary(er, stable_seed(seed, "er_summary", idx))
        lat_s = graph_summary(lat, stable_seed(seed, "lat_summary", idx))
        er_c.append(er_s["clustering_C"])
        er_l.append(er_s["path_length_L"])
        lat_c.append(lat_s["clustering_C"])
        lat_l.append(lat_s["path_length_L"])
    c_er, c_er_lo, c_er_hi = ci(er_c)
    l_er, l_er_lo, l_er_hi = ci(er_l)
    c_lat, c_lat_lo, c_lat_hi = ci(lat_c)
    l_lat, l_lat_lo, l_lat_hi = ci(lat_l)
    obs_c = observed["clustering_C"]
    obs_l = observed["path_length_L"]
    sigma = (obs_c / c_er) / (obs_l / l_er) if min(obs_c, c_er, obs_l, l_er) > 0 else float("nan")
    omega = (l_er / obs_l) - (obs_c / c_lat) if min(l_er, obs_l, obs_c, c_lat) > 0 else float("nan")
    return {
        "sigma_er": float(sigma),
        "omega_ws": float(omega),
        "er_clustering_mean": c_er,
        "er_clustering_ci_low": c_er_lo,
        "er_clustering_ci_high": c_er_hi,
        "er_path_length_mean": l_er,
        "er_path_length_ci_low": l_er_lo,
        "er_path_length_ci_high": l_er_hi,
        "ws_clustering_mean": c_lat,
        "ws_clustering_ci_low": c_lat_lo,
        "ws_clustering_ci_high": c_lat_hi,
        "ws_path_length_mean": l_lat,
        "ws_path_length_ci_low": l_lat_lo,
        "ws_path_length_ci_high": l_lat_hi,
    }


def process_file(path: Path, out_dir: Path, threshold: float | None, percentile: float, n_nulls: int, seed: int) -> List[str]:
    df = pd.read_csv(path)
    require_columns(df, ["recording_id", "well", "source", "target", "weight"], path)
    if "method" not in df.columns:
        df["method"] = "sttc"
    fallback_recording, fallback_well = identity_from_path(path)
    recording_id = str(df["recording_id"].dropna().iloc[0]) if not df.empty else fallback_recording
    well = str(df["well"].dropna().iloc[0]).upper() if not df.empty else fallback_well
    kept, cutoff, qc_reason = threshold_edges(df, threshold, percentile)
    graph = build_graph(kept)
    graph_seed = stable_seed(seed, recording_id, well, path.stem)
    observed = graph_summary(graph, graph_seed)
    degrees = [int(d) for _, d in graph.degree()]
    alpha, ks, fit_method = powerlaw_fit(degrees)
    sw = small_world(graph, observed, n_nulls, graph_seed) if graph.number_of_nodes() >= 3 and graph.number_of_edges() >= 2 else {}
    metrics = {**observed, **sw, "powerlaw_alpha": alpha, "powerlaw_KS": ks, "threshold_value": cutoff}
    rows = []
    for metric, value in metrics.items():
        rows.append({"recording_id": recording_id, "well": well, "metric": metric, "value": value, "null_mean": "", "ci_low": "", "ci_high": "", "qc_reason": qc_reason, "method_note": fit_method if metric.startswith("powerlaw") else ""})
    metric_path = out_dir / f"graph_metrics_{recording_id}_{well}.csv"
    pd.DataFrame(rows).to_csv(metric_path, index=False)
    betweenness = nx.betweenness_centrality(graph, weight="distance", normalized=True) if graph.number_of_nodes() else {}
    clustering = nx.clustering(graph, weight="weight")
    degree_values = dict(graph.degree())
    cutoff_degree = float(np.percentile(list(degree_values.values()), 90)) if degree_values else float("nan")
    node_rows = []
    for node in sorted(graph.nodes, key=electrode_sort_key):
        node_rows.append({"recording_id": recording_id, "well": well, "electrode": node, "degree": int(degree_values.get(node, 0)), "clustering": float(clustering.get(node, float("nan"))), "betweenness": float(betweenness.get(node, float("nan"))), "hub_flag": bool(degree_values.get(node, 0) >= cutoff_degree and degree_values.get(node, 0) > 0), "threshold_value": cutoff, "qc_reason": qc_reason})
    node_path = out_dir / f"node_metrics_{recording_id}_{well}.csv"
    pd.DataFrame(node_rows).to_csv(node_path, index=False)
    print(f"Wrote: {metric_path}")
    print(f"Wrote: {node_path}")
    return [str(metric_path), str(node_path)]


def main() -> None:
    args = parse_args()
    out_dir = Path(args.output_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    outputs: List[str] = []
    for path in discover_inputs(args):
        outputs.extend(process_file(path, out_dir, args.threshold, args.percentile, args.n_nulls, args.seed))
    manifest = out_dir / "graph_metrics_manifest.json"
    manifest.write_text(json.dumps({"parameters": vars(args), "outputs": outputs}, indent=2), encoding="utf-8")
    print(f"Wrote: {manifest}")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise
