#!/usr/bin/env python3
"""Compute undirected motifs and rich-club coefficients for topology paper graphs."""

from __future__ import annotations

import argparse
import json
import math
import sys
from itertools import combinations
from pathlib import Path
from typing import Dict, List, Sequence

import networkx as nx
import numpy as np
import pandas as pd

from _advanced_topology import stable_seed
from axion_layouts import well_sort_key
from compute_graph_metrics import build_graph, require_columns, threshold_edges


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Compute undirected 3-node/4-node motifs and rich-club metrics")
    parser.add_argument("--input-csv", help="One connectivity CSV")
    parser.add_argument("--input-dir", help="Directory containing connectivity CSVs")
    parser.add_argument("--pattern", default="connectivity_*_dt20ms.csv")
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--threshold", type=float)
    parser.add_argument("--percentile", type=float, default=95.0)
    parser.add_argument("--n-rewirings", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=42)
    return parser.parse_args()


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


def graphlet_id(edges: int) -> str:
    return {
        0: "G4_empty",
        1: "G4_single_edge",
        2: "G4_two_edge",
        3: "G4_three_edge",
        4: "G4_four_edge",
        5: "G4_five_edge",
        6: "G4_clique",
    }[int(edges)]


def motif_counts(graph: nx.Graph) -> Dict[str, float]:
    binary = nx.Graph()
    binary.add_nodes_from(graph.nodes)
    binary.add_edges_from(graph.edges)
    rows: Dict[str, float] = {"U3_open_triad": 0.0, "U3_triangle": 0.0}
    for nodes in combinations(binary.nodes, 3):
        sub = binary.subgraph(nodes)
        m = sub.number_of_edges()
        if m == 2 and nx.is_connected(sub):
            rows["U3_open_triad"] += 1.0
        elif m == 3:
            rows["U3_triangle"] += 1.0
    for nodes in combinations(binary.nodes, 4):
        sub = binary.subgraph(nodes)
        gid = graphlet_id(sub.number_of_edges())
        rows[gid] = rows.get(gid, 0.0) + 1.0
    return rows


def degree_preserving_null(graph: nx.Graph, seed: int) -> nx.Graph | None:
    if graph.number_of_nodes() < 4 or graph.number_of_edges() < 3:
        return None
    binary = nx.Graph()
    binary.add_nodes_from(graph.nodes)
    binary.add_edges_from(graph.edges)
    try:
        nx.double_edge_swap(
            binary,
            nswap=max(1, 10 * graph.number_of_edges()),
            max_tries=max(100, 250 * graph.number_of_edges()),
            seed=int(seed),
        )
    except Exception:
        return None
    rng = np.random.default_rng(seed)
    weights = np.asarray([data["weight"] for _, _, data in graph.edges(data=True)], dtype=float)
    if weights.size:
        rng.shuffle(weights)
    out = nx.Graph()
    out.add_nodes_from(graph.nodes)
    for idx, (source, target) in enumerate(binary.edges):
        weight = float(weights[idx % weights.size]) if weights.size else 1.0
        out.add_edge(source, target, weight=weight, distance=1.0 / weight)
    return out


def richclub_phi(graph: nx.Graph) -> Dict[int, float]:
    degrees = dict(graph.degree())
    if not degrees:
        return {}
    max_k = max(degrees.values())
    out: Dict[int, float] = {}
    for k in range(0, max_k + 1):
        nodes = [node for node, degree in degrees.items() if degree > k]
        n = len(nodes)
        if n < 2:
            out[k] = float("nan")
            continue
        sub = graph.subgraph(nodes)
        out[k] = float((2.0 * sub.number_of_edges()) / (n * (n - 1)))
    return out


def process_file(path: Path, out_dir: Path, threshold: float | None, percentile: float, n_rewirings: int, seed: int) -> List[str]:
    df = pd.read_csv(path)
    require_columns(df, ["recording_id", "well", "source", "target", "weight"], path)
    fallback_recording, fallback_well = identity_from_path(path)
    recording_id = str(df["recording_id"].dropna().iloc[0]) if not df.empty else fallback_recording
    well = str(df["well"].dropna().iloc[0]).upper() if not df.empty else fallback_well
    kept, cutoff, qc_reason = threshold_edges(df, threshold, percentile)
    graph = build_graph(kept)
    observed = motif_counts(graph)
    observed_phi = richclub_phi(graph)
    null_motifs: Dict[str, List[float]] = {key: [] for key in observed}
    null_phi: Dict[int, List[float]] = {key: [] for key in observed_phi}
    failures = 0
    for idx in range(max(1, int(n_rewirings))):
        null_graph = degree_preserving_null(graph, stable_seed(seed, recording_id, well, "motif", idx))
        if null_graph is None:
            failures += 1
            continue
        for motif_id, value in motif_counts(null_graph).items():
            null_motifs.setdefault(motif_id, []).append(float(value))
        for k, value in richclub_phi(null_graph).items():
            if math.isfinite(value):
                null_phi.setdefault(k, []).append(float(value))
    motif_rows: List[dict[str, object]] = []
    for motif_id in sorted(observed.keys()):
        values = np.asarray(null_motifs.get(motif_id, []), dtype=float)
        mean = float(values.mean()) if values.size else float("nan")
        sd = float(values.std(ddof=1)) if values.size > 1 else float("nan")
        z = (observed[motif_id] - mean) / sd if math.isfinite(sd) and sd > 0 else float("nan")
        motif_rows.append({"recording_id": recording_id, "well": well, "motif_id": motif_id, "count": observed[motif_id], "expected": mean, "z": z, "n_nulls": int(values.size), "threshold_value": cutoff, "qc_reason": qc_reason})
    motif_path = out_dir / f"motif_{recording_id}_{well}.csv"
    pd.DataFrame(motif_rows).to_csv(motif_path, index=False)
    rich_rows: List[dict[str, object]] = []
    k_star = ""
    for k in sorted(observed_phi):
        vals = np.asarray(null_phi.get(k, []), dtype=float)
        phi_rand = float(vals.mean()) if vals.size else float("nan")
        phi_sd = float(vals.std(ddof=1)) if vals.size > 1 else float("nan")
        phi = observed_phi[k]
        norm = phi / phi_rand if math.isfinite(phi) and math.isfinite(phi_rand) and phi_rand > 0 else float("nan")
        in_rich = bool(math.isfinite(norm) and norm > 1.0)
        if in_rich and k_star == "":
            k_star = int(k)
        rich_rows.append({"recording_id": recording_id, "well": well, "k": int(k), "phi": phi, "phi_rand_mean": phi_rand, "phi_rand_sd": phi_sd, "phi_norm": norm, "in_rich_club": in_rich, "k_star": k_star if k_star != "" else "", "threshold_value": cutoff, "qc_reason": qc_reason})
    rich_path = out_dir / f"richclub_{recording_id}_{well}.csv"
    pd.DataFrame(rich_rows).to_csv(rich_path, index=False)
    meta_path = out_dir / f"motif_richclub_{recording_id}_{well}_metadata.json"
    meta_path.write_text(json.dumps({"input_csv": str(path), "recording_id": recording_id, "well": well, "threshold_value": cutoff, "n_rewirings_requested": int(n_rewirings), "n_rewiring_failures": failures, "motif_convention": "Undirected STTC graph: 2 connected 3-node motifs plus 4-node edge-count graphlets.", "qc_reason": qc_reason}, indent=2), encoding="utf-8")
    print(f"Wrote: {motif_path}")
    print(f"Wrote: {rich_path}")
    return [str(motif_path), str(rich_path), str(meta_path)]


def main() -> None:
    args = parse_args()
    out_dir = Path(args.output_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    outputs: List[str] = []
    for path in discover_inputs(args):
        outputs.extend(process_file(path, out_dir, args.threshold, args.percentile, args.n_rewirings, args.seed))
    manifest = out_dir / "motif_richclub_manifest.json"
    manifest.write_text(json.dumps({"parameters": vars(args), "outputs": outputs}, indent=2), encoding="utf-8")
    print(f"Wrote: {manifest}")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise
