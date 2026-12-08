#!/usr/bin/env python3
"""Compute node-level controllability proxies from weighted STTC graphs.

Input is an STTC/connectivity edge CSV. For each recording/well/method graph,
the symmetric weighted adjacency matrix is normalized by 1 + its largest
singular value before discrete-time Gramian metrics are computed.

Outputs:
  <prefix>_controllability_nodes.csv
  <prefix>_controllability_summary.csv
  <prefix>_controllability_metadata.json
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd
from scipy.linalg import solve_discrete_lyapunov

from _advanced_topology import build_graph_data, canonical_prefix, load_connectivity, parse_subset


VERSION = "1.0"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Compute average and modal controllability proxies from STTC edge tables")
    parser.add_argument("--input-csv", required=True, help="STTC/connectivity edge CSV")
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--prefix", help="Output prefix")
    parser.add_argument("--methods", default="sttc")
    parser.add_argument("--wells", help="Comma-separated well subset")
    parser.add_argument("--node-coords-csv", help="Optional node coordinate table retained in metadata for provenance")
    parser.add_argument("--top-k", type=int, default=5)
    parser.add_argument("--random-seed", type=int, default=42)
    parser.add_argument("--respect-kept", dest="respect_kept", action="store_true", default=True)
    parser.add_argument("--ignore-kept", dest="respect_kept", action="store_false")
    return parser.parse_args()


def classify_terciles(values: np.ndarray) -> List[str]:
    finite = values[np.isfinite(values)]
    if finite.size == 0:
        return ["unassigned"] * len(values)
    q1, q2 = np.quantile(finite, [1.0 / 3.0, 2.0 / 3.0])
    labels = []
    for value in values:
        if not math.isfinite(float(value)):
            labels.append("unassigned")
        elif value <= q1:
            labels.append("boundary")
        elif value <= q2:
            labels.append("relay")
        else:
            labels.append("hub")
    return labels


def controllability_values(weights: np.ndarray) -> tuple[np.ndarray, np.ndarray, float, float]:
    if weights.size == 0:
        return np.asarray([]), np.asarray([]), float("nan"), float("nan")
    sigma_max = float(np.linalg.svd(weights, compute_uv=False)[0]) if np.any(weights) else 0.0
    a_norm = weights / (1.0 + sigma_max)
    gramian = solve_discrete_lyapunov(a_norm, np.eye(a_norm.shape[0]))
    avg_ctrl = np.diag(gramian).astype(float)
    eigvals, eigvecs = np.linalg.eigh(a_norm)
    modal = np.sum((1.0 - np.square(eigvals))[None, :] * np.square(eigvecs), axis=1)
    return avg_ctrl, modal.astype(float), float(np.trace(gramian)), sigma_max


def main() -> None:
    args = parse_args()
    input_path = Path(args.input_csv).resolve()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    prefix = canonical_prefix(input_path, args.prefix)
    df = load_connectivity(input_path, parse_subset(args.methods), parse_subset(args.wells, upper=True), bool(args.respect_kept))
    node_rows: List[Dict[str, object]] = []
    summary_rows: List[Dict[str, object]] = []
    for key, group in df.groupby(["recording_id", "well", "method"], sort=False):
        graph_data = build_graph_data(group)
        avg_ctrl, modal_ctrl, trace_wc, sigma_max = controllability_values(graph_data.weights)
        roles = classify_terciles(avg_ctrl)
        order_avg = np.argsort(avg_ctrl)[::-1] if avg_ctrl.size else np.asarray([], dtype=int)
        order_modal = np.argsort(modal_ctrl)[::-1] if modal_ctrl.size else np.asarray([], dtype=int)
        for idx, node in enumerate(graph_data.nodes):
            node_rows.append(
                {
                    "recording_id": graph_data.recording_id,
                    "div": graph_data.div,
                    "well": graph_data.well,
                    "method": graph_data.method,
                    "node": node,
                    "avg_ctrl": float(avg_ctrl[idx]),
                    "modal_ctrl": float(modal_ctrl[idx]),
                    "role": roles[idx],
                }
            )
        summary_rows.append(
            {
                "recording_id": graph_data.recording_id,
                "div": graph_data.div,
                "well": graph_data.well,
                "method": graph_data.method,
                "n_nodes": len(graph_data.nodes),
                "n_edges": int(np.count_nonzero(np.triu(graph_data.weights > 0, k=1))),
                "avg_ctrl_mean": float(np.nanmean(avg_ctrl)) if avg_ctrl.size else float("nan"),
                "modal_ctrl_mean": float(np.nanmean(modal_ctrl)) if modal_ctrl.size else float("nan"),
                "trace_Wc": trace_wc,
                "largest_singular_value": sigma_max,
                "top_avg_ctrl_nodes": json.dumps([graph_data.nodes[i] for i in order_avg[: int(args.top_k)]]),
                "top_modal_ctrl_nodes": json.dumps([graph_data.nodes[i] for i in order_modal[: int(args.top_k)]]),
                "seed": int(args.random_seed),
            }
        )
    nodes_path = output_dir / f"{prefix}_controllability_nodes.csv"
    summary_path = output_dir / f"{prefix}_controllability_summary.csv"
    metadata_path = output_dir / f"{prefix}_controllability_metadata.json"
    pd.DataFrame(node_rows).to_csv(nodes_path, index=False)
    pd.DataFrame(summary_rows).to_csv(summary_path, index=False)
    metadata = {
        "version": VERSION,
        "input_csv": str(input_path),
        "outputs_prefix": prefix,
        "parameters": {
            "methods": args.methods,
            "wells": args.wells,
            "top_k": int(args.top_k),
            "random_seed": int(args.random_seed),
            "respect_kept": bool(args.respect_kept),
            "node_coords_csv": args.node_coords_csv,
        },
        "notes": "Average controllability is diag(Wc) after Schur normalization A/(1+sigma_max); role labels are within-well average-controllability terciles.",
        "records_written": {"node_rows": len(node_rows), "summary_rows": len(summary_rows)},
    }
    metadata_path.write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    print(f"Wrote: {nodes_path}")
    print(f"Wrote: {summary_path}")
    print(f"Wrote: {metadata_path}")


if __name__ == "__main__":
    main()
