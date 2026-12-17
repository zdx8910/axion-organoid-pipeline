#!/usr/bin/env python3
"""Plot MEA connectivity networks on the full inferred electrode layout."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize
from matplotlib import colormaps

from axion_layouts import channel_to_xy, generate_grid_channel_ids, infer_channel_grid_size, parse_channel_id
from _figure_style import save_figure


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Plot connectivity network from source/target/weight table")
    parser.add_argument("--input-csv", required=True, help="Connectivity CSV with source, target, weight columns")
    parser.add_argument("--output", required=True, help="Output image path (.png/.pdf/.svg)")
    parser.add_argument("--source-col", default="source", help="Source node column name")
    parser.add_argument("--target-col", default="target", help="Target node column name")
    parser.add_argument("--weight-col", default="weight", help="Edge weight column name")
    parser.add_argument("--well-col", help="Well filter column name")
    parser.add_argument("--well", help="Well filter value (e.g., C3)")
    parser.add_argument("--window-col", help="Time/window filter column name")
    parser.add_argument("--window", help="Time/window filter value (e.g., 50ms)")
    parser.add_argument("--recording-col", help="Recording filter column name")
    parser.add_argument("--recording", help="Recording filter value")
    parser.add_argument("--method-col", help="Connectivity method filter column name")
    parser.add_argument("--method", help="Connectivity method filter value")
    parser.add_argument("--title", default="", help="Plot title")
    parser.add_argument("--degree-mode", choices=["unweighted", "weighted"], default="unweighted")
    parser.add_argument("--min-weight", type=float, default=None, help="Optional hard minimum edge weight")
    parser.add_argument("--top-n-edges", type=int, default=None, help="Keep only top N edges by weight")
    parser.add_argument("--legend-classes", type=int, default=4, help="Number of classes for node/edge styling")
    parser.add_argument("--dpi", type=int, default=260)
    return parser.parse_args()


def coerce_str(series: pd.Series) -> pd.Series:
    return series.astype(str).str.strip()


def collect_channel_tokens(df: pd.DataFrame, source_col: str, target_col: str) -> List[object]:
    tokens: List[object] = []
    if source_col in df.columns:
        tokens.extend(df[source_col].dropna().tolist())
    if target_col in df.columns:
        tokens.extend(df[target_col].dropna().tolist())
    if "electrodes_json" in df.columns:
        for raw in df["electrodes_json"].dropna():
            try:
                values = json.loads(str(raw))
            except Exception:
                continue
            if isinstance(values, list):
                tokens.extend(values)
    return tokens


def normalize_edges(df: pd.DataFrame, source_col: str, target_col: str, weight_col: str) -> pd.DataFrame:
    edges: List[Dict[str, float]] = []
    for _, row in df.iterrows():
        src = parse_channel_id(row[source_col])
        dst = parse_channel_id(row[target_col])
        if src is None or dst is None or src == dst:
            continue
        try:
            w = float(row[weight_col])
        except Exception:
            continue
        if w <= 0:
            continue
        a, b = sorted((src, dst))
        edges.append({"source_id": a, "target_id": b, "weight": w})

    if not edges:
        return pd.DataFrame(columns=["source_id", "target_id", "weight"])
    out = pd.DataFrame(edges)
    out = out.groupby(["source_id", "target_id"], as_index=False)["weight"].mean()
    return out


def compute_degrees(edges: pd.DataFrame, mode: str) -> Dict[int, float]:
    deg: Dict[int, float] = {}
    if edges.empty:
        return deg
    for _, r in edges.iterrows():
        s = int(r["source_id"])
        t = int(r["target_id"])
        w = float(r["weight"])
        if mode == "weighted":
            deg[s] = deg.get(s, 0.0) + w
            deg[t] = deg.get(t, 0.0) + w
        else:
            deg[s] = deg.get(s, 0.0) + 1.0
            deg[t] = deg.get(t, 0.0) + 1.0
    return deg


def linmap(values: Iterable[float], lo: float, hi: float) -> List[float]:
    vals = list(values)
    if not vals:
        return []
    vmin, vmax = min(vals), max(vals)
    if vmax <= vmin:
        return [(lo + hi) / 2.0 for _ in vals]
    return [lo + (v - vmin) * (hi - lo) / (vmax - vmin) for v in vals]


def class_edges(values: List[float], n_classes: int) -> Tuple[List[int], List[Tuple[float, float]]]:
    if not values:
        return [], []
    n = max(1, int(n_classes))
    vmin, vmax = min(values), max(values)
    if vmax <= vmin:
        classes = [0 for _ in values]
        ranges = [(vmin, vmax) for _ in range(n)]
        return classes, ranges
    step = (vmax - vmin) / n
    bounds = [vmin + i * step for i in range(n + 1)]
    classes = []
    for v in values:
        idx = int((v - vmin) / step)
        if idx >= n:
            idx = n - 1
        classes.append(idx)
    ranges = [(bounds[i], bounds[i + 1]) for i in range(n)]
    return classes, ranges


def main() -> None:
    args = parse_args()
    input_path = Path(args.input_csv)
    output_path = Path(args.output)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(input_path)

    if args.well_col and args.well:
        df = df[coerce_str(df[args.well_col]).str.upper() == args.well.strip().upper()]
    if args.window_col and args.window:
        df = df[coerce_str(df[args.window_col]) == args.window.strip()]
    if args.recording_col and args.recording:
        df = df[coerce_str(df[args.recording_col]) == args.recording.strip()]
    if args.method_col and args.method:
        df = df[coerce_str(df[args.method_col]).str.lower() == args.method.strip().lower()]

    if df.empty:
        raise ValueError("No rows after filtering. Check filter columns/values.")

    for col in [args.source_col, args.target_col, args.weight_col]:
        if col not in df.columns:
            raise ValueError(f"Missing required column: {col}")

    grid_size = infer_channel_grid_size(collect_channel_tokens(df, args.source_col, args.target_col))
    node_ids = generate_grid_channel_ids(grid_size)
    edges = normalize_edges(df, args.source_col, args.target_col, args.weight_col)
    if args.min_weight is not None:
        edges = edges[edges["weight"] >= args.min_weight].copy()
    if args.top_n_edges is not None and args.top_n_edges > 0:
        edges = edges.sort_values("weight", ascending=False).head(args.top_n_edges).copy()

    degrees = compute_degrees(edges, args.degree_mode)
    pos = {nid: channel_to_xy(nid) for nid in node_ids}

    edge_weights = edges["weight"].tolist()
    edge_classes, edge_ranges = class_edges(edge_weights, args.legend_classes)
    n_classes = max(1, int(args.legend_classes))
    edge_width_palette = linmap(range(n_classes), 1.0, 4.8)
    edge_alpha_palette = linmap(range(n_classes), 0.25, 0.88)
    edge_norm = Normalize(
        vmin=min(edge_weights) if edge_weights else 0.0,
        vmax=max(edge_weights) if edge_weights and max(edge_weights) > min(edge_weights) else (min(edge_weights) + 1e-6 if edge_weights else 1.0),
    )
    edge_cmap = colormaps["copper"]

    segs = []
    edge_colors = []
    edge_widths = []
    for ((_, r), cls_idx) in zip(edges.iterrows(), edge_classes):
        s = int(r["source_id"])
        t = int(r["target_id"])
        segs.append([pos[s], pos[t]])
        lw = edge_width_palette[cls_idx]
        a = edge_alpha_palette[cls_idx]
        edge_widths.append(lw)
        c = edge_cmap(edge_norm(float(r["weight"])))
        edge_colors.append((c[0], c[1], c[2], a))

    node_vals = [degrees.get(n, 0.0) for n in node_ids]
    node_classes, node_ranges = class_edges(node_vals, args.legend_classes)
    node_size_palette = linmap(range(n_classes), 260, 4200)
    node_norm = Normalize(
        vmin=min(node_vals) if node_vals else 0.0,
        vmax=max(node_vals) if node_vals and max(node_vals) > min(node_vals) else (min(node_vals) + 1e-6 if node_vals else 1.0),
    )
    node_cmap = colormaps["viridis"]
    node_sizes = [node_size_palette[c] for c in node_classes]
    node_colors = [node_cmap(node_norm(v)) for v in node_vals]

    fig = plt.figure(figsize=(11.8, 9.4), facecolor="#ECECEC")
    gs = fig.add_gridspec(1, 2, width_ratios=[3.0, 1.35], wspace=0.05)
    ax = fig.add_subplot(gs[0, 0])
    leg = fig.add_subplot(gs[0, 1])
    ax.set_facecolor("#ECECEC")
    leg.set_facecolor("#ECECEC")

    lc = LineCollection(segs, colors=edge_colors, linewidths=edge_widths, zorder=1)
    ax.add_collection(lc)

    xs = [pos[n][0] for n in node_ids]
    ys = [pos[n][1] for n in node_ids]
    ax.scatter(xs, ys, s=node_sizes, c=node_colors, edgecolors="none", zorder=2)

    # vertical helper lines like reference figure
    for x in range(grid_size):
        ax.plot([x, x], [0, grid_size - 1], color=(0.55, 0.55, 0.55, 0.2), linewidth=1, zorder=0)
    for y in range(grid_size):
        ax.plot([0, grid_size - 1], [y, y], color=(0.55, 0.55, 0.55, 0.12), linewidth=1, zorder=0)

    ax.set_xlim(-0.55, grid_size - 1 + 0.55)
    ax.set_ylim(-0.55, grid_size - 1 + 0.55)
    ax.set_aspect("equal")
    ax.axis("off")

    title = args.title.strip() or "Network activity"
    fig.suptitle(title, fontsize=18, fontweight="bold", y=0.96)

    # Legend panel
    leg.axis("off")
    leg.set_xlim(0, 1)
    leg.set_ylim(0, 1)

    leg.text(0.05, 0.94, f"node degree ({n_classes} classes):", fontsize=14, fontweight="bold", va="top")
    y0 = 0.84
    node_step = 0.10
    for i in range(n_classes):
        lo, hi = node_ranges[i] if i < len(node_ranges) else (0.0, 0.0)
        marker_size = node_size_palette[i]
        col = node_cmap(node_norm((lo + hi) / 2.0))
        y = y0 - i * node_step
        leg.scatter([0.15], [y], s=marker_size * 0.14, c=[col], edgecolors="none")
        leg.text(0.30, y, f"{lo:.2f} - {hi:.2f}", fontsize=11, va="center")

    info_top = y0 - (n_classes - 1) * node_step - 0.06
    leg.text(0.05, info_top, f"layout: {grid_size}x{grid_size}", fontsize=12, va="top")
    leg.text(0.05, info_top - 0.05, f"nodes shown: {len(node_ids)}", fontsize=12, va="top")
    leg.text(0.05, info_top - 0.10, f"edges shown: {len(edges)}", fontsize=12, va="top")

    edge_title_y = info_top - 0.19
    leg.text(0.05, edge_title_y, f"edge weight ({n_classes} classes):", fontsize=14, fontweight="bold", va="top")
    y1 = edge_title_y - 0.10
    edge_step = 0.06
    for i in range(n_classes):
        lo, hi = edge_ranges[i] if i < len(edge_ranges) else (0.0, 0.0)
        mid = (lo + hi) / 2.0
        c = edge_cmap(edge_norm(mid if edge_weights else 0.0))
        rgba = (c[0], c[1], c[2], edge_alpha_palette[i])
        y = y1 - i * edge_step
        leg.plot([0.08, 0.25], [y, y], color=rgba, linewidth=edge_width_palette[i])
        leg.text(0.30, y, f"{lo:.3f} - {hi:.3f}", fontsize=11, va="center")

    save_figure(fig, output_path, dpi=args.dpi, bbox_inches="tight", facecolor=fig.get_facecolor())
    plt.close(fig)
    print(f"Wrote: {output_path}")
    print(f"Edges plotted: {len(edges)}")
    print(f"Nodes plotted: {len(node_ids)}")
    print(f"Grid inferred: {grid_size}x{grid_size}")


if __name__ == "__main__":
    main()
