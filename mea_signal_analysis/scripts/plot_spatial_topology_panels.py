#!/usr/bin/env python3
"""Plot spatial networks and short/long-range metric panels."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

from _advanced_topology import canonical_prefix, sanitize_token
from _figure_style import save_figure


CLASS_COLORS = {"short_range": "#2c7fb8", "mid_range": "#9e9e9e", "long_range": "#d95f0e", "unknown": "#cccccc"}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Plot spatial topology panels from classified edges")
    parser.add_argument("--spatial-edges-csv", required=True)
    parser.add_argument("--subnetwork-metrics", help="Optional *_spatial_subnetwork_metrics.csv")
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--prefix", help="Output prefix")
    parser.add_argument("--dpi", type=int, default=220)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    input_path = Path(args.spatial_edges_csv).resolve()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    prefix = canonical_prefix(input_path, args.prefix)
    edges = pd.read_csv(input_path)
    distance_cols = [col for col in edges.columns if col.startswith("edge_distance_")]
    if not {"source_x", "source_y", "target_x", "target_y", "spatial_class"}.issubset(edges.columns):
        raise ValueError("Spatial edge CSV must include coordinate and spatial_class columns.")

    for (recording_id, well, method), group in edges.groupby(["recording_id", "well", "method"], sort=False):
        fig, ax = plt.subplots(figsize=(6.2, 5.8), dpi=int(args.dpi), constrained_layout=True)
        weights = pd.to_numeric(group.get("weight_numeric", group.get("weight")), errors="coerce").fillna(0.0)
        max_weight = max(float(weights.max()), 1e-9)
        for row, weight in zip(group.itertuples(index=False), weights):
            cls = str(getattr(row, "spatial_class", "unknown"))
            ax.plot(
                [float(row.source_x), float(row.target_x)],
                [float(row.source_y), float(row.target_y)],
                color=CLASS_COLORS.get(cls, "#999999"),
                alpha=0.58,
                linewidth=0.6 + 2.6 * float(weight) / max_weight,
                zorder=1,
            )
        nodes = pd.concat(
            [
                group[["source", "source_x", "source_y"]].rename(columns={"source": "node", "source_x": "x", "source_y": "y"}),
                group[["target", "target_x", "target_y"]].rename(columns={"target": "node", "target_x": "x", "target_y": "y"}),
            ],
            ignore_index=True,
        ).drop_duplicates("node")
        ax.scatter(nodes["x"], nodes["y"], s=90, color="#f7f7f7", edgecolors="#252525", linewidths=0.8, zorder=3)
        for row in nodes.itertuples(index=False):
            ax.text(float(row.x), float(row.y) + 0.12, str(row.node).split("_")[-1], ha="center", va="bottom", fontsize=7)
        ax.set_aspect("equal")
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title(f"{recording_id} | {well} | {method}")
        for spine in ax.spines.values():
            spine.set_visible(False)
        out_path = output_dir / f"{prefix}_{sanitize_token(recording_id)}_{sanitize_token(well)}_{sanitize_token(method)}_spatial_edges.png"
        save_figure(fig, out_path, dpi=int(args.dpi), facecolor="white", bbox_inches="tight")
        plt.close(fig)
        print(f"Wrote: {out_path}")

    if args.subnetwork_metrics:
        metrics = pd.read_csv(args.subnetwork_metrics)
        cols = [col for col in ["edge_count", "mean_weight", "mean_edge_distance", "mean_weighted_clustering", "global_efficiency", "modularity_Q"] if col in metrics.columns]
        if cols:
            long_df = metrics.melt(id_vars=[col for col in ["recording_id", "well", "method", "subnetwork"] if col in metrics.columns], value_vars=cols, var_name="metric", value_name="value")
            fig, ax = plt.subplots(figsize=(10.5, 5.8), dpi=int(args.dpi), constrained_layout=True)
            sns.barplot(data=long_df, x="metric", y="value", hue="subnetwork", ax=ax, errorbar="se")
            ax.tick_params(axis="x", rotation=35)
            ax.set_xlabel("")
            ax.set_ylabel("Value")
            out_path = output_dir / f"{prefix}_short_long_metric_comparison.png"
            save_figure(fig, out_path, dpi=int(args.dpi), facecolor="white", bbox_inches="tight")
            plt.close(fig)
            print(f"Wrote: {out_path}")


if __name__ == "__main__":
    main()
