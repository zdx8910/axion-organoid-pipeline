#!/usr/bin/env python3
"""Plot small-world topology-sweep panels."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

from _advanced_topology import canonical_prefix
from _figure_style import save_figure


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Plot topology sweep metrics")
    parser.add_argument("--sweep-csv", required=True, help="Input *_topology_sweep.csv")
    parser.add_argument("--output-dir", required=True, help="Directory for PNG outputs")
    parser.add_argument("--prefix", help="Output prefix (default: input stem)")
    parser.add_argument("--x", default="density_target", help="X column; default density_target")
    parser.add_argument("--hue", default="well", help="Hue column")
    parser.add_argument("--dpi", type=int, default=220)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    input_path = Path(args.sweep_csv).resolve()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    prefix = canonical_prefix(input_path, args.prefix)
    df = pd.read_csv(input_path)
    metrics = [
        ("small_world_sigma", "Sigma"),
        ("small_world_omega", "Omega"),
        ("mean_weighted_clustering", "Weighted clustering"),
        ("characteristic_path_length", "Path length"),
        ("global_efficiency", "Global efficiency"),
        ("largest_component_fraction", "Connectedness"),
    ]
    fig, axes = plt.subplots(2, 3, figsize=(13.5, 7.5), dpi=int(args.dpi), constrained_layout=True)
    for ax, (metric, label) in zip(axes.ravel(), metrics):
        if metric not in df.columns:
            ax.axis("off")
            continue
        sns.lineplot(data=df, x=args.x, y=metric, hue=args.hue if args.hue in df.columns else None, marker="o", ax=ax, errorbar=None)
        ax.set_title(label)
        ax.set_xlabel(args.x.replace("_", " "))
        ax.set_ylabel(label)
        if metric == "small_world_sigma":
            ax.axhline(1.0, color="#555555", linestyle="--", linewidth=1)
        if metric == "small_world_omega":
            ax.axhline(0.0, color="#555555", linestyle="--", linewidth=1)
    out_path = output_dir / f"{prefix}_topology_sweep_panels.png"
    save_figure(fig, out_path, dpi=int(args.dpi), facecolor="white", bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote: {out_path}")


if __name__ == "__main__":
    main()
