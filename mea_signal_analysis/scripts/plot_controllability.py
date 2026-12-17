#!/usr/bin/env python3
"""Plot average versus modal controllability by node role."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

from _advanced_topology import canonical_prefix
from _figure_style import save_figure


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Plot controllability node scatter panels")
    parser.add_argument("--nodes-csv", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--prefix", help="Output prefix")
    parser.add_argument("--dpi", type=int, default=220)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    input_path = Path(args.nodes_csv).resolve()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    prefix = canonical_prefix(input_path, args.prefix)
    df = pd.read_csv(input_path)
    df["panel"] = df[[col for col in ["recording_id", "well"] if col in df.columns]].astype(str).agg(" | ".join, axis=1)
    panels = sorted(df["panel"].unique().tolist())
    height = max(3.0, 2.8 * len(panels))
    fig, axes = plt.subplots(len(panels), 1, figsize=(7.2, height), dpi=int(args.dpi), squeeze=False, constrained_layout=True)
    for ax, panel in zip(axes.ravel(), panels):
        group = df[df["panel"] == panel]
        sns.scatterplot(data=group, x="avg_ctrl", y="modal_ctrl", hue="role", s=58, ax=ax)
        ax.set_title(panel)
        ax.set_xlabel("Average controllability")
        ax.set_ylabel("Modal controllability")
        ax.grid(True, alpha=0.2)
    out_path = output_dir / f"{prefix}_controllability.png"
    save_figure(fig, out_path, dpi=int(args.dpi), facecolor="white", bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote: {out_path}")


if __name__ == "__main__":
    main()
