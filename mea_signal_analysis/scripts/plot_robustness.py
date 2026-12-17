#!/usr/bin/env python3
"""Plot network robustness curves under node removal."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

from _advanced_topology import canonical_prefix
from _figure_style import save_figure


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Plot MEA network robustness curves")
    parser.add_argument("--robustness-csv", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--prefix", help="Output prefix")
    parser.add_argument("--dpi", type=int, default=220)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    input_path = Path(args.robustness_csv).resolve()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    prefix = canonical_prefix(input_path, args.prefix)
    df = pd.read_csv(input_path)
    metrics = ["lcc_fraction", "global_efficiency", "mean_clustering"]
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.3), dpi=int(args.dpi), constrained_layout=True)
    for ax, metric in zip(axes, metrics):
        sns.lineplot(data=df, x="fraction_removed", y=metric, hue="strategy", style="well" if "well" in df.columns else None, estimator=None, ax=ax)
        ax.set_title(metric.replace("_", " ").title())
        ax.set_xlabel("Fraction removed")
        ax.grid(True, alpha=0.2)
    out_path = output_dir / f"{prefix}_robustness.png"
    save_figure(fig, out_path, dpi=int(args.dpi), facecolor="white", bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote: {out_path}")


if __name__ == "__main__":
    main()
