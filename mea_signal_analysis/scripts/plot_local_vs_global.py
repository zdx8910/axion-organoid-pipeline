#!/usr/bin/env python3
"""Plot local-vs-global topology correlation heatmap and scatter panels."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

from _advanced_topology import canonical_prefix
from _figure_style import save_figure


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Plot local-vs-global topology comparisons")
    parser.add_argument("--local-vs-global-csv", required=True)
    parser.add_argument("--correlation-csv", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--prefix", help="Output prefix")
    parser.add_argument("--dpi", type=int, default=220)
    return parser.parse_args()


def first_col(df: pd.DataFrame, prefix: str) -> str | None:
    for col in df.columns:
        if col.startswith(prefix):
            return col
    return None


def scatter(ax, df: pd.DataFrame, x: str | None, y: str | None) -> None:
    if x is None or y is None or x not in df.columns or y not in df.columns:
        ax.axis("off")
        return
    sns.scatterplot(data=df, x=x, y=y, hue="div" if "div" in df.columns else None, s=58, ax=ax)
    ax.grid(True, alpha=0.2)


def main() -> None:
    args = parse_args()
    input_path = Path(args.local_vs_global_csv).resolve()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    prefix = canonical_prefix(input_path, args.prefix)
    df = pd.read_csv(input_path)
    corr = pd.read_csv(args.correlation_csv, index_col=0)
    fig, axes = plt.subplots(3, 2, figsize=(11.0, 13.0), dpi=int(args.dpi), constrained_layout=True)
    sns.heatmap(corr, cmap="vlag", center=0, ax=axes[0, 0], cbar_kws={"label": "Spearman rho"})
    axes[0, 0].set_title("Local/global correlation matrix")
    axes[0, 1].axis("off")
    motif_col = first_col(df, "motif_z_3node_")
    scatter(axes[1, 0], df, "sigma", motif_col)
    scatter(axes[1, 1], df, "omega", "local_efficiency_mean")
    scatter(axes[2, 0], df, "modularity_Q", "short_range_density" if "short_range_density" in df.columns else "short_range_segregation_index")
    scatter(axes[2, 1], df, "global_efficiency", "long_range_density" if "long_range_density" in df.columns else "long_range_integration_index")
    out_path = output_dir / f"{prefix}_local_vs_global.png"
    save_figure(fig, out_path, dpi=int(args.dpi), facecolor="white", bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote: {out_path}")


if __name__ == "__main__":
    main()
