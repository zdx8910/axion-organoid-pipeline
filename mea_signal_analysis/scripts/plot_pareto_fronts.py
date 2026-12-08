#!/usr/bin/env python3
"""Plot Pareto scatter/front panels."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import pandas as pd

from _advanced_topology import canonical_prefix
from _figure_style import apply_pub_style, save_publication


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Plot MEA Pareto fronts")
    parser.add_argument("--pareto-metrics-csv", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--prefix", help="Output prefix")
    parser.add_argument("--hue", default="pareto_group")
    parser.add_argument("--dpi", type=int, default=220)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    apply_pub_style()
    input_path = Path(args.pareto_metrics_csv).resolve()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    prefix = canonical_prefix(input_path, args.prefix)
    df = pd.read_csv(input_path)
    df["synchronizability_proxy"] = pd.to_numeric(df["synchronizability_proxy"], errors="coerce")
    df["controllability_proxy"] = pd.to_numeric(df["controllability_proxy"], errors="coerce")
    df["div_value"] = pd.to_numeric(df["div"], errors="coerce")
    if df["div_value"].isna().any():
        extracted = df["div"].astype(str).str.extract(r"(\d+(?:\.\d+)?)", expand=False)
        df["div_value"] = df["div_value"].fillna(pd.to_numeric(extracted, errors="coerce"))
    df = df.dropna(subset=["synchronizability_proxy", "controllability_proxy", "div_value"]).copy()
    is_optimal = df.get("is_pareto_optimal", pd.Series(False, index=df.index)).astype(str).str.lower().isin({"true", "1", "yes", "y", "t"})

    fig, ax = plt.subplots(figsize=(5.2, 3.9), dpi=int(args.dpi), constrained_layout=False)
    background = df[~is_optimal]
    optimal = df[is_optimal]

    if not background.empty:
        ax.scatter(
            background["synchronizability_proxy"],
            background["controllability_proxy"],
            s=7,
            color="#c9ccd1",
            alpha=0.45,
            edgecolors="none",
            zorder=1,
        )

    scatter = None
    if not optimal.empty:
        scatter = ax.scatter(
            optimal["synchronizability_proxy"],
            optimal["controllability_proxy"],
            c=optimal["div_value"],
            cmap="viridis",
            s=26,
            edgecolors="white",
            linewidths=0.3,
            vmin=float(df["div_value"].min()),
            vmax=float(df["div_value"].max()),
            zorder=2,
        )
        cbar = fig.colorbar(scatter, ax=ax, pad=0.02, fraction=0.05)
        cbar.set_label("Days in vitro (DIV)")

    legend_handles = [
        Line2D(
            [0],
            [0],
            marker="o",
            linestyle="none",
            markerfacecolor="#2f7f9f",
            markeredgecolor="white",
            markeredgewidth=0.3,
            markersize=5,
            label="Pareto-optimal (colour = DIV)",
        ),
        Line2D(
            [0],
            [0],
            marker="o",
            linestyle="none",
            markerfacecolor="#c9ccd1",
            markeredgecolor="none",
            alpha=0.45,
            markersize=4,
            label="Non-optimal sweep points",
        ),
    ]
    ax.legend(handles=legend_handles, frameon=False, loc="best", fontsize=6.5)

    ax.set_xlabel("Synchronizability proxy")
    ax.set_ylabel("Controllability proxy")
    ax.set_title("Synchronizability–controllability trade-off", loc="left", fontweight="bold")
    ax.grid(alpha=0.18, linestyle="--", linewidth=0.5)
    ax.text(
        0.0,
        -0.24,
        "Each network swept across 8 density targets (0.05–0.30); coloured points = per-sweep Pareto front.",
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=6.5,
        color="#555555",
    )

    fig.subplots_adjust(left=0.14, right=0.9 if scatter is None else 0.86, top=0.88, bottom=0.28)
    save_publication(fig, output_dir, f"{prefix}_pareto_front", dpi=int(args.dpi))
    plt.close(fig)


if __name__ == "__main__":
    main()
