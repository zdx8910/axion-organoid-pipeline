#!/usr/bin/env python3
"""Plot longitudinal BCT network metrics and node cartography summaries."""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List

import matplotlib.pyplot as plt
import pandas as pd

from axion_layouts import well_sort_key
from _cartography import ROLE_COLORS
from _figure_style import save_figure


GRAPH_METRICS = [
    "density",
    "global_efficiency",
    "characteristic_path_length",
    "mean_clustering",
    "modularity_Q",
    "n_modules",
    "effective_rank",
]

def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Plot BCT network-metric trajectories, heatmaps, and cartography")
    parser.add_argument("--graph-csv", required=True, help="Input longitudinal graph-metrics CSV")
    parser.add_argument("--node-csv", required=True, help="Input longitudinal node-metrics CSV")
    parser.add_argument("--output-dir", required=True, help="Directory for figures")
    parser.add_argument("--prefix", default="network", help="Output prefix")
    parser.add_argument("--dpi", type=int, default=220)
    return parser.parse_args()


def sort_wells(values: pd.Series) -> List[str]:
    unique = sorted({str(value) for value in values.dropna().astype(str)}, key=well_sort_key)
    return unique


def load_table(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    if "well" in df.columns:
        df["well"] = df["well"].astype(str).str.upper()
    if "method" in df.columns:
        df["method"] = df["method"].astype(str).str.strip()
    if "qc_reason" in df.columns:
        df = df[(df["qc_reason"].fillna("") == "") | df["qc_reason"].isna()].copy()
    return df


def x_axis_column(df: pd.DataFrame) -> str:
    if "div_numeric" in df.columns and pd.to_numeric(df["div_numeric"], errors="coerce").notna().any():
        df["div_numeric"] = pd.to_numeric(df["div_numeric"], errors="coerce")
        return "div_numeric"
    df["recording_order"] = pd.to_numeric(df.get("recording_order"), errors="coerce")
    return "recording_order"


def save_method_trajectories(graph_df: pd.DataFrame, output_dir: Path, prefix: str, dpi: int) -> None:
    x_column = x_axis_column(graph_df)
    x_title = "DIV" if x_column == "div_numeric" else "Recording order"
    graph_df = graph_df.copy()

    for metric in GRAPH_METRICS:
        graph_df[metric] = pd.to_numeric(graph_df.get(metric), errors="coerce")

    for method in sorted(graph_df["method"].dropna().unique()):
        method_df = graph_df[graph_df["method"] == method].copy()
        if method_df.empty:
            continue
        fig, axes = plt.subplots(len(GRAPH_METRICS), 1, figsize=(13, 3.0 * len(GRAPH_METRICS)), constrained_layout=False)
        if len(GRAPH_METRICS) == 1:
            axes = [axes]

        for ax, metric in zip(axes, GRAPH_METRICS):
            for well in sort_wells(method_df["well"]):
                well_df = method_df[method_df["well"] == well].sort_values(x_column)
                ax.plot(well_df[x_column], well_df[metric], marker="o", linewidth=1.6, label=well)
            ax.set_title(f"{method} - {metric}")
            ax.set_xlabel(x_title)
            ax.set_ylabel(metric)
            ax.grid(alpha=0.2, linestyle="--")

        handles, labels = axes[0].get_legend_handles_labels()
        if handles:
            fig.legend(
                handles,
                labels,
                loc="upper center",
                bbox_to_anchor=(0.5, 1.005),
                ncol=min(6, len(labels)),
                frameon=False,
                fontsize=9,
            )
        fig.subplots_adjust(top=0.93, hspace=0.42)
        out_path = output_dir / f"{prefix}_{method}_network_trajectories.png"
        save_figure(fig, out_path, dpi=dpi, bbox_inches="tight", facecolor="white")
        plt.close(fig)
        print(f"Wrote: {out_path}")


def save_method_heatmaps(graph_df: pd.DataFrame, output_dir: Path, prefix: str, dpi: int) -> None:
    graph_df = graph_df.copy()
    x_column = x_axis_column(graph_df)
    if x_column == "div_numeric":
        graph_df["x_label"] = graph_df["div_numeric"].astype("Int64").astype(str)
    else:
        graph_df["x_label"] = pd.to_numeric(graph_df["recording_order"], errors="coerce").astype("Int64").astype(str)

    for metric in GRAPH_METRICS:
        graph_df[metric] = pd.to_numeric(graph_df.get(metric), errors="coerce")

    for method in sorted(graph_df["method"].dropna().unique()):
        method_df = graph_df[graph_df["method"] == method].copy()
        fig, axes = plt.subplots(len(GRAPH_METRICS), 1, figsize=(13, 2.8 * len(GRAPH_METRICS)), constrained_layout=True)
        if len(GRAPH_METRICS) == 1:
            axes = [axes]

        for ax, metric in zip(axes, GRAPH_METRICS):
            pivot = method_df.pivot_table(index="well", columns="x_label", values=metric, aggfunc="mean")
            pivot = pivot.reindex(sort_wells(method_df["well"]))
            if pivot.empty:
                ax.axis("off")
                continue
            im = ax.imshow(pivot.values, aspect="auto", cmap="viridis")
            ax.set_title(f"{method} - {metric}")
            ax.set_yticks(range(len(pivot.index)))
            ax.set_yticklabels(pivot.index)
            ax.set_xticks(range(len(pivot.columns)))
            ax.set_xticklabels(pivot.columns, rotation=45, ha="right")
            plt.colorbar(im, ax=ax, shrink=0.85)

        out_path = output_dir / f"{prefix}_{method}_network_heatmaps.png"
        save_figure(fig, out_path, dpi=dpi, bbox_inches="tight", facecolor="white")
        plt.close(fig)
        print(f"Wrote: {out_path}")


def save_cartography_scatter(node_df: pd.DataFrame, output_dir: Path, prefix: str, dpi: int) -> None:
    node_df = node_df.copy()
    node_df["P"] = pd.to_numeric(node_df.get("P"), errors="coerce")
    node_df["Z"] = pd.to_numeric(node_df.get("Z"), errors="coerce")

    if "div_numeric" in node_df.columns:
        node_df["div_numeric"] = pd.to_numeric(node_df["div_numeric"], errors="coerce")
    if "recording_order" in node_df.columns:
        node_df["recording_order"] = pd.to_numeric(node_df["recording_order"], errors="coerce")

    for method in sorted(node_df["method"].dropna().unique()):
        method_df = node_df[node_df["method"] == method].copy()
        if method_df.empty:
            continue

        if "div_numeric" in method_df.columns and method_df["div_numeric"].notna().any():
            latest_value = method_df["div_numeric"].max()
            latest_df = method_df[method_df["div_numeric"] == latest_value].copy()
            subtitle = f"latest DIV = {int(latest_value)}"
        else:
            latest_value = method_df["recording_order"].max()
            latest_df = method_df[method_df["recording_order"] == latest_value].copy()
            subtitle = f"latest recording order = {int(latest_value)}"

        latest_df = latest_df[latest_df["P"].notna() & latest_df["Z"].notna()].copy()
        if latest_df.empty:
            continue

        fig, ax = plt.subplots(figsize=(8.2, 6.8), constrained_layout=True)
        for role, role_df in latest_df.groupby("cartography_role"):
            color = ROLE_COLORS.get(str(role), ROLE_COLORS["unassigned"])
            ax.scatter(role_df["P"], role_df["Z"], s=55, alpha=0.9, color=color, label=role)

        ax.axhline(2.5, color="#444444", linestyle="--", linewidth=1)
        ax.axvline(0.05, color="#b3b3b3", linestyle=":", linewidth=1)
        ax.axvline(0.30, color="#b3b3b3", linestyle=":", linewidth=1)
        ax.axvline(0.62, color="#b3b3b3", linestyle=":", linewidth=1)
        ax.axvline(0.75, color="#b3b3b3", linestyle=":", linewidth=1)
        ax.axvline(0.80, color="#b3b3b3", linestyle=":", linewidth=1)
        ax.set_xlabel("Participation coefficient (P)")
        ax.set_ylabel("Within-module degree z-score (Z)")
        ax.set_title(f"{method} cartography roles\n{subtitle}")
        ax.grid(alpha=0.2, linestyle="--")
        ax.legend(frameon=False, loc="best", fontsize=9)

        out_path = output_dir / f"{prefix}_{method}_cartography_latest.png"
        save_figure(fig, out_path, dpi=dpi, bbox_inches="tight", facecolor="white")
        plt.close(fig)
        print(f"Wrote: {out_path}")


def main() -> None:
    args = parse_args()
    graph_path = Path(args.graph_csv).resolve()
    node_path = Path(args.node_csv).resolve()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    graph_df = load_table(graph_path)
    node_df = load_table(node_path)
    save_method_trajectories(graph_df, output_dir, args.prefix, args.dpi)
    save_method_heatmaps(graph_df, output_dir, args.prefix, args.dpi)
    save_cartography_scatter(node_df, output_dir, args.prefix, args.dpi)


if __name__ == "__main__":
    main()
