#!/usr/bin/env python3
"""Plot longitudinal topology summaries for Axion connectivity analyses."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import List

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import pandas as pd

from _figure_style import apply_pub_style, load_phases, save_publication, shade_phases, save_figure


DEFAULT_METRICS = [
    "mean_strength",
    "clustering_coefficient",
    "modularity",
    "hub_density",
    "degree_cv",
]

SATURATED_METRICS = [
    "density",
    "largest_component_fraction",
    "characteristic_path_length",
]

METRIC_LABELS = {
    "mean_strength": "Mean strength",
    "clustering_coefficient": "Clustering coefficient",
    "modularity": "Modularity",
    "hub_density": "Hub density",
    "degree_cv": "Degree CV",
    "density": "Density",
    "largest_component_fraction": "Largest component fraction",
    "characteristic_path_length": "Characteristic path length",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Plot longitudinal topology trajectories and heatmaps")
    parser.add_argument("--input-csv", required=True, help="Longitudinal topology CSV")
    parser.add_argument("--output-dir", required=True, help="Directory for figures")
    parser.add_argument("--prefix", default="topology", help="Output prefix")
    parser.add_argument("--metrics", default=",".join(DEFAULT_METRICS), help="Comma-separated metrics to plot")
    parser.add_argument("--dpi", type=int, default=220)
    parser.add_argument("--phases-json", default=None, help="Optional maturation summary JSON for phase shading")
    return parser.parse_args()


def metric_list(raw: str) -> List[str]:
    metrics = [token.strip() for token in raw.split(",") if token.strip()]
    return metrics or list(DEFAULT_METRICS)


def x_label_for_rows(df: pd.DataFrame) -> pd.Series:
    if "div_numeric" in df.columns and df["div_numeric"].notna().any():
        return df["div_numeric"].astype(int).astype(str)
    if "div" in df.columns and df["div"].notna().any():
        return df["div"].astype(str)
    return df["recording_order"].astype(str)


def save_heatmaps(df: pd.DataFrame, metrics: List[str], output_dir: Path, prefix: str, dpi: int) -> None:
    methods = sorted(df["method"].dropna().unique())
    x_labels = x_label_for_rows(df)
    df = df.copy()
    df["x_label"] = x_labels

    for method in methods:
        method_df = df[df["method"] == method].copy()
        fig, axes = plt.subplots(len(metrics), 1, figsize=(13, 2.8 * len(metrics)), constrained_layout=True)
        if len(metrics) == 1:
            axes = [axes]
        for ax, metric in zip(axes, metrics):
            pivot = method_df.pivot_table(index="well", columns="x_label", values=metric, aggfunc="mean")
            if pivot.empty:
                ax.axis("off")
                continue
            im = ax.imshow(pivot.values, aspect="auto", cmap="viridis")
            ax.set_title(f"{method} - {metric}")
            ax.set_yticks(range(len(pivot.index)))
            ax.set_yticklabels(pivot.index)
            ax.set_xticks(range(len(pivot.columns)))
            ax.set_xticklabels(pivot.columns, rotation=45, ha="right")
            fig.colorbar(im, ax=ax, shrink=0.85)
        out_path = output_dir / f"{prefix}_{method}_topology_heatmaps.png"
        save_figure(fig, out_path, dpi=dpi, bbox_inches="tight", facecolor="white")
        plt.close(fig)
        print(f"Wrote: {out_path}")


def save_trajectories(
    df: pd.DataFrame,
    metrics: List[str],
    output_dir: Path,
    prefix: str,
    dpi: int,
    phases=None,
    peak_div=None,
) -> None:
    methods = sorted(df["method"].dropna().unique())
    df = df.copy()
    df["x_value"] = pd.to_numeric(df.get("div_numeric"), errors="coerce")
    if df["x_value"].isna().all():
        df["x_value"] = pd.to_numeric(df["recording_order"], errors="coerce")
        x_title = "Recording order"
    else:
        x_title = "DIV"

    for method in methods:
        method_df = df[df["method"] == method].copy()
        fig, axes = plt.subplots(2, 3, figsize=(7.2, 4.3), sharex=True, constrained_layout=False)
        flat_axes = axes.ravel()
        plot_metrics = metrics[:5]
        n_wells = method_df["well"].nunique()

        for ax, metric in zip(flat_axes[:5], plot_metrics):
            shade_phases(ax, phases or [])
            if peak_div is not None:
                ax.axvline(peak_div, color="#555555", linestyle="--", linewidth=0.8, zorder=1)

            if metric not in method_df.columns:
                ax.text(0.5, 0.5, f"Missing: {metric}", ha="center", va="center", transform=ax.transAxes)
                ax.set_axis_off()
                continue

            for _, well_df in method_df.groupby("well"):
                well_df = well_df.sort_values("x_value")
                ax.plot(
                    well_df["x_value"],
                    pd.to_numeric(well_df[metric], errors="coerce"),
                    color="#9aa0a6",
                    linewidth=0.6,
                    alpha=0.45,
                    zorder=2,
                )

            summary = (
                method_df.assign(y_value=pd.to_numeric(method_df[metric], errors="coerce"))
                .dropna(subset=["x_value", "y_value"])
                .groupby("x_value")["y_value"]
                .agg(["mean", "std", "count"])
                .reset_index()
                .sort_values("x_value")
            )
            if not summary.empty:
                sem = summary["std"].fillna(0) / summary["count"].pow(0.5)
                sem = sem.where(summary["count"] > 1, 0)
                lower = summary["mean"] - sem
                upper = summary["mean"] + sem
                ax.fill_between(
                    summary["x_value"],
                    lower,
                    upper,
                    color="#000000",
                    alpha=0.16,
                    linewidth=0,
                    zorder=3,
                )
                ax.plot(
                    summary["x_value"],
                    summary["mean"],
                    color="#000000",
                    marker="o",
                    markersize=2.6,
                    linewidth=1.35,
                    zorder=4,
                )

            ax.set_title(METRIC_LABELS.get(metric, metric.replace("_", " ").title()), loc="left", pad=4)
            ax.set_ylabel(METRIC_LABELS.get(metric, metric.replace("_", " ").title()))
            ax.grid(alpha=0.2, linestyle="--", linewidth=0.5)

        for ax in flat_axes[len(plot_metrics) : 5]:
            ax.set_axis_off()

        ax = flat_axes[5]
        shade_phases(ax, phases or [])
        if peak_div is not None:
            ax.axvline(peak_div, color="#555555", linestyle="--", linewidth=0.8, zorder=1)
        ax.axhspan(0.95, 1.30, color="#c7c7c7", alpha=0.28, zorder=0)
        saturated_handles = []
        saturated_colors = ["#6b7280", "#8a8f98", "#a1a6ad"]
        for metric, color in zip(SATURATED_METRICS, saturated_colors):
            if metric not in method_df.columns:
                continue
            summary = (
                method_df.assign(y_value=pd.to_numeric(method_df[metric], errors="coerce"))
                .dropna(subset=["x_value", "y_value"])
                .groupby("x_value")["y_value"]
                .mean()
                .reset_index()
                .sort_values("x_value")
            )
            if summary.empty:
                continue
            (line,) = ax.plot(
                summary["x_value"],
                summary["y_value"],
                color=color,
                marker="o",
                markersize=2.2,
                linewidth=1.0,
                zorder=3,
                label=METRIC_LABELS.get(metric, metric.replace("_", " ").title()),
            )
            saturated_handles.append(line)
        ax.set_ylim(0, 1.35)
        ax.set_title("Threshold-saturated (uninformative)", loc="left", color="#666666", pad=4)
        ax.set_ylabel("Group mean")
        ax.grid(alpha=0.2, linestyle="--", linewidth=0.5)
        if saturated_handles:
            ax.legend(handles=saturated_handles, loc="upper left", fontsize=5.8, handlelength=1.3)

        for ax in flat_axes[3:]:
            ax.set_xlabel(x_title)

        legend_handles = [
            Line2D(
                [0],
                [0],
                color="#000000",
                marker="o",
                linewidth=1.35,
                markersize=2.6,
                label=f"Well mean ± SEM (n={n_wells})",
            ),
            Line2D([0], [0], color="#9aa0a6", linewidth=0.8, alpha=0.6, label="Individual wells"),
        ]
        if peak_div is not None:
            legend_handles.append(
                Line2D(
                    [0],
                    [0],
                    color="#555555",
                    linestyle="--",
                    linewidth=0.8,
                    label=f"Activity peak (DIV{int(peak_div):02d})",
                )
            )
        for name, _, _, color in phases or []:
            legend_handles.append(Patch(facecolor=color, edgecolor="none", alpha=0.55, label=name))

        fig.suptitle(
            "STTC network topology across maturation",
            x=0.02,
            y=0.985,
            ha="left",
            va="top",
            fontweight="bold",
        )
        fig.legend(
            handles=legend_handles,
            loc="lower center",
            bbox_to_anchor=(0.5, 0.005),
            ncol=min(5, len(legend_handles)),
            frameon=False,
            handlelength=1.5,
            columnspacing=1.0,
            fontsize=6.5,
        )
        fig.subplots_adjust(left=0.08, right=0.99, top=0.86, bottom=0.19, wspace=0.32, hspace=0.42)
        stem = f"{prefix}_{method}_topology_trajectories"
        save_publication(fig, output_dir, stem, dpi=dpi)
        plt.close(fig)


def save_hub_stability(df: pd.DataFrame, output_dir: Path, prefix: str, dpi: int) -> None:
    hub_rows = []
    for _, row in df.iterrows():
        hubs = json.loads(row.get("top_hub_electrodes_json", "[]") or "[]")
        if not hubs:
            continue
        top_hub = hubs[0]
        hub_rows.append(
            {
                "method": row.get("method"),
                "well": row.get("well"),
                "electrode": top_hub.get("electrode"),
            }
        )
    hubs_df = pd.DataFrame(hub_rows)
    if hubs_df.empty:
        return

    summary = (
        hubs_df.groupby(["method", "well", "electrode"])
        .size()
        .reset_index(name="appearances")
        .sort_values(["method", "well", "appearances", "electrode"], ascending=[True, True, False, True])
    )

    methods = sorted(summary["method"].unique())
    fig, axes = plt.subplots(len(methods), 1, figsize=(14, 3.5 * len(methods)), constrained_layout=True)
    if len(methods) == 1:
        axes = [axes]
    for ax, method in zip(axes, methods):
        method_df = summary[summary["method"] == method].copy()
        labels = [f"{row.well}:{row.electrode}" for row in method_df.itertuples()]
        ax.bar(labels, method_df["appearances"])
        ax.set_title(f"{method} - top hub stability")
        ax.set_ylabel("Appearances as top hub")
        ax.tick_params(axis="x", rotation=60)
    out_path = output_dir / f"{prefix}_hub_stability.png"
    save_figure(fig, out_path, dpi=dpi, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Wrote: {out_path}")


def main() -> None:
    args = parse_args()
    apply_pub_style()
    input_path = Path(args.input_csv).resolve()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(input_path)
    metrics = metric_list(args.metrics)
    phases, peak_div = load_phases(args.phases_json)
    save_heatmaps(df, metrics, output_dir, args.prefix, args.dpi)
    save_trajectories(df, metrics, output_dir, args.prefix, args.dpi, phases, peak_div)
    save_hub_stability(df, output_dir, args.prefix, args.dpi)


if __name__ == "__main__":
    main()
