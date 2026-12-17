#!/usr/bin/env python3
"""Plot sliding-window network metrics and state transitions."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

from _advanced_topology import canonical_prefix, sanitize_token
from _figure_style import save_figure


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Plot sliding-window MEA states")
    parser.add_argument("--metrics-csv", required=True, help="Input *_sliding_window_metrics.csv")
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--prefix", help="Output prefix")
    parser.add_argument("--dpi", type=int, default=220)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    input_path = Path(args.metrics_csv).resolve()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    prefix = canonical_prefix(input_path, args.prefix)
    df = pd.read_csv(input_path)
    metrics = [col for col in ["firing_rate_hz", "density", "global_efficiency", "mean_weighted_clustering", "modularity_Q", "long_range_strength"] if col in df.columns]
    for (recording_id, well), group in df.groupby(["recording_id", "well"], sort=False):
        fig, axes = plt.subplots(2, 1, figsize=(11.5, 6.8), dpi=int(args.dpi), constrained_layout=True, gridspec_kw={"height_ratios": [3, 1]})
        long_df = group.melt(id_vars=["window_center_s"], value_vars=metrics, var_name="metric", value_name="value")
        sns.lineplot(data=long_df, x="window_center_s", y="value", hue="metric", ax=axes[0], marker="o", errorbar=None)
        axes[0].set_title(f"{recording_id} | {well} sliding-window metrics")
        axes[0].set_xlabel("Time (s)")
        axes[0].set_ylabel("Metric value")
        state_values = group[["window_center_s", "state_id"]].copy()
        axes[1].scatter(state_values["window_center_s"], state_values["state_id"], c=state_values["state_id"], cmap="tab10", s=55)
        if "synchronized_state_candidate" in group.columns:
            flagged = group[group["synchronized_state_candidate"].astype(str).str.lower().isin({"true", "1"})]
            axes[1].scatter(flagged["window_center_s"], flagged["state_id"], facecolors="none", edgecolors="black", s=115, linewidths=1.2)
        axes[1].set_xlabel("Time (s)")
        axes[1].set_ylabel("State")
        out_path = output_dir / f"{prefix}_{sanitize_token(recording_id)}_{sanitize_token(well)}_sliding_window_states.png"
        save_figure(fig, out_path, dpi=int(args.dpi), facecolor="white", bbox_inches="tight")
        plt.close(fig)
        print(f"Wrote: {out_path}")

    if {"well", "window_idx", "state_id"}.issubset(df.columns):
        pivot = df.pivot_table(index="well", columns="window_idx", values="state_id", aggfunc="first")
        fig, ax = plt.subplots(figsize=(11.0, max(3.5, 0.32 * len(pivot))), dpi=int(args.dpi), constrained_layout=True)
        sns.heatmap(pivot, cmap="tab10", cbar_kws={"label": "State"}, ax=ax)
        ax.set_title("State transition raster")
        ax.set_xlabel("Window")
        ax.set_ylabel("Well")
        out_path = output_dir / f"{prefix}_state_transition_heatmap.png"
        save_figure(fig, out_path, dpi=int(args.dpi), facecolor="white", bbox_inches="tight")
        plt.close(fig)
        print(f"Wrote: {out_path}")


if __name__ == "__main__":
    main()
