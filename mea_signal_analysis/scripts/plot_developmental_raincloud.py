#!/usr/bin/env python3
"""Plot publication-style developmental raincloud panels across DIV groups."""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from _raincloud import draw_raincloud_panel, make_div_palette, nan_qc_rows, panel_stats_rows, parse_div_order
from _figure_style import save_figure


PANEL_SPECS = [
    ("C", "active_electrodes", "Active electrodes"),
    ("D", "mean_firing_rate_hz", "Mean firing rate (Hz)"),
    ("E", "fraction_in_network_bursts", "Fraction of spikes in network bursts"),
    ("F", "network_bursts_per_min", "Network bursts / min"),
    ("G", "mean_isi_within_bursts_ms", "Mean ISI within bursts (ms)"),
    ("H", "mean_isi_outside_bursts_ms", "Mean ISI outside bursts (ms)"),
]
def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Plot six-panel developmental raincloud figure across DIVs")
    parser.add_argument("--metrics-csv", required=True, help="Developmental metrics longitudinal CSV")
    parser.add_argument("--output-dir", required=True, help="Directory for figure outputs")
    parser.add_argument("--prefix", default="developmental", help="Output prefix")
    parser.add_argument("--alpha", type=float, default=0.05, help="BH-corrected significance cutoff")
    parser.add_argument("--dpi", type=int, default=220, help="Raster DPI")
    parser.add_argument("--divs", help="Optional comma-separated DIV whitelist/order")
    parser.add_argument("--rng-seed", type=int, default=42, help="Seed for scatter jitter")
    return parser.parse_args()
def main() -> None:
    args = parse_args()
    metrics_df = pd.read_csv(args.metrics_csv)
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    required = [metric for _panel, metric, _label in PANEL_SPECS] + ["div", "well"]
    missing = [column for column in required if column not in metrics_df.columns]
    if missing:
        raise ValueError(f"Missing required columns in metrics CSV: {missing}")

    metrics_df["div"] = pd.to_numeric(metrics_df["div"], errors="coerce")
    metrics_df = metrics_df.dropna(subset=["div"]).copy()
    metrics_df["div"] = metrics_df["div"].astype(int)
    div_order = parse_div_order(args.divs, metrics_df["div"].unique().tolist())
    metrics_df = metrics_df[metrics_df["div"].isin(div_order)].copy()

    color_by_div = make_div_palette(div_order)

    rng = np.random.default_rng(int(args.rng_seed))
    fig, axes = plt.subplots(2, 3, figsize=(15, 7.5), dpi=int(args.dpi), constrained_layout=True)
    axes_list = axes.flatten().tolist()
    all_stats_rows: List[Dict[str, object]] = []

    for ax, (panel_letter, metric, label) in zip(axes_list, PANEL_SPECS):
        metric_numeric = pd.to_numeric(metrics_df[metric], errors="coerce")
        metric_df = metrics_df.assign(_metric=metric_numeric)
        values_by_div: Dict[int, np.ndarray] = {}
        for div in div_order:
            subset = metric_df[metric_df["div"] == div].copy()
            values_by_div[div] = subset["_metric"].dropna().to_numpy(dtype=float)

        qc_rows = nan_qc_rows(metric, panel_letter, div_order, metric_df, "_metric")
        stats_rows = panel_stats_rows(metric, panel_letter, div_order, values_by_div, float(args.alpha))
        all_stats_rows.extend(qc_rows)
        all_stats_rows.extend(stats_rows)
        draw_raincloud_panel(
            ax=ax,
            panel_letter=panel_letter,
            label=label,
            divs=div_order,
            values_by_div=values_by_div,
            color_by_div=color_by_div,
            stats_rows=stats_rows,
            rng=rng,
            show_xlabel=panel_letter in {"F", "G", "H"},
        )

    prefix = args.prefix
    png_path = output_dir / f"{prefix}_developmental_raincloud.png"
    svg_path = output_dir / f"{prefix}_developmental_raincloud.svg"
    stats_path = output_dir / f"{prefix}_developmental_raincloud_stats.csv"
    save_figure(fig, png_path, dpi=int(args.dpi), facecolor="white")
    save_figure(fig, svg_path, facecolor="white")
    plt.close(fig)

    pd.DataFrame(all_stats_rows).to_csv(stats_path, index=False)
    print(f"Wrote: {png_path}")
    print(f"Wrote: {svg_path}")
    print(f"Wrote: {stats_path}")


if __name__ == "__main__":
    main()
