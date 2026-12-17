#!/usr/bin/env python3
"""Plot J-M network-metric raincloud panels across DIV groups."""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from _raincloud import draw_raincloud_panel, make_div_palette, nan_qc_rows, panel_stats_rows, parse_div_order
from _figure_style import save_figure


PANEL_SPECS = [
    ("J", "network_density", "Network density"),
    ("K", "mean_top10_edge_weight", "Mean of top 10% of edge weights"),
    ("L", "n_modules", "# of modules"),
    ("M", "mean_top10_participation", "Mean of top 10% of participation coefficient"),
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Plot four-panel network raincloud figure across DIVs")
    parser.add_argument("--metrics-csv", required=True, help="Network raincloud metrics CSV")
    parser.add_argument("--output-dir", required=True, help="Directory for figure outputs")
    parser.add_argument("--prefix", default="network", help="Output prefix")
    parser.add_argument("--method", default="auto", help="auto or one explicit method name")
    parser.add_argument("--alpha", type=float, default=0.05, help="BH-corrected significance cutoff")
    parser.add_argument("--dpi", type=int, default=220, help="Raster DPI")
    parser.add_argument("--divs", help="Optional comma-separated DIV whitelist/order")
    parser.add_argument("--rng-seed", type=int, default=42, help="Seed for scatter jitter")
    parser.add_argument("--skip-existing", action="store_true", help="Skip methods whose plot outputs already exist")
    return parser.parse_args()


def normalized_method_value(value: object) -> str:
    text = "" if value is None else str(value).strip()
    return text if text else "all"


def should_plot_method(method: str) -> bool:
    return method not in {"coincidence", "cross_correlation"}


def discover_methods(df: pd.DataFrame) -> List[str]:
    methods = sorted({normalized_method_value(value) for value in df.get("method", pd.Series(dtype=object)).tolist()})
    methods = [method for method in methods if should_plot_method(method)]
    return methods or ["all"]


def target_outputs(output_dir: Path, prefix: str, method: str) -> Tuple[Path, Path, Path]:
    stem = f"{prefix}_{method}_network_raincloud"
    return (
        output_dir / f"{stem}.png",
        output_dir / f"{stem}.svg",
        output_dir / f"{prefix}_{method}_network_raincloud_stats.csv",
    )


def main() -> None:
    args = parse_args()
    metrics_df = pd.read_csv(args.metrics_csv)
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    required = [metric for _panel, metric, _label in PANEL_SPECS] + ["div", "well"]
    missing = [column for column in required if column not in metrics_df.columns]
    if missing:
        raise ValueError(f"Missing required columns in metrics CSV: {missing}")

    metrics_df["method"] = metrics_df.get("method", pd.Series(dtype=object)).map(normalized_method_value)
    metrics_df["div"] = pd.to_numeric(metrics_df["div"], errors="coerce")
    metrics_df = metrics_df.dropna(subset=["div"]).copy()
    metrics_df["div"] = metrics_df["div"].astype(int)

    div_order = parse_div_order(args.divs, metrics_df["div"].unique().tolist())
    metrics_df = metrics_df[metrics_df["div"].isin(div_order)].copy()

    if args.method == "auto":
        methods = discover_methods(metrics_df)
    else:
        methods = [args.method]

    color_by_div = make_div_palette(div_order)

    for method_idx, method in enumerate(methods):
        if not should_plot_method(method):
            print(f"Skipping method '{method}'")
            continue
        method_df = metrics_df[metrics_df["method"] == method].copy()
        if method_df.empty:
            raise ValueError(f"No rows found for method '{method}'")

        png_path, svg_path, stats_path = target_outputs(output_dir, args.prefix, method)
        if args.skip_existing and png_path.exists() and svg_path.exists() and stats_path.exists():
            print(f"Skipping existing outputs for method '{method}'")
            continue

        rng = np.random.default_rng(int(args.rng_seed) + method_idx)
        fig, axes = plt.subplots(2, 2, figsize=(12, 8), dpi=int(args.dpi), constrained_layout=True)
        axes_list = axes.flatten().tolist()
        all_stats_rows: List[Dict[str, object]] = []

        for ax, (panel_letter, metric, label) in zip(axes_list, PANEL_SPECS):
            metric_numeric = pd.to_numeric(method_df[metric], errors="coerce")
            metric_df = method_df.assign(_metric=metric_numeric)
            values_by_div: Dict[int, np.ndarray] = {}
            for div in div_order:
                subset = metric_df[metric_df["div"] == div]
                values_by_div[div] = subset["_metric"].dropna().to_numpy(dtype=float)

            qc_rows = nan_qc_rows(
                metric=metric,
                panel_letter=panel_letter,
                divs=div_order,
                frame=metric_df,
                value_column="_metric",
                extra_fields={"method": method},
            )
            stats_rows = panel_stats_rows(
                metric=metric,
                panel_letter=panel_letter,
                divs=div_order,
                values_by_div=values_by_div,
                alpha=float(args.alpha),
                extra_fields={"method": method},
            )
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
                show_xlabel=panel_letter in {"L", "M"},
            )

        save_figure(fig, png_path, dpi=int(args.dpi), facecolor="white")
        save_figure(fig, svg_path, facecolor="white")
        plt.close(fig)

        stats_df = pd.DataFrame(all_stats_rows)
        if not stats_df.empty:
            ordered_columns = [
                "panel",
                "metric",
                "method",
                "div_a",
                "div_b",
                "n_a",
                "n_b",
                "median_a",
                "median_b",
                "U",
                "p_raw",
                "p_bh",
                "stars",
                "kept",
                "qc_reason",
            ]
            stats_df = stats_df[ordered_columns]
        stats_df.to_csv(stats_path, index=False)
        print(f"Wrote: {png_path}")
        print(f"Wrote: {svg_path}")
        print(f"Wrote: {stats_path}")


if __name__ == "__main__":
    main()
