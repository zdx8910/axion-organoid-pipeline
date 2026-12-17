#!/usr/bin/env python3
"""Plot Watts-Strogatz rewiring sweep reference curves."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

from _advanced_topology import canonical_prefix
from _figure_style import save_figure


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Plot normalized Watts-Strogatz rewiring sweep curves")
    parser.add_argument("--sweep-csv", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--prefix", help="Output prefix")
    parser.add_argument("--dpi", type=int, default=220)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    input_path = Path(args.sweep_csv).resolve()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    prefix = canonical_prefix(input_path, args.prefix)
    df = pd.read_csv(input_path)
    label_cols = [col for col in ["recording_id", "well", "method"] if col in df.columns]
    df["series"] = df[label_cols].astype(str).agg("|".join, axis=1) if label_cols else "reference"
    long = df.melt(id_vars=["p", "series"], value_vars=["C_norm", "L_norm"], var_name="metric", value_name="normalized_value")
    fig, ax = plt.subplots(figsize=(8.2, 5.4), dpi=int(args.dpi), constrained_layout=True)
    ax.axvspan(1e-3, 1e-1, color="#d8ead7", alpha=0.45, label="small-world reference band")
    sns.lineplot(data=long, x="p", y="normalized_value", hue="metric", style="series", estimator=None, ax=ax)
    ax.set_xscale("log")
    ax.set_xlabel("Rewiring probability p")
    ax.set_ylabel("Normalized C/C0 or L/L0")
    ax.set_title("Watts-Strogatz rewiring reference")
    ax.grid(True, which="both", alpha=0.25)
    out_path = output_dir / f"{prefix}_rewiring_sweep.png"
    save_figure(fig, out_path, dpi=int(args.dpi), facecolor="white", bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote: {out_path}")


if __name__ == "__main__":
    main()
