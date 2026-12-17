#!/usr/bin/env python3
"""Plot motif z-score summaries."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

from _advanced_topology import canonical_prefix
from _figure_style import save_figure


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Plot motif z-scores")
    parser.add_argument("--motif-csv", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--prefix", help="Output prefix")
    parser.add_argument("--hue", default="well")
    parser.add_argument("--dpi", type=int, default=220)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    input_path = Path(args.motif_csv).resolve()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    prefix = canonical_prefix(input_path, args.prefix)
    df = pd.read_csv(input_path)
    fig, ax = plt.subplots(figsize=(10.5, 5.8), dpi=int(args.dpi), constrained_layout=True)
    sns.barplot(data=df, x="metric", y="z_score", hue=args.hue if args.hue in df.columns else None, ax=ax, errorbar="se")
    ax.axhline(0, color="#555555", linewidth=1)
    ax.tick_params(axis="x", rotation=35)
    ax.set_xlabel("")
    ax.set_ylabel("Observed vs null z-score")
    ax.set_title("Motif enrichment")
    out_path = output_dir / f"{prefix}_motif_zscores.png"
    save_figure(fig, out_path, dpi=int(args.dpi), facecolor="white", bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote: {out_path}")


if __name__ == "__main__":
    main()
