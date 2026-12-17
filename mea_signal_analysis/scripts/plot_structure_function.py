#!/usr/bin/env python3
"""Plot structure-function coupling bars by prior and well."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

from _advanced_topology import canonical_prefix
from _figure_style import save_figure


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Plot structure-function coupling Spearman rho values")
    parser.add_argument("--structure-function-csv", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--prefix", help="Output prefix")
    parser.add_argument("--dpi", type=int, default=220)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    input_path = Path(args.structure_function_csv).resolve()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    prefix = canonical_prefix(input_path, args.prefix)
    df = pd.read_csv(input_path)
    df["well_label"] = df[[col for col in ["recording_id", "well"] if col in df.columns]].astype(str).agg(" | ".join, axis=1)
    fig, ax = plt.subplots(figsize=(8.8, 5.8), dpi=int(args.dpi), constrained_layout=True)
    sns.barplot(data=df, x="prior", y="rho_spearman", hue="well_label", ax=ax)
    for patch, (_, row) in zip(ax.patches, df.iterrows()):
        if float(row.get("p_perm", 1.0)) < 0.05:
            ax.text(patch.get_x() + patch.get_width() / 2.0, patch.get_height(), "*", ha="center", va="bottom", fontsize=12)
    ax.axhline(0, color="black", linewidth=0.8)
    ax.set_xlabel("Structural prior")
    ax.set_ylabel("Spearman rho")
    ax.set_title("Structure-function coupling")
    ax.tick_params(axis="x", rotation=20)
    out_path = output_dir / f"{prefix}_structure_function.png"
    save_figure(fig, out_path, dpi=int(args.dpi), facecolor="white", bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote: {out_path}")


if __name__ == "__main__":
    main()
