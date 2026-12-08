#!/usr/bin/env python3
"""Plot cartography role-proportion trajectories across DIVs."""

from __future__ import annotations

import argparse
import math
from pathlib import Path
from typing import Dict, List

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

from _cartography import ROLE_COLORS, ROLE_ORDER, role_display_name
from _figure_style import apply_pub_style, load_phases, save_publication, shade_phases


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Plot cartography role-proportion trajectories across DIVs")
    parser.add_argument("--proportions-csv", required=True, help="Long-form cartography role proportions CSV")
    parser.add_argument("--output-dir", required=True, help="Directory for outputs")
    parser.add_argument("--prefix", default="network", help="Output prefix")
    parser.add_argument("--method", default="auto", help="auto or one explicit method")
    parser.add_argument("--alpha", type=float, default=0.001, help="Per-role ANOVA cutoff")
    parser.add_argument("--dpi", type=int, default=220, help="Raster DPI")
    parser.add_argument("--skip-existing", action="store_true", help="Skip methods whose outputs already exist")
    parser.add_argument("--phases-json", default=None, help="Optional maturation summary JSON for phase shading")
    return parser.parse_args()


def normalize_method(value: object) -> str:
    text = "" if value is None else str(value).strip()
    return text if text else "all"


def method_outputs(output_dir: Path, prefix: str, method: str) -> tuple[Path, Path, Path, Path]:
    stem = f"{prefix}_{method}_cartography_role_trajectory"
    return (
        output_dir / f"{stem}.png",
        output_dir / f"{stem}.svg",
        output_dir / f"{stem}.pdf",
        output_dir / f"{stem}_stats.csv",
    )


def sem(values: np.ndarray) -> float:
    if values.size <= 1:
        return 0.0
    return float(np.std(values, ddof=1) / math.sqrt(values.size))


def main() -> None:
    args = parse_args()
    apply_pub_style()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    phases, _peak_div = load_phases(args.phases_json)
    df = pd.read_csv(args.proportions_csv)
    df["method"] = df.get("method", pd.Series(dtype=object)).map(normalize_method)
    df["div_numeric"] = pd.to_numeric(df.get("div_numeric", df.get("div")), errors="coerce")
    df["proportion"] = pd.to_numeric(df["proportion"], errors="coerce")
    df = df.dropna(subset=["div_numeric"]).copy()

    methods = sorted(df["method"].unique().tolist()) if args.method == "auto" else [args.method]
    for method in methods:
        method_df = df[df["method"] == method].copy()
        if method_df.empty:
            raise ValueError(f"No rows found for method '{method}'")
        png_path, svg_path, pdf_path, stats_path = method_outputs(output_dir, args.prefix, method)
        if args.skip_existing and png_path.exists() and svg_path.exists() and pdf_path.exists() and stats_path.exists():
            print(f"Skipping existing outputs for method '{method}'")
            continue

        fig, ax = plt.subplots(figsize=(5.0, 3.4), dpi=int(args.dpi), constrained_layout=False)
        stats_rows: List[Dict[str, object]] = []
        plotted_roles: List[str] = []
        max_x = float(method_df["div_numeric"].max())

        for role in ROLE_ORDER:
            role_df = method_df[method_df["role"] == role].copy()
            if role_df.empty:
                continue
            role_df = role_df.dropna(subset=["proportion"])
            if role_df.empty or float(role_df["proportion"].sum()) == 0.0:
                continue
            plotted_roles.append(role)
            summary = (
                role_df.groupby("div_numeric", sort=True)["proportion"]
                .agg(["mean", "count", "std"])
                .reset_index()
                .rename(columns={"mean": "mean_prop", "count": "n"})
            )
            summary["sem"] = summary.apply(lambda row: 0.0 if int(row["n"]) <= 1 else float(row["std"]) / math.sqrt(int(row["n"])), axis=1)
            x = summary["div_numeric"].to_numpy(dtype=float)
            y = summary["mean_prop"].to_numpy(dtype=float)
            y_sem = summary["sem"].to_numpy(dtype=float)
            color = ROLE_COLORS[role]

            ax.plot(x, y, color=color, linewidth=2.2, label=role_display_name(role))
            ax.fill_between(x, y - y_sem, y + y_sem, color=color, alpha=0.18, linewidth=0)

            groups = [group["proportion"].dropna().to_numpy(dtype=float) for _div, group in role_df.groupby("div_numeric", sort=True)]
            valid_groups = [values for values in groups if values.size > 0]
            p_value = float("nan")
            kept = False
            if len(valid_groups) >= 2 and sum(values.size for values in valid_groups) > len(valid_groups):
                _f_stat, p_value = stats.f_oneway(*valid_groups)
                kept = bool(math.isfinite(float(p_value)) and float(p_value) < float(args.alpha))
            stats_rows.append(
                {
                    "method": method,
                    "role": role,
                    "n_divs": int(len(valid_groups)),
                    "n_wells_total": int(sum(values.size for values in valid_groups)),
                    "p_anova": float(p_value) if math.isfinite(float(p_value)) else float("nan"),
                    "kept": kept,
                }
            )

        wide = method_df.pivot_table(
            index=["div_numeric", "well"],
            columns="role",
            values="proportion",
            aggfunc="mean",
        ).reindex(columns=ROLE_ORDER)
        valid_wide = wide.dropna(how="any")
        if not valid_wide.empty:
            composition = valid_wide.groupby(level="div_numeric", sort=True).mean()
            row_sums = composition.sum(axis=1).replace(0, np.nan)
            composition = composition.div(row_sums, axis=0).dropna(how="any")
            counts = valid_wide.groupby(level="div_numeric").size().reindex(composition.index)
            plotted_roles = [role for role in ROLE_ORDER if float(composition[role].sum()) > 0.0]
        else:
            composition = pd.DataFrame(columns=ROLE_ORDER)
            counts = pd.Series(dtype=int)
            plotted_roles = []

        if not plotted_roles:
            ax.text(0.5, 0.5, "no data", transform=ax.transAxes, ha="center", va="center", fontsize=12, color="#666666")
        else:
            x = composition.index.to_numpy(dtype=float)
            y_values = [composition[role].to_numpy(dtype=float) for role in ROLE_ORDER]
            colors = [ROLE_COLORS[role] for role in ROLE_ORDER]
            shade_phases(ax, phases)
            stacks = ax.stackplot(
                x,
                y_values,
                colors=colors,
                labels=[role_display_name(role) for role in ROLE_ORDER],
                edgecolor="white",
                linewidth=0.3,
                zorder=2,
            )
            for _phase_name, start_div, end_div, color in phases:
                if start_div is None or end_div is None:
                    continue
                ax.axvspan(start_div, end_div, color=color, alpha=0.12, linewidth=0, zorder=3)
            min_n = int(counts.min()) if not counts.empty else 0
            max_n = int(counts.max()) if not counts.empty else 0
            ax.text(
                0.03,
                0.94,
                f"n = {min_n}-{max_n} wells / DIV",
                transform=ax.transAxes,
                ha="left",
                va="top",
                fontsize=7,
            )
            ax.text(
                0.03,
                0.86,
                "early DIV: few active nodes",
                transform=ax.transAxes,
                ha="left",
                va="top",
                fontsize=7,
                color="#666666",
            )
            ax.legend(
                stacks[::-1],
                [role_display_name(role) for role in ROLE_ORDER[::-1]],
                title="Cartographic role",
                frameon=False,
                loc="center left",
                bbox_to_anchor=(1.01, 0.5),
                fontsize=6.5,
                title_fontsize=7,
            )
        ax.set_xlabel("Days in vitro (DIV)")
        ax.set_ylabel("Mean node-role proportion")
        ax.set_title("STTC cartographic role composition", loc="left", fontweight="bold")
        ax.grid(alpha=0.2, linestyle="--")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.set_xlim(float(method_df["div_numeric"].min()), max_x)
        ax.set_ylim(0.0, 1.0)

        fig.subplots_adjust(left=0.14, right=0.67, top=0.9, bottom=0.17)
        save_publication(fig, output_dir, f"{args.prefix}_{method}_cartography_role_trajectory", dpi=int(args.dpi))
        plt.close(fig)
        pd.DataFrame(stats_rows).to_csv(stats_path, index=False)
        print(f"Wrote: {stats_path}")


if __name__ == "__main__":
    main()
