#!/usr/bin/env python3
"""Create publication-style plots from aggregated Axion summary tables."""

from __future__ import annotations

import argparse
import os
from pathlib import Path
from typing import Dict, List

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.font_manager import FontProperties, fontManager
from _figure_style import save_figure


CONDITION_ORDER = ["baseline", "stimulation", "post"]
CONDITION_ALIASES: Dict[str, str] = {
    "base": "baseline",
    "baseline": "baseline",
    "stim": "stimulation",
    "stimulation": "stimulation",
    "during": "stimulation",
    "during_stimulation": "stimulation",
    "post": "post",
    "post_stimulation": "post",
}
CONDITION_COLORS: Dict[str, str] = {
    "baseline": "#3A5A78",
    "stimulation": "#C66A2B",
    "post": "#4A7B62",
    "unknown": "#7A7A7A",
}
BG = "#F4F1EA"
PANEL_BG = "#FBF8F2"
TEXT_MAIN = "#1F1D1A"
GRID = "#D9D2C5"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Plot combined Axion summary tables using matplotlib/seaborn")
    parser.add_argument("--well-summary", required=True, help="Path to combined well summary CSV")
    parser.add_argument("--channel-summary", help="Path to combined channel summary CSV")
    parser.add_argument("--output-dir", required=True, help="Output directory for figures")
    parser.add_argument("--prefix", default="combined", help="Output filename prefix")
    parser.add_argument("--top-n-electrodes", type=int, default=30, help="Top N electrodes for bar chart")
    parser.add_argument("--dpi", type=int, default=240, help="PNG DPI")
    parser.add_argument("--annotate-heatmap", action="store_true", help="Annotate heatmap cells with firing rates")
    parser.add_argument("--font-dir", help="Directory containing .ttf fonts (Instrument Sans). Can also be set with MEA_FONT_DIR.")
    return parser.parse_args()


def normalize_condition(value: object) -> str:
    if pd.isna(value):
        return "unknown"
    key = str(value or "").strip().lower()
    return CONDITION_ALIASES.get(key, key if key else "unknown")


def split_well(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    out["well"] = out["well"].astype(str)
    out["well_row"] = out["well"].str.extract(r"^([A-Za-z])", expand=False).str.upper()
    out["well_col"] = pd.to_numeric(out["well"].str.extract(r"^[A-Za-z](\d+)$", expand=False), errors="coerce")
    return out


def setup_canvas_typography(font_dir: str | None) -> None:
    candidates: List[Path] = []
    if font_dir:
        candidates.append(Path(font_dir))
    candidates.extend(
        [
            *([Path(os.environ["MEA_FONT_DIR"])] if os.environ.get("MEA_FONT_DIR") else []),
            Path(__file__).resolve().parents[2] / "canvas-fonts",
        ]
    )

    for d in candidates:
        if not d.exists():
            continue
        for ttf in d.glob("*.ttf"):
            try:
                fontManager.addfont(str(ttf))
            except Exception:
                pass
        break

    plt.rcParams["font.family"] = "Instrument Sans"
    plt.rcParams["axes.titlesize"] = 16
    plt.rcParams["axes.labelsize"] = 11
    plt.rcParams["xtick.labelsize"] = 9
    plt.rcParams["ytick.labelsize"] = 9


def save_condition_heatmaps(well_df: pd.DataFrame, output_dir: Path, prefix: str, dpi: int, annotate: bool) -> None:
    conds = [c for c in CONDITION_ORDER if c in set(well_df["condition_norm"])]
    if not conds:
        return

    n = len(conds)
    fig, axes = plt.subplots(nrows=1, ncols=n, figsize=(5.4 * n, 5.5), squeeze=False)
    fig.patch.set_facecolor(BG)
    vmin = float(well_df["well_firing_rate_hz"].min())
    vmax = float(well_df["well_firing_rate_hz"].max())
    cmap = LinearSegmentedColormap.from_list(
        "mea_fire",
        ["#F8F5EF", "#D7E5F0", "#8DB8D9", "#F2C98E", "#DF8A55", "#A3472A"],
    )

    for idx, cond in enumerate(conds):
        ax = axes[0][idx]
        sub = well_df[well_df["condition_norm"] == cond]
        piv = (
            sub.pivot_table(
                index="well_row",
                columns="well_col",
                values="well_firing_rate_hz",
                aggfunc="mean",
            )
            .sort_index()
            .sort_index(axis=1)
        )
        annot_df = piv.round(1).astype(str) if annotate else False
        hm = sns.heatmap(
            piv,
            cmap=cmap,
            vmin=vmin,
            vmax=vmax,
            linewidths=0.9,
            linecolor="#F6F2E9",
            ax=ax,
            cbar=(idx == n - 1),
            cbar_kws={"label": "Well firing rate (Hz)", "fraction": 0.045, "pad": 0.02},
            square=True,
            annot=annot_df,
            fmt="",
            annot_kws={"fontsize": 7, "color": TEXT_MAIN},
        )
        ax.set_title(f"{cond.title()}  (n={len(sub)})", fontsize=13, fontweight="bold", color=TEXT_MAIN, pad=10)
        ax.set_xlabel("Well Column", fontsize=10)
        ax.set_ylabel("Well Row", fontsize=10 if idx == 0 else 0)
        if idx != 0:
            ax.set_ylabel("")
        ax.tick_params(axis="x", labelsize=9)
        ax.tick_params(axis="y", labelsize=9)
        ax.set_facecolor(PANEL_BG)

        review = sub[sub["qc_status"].astype(str).str.upper() == "REVIEW"]
        if not review.empty:
            row_order = list(piv.index)
            col_order = list(piv.columns)
            for _, r in review.iterrows():
                rr = r["well_row"]
                cc = r["well_col"]
                if rr in row_order and cc in col_order:
                    y = row_order.index(rr)
                    x = col_order.index(cc)
                    ax.add_patch(plt.Rectangle((x, y), 1, 1, fill=False, edgecolor="#8E2A1C", linewidth=1.7))

    fig.suptitle("Well Firing Rate Heatmaps by Condition", y=1.02, fontsize=17, fontweight="bold", color=TEXT_MAIN)
    fig.text(
        0.01,
        0.02,
        "Bordered cells indicate QC REVIEW wells",
        fontsize=10,
        color="#5A544A",
    )
    fig.tight_layout()
    out = output_dir / f"{prefix}_condition_heatmaps.png"
    save_figure(fig, out, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote: {out}")


def save_condition_distribution(well_df: pd.DataFrame, output_dir: Path, prefix: str, dpi: int) -> None:
    plot_df = well_df.copy()
    plot_df = plot_df[plot_df["well_firing_rate_hz"] >= 0]
    order = [c for c in CONDITION_ORDER if c in set(plot_df["condition_norm"])]
    order.extend(sorted(set(plot_df["condition_norm"]) - set(order)))
    if plot_df.empty or not order:
        return

    fig, ax = plt.subplots(figsize=(10.5, 6.4))
    fig.patch.set_facecolor(BG)
    palette = {k: CONDITION_COLORS.get(k, CONDITION_COLORS["unknown"]) for k in order}
    sns.violinplot(
        data=plot_df,
        x="condition_norm",
        y="well_firing_rate_hz",
        hue="condition_norm",
        order=order,
        cut=0,
        inner="quartile",
        linewidth=1,
        palette=palette,
        saturation=0.9,
        dodge=False,
        legend=False,
        ax=ax,
    )
    sns.stripplot(
        data=plot_df,
        x="condition_norm",
        y="well_firing_rate_hz",
        order=order,
        hue="qc_status",
        palette={"PASS": "#28333F", "REVIEW": "#8E2A1C"},
        alpha=0.8,
        jitter=0.18,
        size=4.5,
        edgecolor="#ffffff",
        linewidth=0.35,
        ax=ax,
    )
    ax.set_xlabel("Condition", fontsize=11)
    ax.set_ylabel("Well firing rate (Hz)", fontsize=11)
    ax.set_title("Well Firing Rate Distribution by Condition", fontsize=15, fontweight="bold", color=TEXT_MAIN)
    handles, labels = ax.get_legend_handles_labels()
    if handles:
        ax.legend(handles[:2], labels[:2], title="QC")
    ax.grid(axis="y", alpha=0.28, color=GRID)
    ax.set_facecolor(PANEL_BG)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    out = output_dir / f"{prefix}_condition_distribution.png"
    save_figure(fig, out, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote: {out}")


def save_top_electrodes(channel_df: pd.DataFrame, output_dir: Path, prefix: str, top_n: int, dpi: int) -> None:
    if channel_df.empty:
        return

    data = channel_df.sort_values("firing_rate_hz", ascending=False).head(top_n).copy()
    data["label"] = data["well"].astype(str) + "/" + data["electrode"].astype(str)
    data = data.iloc[::-1]

    fig, ax = plt.subplots(figsize=(11.8, max(5.5, 0.3 * len(data) + 1.4)))
    fig.patch.set_facecolor(BG)
    cond_palette = {
        c: CONDITION_COLORS.get(c, CONDITION_COLORS["unknown"])
        for c in set(data["condition_norm"].astype(str))
    }
    sns.barplot(
        data=data,
        x="firing_rate_hz",
        y="label",
        hue="condition_norm",
        dodge=False,
        palette=cond_palette,
        ax=ax,
    )
    ax.set_xlabel("Firing rate (Hz)", fontsize=11)
    ax.set_ylabel("Well / electrode", fontsize=11)
    ax.set_title(f"Top {len(data)} Electrodes by Firing Rate", fontsize=15, fontweight="bold", color=TEXT_MAIN)
    ax.grid(axis="x", alpha=0.25, color=GRID)
    ax.set_facecolor(PANEL_BG)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(title="Condition", loc="lower right")
    ax.tick_params(axis="y", labelsize=9)
    fig.tight_layout()
    out = output_dir / f"{prefix}_top_electrodes.png"
    save_figure(fig, out, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote: {out}")


def main() -> None:
    args = parse_args()
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    setup_canvas_typography(args.font_dir)
    sns.set_theme(style="whitegrid", context="notebook")

    well_df = pd.read_csv(args.well_summary)
    if well_df.empty:
        raise ValueError(f"No rows found in well summary: {args.well_summary}")
    well_df["condition_norm"] = well_df.get("condition", "").astype(str).map(normalize_condition)
    well_df["well_firing_rate_hz"] = pd.to_numeric(well_df.get("well_firing_rate_hz"), errors="coerce").fillna(0.0)
    well_df["qc_status"] = well_df.get("qc_status", "PASS").astype(str).str.upper()
    well_df = split_well(well_df)

    save_condition_heatmaps(well_df, output_dir, args.prefix, args.dpi, args.annotate_heatmap)
    save_condition_distribution(well_df, output_dir, args.prefix, args.dpi)

    if args.channel_summary:
        channel_df = pd.read_csv(args.channel_summary)
        if not channel_df.empty:
            channel_df["condition_norm"] = channel_df.get("condition", "").astype(str).map(normalize_condition)
            channel_df["firing_rate_hz"] = pd.to_numeric(channel_df.get("firing_rate_hz"), errors="coerce").fillna(0.0)
            save_top_electrodes(channel_df, output_dir, args.prefix, args.top_n_electrodes, args.dpi)


if __name__ == "__main__":
    main()
