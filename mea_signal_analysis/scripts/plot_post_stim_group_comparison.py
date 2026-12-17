#!/usr/bin/env python3
"""Plot group-level comparison views for many post-stimulation datasets."""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
from _figure_style import save_figure


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Plot post-stimulation group comparison")
    parser.add_argument("--group-csv", required=True, help="Path to group_well_comparison.csv")
    parser.add_argument("--output-dir", required=True, help="Directory for plot outputs")
    parser.add_argument("--prefix", default="post_stim_group", help="Output filename prefix")
    parser.add_argument("--z-threshold", type=float, default=3.0, help="Absolute z-score threshold for outliers")
    parser.add_argument("--dpi", type=int, default=240)
    return parser.parse_args()


def to_num(df: pd.DataFrame, cols: List[str]) -> pd.DataFrame:
    out = df.copy()
    for c in cols:
        out[c] = pd.to_numeric(out[c], errors="coerce")
    return out


def zscore(series: pd.Series) -> pd.Series:
    sd = series.std(ddof=1)
    if sd is None or sd == 0 or pd.isna(sd):
        return pd.Series([0.0] * len(series), index=series.index)
    return (series - series.mean()) / sd


def plot_trend(df: pd.DataFrame, metric: str, out: Path, z_thr: float, dpi: int) -> None:
    d = df.copy()
    d = d.sort_values("dataset_index_num")
    d["z"] = zscore(d[metric])
    d["is_outlier"] = d["z"].abs() >= z_thr

    fig, ax = plt.subplots(figsize=(12, 5.6))
    fig.patch.set_facecolor("#FAF9F6")
    ax.set_facecolor("#FFFFFF")

    ax.plot(d["dataset_index_num"], d[metric], color="#355C7D", linewidth=1.6, alpha=0.85)
    ax.scatter(d.loc[~d["is_outlier"], "dataset_index_num"], d.loc[~d["is_outlier"], metric], s=28, color="#2A9D8F")
    ax.scatter(d.loc[d["is_outlier"], "dataset_index_num"], d.loc[d["is_outlier"], metric], s=40, color="#D62828", label="outlier")

    rolling = d[metric].rolling(window=5, center=True, min_periods=1).mean()
    ax.plot(d["dataset_index_num"], rolling, color="#F4A261", linewidth=2.2, label="rolling mean (5)")

    ax.set_title(f"{metric} across datasets", fontsize=14, fontweight="bold")
    ax.set_xlabel("dataset index")
    ax.set_ylabel(metric)
    ax.grid(alpha=0.25)
    ax.legend(loc="best")
    fig.tight_layout()
    save_figure(fig, out, dpi=dpi, bbox_inches="tight")
    plt.close(fig)


def plot_distribution(df: pd.DataFrame, metric: str, out: Path, dpi: int) -> None:
    fig, ax = plt.subplots(figsize=(8.2, 5.6))
    fig.patch.set_facecolor("#FAF9F6")
    ax.set_facecolor("#FFFFFF")

    sns.violinplot(y=df[metric], color="#A8DADC", inner="quartile", cut=0, linewidth=1, ax=ax)
    sns.stripplot(y=df[metric], color="#1D3557", alpha=0.7, jitter=0.18, size=4, ax=ax)
    ax.set_title(f"{metric} distribution", fontsize=14, fontweight="bold")
    ax.set_ylabel(metric)
    ax.set_xlabel("")
    ax.grid(axis="y", alpha=0.25)
    fig.tight_layout()
    save_figure(fig, out, dpi=dpi, bbox_inches="tight")
    plt.close(fig)


def plot_scatter(df: pd.DataFrame, out: Path, z_thr: float, dpi: int) -> pd.DataFrame:
    d = df.copy()
    d["z_rate"] = zscore(d["well_firing_rate_hz"])
    d["z_channels"] = zscore(d["active_channels"])
    d["outlier_reason"] = ""
    d.loc[d["z_rate"].abs() >= z_thr, "outlier_reason"] += "rate;"
    d.loc[d["z_channels"].abs() >= z_thr, "outlier_reason"] += "channels;"
    d["outlier_reason"] = d["outlier_reason"].str.rstrip(";")
    d["is_outlier"] = d["outlier_reason"] != ""

    fig, ax = plt.subplots(figsize=(8.4, 6.2))
    fig.patch.set_facecolor("#FAF9F6")
    ax.set_facecolor("#FFFFFF")

    ax.scatter(
        d.loc[~d["is_outlier"], "active_channels"],
        d.loc[~d["is_outlier"], "well_firing_rate_hz"],
        s=36,
        color="#2A9D8F",
        alpha=0.8,
        label="normal",
    )
    ax.scatter(
        d.loc[d["is_outlier"], "active_channels"],
        d.loc[d["is_outlier"], "well_firing_rate_hz"],
        s=48,
        color="#D62828",
        alpha=0.9,
        label="outlier",
    )
    ax.set_title("active_channels vs well_firing_rate_hz", fontsize=14, fontweight="bold")
    ax.set_xlabel("active_channels")
    ax.set_ylabel("well_firing_rate_hz")
    ax.grid(alpha=0.25)
    ax.legend(loc="best")
    fig.tight_layout()
    save_figure(fig, out, dpi=dpi, bbox_inches="tight")
    plt.close(fig)

    return d


def write_outliers_csv(df: pd.DataFrame, out: Path) -> None:
    cols = [
        "dataset_name",
        "dataset_index",
        "input_csv",
        "spike_count",
        "active_channels",
        "well_firing_rate_hz",
        "mean_channel_firing_rate_hz",
        "z_rate",
        "z_channels",
        "outlier_reason",
    ]
    out_df = df[df["is_outlier"]].copy()
    out_df = out_df.sort_values(["dataset_index_num", "dataset_name"])
    for c in cols:
        if c not in out_df.columns:
            out_df[c] = ""
    out_df[cols].to_csv(out, index=False)


def main() -> None:
    args = parse_args()
    group_csv = Path(args.group_csv)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(group_csv)
    needed = ["dataset_name", "dataset_index", "active_channels", "well_firing_rate_hz", "spike_count", "mean_channel_firing_rate_hz"]
    for c in needed:
        if c not in df.columns:
            raise ValueError(f"Missing required column: {c}")

    df = to_num(df, ["dataset_index", "active_channels", "well_firing_rate_hz", "spike_count", "mean_channel_firing_rate_hz"])
    df["dataset_index_num"] = df["dataset_index"]
    if df["dataset_index_num"].isna().all():
        df["dataset_index_num"] = range(len(df))

    sns.set_theme(style="whitegrid", context="notebook")

    plot_trend(
        df,
        metric="well_firing_rate_hz",
        out=out_dir / f"{args.prefix}_trend_well_firing_rate.png",
        z_thr=args.z_threshold,
        dpi=args.dpi,
    )
    plot_trend(
        df,
        metric="active_channels",
        out=out_dir / f"{args.prefix}_trend_active_channels.png",
        z_thr=args.z_threshold,
        dpi=args.dpi,
    )
    plot_distribution(
        df,
        metric="well_firing_rate_hz",
        out=out_dir / f"{args.prefix}_distribution_well_firing_rate.png",
        dpi=args.dpi,
    )
    plot_distribution(
        df,
        metric="active_channels",
        out=out_dir / f"{args.prefix}_distribution_active_channels.png",
        dpi=args.dpi,
    )
    flagged = plot_scatter(
        df,
        out=out_dir / f"{args.prefix}_scatter_channels_vs_rate.png",
        z_thr=args.z_threshold,
        dpi=args.dpi,
    )
    write_outliers_csv(flagged, out_dir / f"{args.prefix}_outlier_datasets.csv")

    print(f"Wrote: {out_dir / f'{args.prefix}_trend_well_firing_rate.png'}")
    print(f"Wrote: {out_dir / f'{args.prefix}_trend_active_channels.png'}")
    print(f"Wrote: {out_dir / f'{args.prefix}_distribution_well_firing_rate.png'}")
    print(f"Wrote: {out_dir / f'{args.prefix}_distribution_active_channels.png'}")
    print(f"Wrote: {out_dir / f'{args.prefix}_scatter_channels_vs_rate.png'}")
    print(f"Wrote: {out_dir / f'{args.prefix}_outlier_datasets.csv'}")


if __name__ == "__main__":
    main()
