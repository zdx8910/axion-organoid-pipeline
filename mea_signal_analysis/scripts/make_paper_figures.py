#!/usr/bin/env python3
"""Create four paper figures and a Delta-t sweep supplement from topology outputs."""

from __future__ import annotations

import argparse
import csv
import math
import re
import sys
from pathlib import Path
from typing import Dict, List, Sequence

import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.collections import LineCollection
from matplotlib.patches import Rectangle

from axion_layouts import ELECTRODE_ALIASES, TIME_ALIASES, WELL_ALIASES, channel_to_xy, infer_channel_grid_size, infer_well_from_electrode, parse_channel_id, resolve_column, try_parse_float, well_sort_key
from plot_connectivity_network import collect_channel_tokens, compute_degrees, normalize_edges
from _figure_style import save_figure


OKABE_ITO = ["#0072B2", "#E69F00", "#009E73", "#D55E00", "#CC79A7", "#56B4E9", "#F0E442", "#000000"]


def read_csv_optional(path: Path) -> pd.DataFrame:
    try:
        return pd.read_csv(path)
    except pd.errors.EmptyDataError:
        return pd.DataFrame()


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Build topology paper figures")
    parser.add_argument("--input-dir", required=True, help="Original spike-list CSV directory")
    parser.add_argument("--batch-dir", required=True)
    parser.add_argument("--connectivity-dir", required=True)
    parser.add_argument("--graph-dir", required=True)
    parser.add_argument("--motifs-dir", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--pattern", default="*_spike_list.csv")
    parser.add_argument("--recursive", action="store_true")
    parser.add_argument("--representative-well", default="B2")
    parser.add_argument("--dt-ms", type=int, default=20)
    parser.add_argument("--dpi", type=int, default=300)
    return parser.parse_args()


def setup_style() -> None:
    plt.rcParams.update({"font.family": ["Arial", "DejaVu Sans", "sans-serif"], "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 140})
    sns.set_theme(style="whitegrid", palette=OKABE_ITO)


def pass_wells(batch_dir: Path) -> pd.DataFrame:
    path = batch_dir / "combined_well_summary.csv"
    df = pd.read_csv(path, dtype=str, keep_default_na=False)
    if "qc_status" in df.columns:
        df = df[df["qc_status"].str.upper() == "PASS"].copy()
    return df


def discover_spikes(input_dir: Path, pattern: str, recursive: bool) -> List[Path]:
    paths = input_dir.rglob(pattern) if recursive else input_dir.glob(pattern)
    return sorted(path for path in paths if path.is_file())


def rep_recording(pass_df: pd.DataFrame, representative_well: str) -> str:
    rows = pass_df[pass_df["well"].str.upper() == representative_well.upper()].copy()
    if rows.empty:
        raise ValueError(f"Representative well {representative_well} has no PASS rows in combined_well_summary.csv")
    rows["_div_num"] = pd.to_numeric(rows.get("div", ""), errors="coerce")
    rows = rows.sort_values(["_div_num", "recording_prefix"], na_position="last")
    return str(rows.iloc[len(rows) // 2]["recording_prefix"])


def spike_file_for_recording(files: Sequence[Path], recording: str) -> Path:
    candidates = [p for p in files if sanitize_stem(p.stem).startswith(recording) or recording in sanitize_stem(p.stem)]
    if not candidates:
        raise FileNotFoundError(f"No spike CSV matching recording {recording}")
    return candidates[0]


def sanitize_stem(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", text).strip("_")


def load_spike_rows(path: Path, well: str) -> pd.DataFrame:
    rows: List[dict[str, object]] = []
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames:
            raise ValueError(f"{path}: CSV has no header")
        time_col = resolve_column(reader.fieldnames, TIME_ALIASES, required=True)
        electrode_col = resolve_column(reader.fieldnames, ELECTRODE_ALIASES, required=True)
        well_col = resolve_column(reader.fieldnames, WELL_ALIASES, required=False)
        for row in reader:
            t = try_parse_float((row.get(time_col) or "").strip())
            if t is None:
                continue
            electrode = (row.get(electrode_col) or "").strip()
            w = (row.get(well_col) or "").strip().upper() if well_col else ""
            if not w:
                inferred = infer_well_from_electrode(electrode)
                w = inferred.upper() if inferred else ""
            if w == well.upper():
                rows.append({"time_s": float(t), "electrode": electrode})
    return pd.DataFrame(rows)


def load_channel_summary(batch_dir: Path, recording: str, well: str) -> pd.DataFrame:
    df = pd.read_csv(batch_dir / "combined_channel_summary.csv", dtype=str, keep_default_na=False)
    df = df[(df["recording_prefix"] == recording) & (df["well"].str.upper() == well.upper())].copy()
    df["firing_rate_hz"] = pd.to_numeric(df["firing_rate_hz"], errors="coerce")
    return df


def connectivity_path(connectivity_dir: Path, recording: str, well: str, dt_ms: int) -> Path:
    matches = sorted(connectivity_dir.glob(f"connectivity_{recording}_{well}_dt{dt_ms}ms.csv"))
    if not matches:
        raise FileNotFoundError(f"No connectivity CSV for {recording} {well} dt{dt_ms}ms")
    return matches[0]


def matrix_path(connectivity_dir: Path, recording: str, well: str, dt_ms: int) -> Path:
    matches = sorted(connectivity_dir.glob(f"connectivity_{recording}_{well}_dt{dt_ms}ms_matrix.npz"))
    if not matches:
        raise FileNotFoundError(f"No connectivity matrix for {recording} {well} dt{dt_ms}ms")
    return matches[0]


def graph_metrics_table(graph_dir: Path) -> pd.DataFrame:
    rows = []
    for path in sorted(graph_dir.glob("graph_metrics_*.csv")):
        df = read_csv_optional(path)
        if not df.empty:
            rows.append(df)
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


def node_metrics_table(graph_dir: Path) -> pd.DataFrame:
    rows = []
    for path in sorted(graph_dir.glob("node_metrics_*.csv")):
        df = read_csv_optional(path)
        if not df.empty:
            rows.append(df)
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


def motif_table(motifs_dir: Path) -> pd.DataFrame:
    rows = []
    for path in sorted(motifs_dir.glob("motif_*.csv")):
        df = read_csv_optional(path)
        if not df.empty:
            rows.append(df)
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


def richclub_table(motifs_dir: Path) -> pd.DataFrame:
    rows = []
    for path in sorted(motifs_dir.glob("richclub_*.csv")):
        df = read_csv_optional(path)
        if not df.empty:
            rows.append(df)
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


def save_both(fig: plt.Figure, out_dir: Path, stem: str, dpi: int) -> List[str]:
    out_dir.mkdir(parents=True, exist_ok=True)
    outputs = []
    for ext in ("png", "svg"):
        path = out_dir / f"{stem}.{ext}"
        save_figure(fig, path, dpi=dpi, bbox_inches="tight")
        outputs.append(str(path))
        print(f"Wrote: {path}")
    plt.close(fig)
    return outputs


def panel_label(ax: plt.Axes, label: str) -> None:
    ax.text(-0.12, 1.06, label, transform=ax.transAxes, fontsize=13, fontweight="bold", va="top", ha="left")


def draw_placeholder(ax: plt.Axes, asset_path: Path) -> None:
    if asset_path.exists():
        img = plt.imread(asset_path)
        ax.imshow(img)
        ax.axis("off")
        return
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 6)
    ax.add_patch(Rectangle((1, 1.2), 8, 3.6, fill=False, lw=2, ec="#444444"))
    for i in range(6):
        ax.add_patch(Rectangle((1.6 + i * 1.1, 2.2), 0.55, 0.55, fc=OKABE_ITO[i % len(OKABE_ITO)], ec="white"))
    ax.text(5, 5.3, "MEA recording setup", ha="center", va="center", fontsize=11)
    ax.text(5, 0.55, "schematic placeholder", ha="center", va="center", fontsize=9)
    ax.axis("off")


def draw_raster(ax: plt.Axes, spikes: pd.DataFrame) -> None:
    if spikes.empty:
        ax.text(0.5, 0.5, "No spikes", ha="center", va="center", transform=ax.transAxes)
        return
    electrodes = sorted(spikes["electrode"].unique(), key=lambda e: str(e))
    y_map = {e: i for i, e in enumerate(electrodes)}
    subset = spikes.copy()
    start = subset["time_s"].min()
    subset["time_min"] = (subset["time_s"] - start) / 60.0
    ax.scatter(subset["time_min"], subset["electrode"].map(y_map), s=0.4, c="#222222", alpha=0.55)
    ax.set_xlabel("Time (min)")
    ax.set_ylabel("Electrode")
    ax.set_yticks([])


def draw_fr_heatmap(ax: plt.Axes, channel_df: pd.DataFrame) -> None:
    tokens = channel_df["electrode"].tolist()
    size = infer_channel_grid_size(tokens)
    mat = np.full((size, size), np.nan)
    for row in channel_df.itertuples(index=False):
        cid = parse_channel_id(getattr(row, "electrode"))
        if cid is None:
            continue
        x, y = channel_to_xy(cid)
        if int(y) < size and int(x) < size:
            mat[int(y), int(x)] = float(getattr(row, "firing_rate_hz"))
    sns.heatmap(mat, ax=ax, cmap="viridis", cbar_kws={"label": "Hz"}, square=True)
    ax.set_xlabel("Electrode x")
    ax.set_ylabel("Electrode y")


def draw_network_layout(ax: plt.Axes, df: pd.DataFrame, node_metric_df: pd.DataFrame | None = None) -> None:
    edges = normalize_edges(df, "source", "target", "weight")
    size = infer_channel_grid_size(collect_channel_tokens(df, "source", "target"))
    pos = {cid: channel_to_xy(cid) for cid in range(11, 11 + size * 10) if parse_channel_id(str(cid)) is not None}
    ids = sorted({parse_channel_id(v) for v in pd.concat([df["source"], df["target"]]).astype(str) if parse_channel_id(v) is not None})
    pos = {cid: channel_to_xy(cid) for cid in ids}
    segs = []
    widths = []
    for row in edges.itertuples(index=False):
        s = int(row.source_id)
        t = int(row.target_id)
        if s in pos and t in pos:
            segs.append([pos[s], pos[t]])
            widths.append(0.5 + 4.0 * float(row.weight) / max(edges["weight"].max(), 1e-9))
    ax.add_collection(LineCollection(segs, colors="#0072B255", linewidths=widths, zorder=1))
    node_colors = "#444444"
    if node_metric_df is not None and not node_metric_df.empty:
        hubs = set(node_metric_df[node_metric_df["hub_flag"].astype(str).str.lower().isin(["true", "1"])]["electrode"].astype(str))
        colors = ["#D55E00" if any(str(cid) in h for h in hubs) else "#0072B2" for cid in ids]
        node_colors = colors
    ax.scatter([pos[i][0] for i in ids], [pos[i][1] for i in ids], s=80, c=node_colors, edgecolors="white", linewidths=0.6, zorder=2)
    ax.set_aspect("equal")
    ax.set_xlabel("Electrode x")
    ax.set_ylabel("Electrode y")


def make_fig1(args: argparse.Namespace, out_dir: Path, pass_df: pd.DataFrame, recording: str, spike_path: Path) -> List[str]:
    spikes = load_spike_rows(spike_path, args.representative_well)
    channel = load_channel_summary(Path(args.batch_dir), recording, args.representative_well)
    all_channels = pd.read_csv(Path(args.batch_dir) / "combined_channel_summary.csv")
    pass_keys = set(zip(pass_df["recording_prefix"], pass_df["well"].str.upper()))
    all_channels = all_channels[[tuple(x) in pass_keys for x in zip(all_channels["recording_prefix"], all_channels["well"].str.upper())]].copy()
    all_channels["firing_rate_hz"] = pd.to_numeric(all_channels["firing_rate_hz"], errors="coerce")
    fig, axes = plt.subplots(2, 2, figsize=(11, 8))
    draw_placeholder(axes[0, 0], Path(__file__).resolve().parents[1] / "assets" / "setup_placeholder.png")
    draw_raster(axes[0, 1], spikes)
    draw_fr_heatmap(axes[1, 0], channel)
    sns.histplot(all_channels["firing_rate_hz"].dropna(), bins=40, ax=axes[1, 1], color=OKABE_ITO[0])
    axes[1, 1].set_xlabel("Channel firing rate (Hz)")
    axes[1, 1].set_ylabel("Count")
    for ax, label in zip(axes.flat, "ABCD"):
        panel_label(ax, label)
    fig.suptitle("Activity summary", fontsize=15, fontweight="bold")
    return save_both(fig, out_dir, "fig1_activity", args.dpi)


def make_fig2(args: argparse.Namespace, out_dir: Path, recording: str) -> List[str]:
    conn = pd.read_csv(connectivity_path(Path(args.connectivity_dir), recording, args.representative_well, args.dt_ms))
    mat_npz = np.load(matrix_path(Path(args.connectivity_dir), recording, args.representative_well, args.dt_ms), allow_pickle=True)
    weights = mat_npz["weights"]
    positive = conn[conn["weight"] > 0]["weight"]
    threshold = float(np.percentile(positive, 95)) if len(positive) else float("nan")
    fig, axes = plt.subplots(2, 2, figsize=(11, 8))
    sns.heatmap(weights, ax=axes[0, 0], cmap="viridis", cbar_kws={"label": "STTC"})
    axes[0, 0].set_xlabel("Electrode")
    axes[0, 0].set_ylabel("Electrode")
    sns.histplot(positive, bins=40, ax=axes[0, 1], color=OKABE_ITO[1])
    axes[0, 1].axvline(threshold, color="#D55E00", lw=2)
    axes[0, 1].set_xlabel("STTC weight")
    axes[0, 1].set_ylabel("Edge count")
    draw_network_layout(axes[1, 0], conn[conn["weight"] >= threshold].copy())
    thresholds = np.linspace(max(0.0, float(positive.min())) if len(positive) else 0.0, float(positive.max()) if len(positive) else 1.0, 40)
    n = weights.shape[0]
    densities = [float(np.sum(weights[np.triu_indices(n, 1)] >= t) / max(1, n * (n - 1) / 2)) for t in thresholds]
    axes[1, 1].plot(thresholds, densities, color=OKABE_ITO[2])
    axes[1, 1].axvline(threshold, color="#D55E00", lw=2)
    axes[1, 1].set_xlabel("STTC threshold")
    axes[1, 1].set_ylabel("Density")
    for ax, label in zip(axes.flat, "ABCD"):
        panel_label(ax, label)
    fig.suptitle("Functional connectivity", fontsize=15, fontweight="bold")
    return save_both(fig, out_dir, "fig2_connectivity", args.dpi)


def pivot_metrics(gdf: pd.DataFrame) -> pd.DataFrame:
    if gdf.empty:
        return gdf
    return gdf.pivot_table(index=["recording_id", "well"], columns="metric", values="value", aggfunc="first", dropna=False).reset_index()


def make_fig3(args: argparse.Namespace, out_dir: Path, recording: str) -> List[str]:
    gdf = graph_metrics_table(Path(args.graph_dir))
    wide = pivot_metrics(gdf)
    node = node_metrics_table(Path(args.graph_dir))
    rep_node = node[(node["recording_id"] == recording) & (node["well"].str.upper() == args.representative_well.upper())]
    conn = pd.read_csv(connectivity_path(Path(args.connectivity_dir), recording, args.representative_well, args.dt_ms))
    fig, axes = plt.subplots(2, 2, figsize=(11, 8))
    degree_counts = node.groupby("degree").size().reset_index(name="count")
    axes[0, 0].loglog(degree_counts["degree"].clip(lower=1), degree_counts["count"], "o", color=OKABE_ITO[0])
    axes[0, 0].set_xlabel("Degree k")
    axes[0, 0].set_ylabel("P(k) count")
    sns.scatterplot(data=node, x="degree", y="clustering", ax=axes[0, 1], s=18, color=OKABE_ITO[2])
    axes[0, 1].set_xlabel("Degree k")
    axes[0, 1].set_ylabel("C(k)")
    bar = wide[["sigma_er", "omega_ws"]].apply(pd.to_numeric, errors="coerce")
    axes[1, 0].bar(["sigma", "omega"], [bar["sigma_er"].mean(), bar["omega_ws"].mean()], color=[OKABE_ITO[0], OKABE_ITO[1]])
    axes[1, 0].errorbar(["sigma", "omega"], [bar["sigma_er"].mean(), bar["omega_ws"].mean()], yerr=[bar["sigma_er"].std(), bar["omega_ws"].std()], fmt="none", color="black")
    axes[1, 0].set_ylabel("Metric value")
    draw_network_layout(axes[1, 1], conn, rep_node)
    for ax, label in zip(axes.flat, "ABCD"):
        panel_label(ax, label)
    fig.suptitle("Graph topology", fontsize=15, fontweight="bold")
    return save_both(fig, out_dir, "fig3_graph", args.dpi)


def make_fig4(args: argparse.Namespace, out_dir: Path, recording: str) -> tuple[List[str], pd.DataFrame]:
    motifs = motif_table(Path(args.motifs_dir))
    rich = richclub_table(Path(args.motifs_dir))
    conn = pd.read_csv(connectivity_path(Path(args.connectivity_dir), recording, args.representative_well, args.dt_ms))
    node = node_metrics_table(Path(args.graph_dir))
    rep_node = node[(node["recording_id"] == recording) & (node["well"].str.upper() == args.representative_well.upper())]
    fig, axes = plt.subplots(2, 2, figsize=(12, 8))
    motif_summary = motifs.groupby("motif_id")["z"].mean().sort_values()
    axes[0, 0].barh(motif_summary.index.astype(str), motif_summary.values, color=OKABE_ITO[4])
    axes[0, 0].set_xlabel("Motif z-score")
    rich_summary = rich.groupby("k").agg(phi_norm=("phi_norm", "mean"), phi=("phi", "mean"), sd=("phi_norm", "std")).reset_index()
    axes[0, 1].plot(rich_summary["k"], rich_summary["phi"], label="phi(k)", color=OKABE_ITO[0])
    axes[0, 1].plot(rich_summary["k"], rich_summary["phi_norm"], label="phi_norm(k)", color=OKABE_ITO[3])
    axes[0, 1].fill_between(rich_summary["k"], rich_summary["phi_norm"] - rich_summary["sd"].fillna(0), rich_summary["phi_norm"] + rich_summary["sd"].fillna(0), color=OKABE_ITO[3], alpha=0.15)
    axes[0, 1].axhline(1.0, color="black", lw=1, ls="--")
    axes[0, 1].set_xlabel("Degree threshold k")
    axes[0, 1].set_ylabel("Coefficient")
    axes[0, 1].legend(frameon=False)
    draw_network_layout(axes[1, 0], conn, rep_node)
    wide = pivot_metrics(graph_metrics_table(Path(args.graph_dir)))
    kstars = rich[rich["in_rich_club"].astype(str).str.lower().isin(["true", "1"])].groupby(["recording_id", "well"])["k"].min().reset_index(name="k_star")
    table = wide.merge(kstars, on=["recording_id", "well"], how="left")
    cols = ["recording_id", "well", "sigma_er", "omega_ws", "modularity_Q", "powerlaw_alpha", "k_star"]
    table = table[[c for c in cols if c in table.columns]].copy()
    table_panel = table.head(8)
    axes[1, 1].axis("off")
    axes[1, 1].table(cellText=np.round(table_panel.select_dtypes(include=[np.number]), 3).astype(str).values if not table_panel.empty else [[""]], colLabels=table_panel.select_dtypes(include=[np.number]).columns.tolist() if not table_panel.empty else [""], loc="center", cellLoc="center")
    axes[1, 1].set_title("Summary metrics")
    for ax, label in zip(axes.flat, "ABCD"):
        panel_label(ax, label)
    fig.suptitle("Motifs and rich club", fontsize=15, fontweight="bold")
    return save_both(fig, out_dir, "fig4_motifs_richclub", args.dpi), table


def make_dt_sweep(args: argparse.Namespace, out_dir: Path, pass_df: pd.DataFrame) -> List[str]:
    rows = []
    for dt in [5, 10, 20, 50]:
        for path in Path(args.connectivity_dir).glob(f"connectivity_*_dt{dt}ms.csv"):
            if "_shuffled" in path.name:
                continue
            df = pd.read_csv(path)
            if df.empty:
                continue
            rows.append({"dt_ms": dt, "recording_id": df["recording_id"].iloc[0], "well": df["well"].iloc[0], "mean_sttc": pd.to_numeric(df["weight"], errors="coerce").mean(), "edge_density_top5": 0.05})
    data = pd.DataFrame(rows)
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    sns.lineplot(data=data, x="dt_ms", y="mean_sttc", marker="o", errorbar=("ci", 95), ax=ax, color=OKABE_ITO[0])
    ax.set_xlabel("Delta t (ms)")
    ax.set_ylabel("Mean STTC")
    ax.set_title("Delta-t sensitivity")
    return save_both(fig, out_dir, "figs1_dt_sweep", args.dpi)


def main() -> None:
    args = parse_args()
    setup_style()
    out_dir = Path(args.output_dir).resolve()
    pass_df = pass_wells(Path(args.batch_dir))
    recording = rep_recording(pass_df, args.representative_well)
    spike_path = spike_file_for_recording(discover_spikes(Path(args.input_dir), args.pattern, args.recursive), recording)
    outputs: List[str] = []
    outputs.extend(make_fig1(args, out_dir, pass_df, recording, spike_path))
    outputs.extend(make_fig2(args, out_dir, recording))
    outputs.extend(make_fig3(args, out_dir, recording))
    fig4_outputs, table = make_fig4(args, out_dir, recording)
    outputs.extend(fig4_outputs)
    outputs.extend(make_dt_sweep(args, out_dir, pass_df))
    table_path = out_dir / "fig4d_summary_table.csv"
    table.to_csv(table_path, index=False)
    outputs.append(str(table_path))
    print(f"Wrote: {table_path}")
    print("Fig 4D summary table:")
    print(table.to_string(index=False))


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise
