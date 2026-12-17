#!/usr/bin/env python3
"""Plot spatial electrode networks colored by cartography role."""

from __future__ import annotations

import argparse
import re
from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

from _cartography import ROLE_COLORS, ROLE_ORDER, role_display_name, role_sort_key
from axion_layouts import channel_to_xy, extract_div_number, parse_channel_id, well_sort_key
from _figure_style import save_figure


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Plot spatial cartography-colored connectivity networks")
    parser.add_argument("--connectivity-csv", required=True, help="Merged connectivity_all CSV")
    parser.add_argument("--node-metrics", required=True, help="Longitudinal node-metrics CSV")
    parser.add_argument("--output-dir", required=True, help="Directory for PNG outputs")
    parser.add_argument("--prefix", default="network", help="Output prefix")
    parser.add_argument("--method", default="auto", help="auto or one explicit method")
    parser.add_argument("--wells", help="Optional comma-separated well filter")
    parser.add_argument("--recording-id", help="Optional comma-separated recording_id filter")
    parser.add_argument("--dpi", type=int, default=220, help="Raster DPI")
    parser.add_argument("--skip-existing", action="store_true", help="Skip existing output PNGs")
    return parser.parse_args()


def parse_subset(raw: str | None, upper: bool = False) -> set[str] | None:
    if not raw:
        return None
    values = {token.strip() for token in str(raw).split(",") if token.strip()}
    if upper:
        values = {value.upper() for value in values}
    return values or None


def normalize_method(value: object) -> str:
    text = "" if value is None else str(value).strip()
    return text if text else "all"


def sanitize_text(value: object) -> str:
    text = re.sub(r"[^A-Za-z0-9._-]+", "_", str(value)).strip("_")
    return text or "value"


def output_path(output_dir: Path, prefix: str, recording_id: str, well: str, method: str) -> Path:
    return output_dir / f"{prefix}_{sanitize_text(recording_id)}_{sanitize_text(well)}_{sanitize_text(method)}_cartography_spatial.png"


def scaled_linewidths(values: np.ndarray) -> np.ndarray:
    if values.size == 0:
        return values
    min_value = float(np.min(values))
    max_value = float(np.max(values))
    if max_value <= min_value:
        return np.full(values.shape, 1.6, dtype=float)
    return 0.6 + ((values - min_value) / (max_value - min_value)) * 2.6


def main() -> None:
    args = parse_args()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    node_df = pd.read_csv(args.node_metrics)
    connectivity_df = pd.read_csv(args.connectivity_csv)
    node_df["well"] = node_df["well"].astype(str).str.upper()
    node_df["method"] = node_df.get("method", pd.Series(dtype=object)).map(normalize_method)
    connectivity_df["well"] = connectivity_df["well"].astype(str).str.upper()
    connectivity_df["method"] = connectivity_df.get("method", pd.Series(dtype=object)).map(normalize_method)
    connectivity_df["weight_numeric"] = pd.to_numeric(connectivity_df["weight"], errors="coerce")
    if "kept" in connectivity_df.columns:
        kept_mask = ~connectivity_df["kept"].fillna("").astype(str).str.strip().str.lower().isin({"0", "false", "no", "n"})
        connectivity_df = connectivity_df[kept_mask].copy()
    connectivity_df = connectivity_df[connectivity_df["weight_numeric"].notna()].copy()

    wells_filter = parse_subset(args.wells, upper=True)
    recording_filter = parse_subset(args.recording_id, upper=False)
    if wells_filter is not None:
        node_df = node_df[node_df["well"].isin(wells_filter)].copy()
        connectivity_df = connectivity_df[connectivity_df["well"].isin(wells_filter)].copy()
    if recording_filter is not None:
        node_df = node_df[node_df["recording_id"].astype(str).isin(recording_filter)].copy()
        connectivity_df = connectivity_df[connectivity_df["recording_id"].astype(str).isin(recording_filter)].copy()
    methods = sorted(node_df["method"].unique().tolist()) if args.method == "auto" else [args.method]

    grouped = node_df.groupby(["recording_id", "well", "method"], sort=False)
    for method in methods:
        method_keys = [key for key in grouped.groups.keys() if key[2] == method]
        for recording_id, well, _method in sorted(method_keys, key=lambda item: (extract_div_number(item[0]) or 10**9, well_sort_key(item[1]), item[0])):
            out_path = output_path(output_dir, args.prefix, recording_id, well, method)
            if args.skip_existing and out_path.exists():
                print(f"Skipping existing output: {out_path}")
                continue

            nodes = grouped.get_group((recording_id, well, method)).copy()
            nodes = nodes[(nodes.get("qc_reason", pd.Series("", index=nodes.index)).fillna("").astype(str).str.strip() == "") | nodes.get("qc_reason", pd.Series("", index=nodes.index)).isna()].copy()
            if nodes.empty:
                continue
            nodes["Z"] = pd.to_numeric(nodes.get("Z"), errors="coerce")
            nodes["role"] = nodes.get("cartography_role", pd.Series("unassigned", index=nodes.index)).fillna("unassigned").astype(str)
            nodes["channel_id"] = nodes["electrode"].map(parse_channel_id)
            nodes = nodes[nodes["channel_id"].notna()].copy()
            if nodes.empty:
                continue
            nodes["x"] = nodes["channel_id"].map(lambda value: channel_to_xy(int(value))[0])
            nodes["y"] = nodes["channel_id"].map(lambda value: channel_to_xy(int(value))[1])
            node_index = {str(row.electrode): row for row in nodes.itertuples(index=False)}

            edges = connectivity_df[
                (connectivity_df["recording_id"].astype(str) == str(recording_id))
                & (connectivity_df["well"] == well)
                & (connectivity_df["method"] == method)
            ].copy()
            edges = edges[edges["source"].isin(node_index) & edges["target"].isin(node_index)].copy()

            fig, ax = plt.subplots(figsize=(6.8, 6.2), dpi=int(args.dpi), constrained_layout=True)
            if len(node_index) < 3:
                ax.text(0.5, 0.5, "skipped (qc)", transform=ax.transAxes, ha="center", va="center", fontsize=12, color="#666666")
                ax.axis("off")
            else:
                line_widths = scaled_linewidths(edges["weight_numeric"].to_numpy(dtype=float))
                for edge_row, line_width in zip(edges.itertuples(index=False), line_widths):
                    source = node_index[str(edge_row.source)]
                    target = node_index[str(edge_row.target)]
                    ax.plot([source.x, target.x], [source.y, target.y], color="#7a7a7a", alpha=0.4, linewidth=float(line_width), zorder=1)
                for role in ROLE_ORDER + ["unassigned"]:
                    role_nodes = nodes[nodes["role"] == role]
                    if role_nodes.empty:
                        continue
                    ax.scatter(role_nodes["x"], role_nodes["y"], s=110, color=ROLE_COLORS[role], edgecolors="black", linewidths=0.4, zorder=3)
                for row in nodes.itertuples(index=False):
                    ax.text(float(row.x), float(row.y) + 0.16, str(row.electrode).split("_")[-1], ha="center", va="bottom", fontsize=7)
                ax.set_aspect("equal")
                ax.set_xticks([])
                ax.set_yticks([])
                ax.spines["top"].set_visible(False)
                ax.spines["right"].set_visible(False)
                ax.spines["left"].set_visible(False)
                ax.spines["bottom"].set_visible(False)
                legend_handles = [
                    Line2D([0], [0], marker="o", linestyle="", markerfacecolor=ROLE_COLORS[role], markeredgecolor="black", markeredgewidth=0.4, markersize=8, label=role_display_name(role if role != "unassigned" else "unassigned"))
                    for role in ROLE_ORDER + ["unassigned"]
                ]
                ax.legend(handles=legend_handles, frameon=False, loc="center left", bbox_to_anchor=(1.01, 0.5), fontsize=8)
            ax.set_title(f"{recording_id} | {well} | {method}")
            save_figure(fig, out_path, dpi=int(args.dpi), facecolor="white", bbox_inches="tight")
            plt.close(fig)
            print(f"Wrote: {out_path}")


if __name__ == "__main__":
    main()
