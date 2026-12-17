#!/usr/bin/env python3
"""Plot circular small-multiple cartography networks across DIVs."""

from __future__ import annotations

import argparse
import math
from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.path import Path as MplPath
from matplotlib.patches import PathPatch

from _cartography import ROLE_COLORS, ROLE_ORDER, role_sort_key
from axion_layouts import parse_channel_id, well_sort_key
from _figure_style import save_figure


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Plot circular cartography networks across DIVs")
    parser.add_argument("--connectivity-csv", required=True, help="Merged connectivity_all CSV")
    parser.add_argument("--node-metrics", required=True, help="Longitudinal node-metrics CSV")
    parser.add_argument("--output-dir", required=True, help="Directory for PNG outputs")
    parser.add_argument("--prefix", default="network", help="Output prefix")
    parser.add_argument("--method", default="auto", help="auto or one explicit method")
    parser.add_argument("--wells", help="Optional comma-separated well filter")
    parser.add_argument("--max-divs", type=int, default=6, help="Maximum subplots per row")
    parser.add_argument("--dpi", type=int, default=220, help="Raster DPI")
    parser.add_argument("--skip-existing", action="store_true", help="Skip existing output PNGs")
    return parser.parse_args()


def parse_subset(raw: str | None) -> set[str] | None:
    if not raw:
        return None
    values = {token.strip().upper() for token in str(raw).split(",") if token.strip()}
    return values or None


def normalize_method(value: object) -> str:
    text = "" if value is None else str(value).strip()
    return text if text else "all"


def scaled_widths(values: np.ndarray) -> np.ndarray:
    if values.size == 0:
        return values
    min_value = float(np.min(values))
    max_value = float(np.max(values))
    if max_value <= min_value:
        return np.full(values.shape, 1.2, dtype=float)
    return 0.5 + ((values - min_value) / (max_value - min_value)) * 2.2


def circular_positions(labels: List[str]) -> Dict[str, Tuple[float, float]]:
    if not labels:
        return {}
    angles = np.linspace(np.pi / 2.0, np.pi / 2.0 + (2.0 * np.pi), num=len(labels), endpoint=False)
    return {label: (float(np.cos(angle)), float(np.sin(angle))) for label, angle in zip(labels, angles)}


def add_arc(ax, source_xy: Tuple[float, float], target_xy: Tuple[float, float], linewidth: float, color: str = "#7a7a7a") -> None:
    source = np.asarray(source_xy, dtype=float)
    target = np.asarray(target_xy, dtype=float)
    control = (source + target) * 0.20
    path = MplPath([tuple(source), tuple(control), tuple(target)], [MplPath.MOVETO, MplPath.CURVE3, MplPath.CURVE3])
    ax.add_patch(PathPatch(path, facecolor="none", edgecolor=color, linewidth=linewidth, alpha=0.4, zorder=1))


def figure_path(output_dir: Path, prefix: str, well: str, method: str) -> Path:
    return output_dir / f"{prefix}_{well}_{method}_cartography_circular.png"


def main() -> None:
    args = parse_args()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    node_df = pd.read_csv(args.node_metrics)
    connectivity_df = pd.read_csv(args.connectivity_csv)
    node_df["well"] = node_df["well"].astype(str).str.upper()
    node_df["method"] = node_df.get("method", pd.Series(dtype=object)).map(normalize_method)
    node_df["div_numeric"] = pd.to_numeric(node_df.get("div_numeric", node_df.get("div")), errors="coerce")
    node_df["Z"] = pd.to_numeric(node_df.get("Z"), errors="coerce")
    connectivity_df["well"] = connectivity_df["well"].astype(str).str.upper()
    connectivity_df["method"] = connectivity_df.get("method", pd.Series(dtype=object)).map(normalize_method)
    connectivity_df["div_numeric"] = pd.to_numeric(connectivity_df.get("div"), errors="coerce")
    connectivity_df["weight_numeric"] = pd.to_numeric(connectivity_df["weight"], errors="coerce")
    if "kept" in connectivity_df.columns:
        kept_mask = ~connectivity_df["kept"].fillna("").astype(str).str.strip().str.lower().isin({"0", "false", "no", "n"})
        connectivity_df = connectivity_df[kept_mask].copy()
    connectivity_df = connectivity_df[connectivity_df["weight_numeric"].notna()].copy()

    wells_filter = parse_subset(args.wells)
    if wells_filter is not None:
        node_df = node_df[node_df["well"].isin(wells_filter)].copy()
        connectivity_df = connectivity_df[connectivity_df["well"].isin(wells_filter)].copy()

    methods = sorted(node_df["method"].unique().tolist()) if args.method == "auto" else [args.method]
    for method in methods:
        method_nodes = node_df[node_df["method"] == method].copy()
        if method_nodes.empty:
            raise ValueError(f"No rows found for method '{method}'")
        for well in sorted(method_nodes["well"].dropna().unique().tolist(), key=well_sort_key):
            out_path = figure_path(output_dir, args.prefix, well, method)
            if args.skip_existing and out_path.exists():
                print(f"Skipping existing output: {out_path}")
                continue

            well_nodes = method_nodes[method_nodes["well"] == well].copy()
            divs = sorted(int(value) for value in well_nodes["div_numeric"].dropna().unique().tolist())
            if not divs:
                continue
            ncols = min(int(args.max_divs), len(divs))
            nrows = int(math.ceil(len(divs) / max(1, ncols)))
            fig, axes = plt.subplots(nrows, ncols, figsize=(4.2 * ncols, 4.2 * nrows), dpi=int(args.dpi), constrained_layout=True)
            if not isinstance(axes, np.ndarray):
                axes_array = np.asarray([axes], dtype=object)
            else:
                axes_array = axes.reshape(-1)

            for ax in axes_array[len(divs):]:
                ax.axis("off")

            for ax, div in zip(axes_array, divs):
                div_nodes = well_nodes[well_nodes["div_numeric"] == div].copy()
                if "recording_order" in div_nodes.columns:
                    div_nodes["_recording_order"] = pd.to_numeric(div_nodes["recording_order"], errors="coerce")
                    div_nodes = div_nodes.sort_values(["_recording_order", "recording_id"])
                else:
                    div_nodes = div_nodes.sort_values(["recording_id"])
                recording_id = str(div_nodes.iloc[0]["recording_id"])
                div_nodes = div_nodes[div_nodes.get("qc_reason", pd.Series("", index=div_nodes.index)).fillna("").astype(str).str.strip().eq("") | div_nodes.get("qc_reason", pd.Series("", index=div_nodes.index)).isna()].copy()
                div_nodes["role"] = div_nodes.get("cartography_role", pd.Series("unassigned", index=div_nodes.index)).fillna("unassigned").astype(str)
                div_nodes["channel_id"] = div_nodes["electrode"].map(parse_channel_id)
                div_nodes = div_nodes[div_nodes["channel_id"].notna()].copy()
                if len(div_nodes) < 3:
                    ax.text(0.5, 0.5, "skipped (qc)", transform=ax.transAxes, ha="center", va="center", fontsize=11, color="#666666")
                    ax.axis("off")
                    continue

                div_nodes = div_nodes.sort_values(["role", "Z", "electrode"], key=lambda series: series.map(role_sort_key) if series.name == "role" else series, ascending=[True, False, True])
                labels = div_nodes["electrode"].astype(str).tolist()
                positions = circular_positions(labels)
                node_lookup = {str(row.electrode): row for row in div_nodes.itertuples(index=False)}
                div_edges = connectivity_df[
                    (connectivity_df["method"] == method)
                    & (connectivity_df["well"] == well)
                    & (
                        (connectivity_df["div_numeric"] == div)
                        | (connectivity_df["recording_id"].astype(str) == recording_id)
                    )
                ].copy()
                div_edges = div_edges[div_edges["source"].isin(node_lookup) & div_edges["target"].isin(node_lookup)].copy()
                widths = scaled_widths(div_edges["weight_numeric"].to_numpy(dtype=float))
                for edge_row, line_width in zip(div_edges.itertuples(index=False), widths):
                    add_arc(ax, positions[str(edge_row.source)], positions[str(edge_row.target)], float(line_width))
                for row in div_nodes.itertuples(index=False):
                    x, y = positions[str(row.electrode)]
                    ax.scatter([x], [y], s=90, color=ROLE_COLORS.get(str(row.role), ROLE_COLORS["unassigned"]), edgecolors="black", linewidths=0.4, zorder=3)
                weight_min = float(div_edges["weight_numeric"].min()) if not div_edges.empty else float("nan")
                weight_max = float(div_edges["weight_numeric"].max()) if not div_edges.empty else float("nan")
                range_text = f"{weight_min:.1f} - {weight_max:.1f}" if not div_edges.empty else "no edges"
                ax.text(0.5, -0.10, range_text, transform=ax.transAxes, ha="center", va="top", fontsize=9, color="#555555")
                ax.set_title(f"DIV {div}", fontsize=11)
                ax.set_aspect("equal")
                ax.set_xlim(-1.25, 1.25)
                ax.set_ylim(-1.25, 1.25)
                ax.axis("off")

            fig.suptitle(f"{well} | {method}", fontsize=14)
            save_figure(fig, out_path, dpi=int(args.dpi), facecolor="white", bbox_inches="tight")
            plt.close(fig)
            print(f"Wrote: {out_path}")


if __name__ == "__main__":
    main()
