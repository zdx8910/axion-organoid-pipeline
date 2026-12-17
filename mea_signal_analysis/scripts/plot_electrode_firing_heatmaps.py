#!/usr/bin/env python3
"""Plot electrode-level firing-rate heatmaps on Axion well-plate geometry."""

from __future__ import annotations

import argparse
import math
import re
from pathlib import Path
from typing import Iterable

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.cm import ScalarMappable

from _figure_style import save_figure
from axion_layouts import (
    PLATE_LAYOUTS,
    channel_to_xy,
    detect_plate_layout,
    generate_grid_channel_ids,
    generate_well_names,
    infer_channel_grid_size,
    parse_channel_id,
    well_sort_key,
)


BG = "#F4F1EA"
PANEL_BG = "#FBF8F2"
MISSING = "#D7D1C6"
TEXT = "#1F1D1A"
GRID = "#D9D2C5"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Plot per-electrode firing-rate heatmaps using Axion well and electrode geometry."
    )
    parser.add_argument("--channel-summary", required=True, help="CSV with well, electrode, firing_rate_hz columns")
    parser.add_argument("--output-dir", required=True, help="Directory for heatmap outputs")
    parser.add_argument("--prefix", default="combined", help="Output filename prefix")
    parser.add_argument(
        "--page-cols",
        default="recording_prefix,condition,div",
        help="Comma-separated metadata columns that define one output page; use empty string for one combined page",
    )
    parser.add_argument("--well", action="append", help="Optional well filter; repeat for multiple wells")
    parser.add_argument("--recording", action="append", help="Optional recording_prefix filter; repeat for multiple recordings")
    parser.add_argument("--condition", action="append", help="Optional condition filter; repeat for multiple conditions")
    parser.add_argument("--div", action="append", help="Optional DIV filter; repeat for multiple DIVs")
    parser.add_argument("--plate-wells", type=int, choices=sorted(PLATE_LAYOUTS), help="Force plate layout by well count")
    parser.add_argument("--electrodes-per-well", type=int, help="Force electrode count per well, e.g. 16 or 64")
    parser.add_argument("--aggregate", choices=["mean", "median", "max"], default="mean", help="Aggregation for duplicate rows")
    parser.add_argument("--annotate", action="store_true", help="Annotate electrode dots with firing-rate values")
    parser.add_argument("--dpi", type=int, default=240, help="PNG DPI")
    parser.add_argument("--svg", action="store_true", help="Also write SVG copies")
    return parser.parse_args()


def split_csv_arg(raw: str) -> list[str]:
    return [item.strip() for item in str(raw or "").split(",") if item.strip()]


def slugify(parts: Iterable[object]) -> str:
    text = "_".join(str(part) for part in parts if str(part).strip())
    text = re.sub(r"[^A-Za-z0-9._-]+", "_", text).strip("_")
    return text or "all"


def normalize_filter(values: list[str] | None) -> set[str]:
    return {str(v).strip().upper() for v in (values or []) if str(v).strip()}


def apply_filters(df: pd.DataFrame, args: argparse.Namespace) -> pd.DataFrame:
    out = df.copy()
    filters = {
        "well": normalize_filter(args.well),
        "recording_prefix": normalize_filter(args.recording),
        "condition": normalize_filter(args.condition),
        "div": normalize_filter(args.div),
    }
    for col, allowed in filters.items():
        if not allowed or col not in out.columns:
            continue
        out = out[out[col].astype(str).str.strip().str.upper().isin(allowed)]
    return out


def infer_plate(df: pd.DataFrame, forced_wells: int | None):
    if forced_wells is not None:
        return PLATE_LAYOUTS[int(forced_wells)]
    plate_type = ""
    if "plate_type" in df.columns:
        values = [str(v).strip() for v in df["plate_type"].dropna().unique() if str(v).strip()]
        plate_type = values[0] if values else ""
    wells = sorted(set(df["well"].astype(str).str.strip().str.upper()), key=well_sort_key)
    return detect_plate_layout({"Plate Type": plate_type}, wells)


def infer_electrode_grid(df: pd.DataFrame, plate_layout, forced_electrodes: int | None) -> int:
    if forced_electrodes is not None:
        grid = int(round(math.sqrt(max(1, int(forced_electrodes)))))
        if grid * grid != int(forced_electrodes):
            raise ValueError("--electrodes-per-well must be a square number, e.g. 16 or 64")
        return grid
    grid_from_labels = infer_channel_grid_size(df["electrode"].dropna().tolist(), default=0)
    layout_grid = int(round(math.sqrt(max(1, int(plate_layout.electrodes_per_well)))))
    if layout_grid * layout_grid != int(plate_layout.electrodes_per_well):
        layout_grid = 4
    return max(layout_grid, grid_from_labels)


def page_columns(df: pd.DataFrame, raw: str) -> list[str]:
    requested = split_csv_arg(raw)
    return [col for col in requested if col in df.columns]


def page_groups(df: pd.DataFrame, cols: list[str]):
    if not cols:
        yield tuple(), df
        return
    keys = cols[0] if len(cols) == 1 else cols
    for key, group in df.groupby(keys, dropna=False, sort=True):
        if not isinstance(key, tuple):
            key = (key,)
        yield key, group


def aggregate_rates(df: pd.DataFrame, agg: str) -> pd.DataFrame:
    values = []
    for _, row in df.iterrows():
        channel_id = parse_channel_id(row["electrode"])
        if channel_id is None:
            continue
        values.append(
            {
                "well": str(row["well"]).strip().upper(),
                "channel_id": int(channel_id),
                "firing_rate_hz": float(row["firing_rate_hz"]),
            }
        )
    if not values:
        return pd.DataFrame(columns=["well", "channel_id", "firing_rate_hz"])
    out = pd.DataFrame(values)
    reducer = {"mean": "mean", "median": "median", "max": "max"}[agg]
    return out.groupby(["well", "channel_id"], as_index=False)["firing_rate_hz"].agg(reducer)


def build_title(page_cols: list[str], page_key: tuple[object, ...], prefix: str) -> str:
    if not page_cols:
        return f"{prefix} electrode firing rates"
    tokens = [f"{col}={value}" for col, value in zip(page_cols, page_key)]
    return f"{prefix} electrode firing rates | " + ", ".join(tokens)


def draw_page(
    rates: pd.DataFrame,
    *,
    page_cols: list[str],
    page_key: tuple[object, ...],
    plate_layout,
    grid_size: int,
    output_base: Path,
    title_prefix: str,
    annotate: bool,
    dpi: int,
    write_svg: bool,
) -> tuple[Path, Path | None]:
    wells_present = set(rates["well"].astype(str))
    observed_wells = sorted(wells_present, key=well_sort_key)
    plate_wells = generate_well_names(plate_layout.rows, plate_layout.cols)
    wells_to_draw = [well for well in plate_wells if well in wells_present]
    if not wells_to_draw:
        wells_to_draw = observed_wells

    values = rates["firing_rate_hz"].to_numpy(dtype=float)
    vmax = float(np.nanmax(values)) if values.size else 1.0
    if not np.isfinite(vmax) or vmax <= 0:
        vmax = 1.0
    norm = Normalize(vmin=0.0, vmax=vmax)
    cmap = LinearSegmentedColormap.from_list(
        "electrode_fire",
        ["#253494", "#2C7FB8", "#41B6C4", "#7FCDBB", "#FFFF33", "#FEC44F", "#D95F0E"],
    )

    rows = plate_layout.rows
    cols = plate_layout.cols
    if not wells_to_draw or set(wells_to_draw) != set(plate_wells).intersection(wells_present):
        rows = max(1, math.ceil(math.sqrt(max(1, len(wells_to_draw)))))
        cols = max(1, math.ceil(len(wells_to_draw) / rows))

    fig_w = max(7.5, cols * 1.75 + 1.7)
    fig_h = max(5.4, rows * 1.75 + 1.4)
    fig, axes = plt.subplots(rows, cols, figsize=(fig_w, fig_h), squeeze=False)
    fig.patch.set_facecolor(BG)

    rate_map = {(str(r.well), int(r.channel_id)): float(r.firing_rate_hz) for r in rates.itertuples()}
    well_positions = {}
    for well in wells_to_draw:
        if well in plate_wells:
            idx = plate_wells.index(well)
            well_positions[well] = divmod(idx, plate_layout.cols)
        else:
            idx = wells_to_draw.index(well)
            well_positions[well] = divmod(idx, cols)

    for ax in axes.ravel():
        ax.set_facecolor(PANEL_BG)
        ax.set_xticks([])
        ax.set_yticks([])
        for spine in ax.spines.values():
            spine.set_color(GRID)
            spine.set_linewidth(0.8)

    channel_ids = generate_grid_channel_ids(grid_size)
    for well, (row_idx, col_idx) in well_positions.items():
        ax = axes[row_idx][col_idx]
        xs = []
        ys = []
        colors = []
        labels = []
        for channel_id in channel_ids:
            x, y = channel_to_xy(channel_id)
            rate = rate_map.get((well, channel_id))
            xs.append(x)
            ys.append(y)
            colors.append(MISSING if rate is None else cmap(norm(rate)))
            labels.append("" if rate is None else f"{rate:.1f}")

        ax.scatter(xs, ys, s=105, c=colors, edgecolors="#FFFFFF", linewidths=0.55)
        if annotate and grid_size <= 8:
            for x, y, label in zip(xs, ys, labels):
                if label:
                    ax.text(x, y, label, ha="center", va="center", fontsize=5.5, color=TEXT)
        for i in range(grid_size):
            ax.axhline(i, color="#ECE6DA", linewidth=0.45, zorder=0)
            ax.axvline(i, color="#ECE6DA", linewidth=0.45, zorder=0)
        ax.set_xlim(-0.6, grid_size - 0.4)
        ax.set_ylim(grid_size - 0.4, -0.6)
        ax.set_aspect("equal")
        ax.set_title(well, fontsize=9, fontweight="bold", color=TEXT, pad=2)

    fig.suptitle(build_title(page_cols, page_key, title_prefix), fontsize=13, fontweight="bold", color=TEXT)
    scalar = ScalarMappable(norm=norm, cmap=cmap)
    scalar.set_array([])
    cbar = fig.colorbar(scalar, ax=axes.ravel().tolist(), fraction=0.025, pad=0.018)
    cbar.set_label("Firing rate (Hz)", fontsize=9)
    cbar.ax.tick_params(labelsize=8)
    fig.text(0.01, 0.015, "Light gray electrodes were not observed in the channel summary.", fontsize=8, color="#5A544A")

    png_path = output_base.with_suffix(".png")
    save_figure(fig, png_path, dpi=dpi, bbox_inches="tight")
    svg_path = None
    if write_svg:
        svg_path = output_base.with_suffix(".svg")
        save_figure(fig, svg_path, bbox_inches="tight")
    plt.close(fig)
    return png_path, svg_path


def main() -> None:
    args = parse_args()
    input_path = Path(args.channel_summary)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(input_path)
    required = {"well", "electrode", "firing_rate_hz"}
    missing = sorted(required - set(df.columns))
    if missing:
        raise ValueError(f"Missing required columns in {input_path}: {missing}")
    df = apply_filters(df, args)
    df["well"] = df["well"].astype(str).str.strip().str.upper()
    df["electrode"] = df["electrode"].astype(str).str.strip()
    df["firing_rate_hz"] = pd.to_numeric(df["firing_rate_hz"], errors="coerce")
    df = df.dropna(subset=["well", "electrode", "firing_rate_hz"])
    if df.empty:
        raise ValueError("No channel-summary rows remain after filtering.")

    plate_layout = infer_plate(df, args.plate_wells)
    grid_size = infer_electrode_grid(df, plate_layout, args.electrodes_per_well)
    page_cols = page_columns(df, args.page_cols)

    manifest_rows = []
    groups = list(page_groups(df, page_cols))
    single_page = len(groups) == 1
    for page_key, group in groups:
        rates = aggregate_rates(group, args.aggregate)
        if rates.empty:
            continue
        suffix = "electrode_firing_heatmaps" if single_page else f"{slugify(page_key)}_electrode_firing_heatmaps"
        output_base = output_dir / f"{args.prefix}_{suffix}"
        png_path, svg_path = draw_page(
            rates,
            page_cols=page_cols,
            page_key=page_key,
            plate_layout=plate_layout,
            grid_size=grid_size,
            output_base=output_base,
            title_prefix=args.prefix,
            annotate=args.annotate,
            dpi=args.dpi,
            write_svg=args.svg,
        )
        manifest_rows.append(
            {
                "png": str(png_path),
                "svg": "" if svg_path is None else str(svg_path),
                "page_columns": ",".join(page_cols),
                "page_values": "|".join(str(v) for v in page_key),
                "plate_type": plate_layout.plate_type,
                "plate_rows": plate_layout.rows,
                "plate_cols": plate_layout.cols,
                "electrode_grid": f"{grid_size}x{grid_size}",
                "wells_plotted": rates["well"].nunique(),
                "electrodes_observed": len(rates),
                "max_firing_rate_hz": float(rates["firing_rate_hz"].max()),
            }
        )
        print(f"Wrote: {png_path}")
        if svg_path is not None:
            print(f"Wrote: {svg_path}")

    if not manifest_rows:
        raise ValueError("No heatmaps were written because no parseable electrode IDs were found.")

    manifest_path = output_dir / f"{args.prefix}_electrode_firing_heatmap_manifest.csv"
    pd.DataFrame(manifest_rows).to_csv(manifest_path, index=False)
    print(f"Wrote: {manifest_path}")


if __name__ == "__main__":
    main()
