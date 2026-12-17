#!/usr/bin/env python3
"""Render raster plots for Axion spike CSV files."""

from __future__ import annotations

import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path
from typing import Dict, Iterable, List, Tuple

import matplotlib.pyplot as plt
from matplotlib.font_manager import fontManager
from _figure_style import save_figure


TIME_ALIASES = ["time (s)", "time", "timestamp", "spike time", "spiketime", "time_s"]
ELECTRODE_ALIASES = ["electrode", "channel", "electrode name", "channel label"]
WELL_ALIASES = ["well", "well label", "well id", "wellname"]
ELECTRODE_WELL_PATTERN = re.compile(r"^\s*([A-Za-z]+\d+)_")
ELECTRODE_SUFFIX_PATTERN = re.compile(r"_(\d+)$")
WELL_COLORS = {
    "A1": "#355C7D",
    "A2": "#6C5B7B",
    "A3": "#C06C84",
    "B1": "#2A9D8F",
    "B2": "#E9C46A",
    "B3": "#F4A261",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Batch plot raster plots for Axion spike CSV files")
    parser.add_argument("--input-dir", required=True, help="Directory containing spike CSV files")
    parser.add_argument("--output-dir", required=True, help="Directory for raster images")
    parser.add_argument("--pattern", default="*_spike_list.csv", help="Glob for spike CSV files")
    parser.add_argument("--recursive", action="store_true", help="Search recursively")
    parser.add_argument("--dpi", type=int, default=220, help="Raster plot DPI")
    parser.add_argument("--max-point-size", type=float, default=1.0, help="Scatter marker size")
    parser.add_argument("--alpha", type=float, default=0.55, help="Scatter alpha")
    parser.add_argument("--font-dir", help="Optional font directory")
    return parser.parse_args()


def normalize_header(name: str) -> str:
    return " ".join(name.strip().lower().replace("_", " ").split())


def resolve_column(headers: Iterable[str], aliases: List[str], required: bool = True) -> str | None:
    normalized = {normalize_header(h): h for h in headers}
    for alias in aliases:
        if alias in normalized:
            return normalized[alias]
    if required:
        raise ValueError(f"Required column missing. Expected one of {aliases}. Available headers: {list(headers)}")
    return None


def sanitize_prefix(file_path: Path) -> str:
    stem = file_path.stem
    stem = re.sub(r"_spike_list$", "", stem, flags=re.IGNORECASE)
    stem = re.sub(r"[^A-Za-z0-9._-]+", "_", stem).strip("_")
    return stem or "mea"


def infer_well(electrode: str) -> str:
    match = ELECTRODE_WELL_PATTERN.match(electrode)
    if match:
        return match.group(1).upper()
    return "NA"


def electrode_sort_key(label: str) -> Tuple[int, int, str]:
    suffix_match = ELECTRODE_SUFFIX_PATTERN.search(label)
    if suffix_match:
        suffix = suffix_match.group(1)
        if len(suffix) >= 2:
            return (0, int(suffix[-2]), int(suffix[-1]))
        return (0, 0, int(suffix))
    return (1, 0, label)


def find_inputs(input_dir: Path, pattern: str, recursive: bool) -> List[Path]:
    paths = input_dir.rglob(pattern) if recursive else input_dir.glob(pattern)
    return sorted(p for p in paths if p.is_file())


def setup_fonts(font_dir: str | None) -> None:
    if not font_dir:
        return
    d = Path(font_dir)
    if not d.exists():
        return
    for ttf in d.glob("*.ttf"):
        try:
            fontManager.addfont(str(ttf))
        except Exception:
            pass
    plt.rcParams["font.family"] = "Instrument Sans"


def load_spikes(csv_path: Path) -> Tuple[Dict[str, Dict[str, List[float]]], int]:
    grouped: Dict[str, Dict[str, List[float]]] = defaultdict(lambda: defaultdict(list))
    skipped = 0
    with csv_path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames:
            raise ValueError(f"No header row in {csv_path}")
        time_col = resolve_column(reader.fieldnames, TIME_ALIASES, required=True)
        electrode_col = resolve_column(reader.fieldnames, ELECTRODE_ALIASES, required=True)
        well_col = resolve_column(reader.fieldnames, WELL_ALIASES, required=False)

        for row in reader:
            raw_time = (row.get(time_col) or "").strip()
            try:
                time_s = float(raw_time)
            except ValueError:
                skipped += 1
                continue
            electrode = (row.get(electrode_col) or "").strip()
            if not electrode:
                skipped += 1
                continue
            well = (row.get(well_col) or "").strip().upper() if well_col else ""
            if not well:
                well = infer_well(electrode)
            grouped[well][electrode].append(time_s)
    return grouped, skipped


def render_raster(
    grouped: Dict[str, Dict[str, List[float]]],
    csv_path: Path,
    output_png: Path,
    dpi: int,
    point_size: float,
    alpha: float,
) -> dict[str, object]:
    wells = sorted(grouped.keys())
    if not wells:
        raise ValueError(f"No spike rows found in {csv_path}")

    all_times = [t for by_electrode in grouped.values() for times in by_electrode.values() for t in times]
    t_min = min(all_times)
    t_max = max(all_times)
    duration = max(0.0, t_max - t_min)

    fig_h = max(3.6, 1.8 * len(wells) + 1.6)
    fig, axes = plt.subplots(len(wells), 1, figsize=(15.5, fig_h), sharex=True, squeeze=False)
    fig.patch.set_facecolor("#F4F1EA")

    total_spikes = 0
    total_channels = 0

    for idx, well in enumerate(wells):
        ax = axes[idx][0]
        by_electrode = grouped[well]
        electrodes = sorted(by_electrode.keys(), key=electrode_sort_key)
        total_channels += len(electrodes)
        y_positions = {electrode: i for i, electrode in enumerate(electrodes)}

        xs: List[float] = []
        ys: List[int] = []
        for electrode in electrodes:
            times = by_electrode[electrode]
            total_spikes += len(times)
            xs.extend(times)
            ys.extend([y_positions[electrode]] * len(times))

        color = WELL_COLORS.get(well, "#355C7D")
        ax.scatter(xs, ys, s=point_size, c=color, alpha=alpha, linewidths=0, rasterized=True)
        ax.set_facecolor("#FBF8F2")
        ax.set_ylabel(well, rotation=0, labelpad=26, fontsize=10, fontweight="bold", color="#2B2721")
        ax.set_yticks(range(len(electrodes)))
        labels = [e.split("_")[-1] for e in electrodes]
        if len(labels) > 24:
            tick_step = max(1, len(labels) // 18)
            ticks = list(range(0, len(labels), tick_step))
            ax.set_yticks(ticks)
            ax.set_yticklabels([labels[t] for t in ticks], fontsize=7)
        else:
            ax.set_yticklabels(labels, fontsize=7)
        ax.grid(axis="x", color="#D9D2C5", alpha=0.35, linewidth=0.8)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    axes[-1][0].set_xlabel("Time (s)", fontsize=11, color="#2B2721")
    fig.suptitle(csv_path.stem.replace("_", " "), x=0.06, y=0.985, ha="left", fontsize=17, fontweight="bold", color="#1F1D1A")
    fig.text(
        0.06,
        0.955,
        f"Raster plot by well and electrode  |  spikes {total_spikes:,}  |  active channels {total_channels}  |  duration {duration:.2f} s",
        fontsize=10,
        color="#5B5449",
    )
    fig.tight_layout(rect=(0.04, 0.05, 0.995, 0.93))

    output_png.parent.mkdir(parents=True, exist_ok=True)
    save_figure(fig, output_png, dpi=dpi, bbox_inches="tight", facecolor=fig.get_facecolor())
    plt.close(fig)

    return {
        "wells": len(wells),
        "active_channels": total_channels,
        "spikes": total_spikes,
        "duration_s": f"{duration:.6f}",
    }


def main() -> None:
    args = parse_args()
    input_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    setup_fonts(args.font_dir)

    inputs = find_inputs(input_dir, args.pattern, args.recursive)
    if not inputs:
        raise FileNotFoundError(f"No files found for pattern '{args.pattern}' in {input_dir}")

    manifest_rows: List[dict[str, object]] = []
    for csv_path in inputs:
        prefix = sanitize_prefix(csv_path)
        output_png = output_dir / f"{prefix}_raster_plot.png"
        grouped, skipped = load_spikes(csv_path)
        stats = render_raster(grouped, csv_path, output_png, args.dpi, args.max_point_size, args.alpha)
        manifest_rows.append(
            {
                "input_csv": str(csv_path),
                "output_png": str(output_png),
                "wells": stats["wells"],
                "active_channels": stats["active_channels"],
                "spikes": stats["spikes"],
                "duration_s": stats["duration_s"],
                "rows_skipped": skipped,
            }
        )
        print(f"Wrote: {output_png}")

    manifest_path = output_dir / "raster_manifest.csv"
    with manifest_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["input_csv", "output_png", "wells", "active_channels", "spikes", "duration_s", "rows_skipped"],
        )
        writer.writeheader()
        writer.writerows(manifest_rows)
    print(f"Wrote: {manifest_path}")


if __name__ == "__main__":
    main()
