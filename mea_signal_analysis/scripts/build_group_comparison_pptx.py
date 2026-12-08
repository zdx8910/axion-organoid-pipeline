#!/usr/bin/env python3
"""Build a PowerPoint report for MEA post-stimulation group comparison."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
from typing import Dict, List

from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN
from pptx.util import Inches, Pt


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Create PPTX report from group comparison outputs")
    parser.add_argument("--group-dir", required=True, help="Path to group_comparison directory")
    parser.add_argument("--plots-dir", required=True, help="Path to plots directory")
    parser.add_argument("--output-pptx", required=True, help="Output .pptx path")
    parser.add_argument("--title", default="MEA Group Comparison", help="Deck title")
    parser.add_argument("--subtitle", default="Canvas-styled report", help="Deck subtitle")
    parser.add_argument("--connectivity-dir", help="Optional dir containing C3 connectivity plots")
    return parser.parse_args()


BG = RGBColor(244, 241, 234)
PANEL = RGBColor(252, 249, 242)
TEXT = RGBColor(31, 29, 26)
MUTED = RGBColor(96, 92, 84)
ACCENT = RGBColor(198, 106, 43)


def set_bg(slide) -> None:
    fill = slide.background.fill
    fill.solid()
    fill.fore_color.rgb = BG


def add_title(slide, text: str, left=0.6, top=0.35, width=12.0, height=0.7) -> None:
    box = slide.shapes.add_textbox(Inches(left), Inches(top), Inches(width), Inches(height))
    tf = box.text_frame
    tf.clear()
    p = tf.paragraphs[0]
    p.text = text
    p.font.name = "Aptos Display"
    p.font.size = Pt(34)
    p.font.bold = True
    p.font.color.rgb = TEXT


def add_subtitle(slide, text: str, left=0.62, top=1.05, width=11.5, height=0.5) -> None:
    box = slide.shapes.add_textbox(Inches(left), Inches(top), Inches(width), Inches(height))
    p = box.text_frame.paragraphs[0]
    p.text = text
    p.font.name = "Aptos"
    p.font.size = Pt(15)
    p.font.color.rgb = MUTED


def add_kv(slide, label: str, value: str, x: float, y: float) -> None:
    box = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(2.4), Inches(0.95))
    tf = box.text_frame
    tf.clear()
    p1 = tf.paragraphs[0]
    p1.text = label
    p1.font.name = "Aptos"
    p1.font.size = Pt(14)
    p1.font.color.rgb = MUTED
    p2 = tf.add_paragraph()
    p2.text = value
    p2.font.name = "Aptos Display"
    p2.font.size = Pt(26)
    p2.font.bold = True
    p2.font.color.rgb = TEXT


def read_first_row(path: Path) -> Dict[str, str]:
    if not path.exists():
        return {}
    with path.open("r", encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    return rows[0] if rows else {}


def read_rows(path: Path) -> List[Dict[str, str]]:
    if not path.exists():
        return []
    with path.open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def add_image(slide, img: Path, left: float, top: float, width: float) -> None:
    if img.exists():
        slide.shapes.add_picture(str(img), Inches(left), Inches(top), width=Inches(width))


def add_caption(slide, text: str, left: float, top: float, width: float) -> None:
    b = slide.shapes.add_textbox(Inches(left), Inches(top), Inches(width), Inches(0.32))
    p = b.text_frame.paragraphs[0]
    p.text = text
    p.font.name = "Aptos"
    p.font.size = Pt(11)
    p.font.color.rgb = MUTED
    p.alignment = PP_ALIGN.LEFT


def main() -> None:
    args = parse_args()
    group_dir = Path(args.group_dir)
    plots_dir = Path(args.plots_dir)
    out = Path(args.output_pptx)
    out.parent.mkdir(parents=True, exist_ok=True)

    compare_csv = group_dir / "group_well_comparison.csv"
    stats_csv = group_dir / "group_well_summary_stats.csv"
    outliers_csv = plots_dir / "c3_post_stim_outlier_datasets.csv"

    compare_rows = read_rows(compare_csv)
    stats_rows = read_rows(stats_csv)
    outlier_rows = read_rows(outliers_csv)

    metric_map = {r.get("metric", ""): r for r in stats_rows}
    n_datasets = len(compare_rows)
    rate_mean = metric_map.get("well_firing_rate_hz", {}).get("mean", "-")
    rate_med = metric_map.get("well_firing_rate_hz", {}).get("median", "-")
    chan_mean = metric_map.get("active_channels", {}).get("mean", "-")
    outlier_n = len(outlier_rows)

    prs = Presentation()
    prs.slide_width = Inches(13.33)
    prs.slide_height = Inches(7.5)

    # Slide 1: title
    s = prs.slides.add_slide(prs.slide_layouts[6])
    set_bg(s)
    add_title(s, args.title)
    add_subtitle(s, args.subtitle)
    bar = s.shapes.add_shape(1, Inches(0.62), Inches(1.45), Inches(1.8), Inches(0.07))
    bar.fill.solid()
    bar.fill.fore_color.rgb = ACCENT
    bar.line.fill.background()
    add_kv(s, "Datasets", str(n_datasets), 0.62, 2.05)
    add_kv(s, "Mean Well Rate (Hz)", str(rate_mean), 3.35, 2.05)
    add_kv(s, "Median Well Rate (Hz)", str(rate_med), 6.2, 2.05)
    add_kv(s, "Mean Active Channels", str(chan_mean), 9.0, 2.05)
    add_kv(s, "Outliers (z>=3)", str(outlier_n), 11.35, 2.05)

    # Slide 2: trend overview
    s = prs.slides.add_slide(prs.slide_layouts[6])
    set_bg(s)
    add_title(s, "Temporal Trends")
    add_subtitle(s, "Per-dataset trajectory over post-stimulation recordings")
    add_image(s, plots_dir / "c3_post_stim_trend_well_firing_rate.png", 0.62, 1.55, 6.2)
    add_image(s, plots_dir / "c3_post_stim_trend_active_channels.png", 6.95, 1.55, 6.2)
    add_caption(s, "Well firing rate trend", 0.64, 6.95, 6.2)
    add_caption(s, "Active channel trend", 6.97, 6.95, 6.2)

    # Slide 3: distributions and scatter
    s = prs.slides.add_slide(prs.slide_layouts[6])
    set_bg(s)
    add_title(s, "Distribution & Structure")
    add_subtitle(s, "Population spread and channel-rate relationship")
    add_image(s, plots_dir / "c3_post_stim_distribution_well_firing_rate.png", 0.62, 1.55, 4.15)
    add_image(s, plots_dir / "c3_post_stim_distribution_active_channels.png", 4.9, 1.55, 4.15)
    add_image(s, plots_dir / "c3_post_stim_scatter_channels_vs_rate.png", 9.18, 1.55, 3.9)

    # Slide 4: connectivity condition comparison
    s = prs.slides.add_slide(prs.slide_layouts[6])
    set_bg(s)
    add_title(s, "C3 Connectivity Comparison (50 ms)")
    add_subtitle(s, "Full 1h connectivity graphs by condition")
    conn_dir = Path(args.connectivity_dir) if args.connectivity_dir else plots_dir
    add_image(s, conn_dir / "C3_baseline_1h_50ms_connectivity_4class.png", 0.48, 1.45, 4.2)
    add_image(s, conn_dir / "C3_during_stimulation_1h_50ms_connectivity_4class.png", 4.58, 1.45, 4.2)
    add_image(s, conn_dir / "C3_post_stimulation_1h_50ms_connectivity_4class.png", 8.68, 1.45, 4.2)
    add_caption(s, "Baseline", 1.95, 6.95, 1.2)
    add_caption(s, "During stimulation", 5.75, 6.95, 2.0)
    add_caption(s, "Post stimulation", 9.95, 6.95, 1.9)

    prs.save(str(out))
    print(f"Wrote: {out}")


if __name__ == "__main__":
    main()
