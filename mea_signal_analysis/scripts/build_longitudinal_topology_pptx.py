#!/usr/bin/env python3
"""Build a short PowerPoint summary for longitudinal MEA topology plots."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_AUTO_SHAPE_TYPE
from pptx.enum.text import PP_ALIGN
from pptx.util import Inches, Pt


BG = RGBColor(246, 243, 238)
PANEL = RGBColor(255, 252, 247)
TEXT = RGBColor(28, 28, 30)
MUTED = RGBColor(95, 95, 102)
ACCENT = RGBColor(186, 104, 62)
ACCENT_2 = RGBColor(46, 125, 138)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Create PPTX summary for longitudinal topology plots")
    parser.add_argument("--input-csv", required=True, help="Longitudinal topology CSV")
    parser.add_argument("--plots-dir", required=True, help="Directory containing trajectory/heatmap plots")
    parser.add_argument("--output-pptx", required=True, help="Output PPTX path")
    parser.add_argument("--title", default="MEA Longitudinal Connectivity Summary")
    return parser.parse_args()


def set_bg(slide) -> None:
    fill = slide.background.fill
    fill.solid()
    fill.fore_color.rgb = BG


def add_title(slide, text: str, subtitle: str) -> None:
    box = slide.shapes.add_textbox(Inches(0.55), Inches(0.35), Inches(12.1), Inches(0.8))
    p = box.text_frame.paragraphs[0]
    p.text = text
    p.font.name = "Aptos Display"
    p.font.size = Pt(28)
    p.font.bold = True
    p.font.color.rgb = TEXT

    sub = slide.shapes.add_textbox(Inches(0.58), Inches(0.95), Inches(11.5), Inches(0.4))
    p2 = sub.text_frame.paragraphs[0]
    p2.text = subtitle
    p2.font.name = "Aptos"
    p2.font.size = Pt(13)
    p2.font.color.rgb = MUTED

    bar = slide.shapes.add_shape(MSO_AUTO_SHAPE_TYPE.RECTANGLE, Inches(0.58), Inches(1.28), Inches(1.9), Inches(0.06))
    bar.fill.solid()
    bar.fill.fore_color.rgb = ACCENT
    bar.line.fill.background()


def add_panel(slide, left: float, top: float, width: float, height: float):
    shape = slide.shapes.add_shape(
        MSO_AUTO_SHAPE_TYPE.ROUNDED_RECTANGLE,
        Inches(left),
        Inches(top),
        Inches(width),
        Inches(height),
    )
    shape.fill.solid()
    shape.fill.fore_color.rgb = PANEL
    shape.line.color.rgb = RGBColor(225, 219, 212)
    shape.line.width = Pt(1)
    return shape


def add_picture(slide, path: Path, left: float, top: float, width: float, height: float | None = None) -> None:
    if not path.exists():
        return
    if height is None:
        slide.shapes.add_picture(str(path), Inches(left), Inches(top), width=Inches(width))
    else:
        slide.shapes.add_picture(str(path), Inches(left), Inches(top), width=Inches(width), height=Inches(height))


def add_bullets(slide, title: str, bullets: list[str], left: float, top: float, width: float, height: float) -> None:
    box = slide.shapes.add_textbox(Inches(left), Inches(top), Inches(width), Inches(height))
    tf = box.text_frame
    tf.word_wrap = True
    p = tf.paragraphs[0]
    p.text = title
    p.font.name = "Aptos Display"
    p.font.size = Pt(18)
    p.font.bold = True
    p.font.color.rgb = TEXT
    for bullet in bullets:
        bp = tf.add_paragraph()
        bp.text = bullet
        bp.level = 0
        bp.font.name = "Aptos"
        bp.font.size = Pt(13)
        bp.font.color.rgb = TEXT
        bp.space_before = Pt(2)
        bp.space_after = Pt(2)


def add_metric_card(slide, label: str, value: str, note: str, left: float, top: float, width: float) -> None:
    add_panel(slide, left, top, width, 1.0)
    box = slide.shapes.add_textbox(Inches(left + 0.12), Inches(top + 0.08), Inches(width - 0.24), Inches(0.82))
    tf = box.text_frame
    p1 = tf.paragraphs[0]
    p1.text = label
    p1.font.name = "Aptos"
    p1.font.size = Pt(11)
    p1.font.color.rgb = MUTED
    p2 = tf.add_paragraph()
    p2.text = value
    p2.font.name = "Aptos Display"
    p2.font.size = Pt(22)
    p2.font.bold = True
    p2.font.color.rgb = ACCENT_2
    p3 = tf.add_paragraph()
    p3.text = note
    p3.font.name = "Aptos"
    p3.font.size = Pt(10)
    p3.font.color.rgb = MUTED


def metric_summary(df: pd.DataFrame, method: str) -> dict[str, str]:
    sub = df[df["method"] == method].copy()
    by_div = (
        sub.groupby("div_numeric", as_index=False)
        .agg(
            mean_density=("density", "mean"),
            mean_strength=("mean_strength", "mean"),
            mean_lcf=("largest_component_fraction", "mean"),
        )
        .sort_values("div_numeric")
    )
    if by_div.empty:
        return {
            "peak_div": "-",
            "peak_density": "-",
            "peak_strength_div": "-",
            "peak_strength": "-",
            "final_lcf": "-",
        }
    peak_density_row = by_div.loc[by_div["mean_density"].idxmax()]
    peak_strength_row = by_div.loc[by_div["mean_strength"].idxmax()]
    final_row = by_div.iloc[-1]
    return {
        "peak_div": f"DIV{int(peak_density_row['div_numeric'])}",
        "peak_density": f"{peak_density_row['mean_density']:.2f}",
        "peak_strength_div": f"DIV{int(peak_strength_row['div_numeric'])}",
        "peak_strength": f"{peak_strength_row['mean_strength']:.2f}",
        "final_lcf": f"{final_row['mean_lcf']:.2f}",
    }


def build_deck(args: argparse.Namespace) -> Path:
    input_csv = Path(args.input_csv).resolve()
    plots_dir = Path(args.plots_dir).resolve()
    output_pptx = Path(args.output_pptx).resolve()
    output_pptx.parent.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(input_csv)
    coincidence = metric_summary(df, "coincidence")
    crosscorr = metric_summary(df, "cross_correlation")

    prs = Presentation()
    prs.slide_width = Inches(13.33)
    prs.slide_height = Inches(7.5)

    # Slide 1
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    set_bg(slide)
    add_title(
        slide,
        args.title,
        "How to read the topology trajectories and what this dataset shows from DIV30 to DIV163",
    )
    add_panel(slide, 0.45, 1.5, 7.25, 5.45)
    add_picture(slide, plots_dir / "spike_lists3_coincidence_topology_trajectories.png", 0.62, 1.68, 6.9)
    add_bullets(
        slide,
        "How To Read The Plot",
        [
            "Each colored line is one well tracked across DIV.",
            "Rows show density, mean strength, clustering, largest connected component, and path length.",
            "Rising density and mean strength indicate maturation and stronger within-well synchrony.",
            "Largest component fraction near 1.0 means most active electrodes have joined one connected network.",
        ],
        7.95,
        1.7,
        4.8,
        2.6,
    )
    add_bullets(
        slide,
        "Main Takeaway",
        [
            "The cultures mature rapidly from about DIV51 to DIV93.",
            "Connectivity peaks around DIV72 to DIV93, then softens while staying structurally connected.",
            "B1 is the strongest well overall, with A3 also showing robust maturation.",
            "B3 remains comparatively sparse and fragmented throughout the series.",
        ],
        7.95,
        4.25,
        4.8,
        2.2,
    )

    # Slide 2
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    set_bg(slide)
    add_title(
        slide,
        "Heatmap And Summary",
        "Population-level view across wells plus the key longitudinal milestones for both connectivity methods",
    )
    add_panel(slide, 0.45, 1.48, 6.4, 4.85)
    add_picture(slide, plots_dir / "spike_lists3_coincidence_topology_heatmaps.png", 0.62, 1.66, 6.1)
    add_metric_card(slide, "Coincidence Peak Density", f"{coincidence['peak_density']} at {coincidence['peak_div']}", "Broadest network fill-in", 7.1, 1.75, 2.7)
    add_metric_card(slide, "Coincidence Peak Strength", f"{coincidence['peak_strength']} at {coincidence['peak_strength_div']}", "Strongest weighted synchrony", 10.0, 1.75, 2.7)
    add_metric_card(slide, "Cross-Corr Peak Density", f"{crosscorr['peak_density']} at {crosscorr['peak_div']}", "Stricter bin-based synchrony", 7.1, 2.95, 2.7)
    add_metric_card(slide, "Cross-Corr Peak Strength", f"{crosscorr['peak_strength']} at {crosscorr['peak_strength_div']}", "Peak zero-lag correlation", 10.0, 2.95, 2.7)
    add_metric_card(slide, "Final Largest Component", f"{coincidence['final_lcf']} coincidence", "Late cultures remain connected", 7.1, 4.15, 5.6)
    add_bullets(
        slide,
        "Interpretation",
        [
            "Heatmaps make the maturation window easy to spot: brighter values cluster in the middle-to-late DIVs.",
            "Coincidence is denser because it tolerates a lag window; cross-correlation is sparser and more conservative.",
            "Later DIVs keep high largest-component fractions even when mean strength falls, which suggests maintained architecture with reduced synchrony.",
        ],
        7.1,
        5.35,
        5.6,
        1.2,
    )

    prs.save(str(output_pptx))
    return output_pptx


def main() -> None:
    args = parse_args()
    out = build_deck(args)
    print(f"Wrote: {out}")


if __name__ == "__main__":
    main()
