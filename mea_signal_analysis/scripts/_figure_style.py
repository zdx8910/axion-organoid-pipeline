#!/usr/bin/env python3
"""Shared publication figure styling helpers."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.text as mtext


PHASE_COLORS = {
    "Growth": "#cfe3f3",
    "Pruning": "#f6e2c4",
    "Plateau": "#d6ecd2",
}


def apply_pub_style() -> None:
    """Apply compact journal-style Matplotlib defaults."""
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 7,
            "axes.titlesize": 8,
            "axes.labelsize": 7.5,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 0.8,
            "legend.frameon": False,
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
        }
    )


def save_publication(fig, output_dir, stem, dpi=600):
    """Save PNG, SVG, and PDF publication exports and return their paths."""
    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)

    paths = [
        output_path / f"{stem}.png",
        output_path / f"{stem}.svg",
        output_path / f"{stem}.pdf",
    ]
    for path in paths:
        save_kwargs = {"bbox_inches": "tight", "facecolor": "white"}
        if path.suffix == ".png":
            save_kwargs["dpi"] = dpi
        fig.savefig(path, **save_kwargs)
        print(path)
    return paths


def save_figure(fig, path, **save_kwargs):
    """Drop-in replacement for ``fig.savefig`` with optional vector siblings.

    Saves ``path`` exactly as requested (byte-identical behaviour when the
    environment variable MEA_FIG_FORMATS is unset). When ``path`` ends in
    .png and MEA_FIG_FORMATS (comma-separated, e.g. "png,svg,pdf") names
    additional formats, vector siblings are written next to the PNG with the
    same save kwargs minus ``dpi``. Non-PNG targets are never expanded, so
    scripts that already save an explicit SVG are unaffected.
    """
    import os

    p = Path(path)
    fig.savefig(p, **save_kwargs)
    written = [p]
    if p.suffix.lower() != ".png":
        return written
    formats = [f.strip().lower() for f in os.environ.get("MEA_FIG_FORMATS", "png").split(",")]
    for fmt in formats:
        if fmt in ("", "png"):
            continue
        vector_kwargs = {k: v for k, v in save_kwargs.items() if k != "dpi"}
        sibling = p.with_suffix("." + fmt)
        fig.savefig(sibling, **vector_kwargs)
        written.append(sibling)
    return written


def report_text_overlaps(fig, shrink=0.10, verbose=True):
    """Smoke alarm for colliding text labels (not a full layout guarantee).
    Call at final size/DPI just before saving. Returns list of (str, str)."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    inv = fig.transFigure.inverted()
    items = []
    for t in fig.findobj(mtext.Text):
        if not t.get_visible() or not t.get_text().strip():
            continue
        if t.get_alpha() == 0:  # skip intentionally invisible text
            continue
        try:
            bb = t.get_window_extent(r)
        except Exception:
            continue
        if bb.width > 0 and bb.height > 0:
            cx, cy = inv.transform(((bb.x0 + bb.x1) / 2, (bb.y0 + bb.y1) / 2))
            items.append((t, bb.expanded(1 - shrink, 1 - shrink), (cx, cy)))
    pairs = [
        (i, j)
        for i in range(len(items))
        for j in range(i + 1, len(items))
        if items[i][1].overlaps(items[j][1])
    ]
    if verbose:
        print(f"[overlap] {len(pairs)} pair(s):" if pairs else "[overlap] none clear")
        for i, j in pairs:
            ta, _, pa = items[i]
            tb, _, pb = items[j]
            print(
                f"   {ta.get_text()!r} @({pa[0]:.2f},{pa[1]:.2f})  <->  "
                f"{tb.get_text()!r} @({pb[0]:.2f},{pb[1]:.2f})"
            )
    return [(items[i][0].get_text(), items[j][0].get_text()) for i, j in pairs]


def load_phases(phases_json_path):
    """Load maturation phases as (name, start_div, end_div, color) tuples."""
    if phases_json_path is None:
        return [], None

    path = Path(phases_json_path)
    if not path.exists():
        return [], None

    with path.open("r", encoding="utf-8") as handle:
        summary = json.load(handle)

    phases = []
    for name, values in summary.get("phases", {}).items():
        phases.append(
            (
                name,
                values.get("start_div"),
                values.get("end_div"),
                PHASE_COLORS.get(name, "#e6e6e6"),
            )
        )
    return phases, summary.get("peak_div")


def shade_phases(ax, phases) -> None:
    """Draw developmental phase background bands on an axis."""
    for _, start_div, end_div, color in phases:
        if start_div is None or end_div is None:
            continue
        ax.axvspan(start_div, end_div, color=color, alpha=0.55, zorder=0)
