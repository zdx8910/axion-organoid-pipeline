#!/usr/bin/env python3
"""Create zero-dependency SVG plots from aggregated Axion summary tables."""

from __future__ import annotations

import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path
from statistics import median
from typing import Dict, List, Optional, Tuple


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Plot aggregated Axion summaries to SVG")
    parser.add_argument("--well-summary", required=True, help="Path to combined well summary CSV")
    parser.add_argument("--channel-summary", help="Path to combined channel summary CSV (optional)")
    parser.add_argument("--output-dir", required=True, help="Directory for plot outputs")
    parser.add_argument("--prefix", default="plots", help="Output file prefix")
    parser.add_argument("--top-n-electrodes", type=int, default=20, help="Number of electrodes in top-electrode plot")
    return parser.parse_args()


def load_csv(path: Path) -> List[Dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def try_float(value: str) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return 0.0


def normalize_condition(value: str) -> str:
    text = (value or "").strip().lower()
    if text in {"stim", "stimulation", "during", "during_stimulation"}:
        return "stimulation"
    if text in {"post", "post_stimulation"}:
        return "post"
    if text in {"base", "baseline"}:
        return "baseline"
    return text or "unknown"


def parse_well_id(well: str) -> Optional[Tuple[str, int]]:
    if not well:
        return None
    row = well[0].upper()
    col_str = well[1:]
    if not row.isalpha() or not col_str.isdigit():
        return None
    return row, int(col_str)


def clamp(value: float, lo: float, hi: float) -> float:
    return max(lo, min(hi, value))


def color_for_rate(rate: float, low: float, high: float) -> str:
    if high <= low:
        norm = 0.0
    else:
        norm = clamp((rate - low) / (high - low), 0.0, 1.0)
    # Blue -> yellow -> red
    if norm < 0.5:
        t = norm / 0.5
        r = int(30 + t * (245 - 30))
        g = int(80 + t * (225 - 80))
        b = int(210 + t * (90 - 210))
    else:
        t = (norm - 0.5) / 0.5
        r = int(245 + t * (200 - 245))
        g = int(225 + t * (40 - 225))
        b = int(90 + t * (40 - 90))
    return f"rgb({r},{g},{b})"


def svg_header(width: int, height: int) -> str:
    return f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">'


def make_condition_heatmap(rows: List[Dict[str, str]], out_path: Path) -> None:
    filtered = [r for r in rows if (r.get("well") or "").strip() != ""]
    if not filtered:
        out_path.write_text(svg_header(900, 120) + '<text x="20" y="40">No well rows found.</text></svg>', encoding="utf-8")
        return

    for r in filtered:
        r["_cond"] = normalize_condition(r.get("condition", ""))
        r["_rate"] = try_float(r.get("well_firing_rate_hz", ""))
        r["_qc_review"] = (r.get("qc_status", "") or "").upper() == "REVIEW"

    conditions = [c for c in ["baseline", "stimulation", "post"] if any(r["_cond"] == c for r in filtered)]
    if not conditions:
        conditions = sorted(set(r["_cond"] for r in filtered))

    wells = sorted({r.get("well", "") for r in filtered})
    parsed = [parse_well_id(w) for w in wells]
    parsed = [p for p in parsed if p is not None]
    row_labels = sorted({p[0] for p in parsed})
    col_labels = sorted({p[1] for p in parsed})
    if not row_labels or not col_labels:
        out_path.write_text(svg_header(900, 120) + '<text x="20" y="40">Well labels are not parseable.</text></svg>', encoding="utf-8")
        return

    panel_w = 320
    panel_h = 260
    gap = 24
    width = 40 + len(conditions) * (panel_w + gap)
    height = 360
    parts = [svg_header(width, height), '<rect width="100%" height="100%" fill="white"/>']
    parts.append('<text x="20" y="26" font-size="18" font-family="Arial" font-weight="bold">Well Firing Rate Heatmaps by Condition</text>')

    all_rates = [r["_rate"] for r in filtered]
    low, high = min(all_rates), max(all_rates)

    for i, cond in enumerate(conditions):
        x0 = 20 + i * (panel_w + gap)
        y0 = 48
        parts.append(f'<text x="{x0}" y="{y0}" font-size="14" font-family="Arial" font-weight="bold">{cond.title()}</text>')

        grid_x = x0 + 34
        grid_y = y0 + 20
        cell_w = (panel_w - 70) / max(1, len(col_labels))
        cell_h = (panel_h - 50) / max(1, len(row_labels))

        for ci, col in enumerate(col_labels):
            cx = grid_x + ci * cell_w + cell_w * 0.5
            parts.append(f'<text x="{cx:.2f}" y="{grid_y - 6:.2f}" font-size="10" text-anchor="middle" font-family="Arial">{col}</text>')
        for ri, row in enumerate(row_labels):
            cy = grid_y + ri * cell_h + cell_h * 0.62
            parts.append(f'<text x="{grid_x - 10:.2f}" y="{cy:.2f}" font-size="10" text-anchor="end" font-family="Arial">{row}</text>')

        data = {(r.get("well", ""), r["_cond"]): r for r in filtered}
        for ri, row in enumerate(row_labels):
            for ci, col in enumerate(col_labels):
                well = f"{row}{col}"
                x = grid_x + ci * cell_w
                y = grid_y + ri * cell_h
                rec = data.get((well, cond))
                if rec is None:
                    fill = "rgb(240,240,240)"
                    stroke = "#cccccc"
                else:
                    fill = color_for_rate(rec["_rate"], low, high)
                    stroke = "#c62828" if rec["_qc_review"] else "#666666"
                parts.append(
                    f'<rect x="{x:.2f}" y="{y:.2f}" width="{cell_w-1:.2f}" height="{cell_h-1:.2f}" '
                    f'fill="{fill}" stroke="{stroke}" stroke-width="1"/>'
                )

    lx, ly, lw, lh = 60, 320, 220, 16
    parts.append(f'<text x="{lx}" y="{ly-8}" font-size="11" font-family="Arial">Rate scale (Hz): {low:.3f} to {high:.3f}</text>')
    for i in range(lw):
        t = i / max(1, lw - 1)
        rate = low + t * (high - low)
        col = color_for_rate(rate, low, high)
        parts.append(f'<line x1="{lx+i}" y1="{ly}" x2="{lx+i}" y2="{ly+lh}" stroke="{col}" stroke-width="1"/>')
    parts.append('<text x="320" y="332" font-size="11" font-family="Arial">Red border = QC REVIEW</text>')

    parts.append("</svg>")
    out_path.write_text("\n".join(parts), encoding="utf-8")


def make_condition_distribution(rows: List[Dict[str, str]], out_path: Path) -> None:
    pts: Dict[str, List[float]] = defaultdict(list)
    for r in rows:
        cond = normalize_condition(r.get("condition", ""))
        rate = try_float(r.get("well_firing_rate_hz", ""))
        if rate > 0:
            pts[cond].append(rate)

    order = [c for c in ["baseline", "stimulation", "post"] if c in pts]
    for c in sorted(pts):
        if c not in order:
            order.append(c)
    if not order:
        out_path.write_text(svg_header(800, 120) + '<text x="20" y="40">No positive-rate rows found.</text></svg>', encoding="utf-8")
        return

    width, height = 880, 460
    margin = {"l": 70, "r": 30, "t": 50, "b": 80}
    plot_w = width - margin["l"] - margin["r"]
    plot_h = height - margin["t"] - margin["b"]
    max_rate = max(max(v) for v in pts.values())

    def y_of(v: float) -> float:
        if max_rate <= 0:
            return margin["t"] + plot_h
        return margin["t"] + plot_h - (v / max_rate) * plot_h

    parts = [svg_header(width, height), '<rect width="100%" height="100%" fill="white"/>']
    parts.append('<text x="20" y="26" font-size="18" font-family="Arial" font-weight="bold">Well Firing Rate Distribution by Condition</text>')
    parts.append(f'<line x1="{margin["l"]}" y1="{margin["t"]}" x2="{margin["l"]}" y2="{margin["t"]+plot_h}" stroke="#333"/>')
    parts.append(f'<line x1="{margin["l"]}" y1="{margin["t"]+plot_h}" x2="{margin["l"]+plot_w}" y2="{margin["t"]+plot_h}" stroke="#333"/>')
    for tick in range(6):
        v = max_rate * tick / 5.0
        y = y_of(v)
        parts.append(f'<line x1="{margin["l"]-5}" y1="{y:.2f}" x2="{margin["l"]+plot_w}" y2="{y:.2f}" stroke="#efefef"/>')
        parts.append(f'<text x="{margin["l"]-8}" y="{y+4:.2f}" font-size="10" text-anchor="end" font-family="Arial">{v:.2f}</text>')

    band = plot_w / max(1, len(order))
    for i, cond in enumerate(order):
        vals = sorted(pts[cond])
        if not vals:
            continue
        x_center = margin["l"] + i * band + band * 0.5
        q2 = median(vals)
        lower = vals[: len(vals) // 2]
        upper = vals[(len(vals) + 1) // 2 :]
        q1 = median(lower) if lower else q2
        q3 = median(upper) if upper else q2
        ymin, ymax = vals[0], vals[-1]

        box_w = min(90, band * 0.45)
        x1 = x_center - box_w / 2
        y1 = y_of(q3)
        y2 = y_of(q1)
        parts.append(f'<line x1="{x_center:.2f}" y1="{y_of(ymax):.2f}" x2="{x_center:.2f}" y2="{y1:.2f}" stroke="#555"/>')
        parts.append(f'<line x1="{x_center:.2f}" y1="{y2:.2f}" x2="{x_center:.2f}" y2="{y_of(ymin):.2f}" stroke="#555"/>')
        parts.append(f'<rect x="{x1:.2f}" y="{y1:.2f}" width="{box_w:.2f}" height="{max(1,y2-y1):.2f}" fill="#cfe8ff" stroke="#375a7f"/>')
        parts.append(f'<line x1="{x1:.2f}" y1="{y_of(q2):.2f}" x2="{x1+box_w:.2f}" y2="{y_of(q2):.2f}" stroke="#0d2f4a" stroke-width="2"/>')
        for j, v in enumerate(vals):
            jitter = ((j % 7) - 3) * 2.0
            px = x_center + jitter
            py = y_of(v)
            parts.append(f'<circle cx="{px:.2f}" cy="{py:.2f}" r="2.0" fill="#1f77b4" fill-opacity="0.55"/>')
        parts.append(f'<text x="{x_center:.2f}" y="{margin["t"]+plot_h+18}" font-size="11" text-anchor="middle" font-family="Arial">{cond}</text>')
        parts.append(f'<text x="{x_center:.2f}" y="{margin["t"]+plot_h+34}" font-size="10" text-anchor="middle" fill="#666" font-family="Arial">n={len(vals)}</text>')

    parts.append('<text x="20" y="448" font-size="11" font-family="Arial">Y-axis: well_firing_rate_hz</text>')
    parts.append("</svg>")
    out_path.write_text("\n".join(parts), encoding="utf-8")


def make_top_electrodes(rows: List[Dict[str, str]], out_path: Path, top_n: int) -> None:
    if not rows:
        out_path.write_text(svg_header(800, 120) + '<text x="20" y="40">No channel summary rows provided.</text></svg>', encoding="utf-8")
        return

    scored = []
    for r in rows:
        cond = normalize_condition(r.get("condition", ""))
        elec = (r.get("electrode") or "").strip()
        well = (r.get("well") or "").strip()
        rate = try_float(r.get("firing_rate_hz", ""))
        if not elec:
            continue
        scored.append((rate, cond, well, elec))
    scored.sort(reverse=True)
    top = scored[: max(1, top_n)]
    if not top:
        out_path.write_text(svg_header(800, 120) + '<text x="20" y="40">No valid electrode rows found.</text></svg>', encoding="utf-8")
        return

    width = 1040
    row_h = 22
    height = 80 + row_h * len(top)
    parts = [svg_header(width, height), '<rect width="100%" height="100%" fill="white"/>']
    parts.append('<text x="20" y="26" font-size="18" font-family="Arial" font-weight="bold">Top Electrodes by Firing Rate</text>')
    parts.append('<text x="20" y="44" font-size="11" fill="#666" font-family="Arial">From combined channel summary</text>')
    max_rate = max(t[0] for t in top)

    x_bar = 280
    bar_max = 720
    for i, (rate, cond, well, elec) in enumerate(top):
        y = 66 + i * row_h
        w = 0 if max_rate <= 0 else (rate / max_rate) * bar_max
        color = {"baseline": "#4c78a8", "stimulation": "#f58518", "post": "#54a24b"}.get(cond, "#888")
        label = f"{well}/{elec}" if well else elec
        parts.append(f'<text x="20" y="{y+12}" font-size="11" font-family="Arial">{i+1:02d}. {label} ({cond})</text>')
        parts.append(f'<rect x="{x_bar}" y="{y}" width="{w:.2f}" height="14" fill="{color}" />')
        parts.append(f'<text x="{x_bar + w + 6:.2f}" y="{y+11}" font-size="10" font-family="Arial">{rate:.3f} Hz</text>')

    parts.append("</svg>")
    out_path.write_text("\n".join(parts), encoding="utf-8")


def main() -> None:
    args = parse_args()
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    well_rows = load_csv(Path(args.well_summary))
    heatmap_out = out_dir / f"{args.prefix}_condition_heatmaps.svg"
    dist_out = out_dir / f"{args.prefix}_condition_distribution.svg"
    make_condition_heatmap(well_rows, heatmap_out)
    make_condition_distribution(well_rows, dist_out)
    print(f"Wrote: {heatmap_out}")
    print(f"Wrote: {dist_out}")

    if args.channel_summary:
        channel_rows = load_csv(Path(args.channel_summary))
        top_elec_out = out_dir / f"{args.prefix}_top_electrodes.svg"
        make_top_electrodes(channel_rows, top_elec_out, args.top_n_electrodes)
        print(f"Wrote: {top_elec_out}")


if __name__ == "__main__":
    main()
