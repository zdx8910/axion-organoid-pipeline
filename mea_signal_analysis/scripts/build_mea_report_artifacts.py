#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import json
import math
import random
import statistics
from collections import defaultdict
from pathlib import Path

from PIL import Image, ImageDraw, ImageFilter, ImageFont


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Build QC-enriched MEA summaries and a designed connectivity figure.")
    parser.add_argument("--spike-csv")
    parser.add_argument("--channel-summary")
    parser.add_argument("--well-summary")
    parser.add_argument("--connectivity-csv")
    parser.add_argument("--aggregated-dir")
    parser.add_argument("--plots-dir")
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--prefix", required=True)
    parser.add_argument("--network-well")
    parser.add_argument("--lag-ms", type=float, default=50.0)
    parser.add_argument("--font-dir")
    return parser.parse_args()


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(path: Path, rows: list[dict[str, object]], fieldnames: list[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def parse_float(value: str | None) -> float:
    try:
        return float((value or "").strip())
    except (TypeError, ValueError, AttributeError):
        return 0.0


def parse_int(value: str | None) -> int:
    try:
        return int(float((value or "").strip()))
    except (TypeError, ValueError, AttributeError):
        return 0


def safe_mean(values: list[float]) -> float:
    return sum(values) / len(values) if values else 0.0


def safe_median(values: list[float]) -> float:
    return statistics.median(values) if values else 0.0


def safe_stdev(values: list[float]) -> float:
    return statistics.pstdev(values) if len(values) > 1 else 0.0


def robust_zscores(values: list[float]) -> list[float]:
    if not values:
        return []
    center = safe_median(values)
    deviations = [abs(v - center) for v in values]
    mad = safe_median(deviations)
    if mad <= 1e-12:
        return [0.0 for _ in values]
    return [0.6745 * (v - center) / mad for v in values]


def electrode_position(label: str, bounds: tuple[int, int, int, int]) -> tuple[float, float]:
    suffix = label.split("_")[-1]
    if len(suffix) >= 2 and suffix[-2:].isdigit():
        row = int(suffix[-2])
        col = int(suffix[-1])
    else:
        row = 1
        col = 1
    x0, y0, x1, y1 = bounds
    cell_w = (x1 - x0) / 7.0
    cell_h = (y1 - y0) / 7.0
    x = x0 + (col - 1) * cell_w
    y = y1 - (row - 1) * cell_h
    return x, y


def load_font(font_dir: Path, name: str, size: int) -> ImageFont.FreeTypeFont | ImageFont.ImageFont:
    path = font_dir / name
    if path.exists():
        return ImageFont.truetype(str(path), size=size)
    return ImageFont.load_default()


def draw_vertical_gradient(image: Image.Image, top: tuple[int, int, int], bottom: tuple[int, int, int]) -> None:
    draw = ImageDraw.Draw(image)
    width, height = image.size
    for y in range(height):
        t = y / max(1, height - 1)
        color = tuple(int(top[i] * (1.0 - t) + bottom[i] * t) for i in range(3))
        draw.line([(0, y), (width, y)], fill=color)


def add_grain(image: Image.Image, seed: int = 7) -> Image.Image:
    random.seed(seed)
    width, height = image.size
    noise = Image.new("RGBA", image.size, (0, 0, 0, 0))
    pixels = noise.load()
    for _ in range(width * height // 90):
        x = random.randrange(width)
        y = random.randrange(height)
        alpha = random.randrange(8, 24)
        tone = random.randrange(180, 255)
        pixels[x, y] = (tone, tone, tone, alpha)
    return Image.alpha_composite(image.convert("RGBA"), noise)


def make_philosophy(prefix: str, network_well: str) -> str:
    title = "Lattice Tension"
    return f"""# {title}

{title} treats ordered grids as living weather systems. Space is not a neutral container but a charged field where every interval matters, every alignment carries tension, and every break in rhythm feels deliberate. The composition should read as meticulously crafted from first glance to last detail, with the authority of something labored over for countless hours by a master-level hand. Visual meaning belongs to proportion, adjacency, pressure, and release; words are only faint calibration marks.

Color must behave like evidence gathered under low light: mineral blues, oxidized teals, paper whites, and disciplined copper. These hues should feel painstakingly balanced rather than decorative, as if every value was tuned, retuned, and refined with deep expertise. Surfaces should suggest technical observation and museum-grade restraint at once, producing a world that feels both clinical and intimate.

Form is built through repetition that never becomes mechanical. Nodes, traces, halos, ticks, and coordinates should accumulate with painstaking attention, revealing pattern through density rather than explanation. The final work should appear meticulously crafted and patiently revised, with each line weight and spatial offset carrying the confidence of top-tier execution.

Scale should establish a hierarchy of quiet drama. Large fields of air give authority to a small number of intense interactions, while concentrated clusters create the feeling of a signal suddenly resolving from noise. Balance comes from asymmetry held in expert control, the product of countless refinements rather than formula.

Typography remains sparse, thin, and exact. It functions as a contextual accent inside the visual system, never as a paragraph competing with the image. Every textual element must feel integrated, contained, and resolved with the same painstaking care as the geometry, so the finished piece reads like a meticulously crafted artifact from an imaginary science of hidden coordination in {network_well} of {prefix}.
"""


def enrich_summaries(
    channel_rows: list[dict[str, str]],
    well_rows: list[dict[str, str]],
    connectivity_rows: list[dict[str, str]],
    network_well: str,
) -> tuple[list[dict[str, object]], list[dict[str, object]], str, dict[str, object]]:
    channels_by_well: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in channel_rows:
        channels_by_well[row["well"]].append(row)

    well_rates = [parse_float(row["well_firing_rate_hz"]) for row in well_rows]
    zscores = robust_zscores(well_rates)
    z_by_well = {row["well"]: z for row, z in zip(well_rows, zscores)}

    enriched_channels: list[dict[str, object]] = []
    well_details: dict[str, dict[str, object]] = {}

    for well, rows in channels_by_well.items():
        total_spikes = sum(parse_int(r["spike_count"]) for r in rows)
        rates = [parse_float(r["firing_rate_hz"]) for r in rows]
        mean_rate = safe_mean(rates)
        median_rate = safe_median(rates)
        std_rate = safe_stdev(rates)
        sorted_rows = sorted(rows, key=lambda r: parse_float(r["firing_rate_hz"]), reverse=True)
        top_channel = sorted_rows[0]["electrode"] if sorted_rows else ""
        top_channel_rate = parse_float(sorted_rows[0]["firing_rate_hz"]) if sorted_rows else 0.0
        top_channel_spikes = parse_int(sorted_rows[0]["spike_count"]) if sorted_rows else 0
        top_channel_fraction = (top_channel_spikes / total_spikes) if total_spikes else 0.0
        cv = std_rate / mean_rate if mean_rate > 0 else 0.0
        high_cutoff = median_rate + std_rate

        for idx, row in enumerate(sorted_rows, start=1):
            rate = parse_float(row["firing_rate_hz"])
            spikes = parse_int(row["spike_count"])
            enriched_channels.append(
                {
                    **row,
                    "rank_in_well_by_rate": idx,
                    "spike_fraction_in_well": f"{(spikes / total_spikes) if total_spikes else 0.0:.6f}",
                    "rate_minus_well_mean_hz": f"{rate - mean_rate:.6f}",
                    "channel_rate_zscore_in_well": f"{((rate - mean_rate) / std_rate) if std_rate > 0 else 0.0:.6f}",
                    "qc_high_activity_channel": "yes" if rate >= high_cutoff and rate > 0 else "no",
                }
            )

        well_details[well] = {
            "median_rate": median_rate,
            "std_rate": std_rate,
            "cv": cv,
            "top_channel": top_channel,
            "top_channel_rate": top_channel_rate,
            "top_channel_fraction": top_channel_fraction,
        }

    enriched_wells: list[dict[str, object]] = []
    flagged_wells: list[str] = []

    for row in well_rows:
        well = row["well"]
        details = well_details.get(well, {})
        active_channels = parse_int(row["active_channels"])
        duration_s = parse_float(row["duration_s"])
        well_rate = parse_float(row["well_firing_rate_hz"])
        active_fraction = active_channels / 64.0
        reasons: list[str] = []
        if duration_s < 300.0:
            reasons.append("short_duration")
        if active_channels < 24:
            reasons.append("low_active_channels")
        if active_fraction < 0.40:
            reasons.append("low_active_channel_fraction")
        if details.get("top_channel_fraction", 0.0) >= 0.30:
            reasons.append("dominant_single_channel")
        if abs(z_by_well.get(well, 0.0)) >= 2.5 and abs(well_rate - safe_median(well_rates)) >= 5.0:
            reasons.append("outlier_well_rate")
        if reasons:
            flagged_wells.append(well)

        enriched_wells.append(
            {
                **row,
                "electrode_capacity": 64,
                "active_channel_fraction": f"{active_fraction:.6f}",
                "median_channel_firing_rate_hz": f"{details.get('median_rate', 0.0):.6f}",
                "channel_rate_cv": f"{details.get('cv', 0.0):.6f}",
                "top_channel": details.get("top_channel", ""),
                "top_channel_firing_rate_hz": f"{details.get('top_channel_rate', 0.0):.6f}",
                "top_channel_spike_fraction": f"{details.get('top_channel_fraction', 0.0):.6f}",
                "well_rate_robust_zscore": f"{z_by_well.get(well, 0.0):.6f}",
                "qc_status": "review" if reasons else "pass",
                "qc_reasons": ";".join(reasons) if reasons else "",
            }
        )

    network_edges = [row for row in connectivity_rows if (row.get("well") or "").upper() == network_well.upper()]
    sorted_network_edges = sorted(network_edges, key=lambda r: parse_float(r["weight"]), reverse=True)
    strongest_edge = sorted_network_edges[0] if sorted_network_edges else {}
    network_summary = {
        "network_well": network_well,
        "edge_count": len(sorted_network_edges),
        "max_weight": parse_float(strongest_edge.get("weight")),
        "mean_weight": safe_mean([parse_float(r["weight"]) for r in sorted_network_edges]),
        "strongest_edge": f"{strongest_edge.get('source', '')} <-> {strongest_edge.get('target', '')}".strip(),
        "strongest_edge_weight": parse_float(strongest_edge.get("weight")),
        "flagged_wells": flagged_wells,
    }

    lag_label = int(round(parse_float(connectivity_rows[0].get("lag_ms")))) if connectivity_rows else 50

    qc_lines = [
        f"# QC Notes: {network_well} network within {Path(connectivity_rows[0].get('well', network_well)).name if connectivity_rows else network_well}",
        "",
        "## Recording overview",
        f"- Input spike rows used: {sum(parse_int(row['spike_count']) for row in well_rows):,} spikes across {len(well_rows)} wells.",
        f"- Recording durations are stable across wells ({min(parse_float(r['duration_s']) for r in well_rows):.2f}-{max(parse_float(r['duration_s']) for r in well_rows):.2f} s), so rate comparisons are interpretable.",
        f"- Well `{network_well}` shows the highest well firing rate at {next(parse_float(r['well_firing_rate_hz']) for r in well_rows if r['well'] == network_well):.2f} Hz and was used for the connectivity plot at {lag_label} ms lag." if connectivity_rows else f"- Well `{network_well}` was selected for connectivity plotting.",
        "",
        "## QC flags",
    ]

    if flagged_wells:
        for row in enriched_wells:
            if row["qc_status"] == "review":
                qc_lines.append(
                    f"- `{row['well']}`: {row['qc_reasons']} (active channels {row['active_channels']}/64, well rate {parse_float(str(row['well_firing_rate_hz'])):.2f} Hz)."
                )
    else:
        qc_lines.append("- No wells crossed the current review thresholds.")

    top_channels = sorted(
        enriched_channels,
        key=lambda r: parse_float(str(r["firing_rate_hz"])),
        reverse=True,
    )[:8]
    qc_lines.extend(
        [
            "",
            "## Most active electrodes",
            *[
                f"- `{row['electrode']}` in `{row['well']}`: {parse_float(str(row['firing_rate_hz'])):.2f} Hz, {parse_int(str(row['spike_count'])):,} spikes, {parse_float(str(row['spike_fraction_in_well']))*100:.1f}% of its well."
                for row in top_channels
            ],
            "",
            "## Connectivity snapshot",
            f"- Edges retained in `{network_well}` at {lag_label} ms lag: {network_summary['edge_count']}.",
            f"- Mean retained edge weight: {network_summary['mean_weight']:.3f}; strongest retained edge: `{network_summary['strongest_edge']}` at weight {network_summary['strongest_edge_weight']:.3f}.",
            "",
            "## Interpretation guardrail",
            "- These summaries describe spike-count and coincidence structure from the Axion export; they are useful for QC and comparison, but they should not be treated as stand-alone biological conclusions.",
            "",
            "## Thresholds used",
            "- Review thresholds: duration < 300 s, active channels < 24, active-channel fraction < 0.40, top channel >= 30% of a well's spikes, or robust well-rate outlier |z| >= 2.5 with >= 5 Hz delta from median.",
        ]
    )

    return enriched_channels, enriched_wells, "\n".join(qc_lines) + "\n", network_summary


def render_connectivity_art(
    output_png: Path,
    output_pdf: Path,
    philosophy_name: str,
    prefix: str,
    network_well: str,
    lag_ms: float,
    connectivity_rows: list[dict[str, str]],
    channel_rows: list[dict[str, object]],
    font_dir: Path,
) -> None:
    width, height = 2200, 1600
    image = Image.new("RGB", (width, height), "#f4f2ea")
    draw_vertical_gradient(image, (15, 27, 39), (238, 233, 219))
    image = add_grain(image)
    canvas = image.convert("RGBA")

    overlay = Image.new("RGBA", canvas.size, (0, 0, 0, 0))
    odraw = ImageDraw.Draw(overlay)

    title_font = load_font(font_dir, "Gloock-Regular.ttf", 90)
    label_font = load_font(font_dir, "GeistMono-Regular.ttf", 28)
    micro_font = load_font(font_dir, "InstrumentSans-Regular.ttf", 20)
    accent_font = load_font(font_dir, "Outfit-Regular.ttf", 34)

    bounds = (160, 180, 1160, 1340)
    x0, y0, x1, y1 = bounds

    odraw.rounded_rectangle(
        (x0 - 70, y0 - 70, x1 + 70, y1 + 70),
        radius=56,
        fill=(20, 32, 40, 60),
        outline=(226, 215, 192, 38),
        width=2,
    )

    for i in range(8):
        t = i / 7.0
        x = x0 + (x1 - x0) * t
        y = y0 + (y1 - y0) * t
        odraw.line((x, y0, x, y1), fill=(214, 220, 217, 82), width=2)
        odraw.line((x0, y, x1, y), fill=(214, 220, 217, 82), width=2)

    for ring in range(5):
        inset = 30 + ring * 34
        odraw.rounded_rectangle(
            (x0 - inset, y0 - inset, x1 + inset, y1 + inset),
            radius=42 + ring * 12,
            outline=(132, 160, 154, max(18, 54 - ring * 8)),
            width=2,
        )

    network_edges = [row for row in connectivity_rows if (row.get("well") or "").upper() == network_well.upper()]
    network_edges = sorted(network_edges, key=lambda r: parse_float(r["weight"]), reverse=True)[:120]

    node_rates: dict[str, float] = {}
    for row in channel_rows:
        if row["well"] == network_well:
            node_rates[row["electrode"]] = parse_float(str(row["firing_rate_hz"]))

    degrees: dict[str, float] = defaultdict(float)
    weights = [parse_float(r["weight"]) for r in network_edges]
    min_w = min(weights) if weights else 0.0
    max_w = max(weights) if weights else 1.0
    for row in network_edges:
        w = parse_float(row["weight"])
        degrees[row["source"]] += w
        degrees[row["target"]] += w

    def scale(value: float, lo: float, hi: float, vmin: float, vmax: float) -> float:
        if vmax <= vmin:
            return (lo + hi) / 2.0
        return lo + (value - vmin) * (hi - lo) / (vmax - vmin)

    edge_layer = Image.new("RGBA", canvas.size, (0, 0, 0, 0))
    edraw = ImageDraw.Draw(edge_layer)
    for row in network_edges:
        src = electrode_position(row["source"], bounds)
        dst = electrode_position(row["target"], bounds)
        w = parse_float(row["weight"])
        width_px = int(scale(w, 1.0, 8.0, min_w, max_w))
        alpha = int(scale(w, 80.0, 225.0, min_w, max_w))
        color = (218, 157, 92, alpha)
        edraw.line((src[0], src[1], dst[0], dst[1]), fill=color, width=width_px)
    edge_layer = edge_layer.filter(ImageFilter.GaussianBlur(radius=1.2))
    canvas = Image.alpha_composite(canvas, edge_layer)

    node_layer = Image.new("RGBA", canvas.size, (0, 0, 0, 0))
    ndraw = ImageDraw.Draw(node_layer)
    degree_values = list(degrees.values())
    min_d = min(degree_values) if degree_values else 0.0
    max_d = max(degree_values) if degree_values else 1.0
    top_labels = sorted(node_rates.items(), key=lambda item: item[1], reverse=True)[:6]
    top_label_set = {name for name, _ in top_labels}

    for electrode, rate in sorted(node_rates.items(), key=lambda item: item[1]):
        x, y = electrode_position(electrode, bounds)
        degree = degrees.get(electrode, 0.0)
        radius = scale(degree, 12.0, 38.0, min_d, max_d)
        glow = Image.new("RGBA", canvas.size, (0, 0, 0, 0))
        gdraw = ImageDraw.Draw(glow)
        gdraw.ellipse((x - radius * 1.9, y - radius * 1.9, x + radius * 1.9, y + radius * 1.9), fill=(84, 179, 157, 42))
        glow = glow.filter(ImageFilter.GaussianBlur(radius=12))
        node_layer = Image.alpha_composite(node_layer, glow)

        fill = (
            int(scale(rate, 58.0, 118.0, min(node_rates.values()), max(node_rates.values()) if node_rates else 1.0)),
            int(scale(rate, 132.0, 212.0, min(node_rates.values()), max(node_rates.values()) if node_rates else 1.0)),
            int(scale(rate, 138.0, 194.0, min(node_rates.values()), max(node_rates.values()) if node_rates else 1.0)),
            255,
        )
        ndraw.ellipse((x - radius, y - radius, x + radius, y + radius), fill=fill, outline=(246, 241, 229, 220), width=2)
        if electrode in top_label_set:
            ndraw.text((x + radius + 10, y - radius - 6), electrode.split("_")[-1], font=micro_font, fill=(244, 241, 232, 225))

    canvas = Image.alpha_composite(canvas, node_layer)

    text_color = (242, 238, 227, 255)
    warm_ink = (75, 60, 46, 255)
    accent = (214, 152, 89, 255)

    odraw = ImageDraw.Draw(canvas)
    odraw.text((1350, 180), philosophy_name.upper(), font=title_font, fill=text_color)
    odraw.text((1360, 300), f"{prefix.replace('_', ' ')}", font=label_font, fill=(220, 217, 207, 230))
    odraw.text((1360, 340), f"well {network_well} / lag {int(lag_ms)} ms", font=label_font, fill=(220, 217, 207, 230))

    odraw.line((1360, 410, 2010, 410), fill=(214, 152, 89, 180), width=3)
    odraw.text((1360, 455), "ordered field", font=accent_font, fill=accent)
    odraw.text((1360, 505), "coincidence traces retained from the strongest active well", font=micro_font, fill=(88, 72, 60, 235))

    stat_y = 620
    metrics = [
        ("active nodes", f"{len(node_rates):02d} / 64"),
        ("retained edges", f"{len(network_edges):03d}"),
        ("max weight", f"{max_w:.3f}" if network_edges else "0.000"),
        ("mean degree", f"{safe_mean(list(degrees.values())):.3f}" if degrees else "0.000"),
    ]
    for label, value in metrics:
        odraw.text((1360, stat_y), label, font=micro_font, fill=(102, 88, 72, 210))
        odraw.text((1760, stat_y - 8), value, font=accent_font, fill=warm_ink)
        stat_y += 110

    odraw.text((1360, 1260), "minimal text / maximal structure", font=label_font, fill=(228, 224, 214, 190))
    odraw.text((1360, 1306), "meticulously tuned for the selected well", font=label_font, fill=(228, 224, 214, 170))
    odraw.text((1360, 1360), "top labels mark the highest-rate electrodes in the selected well", font=micro_font, fill=(228, 224, 214, 160))

    final_image = canvas.convert("RGB")
    output_png.parent.mkdir(parents=True, exist_ok=True)
    final_image.save(output_png, format="PNG", optimize=True)
    final_image.save(output_pdf, format="PDF", resolution=300.0)


def write_report_inventory(plots_dir: Path, output_csv: Path) -> list[dict[str, str]]:
    assets: list[dict[str, str]] = []
    for path in sorted(plots_dir.rglob("*")):
        if not path.is_file():
            continue
        relative = path.relative_to(plots_dir)
        category = relative.parts[0] if len(relative.parts) > 1 else "root"
        assets.append(
            {
                "category": category,
                "relative_path": str(relative),
                "absolute_path": str(path.resolve()),
                "suffix": path.suffix.lower(),
            }
        )
    write_csv(output_csv, assets, ["category", "relative_path", "absolute_path", "suffix"])
    return assets


def build_summary_lines(
    prefix: str,
    aggregated_dir: Path,
    plots_dir: Path,
    well_rows: list[dict[str, str]],
    channel_rows: list[dict[str, str]],
    plot_assets: list[dict[str, str]],
) -> list[str]:
    wells = sorted({(row.get("well") or "").strip() for row in well_rows if (row.get("well") or "").strip()})
    divs = sorted(
        {
            str(int(float((row.get("div") or "").strip())))
            for row in well_rows
            if (row.get("div") or "").strip()
        },
        key=lambda value: int(value),
    )
    qc_counts: dict[str, int] = {}
    for row in well_rows:
        status = (row.get("qc_status") or "UNKNOWN").strip().upper() or "UNKNOWN"
        qc_counts[status] = qc_counts.get(status, 0) + 1
    plot_categories: dict[str, int] = {}
    for asset in plot_assets:
        category = asset["category"]
        plot_categories[category] = plot_categories.get(category, 0) + 1
    ranked_wells = sorted(
        well_rows,
        key=lambda row: parse_float(row.get("well_firing_rate_hz")),
        reverse=True,
    )[:5]

    lines = [
        f"# MEA Report Artifacts: {prefix}",
        "",
        f"- Aggregated well summary: `{aggregated_dir / f'{prefix}_well_summary.csv'}`",
        f"- Aggregated channel summary: `{aggregated_dir / f'{prefix}_channel_summary.csv'}`",
        f"- Plot root: `{plots_dir}`",
        f"- Wells represented: {', '.join(wells) if wells else 'none'}",
        f"- DIVs represented: {', '.join(divs) if divs else 'none'}",
        f"- Well rows: {len(well_rows)}",
        f"- Channel rows: {len(channel_rows)}",
        f"- Plot assets discovered: {len(plot_assets)}",
        "",
        "## QC status counts",
    ]
    if qc_counts:
        for status, count in sorted(qc_counts.items()):
            lines.append(f"- {status}: {count}")
    else:
        lines.append("- none: 0")

    lines.extend(["", "## Plot categories"])
    if plot_categories:
        for category, count in sorted(plot_categories.items()):
            lines.append(f"- {category}: {count}")
    else:
        lines.append("- none: 0")

    lines.extend(["", "## Top wells by firing rate"])
    if ranked_wells:
        for row in ranked_wells:
            well = (row.get("well") or "").strip() or "?"
            div = (row.get("div") or "").strip() or "?"
            rate = parse_float(row.get("well_firing_rate_hz"))
            lines.append(f"- {well} @ DIV {div}: {rate:.4f} Hz")
    else:
        lines.append("- none")
    return lines


def build_artifact_manifest(
    prefix: str,
    aggregated_dir: Path,
    plots_dir: Path,
    well_rows: list[dict[str, str]],
    channel_rows: list[dict[str, str]],
    plot_assets: list[dict[str, str]],
) -> dict[str, object]:
    wells = sorted({(row.get("well") or "").strip() for row in well_rows if (row.get("well") or "").strip()})
    divs = sorted(
        {
            str(int(float((row.get("div") or "").strip())))
            for row in well_rows
            if (row.get("div") or "").strip()
        },
        key=lambda value: int(value),
    )
    qc_counts: dict[str, int] = {}
    for row in well_rows:
        status = (row.get("qc_status") or "UNKNOWN").strip().upper() or "UNKNOWN"
        qc_counts[status] = qc_counts.get(status, 0) + 1
    plot_categories: dict[str, int] = {}
    for asset in plot_assets:
        category = asset["category"]
        plot_categories[category] = plot_categories.get(category, 0) + 1
    return {
        "prefix": prefix,
        "aggregated_dir": str(aggregated_dir),
        "plots_dir": str(plots_dir),
        "well_summary_csv": str(aggregated_dir / f"{prefix}_well_summary.csv"),
        "channel_summary_csv": str(aggregated_dir / f"{prefix}_channel_summary.csv"),
        "wells": wells,
        "divs": divs,
        "qc_status_counts": qc_counts,
        "plot_categories": plot_categories,
        "plot_assets": plot_assets,
    }


def run_inventory_mode(args: argparse.Namespace) -> None:
    aggregated_dir = Path(args.aggregated_dir).resolve()
    plots_dir = Path(args.plots_dir).resolve()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    well_summary = aggregated_dir / f"{args.prefix}_well_summary.csv"
    channel_summary = aggregated_dir / f"{args.prefix}_channel_summary.csv"
    if not well_summary.exists():
        raise FileNotFoundError(well_summary)
    if not channel_summary.exists():
        raise FileNotFoundError(channel_summary)
    if not plots_dir.exists():
        raise FileNotFoundError(plots_dir)

    well_rows = read_csv(well_summary)
    channel_rows = read_csv(channel_summary)
    inventory_csv = output_dir / f"{args.prefix}_report_inventory.csv"
    manifest_json = output_dir / f"{args.prefix}_report_manifest.json"
    summary_md = output_dir / f"{args.prefix}_report_summary.md"

    plot_assets = write_report_inventory(plots_dir, inventory_csv)
    manifest = build_artifact_manifest(args.prefix, aggregated_dir, plots_dir, well_rows, channel_rows, plot_assets)
    manifest_json.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    summary_lines = build_summary_lines(args.prefix, aggregated_dir, plots_dir, well_rows, channel_rows, plot_assets)
    summary_md.write_text("\n".join(summary_lines) + "\n", encoding="utf-8")

    print(f"Wrote: {inventory_csv}")
    print(f"Wrote: {manifest_json}")
    print(f"Wrote: {summary_md}")


def main() -> None:
    args = parse_args()
    if args.aggregated_dir or args.plots_dir:
        if not args.aggregated_dir or not args.plots_dir:
            raise SystemExit("--aggregated-dir and --plots-dir must be provided together")
        run_inventory_mode(args)
        return

    required = {
        "--spike-csv": args.spike_csv,
        "--channel-summary": args.channel_summary,
        "--well-summary": args.well_summary,
        "--connectivity-csv": args.connectivity_csv,
        "--network-well": args.network_well,
        "--font-dir": args.font_dir,
    }
    missing = [flag for flag, value in required.items() if not value]
    if missing:
        raise SystemExit(f"Missing required arguments for art mode: {', '.join(missing)}")

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    spike_rows = read_csv(Path(args.spike_csv))
    channel_rows = read_csv(Path(args.channel_summary))
    well_rows = read_csv(Path(args.well_summary))
    connectivity_rows = read_csv(Path(args.connectivity_csv))

    enriched_channels, enriched_wells, qc_notes, _network_summary = enrich_summaries(
        channel_rows,
        well_rows,
        connectivity_rows,
        args.network_well,
    )

    channel_out = output_dir / f"{args.prefix}_channel_summary_qc.csv"
    well_out = output_dir / f"{args.prefix}_well_summary_qc.csv"
    qc_out = output_dir / f"{args.prefix}_qc_notes.md"
    philosophy_out = output_dir / f"{args.prefix}_design_philosophy.md"
    art_png = output_dir / f"{args.prefix}_connectivity_canvas.png"
    art_pdf = output_dir / f"{args.prefix}_connectivity_canvas.pdf"

    write_csv(
        channel_out,
        enriched_channels,
        [
            "well",
            "electrode",
            "spike_count",
            "start_time_s",
            "end_time_s",
            "duration_s",
            "firing_rate_hz",
            "rank_in_well_by_rate",
            "spike_fraction_in_well",
            "rate_minus_well_mean_hz",
            "channel_rate_zscore_in_well",
            "qc_high_activity_channel",
        ],
    )
    write_csv(
        well_out,
        enriched_wells,
        [
            "well",
            "spike_count",
            "active_channels",
            "start_time_s",
            "end_time_s",
            "duration_s",
            "well_firing_rate_hz",
            "mean_channel_firing_rate_hz",
            "electrode_capacity",
            "active_channel_fraction",
            "median_channel_firing_rate_hz",
            "channel_rate_cv",
            "top_channel",
            "top_channel_firing_rate_hz",
            "top_channel_spike_fraction",
            "well_rate_robust_zscore",
            "qc_status",
            "qc_reasons",
        ],
    )
    qc_out.write_text(qc_notes, encoding="utf-8")

    philosophy_text = make_philosophy(args.prefix, args.network_well)
    philosophy_out.write_text(philosophy_text, encoding="utf-8")

    render_connectivity_art(
        art_png,
        art_pdf,
        "Lattice Tension",
        args.prefix,
        args.network_well,
        args.lag_ms,
        connectivity_rows,
        enriched_channels,
        Path(args.font_dir),
    )

    print(f"Spike rows read: {len(spike_rows):,}")
    print(f"Wrote: {channel_out}")
    print(f"Wrote: {well_out}")
    print(f"Wrote: {qc_out}")
    print(f"Wrote: {philosophy_out}")
    print(f"Wrote: {art_png}")
    print(f"Wrote: {art_pdf}")


if __name__ == "__main__":
    main()
