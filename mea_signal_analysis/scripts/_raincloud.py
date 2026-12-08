#!/usr/bin/env python3
"""Shared helpers for publication-style raincloud panels across DIV groups."""

from __future__ import annotations

import math
from typing import Dict, List, Sequence, Tuple

import matplotlib.pyplot as plt
import numpy as np
from scipy import stats


SCATTER_JITTER = 0.12
HALF_VIOLIN_WIDTH = 0.32
MEAN_OFFSET = -0.18


def parse_div_order(raw: str | None, available: Sequence[int]) -> List[int]:
    if not raw:
        return sorted({int(value) for value in available})
    return [int(token.strip()) for token in raw.split(",") if token.strip()]


def stars_for_p(p_value: float) -> str:
    if not math.isfinite(p_value):
        return ""
    if p_value < 0.001:
        return "***"
    if p_value < 0.01:
        return "**"
    if p_value < 0.05:
        return "*"
    return ""


def bh_adjust(p_values: Sequence[float]) -> np.ndarray:
    values = np.asarray(p_values, dtype=float)
    if values.size == 0:
        return values
    order = np.argsort(values)
    ranked = values[order]
    adjusted = np.empty_like(ranked)
    running = 1.0
    for idx in range(values.size - 1, -1, -1):
        rank = idx + 1
        candidate = ranked[idx] * values.size / rank
        running = min(running, candidate)
        adjusted[idx] = running
    out = np.empty_like(adjusted)
    out[order] = np.clip(adjusted, 0.0, 1.0)
    return out


def make_div_palette(divs: Sequence[int]) -> Dict[int, Tuple[float, float, float, float]]:
    cmap = plt.colormaps["viridis"]
    palette: Dict[int, Tuple[float, float, float, float]] = {}
    for idx, div in enumerate(divs):
        palette[int(div)] = cmap(idx / max(len(divs) - 1, 1))
    return palette


def panel_stats_rows(
    metric: str,
    panel_letter: str,
    divs: List[int],
    values_by_div: Dict[int, np.ndarray],
    alpha: float,
    extra_fields: Dict[str, object] | None = None,
) -> List[Dict[str, object]]:
    rows: List[Dict[str, object]] = []
    valid_pair_indices: List[int] = []
    p_values: List[float] = []
    extra_fields = dict(extra_fields or {})

    for idx_a in range(len(divs)):
        for idx_b in range(idx_a + 1, len(divs)):
            div_a = divs[idx_a]
            div_b = divs[idx_b]
            values_a = values_by_div.get(div_a, np.array([], dtype=float))
            values_b = values_by_div.get(div_b, np.array([], dtype=float))
            row = {
                "panel": panel_letter,
                "metric": metric,
                "div_a": div_a,
                "div_b": div_b,
                "n_a": int(values_a.size),
                "n_b": int(values_b.size),
                "median_a": float(np.nanmedian(values_a)) if values_a.size else float("nan"),
                "median_b": float(np.nanmedian(values_b)) if values_b.size else float("nan"),
                "U": float("nan"),
                "p_raw": float("nan"),
                "p_bh": float("nan"),
                "stars": "",
                "kept": False,
                "qc_reason": "",
                **extra_fields,
            }
            if values_a.size < 3 or values_b.size < 3:
                row["qc_reason"] = "n<3"
                rows.append(row)
                continue
            stat_value, p_value = stats.mannwhitneyu(values_a, values_b, alternative="two-sided")
            row["U"] = float(stat_value)
            row["p_raw"] = float(p_value)
            valid_pair_indices.append(len(rows))
            p_values.append(float(p_value))
            rows.append(row)

    adjusted = bh_adjust(p_values)
    for row_idx, p_bh in zip(valid_pair_indices, adjusted):
        rows[row_idx]["p_bh"] = float(p_bh)
        rows[row_idx]["stars"] = stars_for_p(float(p_bh))
        rows[row_idx]["kept"] = bool(float(p_bh) < alpha and rows[row_idx]["stars"] != "")
    return rows


def nan_qc_rows(
    metric: str,
    panel_letter: str,
    divs: Sequence[int],
    frame,
    value_column: str,
    extra_fields: Dict[str, object] | None = None,
) -> List[Dict[str, object]]:
    rows: List[Dict[str, object]] = []
    extra_fields = dict(extra_fields or {})
    for div in divs:
        subset = frame[frame["div"] == div]
        nan_count = int(subset[value_column].isna().sum())
        if nan_count <= 0:
            continue
        rows.append(
            {
                "panel": panel_letter,
                "metric": metric,
                "div_a": int(div),
                "div_b": int(div),
                "n_a": int(len(subset)),
                "n_b": int(len(subset)),
                "median_a": float("nan"),
                "median_b": float("nan"),
                "U": float("nan"),
                "p_raw": float("nan"),
                "p_bh": float("nan"),
                "stars": "",
                "kept": False,
                "qc_reason": f"{nan_count}_nan_wells",
                **extra_fields,
            }
        )
    return rows


def add_half_violin(ax: plt.Axes, values: np.ndarray, x_center: float, color: Tuple[float, float, float, float]) -> None:
    if values.size < 2 or np.allclose(values, values[0]):
        return
    kde = stats.gaussian_kde(values)
    y_grid = np.linspace(float(np.min(values)), float(np.max(values)), 200)
    density = kde(y_grid)
    if np.max(density) <= 0:
        return
    scaled = (density / np.max(density)) * HALF_VIOLIN_WIDTH
    ax.fill_betweenx(y_grid, x_center, x_center + scaled, color=color, alpha=0.55, linewidth=0)


def draw_raincloud_panel(
    ax: plt.Axes,
    panel_letter: str,
    label: str,
    divs: List[int],
    values_by_div: Dict[int, np.ndarray],
    color_by_div: Dict[int, Tuple[float, float, float, float]],
    stats_rows: List[Dict[str, object]],
    rng: np.random.Generator,
    show_xlabel: bool,
    xlabel: str = "Days in vitro (DIV)",
) -> None:
    ax.text(0.02, 0.98, panel_letter, transform=ax.transAxes, ha="left", va="top", fontsize=14, fontweight="bold")
    ax.set_ylabel(label, fontsize=11)
    if show_xlabel:
        ax.set_xlabel(xlabel, fontsize=11)
    ax.tick_params(axis="both", labelsize=9)
    ax.grid(axis="y", alpha=0.2, linestyle="--")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    non_empty_values = [values for values in values_by_div.values() if values.size > 0]
    non_nan_values = np.concatenate(non_empty_values) if non_empty_values else np.array([])
    ax.set_xticks(range(1, len(divs) + 1))
    ax.set_xticklabels([str(div) for div in divs], fontsize=9)
    if non_nan_values.size == 0:
        ax.text(0.5, 0.5, "no data", transform=ax.transAxes, ha="center", va="center", fontsize=11, color="#666666")
        return

    y_min = float(np.nanmin(non_nan_values))
    y_max = float(np.nanmax(non_nan_values))
    y_span = y_max - y_min
    if y_span <= 0:
        y_span = max(abs(y_max), 1.0) * 0.2
    data_margin = 0.08 * y_span
    ax.set_ylim(y_min - data_margin, y_max + data_margin)

    for x_idx, div in enumerate(divs, start=1):
        values = values_by_div.get(div, np.array([], dtype=float))
        color = color_by_div[div]
        add_half_violin(ax, values, float(x_idx), color)
        if values.size == 0:
            continue
        jitter = rng.uniform(-SCATTER_JITTER, SCATTER_JITTER, size=values.size)
        ax.scatter(
            np.full(values.shape, float(x_idx)) + jitter,
            values,
            s=22,
            color=color,
            alpha=0.85,
            edgecolors="none",
            zorder=3,
        )
        mean_value = float(np.mean(values))
        sem_value = float(np.std(values, ddof=1) / math.sqrt(values.size)) if values.size > 1 else 0.0
        x_mean = float(x_idx) + MEAN_OFFSET
        ax.plot([x_mean, x_mean], [mean_value - sem_value, mean_value + sem_value], color="black", linewidth=1.6, zorder=4)
        ax.scatter([x_mean], [mean_value], s=30, color="black", zorder=5)

    kept_rows = [row for row in stats_rows if row["kept"]]
    if not kept_rows:
        return

    bracket_base = y_max + data_margin * 0.5
    bracket_step = max(0.08 * y_span, 0.05 * max(abs(y_max), 1.0))
    for bracket_idx, row in enumerate(kept_rows):
        x_a = divs.index(int(row["div_a"])) + 1
        x_b = divs.index(int(row["div_b"])) + 1
        y = bracket_base + (bracket_idx * bracket_step)
        h = 0.35 * bracket_step
        ax.plot([x_a, x_a, x_b, x_b], [y, y + h, y + h, y], color="black", linewidth=1.1, zorder=6)
        ax.text((x_a + x_b) / 2.0, y + h + 0.01 * y_span, str(row["stars"]), ha="center", va="bottom", fontsize=10, zorder=7)
    ax.set_ylim(ax.get_ylim()[0], bracket_base + (len(kept_rows) + 1.8) * bracket_step)
