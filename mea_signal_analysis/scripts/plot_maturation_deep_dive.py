#!/usr/bin/env python3
"""
Deep maturation signature analysis for MEA longitudinal data.

Produces an 8-panel figure and a maturation_summary.json from
aggregated well-level and channel-level summary CSVs.

Panels:
  A  MFR trajectory with maturation phases
  B  Fold-change bars (consecutive DIVs)
  C  Network recruitment vs silent channel fraction
  D  Skewness + Gini index over time
  E  Inter-well CV
  F  Well dominance stacked bar
  G  Median + IQR of channel firing rates
  H  Summary statistics table
"""

import argparse
import csv
import json
import math
import os
from collections import defaultdict

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
import matplotlib.patches as mpatches
from _figure_style import save_figure


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def parse_args():
    p = argparse.ArgumentParser(
        description="Generate 8-panel maturation deep-dive figure + JSON summary."
    )
    p.add_argument("--well-summary", required=True,
                   help="Path to aggregated well summary CSV.")
    p.add_argument("--channel-summary", required=True,
                   help="Path to aggregated channel summary CSV.")
    p.add_argument("--output-dir", required=True,
                   help="Directory for output files.")
    p.add_argument("--prefix", default="maturation",
                   help="Filename prefix for outputs (default: maturation).")
    return p.parse_args()


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def load_csv(path):
    rows = []
    with open(path, newline="", encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            rows.append(r)
    return rows


def get_metric(metric, named):
    """Return {div: [float, ...]} for *named*, QC-passing rows."""
    d = defaultdict(list)
    for r in named:
        if r.get("qc_status", "PASS") != "PASS":
            continue
        v = r.get(metric, "")
        if v == "":
            continue
        try:
            d[int(r["div"])].append(float(v))
        except (ValueError, KeyError):
            pass
    return d


def div_mean_std(metric, named):
    d = get_metric(metric, named)
    ds, ms, ss, ns = [], [], [], []
    for dv in sorted(d):
        vals = np.array(d[dv])
        ds.append(dv)
        ms.append(np.mean(vals))
        ss.append(np.std(vals, ddof=1) if len(vals) > 1 else 0)
        ns.append(len(vals))
    return np.array(ds), np.array(ms), np.array(ss), np.array(ns)


def well_series(metric, well, named):
    pts = {}
    for r in named:
        if r["well"] != well:
            continue
        v = r.get(metric, "")
        if v == "":
            continue
        try:
            pts[int(r["div"])] = float(v)
        except (ValueError, KeyError):
            pass
    if not pts:
        return np.array([]), np.array([])
    d, v = zip(*sorted(pts.items()))
    return np.array(d), np.array(v)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    args = parse_args()

    os.makedirs(args.output_dir, exist_ok=True)

    # ── Load well data ────────────────────────────────────────────────────
    rows = load_csv(args.well_summary)
    named = [r for r in rows if r["well"] not in ("NA", "")]
    wells = sorted(set(r["well"] for r in named))
    divs = sorted(set(int(r["div"]) for r in named))

    # ── Load channel data ─────────────────────────────────────────────────
    chan_rows = load_csv(args.channel_summary)
    chan_fr_by_div = defaultdict(list)
    for r in chan_rows:
        v = r.get("firing_rate_hz", "") or r.get("mean_firing_rate_hz", "")
        if v == "":
            continue
        try:
            chan_fr_by_div[int(r["div"])].append(float(v))
        except (ValueError, KeyError):
            pass

    # ── Core metrics ──────────────────────────────────────────────────────
    dx, mfr_mean, mfr_std, mfr_n = div_mean_std("mean_channel_firing_rate_hz", named)
    _, ach_mean, ach_std, _ = div_mean_std("active_channels", named)
    _, wfr_mean, wfr_std, _ = div_mean_std("well_firing_rate_hz", named)
    _, spk_mean, spk_std, _ = div_mean_std("spike_count", named)

    # Phase segmentation
    peak_idx = int(np.argmax(mfr_mean))
    peak_div = dx[peak_idx]
    post_peak = mfr_mean[peak_idx:]
    trough_offset = int(np.argmin(post_peak))
    trough_idx = peak_idx + trough_offset
    trough_div = dx[trough_idx]

    phases = {
        "Growth":  (dx[0], peak_div),
        "Pruning": (peak_div, trough_div),
        "Plateau": (trough_div, dx[-1]),
    }
    phase_colors = {"Growth": "#2ca02c", "Pruning": "#d62728", "Plateau": "#1f77b4"}

    # Fold-changes
    mfr_fc = []
    for i in range(1, len(dx)):
        if mfr_mean[i - 1] > 0:
            mfr_fc.append((dx[i], mfr_mean[i] / mfr_mean[i - 1]))
        else:
            mfr_fc.append((dx[i], float("nan")))

    growth_mask = (dx >= phases["Growth"][0]) & (dx <= phases["Growth"][1])
    plateau_mask = (dx >= phases["Plateau"][0]) & (dx <= phases["Plateau"][1])
    growth_fc = (
        mfr_mean[growth_mask][-1] / mfr_mean[growth_mask][0]
        if mfr_mean[growth_mask][0] > 0
        else float("nan")
    )
    plateau_cv = (
        np.std(mfr_mean[plateau_mask], ddof=1) / np.mean(mfr_mean[plateau_mask])
        if np.mean(mfr_mean[plateau_mask]) > 0
        else float("nan")
    )

    # Recruitment
    max_ch = max(
        float(r.get("active_channels", 0))
        for r in named
        if r.get("active_channels", "") != ""
    )
    recruit_frac = ach_mean / max_ch * 100

    recruit_50_div = None
    for i, rf in enumerate(recruit_frac):
        if rf >= 50:
            recruit_50_div = dx[i]
            break
    recruit_80_div = None
    for i, rf in enumerate(recruit_frac):
        if rf >= 80:
            recruit_80_div = dx[i]
            break

    # Inter-well CV
    mfr_data = get_metric("mean_channel_firing_rate_hz", named)
    cv_divs, cv_vals = [], []
    for dv in sorted(mfr_data):
        vals = mfr_data[dv]
        if len(vals) >= 3:
            mn = np.mean(vals)
            if mn > 0:
                cv_divs.append(dv)
                cv_vals.append(np.std(vals, ddof=1) / mn)
    cv_divs, cv_vals = np.array(cv_divs), np.array(cv_vals)

    # Distribution metrics per DIV
    dm_list = sorted(chan_fr_by_div.keys())
    dist_metrics = {}
    for dv in dm_list:
        vals = np.array(chan_fr_by_div[dv])
        n_total = len(vals)
        n_silent = int(np.sum(vals < 0.05))
        pct_silent = n_silent / n_total * 100
        q25, q50, q75 = np.percentile(vals, [25, 50, 75])
        iqr = q75 - q25
        mn = np.mean(vals)
        sd = np.std(vals, ddof=1) if len(vals) > 1 else 1e-9
        skew = np.mean(((vals - mn) / max(sd, 1e-9)) ** 3) if sd > 0 else 0
        sorted_v = np.sort(vals)
        n = len(sorted_v)
        gini = (
            (2 * np.sum((np.arange(1, n + 1)) * sorted_v) / (n * np.sum(sorted_v))
             - (n + 1) / n)
            if np.sum(sorted_v) > 0
            else 0
        )
        dist_metrics[dv] = {
            "n_channels": n_total,
            "n_silent": n_silent,
            "pct_silent": pct_silent,
            "median_hz": q50,
            "iqr": iqr,
            "q25": q25,
            "q75": q75,
            "skewness": skew,
            "gini": gini,
            "mean_hz": mn,
            "std_hz": sd,
        }

    # Well dominance
    well_rank_by_div = {}
    for dv in divs:
        well_vals = []
        for w in wells:
            d_arr, v_arr = well_series("mean_channel_firing_rate_hz", w, named)
            idx = np.where(d_arr == dv)[0]
            if len(idx) > 0:
                well_vals.append((w, v_arr[idx[0]]))
        well_vals.sort(key=lambda x: x[1], reverse=True)
        well_rank_by_div[dv] = well_vals

    top_well_counts = defaultdict(int)
    for dv, ranked in well_rank_by_div.items():
        if ranked:
            top_well_counts[ranked[0][0]] += 1

    # ══════════════════════════════════════════════════════════════════════
    # 8-PANEL FIGURE
    # ══════════════════════════════════════════════════════════════════════
    fig = plt.figure(figsize=(18, 22))
    gs = GridSpec(4, 2, figure=fig, hspace=0.35, wspace=0.3)
    fig.suptitle(
        "Deep Maturation Signature Analysis\n"
        f"(DIV {int(dx[0])} to {int(dx[-1])})",
        fontsize=16, fontweight="bold", y=0.98,
    )

    # ── Panel A: MFR trajectory with phase annotations ────────────────────
    ax_a = fig.add_subplot(gs[0, 0])
    ax_a.plot(dx, mfr_mean, "ko-", linewidth=2.5, markersize=7, zorder=5)
    ax_a.fill_between(
        dx, mfr_mean - mfr_std, np.maximum(mfr_mean + mfr_std, 0),
        color="grey", alpha=0.15,
    )
    for pname, (d0, d1) in phases.items():
        ax_a.axvspan(d0, d1, alpha=0.08, color=phase_colors[pname], label=pname)
    ax_a.axvline(peak_div, color="red", linestyle="--", alpha=0.6, linewidth=1)
    ax_a.annotate(
        f"Peak\nDIV {int(peak_div)}",
        xy=(peak_div, mfr_mean[peak_idx]),
        xytext=(peak_div + 8, mfr_mean[peak_idx] * 1.1),
        arrowprops=dict(arrowstyle="->", color="red"), fontsize=9, color="red",
    )
    ax_a.axvline(trough_div, color="blue", linestyle="--", alpha=0.6, linewidth=1)
    ax_a.annotate(
        f"Trough\nDIV {int(trough_div)}",
        xy=(trough_div, mfr_mean[trough_idx]),
        xytext=(trough_div + 8, mfr_mean[trough_idx] * 0.7),
        arrowprops=dict(arrowstyle="->", color="blue"), fontsize=9, color="blue",
    )
    ax_a.set_xlabel("DIV")
    ax_a.set_ylabel("Mean Channel Firing Rate (Hz)")
    ax_a.set_title("A. Firing Rate Trajectory with Maturation Phases", fontweight="bold")
    ax_a.legend(fontsize=8, frameon=False)
    ax_a.set_xticks(dx)
    ax_a.set_xticklabels([str(int(d)) for d in dx], rotation=45, ha="right", fontsize=7)
    ax_a.grid(True, alpha=0.2, linestyle="--")
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)

    # ── Panel B: Fold-change bar chart ────────────────────────────────────
    ax_b = fig.add_subplot(gs[0, 1])
    fc_divs = [x[0] for x in mfr_fc]
    fc_vals = [x[1] for x in mfr_fc]
    colors_fc = ["#2ca02c" if v > 1 else "#d62728" for v in fc_vals]
    ax_b.bar(range(len(fc_divs)), fc_vals, color=colors_fc, edgecolor="black", linewidth=0.5)
    ax_b.axhline(1.0, color="black", linestyle=":", linewidth=1)
    ax_b.set_xticks(range(len(fc_divs)))
    ax_b.set_xticklabels([f"{int(d)}" for d in fc_divs], rotation=45, ha="right", fontsize=7)
    ax_b.set_xlabel("DIV")
    ax_b.set_ylabel("Fold-Change (vs previous DIV)")
    ax_b.set_title("B. MFR Fold-Change Between Consecutive Sessions", fontweight="bold")
    ax_b.grid(True, axis="y", alpha=0.2, linestyle="--")
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    max_fc_idx = int(np.nanargmax(fc_vals))
    ax_b.annotate(
        f"{fc_vals[max_fc_idx]:.1f}x",
        xy=(max_fc_idx, fc_vals[max_fc_idx]),
        xytext=(max_fc_idx + 0.5, fc_vals[max_fc_idx] + 0.15),
        arrowprops=dict(arrowstyle="->"), fontsize=9, fontweight="bold",
    )

    # ── Panel C: Network recruitment + silent channel fraction ────────────
    ax_c = fig.add_subplot(gs[1, 0])
    pct_silent = [dist_metrics[d]["pct_silent"] for d in dm_list]
    ax_c2 = ax_c.twinx()
    ax_c.plot(dx, recruit_frac, "s-", color="#1f77b4", linewidth=2, markersize=6,
              label="Active Electrode %")
    ax_c2.plot(dm_list, pct_silent, "D-", color="#ff7f0e", linewidth=2, markersize=5,
               label="Silent Channel %")
    ax_c.set_xlabel("DIV")
    ax_c.set_ylabel("Active Electrode Fraction (%)", color="#1f77b4")
    ax_c2.set_ylabel("Silent Channels (< 0.05 Hz) %", color="#ff7f0e")
    ax_c.set_title("C. Network Recruitment vs Silent Channel Fraction", fontweight="bold")
    ax_c.set_xticks(dx)
    ax_c.set_xticklabels([str(int(d)) for d in dx], rotation=45, ha="right", fontsize=7)
    if recruit_50_div:
        ax_c.axhline(50, color="#1f77b4", linestyle=":", alpha=0.4)
        ax_c.annotate(f"50% @ DIV{int(recruit_50_div)}", xy=(recruit_50_div, 50),
                      fontsize=8, color="#1f77b4")
    if recruit_80_div:
        ax_c.axhline(80, color="#1f77b4", linestyle=":", alpha=0.4)
        ax_c.annotate(f"80% @ DIV{int(recruit_80_div)}", xy=(recruit_80_div, 80),
                      fontsize=8, color="#1f77b4")
    lines1, labels1 = ax_c.get_legend_handles_labels()
    lines2, labels2 = ax_c2.get_legend_handles_labels()
    ax_c.legend(lines1 + lines2, labels1 + labels2, fontsize=8, frameon=False,
                loc="center right")
    ax_c.grid(True, alpha=0.2, linestyle="--")
    ax_c.spines["top"].set_visible(False)

    # ── Panel D: Distribution shape (skewness + Gini) ─────────────────────
    ax_d = fig.add_subplot(gs[1, 1])
    skew_vals = [dist_metrics[d]["skewness"] for d in dm_list]
    gini_vals = [dist_metrics[d]["gini"] for d in dm_list]
    ax_d2 = ax_d.twinx()
    ax_d.plot(dm_list, skew_vals, "o-", color="#9467bd", linewidth=2, markersize=5,
              label="Skewness")
    ax_d2.plot(dm_list, gini_vals, "^-", color="#8c564b", linewidth=2, markersize=5,
               label="Gini Index")
    ax_d.set_xlabel("DIV")
    ax_d.set_ylabel("Skewness", color="#9467bd")
    ax_d2.set_ylabel("Gini Index (0=equal, 1=unequal)", color="#8c564b")
    ax_d.set_title("D. Firing Rate Distribution Shape Over Time", fontweight="bold")
    ax_d.set_xticks(dm_list)
    ax_d.set_xticklabels([str(int(d)) for d in dm_list], rotation=45, ha="right", fontsize=7)
    lines1, labels1 = ax_d.get_legend_handles_labels()
    lines2, labels2 = ax_d2.get_legend_handles_labels()
    ax_d.legend(lines1 + lines2, labels1 + labels2, fontsize=8, frameon=False)
    ax_d.grid(True, alpha=0.2, linestyle="--")
    ax_d.spines["top"].set_visible(False)

    # ── Panel E: Inter-well CV ────────────────────────────────────────────
    ax_e = fig.add_subplot(gs[2, 0])
    ax_e.fill_between(cv_divs, 0, cv_vals, color="steelblue", alpha=0.2)
    ax_e.plot(cv_divs, cv_vals, "s-", color="steelblue", linewidth=2, markersize=6)
    for pname, (d0, d1) in phases.items():
        ax_e.axvspan(d0, d1, alpha=0.06, color=phase_colors[pname])
    ax_e.set_xlabel("DIV")
    ax_e.set_ylabel("CV of MFR Across Wells")
    ax_e.set_title("E. Inter-Well Variability (CV) - Network Homogeneity", fontweight="bold")
    ax_e.set_xticks(cv_divs)
    ax_e.set_xticklabels([str(int(d)) for d in cv_divs], rotation=45, ha="right", fontsize=7)
    ax_e.grid(True, alpha=0.2, linestyle="--")
    ax_e.spines["top"].set_visible(False)
    ax_e.spines["right"].set_visible(False)
    mean_cv_growth = np.mean([v for d, v in zip(cv_divs, cv_vals) if d <= peak_div])
    mean_cv_plateau = np.mean([v for d, v in zip(cv_divs, cv_vals) if d >= trough_div])
    ax_e.annotate(f"Growth CV: {mean_cv_growth:.2f}", xy=(0.05, 0.92),
                  xycoords="axes fraction", fontsize=9, color="#2ca02c", fontweight="bold")
    ax_e.annotate(f"Plateau CV: {mean_cv_plateau:.2f}", xy=(0.65, 0.92),
                  xycoords="axes fraction", fontsize=9, color="#1f77b4", fontweight="bold")

    # ── Panel F: Well dominance stacked bar ───────────────────────────────
    ax_f = fig.add_subplot(gs[2, 1])
    well_frac = {w: [] for w in wells}
    for dv in divs:
        total = 0
        wv = {}
        for w in wells:
            d_arr, v_arr = well_series("mean_channel_firing_rate_hz", w, named)
            idx = np.where(d_arr == dv)[0]
            val = v_arr[idx[0]] if len(idx) > 0 else 0
            wv[w] = val
            total += val
        for w in wells:
            well_frac[w].append(wv[w] / total * 100 if total > 0 else 0)

    cmap_wells = plt.colormaps["Set2"]
    bottom = np.zeros(len(divs))
    for i, w in enumerate(wells):
        vals = np.array(well_frac[w])
        ax_f.bar(
            range(len(divs)), vals, bottom=bottom, label=w,
            color=cmap_wells(i / max(len(wells) - 1, 1)),
            edgecolor="white", linewidth=0.3,
        )
        bottom += vals
    ax_f.set_xticks(range(len(divs)))
    ax_f.set_xticklabels([str(d) for d in divs], rotation=45, ha="right", fontsize=7)
    ax_f.set_xlabel("DIV")
    ax_f.set_ylabel("% of Total Network MFR")
    ax_f.set_title("F. Well Contribution to Total Network Activity", fontweight="bold")
    ax_f.legend(fontsize=8, frameon=False, ncol=len(wells))
    ax_f.set_ylim(0, 100)
    ax_f.spines["top"].set_visible(False)
    ax_f.spines["right"].set_visible(False)

    # ── Panel G: IQR and median ───────────────────────────────────────────
    ax_g = fig.add_subplot(gs[3, 0])
    medians = [dist_metrics[d]["median_hz"] for d in dm_list]
    q25s = [dist_metrics[d]["q25"] for d in dm_list]
    q75s = [dist_metrics[d]["q75"] for d in dm_list]
    ax_g.fill_between(dm_list, q25s, q75s, color="#17becf", alpha=0.25, label="IQR (Q25-Q75)")
    ax_g.plot(dm_list, medians, "o-", color="#17becf", linewidth=2.5, markersize=6,
              label="Median")
    ax_g.plot(dx, mfr_mean, "k--", linewidth=1.5, alpha=0.5, label="Mean")
    ax_g.set_xlabel("DIV")
    ax_g.set_ylabel("Channel Firing Rate (Hz)")
    ax_g.set_title("G. Median & IQR of Channel Firing Rates", fontweight="bold")
    ax_g.set_xticks(dm_list)
    ax_g.set_xticklabels([str(int(d)) for d in dm_list], rotation=45, ha="right", fontsize=7)
    ax_g.legend(fontsize=8, frameon=False)
    ax_g.grid(True, alpha=0.2, linestyle="--")
    ax_g.spines["top"].set_visible(False)
    ax_g.spines["right"].set_visible(False)

    # ── Panel H: Summary statistics table ─────────────────────────────────
    ax_h = fig.add_subplot(gs[3, 1])
    ax_h.axis("off")

    table_data = [
        ("Metric", "Value"),
        ("DIV range", f"{dx[0]:.0f} to {dx[-1]:.0f}  ({len(dx)} sessions)"),
        ("Wells (named)", f"{len(wells)}  ({', '.join(wells)})"),
        ("Total channels analysed",
         f"{sum(dist_metrics[d]['n_channels'] for d in dm_list):,}"),
        ("", ""),
        ("GROWTH PHASE", f"DIV {phases['Growth'][0]:.0f} to {phases['Growth'][1]:.0f}"),
        ("  MFR fold-change",
         f"{growth_fc:.1f}x  ({mfr_mean[0]:.2f} to {mfr_mean[peak_idx]:.2f} Hz)"),
        ("  Peak MFR (mean +/- SD)",
         f"{mfr_mean[peak_idx]:.2f} +/- {mfr_std[peak_idx]:.2f} Hz  @ DIV {int(peak_div)}"),
        ("  Steepest jump",
         f"{fc_vals[max_fc_idx]:.1f}x @ DIV {int(fc_divs[max_fc_idx])}"),
        ("", ""),
        ("PRUNING PHASE", f"DIV {phases['Pruning'][0]:.0f} to {phases['Pruning'][1]:.0f}"),
        ("  MFR drop",
         f"{mfr_mean[peak_idx]:.2f} to {mfr_mean[trough_idx]:.2f} Hz  "
         f"({(1 - mfr_mean[trough_idx] / mfr_mean[peak_idx]) * 100:.0f}% decrease)"),
        ("", ""),
        ("PLATEAU PHASE", f"DIV {phases['Plateau'][0]:.0f} to {dx[-1]:.0f}"),
        ("  Mean MFR +/- SD",
         f"{np.mean(mfr_mean[plateau_mask]):.2f} +/- "
         f"{np.std(mfr_mean[plateau_mask], ddof=1):.2f} Hz"),
        ("  Plateau CV",
         f"{plateau_cv:.2f}  "
         f"({'stable' if plateau_cv < 0.2 else 'moderate' if plateau_cv < 0.4 else 'variable'})"),
        ("", ""),
        ("RECRUITMENT", ""),
        ("  50% electrode recruitment",
         f"DIV {int(recruit_50_div)}" if recruit_50_div else "Not reached"),
        ("  80% electrode recruitment",
         f"DIV {int(recruit_80_div)}" if recruit_80_div else "Not reached"),
        ("  Max active ch (mean)",
         f"{np.max(ach_mean):.0f}  @ DIV {dx[np.argmax(ach_mean)]:.0f}"),
        ("", ""),
        ("WELL DOMINANCE", ""),
        ("  Most frequent top well",
         f"{max(top_well_counts, key=top_well_counts.get)} "
         f"({top_well_counts[max(top_well_counts, key=top_well_counts.get)]}"
         f"/{len(divs)} sessions)"),
        ("  Mean inter-well CV", f"{np.mean(cv_vals):.2f}"),
    ]

    for i, item in enumerate(table_data):
        label, value = item[0], item[1]
        y = 1.0 - i * 0.038
        weight = "bold" if label.isupper() or label == "Metric" else "normal"
        color = "black"
        if "GROWTH" in label:
            color = "#2ca02c"
        elif "PRUNING" in label:
            color = "#d62728"
        elif "PLATEAU" in label:
            color = "#1f77b4"
        elif "RECRUITMENT" in label:
            color = "#ff7f0e"
        elif "DOMINANCE" in label:
            color = "#9467bd"
        ax_h.text(0.0, y, label, fontsize=8.5, fontweight=weight, color=color,
                  transform=ax_h.transAxes, verticalalignment="top",
                  fontfamily="monospace")
        ax_h.text(0.52, y, str(value), fontsize=8.5, transform=ax_h.transAxes,
                  verticalalignment="top", fontfamily="monospace")
    ax_h.set_title("H. Maturation Summary Statistics", fontweight="bold", fontsize=11)

    # ── Save figure ───────────────────────────────────────────────────────
    fig_path = os.path.join(args.output_dir, f"{args.prefix}_deep_dive_8panel.png")
    save_figure(fig, fig_path, dpi=180, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved: {fig_path}")

    # ── Export summary JSON ───────────────────────────────────────────────
    summary = {
        "phases": {
            k: {"start_div": int(v[0]), "end_div": int(v[1])}
            for k, v in phases.items()
        },
        "peak_div": int(peak_div),
        "peak_mfr_hz": round(float(mfr_mean[peak_idx]), 4),
        "trough_div": int(trough_div),
        "trough_mfr_hz": round(float(mfr_mean[trough_idx]), 4),
        "growth_fold_change": round(float(growth_fc), 2),
        "plateau_cv": round(float(plateau_cv), 3),
        "plateau_mean_mfr_hz": round(float(np.mean(mfr_mean[plateau_mask])), 4),
        "recruit_50pct_div": int(recruit_50_div) if recruit_50_div else None,
        "recruit_80pct_div": int(recruit_80_div) if recruit_80_div else None,
        "mean_interwell_cv": round(float(np.mean(cv_vals)), 3),
        "top_well_by_frequency": max(top_well_counts, key=top_well_counts.get),
        "per_div": {},
    }
    for i, dv in enumerate(dx):
        d = int(dv)
        dm_entry = dist_metrics.get(d, {})
        summary["per_div"][d] = {
            "mean_mfr_hz": round(float(mfr_mean[i]), 4),
            "std_mfr_hz": round(float(mfr_std[i]), 4),
            "mean_active_channels": round(float(ach_mean[i]), 1),
            "mean_well_firing_rate_hz": round(float(wfr_mean[i]), 2),
            "mean_spike_count": round(float(spk_mean[i]), 0),
            "median_channel_fr_hz": round(dm_entry.get("median_hz", 0), 4),
            "pct_silent_channels": round(dm_entry.get("pct_silent", 0), 1),
            "skewness": round(dm_entry.get("skewness", 0), 3),
            "gini": round(dm_entry.get("gini", 0), 3),
        }

    json_path = os.path.join(args.output_dir, f"{args.prefix}_summary.json")
    with open(json_path, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"Saved: {json_path}")


if __name__ == "__main__":
    main()
