"""
Maturation trajectory analysis for longitudinal MEA recordings.
Generates panel plots showing network development across DIVs.

Inputs
------
--well-summary : aggregated well-level CSV (columns: div, well,
                 mean_channel_firing_rate_hz, well_firing_rate_hz,
                 active_channels, spike_count, qc_status)
--channel-summary : (optional) aggregated channel-level CSV
                    (columns: div, firing_rate_hz)
--output-dir   : directory for PNG outputs
--prefix       : filename prefix (default "maturation")

Figures produced
----------------
1. 4-panel trajectory (MFR, well FR, active channels, spike count)
2. Well x DIV firing-rate heatmap
3. Network recruitment + inter-well CV
4. Per-channel firing-rate violin (requires --channel-summary)
5. Composite maturation index
"""

import argparse
import csv
import os
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import numpy as np
from _figure_style import save_figure


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def load_csv(path):
    """Read a CSV into a list of dicts."""
    rows = []
    with open(path, newline="", encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            rows.append(r)
    return rows


def per_div_stats(metric, source, pass_only=True):
    """Return (divs, means, stds, ns) arrays across DIVs for *metric*."""
    buckets = defaultdict(list)
    for r in source:
        if pass_only and r.get("qc_status", "PASS") != "PASS":
            continue
        v = r.get(metric, "")
        if v == "" or v is None:
            continue
        try:
            buckets[int(r["div"])].append(float(v))
        except ValueError:
            pass
    divs, means, stds, ns = [], [], [], []
    for d in sorted(buckets):
        vals = buckets[d]
        divs.append(d)
        means.append(np.mean(vals))
        stds.append(np.std(vals, ddof=0))
        ns.append(len(vals))
    return np.array(divs), np.array(means), np.array(stds), np.array(ns)


def per_well_series(metric, well, source):
    """Return (divs, values) for a single well."""
    pts = {}
    for r in source:
        if r["well"] != well:
            continue
        v = r.get(metric, "")
        if v == "":
            continue
        try:
            pts[int(r["div"])] = float(v)
        except ValueError:
            pass
    if not pts:
        return np.array([]), np.array([])
    d, v = zip(*sorted(pts.items()))
    return np.array(d), np.array(v)


def cv_per_div(metric, source, pass_only=True):
    """Coefficient of variation (sd/mean) of *metric* across wells per DIV."""
    buckets = defaultdict(list)
    for r in source:
        if pass_only and r.get("qc_status", "PASS") != "PASS":
            continue
        v = r.get(metric, "")
        if v == "":
            continue
        try:
            buckets[int(r["div"])].append(float(v))
        except ValueError:
            pass
    divs, cvs = [], []
    for d in sorted(buckets):
        vals = buckets[d]
        if len(vals) < 2:
            continue
        mn = np.mean(vals)
        if mn == 0:
            continue
        divs.append(d)
        cvs.append(np.std(vals, ddof=1) / mn)
    return np.array(divs), np.array(cvs)


# ---------------------------------------------------------------------------
# Figure functions
# ---------------------------------------------------------------------------

def fig1_trajectory_4panel(named_wells, real_wells, all_divs, wcolor, out_dir, prefix):
    """FIGURE 1 -- Main maturation trajectory (4-panel)."""
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    fig.suptitle("Neuronal Maturation Trajectory\n(CytoView MEA 6)",
                 fontsize=14, fontweight="bold", y=1.01)

    panels = [
        ("mean_channel_firing_rate_hz", "Mean Channel Firing Rate (Hz)",    axes[0, 0]),
        ("well_firing_rate_hz",         "Well Firing Rate (Hz)",            axes[0, 1]),
        ("active_channels",             "Active Channels per Well",         axes[1, 0]),
        ("spike_count",                 "Total Spike Count per Well",       axes[1, 1]),
    ]

    for metric, ylabel, ax in panels:
        for well in real_wells:
            dx, vx = per_well_series(metric, well, named_wells)
            if len(dx) == 0:
                continue
            ax.plot(dx, vx, "o-", color=wcolor[well], alpha=0.55,
                    linewidth=1.2, markersize=4, label=well)

        dx, means, stds, _ = per_div_stats(metric, named_wells)
        ax.plot(dx, means, "k-", linewidth=2.5, zorder=5, label="Mean")
        ax.fill_between(dx, means - stds, np.maximum(means + stds, 0),
                        color="grey", alpha=0.18, zorder=4)

        ax.set_xlabel("Days in Vitro (DIV)", fontsize=10)
        ax.set_ylabel(ylabel, fontsize=10)
        ax.set_xticks(all_divs)
        ax.set_xticklabels([str(d) for d in all_divs], rotation=45, ha="right", fontsize=7)
        ax.grid(True, alpha=0.3, linestyle="--")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=len(real_wells) + 1,
               fontsize=9, frameon=False, bbox_to_anchor=(0.5, -0.03))

    plt.tight_layout()
    out = os.path.join(out_dir, f"{prefix}_trajectory_4panel.png")
    save_figure(fig, out, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out}")


def fig2_firing_heatmap(named_wells, real_wells, all_divs, out_dir, prefix):
    """FIGURE 2 -- Well x DIV heatmap (mean channel firing rate)."""
    matrix = np.full((len(real_wells), len(all_divs)), np.nan)
    for wi, well in enumerate(real_wells):
        dx, vx = per_well_series("mean_channel_firing_rate_hz", well, named_wells)
        for d, v in zip(dx, vx):
            if d in all_divs:
                ci = all_divs.index(d)
                matrix[wi, ci] = v

    fig2, ax2 = plt.subplots(figsize=(14, 4))
    im = ax2.imshow(matrix, aspect="auto", cmap="YlOrRd", interpolation="nearest",
                    vmin=0, vmax=np.nanpercentile(matrix, 95))
    ax2.set_xticks(range(len(all_divs)))
    ax2.set_xticklabels([str(d) for d in all_divs], rotation=45, ha="right", fontsize=8)
    ax2.set_yticks(range(len(real_wells)))
    ax2.set_yticklabels(real_wells, fontsize=9)
    ax2.set_xlabel("Days in Vitro (DIV)", fontsize=10)
    ax2.set_title("Mean Channel Firing Rate Heatmap (Hz)\n(Well x DIV)", fontsize=11)
    cbar = fig2.colorbar(im, ax=ax2, shrink=0.8, pad=0.02)
    cbar.set_label("Hz", fontsize=9)

    for wi in range(len(real_wells)):
        for ci in range(len(all_divs)):
            v = matrix[wi, ci]
            if not np.isnan(v):
                ax2.text(ci, wi, f"{v:.2f}", ha="center", va="center",
                         fontsize=6, color="black" if v < np.nanpercentile(matrix, 70) else "white")

    fig2.tight_layout()
    out = os.path.join(out_dir, f"{prefix}_firing_heatmap.png")
    save_figure(fig2, out, dpi=150, bbox_inches="tight")
    plt.close(fig2)
    print(f"Saved: {out}")


def fig3_recruitment_cv(named_wells, real_wells, all_divs, wcolor, out_dir, prefix):
    """FIGURE 3 -- Network recruitment index + CV of MFR."""
    fig3, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(13, 5))
    fig3.suptitle("Network Recruitment & Inter-Well Variability",
                  fontsize=13, fontweight="bold")

    MAX_CH = 16
    for well in real_wells:
        dx, vx = per_well_series("active_channels", well, named_wells)
        ax_a.plot(dx, vx / MAX_CH * 100, "o-", color=wcolor[well],
                  alpha=0.55, linewidth=1.2, markersize=4, label=well)
    dx, means, stds, _ = per_div_stats("active_channels", named_wells)
    ax_a.plot(dx, means / MAX_CH * 100, "k-", linewidth=2.5, zorder=5, label="Mean")
    ax_a.fill_between(dx,
                      np.maximum((means - stds) / MAX_CH * 100, 0),
                      (means + stds) / MAX_CH * 100,
                      color="grey", alpha=0.18)
    ax_a.axhline(100, color="red", linestyle=":", linewidth=1, alpha=0.5, label="Max (16 ch)")
    ax_a.set_xlabel("Days in Vitro (DIV)", fontsize=10)
    ax_a.set_ylabel("Active Channels (%)", fontsize=10)
    ax_a.set_xticks(all_divs)
    ax_a.set_xticklabels([str(d) for d in all_divs], rotation=45, ha="right", fontsize=7)
    ax_a.set_ylim(0, 110)
    ax_a.grid(True, alpha=0.3, linestyle="--")
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    ax_a.legend(fontsize=7, ncol=2, frameon=False)

    cv_d, cv_v = cv_per_div("mean_channel_firing_rate_hz", named_wells)
    ax_b.plot(cv_d, cv_v, "s-", color="steelblue", linewidth=2, markersize=6)
    ax_b.fill_between(cv_d, 0, cv_v, color="steelblue", alpha=0.15)
    ax_b.set_xlabel("Days in Vitro (DIV)", fontsize=10)
    ax_b.set_ylabel("CV of Mean Firing Rate (s/m)", fontsize=10)
    ax_b.set_title("Inter-Well Firing Rate Variability\n(lower = more homogeneous network)",
                   fontsize=9)
    ax_b.set_xticks(cv_d)
    ax_b.set_xticklabels([str(int(d)) for d in cv_d], rotation=45, ha="right", fontsize=7)
    ax_b.grid(True, alpha=0.3, linestyle="--")
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)

    fig3.tight_layout()
    out = os.path.join(out_dir, f"{prefix}_recruitment_cv.png")
    save_figure(fig3, out, dpi=150, bbox_inches="tight")
    plt.close(fig3)
    print(f"Saved: {out}")


def fig4_channel_violin(chan_rows, out_dir, prefix):
    """FIGURE 4 -- Per-channel firing rate distribution (violins)."""
    chan_by_div = defaultdict(list)
    for r in chan_rows:
        v = r.get("firing_rate_hz", "") or r.get("mean_firing_rate_hz", "")
        if v == "":
            continue
        try:
            chan_by_div[int(r["div"])].append(float(v))
        except (ValueError, KeyError):
            pass

    if not chan_by_div:
        print("Skipping channel violin: no channel-level data.")
        return

    fig4, ax4 = plt.subplots(figsize=(14, 6))
    div_list = sorted(chan_by_div.keys())
    positions = list(range(len(div_list)))

    grad = plt.colormaps["viridis"]
    parts = ax4.violinplot(
        [chan_by_div[d] for d in div_list],
        positions=positions,
        showmedians=True,
        showextrema=False,
        widths=0.7,
    )

    for i, pc in enumerate(parts["bodies"]):
        pc.set_facecolor(grad(i / max(len(div_list) - 1, 1)))
        pc.set_alpha(0.75)
    parts["cmedians"].set_color("black")
    parts["cmedians"].set_linewidth(1.5)

    ax4.set_xticks(positions)
    ax4.set_xticklabels([f"DIV{d}" for d in div_list], rotation=45, ha="right", fontsize=8)
    ax4.set_ylabel("Channel Firing Rate (Hz)", fontsize=10)
    ax4.set_title("Distribution of Per-Channel Firing Rates Across DIVs\n"
                  "(violin = density, line = median)", fontsize=11)
    ax4.grid(True, axis="y", alpha=0.3, linestyle="--")
    ax4.spines["top"].set_visible(False)
    ax4.spines["right"].set_visible(False)

    sm = plt.cm.ScalarMappable(cmap="viridis",
                                norm=mcolors.Normalize(vmin=min(div_list),
                                                       vmax=max(div_list)))
    sm.set_array([])
    cbar4 = fig4.colorbar(sm, ax=ax4, shrink=0.6, pad=0.02)
    cbar4.set_label("DIV", fontsize=9)

    fig4.tight_layout()
    out = os.path.join(out_dir, f"{prefix}_channel_violin.png")
    save_figure(fig4, out, dpi=150, bbox_inches="tight")
    plt.close(fig4)
    print(f"Saved: {out}")


def fig5_maturation_index(named_wells, out_dir, prefix):
    """FIGURE 5 -- Composite maturation index."""
    dx_mfr, means_mfr, stds_mfr, _ = per_div_stats("mean_channel_firing_rate_hz", named_wells)
    dx_ach, means_ach, stds_ach, _ = per_div_stats("active_channels", named_wells)

    if len(dx_mfr) == 0 or len(dx_ach) == 0:
        print("Skipping maturation index: insufficient data.")
        return

    norm_mfr = means_mfr / (np.nanmax(means_mfr) + 1e-9)
    norm_ach = means_ach / (np.nanmax(means_ach) + 1e-9)
    assert np.array_equal(dx_mfr, dx_ach), "DIV arrays must match"
    mat_idx = (norm_mfr + norm_ach) / 2

    fig5, ax5 = plt.subplots(figsize=(12, 5))
    ax5.plot(dx_mfr, norm_mfr, "o-", color="#e07b39", linewidth=2, markersize=6,
             label="Norm. Mean Firing Rate")
    ax5.plot(dx_ach, norm_ach, "s-", color="#3975e0", linewidth=2, markersize=6,
             label="Norm. Active Channel Fraction")
    ax5.fill_between(dx_mfr, norm_mfr, norm_ach, alpha=0.10, color="grey")
    ax5.plot(dx_mfr, mat_idx, "D-k", linewidth=2.5, markersize=7, zorder=6,
             label="Maturation Index (mean)")

    pk = int(np.argmax(mat_idx))
    ax5.annotate(f"Peak\nDIV{dx_mfr[pk]:.0f}",
                 xy=(dx_mfr[pk], mat_idx[pk]),
                 xytext=(dx_mfr[pk] + 3, mat_idx[pk] + 0.05),
                 arrowprops=dict(arrowstyle="->", color="black"),
                 fontsize=9)

    ax5.set_xlabel("Days in Vitro (DIV)", fontsize=11)
    ax5.set_ylabel("Normalised Score (0-1)", fontsize=11)
    ax5.set_title("Composite Maturation Index\n"
                  "(normalised firing rate + active channel fraction)", fontsize=11)
    ax5.set_xticks(dx_mfr)
    ax5.set_xticklabels([str(int(d)) for d in dx_mfr], rotation=45, ha="right", fontsize=8)
    ax5.set_ylim(0, 1.1)
    ax5.legend(fontsize=9, frameon=False)
    ax5.grid(True, alpha=0.3, linestyle="--")
    ax5.spines["top"].set_visible(False)
    ax5.spines["right"].set_visible(False)

    fig5.tight_layout()
    out = os.path.join(out_dir, f"{prefix}_composite_index.png")
    save_figure(fig5, out, dpi=150, bbox_inches="tight")
    plt.close(fig5)
    print(f"Saved: {out}")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Plot maturation trajectories from aggregated MEA summary CSVs."
    )
    parser.add_argument("--well-summary", required=True,
                        help="Path to aggregated well-level summary CSV.")
    parser.add_argument("--channel-summary", default=None,
                        help="Path to aggregated channel-level summary CSV (optional).")
    parser.add_argument("--output-dir", required=True,
                        help="Directory for output PNGs.")
    parser.add_argument("--prefix", default="maturation",
                        help="Filename prefix for output PNGs (default: maturation).")
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)

    # Load well summary
    rows = load_csv(args.well_summary)
    named_wells = [r for r in rows if r.get("well", "") not in ("NA", "")]
    real_wells = sorted(set(r["well"] for r in named_wells))
    all_divs = sorted(set(int(r["div"]) for r in rows))

    # Colour map: one colour per well
    cmap = plt.colormaps["tab10"]
    wcolor = {w: cmap(i / max(len(real_wells) - 1, 1))
              for i, w in enumerate(real_wells)}

    # Figures 1-3, 5 (well-level data)
    fig1_trajectory_4panel(named_wells, real_wells, all_divs, wcolor,
                           args.output_dir, args.prefix)
    fig2_firing_heatmap(named_wells, real_wells, all_divs,
                        args.output_dir, args.prefix)
    fig3_recruitment_cv(named_wells, real_wells, all_divs, wcolor,
                        args.output_dir, args.prefix)
    fig5_maturation_index(named_wells, args.output_dir, args.prefix)

    # Figure 4 (channel-level data, optional)
    if args.channel_summary:
        chan_rows = load_csv(args.channel_summary)
        fig4_channel_violin(chan_rows, args.output_dir, args.prefix)
    else:
        print("Skipping channel violin plot (no --channel-summary provided).")

    print(f"\nAll maturation trajectory figures written to: {args.output_dir}")


if __name__ == "__main__":
    main()
