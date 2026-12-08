# Developmental Raincloud Panels (C-H)

This note documents the six-panel developmental raincloud figure used by [`scripts/plot_developmental_raincloud.py`](../scripts/plot_developmental_raincloud.py).

## Panel C - Active Electrodes

- Definition: active electrodes detected in each well at a given DIV.
- Units/range: count, typically `0..electrodes_per_well`.
- Expected developmental direction: increases during recruitment, then plateaus.
- Gotcha: significance stars are BH-corrected pairwise Mann-Whitney comparisons across DIV groups.

## Panel D - Mean Firing Rate

- Definition: per-well mean firing rate in Hz, using the longitudinal well summary.
- Units/range: Hz.
- Expected developmental direction: typically rises during maturation, then stabilizes or reorganizes.
- Gotcha: values depend on the firing-summary alias mapping used in the developmental joiner.

## Panel E - Fraction Of Spikes In Network Bursts

- Definition: fraction of pooled well spikes that fall inside detected network-burst windows.
- Units/range: fraction `0..1`.
- Expected developmental direction: often increases as coordinated bursting emerges.
- Gotcha: this depends on the pooled burst detector thresholds used upstream.

## Panel F - Network Bursts Per Minute

- Definition: number of accepted network bursts per minute of recording.
- Units/range: bursts/min.
- Expected developmental direction: often increases during network organization, then may plateau.
- Gotcha: sparse wells can legitimately have `NaN` or low counts and are still shown as scatter if data exist.

## Panel G - Mean ISI Within Bursts

- Definition: mean inter-spike interval in milliseconds for consecutive pooled spikes that both lie inside the same burst.
- Units/range: milliseconds.
- Expected developmental direction: often decreases as bursts become denser and faster.
- Gotcha: low values indicate tighter within-burst spike packing, not necessarily higher tonic firing outside bursts.

## Panel H - Mean ISI Outside Bursts

- Definition: mean inter-spike interval in milliseconds for consecutive pooled spikes that both lie outside all bursts.
- Units/range: milliseconds.
- Expected developmental direction: often stays higher than within-burst ISI and may decrease modestly with maturation.
- Gotcha: this metric can be noisy in wells where most spikes are burst-bound.

## Significance Overlay

- Definition: pairwise two-sided Mann-Whitney U tests between DIV groups within each panel.
- Implementation: Benjamini-Hochberg correction is applied within each panel; only corrected pairs below `--alpha` receive brackets and stars.
- Units/range: corrected `p_bh` values plus `*`, `**`, `***`.
- Gotcha: groups with fewer than 3 wells are still plotted but excluded from inferential brackets and flagged in the stats CSV.

## Canonical commands

### Longitudinal trajectories (4-panel + 8-panel deep-dive)

```bash
python scripts/plot_maturation_trajectories.py `
  --well-summary "path\\to\\maturation_combined_well_summary.csv" `
  --channel-summary "path\\to\\maturation_combined_channel_summary.csv" `
  --output-dir "path\\to\\plots" `
  --prefix "maturation"

python scripts/plot_maturation_deep_dive.py `
  --well-summary "path\\to\\maturation_combined_well_summary.csv" `
  --channel-summary "path\\to\\maturation_combined_channel_summary.csv" `
  --output-dir "path\\to\\plots" `
  --prefix "maturation"
```

Trajectory outputs:

- `<prefix>_trajectory_4panel.png`
- `<prefix>_firing_heatmap.png`
- `<prefix>_recruitment_cv.png`
- `<prefix>_channel_violin.png`
- `<prefix>_composite_index.png`
- `<prefix>_deep_dive_8panel.png`
- `<prefix>_summary.json`

### Developmental raincloud panels (C–H)

Publication-style six-panel summary of developmental changes in activity, burst engagement, and within/outside-burst timing across DIV groups.

```bash
python scripts/build_developmental_metrics_longitudinal.py `
  --well-summary "path\\to\\maturation_well_summary.csv" `
  --burst-summary "path\\to\\maturation_burst_well_summary_longitudinal.csv" `
  --output-csv "path\\to\\developmental_metrics_longitudinal.csv"

python scripts/plot_developmental_raincloud.py `
  --metrics-csv "path\\to\\developmental_metrics_longitudinal.csv" `
  --output-dir "path\\to\\plots" `
  --prefix "maturation" `
  --alpha 0.05 `
  --dpi 220
```

Raincloud outputs:

- `<prefix>_developmental_raincloud.png`
- `<prefix>_developmental_raincloud.svg`
- `<prefix>_developmental_raincloud_stats.csv`
