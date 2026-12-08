# Axion Spike CSV Notes

## Purpose

Define expected input shape and QC checks for CSV-first MEA analysis.

## Required Conceptual Fields

The processing script needs these concepts and supports common aliases.

- Time in seconds: `Time (s)`, `Time`, `Timestamp`, `Spike Time`, `SpikeTime`, `time_s`
- Electrode/channel identity: `Electrode`, `Channel`, `Electrode Name`, `Channel Label`

Optional:

- Well identity: `Well`, `Well Label`, `Well ID`, `WellName`

If well is missing, the script assigns `NA`.

## Metrics Definitions

- `duration_s = max(time) - min(time)` for the grouping level
- `firing_rate_hz = spike_count / duration_s` when duration is greater than 0, else 0
- Channel summary groups by `(well, electrode)`
- Well summary groups by `well`
- `mean_channel_firing_rate_hz` is the arithmetic mean of channel-level firing rates in that well

## QC Checklist

- Confirm row count is plausible for experiment length and expected activity.
- Check for wells or channels with zero spikes.
- Check for very short durations that can inflate rates.
- Compare well-level and mean channel-level rates for consistency.

## Longitudinal Maturation Metrics

When analysing multiple DIV time-points, the maturation scripts compute these derived metrics from the well and channel summaries.

### Phase Segmentation

The recording series is automatically segmented into three maturation phases based on mean firing rate (MFR) trajectory:

| Phase | Definition | Biological interpretation |
|---|---|---|
| Growth | Baseline → peak MFR | Synaptogenesis-driven recruitment of electrodes and increasing firing |
| Pruning / Rebalancing | Peak MFR → trough post-peak | Inhibitory circuit maturation, synaptic pruning |
| Plateau | Trough → end of series | Homeostatic equilibrium, stable network activity |

Peak and trough are identified as the global maximum and subsequent minimum of the population mean MFR across DIVs.

### Per-DIV Metrics

| Metric | Definition |
|---|---|
| MFR fold-change | `MFR(DIV_n) / MFR(DIV_{n-1})` between consecutive sessions. Values > 1 indicate growth; < 1 indicate decline. |
| Active electrode fraction (%) | `active_channels / max_active_channels × 100`. Tracks network recruitment over time. |
| Recruitment milestones | DIV at which 50% and 80% electrode recruitment is first reached. |
| Inter-well CV | `std(MFR) / mean(MFR)` across wells at each DIV. Lower values indicate more homogeneous network development. |
| Plateau CV | CV of MFR across DIVs within the plateau phase. < 0.2 = stable; 0.2–0.4 = moderate; > 0.4 = variable. |

### Channel Distribution Metrics

Computed from per-channel firing rates at each DIV.

| Metric | Definition |
|---|---|
| % silent channels | Fraction of channels with firing rate < 0.05 Hz. Tracks electrode dropout or quiescence. |
| Median firing rate | Robust central tendency (less sensitive to outliers than the mean). |
| IQR (Q25–Q75) | Spread of the middle 50% of channel firing rates. |
| Skewness (Fisher) | `mean(((x - mean) / std)³)`. Positive skew indicates a long right tail (few highly active channels). Decreasing skew over time suggests more uniform network participation. |
| Gini index | Inequality of firing rates across channels (0 = perfectly equal, 1 = one channel dominates). Computed as `(2 × Σ(i × x_sorted_i)) / (n × Σ(x_sorted_i)) - (n+1)/n`. Decreasing Gini over maturation suggests more democratic network activity. |

### Well Dominance

At each DIV, wells are ranked by MFR. The most frequently top-ranked well is reported, along with stacked bar charts showing each well's fractional contribution to total network activity over time.

## CSV-First Scope

This skill intentionally does not parse raw Axion recordings or rerun spike detection. Use this when Axion spike export is trusted and the immediate goal is downstream metrics and visualization-ready tables.

---

## Axion Neural Metric Tool — Full Metric Reference

*Source: Axion Biosystems Neural Metric Tool – Metric Definitions, Version 4, September 2022*

---

### Activity Metrics

| Metric | Definition |
|---|---|
| Number of Spikes | Total number of spikes over the duration of the analysis. |
| Mean Firing Rate | Total number of spikes divided by the duration of the analysis, in Hz. |
| ISI Coefficient of Variation | CoV (std/mean) of the inter-spike interval for active electrodes (activity > minimum spike rate). 0 = perfectly regular; >1 = bursting. Within a burst, ISIs are small; between bursts they are large, increasing the std. |
| Network ISI Coefficient of Variation | CoV (std/mean) of the ISI for all spikes across all electrodes in a well. Measures network-wide spike regularity. 0 = perfectly regular; >1 = network bursting. |
| Fano Factor | Variance of spike counts across 6-second bins divided by the mean spike count in those bins (Becchetti et al 2012). Computed per active electrode, then averaged across active electrodes for a well-wide value. Active electrodes are those with activity > minimum spike rate. An evoked Fano factor is also provided. |
| Number of Active Electrodes | Number of electrodes with activity greater than the minimum spike rate set in Analysis Parameters. |
| Weighted Mean Firing Rate | Mean firing rate computed using only active electrodes (activity > minimum spike rate). |

---

### Electrode Burst Metrics

Single-electrode burst metrics. Where pooled across bursts, the statistic (Avg, Median, Std, MAD) follows the dash (e.g., *Burst Duration – Avg*). Well averages are first computed per electrode, then pooled across electrodes.

| Metric | Definition |
|---|---|
| Number of Bursts | Total single-electrode bursts over the analysis duration. For a well: total across all electrodes. |
| Number of Bursting Electrodes | Electrodes within the well with bursts/minute greater than the burst electrode criterion. |
| Burst Duration | Average time from first to last spike in a single-electrode burst. Per electrode: average across bursts. Per well: average across electrode averages. Longer bursts indicate more excitation / less inhibition. |
| Number of Spikes per Burst | Average spike count in a single-electrode burst. Per electrode: average across bursts. Per well: average across electrode averages. |
| Mean ISI within Burst | Mean ISI for spikes within a single-electrode burst. Per electrode: average across burst means. Per well: average across electrode averages. Smaller values = more intense bursts. |
| Median ISI within Burst | Median ISI for spikes within a single-electrode burst. Per electrode: average across burst medians. Per well: average across electrode averages. |
| Median/Mean ISI within Burst | Ratio of median to mean ISI within single-electrode bursts. Values near 1 = symmetric ISI distribution. Per electrode: average across burst ratios. Per well: average across electrode averages. |
| Inter-Burst Interval (IBI) | Average time between the starts of single-electrode bursts. Per electrode: average across bursts. Per well: average across electrode averages. |
| Burst Frequency | Total single-electrode bursts divided by analysis duration, in Hz. Per well: average across electrode burst frequencies. |
| Normalized Duration IQR | Interquartile range of single-electrode burst durations. Measures burst duration regularity; small = consistent durations, large = variable durations. Per well: average across electrode IQRs. |
| IBI Coefficient of Variation | CoV (std/mean) of the inter-burst interval. Measures single-electrode burst regularity. Per well: average across electrode IBI CoVs. |
| Burst Percentage | Spikes inside single-electrode bursts divided by total spikes × 100. Per well: average across electrode burst percentages. |

---

### Network Burst Metrics

Network bursts are near-synchronous spiking events across multiple electrodes in a well. All metrics apply well-wide. Well averages pool across network bursts.

| Metric | Definition |
|---|---|
| Network Bursts Ignored Flag | Indicates whether network bursts were ignored for this well. 1 = ignored; 0 = included. |
| Number of Network Bursts | Total network bursts over the analysis duration. |
| Network Burst Frequency | Total network bursts divided by analysis duration, in Hz. |
| Network Burst Duration | Average time from first to last spike in a network burst. Longer = more excitation / less inhibition. |
| Number of Spikes per Network Burst | Average spike count in a network burst. |
| Mean ISI within Network Burst | Average of the mean ISIs within network bursts. |
| Median ISI within Network Burst | Average of the median ISIs within network bursts. |
| Median/Mean ISI within Network Burst | Average of the median/mean ISI ratio within network bursts. Values near 1 = symmetric ISI distribution. |
| ISI CoV within Network Burst | Average across network bursts of the ISI CoV (std/mean of ISI) within each burst. |
| Number of Electrodes Participating in Burst | Average number of electrodes with activity during a network burst. |
| Number of Spikes per Network Burst per Channel | Average across network bursts of (spikes in burst ÷ electrodes participating in that burst). |
| Network Burst Percentage | Spikes in network bursts divided by total spikes × 100. |
| Network IBI Coefficient of Variation | CoV (std/mean) of the inter-network-burst interval. Small = regular rhythmic bursting; large = sporadic bursting. |
| Network Normalized Duration IQR | IQR of network burst durations. Small = consistent durations; large = variable durations. |

---

### Synchrony Metrics

Synchrony is computed via cross-correlation between electrode pairs, pooled across all pairwise combinations in a well (Halliday et al 2006). Normalized cross-correlation removes effects of spiking regularity. Tall, sharp correlograms = high synchrony; short, wide correlograms = low synchrony.

Formula: `Cxy / sqrt(Cxx * Cyy)  ~  synchrony / regularity`

| Metric | Definition |
|---|---|
| Area Under Normalized Cross-Correlation | Area under the well-wide pooled inter-electrode cross-correlation normalized to auto-correlations. Higher = greater synchrony. |
| Area Under Cross-Correlation | Area under the well-wide pooled inter-electrode cross-correlation (not normalized). |
| Full Width at Half Height of Normalized Cross-Correlation | X-axis distance from left to right half-height of the normalized cross-correlogram. Higher = wider correlogram (less synchrony); lower = taller correlogram (greater synchrony). |
| Full Width at Half Height of Cross-Correlation | Same as above but for the unnormalized cross-correlogram. |
| Synchrony Index | Unitless synchrony measure between 0 and 1 (Paiva et al 2010). Values closer to 1 = higher synchrony. |
| Kreuz SPIKE Distance | 1 − Kreuz SPIKE distance (Kreuz et al 2013). 1 = perfect synchrony; 0 = perfect asynchrony. Computed using one previous and one subsequent spike per reference spike. Time window varies with local firing rate. Tracks instantaneous clustering without skew from individual electrode ISI. |

---

### Evoked Metrics

Metrics for stimulation experiments. Spikes are counted within the time window defined in Stimulation Parameters.

| Metric | Definition |
|---|---|
| Number of Trials | Number of stimulation events used for analysis. |
| Evoked Spike Count | Average across trials of spikes detected across active electrodes in the well during the evoked response window. Measures response magnitude. |
| Evoked Response Probability | Number of trials that evoked at least one spike divided by total trials. Measures response reliability. |
| Evoked First Spike Latency | Average across trials of the time between stimulation event and first post-stimulus spike in the well. |
| Evoked Jitter | Standard deviation across trials of the time from stimulation to first post-stimulus spike. Lower = more consistent responses. |
| Evoked CoV² | Square of the CoV (std/mean) of the ISI during the evoked response window, averaged across trials. Measures spike timing regularity during evoked responses. |
| Evoked Fano Factor | Variance of spike count across trials divided by mean spike count across trials (Becchetti et al 2012), per active electrode. Well-wide value uses pooled spikes from all active electrodes. Measures variability of evoked response magnitude. |

---

### Average Network Burst Metrics

| Metric | Definition |
|---|---|
| Start Electrode | The electrode that most commonly contributes the first spike to network bursts. |
| Percent Bursts with Start Electrode | Percentage of network bursts that begin with a spike from the Start Electrode. |
| Burst Peak (Max Spikes per sec) | Maximum spikes per second in the average network burst histogram, divided by bin size. |
| Time to Burst Peak (ms) | Time from the start of the average network burst to its peak. |
| Avg Network Burst CoV² | Square of the CoV (std/mean) of the ISI within the average network burst time window. Measures spike timing regularity during network bursts. |
| Avg Network Burst Fano Factor | Variance of spike count across network bursts divided by mean spike count across network bursts (Becchetti et al 2012), per active electrode. Measures spike count variability across network bursts. |

---

### Viability Metrics

| Metric | Definition |
|---|---|
| Resistance (kOhms) | Measure of viable cell coverage over the electrode. Higher values = more intact cells attached. Per well: average across electrodes. Uncovered CytoView MEA electrodes in media: 8–12 kOhms; post-cell-death debris: 15–18 kOhms. |
| Number of Covered Electrodes | Total electrodes in the well with resistance > Covered Electrode Threshold (default 18 kOhms). |
| Weighted Mean Resistance (kOhms) | Mean resistance across covered electrodes only (resistance > Covered Electrode Threshold). |
| Resistance – Std (kOhms) | Standard deviation of resistance across electrodes in the well. |
| Resistance – Median (kOhms) | Median resistance across electrodes in the well. |
| Resistance – MAD (kOhms) | Median absolute deviation of resistance across electrodes in the well. |

## Canonical commands

Single recording:

```bash
python scripts/process_axion_spikes_csv.py `
  --input "path\\to\\spikes.csv" `
  --output-dir "path\\to\\analysis_out" `
  --prefix "experiment_01"
```

Batch (one folder of spike CSVs, writes one shared output directory and a `batch_manifest.csv`):

```bash
python scripts/batch_process_axion_spikes.py `
  --input-dir "path\\to\\spike_csvs" `
  --pattern "*_spike_list*.csv" `
  --output-dir "path\\to\\analysis_out" `
  --recursive `
  --skip-existing
```

Aggregate per-recording summaries into a combined well/channel table:

```bash
python scripts/aggregate_axion_summaries.py `
  --summary-dir "path\\to\\analysis_out" `
  --prefix "combined" `
  --min-active-channels 4 `
  --min-duration-s 300 `
  --outlier-z-threshold 3.5 `
  --min-outlier-delta-hz 2 `
  --min-wells-for-outlier 8
```

## Primary outputs

Per recording:

- `<prefix>_channel_summary.csv`
- `<prefix>_well_summary.csv`
- `<prefix>_run_metadata.json`
- `<prefix>_input_metadata.json`

After aggregation:

- `<prefix>_well_summary.csv`
- `<prefix>_channel_summary.csv`
- `<prefix>_recording_manifest.csv`

QC flag columns on the combined well summary: `qc_low_active_channels`, `qc_short_duration`, `qc_outlier_rate`, `qc_status`, `qc_reasons`.

## Expected input columns

Accept common aliases for these conceptual fields:

- time: `Time (s)`, `Time`, `Timestamp`, `Spike Time`, `SpikeTime`, `time_s`
- electrode/channel: `Electrode`, `Channel`, `Electrode Name`, `Channel Label`
- optional well: `Well`, `Well Label`, `Well ID`, `WellName`

Aliases are mapped automatically. If a required field is missing, the script stops with a clear error.
