# Network Burst Detection for MEA Spike CSVs

This note documents the pooled network-burst workflow used by [`scripts/detect_network_bursts.py`](../scripts/detect_network_bursts.py).

## Pooled Spike Train

- Definition: all spikes from active electrodes in one well are pooled into a single spike train and sorted by time.
- Source: Axion spike-list CSV, grouped by `well`.
- Units/range: seconds.
- Gotcha: this is a single-train approximation; it preserves well-level synchrony but does not model channel-specific burst onset explicitly.

## Rolling ISI_N

- Definition: `ISI_N(i) = t[i+N-1] - t[i]`, the interval spanned by `N` consecutive pooled spikes.
- Implementation: numpy rolling difference with default `N = 10`.
- Units/range: seconds, positive for non-duplicate timestamps.
- Gotcha: very small or zero intervals can appear in highly synchronous data, so the implementation guards log-space calculations by using only positive intervals.

## Burst Threshold

- Definition: candidate dense periods are the windows whose `log(ISI_N)` falls below a configurable lower-tail threshold.
- Implementation: lower-tail quantile in log-space via `--isi-n-threshold-quantile` (default `0.1`).
- Units/range: threshold is in log-seconds internally; reported burst boundaries are in seconds.
- Gotcha: this is a practical, deterministic approximation of a Bakkum-style pooled-burst detector rather than a full MEA-NAP burst implementation.

## Burst Start And End

- Definition: a network burst begins at the first spike of a dense `ISI_N` window and ends at the last spike of the merged dense-window run.
- Implementation: overlapping candidate windows are merged, then nearby windows are merged again when the inter-burst gap is below `--min-ibi-ms`.
- Units/range: seconds.
- Gotcha: short dense runs can be merged into a longer burst when the gap is very small by design.

## Burst Acceptance Filters

- Definition: a detected burst must involve at least `--min-channels` electrodes and at least `--min-spikes` spikes.
- Implementation: default `min_channels = 3`, `min_spikes = 50`.
- Units/range: counts.
- Gotcha: rejected candidates are dropped entirely rather than retained as weak bursts.

## Burst-Level Metrics

- Definition: per-burst outputs include start, end, duration, spike count, channel count, mean rate, and peak rate.
- Implementation: `mean_rate_hz = n_spikes / duration`; `peak_rate_hz` uses the minimum positive `ISI_N` inside the accepted burst.
- Units/range: seconds, counts, Hz.
- Gotcha: peak rate is an instantaneous pooled approximation, not a smoothed firing-rate estimate.

## Well-Level Summary

- Definition: burst count, burst rate per minute, mean duration, mean participating channels, mean peak rate, fraction of spikes in bursts, IBI CV, mean ISI within bursts, and mean ISI outside bursts for each well.
- Source: aggregation over accepted bursts within a well.
- Units/range: counts, Hz, seconds, milliseconds, unitless fractions/CV.
- Gotcha: wells with insufficient pooled spikes or active channels emit `NaN` summaries with a `qc_reason` instead of crashing.

## Mean ISI Within Bursts

- Definition: mean inter-spike interval in milliseconds between consecutive pooled spikes that both fall inside the same detected burst window.
- Source: consecutive pooled spike pairs within a single accepted burst.
- Units/range: milliseconds, positive when available.
- Gotcha: if fewer than two qualifying spikes exist within bursts, the metric is emitted as `NaN`.

## Mean ISI Outside Bursts

- Definition: mean inter-spike interval in milliseconds between consecutive pooled spikes that both fall outside every detected burst window.
- Source: consecutive pooled spike pairs in non-burst periods.
- Units/range: milliseconds, positive when available.
- Gotcha: if fewer than two qualifying spikes exist outside bursts, the metric is emitted as `NaN`.

## References

- Bakkum DJ et al. 2013. Parameters for burst detection. *PLoS ONE*.
- Dunn OJ. 1964. Multiple comparisons using rank sums. (for downstream group stats where burst metrics are compared).
- This implementation is a single-channel-pooled approximation of the MEA-NAP burst detector, intended for deterministic CSV-first workflows.

## Canonical commands

```bash
python scripts/detect_network_bursts.py `
  --input-csv "path\\to\\spikes.csv" `
  --output-dir "path\\to\\burst_out" `
  --prefix "div72_run01" `
  --isi-n 10 `
  --isi-n-threshold-quantile 0.1 `
  --min-channels 3 `
  --min-spikes 50 `
  --min-ibi-ms 100
```

## Primary outputs

- `<prefix>_network_bursts.csv` — per-burst events
- `<prefix>_burst_well_summary.csv` — per-well burst summary
- `<prefix>_burst_metadata.json` — parameters and per-well QC

Burst-well summary columns: `n_bursts`, `burst_rate_per_min`, `mean_burst_duration_s`, `mean_burst_n_channels`, `mean_burst_peak_rate_hz`, `fraction_spikes_in_bursts`, `cv_inter_burst_interval`, `qc_reason`.

Wells with insufficient spikes or active channels emit `NaN` summaries with a populated `qc_reason` instead of crashing.
