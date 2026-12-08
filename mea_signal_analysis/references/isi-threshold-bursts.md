# AxIS ISI-Threshold Burst Detection

This note documents the fixed-threshold burst workflow in
[`scripts/detect_bursts_isi_threshold.py`](../scripts/detect_bursts_isi_threshold.py).
It is a second, independent detector alongside the adaptive log(ISI_N) detector in
[`detect_network_bursts.py`](../scripts/detect_network_bursts.py), and mirrors the
**Single Electrode Bursts** and **Network Bursts** panels of AxIS Navigator.

## Single-Electrode Burst (ISI Threshold method)

- Definition: for one electrode's time-sorted spikes, a burst is a maximal run in
  which every consecutive inter-spike interval is `<= se_max_isi_ms`.
- Acceptance: the run must contain at least `se_min_spikes` spikes.
- Defaults: `--se-max-isi-ms 100`, `--se-min-spikes 5` (AxIS panel defaults).
- Units/range: milliseconds for the threshold; reported burst bounds in seconds.

## Network Burst

- Definition: the same ISI-threshold run detection applied to the **pooled** well
  spike train (all electrodes merged, time-sorted), using `net_max_isi_ms` and
  `net_min_spikes`.
- Participation gate: a pooled run is accepted only when the number of distinct
  participating electrodes is `>= min_participation_pct` of the denominator.
- Denominator: active electrodes in the well by default; pass `--total-electrodes`
  (e.g. `16`) to use a fixed grid count instead.
- Defaults: `--net-max-isi-ms 100`, `--net-min-spikes 50`,
  `--min-participation-pct 35` (AxIS panel defaults).
- Gotcha: unlike the adaptive detector, no quantile is fit; thresholds are fixed,
  so results are directly comparable to AxIS Navigator exports under the same
  parameters.

## Per-Burst Metrics

- `start_s`, `end_s`, `duration_s` — first/last pooled spike of the burst and span.
- `n_spikes` — spikes in the burst (SiB in the AxIS figure).
- `n_channels`, `participation_pct` — distinct participating electrodes and their
  percentage of the denominator.
- `mean_rate_hz = n_spikes / duration_s`; `peak_rate_hz` from the minimum positive
  pooled ISI inside the burst.

## Well-Level Summary

- `total_spikes` (TS), `n_network_bursts` (NoB), `network_burst_rate_per_min`.
- `mean_duration_s` (DoB), `mean_spikes_in_burst` (SiB), `mean_participation_pct`.
- `mean_inter_burst_interval_s` (IBI) and `cv_inter_burst_interval`.
- `n_single_electrode_bursts`, `fraction_spikes_in_network_bursts`, `qc_reason`.

## Raster Overlay

`plot_axion_rasters_batch.py --overlay-bursts` shades each well's detected network
bursts behind the spikes (panel-C style boxes). It prefers a saved
`<recording_id>_isi_network_bursts.csv` when `--bursts-dir` is given, and otherwise
recomputes windows on the fly using the network parameters above (`--net-max-isi-ms`,
`--net-min-spikes`, `--min-participation-pct`, `--total-electrodes`). The detected
burst count is written to the raster subtitle and the `network_bursts` manifest
column. Overlay color/alpha are tunable via `--burst-color` / `--burst-alpha`.

## Canonical commands

```bash
python scripts/detect_bursts_isi_threshold.py `
  --input-csv "path\to\spikes.csv" `
  --output-dir "path\to\burst_out" `
  --se-max-isi-ms 100 --se-min-spikes 5 `
  --net-max-isi-ms 100 --net-min-spikes 50 --min-participation-pct 35

python scripts/plot_axion_rasters_batch.py `
  --input-dir "path\to\spike_csvs" `
  --output-dir "path\to\rasters" `
  --overlay-bursts --bursts-dir "path\to\burst_out"
```

## Primary outputs

- `<prefix>_isi_network_bursts.csv` — per network-burst events
- `<prefix>_isi_single_electrode_bursts.csv` — per single-electrode-burst events
- `<prefix>_isi_burst_well_summary.csv` — per-well burst summary
- `<prefix>_isi_burst_metadata.json` — parameters and algorithm note

## References

- AxIS Navigator user guide — Single Electrode Bursts (ISI Threshold) and Network
  Burst Detection parameter panels.
- This is a CSV-first reimplementation of the AxIS fixed-ISI method for spike-list
  exports; it does not read raw recordings.
```
