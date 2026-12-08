# Sliding-Window Network Dynamics

`compute_sliding_window_networks.py` computes STTC networks in overlapping windows, thresholds by fixed density, and clusters window-level feature vectors into neutral state labels.

Canonical command:

```bash
python scripts/compute_sliding_window_networks.py --spike-csv data/DIV21_spike_list.csv --output-dir outputs/advanced --prefix DIV21 --window-size-s 60 --step-size-s 20 --lag-ms 50 --min-spikes-per-train 10 --min-active-electrodes 4 --density 0.15 --random-seed 42
python scripts/plot_sliding_window_states.py --metrics-csv outputs/advanced/DIV21_sliding_window_metrics.csv --output-dir figures/advanced --prefix DIV21
```

Outputs:

- `<prefix>_sliding_window_metrics.csv`
- `<prefix>_sliding_window_states.csv`
- `<prefix>_sliding_window_edges.csv`
- `<prefix>_sliding_window_metadata.json`

State labels are descriptive summaries of observed features. `synchronized_state_candidate` flags high firing-rate, dense, highly recruited, efficient, low-modularity windows. This is not a seizure diagnosis.

Window size, step size, active-electrode thresholds, and STTC lag materially affect the result. Always report these parameters and run sensitivity checks for low-firing or noisy recordings.
