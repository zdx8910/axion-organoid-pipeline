# Detached Long-Running Jobs

Long STTC, surrogate, batch, and full-pipeline jobs should be launched detached
so the agent or terminal is not blocked while compute runs. The job writes
stdout/stderr to `run.log` and writes a small completion marker:

- `run_status.json`: machine-readable status, runtime, counts, and output paths.
- `run_summary.txt`: one-line human-readable summary.

Default recommendation for a powerful workstation is to process up to 10
recording CSV files at once with `--recording-jobs 10` and keep per-recording
STTC workers at `--sttc-n-jobs 1` to avoid process oversubscription.

Use the cross-platform launcher:

```bash
python scripts/launch_detached.py --output-dir outputs/full_run --progress-window -- python scripts/run_full_pipeline.py --input-dir data --output-root outputs/full_run --skip-existing --recording-jobs 10 --sttc-n-jobs 1
```

`--progress-window` opens a small Tkinter monitor window. The window polls
`pipeline_manifest.json`, `run_status.json`, and a short tail of `pipeline.log`;
it does not attach the agent to the running compute process.

Open or reopen the progress window for an existing run:

```bash
python scripts/monitor_pipeline_progress.py --output-dir outputs/full_run
```

Print a single text snapshot instead of opening a window:

```bash
python scripts/monitor_pipeline_progress.py --output-dir outputs/full_run --once
```

For STTC only:

```bash
python scripts/launch_detached.py --output-dir outputs/sttc --progress-window -- python scripts/compute_connectivity_sttc.py --input-csv data/DIV21_spike_list.csv --output-dir outputs/sttc --prefix DIV21 --lag-ms 50 --n-surrogates 100 --rng-seed 42 --skip-existing
```

For batch Stage 1 processing:

```bash
python scripts/launch_detached.py --output-dir outputs/batch --progress-window -- python scripts/batch_process_axion_spikes.py --input-dir data --output-dir outputs/batch --pattern "*_spike_list.csv" --recursive --skip-existing --n-jobs 10
```

If a folder contains more than 10 CSVs, `--recording-jobs 10` still runs only
10 recordings concurrently and queues the rest. If each recording has unusually
large 64-electrode wells, reduce `--recording-jobs` or keep `--sttc-n-jobs 1`.

Bash users can launch the same way with `nohup`:

```bash
mkdir -p outputs/full_run
nohup python scripts/run_full_pipeline.py --input-dir data --output-root outputs/full_run --skip-existing > outputs/full_run/run.log 2>&1 &
echo "started PID $!"
```

When checking results later, read `run_status.json` or `run_summary.txt` first.
Do not stream the full log or large CSVs into a chat; inspect only headers and
specific rows when needed.

Agent rule: after launching a detached heavy job, report the PID, log path, and
status path, plus the progress-window PID when requested, then end the turn. Do
not poll, tail, or wait unless the user asks for a later status check.
