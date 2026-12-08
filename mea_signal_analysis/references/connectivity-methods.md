# Stage 3 — Functional connectivity (coincidence & cross-correlation)

Coincidence and cross-correlation share the same script (`compute_axion_connectivity.py`) and write a compatible edge table. STTC has a separate reference: [sttc-thresholding.md](sttc-thresholding.md).

All Stage 3 methods write a shared edge schema with columns: `recording_id`, `div`, `well`, `source`, `target`, `method`, `weight`. This lets Stage 4 consume any of them interchangeably.

## Stage 3a — Coincidence

Within-well, lag-windowed coincidence count, normalized by the geometric mean of per-electrode spike counts. Fastest of the three methods; good default for a first pass.

Canonical command:

```bash
python scripts/compute_axion_connectivity.py `
  --input-csv "path\\to\\spikes.csv" `
  --output-dir "path\\to\\connectivity_out" `
  --prefix "div72_run01" `
  --methods "coincidence" `
  --lag-ms 50 `
  --min-weight 0.01
```

Alternative entry point (operates on the well-summary tables produced by Stage 1):

```bash
python scripts/compute_connectivity_from_spikes.py `
  --input-csv "path\\to\\spikes.csv" `
  --output-dir "path\\to\\connectivity_out" `
  --prefix "div72_run01"
```

## Stage 3b — Cross-correlation

Lag-binned cross-correlation peak, normalized to the per-pair autocorrelation. Use this when timing of inter-electrode coordination matters more than count of co-firing windows.

Canonical command:

```bash
python scripts/compute_axion_connectivity.py `
  --input-csv "path\\to\\spikes.csv" `
  --output-dir "path\\to\\connectivity_out" `
  --prefix "div72_run01" `
  --methods "cross_correlation" `
  --bin-ms 10 `
  --min-weight 0.01
```

## Both methods at once

```bash
python scripts/compute_axion_connectivity.py `
  --input-csv "path\\to\\spikes.csv" `
  --output-dir "path\\to\\connectivity_out" `
  --prefix "div72_run01" `
  --methods "coincidence,cross_correlation" `
  --lag-ms 50 `
  --bin-ms 10 `
  --min-weight 0.01
```

## Primary outputs

- `<prefix>_connectivity_edges.csv`
- `<prefix>_connectivity_metadata.json`

When `--methods` includes more than one method, rows are stacked in the same edges CSV with the `method` column distinguishing them.

## Notes

- Edges are unordered (undirected) — pairs are written once per well with `source < target` lexicographically.
- Silent electrodes (zero spikes in the recording) are excluded from the edge table; for full well-layout plots that show them as zero-degree nodes, see [auxiliary-workflows.md](auxiliary-workflows.md).
- `--min-weight` is applied after normalization; lowering it produces denser graphs but slows Stage 4.
- Both methods are deterministic given the input; no RNG seed is required.
