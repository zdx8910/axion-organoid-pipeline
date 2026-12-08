# STTC Connectivity And Probabilistic Thresholding

This note documents the STTC workflow used by [`scripts/compute_connectivity_sttc.py`](../scripts/compute_connectivity_sttc.py).

## STTC Definition

- Definition: `STTC = 0.5 * ((P_a - T_b)/(1 - P_a*T_b) + (P_b - T_a)/(1 - P_b*T_a))`.
- Source: direct implementation of the Cutts and Eglen definition.
- Units/range: unitless, typically `-1..1`.
- Gotcha: STTC is designed to reduce firing-rate bias relative to simple coincidence counts, but it still depends on the lag window `dt`.

## P Terms

- Definition: `P_a` is the fraction of spikes in train `a` that fall within `±dt` of any spike in train `b`; `P_b` is defined symmetrically.
- Implementation: numpy `searchsorted` over sorted spike trains.
- Units/range: fractions `0..1`.
- Gotcha: if a train has no spikes after filtering, the implementation returns `0`.

## T Terms

- Definition: `T_a` and `T_b` are the fractions of the recording covered by the union of `±dt` windows around each spike.
- Implementation: clipped window union length divided by recording duration.
- Units/range: fractions `0..1`.
- Gotcha: overlapping windows are merged before coverage is measured, so dense trains do not over-count covered time.

## Edge Cases

- Definition: degenerate fractions are stabilized when the denominator is effectively zero.
- Implementation: if `|1 - P*T| < 1e-9`, the corresponding term is set to `0`; any `0/0` case is therefore forced to `0`.
- Units/range: unitless.
- Gotcha: this keeps the computation deterministic and avoids numerical blow-ups in tiny synthetic recordings.

## Circular-Shift Surrogates

- Definition: one train in each pair is circularly shifted by a random offset before recomputing STTC, producing a null distribution.
- Implementation: default `--n-surrogates 100`, offset sampled with `--rng-seed` and constrained to be at least `1 s` when the recording is long enough.
- Optimization: the default surrogate path reuses the unshifted source train's precomputed tiling fraction, while recomputing the shifted target train's tiling fraction after circular wraparound and boundary clipping. Pass `--reference-surrogates` to force the preserved original per-surrogate `compute_sttc` loop for benchmarks or equivalence checks.
- Units/range: surrogate STTC scores.
- Gotcha: circular shifting preserves per-train rate structure while breaking fine-time synchrony, which makes it a useful null for co-firing significance.

## Probabilistic Thresholding

- Definition: an observed edge is kept only if its STTC exceeds the `(1 - alpha)` quantile of the surrogate null.
- Implementation: default `alpha = 0.01`; rows are written for all evaluated edges with a boolean `kept` column.
- Units/range: threshold on the STTC scale.
- Gotcha: downstream graph scripts should filter to `kept == True` when that column is present.

## Multiple Comparisons

- Definition: optional Benjamini-Hochberg control across all edges within a well.
- Implementation: enable with `--bh-fdr`; default behavior is per-edge alpha thresholding.
- Units/range: adjusted `p_bh` values in `0..1`.
- Gotcha: for publication-grade inference, increase the number of surrogates substantially beyond the default `100`.

## References

- Cutts CS, Eglen SJ. 2014. Detecting pairwise correlations in spike trains: an objective comparison of methods and application to the study of retinal waves. *Journal of Neuroscience*.
- Circular-shift nulls are widely used because they preserve coarse rate structure while disrupting precise spike-time alignment.

## Canonical command

The literal `method` value emitted is `sttc`, so downstream Stage 4 code can pick it up with `--methods sttc`.

```bash
python scripts/compute_connectivity_sttc.py `
  --input-csv "path\\to\\spikes.csv" `
  --output-dir "path\\to\\connectivity_out" `
  --prefix "div72_run01" `
  --lag-ms 50 `
  --n-surrogates 100 `
  --alpha 0.01 `
  --rng-seed 42 `
  --n-jobs 1 `
  --pair-jobs 1 `
  --min-spikes-per-train 50
```

Add `--bh-fdr` to also compute Benjamini–Hochberg-adjusted p-values.
Use `--n-jobs` for well-level process parallelism and `--pair-jobs` only for
low-well-count/high-electrode workloads where pair-level work dominates.

Benchmark reference vs optimized surrogate scoring on a real recording:

```bash
python scripts/benchmark_sttc_surrogates.py `
  --input-csv "path\\to\\spikes.csv" `
  --output-dir "path\\to\\sttc_benchmark" `
  --lag-ms 50 `
  --n-surrogates 100 `
  --rng-seed 42
```

Check deterministic reference/optimized equivalence without experimental data:

```bash
python scripts/test_sttc_surrogate_equivalence.py
```

## Primary outputs

- `<prefix>_connectivity.csv`
- `<prefix>_connectivity_metadata.json`

STTC-specific columns on the edge table:

- `p_value` — surrogate-based right-tail p
- `p_bh` — Benjamini–Hochberg adjusted, present only when `--bh-fdr` is enabled
- `null_threshold` — STTC value at the surrogate distribution's `1 − alpha` quantile
- `kept` — boolean: edge passes the threshold (Stage 4 filters to `kept == True`)
