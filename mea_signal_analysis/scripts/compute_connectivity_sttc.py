#!/usr/bin/env python3
"""Compute STTC connectivity with circular-shift surrogate thresholding."""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Dict, List, Sequence

import numpy as np
import pandas as pd

from _run_status import write_run_status
from axion_layouts import (
    ELECTRODE_ALIASES,
    TIME_ALIASES,
    WELL_ALIASES,
    extract_div_number,
    infer_well_from_electrode,
    resolve_column,
    sanitize_recording_id,
    try_parse_float,
    well_sort_key,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Compute within-well STTC connectivity with surrogate thresholding")
    parser.add_argument("--input-csv", required=True, help="Input Axion spike-list CSV")
    parser.add_argument("--output-dir", required=True, help="Directory for STTC outputs")
    parser.add_argument("--prefix", help="Output prefix (default: derived from input filename)")
    parser.add_argument("--skip-existing", action="store_true", help="Skip STTC computation when output CSV and metadata already exist")
    parser.add_argument("--lag-ms", type=float, default=50.0, help="STTC coincidence lag in milliseconds")
    parser.add_argument("--n-surrogates", type=int, default=100, help="Number of circular-shift surrogates per edge")
    parser.add_argument("--alpha", type=float, default=0.01, help="Per-edge alpha threshold")
    parser.add_argument("--rng-seed", type=int, default=42, help="Root RNG seed for surrogate shifts")
    parser.add_argument("--wells", help="Optional comma-separated well subset")
    parser.add_argument("--min-spikes-per-train", type=int, default=50, help="Minimum spikes required for each train")
    parser.add_argument("--n-jobs", type=int, default=1, help="Worker processes for per-well STTC computation (default: 1)")
    parser.add_argument("--pair-jobs", type=int, default=1, help="Optional worker processes within each well over electrode pairs (default: 1)")
    parser.add_argument("--chunksize", type=int, default=1, help="Chunksize for ProcessPoolExecutor.map (default: 1)")
    parser.add_argument("--benchmark", action="store_true", help="Record timing breakdowns in metadata")
    parser.add_argument("--reference-surrogates", action="store_true", help="Use the original per-surrogate compute_sttc loop for benchmarking/equivalence checks")
    parser.add_argument("--vectorise-surrogates", action="store_true", help="Generate and shift all surrogate spike trains in one vectorised batch")
    parser.add_argument("--vectorized-surrogates", dest="vectorise_surrogates", action="store_true", help="Alias for --vectorise-surrogates")
    parser.add_argument("--no-parallel", action="store_true", help="Force STTC to run inline even when --n-jobs > 1")
    parser.add_argument("--bh-fdr", action="store_true", help="Apply Benjamini-Hochberg within each well across edges")
    parser.add_argument("--encoding", default="utf-8-sig", help="CSV encoding")
    args = parser.parse_args()

    if args.n_surrogates < 1:
        raise ValueError("--n-surrogates must be >= 1")
    if args.chunksize < 1:
        raise ValueError("--chunksize must be >= 1")
    if args.n_jobs < -1:
        raise ValueError("--n-jobs must be >= 1, or 0 / -1 for all cores")
    if args.pair_jobs < 1:
        raise ValueError("--pair-jobs must be >= 1")
    return args


def parse_subset(raw: str | None) -> set[str] | None:
    if not raw:
        return None
    values = {token.strip().upper() for token in raw.split(",") if token.strip()}
    return values or None


def resolve_n_jobs(raw: int, no_parallel: bool, task_count: int) -> int:
    if no_parallel or task_count <= 1:
        return 1
    if raw in {0, -1}:
        return max(1, min(os.cpu_count() or 1, task_count))
    return max(1, min(int(raw), task_count))


def bh_adjust(p_values: Sequence[float]) -> np.ndarray:
    array = np.asarray(p_values, dtype=float)
    n = array.size
    if n == 0:
        return array
    order = np.argsort(array)
    ranked = array[order]
    adjusted = np.empty_like(ranked)
    running = 1.0
    for idx in range(n - 1, -1, -1):
        rank = idx + 1
        candidate = ranked[idx] * n / rank
        running = min(running, candidate)
        adjusted[idx] = running
    out = np.empty_like(adjusted)
    out[order] = np.clip(adjusted, 0.0, 1.0)
    return out


def load_spikes(path: Path, encoding: str, well_filter: set[str] | None) -> tuple[Dict[str, Dict[str, np.ndarray]], str, int | None]:
    grouped: Dict[str, Dict[str, List[float]]] = {}
    with path.open("r", encoding=encoding, newline="") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames:
            raise ValueError("Spike CSV is empty.")

        time_col = resolve_column(reader.fieldnames, TIME_ALIASES, required=True)
        electrode_col = resolve_column(reader.fieldnames, ELECTRODE_ALIASES, required=True)
        well_col = resolve_column(reader.fieldnames, WELL_ALIASES, required=False)

        for row in reader:
            time_s = try_parse_float(str(row.get(time_col, "")).strip())
            if time_s is None:
                continue
            electrode = str(row.get(electrode_col, "")).strip()
            if not electrode:
                continue
            well = str(row.get(well_col, "")).strip().upper() if well_col else ""
            if not well:
                inferred = infer_well_from_electrode(electrode)
                well = inferred.upper() if inferred else ""
            if not well:
                continue
            if well_filter is not None and well not in well_filter:
                continue
            grouped.setdefault(well, {}).setdefault(electrode, []).append(float(time_s))

    if not grouped:
        raise ValueError("No usable spike rows remain after filtering.")

    spikes_by_well: Dict[str, Dict[str, np.ndarray]] = {}
    for well, trains in grouped.items():
        spikes_by_well[well] = {}
        for electrode, values in trains.items():
            spikes_by_well[well][electrode] = np.asarray(sorted(values), dtype=float)

    prefix = sanitize_recording_id(path.name)
    div_number = extract_div_number(prefix, path.name)
    return spikes_by_well, prefix, div_number


def tiling_fraction(train: np.ndarray, dt_s: float, start_s: float, end_s: float) -> float:
    duration_s = max(0.0, end_s - start_s)
    if duration_s <= 0 or train.size == 0:
        return 0.0

    starts = np.clip(train - dt_s, start_s, end_s)
    ends = np.clip(train + dt_s, start_s, end_s)
    intervals = sorted(zip(starts.tolist(), ends.tolist()), key=lambda item: (item[0], item[1]))
    merged: List[tuple[float, float]] = []
    for left, right in intervals:
        if not merged or left > merged[-1][1]:
            merged.append((left, right))
        else:
            merged[-1] = (merged[-1][0], max(merged[-1][1], right))
    covered = sum(max(0.0, right - left) for left, right in merged)
    return float(min(1.0, covered / duration_s))


def fraction_spikes_with_neighbors(source: np.ndarray, target: np.ndarray, dt_s: float) -> float:
    if source.size == 0 or target.size == 0:
        return 0.0
    left_indices = np.searchsorted(target, source - dt_s, side="left")
    right_indices = np.searchsorted(target, source + dt_s, side="right")
    has_neighbor = right_indices > left_indices
    return float(np.mean(has_neighbor)) if has_neighbor.size else 0.0


def compute_sttc(train_a: np.ndarray, train_b: np.ndarray, dt_s: float, start_s: float, end_s: float) -> float:
    if train_a.size == 0 or train_b.size == 0 or end_s <= start_s:
        return 0.0

    p_a = fraction_spikes_with_neighbors(train_a, train_b, dt_s)
    p_b = fraction_spikes_with_neighbors(train_b, train_a, dt_s)
    t_a = tiling_fraction(train_a, dt_s, start_s, end_s)
    t_b = tiling_fraction(train_b, dt_s, start_s, end_s)

    denom_a = 1.0 - (p_a * t_b)
    denom_b = 1.0 - (p_b * t_a)
    term_a = 0.0 if abs(denom_a) < 1e-9 else (p_a - t_b) / denom_a
    term_b = 0.0 if abs(denom_b) < 1e-9 else (p_b - t_a) / denom_b
    score = 0.5 * (term_a + term_b)
    if not math.isfinite(score):
        return 0.0
    return float(score)


def compute_sttc_from_terms(
    train_a: np.ndarray,
    train_b: np.ndarray,
    dt_s: float,
    t_a: float,
    t_b: float,
) -> float:
    """Compute STTC while reusing precomputed tiling fractions.

    This preserves compute_sttc's numerical formula; only the T terms are
    supplied by the caller after being computed with tiling_fraction using the
    same dt and recording bounds.
    """
    if train_a.size == 0 or train_b.size == 0:
        return 0.0

    p_a = fraction_spikes_with_neighbors(train_a, train_b, dt_s)
    p_b = fraction_spikes_with_neighbors(train_b, train_a, dt_s)
    denom_a = 1.0 - (p_a * t_b)
    denom_b = 1.0 - (p_b * t_a)
    term_a = 0.0 if abs(denom_a) < 1e-9 else (p_a - t_b) / denom_a
    term_b = 0.0 if abs(denom_b) < 1e-9 else (p_b - t_a) / denom_b
    score = 0.5 * (term_a + term_b)
    if not math.isfinite(score):
        return 0.0
    return float(score)


def circular_shift(train: np.ndarray, shift_s: float, start_s: float, end_s: float) -> np.ndarray:
    duration_s = max(0.0, end_s - start_s)
    if duration_s <= 0 or train.size == 0:
        return train.copy()
    shifted = ((train - start_s + shift_s) % duration_s) + start_s
    return np.sort(shifted)


def sample_shifts(duration_s: float, rng: np.random.Generator, count: int) -> np.ndarray:
    if count <= 0:
        return np.zeros(0, dtype=float)
    if duration_s <= 0:
        return np.zeros(count, dtype=float)
    if duration_s <= 1.0:
        return np.full(count, duration_s / 2.0, dtype=float)
    low = 1.0
    high = max(low, duration_s - 1e-6)
    if high <= low:
        return np.full(count, duration_s / 2.0, dtype=float)
    return np.asarray(rng.uniform(low, high, size=count), dtype=float)


def compute_surrogate_scores_reference(
    train_a: np.ndarray,
    train_b: np.ndarray,
    dt_s: float,
    start_s: float,
    end_s: float,
    rng: np.random.Generator,
    n_surrogates: int,
    vectorise_surrogates: bool,
) -> np.ndarray:
    """Reference surrogate loop: preserve the original compute_sttc path."""
    duration_s = max(0.0, end_s - start_s)
    shifts = sample_shifts(duration_s, rng, n_surrogates)
    if not vectorise_surrogates:
        surrogate_scores = np.zeros(n_surrogates, dtype=float)
        for surrogate_idx, shift_s in enumerate(shifts.tolist()):
            shifted_b = circular_shift(train_b, float(shift_s), start_s, end_s)
            surrogate_scores[surrogate_idx] = compute_sttc(train_a, shifted_b, dt_s, start_s, end_s)
        return surrogate_scores

    if train_b.size == 0:
        return np.zeros(n_surrogates, dtype=float)
    shifted_b = ((train_b[None, :] - start_s + shifts[:, None]) % duration_s) + start_s
    shifted_b.sort(axis=1)
    return np.fromiter(
        (compute_sttc(train_a, row, dt_s, start_s, end_s) for row in shifted_b),
        dtype=float,
        count=n_surrogates,
    )


def compute_surrogate_scores_from_terms(
    train_a: np.ndarray,
    train_b: np.ndarray,
    dt_s: float,
    start_s: float,
    end_s: float,
    t_a: float,
    rng: np.random.Generator,
    n_surrogates: int,
    vectorise_surrogates: bool,
) -> np.ndarray:
    """Compute surrogate STTC scores while reusing the unshifted source T term.

    RNG contract: this function draws shift offsets exactly once via
    sample_shifts(duration_s, rng, n_surrogates), in the same order as the
    reference implementation. The same shift index is applied to the same
    surrogate row. Shifted target tiling fractions are recomputed after
    circular wraparound and boundary clipping because they are not guaranteed
    to be shift-invariant under this implementation.
    """
    duration_s = max(0.0, end_s - start_s)
    shifts = sample_shifts(duration_s, rng, n_surrogates)
    if not vectorise_surrogates:
        surrogate_scores = np.zeros(n_surrogates, dtype=float)
        for surrogate_idx, shift_s in enumerate(shifts.tolist()):
            shifted_b = circular_shift(train_b, float(shift_s), start_s, end_s)
            t_b = tiling_fraction(shifted_b, dt_s, start_s, end_s)
            surrogate_scores[surrogate_idx] = compute_sttc_from_terms(train_a, shifted_b, dt_s, t_a, t_b)
        return surrogate_scores

    if train_b.size == 0:
        return np.zeros(n_surrogates, dtype=float)
    shifted_b = ((train_b[None, :] - start_s + shifts[:, None]) % duration_s) + start_s
    shifted_b.sort(axis=1)
    return np.fromiter(
        (
            compute_sttc_from_terms(
                train_a,
                row,
                dt_s,
                t_a,
                tiling_fraction(row, dt_s, start_s, end_s),
            )
            for row in shifted_b
        ),
        dtype=float,
        count=n_surrogates,
    )


def make_seed_sequence(entropy: int, spawn_key: Sequence[int]) -> np.random.SeedSequence:
    return np.random.SeedSequence(entropy=entropy, spawn_key=tuple(int(value) for value in spawn_key))


def evaluate_pair(payload: dict[str, object]) -> dict[str, object]:
    source = str(payload["source"])
    target = str(payload["target"])
    train_a = np.asarray(payload["train_a"], dtype=float)
    train_b = np.asarray(payload["train_b"], dtype=float)
    dt_s = float(payload["dt_s"])
    lag_ms = float(payload["lag_ms"])
    start_s = float(payload["start_s"])
    end_s = float(payload["end_s"])
    t_a = float(payload["t_a"])
    t_b = float(payload["t_b"])
    alpha = float(payload["alpha"])
    n_surrogates = int(payload["n_surrogates"])
    vectorise_surrogates = bool(payload["vectorise_surrogates"])
    reference_surrogates = bool(payload["reference_surrogates"])
    rng = np.random.default_rng(make_seed_sequence(int(payload["seed_entropy"]), tuple(int(value) for value in payload["pair_seed_spawn_key"])))

    observed_started = time.perf_counter()
    observed = compute_sttc_from_terms(train_a, train_b, dt_s, t_a, t_b)
    observed_seconds = time.perf_counter() - observed_started

    surrogate_started = time.perf_counter()
    if reference_surrogates:
        surrogate_scores = compute_surrogate_scores_reference(
            train_a=train_a,
            train_b=train_b,
            dt_s=dt_s,
            start_s=start_s,
            end_s=end_s,
            rng=rng,
            n_surrogates=n_surrogates,
            vectorise_surrogates=vectorise_surrogates,
        )
    else:
        surrogate_scores = compute_surrogate_scores_from_terms(
            train_a=train_a,
            train_b=train_b,
            dt_s=dt_s,
            start_s=start_s,
            end_s=end_s,
            t_a=t_a,
            rng=rng,
            n_surrogates=n_surrogates,
            vectorise_surrogates=vectorise_surrogates,
        )
    surrogate_seconds = time.perf_counter() - surrogate_started

    threshold_started = time.perf_counter()
    threshold = float(np.quantile(surrogate_scores, max(0.0, 1.0 - alpha)))
    p_value = float((1.0 + np.sum(surrogate_scores >= observed)) / (surrogate_scores.size + 1.0))
    threshold_seconds = time.perf_counter() - threshold_started
    return {
        "row": {
            "source": source,
            "target": target,
            "weight": observed,
            "n_source": int(train_a.size),
            "n_target": int(train_b.size),
            "lag_ms": lag_ms,
            "p_value": p_value,
            "null_threshold": threshold,
            "kept": bool(observed > threshold),
        },
        "timing": {
            "observed_seconds": observed_seconds,
            "surrogate_seconds": surrogate_seconds,
            "threshold_seconds": threshold_seconds,
        },
    }


def evaluate_well(payload: dict[str, object]) -> dict[str, object]:
    well = str(payload["well"])
    recording_id = str(payload["recording_id"])
    div_text = str(payload["div_text"])
    lag_ms = float(payload["lag_ms"])
    alpha = float(payload["alpha"])
    n_surrogates = int(payload["n_surrogates"])
    min_spikes_per_train = int(payload["min_spikes_per_train"])
    bh_fdr = bool(payload["bh_fdr"])
    vectorise_surrogates = bool(payload["vectorise_surrogates"])
    reference_surrogates = bool(payload["reference_surrogates"])
    pair_jobs = int(payload["pair_jobs"])
    benchmark = bool(payload["benchmark"])
    seed_entropy = int(payload["seed_entropy"])
    seed_spawn_key = tuple(int(value) for value in payload["seed_spawn_key"])
    trains_by_electrode = {
        str(electrode): np.asarray(values, dtype=float)
        for electrode, values in dict(payload["trains"]).items()
    }

    started_perf = time.perf_counter()
    filter_started = time.perf_counter()
    trains = {
        electrode: values
        for electrode, values in trains_by_electrode.items()
        if values.size >= min_spikes_per_train
    }
    filter_seconds = time.perf_counter() - filter_started
    if len(trains) < 2:
        return {
            "well": well,
            "rows": [],
            "metadata": {
                "well": well,
                "active_electrodes_considered": len(trains),
                "edges_total": 0,
                "edges_kept": 0,
                "qc_reason": "fewer_than_2_trains_after_filtering",
            },
            "benchmark": {"wallclock_seconds": round(time.perf_counter() - started_perf, 6)} if benchmark else None,
        }

    all_times = np.concatenate(list(trains.values()))
    start_s = float(np.min(all_times))
    end_s = float(np.max(all_times))
    duration_s = max(0.0, end_s - start_s)
    if duration_s <= 0:
        return {
            "well": well,
            "rows": [],
            "metadata": {
                "well": well,
                "active_electrodes_considered": len(trains),
                "edges_total": 0,
                "edges_kept": 0,
                "qc_reason": "non_positive_recording_duration",
            },
            "benchmark": {"wallclock_seconds": round(time.perf_counter() - started_perf, 6)} if benchmark else None,
        }

    dt_s = lag_ms / 1000.0
    precompute_started = time.perf_counter()
    tiling_by_electrode = {
        electrode: tiling_fraction(values, dt_s, start_s, end_s)
        for electrode, values in trains.items()
    }
    precompute_seconds = time.perf_counter() - precompute_started
    well_seed = make_seed_sequence(seed_entropy, seed_spawn_key)
    electrodes = sorted(trains.keys())
    pairs = [
        (electrodes[source_idx], electrodes[target_idx])
        for source_idx in range(len(electrodes))
        for target_idx in range(source_idx + 1, len(electrodes))
    ]
    pair_sequences = well_seed.spawn(len(pairs))

    pair_payloads = [
        {
            "source": source,
            "target": target,
            "train_a": trains[source],
            "train_b": trains[target],
            "dt_s": dt_s,
            "lag_ms": lag_ms,
            "start_s": start_s,
            "end_s": end_s,
            "t_a": tiling_by_electrode[source],
            "t_b": tiling_by_electrode[target],
            "alpha": alpha,
            "n_surrogates": n_surrogates,
            "vectorise_surrogates": vectorise_surrogates,
            "reference_surrogates": reference_surrogates,
            "seed_entropy": seed_entropy,
            "pair_seed_spawn_key": tuple(int(value) for value in pair_sequences[pair_idx].spawn_key),
        }
        for pair_idx, (source, target) in enumerate(pairs)
    ]
    effective_pair_jobs = max(1, min(pair_jobs, len(pair_payloads))) if pair_payloads else 1
    if effective_pair_jobs <= 1:
        pair_results = [evaluate_pair(pair_payload) for pair_payload in pair_payloads]
    else:
        with ProcessPoolExecutor(max_workers=effective_pair_jobs) as executor:
            pair_results = list(executor.map(evaluate_pair, pair_payloads, chunksize=1))

    well_rows: List[Dict[str, object]] = []
    observed_seconds = 0.0
    surrogate_seconds = 0.0
    threshold_seconds = 0.0
    for pair_result in pair_results:
        timing = dict(pair_result["timing"])
        observed_seconds += float(timing["observed_seconds"])
        surrogate_seconds += float(timing["surrogate_seconds"])
        threshold_seconds += float(timing["threshold_seconds"])
        row = dict(pair_result["row"])
        row.update(
            {
                "recording_id": recording_id,
                "div": div_text,
                "well": well,
                "method": "sttc",
            }
        )
        well_rows.append(row)

    if bh_fdr and well_rows:
        adjusted = bh_adjust([float(row["p_value"]) for row in well_rows])
        for row, adjusted_p in zip(well_rows, adjusted):
            row["p_bh"] = float(adjusted_p)
            row["kept"] = bool(adjusted_p <= alpha)
    else:
        for row in well_rows:
            row["p_bh"] = float("nan")

    kept_count = sum(1 for row in well_rows if row["kept"])
    benchmark_payload = None
    if benchmark:
        total_seconds = time.perf_counter() - started_perf
        benchmark_payload = {
            "wallclock_seconds": round(total_seconds, 6),
            "filter_seconds": round(filter_seconds, 6),
            "tiling_precompute_seconds": round(precompute_seconds, 6),
            "observed_sttc_seconds": round(observed_seconds, 6),
            "surrogate_seconds": round(surrogate_seconds, 6),
            "threshold_seconds": round(threshold_seconds, 6),
            "surrogate_fraction": round(surrogate_seconds / total_seconds, 6) if total_seconds > 0 else float("nan"),
            "pair_count": len(well_rows),
            "surrogates_per_pair": n_surrogates,
            "reference_surrogates": reference_surrogates,
            "vectorise_surrogates": vectorise_surrogates,
            "pair_jobs": effective_pair_jobs,
        }

    return {
        "well": well,
        "rows": well_rows,
        "metadata": {
            "well": well,
            "active_electrodes_considered": len(trains),
            "edges_total": len(well_rows),
            "edges_kept": kept_count,
            "mean_null_threshold": float(np.mean([row["null_threshold"] for row in well_rows])) if well_rows else float("nan"),
            "qc_reason": "",
        },
        "benchmark": benchmark_payload,
    }


def main() -> None:
    run_started = time.perf_counter()
    args = parse_args()
    input_path = Path(args.input_csv).resolve()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    selected_wells = parse_subset(args.wells)
    spikes_by_well, inferred_prefix, inferred_div = load_spikes(input_path, args.encoding, selected_wells)
    recording_id = args.prefix or inferred_prefix
    div_number = extract_div_number(recording_id, inferred_div, input_path.name)
    div_text = "" if div_number is None else str(div_number)
    output_path = output_dir / f"{recording_id}_connectivity.csv"
    metadata_path = output_dir / f"{recording_id}_connectivity_metadata.json"
    if args.skip_existing and output_path.exists() and metadata_path.exists():
        existing_rows = 0
        existing_wells = 0
        try:
            existing_df = pd.read_csv(output_path, usecols=["well", "source", "target"])
            existing_rows = max(0, len(existing_df))
            existing_wells = int(existing_df["well"].astype(str).str.upper().nunique()) if "well" in existing_df.columns else 0
        except Exception:
            existing_rows = 0
            existing_wells = 0
        status_path = write_run_status(
            output_dir,
            status="success",
            started_perf=run_started,
            n_wells=existing_wells,
            n_pairs=existing_rows,
            output_paths=[output_path, metadata_path],
            summary=(
                f"status=success skipped_existing=true runtime_seconds={round(time.perf_counter() - run_started, 6)} "
                f"n_wells={existing_wells} n_pairs={existing_rows} connectivity_csv={output_path}"
            ),
        )
        print(f"[skip-existing] {output_path}")
        print(f"Wrote: {status_path}")
        return

    wells_sorted = sorted(spikes_by_well.keys(), key=well_sort_key)
    root_seed = np.random.SeedSequence(int(args.rng_seed))
    well_sequences = root_seed.spawn(len(wells_sorted))
    payloads = [
        {
            "well": well,
            "trains": spikes_by_well[well],
            "recording_id": recording_id,
            "div_text": div_text,
            "lag_ms": float(args.lag_ms),
            "alpha": float(args.alpha),
            "n_surrogates": int(args.n_surrogates),
            "min_spikes_per_train": int(args.min_spikes_per_train),
            "bh_fdr": bool(args.bh_fdr),
            "vectorise_surrogates": bool(args.vectorise_surrogates),
            "reference_surrogates": bool(args.reference_surrogates),
            "pair_jobs": int(args.pair_jobs),
            "benchmark": bool(args.benchmark),
            "seed_entropy": int(args.rng_seed),
            "seed_spawn_key": tuple(int(value) for value in well_sequences[idx].spawn_key),
        }
        for idx, well in enumerate(wells_sorted)
    ]

    effective_n_jobs = resolve_n_jobs(int(args.n_jobs), bool(args.no_parallel), len(payloads))
    started_perf = time.perf_counter()
    if effective_n_jobs <= 1:
        results = [evaluate_well(payload) for payload in payloads]
    else:
        with ProcessPoolExecutor(max_workers=effective_n_jobs) as executor:
            results = list(executor.map(evaluate_well, payloads, chunksize=int(args.chunksize)))
    total_wallclock_seconds = round(time.perf_counter() - started_perf, 6)

    rows: List[Dict[str, object]] = []
    metadata_wells: List[Dict[str, object]] = []
    benchmark_wells: List[Dict[str, object]] = []
    for result in results:
        rows.extend(list(result["rows"]))
        metadata_wells.append(dict(result["metadata"]))
        if args.benchmark and result.get("benchmark"):
            benchmark_wells.append({"well": result["well"], **dict(result["benchmark"])})

    output_columns = [
        "recording_id",
        "div",
        "well",
        "source",
        "target",
        "method",
        "weight",
        "n_source",
        "n_target",
        "lag_ms",
        "p_value",
        "p_bh",
        "null_threshold",
        "kept",
    ]
    pd.DataFrame(rows, columns=output_columns).to_csv(
        output_path,
        index=False,
        columns=output_columns,
    )
    metadata: dict[str, object] = {
        "input_csv": str(input_path),
        "recording_id": recording_id,
        "div": div_number,
        "parameters": {
            "lag_ms": float(args.lag_ms),
            "n_surrogates": int(args.n_surrogates),
            "alpha": float(args.alpha),
            "rng_seed": int(args.rng_seed),
            "min_spikes_per_train": int(args.min_spikes_per_train),
            "bh_fdr": bool(args.bh_fdr),
            "reference_surrogates": bool(args.reference_surrogates),
            "vectorise_surrogates": bool(args.vectorise_surrogates),
        },
        "parallel": {
            "task_granularity": "well",
            "rng_strategy": "SeedSequence.spawn_per_pair",
            "chunksize": int(args.chunksize),
            "pair_jobs": int(args.pair_jobs),
            "vectorise_surrogates": bool(args.vectorise_surrogates),
            "reference_surrogates": bool(args.reference_surrogates),
            "benchmark_enabled": bool(args.benchmark),
        },
        "method": "sttc",
        "wells": metadata_wells,
        "note": "Rows are written for all evaluated edges; downstream graph stages should filter to kept==True when the column is present.",
    }
    if args.benchmark:
        metadata["benchmark"] = {
            "wallclock_seconds": total_wallclock_seconds,
            "wells": benchmark_wells,
        }
    metadata_path.write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    status_path = write_run_status(
        output_dir,
        status="success",
        started_perf=run_started,
        n_wells=len(metadata_wells),
        n_pairs=len(rows),
        output_paths=[output_path, metadata_path],
        summary=(
            f"status=success runtime_seconds={round(time.perf_counter() - run_started, 6)} "
            f"n_wells={len(metadata_wells)} n_pairs={len(rows)} "
            f"connectivity_csv={output_path}"
        ),
    )

    print(f"Wrote: {output_path}")
    print(f"Wrote: {metadata_path}")
    print(f"Wrote: {status_path}")
    print(f"Rows written: {len(rows)}")
    print(f"Edges kept: {sum(1 for row in rows if row.get('kept'))}")
    print(f"Effective n_jobs: {effective_n_jobs}")


if __name__ == "__main__":
    main()
