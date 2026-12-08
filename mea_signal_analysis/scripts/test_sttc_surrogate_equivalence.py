#!/usr/bin/env python3
"""Check optimized STTC surrogate scoring against the reference implementation.

This script uses a deterministic spike-train fixture so equivalence can be
verified without committing experimental data. Use benchmark_sttc_surrogates.py
with --input-csv for a real recording timing check.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

from compute_connectivity_sttc import (
    circular_shift,
    compute_sttc,
    compute_sttc_from_terms,
    compute_surrogate_scores_from_terms,
    compute_surrogate_scores_reference,
    sample_shifts,
    tiling_fraction,
)


def make_train(offset: float, count: int, jitter: float) -> np.ndarray:
    base = np.linspace(0.2, 9.8, count)
    wiggle = jitter * np.sin(np.arange(count) * 1.7)
    return np.asarray(np.sort(base + offset + wiggle), dtype=float)


def assert_close(name: str, left: np.ndarray | float, right: np.ndarray | float, atol: float = 1e-12) -> None:
    if not np.allclose(left, right, rtol=0.0, atol=atol, equal_nan=True):
        raise AssertionError(f"{name} mismatch:\nleft={left}\nright={right}")


def assert_exact_array(name: str, left: np.ndarray, right: np.ndarray) -> None:
    if not np.array_equal(left, right, equal_nan=True):
        raise AssertionError(f"{name} mismatch:\nleft={left}\nright={right}")


def main() -> None:
    start_s = 0.0
    end_s = 10.0
    dt_s = 0.05
    n_surrogates = 25
    train_a = make_train(0.00, 80, 0.011)
    train_b = make_train(0.018, 90, 0.017)

    t_a = tiling_fraction(train_a, dt_s, start_s, end_s)
    t_b = tiling_fraction(train_b, dt_s, start_s, end_s)
    reference_observed = compute_sttc(train_a, train_b, dt_s, start_s, end_s)
    optimized_observed = compute_sttc_from_terms(train_a, train_b, dt_s, t_a, t_b)
    assert_close("observed_sttc", reference_observed, optimized_observed)

    seed_a = np.random.SeedSequence(42, spawn_key=(3, 7))
    seed_b = np.random.SeedSequence(42, spawn_key=(3, 7))
    reference_scores = compute_surrogate_scores_reference(
        train_a,
        train_b,
        dt_s,
        start_s,
        end_s,
        np.random.default_rng(seed_a),
        n_surrogates,
        vectorise_surrogates=False,
    )
    optimized_scores = compute_surrogate_scores_from_terms(
        train_a,
        train_b,
        dt_s,
        start_s,
        end_s,
        t_a,
        np.random.default_rng(seed_b),
        n_surrogates,
        vectorise_surrogates=False,
    )
    assert_exact_array("surrogate_scores", reference_scores, optimized_scores)

    seed_vec_a = np.random.SeedSequence(42, spawn_key=(3, 7))
    seed_vec_b = np.random.SeedSequence(42, spawn_key=(3, 7))
    reference_vectorised = compute_surrogate_scores_reference(
        train_a,
        train_b,
        dt_s,
        start_s,
        end_s,
        np.random.default_rng(seed_vec_a),
        n_surrogates,
        vectorise_surrogates=True,
    )
    optimized_vectorised = compute_surrogate_scores_from_terms(
        train_a,
        train_b,
        dt_s,
        start_s,
        end_s,
        t_a,
        np.random.default_rng(seed_vec_b),
        n_surrogates,
        vectorise_surrogates=True,
    )
    assert_exact_array("vectorised_surrogate_scores", reference_vectorised, optimized_vectorised)

    seed_c = np.random.SeedSequence(42, spawn_key=(3, 7))
    seed_d = np.random.SeedSequence(42, spawn_key=(3, 7))
    duration_s = end_s - start_s
    shifts_a = sample_shifts(duration_s, np.random.default_rng(seed_c), n_surrogates)
    shifts_b = sample_shifts(duration_s, np.random.default_rng(seed_d), n_surrogates)
    if not np.array_equal(shifts_a, shifts_b):
        raise AssertionError("RNG shift offsets are not identical.")

    shifted = circular_shift(train_b, float(shifts_a[0]), start_s, end_s)
    shifted_t_b = tiling_fraction(shifted, dt_s, start_s, end_s)
    reference_first = compute_sttc(train_a, shifted, dt_s, start_s, end_s)
    optimized_first = compute_sttc_from_terms(train_a, shifted, dt_s, t_a, shifted_t_b)
    assert_close("first_shifted_surrogate", reference_first, optimized_first)

    alpha = 0.01
    threshold_ref = float(np.quantile(reference_scores, 1.0 - alpha))
    threshold_opt = float(np.quantile(optimized_scores, 1.0 - alpha))
    p_ref = float((1.0 + np.sum(reference_scores >= reference_observed)) / (reference_scores.size + 1.0))
    p_opt = float((1.0 + np.sum(optimized_scores >= optimized_observed)) / (optimized_scores.size + 1.0))
    assert_close("null_threshold", threshold_ref, threshold_opt)
    assert_close("p_value", p_ref, p_opt)
    if bool(reference_observed > threshold_ref) != bool(optimized_observed > threshold_opt):
        raise AssertionError("kept decision mismatch.")

    payload = {
        "status": "ok",
        "observed_sttc": reference_observed,
        "surrogates": int(reference_scores.size),
        "null_threshold": threshold_ref,
        "p_value": p_ref,
        "rng_offsets_identical": True,
        "surrogate_scores_identical": True,
        "vectorised_surrogate_scores_identical": True,
    }
    print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()
