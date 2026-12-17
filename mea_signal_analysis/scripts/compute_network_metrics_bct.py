#!/usr/bin/env python3
"""Compute BCT-style node and graph metrics from within-well connectivity tables."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import warnings
from dataclasses import dataclass
from math import lgamma
from pathlib import Path
from typing import Dict, Iterable, List, Sequence, Tuple

import numpy as np
import pandas as pd
from importlib import metadata as importlib_metadata
from sklearn.decomposition import NMF
from sklearn.exceptions import ConvergenceWarning

from axion_layouts import extract_div_number, parse_channel_id, well_sort_key
from _cartography import ROLE_LABELS, ROLE_THRESHOLDS

try:
    import bct
except ImportError as exc:  # pragma: no cover - exercised via user-facing failure path
    raise SystemExit(
        "bctpy is required for compute_network_metrics_bct.py. "
        "Install it with `python -m pip install -r requirements.txt`."
    ) from exc


CONSENSUS_TAU = 0.5


@dataclass(frozen=True)
class GraphBundle:
    recording_id: str
    div: str
    well: str
    method: str
    electrodes: List[str]
    weights: np.ndarray


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Compute BCT-style network metrics from connectivity edge tables",
    )
    parser.add_argument("--input-csv", required=True, help="Input *_connectivity.csv or *_connectivity_edges.csv")
    parser.add_argument("--output-dir", required=True, help="Directory for metric outputs")
    parser.add_argument("--prefix", help="Output prefix (default: input file stem)")
    parser.add_argument("--methods", help="Comma-separated subset of methods (default: all methods present)")
    parser.add_argument("--wells", help="Comma-separated subset of wells (default: all wells present)")
    parser.add_argument("--louvain-reps", type=int, default=100, help="Consensus Louvain repetitions")
    parser.add_argument("--random-seed", type=int, default=42, help="Random seed for Louvain and NMF")
    parser.add_argument("--nmf-max-k", type=int, default=8, help="Maximum NMF rank to evaluate")
    parser.add_argument("--skip-nmf", action="store_true", help="Skip NMF component estimation")
    parser.add_argument("--compute-small-world", dest="compute_small_world", action="store_true", default=True, help="Compute small-world sigma/omega null-model metrics")
    parser.add_argument("--no-small-world", dest="compute_small_world", action="store_false", help="Skip small-world sigma/omega computation")
    parser.add_argument("--n-null-networks", type=int, default=10, help="Number of random/lattice null networks for small-world metrics")
    parser.add_argument("--rewire-iters", type=int, default=10, help="Rewiring iterations per edge for small-world null networks")
    return parser.parse_args()


def parse_subset(raw: str | None) -> set[str] | None:
    if not raw:
        return None
    values = {token.strip() for token in raw.split(",") if token.strip()}
    return values or None


def require_columns(df: pd.DataFrame, columns: Sequence[str]) -> None:
    missing = [column for column in columns if column not in df.columns]
    if missing:
        raise ValueError(f"Missing required columns: {missing}")


def safe_float(value: object) -> float | None:
    try:
        numeric = float(value)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(numeric):
        return None
    return numeric


def safe_int(value: object, default: int = 0) -> int:
    numeric = safe_float(value)
    if numeric is None:
        return default
    return int(numeric)


def electrode_sort_key(electrode: str) -> Tuple[int, int, str]:
    parsed = parse_channel_id(electrode)
    if parsed is None:
        return (1, 0, str(electrode))
    return (0, int(parsed), str(electrode))


def canonical_prefix(input_path: Path, explicit_prefix: str | None) -> str:
    if explicit_prefix:
        return explicit_prefix
    return input_path.stem


def load_connectivity(path: Path, method_filter: set[str] | None, well_filter: set[str] | None) -> pd.DataFrame:
    df = pd.read_csv(path, dtype=str, keep_default_na=False)
    if df.empty:
        raise ValueError("Connectivity CSV is empty.")
    require_columns(df, ["recording_id", "well", "source", "target", "method", "weight"])

    for column in ("recording_id", "well", "source", "target", "method", "div"):
        if column in df.columns:
            df[column] = df[column].astype(str).str.strip()

    df["well"] = df["well"].str.upper()
    df["method"] = df["method"].str.strip()
    df["source"] = df["source"].str.strip()
    df["target"] = df["target"].str.strip()
    if "kept" in df.columns:
        kept_mask = df["kept"].astype(str).str.strip().str.lower().isin({"1", "true", "yes"})
        df = df[kept_mask].copy()
        if df.empty:
            raise ValueError(
                f"No edges passed the significance threshold (kept==True) in {path.name}; "
                "refusing to fall back to unthresholded edges. Drop the kept column upstream "
                "only if an unthresholded analysis is intended."
            )
    df["weight_numeric"] = pd.to_numeric(df["weight"], errors="coerce")
    df = df[df["weight_numeric"].notna()].copy()
    df = df[df["weight_numeric"] > 0].copy()

    if method_filter is not None:
        df = df[df["method"].isin(method_filter)].copy()
    if well_filter is not None:
        df = df[df["well"].isin({value.upper() for value in well_filter})].copy()

    if df.empty:
        raise ValueError("No connectivity rows remain after filtering.")
    return df.reset_index(drop=True)


def build_graph_bundle(group: pd.DataFrame) -> GraphBundle:
    recording_id = str(group.iloc[0]["recording_id"])
    well = str(group.iloc[0]["well"])
    method = str(group.iloc[0]["method"])
    div = str(group.iloc[0].get("div", "") or "")
    if not div:
        div_number = extract_div_number(recording_id)
        div = "" if div_number is None else str(div_number)

    edge_map: Dict[Tuple[str, str], List[float]] = {}
    for row in group.itertuples(index=False):
        source = str(row.source)
        target = str(row.target)
        if not source or not target or source == target:
            continue
        weight = safe_float(getattr(row, "weight_numeric", None))
        if weight is None or weight <= 0:
            continue
        a, b = sorted((source, target))
        edge_map.setdefault((a, b), []).append(float(weight))

    electrodes = sorted(
        {node for pair in edge_map.keys() for node in pair},
        key=electrode_sort_key,
    )
    weights = np.zeros((len(electrodes), len(electrodes)), dtype=float)
    index_by_electrode = {electrode: idx for idx, electrode in enumerate(electrodes)}
    for (source, target), values in edge_map.items():
        weight = float(np.mean(values))
        i = index_by_electrode[source]
        j = index_by_electrode[target]
        weights[i, j] = weight
        weights[j, i] = weight

    return GraphBundle(
        recording_id=recording_id,
        div=div,
        well=well,
        method=method,
        electrodes=electrodes,
        weights=weights,
    )


def connected_node_count(binary_weights: np.ndarray) -> int:
    if binary_weights.size == 0:
        return 0
    degrees = np.asarray(bct.degrees_und(binary_weights), dtype=float)
    return int(np.sum(degrees > 0))


def weight_to_distance(weights: np.ndarray) -> np.ndarray:
    distances = np.full(weights.shape, np.inf, dtype=float)
    positive = weights > 0
    distances[positive] = 1.0 / weights[positive]
    np.fill_diagonal(distances, 0.0)
    return distances


def effective_rank(weights: np.ndarray) -> float:
    singular_values = np.linalg.svd(weights, compute_uv=False)
    singular_values = singular_values[singular_values > 0]
    if singular_values.size == 0:
        return float("nan")
    probabilities = singular_values / singular_values.sum()
    entropy = -np.sum(probabilities * np.log(probabilities))
    return float(np.exp(entropy))


def normalize_participation(raw_values: np.ndarray, communities: np.ndarray) -> np.ndarray:
    module_count = int(np.unique(communities).size)
    if module_count <= 1:
        return np.zeros_like(raw_values, dtype=float)
    # bctpy does not expose participation_coef_norm, so we rescale the standard
    # participation coefficient by its theoretical maximum (1 - 1/M). This is a
    # practical approximation, not an exact reproduction of BCT's null-model normalization.
    max_possible = 1.0 - (1.0 / float(module_count))
    if max_possible <= 0:
        return np.zeros_like(raw_values, dtype=float)
    normalized = np.asarray(raw_values, dtype=float) / max_possible
    return np.clip(normalized, 0.0, 1.0)


def role_from_participation_zscore(participation: float, z_score: float) -> str:
    if not math.isfinite(participation) or not math.isfinite(z_score):
        return "unassigned"
    if z_score < ROLE_THRESHOLDS["hub_zscore"]:
        if participation <= ROLE_THRESHOLDS["ultra_peripheral_p"]:
            return "R1_ultra_peripheral"
        if participation <= ROLE_THRESHOLDS["peripheral_p"]:
            return "R2_peripheral"
        if participation <= ROLE_THRESHOLDS["nonhub_connector_p"]:
            return "R3_nonhub_connector"
        return "R4_nonhub_kinless"
    if participation <= ROLE_THRESHOLDS["provincial_hub_p"]:
        return "R5_provincial_hub"
    if participation <= ROLE_THRESHOLDS["connector_hub_p"]:
        return "R6_connector_hub"
    return "R7_kinless_hub"


def stable_group_seed(base_seed: int, bundle: GraphBundle) -> int:
    token = f"{base_seed}|{bundle.recording_id}|{bundle.well}|{bundle.method}".encode("utf-8")
    digest = hashlib.sha256(token).digest()
    return int.from_bytes(digest[:4], byteorder="big", signed=False)


def append_qc_reason(*reasons: object) -> str:
    ordered: List[str] = []
    for reason in reasons:
        text = "" if reason is None else str(reason).strip()
        if not text:
            continue
        for part in text.split(";"):
            part = part.strip()
            if not part or part not in ordered:
                if part:
                    ordered.append(part)
    return ";".join(ordered)


def community_consensus(weights: np.ndarray, reps: int, seed: int) -> Tuple[np.ndarray, float]:
    partitions: List[np.ndarray] = []
    for rep_idx in range(max(1, reps)):
        communities, _q_value = bct.community_louvain(weights, seed=seed + rep_idx)
        partitions.append(np.asarray(communities, dtype=int))

    partition_matrix = np.column_stack(partitions)
    agreement_matrix = bct.agreement(partition_matrix) / float(partition_matrix.shape[1])
    consensus = np.asarray(
        bct.consensus_und(agreement_matrix, CONSENSUS_TAU, reps=max(50, reps), seed=seed),
        dtype=int,
    )
    _ci, modularity_q = bct.modularity_und(weights, kci=consensus)
    return consensus, float(modularity_q)


def percentile_ranks(values: np.ndarray) -> np.ndarray:
    series = pd.Series(np.asarray(values, dtype=float))
    return series.rank(method="average", pct=True).to_numpy(dtype=float)


def compute_hub_score(
    strength: np.ndarray,
    betweenness: np.ndarray,
    local_efficiency: np.ndarray,
    participation_norm: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray]:
    feature_matrix = np.column_stack(
        [
            percentile_ranks(strength),
            percentile_ranks(betweenness),
            percentile_ranks(local_efficiency),
            percentile_ranks(participation_norm),
        ]
    )
    high_mask = feature_matrix >= 0.90
    hub_score = np.sum(high_mask, axis=1).astype(int)
    hub_flag = hub_score >= 3
    return hub_score, hub_flag


def safe_clustering_mean(weights: np.ndarray) -> float:
    clustering = np.asarray(bct.clustering_coef_wu(weights), dtype=float)
    if clustering.size == 0:
        return float("nan")
    value = float(np.nanmean(clustering))
    return value if math.isfinite(value) else float("nan")


def safe_characteristic_path_length(weights: np.ndarray) -> float:
    distance_input = weight_to_distance(np.asarray(weights, dtype=float))
    distance_matrix, _edge_count_matrix = bct.distance_wei(distance_input)
    value = float(bct.charpath(distance_matrix)[0])
    return value if math.isfinite(value) else float("nan")


def seed_from_sequence(seed_sequence: np.random.SeedSequence) -> int:
    return int(seed_sequence.generate_state(1, dtype=np.uint32)[0])


def compute_small_world_metrics(
    weights: np.ndarray,
    observed_clustering: float,
    observed_path_length: float,
    seed: int,
    n_null_networks: int,
    rewire_iters: int,
) -> Tuple[float, float]:
    if weights.shape[0] < 4 or not math.isfinite(observed_clustering) or not math.isfinite(observed_path_length) or observed_path_length <= 0:
        raise ValueError("Observed graph is too small or disconnected for small-world metrics")

    seed_sequence = np.random.SeedSequence(int(seed))
    child_sequences = seed_sequence.spawn(max(1, int(n_null_networks)) * 2)
    random_clusterings: List[float] = []
    random_path_lengths: List[float] = []
    lattice_clusterings: List[float] = []

    for idx in range(max(1, int(n_null_networks))):
        random_seed = seed_from_sequence(child_sequences[idx])
        lattice_seed = seed_from_sequence(child_sequences[idx + max(1, int(n_null_networks))])

        random_weights = np.asarray(bct.randmio_und(np.asarray(weights, dtype=float), int(rewire_iters), seed=random_seed)[0], dtype=float)
        lattice_weights = np.asarray(bct.latmio_und(np.asarray(weights, dtype=float), int(rewire_iters), seed=lattice_seed)[0], dtype=float)

        random_clustering = safe_clustering_mean(random_weights)
        random_path = safe_characteristic_path_length(random_weights)
        lattice_clustering = safe_clustering_mean(lattice_weights)

        if math.isfinite(random_clustering) and math.isfinite(random_path) and random_path > 0:
            random_clusterings.append(random_clustering)
            random_path_lengths.append(random_path)
        if math.isfinite(lattice_clustering):
            lattice_clusterings.append(lattice_clustering)

    if not random_clusterings or not random_path_lengths or not lattice_clusterings:
        raise ValueError("Null networks did not yield valid clustering/path estimates")

    c_rand = float(np.mean(random_clusterings))
    l_rand = float(np.mean(random_path_lengths))
    c_latt = float(np.mean(lattice_clusterings))
    if c_rand <= 0 or l_rand <= 0 or c_latt <= 0:
        raise ValueError("Null-network summary metrics are not positive")

    sigma = (observed_clustering / c_rand) / (observed_path_length / l_rand)
    omega = (l_rand / observed_path_length) - (observed_clustering / c_latt)
    if not math.isfinite(sigma) or not math.isfinite(omega):
        raise ValueError("Small-world formulas produced non-finite values")
    return float(sigma), float(omega)


def choose_nmf_rank(
    weights: np.ndarray,
    electrodes: Sequence[str],
    max_k: int,
    seed: int,
) -> Tuple[int | None, List[Dict[str, object]]]:
    if weights.size == 0 or np.allclose(weights, 0.0):
        return None, []

    n_nodes = weights.shape[0]
    upper_k = max(1, min(int(max_k), n_nodes))
    candidate_ks = list(range(1, upper_k + 1))
    errors: List[float] = []
    for k in candidate_ks:
        model = NMF(
            n_components=k,
            init="nndsvda",
            random_state=seed,
            max_iter=4000,
        )
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", category=ConvergenceWarning)
            model.fit(weights)
        errors.append(float(model.reconstruction_err_))

    if len(candidate_ks) == 1:
        chosen_k = candidate_ks[0]
    elif len(candidate_ks) == 2:
        chosen_k = candidate_ks[1]
    else:
        x_values = np.asarray(candidate_ks, dtype=float)
        y_values = np.asarray(errors, dtype=float)
        start = np.array([x_values[0], y_values[0]], dtype=float)
        end = np.array([x_values[-1], y_values[-1]], dtype=float)
        baseline = end - start
        baseline_norm = np.linalg.norm(baseline)
        if baseline_norm <= 0:
            chosen_k = candidate_ks[0]
        else:
            distances = []
            for x_value, y_value in zip(x_values, y_values):
                point = np.array([x_value, y_value], dtype=float)
                delta = point - start
                numerator = abs((baseline[0] * delta[1]) - (baseline[1] * delta[0]))
                distances.append(float(numerator / baseline_norm))
            chosen_k = candidate_ks[int(np.argmax(distances))]

    model = NMF(
        n_components=int(chosen_k),
        init="nndsvda",
        random_state=seed,
        max_iter=4000,
    )
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", category=ConvergenceWarning)
        electrode_components = model.fit_transform(weights)
    rows: List[Dict[str, object]] = []
    for component_idx in range(electrode_components.shape[1]):
        for electrode_idx, electrode in enumerate(electrodes):
            rows.append(
                {
                    "component_idx": component_idx + 1,
                    "electrode": str(electrode),
                    "loading": float(electrode_components[electrode_idx, component_idx]),
                }
            )
    return int(chosen_k), rows


def make_qc_graph_row(bundle: GraphBundle, qc_reason: str) -> Dict[str, object]:
    return {
        "recording_id": bundle.recording_id,
        "div": bundle.div,
        "well": bundle.well,
        "method": bundle.method,
        "network_size": int(bundle.weights.shape[0]),
        "density": float("nan"),
        "characteristic_path_length": float("nan"),
        "global_efficiency": float("nan"),
        "mean_clustering": float("nan"),
        "modularity_Q": float("nan"),
        "n_modules": float("nan"),
        "effective_rank": float("nan"),
        "n_hubs": float("nan"),
        "frac_hub_nodes": float("nan"),
        "small_world_sigma": float("nan"),
        "small_world_omega": float("nan"),
        "nmf_chosen_k": float("nan"),
        "electrodes_json": json.dumps(bundle.electrodes),
        "affiliation_vector_json": json.dumps([]),
        "qc_reason": qc_reason,
    }


def make_qc_node_rows(bundle: GraphBundle, qc_reason: str) -> List[Dict[str, object]]:
    rows: List[Dict[str, object]] = []
    for electrode in bundle.electrodes:
        rows.append(
            {
                "recording_id": bundle.recording_id,
                "div": bundle.div,
                "well": bundle.well,
                "method": bundle.method,
                "electrode": electrode,
                "degree": float("nan"),
                "strength": float("nan"),
                "clustering": float("nan"),
                "betweenness": float("nan"),
                "local_efficiency": float("nan"),
                "participation_coef_norm": float("nan"),
                "within_module_zscore": float("nan"),
                "hub_score": float("nan"),
                "hub_flag": False,
                "cartography_role": "unassigned",
                "P": float("nan"),
                "Z": float("nan"),
                "qc_reason": qc_reason,
            }
        )
    return rows


def summarize_bundle(
    bundle: GraphBundle,
    louvain_reps: int,
    seed: int,
    nmf_max_k: int,
    skip_nmf: bool,
    compute_small_world: bool,
    n_null_networks: int,
    rewire_iters: int,
) -> Tuple[List[Dict[str, object]], Dict[str, object], Dict[str, object], List[Dict[str, object]]]:
    binary_weights = (bundle.weights > 0).astype(int)
    network_size = connected_node_count(binary_weights)

    if network_size < 3:
        qc_reason = "fewer_than_3_connected_nodes"
        affiliation = {
            "recording_id": bundle.recording_id,
            "div": bundle.div,
            "well": bundle.well,
            "method": bundle.method,
            "electrodes": list(bundle.electrodes),
            "community": [],
            "qc_reason": qc_reason,
        }
        return make_qc_node_rows(bundle, qc_reason), make_qc_graph_row(bundle, qc_reason), affiliation, []

    degree = np.asarray(bct.degrees_und(binary_weights), dtype=float)
    strength = np.asarray(bct.strengths_und(bundle.weights), dtype=float)
    clustering = np.asarray(bct.clustering_coef_wu(bundle.weights), dtype=float)
    distance_input = weight_to_distance(bundle.weights)
    distance_matrix, _edge_count_matrix = bct.distance_wei(distance_input)
    characteristic_path_length = float(bct.charpath(distance_matrix)[0])
    global_efficiency = float(bct.efficiency_wei(bundle.weights, local=False))
    local_efficiency = np.asarray(bct.efficiency_wei(bundle.weights, local=True), dtype=float)
    betweenness = np.asarray(bct.betweenness_wei(distance_input), dtype=float)

    communities, modularity_q = community_consensus(bundle.weights, louvain_reps, seed)
    participation_raw = np.asarray(bct.participation_coef(bundle.weights, communities), dtype=float)
    participation_norm = normalize_participation(participation_raw, communities)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", category=RuntimeWarning)
        within_module_z = np.asarray(bct.module_degree_zscore(bundle.weights, communities), dtype=float)
    within_module_z = np.nan_to_num(within_module_z, nan=0.0, posinf=0.0, neginf=0.0)
    roles = [role_from_participation_zscore(float(p_value), float(z_value)) for p_value, z_value in zip(participation_norm, within_module_z)]
    hub_score, hub_flag = compute_hub_score(strength, betweenness, local_efficiency, participation_norm)

    density = float(bct.density_und(binary_weights)[0])
    mean_clustering = float(np.nanmean(clustering)) if clustering.size else float("nan")
    module_count = int(np.unique(communities).size)
    eff_rank = effective_rank(bundle.weights)
    n_hubs = int(np.sum(hub_flag))
    frac_hub_nodes = float(n_hubs / float(network_size)) if network_size > 0 else float("nan")
    graph_qc_reason = ""
    small_world_sigma = float("nan")
    small_world_omega = float("nan")
    if compute_small_world:
        try:
            small_world_sigma, small_world_omega = compute_small_world_metrics(
                weights=bundle.weights,
                observed_clustering=mean_clustering,
                observed_path_length=characteristic_path_length,
                seed=seed,
                n_null_networks=n_null_networks,
                rewire_iters=rewire_iters,
            )
        except Exception:
            graph_qc_reason = append_qc_reason(graph_qc_reason, "small_world_failed")

    nmf_rows: List[Dict[str, object]] = []
    if skip_nmf:
        nmf_chosen_k: int | None = None
    else:
        nmf_chosen_k, nmf_rows = choose_nmf_rank(bundle.weights, bundle.electrodes, nmf_max_k, seed)

    node_rows: List[Dict[str, object]] = []
    for idx, electrode in enumerate(bundle.electrodes):
        node_rows.append(
            {
                "recording_id": bundle.recording_id,
                "div": bundle.div,
                "well": bundle.well,
                "method": bundle.method,
                "electrode": electrode,
                "degree": int(degree[idx]),
                "strength": float(strength[idx]),
                "clustering": float(clustering[idx]),
                "betweenness": float(betweenness[idx]),
                "local_efficiency": float(local_efficiency[idx]),
                "participation_coef_norm": float(participation_norm[idx]),
                "within_module_zscore": float(within_module_z[idx]),
                "hub_score": int(hub_score[idx]),
                "hub_flag": bool(hub_flag[idx]),
                "cartography_role": roles[idx],
                "P": float(participation_norm[idx]),
                "Z": float(within_module_z[idx]),
                "qc_reason": "",
            }
        )

    graph_row = {
        "recording_id": bundle.recording_id,
        "div": bundle.div,
        "well": bundle.well,
        "method": bundle.method,
        "network_size": int(network_size),
        "density": density,
        "characteristic_path_length": characteristic_path_length,
        "global_efficiency": global_efficiency,
        "mean_clustering": mean_clustering,
        "modularity_Q": modularity_q,
        "n_modules": module_count,
        "effective_rank": eff_rank,
        "n_hubs": n_hubs,
        "frac_hub_nodes": frac_hub_nodes,
        "small_world_sigma": small_world_sigma,
        "small_world_omega": small_world_omega,
        "nmf_chosen_k": float("nan") if nmf_chosen_k is None else int(nmf_chosen_k),
        "electrodes_json": json.dumps(bundle.electrodes),
        "affiliation_vector_json": json.dumps([int(value) for value in communities.tolist()]),
        "qc_reason": graph_qc_reason,
    }
    affiliation = {
        "recording_id": bundle.recording_id,
        "div": bundle.div,
        "well": bundle.well,
        "method": bundle.method,
        "electrodes": list(bundle.electrodes),
        "community": [int(value) for value in communities.tolist()],
        "qc_reason": "",
    }
    return node_rows, graph_row, affiliation, nmf_rows


def method_sort_key(value: Tuple[str, str, str]) -> Tuple[str, Tuple[int, int, str], str]:
    recording_id, well, method = value
    return (recording_id, well_sort_key(well), method)


def write_outputs(
    output_dir: Path,
    prefix: str,
    node_rows: List[Dict[str, object]],
    graph_rows: List[Dict[str, object]],
    affiliations: List[Dict[str, object]],
    nmf_rows: List[Dict[str, object]],
    metadata_payload: Dict[str, object],
) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)

    node_df = pd.DataFrame(node_rows)
    graph_df = pd.DataFrame(graph_rows)

    node_path = output_dir / f"{prefix}_node_metrics.csv"
    graph_path = output_dir / f"{prefix}_graph_metrics.csv"
    affiliation_path = output_dir / f"{prefix}_affiliation.json"
    metadata_path = output_dir / f"{prefix}_network_metrics_metadata.json"

    node_df.to_csv(node_path, index=False)
    graph_df.to_csv(graph_path, index=False)
    affiliation_path.write_text(json.dumps(affiliations, indent=2), encoding="utf-8")
    metadata_path.write_text(json.dumps(metadata_payload, indent=2), encoding="utf-8")

    print(f"Wrote: {node_path}")
    print(f"Wrote: {graph_path}")
    print(f"Wrote: {affiliation_path}")
    print(f"Wrote: {metadata_path}")

    if nmf_rows:
        nmf_df = pd.DataFrame(nmf_rows)
        nmf_path = output_dir / f"{prefix}_nmf_components.csv"
        nmf_df.to_csv(nmf_path, index=False)
        print(f"Wrote: {nmf_path}")


def main() -> None:
    args = parse_args()
    input_path = Path(args.input_csv).resolve()
    output_dir = Path(args.output_dir).resolve()
    prefix = canonical_prefix(input_path, args.prefix)

    method_filter = parse_subset(args.methods)
    well_filter = parse_subset(args.wells)
    connectivity_df = load_connectivity(input_path, method_filter, well_filter)

    node_rows: List[Dict[str, object]] = []
    graph_rows: List[Dict[str, object]] = []
    affiliations: List[Dict[str, object]] = []
    nmf_rows: List[Dict[str, object]] = []

    grouped = connectivity_df.groupby(["recording_id", "well", "method"], sort=False)
    ordered_keys = sorted(grouped.groups.keys(), key=method_sort_key)

    for key in ordered_keys:
        group = grouped.get_group(key).copy()
        bundle = build_graph_bundle(group)
        # Seed each graph from its identity rather than row position so repeated
        # runs stay stable even if group ordering changes upstream.
        bundle_seed = stable_group_seed(int(args.random_seed), bundle)
        group_node_rows, group_graph_row, group_affiliation, group_nmf_rows = summarize_bundle(
            bundle=bundle,
            louvain_reps=int(args.louvain_reps),
            seed=bundle_seed,
            nmf_max_k=int(args.nmf_max_k),
            skip_nmf=bool(args.skip_nmf),
            compute_small_world=bool(args.compute_small_world),
            n_null_networks=int(args.n_null_networks),
            rewire_iters=int(args.rewire_iters),
        )
        node_rows.extend(group_node_rows)
        graph_rows.append(group_graph_row)
        affiliations.append(group_affiliation)
        for row in group_nmf_rows:
            nmf_rows.append(
                {
                    "recording_id": bundle.recording_id,
                    "div": bundle.div,
                    "well": bundle.well,
                    "method": bundle.method,
                    **row,
                }
            )

    bct_version = importlib_metadata.version("bctpy")
    metadata_payload = {
        "input_csv": str(input_path),
        "outputs_prefix": prefix,
        "bctpy_version": bct_version,
        "parameters": {
            "methods": sorted(connectivity_df["method"].dropna().unique().tolist()),
            "wells": sorted(connectivity_df["well"].dropna().unique().tolist(), key=well_sort_key),
            "louvain_reps": int(args.louvain_reps),
            "random_seed": int(args.random_seed),
            "nmf_max_k": int(args.nmf_max_k),
            "skip_nmf": bool(args.skip_nmf),
            "compute_small_world": bool(args.compute_small_world),
            "n_null_networks": int(args.n_null_networks),
            "rewire_iters": int(args.rewire_iters),
            "consensus_tau": CONSENSUS_TAU,
        },
        "small_world_notes": "Small-world sigma/omega use K null networks from randmio_und and latmio_und; cost scales as O(K x niter x edges). For 16-electrode wells the default adds about 1-2 s per graph; pass --no-small-world for larger plates if needed.",
        "distance_convention": "Weighted shortest-path metrics use D = 1/W for W > 0, else inf.",
        "role_labels": ROLE_LABELS,
        "role_thresholds": ROLE_THRESHOLDS,
        "records_written": {
            "graph_rows": len(graph_rows),
            "node_rows": len(node_rows),
            "affiliation_rows": len(affiliations),
            "nmf_rows": len(nmf_rows),
            "n_hubs_total": int(sum(safe_int(row.get("n_hubs", 0), 0) for row in graph_rows)),
        },
    }
    write_outputs(output_dir, prefix, node_rows, graph_rows, affiliations, nmf_rows, metadata_payload)
    print(f"Groups processed: {len(graph_rows)}")


if __name__ == "__main__":
    main()
