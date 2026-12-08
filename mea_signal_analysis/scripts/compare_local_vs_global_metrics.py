#!/usr/bin/env python3
"""Join local and global topology metrics and compute within-DIV z-scores."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd

from _advanced_topology import canonical_prefix


VERSION = "1.0"
KEYS = ["recording_id", "div", "well"]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Compare local motif/spatial metrics against global graph metrics")
    parser.add_argument("--bct-metrics-csv", required=True, help="Stage 4 graph metrics CSV")
    parser.add_argument("--motif-csv", required=True, help="Stage 6 motif metrics CSV")
    parser.add_argument("--spatial-subnetwork-csv", required=True, help="Stage 6 spatial subnetwork metrics CSV")
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--prefix", help="Output prefix")
    parser.add_argument("--method", default="sttc")
    return parser.parse_args()


def normalize_keys(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    for col in KEYS:
        if col not in out.columns:
            out[col] = ""
        out[col] = out[col].astype(str)
    if "well" in out.columns:
        out["well"] = out["well"].str.upper()
    return out


def first_available(df: pd.DataFrame, candidates: List[str]) -> str | None:
    for col in candidates:
        if col in df.columns:
            return col
    return None


def zscore_within_div(df: pd.DataFrame, columns: List[str]) -> pd.DataFrame:
    out = df.copy()
    for col in columns:
        values = pd.to_numeric(out[col], errors="coerce")
        out[f"{col}_z_within_div"] = out.groupby("div")[col].transform(
            lambda s: (pd.to_numeric(s, errors="coerce") - pd.to_numeric(s, errors="coerce").mean()) / pd.to_numeric(s, errors="coerce").std(ddof=0)
        )
        out.loc[values.isna(), f"{col}_z_within_div"] = np.nan
    return out


def main() -> None:
    args = parse_args()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    bct_path = Path(args.bct_metrics_csv).resolve()
    prefix = canonical_prefix(bct_path, args.prefix)
    bct = normalize_keys(pd.read_csv(bct_path))
    motif = normalize_keys(pd.read_csv(args.motif_csv))
    spatial = normalize_keys(pd.read_csv(args.spatial_subnetwork_csv))
    if "method" in bct.columns:
        bct = bct[bct["method"].astype(str) == str(args.method)].copy()
    if "method" in motif.columns:
        motif = motif[motif["method"].astype(str) == str(args.method)].copy()
    if "method" in spatial.columns:
        spatial = spatial[spatial["method"].astype(str) == str(args.method)].copy()

    sigma_col = first_available(bct, ["small_world_sigma", "sigma"])
    omega_col = first_available(bct, ["small_world_omega", "omega"])
    global_cols = {name: col for name, col in {"sigma": sigma_col, "omega": omega_col, "global_efficiency": "global_efficiency", "modularity_Q": "modularity_Q"}.items() if col in bct.columns}
    bct_keep = bct[KEYS + list(global_cols.values())].rename(columns={value: key for key, value in global_cols.items()}).drop_duplicates(KEYS)

    motif_rows: Dict[str, pd.DataFrame] = {}
    if {"metric", "z_score"}.issubset(motif.columns):
        motif_wide = motif.pivot_table(index=KEYS, columns="metric", values="z_score", aggfunc="mean").reset_index()
        motif_wide = motif_wide.rename(columns={col: f"motif_z_3node_{col}" for col in motif_wide.columns if col not in KEYS})
    else:
        motif_wide = motif[KEYS + [col for col in motif.columns if col.startswith("motif_z_3node_")]].drop_duplicates(KEYS)

    if "subnetwork" in spatial.columns and "density" in spatial.columns:
        density_wide = spatial.pivot_table(index=KEYS, columns="subnetwork", values="density", aggfunc="mean").reset_index()
        rename_density = {
            "short_range": "short_range_density",
            "long_range": "long_range_density",
        }
        density_wide = density_wide.rename(columns={key: value for key, value in rename_density.items() if key in density_wide.columns})
    else:
        density_wide = pd.DataFrame(columns=KEYS)
    spatial_all = spatial[spatial.get("subnetwork", "all_edges").astype(str).eq("all_edges")].copy() if "subnetwork" in spatial.columns else spatial.copy()
    spatial_cols = [col for col in ["kcore_max", "local_efficiency_mean", "mean_local_efficiency", "short_range_density", "long_range_density", "short_range_segregation_index", "long_range_integration_index"] if col in spatial_all.columns]
    spatial_keep = spatial_all[KEYS + spatial_cols].drop_duplicates(KEYS)
    if "mean_local_efficiency" in spatial_keep.columns and "local_efficiency_mean" not in spatial_keep.columns:
        spatial_keep = spatial_keep.rename(columns={"mean_local_efficiency": "local_efficiency_mean"})
    spatial_keep = spatial_keep.merge(density_wide[[col for col in density_wide.columns if col in KEYS + ["short_range_density", "long_range_density"]]], on=KEYS, how="outer")

    joined = bct_keep.merge(motif_wide, on=KEYS, how="outer").merge(spatial_keep, on=KEYS, how="outer")
    for required_col in ["sigma", "omega", "global_efficiency", "modularity_Q", "kcore_max", "local_efficiency_mean", "short_range_density", "long_range_density"]:
        if required_col not in joined.columns:
            joined[required_col] = np.nan
    numeric_cols = [col for col in joined.columns if col not in KEYS and pd.api.types.is_numeric_dtype(pd.to_numeric(joined[col], errors="coerce"))]
    for col in numeric_cols:
        joined[col] = pd.to_numeric(joined[col], errors="coerce")
    joined = zscore_within_div(joined, numeric_cols)
    corr = joined[numeric_cols].corr(method="spearman")

    out_path = output_dir / f"{prefix}_local_vs_global.csv"
    corr_path = output_dir / f"{prefix}_local_vs_global_correlations.csv"
    metadata_path = output_dir / f"{prefix}_local_vs_global_metadata.json"
    joined.to_csv(out_path, index=False)
    corr.to_csv(corr_path)
    metadata = {
        "version": VERSION,
        "inputs": {"bct_metrics_csv": str(bct_path), "motif_csv": str(Path(args.motif_csv).resolve()), "spatial_subnetwork_csv": str(Path(args.spatial_subnetwork_csv).resolve())},
        "outputs_prefix": prefix,
        "parameters": {"method": args.method},
        "records_written": {"joined_rows": len(joined), "correlation_columns": len(corr.columns)},
    }
    metadata_path.write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    print(f"Wrote: {out_path}")
    print(f"Wrote: {corr_path}")
    print(f"Wrote: {metadata_path}")


if __name__ == "__main__":
    main()
