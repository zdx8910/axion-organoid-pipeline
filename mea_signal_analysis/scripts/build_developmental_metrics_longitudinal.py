#!/usr/bin/env python3
"""Join longitudinal firing and burst summaries into one developmental-metrics table."""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List

import pandas as pd

from axion_layouts import extract_div_number


WELL_ALIASES = {
    "recording_id": ["recording_id", "recording_prefix"],
    "div": ["div"],
    "well": ["well"],
    "active_electrodes": ["active_electrodes", "active_channels"],
    "mean_firing_rate_hz": ["mean_firing_rate_hz", "mfr_hz", "mean_channel_firing_rate_hz"],
}

BURST_ALIASES = {
    "recording_id": ["recording_id", "recording_prefix"],
    "div": ["div"],
    "well": ["well"],
    "fraction_in_network_bursts": ["fraction_in_network_bursts", "fraction_spikes_in_bursts"],
    "network_bursts_per_min": ["network_bursts_per_min", "burst_rate_per_min"],
    "mean_isi_within_bursts_ms": ["mean_isi_within_bursts_ms"],
    "mean_isi_outside_bursts_ms": ["mean_isi_outside_bursts_ms"],
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Build developmental metrics longitudinal CSV from well and burst summaries")
    parser.add_argument("--well-summary", required=True, help="Longitudinal well-summary CSV")
    parser.add_argument("--burst-summary", required=True, help="Longitudinal burst-summary CSV")
    parser.add_argument("--output-csv", required=True, help="Output joined CSV")
    return parser.parse_args()


def resolve_aliases(df: pd.DataFrame, aliases: Dict[str, List[str]], label: str) -> pd.DataFrame:
    rename_map: Dict[str, str] = {}
    missing: List[str] = []
    for canonical, candidates in aliases.items():
        found = next((candidate for candidate in candidates if candidate in df.columns), None)
        if found is None:
            missing.append(canonical)
        else:
            rename_map[found] = canonical
    if missing:
        raise ValueError(f"Missing required {label} columns: {missing}. Found columns: {list(df.columns)}")
    out = df.rename(columns=rename_map).copy()
    if "recording_id" not in out.columns and "recording_prefix" in out.columns:
        out["recording_id"] = out["recording_prefix"]
    if "div" not in out.columns and "recording_id" in out.columns:
        out["div"] = out["recording_id"].map(lambda value: extract_div_number(value))
    out["well"] = out["well"].astype(str).str.upper()
    out["div"] = pd.to_numeric(out["div"], errors="coerce")
    return out


def main() -> None:
    args = parse_args()
    well_df = resolve_aliases(pd.read_csv(args.well_summary), WELL_ALIASES, "well summary")
    burst_df = resolve_aliases(pd.read_csv(args.burst_summary), BURST_ALIASES, "burst summary")

    well_keep = ["recording_id", "div", "well", "active_electrodes", "mean_firing_rate_hz"]
    burst_keep = [
        "recording_id",
        "div",
        "well",
        "fraction_in_network_bursts",
        "network_bursts_per_min",
        "mean_isi_within_bursts_ms",
        "mean_isi_outside_bursts_ms",
    ]
    joined = well_df[well_keep].merge(
        burst_df[burst_keep],
        on=["recording_id", "div", "well"],
        how="outer",
        validate="one_to_one",
    )
    joined = joined.sort_values(["div", "well", "recording_id"]).reset_index(drop=True)

    output_path = Path(args.output_csv).resolve()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    joined.to_csv(output_path, index=False)
    print(f"Wrote: {output_path}")
    print(f"Rows written: {len(joined)}")


if __name__ == "__main__":
    main()
