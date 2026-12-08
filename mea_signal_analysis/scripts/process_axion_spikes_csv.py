#!/usr/bin/env python3
"""Process Axion spike-export CSV files into channel/well summaries."""

from __future__ import annotations

import argparse
import csv
import json
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

from axion_layouts import (
    ELECTRODE_ALIASES,
    TIME_ALIASES,
    WELL_ALIASES,
    detect_plate_layout,
    infer_well_from_electrode,
    normalize_header,
    resolve_column,
    try_parse_float,
    well_sort_key,
)


@dataclass
class Stats:
    spike_count: int = 0
    min_t: Optional[float] = None
    max_t: Optional[float] = None

    def update(self, t: float) -> None:
        self.spike_count += 1
        if self.min_t is None or t < self.min_t:
            self.min_t = t
        if self.max_t is None or t > self.max_t:
            self.max_t = t

    @property
    def duration_s(self) -> float:
        if self.min_t is None or self.max_t is None:
            return 0.0
        return max(0.0, self.max_t - self.min_t)

    @property
    def firing_rate_hz(self) -> float:
        d = self.duration_s
        if d <= 0:
            return 0.0
        return self.spike_count / d

def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Process Axion spike CSV to summary tables")
    parser.add_argument("--input", required=True, help="Path to Axion spike CSV")
    parser.add_argument("--output-dir", required=True, help="Directory for summary outputs")
    parser.add_argument("--prefix", default="mea", help="Output filename prefix")
    parser.add_argument("--encoding", default="utf-8-sig", help="CSV encoding")
    return parser.parse_args()

def add_metadata_field(store: Dict[str, object], key: str, value: str) -> None:
    if key == "":
        return
    if key not in store:
        store[key] = value
        return
    existing = store[key]
    if existing == value:
        return
    if isinstance(existing, list):
        if value not in existing:
            existing.append(value)
        return
    store[key] = [existing, value]


def main() -> None:
    args = parse_args()
    input_path = Path(args.input)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    if not input_path.exists():
        raise FileNotFoundError(f"Input file not found: {input_path}")

    channel_stats: Dict[Tuple[str, str], Stats] = defaultdict(Stats)
    well_stats: Dict[str, Stats] = defaultdict(Stats)
    total_rows = 0
    skipped_rows = 0
    well_inferred_rows = 0
    unresolved_well_rows = 0
    malformed_electrode_samples: List[str] = []
    extracted_input_metadata: Dict[str, object] = {}

    with input_path.open("r", encoding=args.encoding, newline="") as f:
        reader = csv.DictReader(f)
        if not reader.fieldnames:
            raise ValueError("CSV has no header row")

        time_col = resolve_column(reader.fieldnames, TIME_ALIASES, required=True)
        electrode_col = resolve_column(reader.fieldnames, ELECTRODE_ALIASES, required=True)
        well_col = resolve_column(reader.fieldnames, WELL_ALIASES, required=False)
        header_cols = list(reader.fieldnames)
        metadata_key_col = header_cols[0] if len(header_cols) >= 1 else None
        metadata_value_col = header_cols[1] if len(header_cols) >= 2 else None

        for row in reader:
            total_rows += 1
            if metadata_key_col and metadata_value_col:
                meta_key = (row.get(metadata_key_col) or "").strip()
                meta_value = (row.get(metadata_value_col) or "").strip()
                if meta_key:
                    add_metadata_field(extracted_input_metadata, meta_key, meta_value)
            raw_time = (row.get(time_col) or "").strip()
            t = try_parse_float(raw_time)
            if t is None:
                skipped_rows += 1
                continue
            electrode = (row.get(electrode_col) or "").strip() or "UNKNOWN_ELECTRODE"
            well = (row.get(well_col) or "").strip() if well_col else ""
            if well == "":
                inferred_well = infer_well_from_electrode(electrode)
                if inferred_well is not None:
                    well = inferred_well
                    well_inferred_rows += 1
                else:
                    well = "NA"
                    unresolved_well_rows += 1
                    if electrode not in malformed_electrode_samples and len(malformed_electrode_samples) < 20:
                        malformed_electrode_samples.append(electrode)

            channel_stats[(well, electrode)].update(t)
            well_stats[well].update(t)

    channel_out = out_dir / f"{args.prefix}_channel_summary.csv"
    with channel_out.open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(
            [
                "well",
                "electrode",
                "spike_count",
                "start_time_s",
                "end_time_s",
                "duration_s",
                "firing_rate_hz",
            ]
        )
        for (well, electrode), st in sorted(channel_stats.items()):
            writer.writerow(
                [
                    well,
                    electrode,
                    st.spike_count,
                    f"{st.min_t:.6f}" if st.min_t is not None else "",
                    f"{st.max_t:.6f}" if st.max_t is not None else "",
                    f"{st.duration_s:.6f}",
                    f"{st.firing_rate_hz:.6f}",
                ]
            )

    well_out = out_dir / f"{args.prefix}_well_summary.csv"
    channels_by_well: Dict[str, List[float]] = defaultdict(list)
    for (well, _electrode), st in channel_stats.items():
        channels_by_well[well].append(st.firing_rate_hz)

    with well_out.open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(
            [
                "well",
                "spike_count",
                "active_channels",
                "start_time_s",
                "end_time_s",
                "duration_s",
                "well_firing_rate_hz",
                "mean_channel_firing_rate_hz",
            ]
        )
        for well, st in sorted(well_stats.items()):
            rates = channels_by_well[well]
            mean_rate = sum(rates) / len(rates) if rates else 0.0
            writer.writerow(
                [
                    well,
                    st.spike_count,
                    len(rates),
                    f"{st.min_t:.6f}" if st.min_t is not None else "",
                    f"{st.max_t:.6f}" if st.max_t is not None else "",
                    f"{st.duration_s:.6f}",
                    f"{st.firing_rate_hz:.6f}",
                    f"{mean_rate:.6f}",
                ]
            )

    metadata = {
        "input_csv": str(input_path),
        "total_rows": total_rows,
        "rows_used": total_rows - skipped_rows,
        "rows_skipped_non_numeric_time": skipped_rows,
        "well_assignment": {
            "source_column": well_col,
            "rows_inferred_from_electrode": well_inferred_rows,
            "rows_unresolved": unresolved_well_rows,
            "sample_unresolved_electrodes": malformed_electrode_samples,
        },
        "resolved_columns": {
            "time": time_col,
            "electrode": electrode_col,
            "well": well_col,
        },
        "outputs": {
            "channel_summary_csv": str(channel_out),
            "well_summary_csv": str(well_out),
        },
    }
    input_metadata = {
        "input_csv": str(input_path),
        "metadata_key_column": metadata_key_col,
        "metadata_value_column": metadata_value_col,
        "extracted_fields": extracted_input_metadata,
    }
    plate_layout = detect_plate_layout(extracted_input_metadata, sorted(well_stats.keys(), key=well_sort_key))
    metadata["plate"] = {
        "plate_type": plate_layout.plate_type,
        "well_count": plate_layout.well_count,
        "rows": plate_layout.rows,
        "cols": plate_layout.cols,
        "observed_wells": sorted(well_stats.keys(), key=well_sort_key),
        "electrodes_per_well": plate_layout.electrodes_per_well,
    }
    meta_out = out_dir / f"{args.prefix}_run_metadata.json"
    input_meta_out = out_dir / f"{args.prefix}_input_metadata.json"
    meta_out.write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    input_meta_out.write_text(json.dumps(input_metadata, indent=2), encoding="utf-8")

    print(f"Wrote: {channel_out}")
    print(f"Wrote: {well_out}")
    print(f"Wrote: {meta_out}")
    print(f"Wrote: {input_meta_out}")


if __name__ == "__main__":
    main()
