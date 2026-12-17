#!/usr/bin/env python3
"""Shared Axion plate-layout and label parsing helpers."""

from __future__ import annotations

import re
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple


TIME_ALIASES = ["time (s)", "time", "timestamp", "spike time", "spiketime", "time_s"]
ELECTRODE_ALIASES = ["electrode", "channel", "electrode name", "channel label"]
WELL_ALIASES = ["well", "well label", "well id", "wellname"]

ELECTRODE_WELL_PATTERN = re.compile(r"^\s*([A-Za-z]+\d+)_")
WELL_LABEL_PATTERN = re.compile(r"^\s*([A-Za-z]+)(\d+)\s*$")
DIV_PATTERN = re.compile(r"DIV[_\s-]*(\d+)", re.IGNORECASE)


@dataclass(frozen=True)
class PlateLayout:
    plate_type: str
    well_count: int
    rows: int
    cols: int
    electrodes_per_well: int = 16


PLATE_LAYOUTS: Dict[int, PlateLayout] = {
    6: PlateLayout("CytoView MEA 6", 6, 2, 3, electrodes_per_well=64),
    12: PlateLayout("CytoView MEA 12", 12, 3, 4, electrodes_per_well=64),
    24: PlateLayout("CytoView MEA 24", 24, 4, 6),
    48: PlateLayout("CytoView MEA 48", 48, 6, 8),
    96: PlateLayout("CytoView MEA 96", 96, 8, 12),
}


def normalize_header(name: str) -> str:
    return " ".join(name.strip().lower().replace("_", " ").split())


def resolve_column(headers: Iterable[str], aliases: Sequence[str], required: bool = True) -> Optional[str]:
    normalized_to_original = {normalize_header(h): h for h in headers}
    for alias in aliases:
        if alias in normalized_to_original:
            return normalized_to_original[alias]
    if required:
        raise ValueError(
            f"Required column missing. Expected one of: {list(aliases)}. "
            f"Available headers: {list(headers)}"
        )
    return None


def try_parse_float(text: str) -> Optional[float]:
    if text == "":
        return None
    try:
        return float(text)
    except ValueError:
        return None


def infer_well_from_electrode(electrode: str) -> Optional[str]:
    match = ELECTRODE_WELL_PATTERN.match(electrode)
    if not match:
        return None
    return match.group(1).upper()


def parse_well_label(value: str) -> Optional[Tuple[int, int]]:
    match = WELL_LABEL_PATTERN.match(value)
    if not match:
        return None
    row_label, col_text = match.groups()
    row_idx = 0
    for char in row_label.upper():
        row_idx = row_idx * 26 + (ord(char) - ord("A") + 1)
    return row_idx, int(col_text)


def well_sort_key(well: str) -> Tuple[int, int, str]:
    parsed = parse_well_label(well.strip().upper())
    if parsed is None:
        return (999, 999, well.strip().upper())
    row_idx, col_idx = parsed
    return (row_idx, col_idx, well.strip().upper())


def row_label(index_1_based: int) -> str:
    value = max(1, int(index_1_based))
    chars: List[str] = []
    while value > 0:
        value, rem = divmod(value - 1, 26)
        chars.append(chr(ord("A") + rem))
    return "".join(reversed(chars))


def generate_well_names(rows: int, cols: int) -> List[str]:
    wells = []
    for row_idx in range(1, rows + 1):
        prefix = row_label(row_idx)
        for col_idx in range(1, cols + 1):
            wells.append(f"{prefix}{col_idx}")
    return wells


def detect_plate_layout(metadata_fields: Dict[str, object], observed_wells: Sequence[str]) -> PlateLayout:
    raw_plate_type = ""
    for key in ("Plate Type", "PlateType", "plate_type", "plate type"):
        value = metadata_fields.get(key)
        if value:
            raw_plate_type = str(value).strip()
            break

    if raw_plate_type:
        match = re.search(r"(\d+)", raw_plate_type)
        if match:
            count = int(match.group(1))
            if count in PLATE_LAYOUTS:
                return PLATE_LAYOUTS[count]

    parsed_wells = [parse_well_label(w) for w in observed_wells if parse_well_label(w) is not None]
    if parsed_wells:
        max_row = max(row for row, _ in parsed_wells)
        max_col = max(col for _, col in parsed_wells)
        candidates = [
            layout
            for layout in PLATE_LAYOUTS.values()
            if layout.rows >= max_row and layout.cols >= max_col and layout.well_count >= len(parsed_wells)
        ]
        if candidates:
            return min(candidates, key=lambda item: item.well_count)

    return PLATE_LAYOUTS[6]


def parse_channel_coords(value: object) -> Optional[Tuple[int, int]]:
    text = str(value).strip()
    if text == "":
        return None

    if "_" in text:
        tail = text.split("_")[-1]
        if tail.isdigit():
            text = tail

    if text.isdigit():
        if len(text) == 2:
            x = int(text[0])
            y = int(text[1])
            if 1 <= x <= 8 and 1 <= y <= 8:
                return (x, y)
        num = int(text)
        if 1 <= num <= 16:
            x = ((num - 1) % 4) + 1
            y = ((num - 1) // 4) + 1
            return (x, y)
    return None


def parse_channel_id(value: object) -> Optional[int]:
    coords = parse_channel_coords(value)
    if coords is None:
        return None
    x, y = coords
    return x * 10 + y


def infer_channel_grid_size(values: Iterable[object], default: int = 4) -> int:
    max_x = 0
    max_y = 0
    for value in values:
        coords = parse_channel_coords(value)
        if coords is None:
            continue
        x, y = coords
        max_x = max(max_x, x)
        max_y = max(max_y, y)
    size = max(max_x, max_y)
    return size if size > 0 else default


def generate_grid_channel_ids(grid_size: int) -> List[int]:
    size = max(1, int(grid_size))
    return [x * 10 + y for y in range(1, size + 1) for x in range(1, size + 1)]


def generate_well_electrode_labels(well: str, electrodes_per_well: int) -> List[str]:
    size = int(round(math.sqrt(max(1, int(electrodes_per_well)))))
    if size * size != int(electrodes_per_well):
        return []
    return [f"{well}_{channel_id}" for channel_id in generate_grid_channel_ids(size)]


def channel_to_xy(channel_id: int) -> Tuple[float, float]:
    tens, ones = divmod(channel_id, 10)
    return float(tens - 1), float(ones - 1)


def sanitize_recording_id(path_like: str) -> str:
    stem = Path(path_like).stem
    stem = re.sub(r"_spike_list(?:_[A-Za-z0-9._-]+)?$", "", stem, flags=re.IGNORECASE)
    stem = re.sub(r"[^A-Za-z0-9._-]+", "_", stem).strip("_")
    return stem or "recording"


def extract_div_number(*texts: object) -> Optional[int]:
    for text in texts:
        if not text:
            continue
        match = DIV_PATTERN.search(str(text))
        if match:
            return int(match.group(1))
    return None


def coerce_text(value: object) -> str:
    return "" if value is None else str(value).strip()
