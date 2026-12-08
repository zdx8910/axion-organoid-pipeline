#!/usr/bin/env python3
"""Build cartography role-proportion tables from longitudinal node metrics."""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

from _cartography import ROLE_ORDER
from axion_layouts import extract_div_number, well_sort_key


KEY_COLUMNS = ["recording_id", "div", "well", "method"]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Build long/wide cartography role-proportion tables")
    parser.add_argument("--node-metrics", required=True, help="Longitudinal node-metrics CSV")
    parser.add_argument("--output-dir", required=True, help="Directory for role-proportion outputs")
    parser.add_argument("--prefix", default="network", help="Output prefix")
    parser.add_argument("--skip-existing", action="store_true", help="Skip when both outputs already exist")
    return parser.parse_args()


def normalize_method(value: object) -> str:
    text = "" if value is None else str(value).strip()
    return text if text else "all"


def append_qc_reason(*reasons: object) -> str:
    ordered: List[str] = []
    for reason in reasons:
        text = "" if reason is None else str(reason).strip()
        if not text or text.lower() == "nan":
            continue
        for part in text.split(";"):
            part = part.strip()
            if part and part not in ordered:
                ordered.append(part)
    return ";".join(ordered)


def derive_div_numeric(group: pd.DataFrame) -> float:
    if "div_numeric" in group.columns:
        numeric = pd.to_numeric(group["div_numeric"], errors="coerce")
        if numeric.notna().any():
            return float(numeric.dropna().iloc[0])
    numeric = pd.to_numeric(group["div"], errors="coerce")
    if numeric.notna().any():
        return float(numeric.dropna().iloc[0])
    inferred = extract_div_number(group.iloc[0].get("recording_id", ""))
    return float("nan") if inferred is None else float(inferred)


def sort_key(row: pd.Series) -> Tuple[float, Tuple[int, int, str], str, str, int]:
    div_numeric = pd.to_numeric(pd.Series([row.get("div_numeric")]), errors="coerce").iloc[0]
    return (
        float(div_numeric) if pd.notna(div_numeric) else float("inf"),
        well_sort_key(str(row.get("well", ""))),
        str(row.get("recording_id", "")),
        str(row.get("method", "")),
        ROLE_ORDER.index(str(row.get("role"))) if str(row.get("role")) in ROLE_ORDER else len(ROLE_ORDER),
    )


def main() -> None:
    args = parse_args()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    long_path = output_dir / f"{args.prefix}_cartography_role_proportions_long.csv"
    wide_path = output_dir / f"{args.prefix}_cartography_role_proportions_wide.csv"
    if args.skip_existing and long_path.exists() and wide_path.exists():
        print(f"Skipping existing outputs: {long_path}, {wide_path}")
        return

    node_df = pd.read_csv(args.node_metrics)
    for column in KEY_COLUMNS:
        if column not in node_df.columns:
            raise ValueError(f"Missing required column: {column}")
    node_df["well"] = node_df["well"].astype(str).str.upper()
    node_df["method"] = node_df["method"].map(normalize_method)
    qc_clean = node_df.get("qc_reason", pd.Series("", index=node_df.index)).fillna("").astype(str).str.strip()
    node_df["_qc_clean"] = qc_clean.eq("")
    grouped = node_df.groupby(KEY_COLUMNS, sort=False, dropna=False)

    long_rows: List[Dict[str, object]] = []
    wide_rows: List[Dict[str, object]] = []
    for key, group in grouped:
        recording_id, div, well, method = key
        valid_group = group[group["_qc_clean"]].copy()
        count_active = int(len(valid_group))
        group_qc_reason = ""
        if count_active == 0:
            group_qc_reason = "no_active_nodes"

        role_counts = valid_group["cartography_role"].fillna("unassigned").astype(str).value_counts() if count_active else pd.Series(dtype=int)
        unassigned_count = int(role_counts.get("unassigned", 0))
        frac_unassigned = float(unassigned_count / count_active) if count_active > 0 else float("nan")
        div_numeric = derive_div_numeric(group)
        recording_order = group["recording_order"].iloc[0] if "recording_order" in group.columns else np.nan

        wide_row: Dict[str, object] = {
            "recording_id": recording_id,
            "div": div,
            "well": well,
            "method": method,
            "div_numeric": div_numeric,
            "recording_order": recording_order,
            "frac_unassigned": frac_unassigned,
            "count_active": count_active,
            "qc_reason": group_qc_reason,
        }

        for role in ROLE_ORDER:
            count_role = int(role_counts.get(role, 0))
            proportion = (count_role / count_active) if count_active > 0 else float("nan")
            long_rows.append(
                {
                    "recording_id": recording_id,
                    "div": div,
                    "well": well,
                    "method": method,
                    "div_numeric": div_numeric,
                    "recording_order": recording_order,
                    "role": role,
                    "count": count_role,
                    "proportion": proportion,
                    "count_active": count_active,
                    "frac_unassigned": frac_unassigned,
                    "qc_reason": group_qc_reason,
                }
            )
            wide_row[f"prop_{role}"] = proportion

        wide_rows.append(wide_row)

    long_df = pd.DataFrame(long_rows)
    wide_df = pd.DataFrame(wide_rows)
    if not long_df.empty:
        long_df["_sort_key"] = long_df.apply(sort_key, axis=1)
        long_df = long_df.sort_values("_sort_key").drop(columns="_sort_key").reset_index(drop=True)
    if not wide_df.empty:
        wide_df["_sort_key"] = wide_df.apply(lambda row: sort_key(pd.Series({**row.to_dict(), "role": ROLE_ORDER[0]})), axis=1)
        wide_df = wide_df.sort_values("_sort_key").drop(columns="_sort_key").reset_index(drop=True)

    long_df.to_csv(long_path, index=False)
    wide_df.to_csv(wide_path, index=False)
    print(f"Wrote: {long_path}")
    print(f"Wrote: {wide_path}")


if __name__ == "__main__":
    main()
