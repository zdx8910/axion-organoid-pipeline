#!/usr/bin/env python3
"""Small completion-marker helpers for detached long-running jobs."""

from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Iterable


def rel_or_abs(path: Path) -> str:
    try:
        return str(path.resolve())
    except OSError:
        return str(path)


def write_run_status(
    output_dir: Path,
    *,
    status: str,
    started_perf: float,
    n_wells: int = 0,
    n_pairs: int = 0,
    output_paths: Iterable[Path] = (),
    summary: str = "",
    error: str = "",
) -> Path:
    """Write run_status.json and run_summary.txt into output_dir."""
    output_dir.mkdir(parents=True, exist_ok=True)
    runtime = round(time.perf_counter() - started_perf, 6)
    paths = [rel_or_abs(Path(path)) for path in output_paths]
    payload = {
        "status": status,
        "runtime_seconds": runtime,
        "n_wells": int(n_wells),
        "n_pairs": int(n_pairs),
        "output_paths": paths,
    }
    if error:
        payload["error"] = str(error)
    if not summary:
        summary = (
            f"status={status} runtime_seconds={runtime} "
            f"n_wells={int(n_wells)} n_pairs={int(n_pairs)} outputs={len(paths)}"
        )
        if error:
            summary += f" error={error}"
    payload["summary"] = summary
    status_path = output_dir / "run_status.json"
    summary_path = output_dir / "run_summary.txt"
    status_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    summary_path.write_text(summary.rstrip() + "\n", encoding="utf-8")
    return status_path
