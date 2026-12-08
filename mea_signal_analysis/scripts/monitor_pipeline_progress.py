#!/usr/bin/env python3
"""Show a small real-time progress window for detached MEA pipeline runs."""

from __future__ import annotations

import argparse
import json
import re
import time
from pathlib import Path
from typing import Any


STAGE_RE = re.compile(r"\[(\d+)/(\d+)\]\s+(.+)")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Open a progress window for a detached MEA pipeline output directory")
    parser.add_argument("--output-dir", required=True, help="Pipeline output directory containing pipeline_manifest.json and run_status.json")
    parser.add_argument("--interval-s", type=float, default=2.0, help="Refresh interval in seconds")
    parser.add_argument("--tail-lines", type=int, default=18, help="Number of recent pipeline.log lines to show")
    parser.add_argument("--once", action="store_true", help="Print one text snapshot instead of opening a window")
    return parser.parse_args()


def read_json(path: Path) -> dict[str, Any] | None:
    if not path.exists():
        return None
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None


def read_tail(path: Path, max_bytes: int = 65536) -> str:
    if not path.exists():
        return ""
    try:
        with path.open("rb") as handle:
            handle.seek(0, 2)
            size = handle.tell()
            handle.seek(max(0, size - max_bytes), 0)
            return handle.read().decode("utf-8", errors="replace")
    except OSError:
        return ""


def latest_stage_from_log(text: str) -> tuple[int, int, str] | None:
    latest: tuple[int, int, str] | None = None
    for line in text.splitlines():
        match = STAGE_RE.search(line)
        if match:
            latest = (int(match.group(1)), int(match.group(2)), match.group(3).strip())
    return latest


def snapshot(output_dir: Path, tail_lines: int) -> dict[str, Any]:
    status_path = output_dir / "run_status.json"
    summary_path = output_dir / "run_summary.txt"
    manifest_path = output_dir / "pipeline_manifest.json"
    log_path = output_dir / "pipeline.log"
    run_status = read_json(status_path)
    manifest = read_json(manifest_path) or {}
    log_tail_text = read_tail(log_path)
    tail = "\n".join(log_tail_text.splitlines()[-max(1, int(tail_lines)) :])
    latest = latest_stage_from_log(log_tail_text)

    status = "running"
    summary = ""
    progress_percent = 0.0
    current_stage = "Waiting for first stage..."
    if latest is not None:
        current, total, text = latest
        progress_percent = min(99.0, max(0.0, (float(current) / float(total)) * 100.0))
        current_stage = f"[{current}/{total}] {text}"
    stages = manifest.get("stages", [])
    errors = manifest.get("errors", [])
    if isinstance(stages, list) and stages:
        last = stages[-1]
        if isinstance(last, dict):
            current_stage = str(last.get("name") or current_stage)
    if run_status:
        status = str(run_status.get("status", "finished"))
        progress_percent = 100.0
        summary = str(run_status.get("summary", ""))
        current_stage = summary or current_stage
    elif summary_path.exists():
        try:
            summary = summary_path.read_text(encoding="utf-8").strip()
        except OSError:
            summary = ""

    return {
        "status": status,
        "progress_percent": progress_percent,
        "current_stage": current_stage,
        "stage_records": len(stages) if isinstance(stages, list) else 0,
        "errors": len(errors) if isinstance(errors, list) else 0,
        "summary": summary,
        "tail": tail,
        "status_path": str(status_path),
        "manifest_path": str(manifest_path),
        "log_path": str(log_path),
    }


def print_once(output_dir: Path, tail_lines: int) -> None:
    snap = snapshot(output_dir, tail_lines)
    print(json.dumps(snap, indent=2))


def open_window(output_dir: Path, interval_s: float, tail_lines: int) -> None:
    import tkinter as tk
    from tkinter import ttk

    root = tk.Tk()
    root.title(f"MEA Pipeline Progress - {output_dir.name}")
    root.geometry("920x620")

    status_var = tk.StringVar(value="status: starting")
    stage_var = tk.StringVar(value="stage: waiting")
    counts_var = tk.StringVar(value="records: 0 errors: 0")
    paths_var = tk.StringVar(value=str(output_dir))
    summary_var = tk.StringVar(value="")
    progress_var = tk.DoubleVar(value=0.0)

    frame = ttk.Frame(root, padding=12)
    frame.pack(fill="both", expand=True)
    ttk.Label(frame, textvariable=status_var, font=("Segoe UI", 12, "bold")).pack(anchor="w")
    ttk.Label(frame, textvariable=stage_var, wraplength=880).pack(anchor="w", pady=(6, 0))
    progress = ttk.Progressbar(frame, maximum=100.0, variable=progress_var)
    progress.pack(fill="x", pady=10)
    ttk.Label(frame, textvariable=counts_var).pack(anchor="w")
    ttk.Label(frame, textvariable=summary_var, wraplength=880).pack(anchor="w", pady=(4, 0))
    ttk.Label(frame, textvariable=paths_var, wraplength=880).pack(anchor="w", pady=(4, 8))

    text = tk.Text(frame, height=24, wrap="none")
    text.pack(fill="both", expand=True)
    text.configure(state="disabled")

    def refresh() -> None:
        snap = snapshot(output_dir, tail_lines)
        status_var.set(f"status: {snap['status']}   progress: {snap['progress_percent']:.1f}%")
        stage_var.set(f"stage: {snap['current_stage']}")
        counts_var.set(f"stage records: {snap['stage_records']}   errors: {snap['errors']}")
        summary_var.set(str(snap.get("summary", "")))
        paths_var.set(f"status: {snap['status_path']}   log: {snap['log_path']}")
        progress_var.set(float(snap["progress_percent"]))
        text.configure(state="normal")
        text.delete("1.0", "end")
        text.insert("1.0", str(snap["tail"]))
        text.configure(state="disabled")
        root.after(max(500, int(float(interval_s) * 1000)), refresh)

    refresh()
    root.mainloop()


def main() -> None:
    args = parse_args()
    output_dir = Path(args.output_dir).resolve()
    if args.once:
        print_once(output_dir, int(args.tail_lines))
        return
    open_window(output_dir, float(args.interval_s), int(args.tail_lines))


if __name__ == "__main__":
    main()
