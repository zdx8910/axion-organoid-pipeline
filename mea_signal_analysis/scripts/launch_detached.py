#!/usr/bin/env python3
"""Launch a long-running command detached with stdout/stderr redirected to a log.

Example:
  python scripts/launch_detached.py --output-dir outputs/full_run -- \
    python scripts/run_full_pipeline.py --input-dir data --output-root outputs/full_run --skip-existing
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
from pathlib import Path

from _subprocess_utils import hidden_console_creationflags, popen_hidden_console


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Launch a command detached and redirect output to a log file")
    parser.add_argument("--output-dir", required=True, help="Directory that will contain run.log and run_status.json")
    parser.add_argument("--log-file", help="Log file path (default: <output-dir>/run.log)")
    parser.add_argument("--progress-window", action="store_true", help="Open a small GUI window that monitors run progress files")
    parser.add_argument("--progress-interval-s", type=float, default=2.0, help="Progress window refresh interval")
    parser.add_argument("cmd", nargs=argparse.REMAINDER, help="Command to run after --")
    args = parser.parse_args()
    if args.cmd and args.cmd[0] == "--":
        args.cmd = args.cmd[1:]
    if not args.cmd:
        raise ValueError("Provide a command after --")
    return args


def main() -> None:
    args = parse_args()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    log_path = Path(args.log_file).resolve() if args.log_file else output_dir / "run.log"
    log_path.parent.mkdir(parents=True, exist_ok=True)
    log_handle = log_path.open("ab")
    creationflags = 0
    if os.name == "nt":
        creationflags = hidden_console_creationflags(
            getattr(subprocess, "CREATE_NEW_PROCESS_GROUP", 0) | getattr(subprocess, "DETACHED_PROCESS", 0)
        )
    proc = popen_hidden_console(
        list(args.cmd),
        stdin=subprocess.DEVNULL,
        stdout=log_handle,
        stderr=subprocess.STDOUT,
        cwd=str(Path.cwd()),
        close_fds=os.name != "nt",
        start_new_session=os.name != "nt",
        creationflags=creationflags,
    )
    log_handle.close()
    command_text = subprocess.list2cmdline(list(args.cmd))
    print(f"started PID {proc.pid}")
    print(f"log: {log_path}")
    print(f"status: {output_dir / 'run_status.json'}")
    print(f"command: {command_text}")
    if args.progress_window:
        monitor_script = Path(__file__).with_name("monitor_pipeline_progress.py")
        monitor_cmd = [
            sys.executable,
            str(monitor_script),
            "--output-dir",
            str(output_dir),
            "--interval-s",
            str(float(args.progress_interval_s)),
        ]
        monitor_flags = 0
        if os.name == "nt":
            monitor_flags = hidden_console_creationflags(getattr(subprocess, "CREATE_NEW_PROCESS_GROUP", 0))
        monitor = popen_hidden_console(
            monitor_cmd,
            stdin=subprocess.DEVNULL,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
            cwd=str(Path.cwd()),
            close_fds=os.name != "nt",
            start_new_session=os.name != "nt",
            creationflags=monitor_flags,
        )
        print(f"progress PID {monitor.pid}")


if __name__ == "__main__":
    main()
