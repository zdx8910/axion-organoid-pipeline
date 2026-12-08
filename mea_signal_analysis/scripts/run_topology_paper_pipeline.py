#!/usr/bin/env python3
"""Run the topology-paper MEA analysis pipeline end to end."""

from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime, timezone
from importlib import metadata as importlib_metadata
from pathlib import Path
from typing import List

import pandas as pd

from _subprocess_utils import run_hidden_console


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run bioRxiv-style topology paper pipeline")
    parser.add_argument("--input-dir", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--pattern", default="*_spike_list.csv")
    parser.add_argument("--recursive", action="store_true")
    parser.add_argument("--wells", help="Optional comma-separated well subset")
    parser.add_argument("--representative-well", default="B2")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--graph-nulls", type=int, default=100)
    parser.add_argument("--motif-rewirings", type=int, default=1000)
    return parser.parse_args()


def run(cmd: List[str], cwd: Path, commands: List[dict[str, object]]) -> None:
    print("$ " + " ".join(f'"{part}"' if " " in str(part) else str(part) for part in cmd))
    proc = run_hidden_console(cmd, cwd=str(cwd), text=True)
    commands.append({"cmd": cmd, "returncode": proc.returncode})
    if proc.returncode != 0:
        raise RuntimeError(f"Command failed with exit code {proc.returncode}: {' '.join(cmd)}")


def list_inputs(input_dir: Path, pattern: str, recursive: bool) -> List[str]:
    paths = input_dir.rglob(pattern) if recursive else input_dir.glob(pattern)
    return [str(path.resolve()) for path in sorted(paths) if path.is_file()]


def package_versions() -> dict[str, str]:
    packages = ["numpy", "pandas", "matplotlib", "seaborn", "scipy", "networkx", "bctpy", "powerlaw", "scikit-learn"]
    out: dict[str, str] = {}
    for package in packages:
        try:
            out[package] = importlib_metadata.version(package)
        except Exception:
            out[package] = "not_installed"
    return out


def git_hash(script_dir: Path) -> str:
    try:
        proc = run_hidden_console(["git", "rev-parse", "--short", "HEAD"], cwd=str(script_dir), capture_output=True, text=True)
        return proc.stdout.strip() if proc.returncode == 0 else ""
    except Exception:
        return ""


def all_outputs(root: Path) -> List[str]:
    return [str(path.resolve()) for path in sorted(root.rglob("*")) if path.is_file()]


def metric_summary(graph_dir: Path, motifs_dir: Path) -> pd.DataFrame:
    graph_rows = []
    for path in sorted(graph_dir.glob("graph_metrics_*.csv")):
        try:
            df = pd.read_csv(path)
        except pd.errors.EmptyDataError:
            continue
        if not df.empty:
            graph_rows.append(df)
    if not graph_rows:
        return pd.DataFrame()
    graph = pd.concat(graph_rows, ignore_index=True)
    wide = graph.pivot_table(index=["recording_id", "well"], columns="metric", values="value", aggfunc="first", dropna=False).reset_index()
    rich_rows = []
    for path in sorted(motifs_dir.glob("richclub_*.csv")):
        try:
            df = pd.read_csv(path)
        except pd.errors.EmptyDataError:
            continue
        if not df.empty:
            rich_rows.append(df)
    if rich_rows:
        rich = pd.concat(rich_rows, ignore_index=True)
        rich_pass = rich[rich["in_rich_club"].astype(str).str.lower().isin(["true", "1"])]
        kstars = rich_pass.groupby(["recording_id", "well"])["k"].min().reset_index(name="k_star")
        wide = wide.merge(kstars, on=["recording_id", "well"], how="left")
    cols = ["recording_id", "well", "sigma_er", "omega_ws", "modularity_Q", "powerlaw_alpha", "k_star"]
    return wide[[c for c in cols if c in wide.columns]].sort_values(["recording_id", "well"])


def qc_flags(batch_dir: Path, graph_dir: Path, motifs_dir: Path) -> pd.DataFrame:
    rows = []
    well_path = batch_dir / "combined_well_summary.csv"
    if well_path.exists():
        well = pd.read_csv(well_path, dtype=str, keep_default_na=False)
        for row in well.itertuples(index=False):
            reason = getattr(row, "qc_reasons", "")
            status = getattr(row, "qc_status", "")
            if reason or status != "PASS":
                rows.append({"stage": "batch", "recording_id": getattr(row, "recording_prefix", ""), "well": getattr(row, "well", ""), "qc_status": status, "qc_reason": reason})
    for path in sorted(graph_dir.glob("graph_metrics_*.csv")):
        try:
            df = pd.read_csv(path, dtype=str, keep_default_na=False)
        except pd.errors.EmptyDataError:
            continue
        for _, row in df[df.get("qc_reason", "") != ""].iterrows():
            rows.append({"stage": "graph", "recording_id": row.get("recording_id", ""), "well": row.get("well", ""), "qc_status": "REVIEW", "qc_reason": row.get("qc_reason", "")})
    for path in sorted(motifs_dir.glob("motif_richclub_*_metadata.json")):
        payload = json.loads(path.read_text(encoding="utf-8"))
        if payload.get("qc_reason"):
            rows.append({"stage": "motif", "recording_id": payload.get("recording_id", ""), "well": payload.get("well", ""), "qc_status": "REVIEW", "qc_reason": payload.get("qc_reason", "")})
    return pd.DataFrame(rows)


def main() -> None:
    args = parse_args()
    script_dir = Path(__file__).resolve().parent
    input_dir = Path(args.input_dir).resolve()
    output_dir = Path(args.output_dir).resolve()
    batch_dir = output_dir / "batch"
    connectivity_dir = output_dir / "connectivity"
    graph_dir = output_dir / "graph"
    motifs_dir = output_dir / "motifs"
    figures_dir = output_dir / "figures"
    for path in (batch_dir, connectivity_dir, graph_dir, motifs_dir, figures_dir):
        path.mkdir(parents=True, exist_ok=True)
    py = sys.executable
    commands: List[dict[str, object]] = []

    batch_cmd = [py, str(script_dir / "run_all_mea_pipeline.py"), "--input-dir", str(input_dir), "--output-dir", str(batch_dir), "--pattern", args.pattern, "--combined-prefix", "combined"]
    if args.recursive:
        batch_cmd.append("--recursive")
    run(batch_cmd, script_dir, commands)

    for dt in (5, 10, 20, 50):
        cmd = [py, str(script_dir / "compute_functional_connectivity.py"), "--input-dir", str(input_dir), "--output-dir", str(connectivity_dir), "--pattern", args.pattern, "--dt-ms", str(dt), "--shuffle", "--seed", str(args.seed)]
        if args.recursive:
            cmd.append("--recursive")
        if args.wells:
            cmd.extend(["--wells", args.wells])
        run(cmd, script_dir, commands)

    graph_cmd = [py, str(script_dir / "compute_graph_metrics.py"), "--input-dir", str(connectivity_dir), "--output-dir", str(graph_dir), "--pattern", "connectivity_*_dt20ms.csv", "--percentile", "95", "--n-nulls", str(args.graph_nulls), "--seed", str(args.seed)]
    run(graph_cmd, script_dir, commands)

    motif_cmd = [py, str(script_dir / "compute_motifs_richclub.py"), "--input-dir", str(connectivity_dir), "--output-dir", str(motifs_dir), "--pattern", "connectivity_*_dt20ms.csv", "--percentile", "95", "--n-rewirings", str(args.motif_rewirings), "--seed", str(args.seed)]
    run(motif_cmd, script_dir, commands)

    fig_cmd = [
        py,
        str(script_dir / "make_paper_figures.py"),
        "--input-dir",
        str(input_dir),
        "--batch-dir",
        str(batch_dir),
        "--connectivity-dir",
        str(connectivity_dir),
        "--graph-dir",
        str(graph_dir),
        "--motifs-dir",
        str(motifs_dir),
        "--output-dir",
        str(figures_dir),
        "--pattern",
        args.pattern,
        "--representative-well",
        args.representative_well,
        "--dt-ms",
        "20",
    ]
    if args.recursive:
        fig_cmd.append("--recursive")
    run(fig_cmd, script_dir, commands)

    summary = metric_summary(graph_dir, motifs_dir)
    summary_path = output_dir / "topology_summary_table.csv"
    summary.to_csv(summary_path, index=False)
    qc = qc_flags(batch_dir, graph_dir, motifs_dir)
    qc_path = output_dir / "qc_flags.csv"
    qc.to_csv(qc_path, index=False)
    manifest = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "input_dir": str(input_dir),
        "input_files": list_inputs(input_dir, args.pattern, args.recursive),
        "output_dir": str(output_dir),
        "output_files": all_outputs(output_dir),
        "package_versions": package_versions(),
        "git_hash": git_hash(script_dir),
        "random_seed": int(args.seed),
        "commands": commands,
        "representative_well": args.representative_well,
    }
    manifest_path = output_dir / "pipeline_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(f"Wrote: {summary_path}")
    print(f"Wrote: {qc_path}")
    print(f"Wrote: {manifest_path}")
    print("\nPer-well topology summary:")
    print(summary.to_string(index=False))
    print("\nQC flags:")
    print(qc.to_string(index=False) if not qc.empty else "None")
    fig4d = figures_dir / "fig4d_summary_table.csv"
    if fig4d.exists():
        print("\nFig 4D summary table:")
        print(pd.read_csv(fig4d).to_string(index=False))


if __name__ == "__main__":
    main()
