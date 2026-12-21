#!/usr/bin/env python3
"""Add baseline-relative Ag PTM disorder estimates to TTM metrics."""
from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path

import numpy as np
from ovito.io import import_file
from ovito.modifiers import PolyhedralTemplateMatchingModifier


def classify(path: Path):
    pipeline = import_file(str(path))
    pipeline.modifiers.append(PolyhedralTemplateMatchingModifier())
    data = pipeline.compute()
    particle_types = np.asarray(data.particles["Particle Type"])
    structures = np.asarray(data.particles["Structure Type"])
    ag = particle_types == 4
    if not np.any(ag):
        raise RuntimeError(f"No Ag type-4 atoms in {path}")
    fcc = structures[ag] == 1
    return {
        "Ag_atoms": int(ag.sum()),
        "Ag_FCC_fraction": float(np.mean(fcc)),
        "Ag_non_FCC_fraction": float(1.0 - np.mean(fcc)),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--equilibrium-dump", type=Path, required=True)
    parser.add_argument("--trajectory-dir", type=Path, required=True)
    parser.add_argument("--metrics", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    baseline = classify(args.equilibrium_dump)
    frames = sorted(args.trajectory_dir.glob("frame_*.dump.gz"))
    rows = []
    for frame in frames:
        found = re.search(r"step(\d+)\.dump\.gz$", frame.name)
        if not found:
            continue
        result = classify(frame)
        melt_est = max(0.0, result["Ag_non_FCC_fraction"] - baseline["Ag_non_FCC_fraction"])
        rows.append({
            "step": int(found.group(1)),
            **result,
            "baseline_Ag_FCC_fraction": baseline["Ag_FCC_fraction"],
            "baseline_Ag_non_FCC_fraction": baseline["Ag_non_FCC_fraction"],
            "Ag_melt_fraction_est": melt_est,
        })
    with args.output.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]) if rows else ["step"])
        writer.writeheader()
        writer.writerows(rows)
    by_step = {row["step"]: row["Ag_melt_fraction_est"] for row in rows}
    with args.metrics.open("r", newline="", encoding="utf-8") as stream:
        metric_rows = list(csv.DictReader(stream))
        columns = list(metric_rows[0]) if metric_rows else []
    if "Ag_FCC_fraction" not in columns:
        columns.extend(["Ag_FCC_fraction", "Ag_non_FCC_fraction", "Ag_melt_fraction_baseline_relative"])
    for row in metric_rows:
        step = int(row["step"])
        structural = next((item for item in rows if item["step"] == step), None)
        row["Ag_FCC_fraction"] = "" if structural is None else structural["Ag_FCC_fraction"]
        row["Ag_non_FCC_fraction"] = "" if structural is None else structural["Ag_non_FCC_fraction"]
        row["Ag_melt_fraction_baseline_relative"] = by_step.get(step, "")
    merged = args.metrics.with_name("metrics_with_ptm.csv")
    with merged.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        writer.writerows(metric_rows)
    print(f"baseline={baseline}")
    print(f"frames={len(rows)}")
    print(f"ptm_summary={args.output}")
    print(f"metrics_with_ptm={merged}")


if __name__ == "__main__":
    main()
