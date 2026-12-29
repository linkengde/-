#!/usr/bin/env python3
"""Measure Ag PTM fractions for saved 5 ps frames and join them to TTM metrics."""
from __future__ import annotations

import csv
import os
import re
from pathlib import Path

import numpy as np
from ovito.io import import_file
from ovito.modifiers import PolyhedralTemplateMatchingModifier

REPO_ROOT = Path(__file__).resolve().parents[4]
RUN_ROOT = Path(os.environ.get("B_RESTART_RUN", REPO_ROOT.parent / "B" / "restart_run")).expanduser().resolve()
AN = RUN_ROOT / "final_analysis"
TRAJ = AN / "trajectory"
BASELINE = RUN_ROOT / "equilibrated" / "B" / "eq_300K.dump.gz"
FRAME_RE = re.compile(r"^frame_([0-9.]+)ps_step(\d+)\.dump\.gz$")


def ag_ptm(path: Path) -> tuple[int, float, float]:
    pipeline = import_file(str(path))
    pipeline.modifiers.append(PolyhedralTemplateMatchingModifier())
    data = pipeline.compute()
    particle_types = np.asarray(data.particles["Particle Type"])
    structures = np.asarray(data.particles["Structure Type"])
    ag = particle_types == 4
    if not np.any(ag):
        raise ValueError(f"No Ag atoms (type 4) in {path}")
    fcc = float(np.mean(structures[ag] == 1))
    return int(np.count_nonzero(ag)), fcc, 1.0 - fcc


def main() -> None:
    if not BASELINE.is_file():
        raise FileNotFoundError(f"Missing equilibrated 300 K baseline: {BASELINE}")
    if not (AN / "metrics_merged.csv").is_file():
        raise FileNotFoundError(f"Run merge_ttm_metrics.py first: {AN / 'metrics_merged.csv'}")

    _, baseline_fcc, baseline_nonfcc = ag_ptm(BASELINE)
    rows = []
    for path in sorted(TRAJ.glob("frame_*.dump.gz")):
        match = FRAME_RE.match(path.name)
        if not match:
            continue
        step = int(match.group(2))
        n_ag, fcc, nonfcc = ag_ptm(path)
        rows.append({
            "step": step,
            "Ag_atoms": n_ag,
            "Ag_FCC_fraction": fcc,
            "Ag_non_FCC_fraction": nonfcc,
            "baseline_Ag_FCC_fraction": baseline_fcc,
            "baseline_Ag_non_FCC_fraction": baseline_nonfcc,
            "Ag_melt_fraction_est": max(0.0, nonfcc - baseline_nonfcc),
        })
    if not rows:
        raise RuntimeError(f"No standard frame_...ps_step....dump.gz files found in {TRAJ}")

    ptm_fields = list(rows[0])
    with (AN / "ptm_by_frame.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=ptm_fields)
        writer.writeheader()
        writer.writerows(rows)

    by_step = {int(row["step"]): row for row in rows}
    with (AN / "metrics_merged.csv").open(newline="", encoding="utf-8") as stream:
        metrics = list(csv.DictReader(stream))
    if not metrics:
        raise RuntimeError("metrics_merged.csv has no rows")
    out_fields = list(metrics[0])
    for name in ("Ag_FCC_fraction", "Ag_non_FCC_fraction", "Ag_melt_fraction_baseline_relative"):
        if name not in out_fields:
            out_fields.append(name)
    with (AN / "metrics_with_ptm.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=out_fields)
        writer.writeheader()
        for source in metrics:
            row = dict(source)
            ptm = by_step.get(int(row["step"]))
            row["Ag_FCC_fraction"] = "" if ptm is None else ptm["Ag_FCC_fraction"]
            row["Ag_non_FCC_fraction"] = "" if ptm is None else ptm["Ag_non_FCC_fraction"]
            row["Ag_melt_fraction_baseline_relative"] = "" if ptm is None else ptm["Ag_melt_fraction_est"]
            writer.writerow(row)
    print(f"Wrote {len(rows)} PTM frames and {len(metrics)} joined metric rows under {AN}")


if __name__ == "__main__":
    main()
