#!/usr/bin/env python3
"""PTM + averaged Q6 + 5 ps displacement screening for liquid-like Ag."""
from __future__ import annotations

import csv
import re
import os
from pathlib import Path

import freud
import numpy as np
from ovito.io import import_file
from ovito.modifiers import PolyhedralTemplateMatchingModifier


REPO_ROOT = Path(__file__).resolve().parents[4]
RUN_ROOT = Path(os.environ.get('B_RESTART_RUN', REPO_ROOT.parent / 'B' / 'restart_run')).expanduser().resolve()
ROOT = RUN_ROOT / 'final_analysis'
TRAJ = ROOT / 'trajectory'
OUT = ROOT / 'liquid_like_candidates.csv'
SAMPLE_PS = [5, 15, 20, 50, 100, 150, 200, 230, 250, 300, 350, 400, 430, 440]
Q6_CUTOFF = 0.30
DISPLACEMENT_CUTOFF_A = 1.0


def load_dump(path: Path):
    pipeline = import_file(str(path))
    pipeline.modifiers.append(PolyhedralTemplateMatchingModifier())
    data = pipeline.compute()
    pos = np.asarray(data.particles['Position'], dtype=np.float32)
    ptype = np.asarray(data.particles['Particle Type'])
    structure = np.asarray(data.particles['Structure Type'])
    ids = np.asarray(data.particles['Particle Identifier'], dtype=np.int64)
    matrix = np.asarray(data.cell.matrix, dtype=float)
    lx, ly, lz = float(matrix[0, 0]), float(matrix[1, 1]), float(matrix[2, 2])
    return ids, ptype, pos, structure, lx, ly, lz


def averaged_q6(pos, lx, ly, lz):
    centered = pos.copy()
    centered[:, 0] -= lx / 2
    centered[:, 1] -= ly / 2
    centered[:, 2] -= lz / 2
    box = freud.box.Box(lx, ly, lz)
    box.periodic_z = False
    order = freud.order.Steinhardt(l=6, average=True)
    return np.asarray(order.compute((box, centered), neighbors={'r_max': 3.5}).particle_order)


def main():
    frames = {}
    for path in TRAJ.glob('frame_*.dump.gz'):
        match = re.search(r'frame_([0-9.]+)ps_step(\d+)\.dump\.gz$', path.name)
        if match:
            frames[float(match.group(1))] = path
    rows = []
    for t in SAMPLE_PS:
        current = frames.get(float(t))
        previous = frames.get(float(t - 5))
        if current is None:
            continue
        ids, ptype, pos, structure, lx, ly, lz = load_dump(current)
        ag = ptype == 4
        ag_ids, ag_pos = ids[ag], pos[ag]
        q6 = averaged_q6(ag_pos, lx, ly, lz)
        eligible = (ag_pos[:, 2] >= 40.0) & (ag_pos[:, 2] <= 200.0)
        nonfcc = structure[ag] != 1
        if previous is None:
            disp = np.zeros(len(ag_pos), dtype=float)
        else:
            pids, ptype0, ppos, _, _, _, _ = load_dump(previous)
            prev_ag = ptype0 == 4
            prev_map = {int(i): p for i, p in zip(pids[prev_ag], ppos[prev_ag])}
            disp = np.full(len(ag_ids), np.nan)
            for i, (atom_id, xyz) in enumerate(zip(ag_ids, ag_pos)):
                old = prev_map.get(int(atom_id))
                if old is not None:
                    d = xyz.astype(float) - old.astype(float)
                    d[0] -= lx * np.rint(d[0] / lx)
                    d[1] -= ly * np.rint(d[1] / ly)
                    disp[i] = np.linalg.norm(d)
        valid = eligible & np.isfinite(q6) & np.isfinite(disp)
        if not np.any(valid):
            continue
        candidate = valid & nonfcc & (q6 < Q6_CUTOFF) & (disp > DISPLACEMENT_CUTOFF_A)
        strict = valid & nonfcc & (q6 < 0.25) & (disp > 1.5)
        relaxed = valid & nonfcc & (q6 < 0.35) & (disp > 0.75)
        rows.append({
            'time_ps': t,
            'frame': current.name,
            'mobile_Ag_in_40_200A': int(valid.sum()),
            'PTM_nonFCC_fraction_in_mobile_Ag': float(np.mean(nonfcc[valid])),
            'mean_averaged_Q6_in_mobile_Ag': float(np.mean(q6[valid])),
            'fraction_displacement_gt_1A_5ps': float(np.mean(disp[valid] > 1.0)),
            'liquid_candidate_fraction_Q6_lt_0p30_disp_gt_1A': float(np.mean(candidate[valid])),
            'strict_candidate_fraction_Q6_lt_0p25_disp_gt_1p5A': float(np.mean(strict[valid])),
            'relaxed_candidate_fraction_Q6_lt_0p35_disp_gt_0p75A': float(np.mean(relaxed[valid])),
            'Q6_cutoff': Q6_CUTOFF,
            'displacement_cutoff_A_over_5ps': DISPLACEMENT_CUTOFF_A,
        })
    if not rows:
        raise RuntimeError('No sample frames were classified')
    with OUT.open('w', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f'wrote {len(rows)} sampled frames to {OUT}')
    print(f'last liquid-like candidate fraction: {rows[-1]["liquid_candidate_fraction_Q6_lt_0p30_disp_gt_1A"]:.6f}')


if __name__ == '__main__':
    main()
