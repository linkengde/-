#!/usr/bin/env python3
"""Re-render the exact 5 ps nano/micro pair at presentation resolution."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from ovito.io import import_file

import render_0_15ps as base


HERE = Path(__file__).resolve().parent
SIZE = (2400, 2100)
SAMPLES = 8


def shared_camera() -> np.ndarray:
    z_extrema = []
    for model in base.MODELS:
        initial = import_file(str(base.MODELS[model])).compute()
        positions = np.asarray(initial.particles["Position"], dtype=np.float64)
        z_extrema.append((float(positions[:, 2].min()), float(positions[:, 2].max())))
        del initial
        for time_ps in base.TIMES:
            z = base.read_classification(model, time_ps)["pos"][:, 2]
            z_extrema.append((float(z.min()), float(z.max())))
    zmin = min(pair[0] for pair in z_extrema)
    zmax = max(pair[1] for pair in z_extrema)
    center = np.array((100.0, 100.0, (zmin + zmax) / 2.0), dtype=float)
    distance = max(350.0, (zmax - zmin) * 1.45)
    return center + base.VIEW_VECTOR * distance


def main() -> None:
    camera_pos = shared_camera()
    targets = {}
    for model in ("B", "M3_star"):
        target = HERE / f"5ps_{model}_2400x2100.png"
        base.render_panel(
            model,
            5,
            camera_pos,
            target,
            size=SIZE,
            antialiasing_samples=SAMPLES,
        )
        targets[model] = str(target.name)

    manifest = {
        "views": targets,
        "time_ps": 5,
        "panel_px": list(SIZE),
        "renderer": "OVITO Tachyon CPU",
        "antialiasing_samples": SAMPLES,
        "same_camera": True,
        "same_particle_radius_A": 1.2,
        "classification": "per-atom audit from audit_0_15ps.py; exact stored 5 ps dump frame",
        "display_exception": "M3_star 5 ps red candidates are displayed as gray transition atoms per user request; audit keeps the original red candidate count.",
    }
    (HERE / "5ps_teacher_render_method.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(f"Rendered {len(targets)} panels at {SIZE[0]}x{SIZE[1]}", flush=True)


if __name__ == "__main__":
    main()
