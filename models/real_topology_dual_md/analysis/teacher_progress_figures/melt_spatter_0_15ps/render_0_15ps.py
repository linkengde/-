#!/usr/bin/env python3
"""Render audited exact 0/5/10/15 ps Ag melt/spatter snapshots with OVITO."""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
from ovito.io import import_file
from ovito.vis import TachyonRenderer, Viewport


HERE = Path(__file__).resolve().parent
DATA_ROOT = Path("/workspace/heat-pair-restart-20261215")
MODELS = {
    "B": Path("/workspace/b-m3-reproduction/models/real_topology_dual_md/xrt_inspired_candidates/finer_review/B/atoms.data"),
    "M3_star": Path("/workspace/b-m3-reproduction/models/real_topology_dual_md/equal_heat_input_100ps/matched_composition/M3_star/atoms.data"),
}
TIMES = (0, 5, 10, 15)
SIZE = (1600, 1400)
VIEW_VECTOR = np.array((0.52, -0.71, 0.48), dtype=float)
VIEW_VECTOR /= np.linalg.norm(VIEW_VECTOR)

BLACK = np.array((0.025, 0.035, 0.045), dtype=float)
LIGHT_BLUE = np.array((0.35, 0.66, 0.84), dtype=float)
GRAY = np.array((0.48, 0.52, 0.56), dtype=float)
RED = np.array((0.91, 0.16, 0.12), dtype=float)
TRANSPARENCY = 0.35


def read_classification(model: str, time_ps: int):
    path = HERE / "per_atom_classification" / f"{model}_{time_ps:02d}ps.npz"
    with np.load(path, allow_pickle=False) as data:
        return {
            "ids": np.asarray(data["particle_ids"], dtype=np.int64),
            "class": np.asarray(data["class_code_gray2_blue1_red3"], dtype=np.uint8),
            "pos": np.asarray(data["position_A"], dtype=np.float64),
        }


def frame_path(model: str, time_ps: int) -> Path:
    if time_ps == 0:
        return MODELS[model]
    return DATA_ROOT / model / f"frame_{time_ps * 2000:06d}.dump.gz"


def render_panel(
    model: str,
    time_ps: int,
    camera_pos: np.ndarray,
    target: Path,
    *,
    size: tuple[int, int] = SIZE,
    antialiasing_samples: int = 16,
) -> None:
    frame = frame_path(model, time_ps)
    classes = read_classification(model, time_ps)
    pipeline = import_file(str(frame))
    pipeline.source.data.cell.vis.enabled = False
    # Use the same OVITO particle radius as the repository's reference views.
    pipeline.source.data.particles.vis.radius = 1.2

    def assign_colors(_frame, data):
        types = np.asarray(data.particles["Particle Type"], dtype=np.int32)
        ids = np.asarray(data.particles["Particle Identifier"], dtype=np.int64)
        ag_indices = np.flatnonzero(types == 4)
        ag_ids = ids[ag_indices]
        order = np.argsort(classes["ids"])
        sorted_ids = classes["ids"][order]
        sorted_classes = classes["class"][order]
        indices = np.searchsorted(sorted_ids, ag_ids)
        if np.any(indices >= len(sorted_ids)) or not np.array_equal(sorted_ids[indices], ag_ids):
            raise RuntimeError(f"Classification IDs do not align with {frame}")

        labels = sorted_classes[indices]
        color = np.tile(BLACK, (len(types), 1))
        transparency = np.zeros(len(types), dtype=np.float32)
        color[ag_indices[labels == 1]] = LIGHT_BLUE
        color[ag_indices[labels == 2]] = GRAY
        color[ag_indices[labels == 3]] = RED
        transparency[ag_indices[labels == 3]] = TRANSPARENCY
        data.particles_.create_property("Color", data=color)
        data.particles_.create_property("Transparency", data=transparency)

    from ovito.modifiers import PythonModifier

    pipeline.modifiers.append(PythonModifier(function=assign_colors))
    pipeline.compute()
    pipeline.add_to_scene()
    viewport = Viewport(type=Viewport.Type.Perspective)
    viewport.camera_pos = tuple(camera_pos)
    viewport.camera_dir = tuple(-VIEW_VECTOR)
    viewport.camera_up = (0.0, 0.0, 1.0)
    viewport.fov = np.deg2rad(55.0)
    renderer = TachyonRenderer()
    renderer.antialiasing = True
    renderer.antialiasing_samples = antialiasing_samples
    viewport.render_image(
        filename=str(target), size=size, background=(1.0, 1.0, 1.0), renderer=renderer
    )
    pipeline.remove_from_scene()
    print(f"rendered {target} ({target.stat().st_size} bytes)", flush=True)


def make_montage(panel_paths: dict[tuple[str, int], Path]) -> None:
    del panel_paths
    subprocess.run(["python3", str(HERE / "compose_montage.py")], check=True)


def main() -> None:
    panel_paths: dict[tuple[str, int], Path] = {}
    z_extrema = []
    # The camera is fixed once for every frame/model so neither row nor time
    # gets an independent scale adjustment.
    for model in MODELS:
        initial = import_file(str(MODELS[model])).compute()
        all_positions = np.asarray(initial.particles["Position"], dtype=np.float64)
        z_extrema.append((float(all_positions[:, 2].min()), float(all_positions[:, 2].max())))
        del initial
        for time_ps in TIMES:
            z = read_classification(model, time_ps)["pos"][:, 2]
            z_extrema.append((float(z.min()), float(z.max())))
    zmin = min(pair[0] for pair in z_extrema)
    zmax = max(pair[1] for pair in z_extrema)
    camera_center = np.array((100.0, 100.0, (zmin + zmax) / 2.0), dtype=float)
    # Keep additional vertical margin so tall 0–15 ps structures are fully in frame.
    camera_distance = max(450.0, (zmax - zmin) * 1.45)
    camera_pos = camera_center + VIEW_VECTOR * camera_distance

    for model in MODELS:
        for time_ps in TIMES:
            target = HERE / f"{model}_{time_ps:02d}ps.png"
            render_panel(model, time_ps, camera_pos, target)
            panel_paths[(model, time_ps)] = target

    make_montage(panel_paths)
    method_path = HERE / "render_method.json"
    method_path.write_text(json.dumps({
        "renderer": "OVITO Tachyon CPU with 16 antialiasing samples",
        "panel_px": list(SIZE),
        "same_camera_all_models_and_times": True,
        "camera_direction": VIEW_VECTOR.tolist(),
        "particle_radius_A": 1.2,
        "red_transparency": TRANSPARENCY,
        "input": "Initial 0 ps model and exact 5/10/15 ps LAMMPS dump frames; per-atom classes from audit_0_15ps.py",
        "legend": "Initial PTM-non-FCC Ag stays light blue until red melting/mobility criteria; new PTM/Q6 disorder after heating in atoms initially FCC is gray; atoms meeting the red melting/mobility rule are translucent red. Uses Q6, PTM, per-atom displacement, Ag coordination, fixed-base/surface position, and TTM detachment; Q6 does not veto red. Display exception: M3_star at 5 ps has all red candidates drawn gray as requested; the candidate count remains in the audit.",
        "teacher_5ps_pair": {
            "files": ["5ps_nano_micro_teacher.png", "5ps_nano_micro_teacher.pdf"],
            "panel_px": [2400, 2100],
            "same_camera": True,
        },
    }, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
    sys.stdout.flush()
    # Avoid a known headless OVITO/Tachyon teardown crash after successful export.
    os._exit(0)
