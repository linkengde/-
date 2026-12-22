#!/usr/bin/env python3
"""Reclassify and render exact 20–40 ps Ag frames with the 0 ps baseline rule."""

from __future__ import annotations

import csv
import gzip
import json
import subprocess
from pathlib import Path

import numpy as np
from ovito import version_string
from ovito.io import import_file
from ovito.modifiers import PythonModifier
from ovito.vis import TachyonRenderer, Viewport


HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[4]
DATA_ROOT = Path("/workspace/heat-pair-restart-20261215")
EARLY_DIR = REPO_ROOT / "models/real_topology_dual_md/analysis/teacher_progress_figures/melt_spatter_0_15ps"
OLD_20PS_DIR = REPO_ROOT / "models/real_topology_dual_md/analysis/teacher_progress_figures/melt_spatter_20_40ps/per_atom_classification"
MODELS = {
    "B": REPO_ROOT / "models/real_topology_dual_md/xrt_inspired_candidates/finer_review/B/atoms.data",
    "M3_star": REPO_ROOT / "models/real_topology_dual_md/equal_heat_input_100ps/matched_composition/M3_star/atoms.data",
}
TIMES_PS = (20, 25, 30, 40)
FRAME_STEPS_PER_PS = 2000
FCC_PTM_TYPE = 1
FIXED_BASE_TOP_A = 20.0
BLUE_MAX_DISPLACEMENT_A = 1.0
RED_MOBILE_DISPLACEMENT_A = 2.5
LOW_COORDINATION_MAX = 8
RED_TRANSPARENCY = 0.35
PARTICLE_RADIUS_A = 1.2
SIZE = (1600, 1400)
VIEW_VECTOR = np.array((0.52, -0.71, 0.48), dtype=float)
VIEW_VECTOR /= np.linalg.norm(VIEW_VECTOR)
BLACK = np.array((0.025, 0.035, 0.045), dtype=float)
LIGHT_BLUE = np.array((0.35, 0.66, 0.84), dtype=float)
GRAY = np.array((0.48, 0.52, 0.56), dtype=float)
RED = np.array((0.91, 0.16, 0.12), dtype=float)


def load_npz(path: Path) -> dict[str, np.ndarray]:
    with np.load(path, allow_pickle=False) as saved:
        return {key: np.asarray(saved[key]) for key in saved.files}


def check_dump_time(model: str, time_ps: int, offset: int) -> tuple[Path, int]:
    frame_path = DATA_ROOT / model / f"frame_{time_ps * FRAME_STEPS_PER_PS:06d}.dump.gz"
    with gzip.open(frame_path, "rt", encoding="ascii") as stream:
        lines = [stream.readline().strip() for _ in range(2)]
    if lines[0] != "ITEM: TIMESTEP":
        raise RuntimeError(f"Missing timestep header in {frame_path}")
    step = int(lines[1])
    expected = offset + time_ps * FRAME_STEPS_PER_PS
    if step != expected:
        raise RuntimeError(f"{frame_path.name}: timestep {step}, expected {expected}")
    return frame_path, step


def classify(model: str, time_ps: int) -> tuple[dict[str, np.ndarray], dict[str, float | int | str]]:
    base = load_npz(EARLY_DIR / "per_atom_classification" / f"{model}_00ps.npz")
    current = load_npz(OLD_20PS_DIR / f"{model}_{time_ps:02d}ps.npz")
    ids = np.asarray(current["particle_ids"], dtype=np.int64)
    base_ids = np.asarray(base["particle_ids"], dtype=np.int64)
    if not np.array_equal(ids, base_ids):
        raise RuntimeError(f"0/{time_ps} ps Ag particle IDs are not aligned for {model}")

    initial_ptm = np.asarray(base["ptm_structure_type"], dtype=np.int32)
    initial_q6 = np.asarray(base["q6"], dtype=np.float64)
    initial_positions = np.asarray(base["position_A"], dtype=np.float64)
    current_q6 = np.asarray(current["q6"], dtype=np.float64)
    current_ptm = np.asarray(current["ptm_structure_type"], dtype=np.int32)
    displacement = np.asarray(current["displacement_from_0ps_A"], dtype=np.float64)
    coordination = np.asarray(current["coordination_ag_neighbors_3p5A"], dtype=np.float64)
    position = np.asarray(current["position_A"], dtype=np.float64)
    top_surface = np.asarray(current["top_surface_band"], dtype=bool)
    detached = np.asarray(current["ttm_detached_id"], dtype=bool)

    baseline_non_fcc = initial_ptm != FCC_PTM_TYPE
    q6_decreased = current_q6 < initial_q6
    ptm_changed = current_ptm != initial_ptm
    thermal_disorder = (~baseline_non_fcc) & (q6_decreased | ptm_changed)
    fixed_base = initial_positions[:, 2] < FIXED_BASE_TOP_A
    current_fcc = current_ptm == FCC_PTM_TYPE
    mobile = displacement >= RED_MOBILE_DISPLACEMENT_A
    low_coordination = coordination <= LOW_COORDINATION_MAX
    red = (mobile & ((~current_fcc) | top_surface | low_coordination) | detached) & (~fixed_base)
    blue = (baseline_non_fcc | ((~thermal_disorder) & (displacement <= BLUE_MAX_DISPLACEMENT_A))) & (~red)
    gray = ~(blue | red)

    # The melt/spatter rule is unchanged by this baseline-color correction.
    previous_red = np.asarray(current["class_code_gray2_blue1_red3"]) == 3
    if not np.array_equal(red, previous_red):
        raise RuntimeError(f"{time_ps} ps red melt/spatter mask changed unexpectedly for {model}")

    q6_map_path = DATA_ROOT / "ovito_analysis/melting_0_40ps_reference_style/q6_maps" / f"{time_ps:02d}ps_{model}.npz"
    q6_map = load_npz(q6_map_path)
    q6_map_order = np.argsort(np.asarray(q6_map["ids"], dtype=np.int64))
    q6_map_ids = np.asarray(q6_map["ids"], dtype=np.int64)[q6_map_order]
    q6_map_values = np.asarray(q6_map["q6"], dtype=np.float64)[q6_map_order]
    if not np.array_equal(q6_map_ids, ids):
        raise RuntimeError(f"{time_ps} ps Q6 map IDs do not match trajectory data for {model}")
    q6_map_diff = float(np.max(np.abs(q6_map_values - current_q6)))
    if q6_map_diff > 1e-7:
        raise RuntimeError(f"{time_ps} ps Q6 map does not match saved per-atom data for {model}: {q6_map_diff}")

    code = np.zeros(len(ids), dtype=np.uint8)
    code[blue] = 1
    code[gray] = 2
    code[red] = 3
    results = {
        "particle_ids": ids,
        "q6": current_q6.astype(np.float32),
        "q6_0ps_baseline": initial_q6.astype(np.float32),
        "ptm_structure_type": current_ptm.astype(np.uint8),
        "ptm_structure_type_0ps_baseline": initial_ptm.astype(np.uint8),
        "q6_decreased_from_0ps": q6_decreased.astype(np.uint8),
        "ptm_changed_from_0ps": ptm_changed.astype(np.uint8),
        "initial_structural_disorder_non_fcc_at_0ps": baseline_non_fcc.astype(np.uint8),
        "new_thermal_disorder_since_0ps": thermal_disorder.astype(np.uint8),
        "coordination_ag_neighbors_3p5A": coordination.astype(np.uint8),
        "displacement_from_0ps_A": displacement.astype(np.float32),
        "position_A": position.astype(np.float32),
        "class_code_gray2_blue1_red3": code,
        "red_cluster_id": np.asarray(current["red_cluster_id"], dtype=np.int32),
        "top_surface_band": top_surface.astype(np.uint8),
        "above_escape_z_210A": np.asarray(current["above_escape_z_210A"], dtype=np.uint8),
        "ttm_detached_id": detached.astype(np.uint8),
    }
    (HERE / "per_atom_classification").mkdir(parents=True, exist_ok=True)
    np.savez_compressed(HERE / "per_atom_classification" / f"{model}_{time_ps:02d}ps.npz", **results)
    summary = {
        "model": model,
        "time_ps": time_ps,
        "ag_atoms": int(len(ids)),
        "blue_percent": float(np.mean(blue) * 100.0),
        "gray_percent": float(np.mean(gray) * 100.0),
        "red_percent": float(np.mean(red) * 100.0),
        "initial_ptm_non_fcc_atoms": int(baseline_non_fcc.sum()),
        "initial_disorder_blue_atoms": int(np.count_nonzero(baseline_non_fcc & blue)),
        "initial_disorder_red_atoms": int(np.count_nonzero(baseline_non_fcc & red)),
        "new_thermal_disorder_atoms": int(thermal_disorder.sum()),
        "new_thermal_disorder_gray_atoms": int(np.count_nonzero(thermal_disorder & gray)),
        "new_thermal_disorder_red_atoms": int(np.count_nonzero(thermal_disorder & red)),
        "blue_mobile_top_surface_atoms": int(np.count_nonzero(blue & top_surface & (displacement >= RED_MOBILE_DISPLACEMENT_A))),
        "red_fixed_base_atoms": int(np.count_nonzero(red & fixed_base)),
        "mean_q6": float(np.mean(current_q6)),
        "ptm_fcc_percent": float(np.mean(current_fcc) * 100.0),
        "ag_msd_A2_unwrapped_per_atom": float(np.mean(displacement**2)),
        "q6_map_max_abs_diff": q6_map_diff,
    }
    return results, summary


def render_panel(model: str, time_ps: int, frame_path: Path, classes: dict[str, np.ndarray], camera_pos: np.ndarray) -> Path:
    pipeline = import_file(str(frame_path))
    pipeline.source.data.cell.vis.enabled = False
    pipeline.source.data.particles.vis.radius = PARTICLE_RADIUS_A

    def assign_colors(_frame, data):
        types = np.asarray(data.particles["Particle Type"], dtype=np.int32)
        ids = np.asarray(data.particles["Particle Identifier"], dtype=np.int64)
        ag_indices = np.flatnonzero(types == 4)
        ag_ids = ids[ag_indices]
        order = np.argsort(classes["particle_ids"])
        sorted_ids = classes["particle_ids"][order]
        sorted_class = classes["class_code_gray2_blue1_red3"][order]
        loc = np.searchsorted(sorted_ids, ag_ids)
        if np.any(loc >= len(sorted_ids)) or not np.array_equal(sorted_ids[loc], ag_ids):
            raise RuntimeError(f"Particle IDs do not match the {time_ps} ps class map for {model}")
        code = sorted_class[loc]
        color = np.tile(BLACK, (len(types), 1))
        transparency = np.zeros(len(types), dtype=np.float32)
        color[ag_indices[code == 1]] = LIGHT_BLUE
        color[ag_indices[code == 2]] = GRAY
        color[ag_indices[code == 3]] = RED
        transparency[ag_indices[code == 3]] = RED_TRANSPARENCY
        data.particles_.create_property("Color", data=color)
        data.particles_.create_property("Transparency", data=transparency)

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
    renderer.antialiasing_samples = 16
    target = HERE / f"{model}_{time_ps:02d}ps.png"
    viewport.render_image(filename=str(target), size=SIZE, background=(1.0, 1.0, 1.0), renderer=renderer)
    pipeline.remove_from_scene()
    print(f"rendered {target} ({target.stat().st_size} bytes)", flush=True)
    return target


def main() -> None:
    data = {}
    summaries = []
    frames = {}
    extents = []
    for time_ps in TIMES_PS:
        for model in MODELS:
            checkpoint = json.loads((DATA_ROOT / model / "checkpoint_latest.json").read_text())
            offset = int(checkpoint["lammps_step_offset"])
            frame_path, step = check_dump_time(model, time_ps, offset)
            classes, summary = classify(model, time_ps)
            frames[(model, time_ps)] = (frame_path, step)
            data[(model, time_ps)] = classes
            summaries.append(summary)
            extents.append((float(classes["position_A"][:, 2].min()), float(classes["position_A"][:, 2].max())))

    curve_values = {}
    curve_path = DATA_ROOT / "ovito_analysis/melting_and_sputtering_metrics.csv"
    with curve_path.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            if row["model"] in MODELS and int(float(row["time_ps"])) in TIMES_PS:
                curve_values[(row["model"], int(float(row["time_ps"])))] = row
    for summary in summaries:
        curve = curve_values[(summary["model"], summary["time_ps"])]
        summary["q6_mean_curve_abs_error"] = abs(summary["mean_q6"] - float(curve["mean_q6"]))
        summary["ptm_fcc_curve_abs_error_pp"] = abs(summary["ptm_fcc_percent"] - float(curve["ptm_fcc_percent"]))
        summary["msd_curve_abs_error_A2"] = abs(summary["ag_msd_A2_unwrapped_per_atom"] - float(curve["ag_msd_A2"]))

    curve_gate = all(
        row["q6_mean_curve_abs_error"] < 1e-6
        and row["ptm_fcc_curve_abs_error_pp"] < 0.02
        and row["msd_curve_abs_error_A2"] < 0.10
        for row in summaries
    )
    baseline_gate = all(
        row["initial_disorder_blue_atoms"] + row["initial_disorder_red_atoms"] == row["initial_ptm_non_fcc_atoms"]
        for row in summaries
    )
    thermal_gate = all(
        row["new_thermal_disorder_gray_atoms"] + row["new_thermal_disorder_red_atoms"] == row["new_thermal_disorder_atoms"]
        for row in summaries
    )
    surface_gate = all(row["blue_mobile_top_surface_atoms"] == 0 for row in summaries)
    fixed_gate = all(row["red_fixed_base_atoms"] == 0 for row in summaries)
    trend_gate = all(
        all(a["red_percent"] <= b["red_percent"] + 0.01 for a, b in zip(
            [r for r in summaries if r["model"] == model],
            [r for r in summaries if r["model"] == model][1:],
        ))
        for model in MODELS
    )
    audit_gate = {
        "curve_values_match": bool(curve_gate),
        "initial_non_fcc_stays_blue_until_red": bool(baseline_gate),
        "new_disorder_is_gray_or_red": bool(thermal_gate),
        "no_mobile_top_surface_blue": bool(surface_gate),
        "no_fixed_base_red": bool(fixed_gate),
        "red_share_non_decreasing": bool(trend_gate),
        "pass": bool(curve_gate and baseline_gate and thermal_gate and surface_gate and fixed_gate and trend_gate),
    }
    if not audit_gate["pass"]:
        raise RuntimeError(f"20–40 ps baseline-color audit failed: {audit_gate}")

    zmin = min(bounds[0] for bounds in extents)
    zmax = max(bounds[1] for bounds in extents)
    camera_center = np.array((100.0, 100.0, (zmin + zmax) / 2.0), dtype=float)
    camera_distance = max(350.0, (zmax - zmin) * 1.45)
    camera_pos = camera_center + VIEW_VECTOR * camera_distance
    for model in MODELS:
        for time_ps in TIMES_PS:
            render_panel(model, time_ps, frames[(model, time_ps)][0], data[(model, time_ps)], camera_pos)

    csv_path = HERE / "audit_20_40ps.csv"
    with csv_path.open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(summaries[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(summaries)
    method = {
        "source": f"OVITO {version_string}; exact 20/25/30/40 ps dump frames and stored per-atom Q6/PTM/coordination/displacement arrays",
        "times_ps": list(TIMES_PS),
        "trajectory_frames": {
            f"{model}_{time_ps}ps": {"path": str(frames[(model, time_ps)][0]), "lammps_timestep": frames[(model, time_ps)][1]}
            for model in MODELS for time_ps in TIMES_PS
        },
        "classification": {
            "light_blue": "0 ps PTM non-FCC atoms remain baseline-blue unless they meet the red rule; initial FCC atoms without new disorder and with displacement <=1 A also blue",
            "gray": "PTM change or per-atom Q6 decrease after heating only for atoms that were FCC at 0 ps, plus 1-2.5 A intermediate displacement, unless red",
            "red_translucent": "displacement >=2.5 A and (current non-FCC or top surface or Ag coordination <=8), or TTM-detached; fixed base excluded; Q6 does not veto red",
            "red_rule_unchanged_from_previous_20_40ps_audit": True,
        },
        "view": {"panel_px": list(SIZE), "same_camera_for_both_models_and_times": True, "camera_direction": VIEW_VECTOR.tolist(), "particle_radius_A": PARTICLE_RADIUS_A, "red_transparency": RED_TRANSPARENCY},
        "summaries": summaries,
        "audit_gate": audit_gate,
    }
    (HERE / "audit_method.json").write_text(json.dumps(method, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    table = [
        "| 模型 | 时间 | 浅蓝% | 灰色% | 红色% | 平均 Q6 | PTM-FCC% | Ag MSD (Å²) |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for row in summaries:
        table.append(
            f"| {row['model']} | {row['time_ps']} ps | {row['blue_percent']:.2f} | {row['gray_percent']:.2f} | "
            f"{row['red_percent']:.2f} | {row['mean_q6']:.4f} | {row['ptm_fcc_percent']:.2f} | "
            f"{row['ag_msd_A2_unwrapped_per_atom']:.2f} |"
        )
    readme = [
        "# 20–40 ps 纳米 B / 微米 M3* OVITO 对照",
        "",
        "八幅视图使用真实的 20、25、30、40 ps LAMMPS 帧，纳米在上、微米在下，共用相机、视场和 1.2 Å 原子半径。坐标没有插值或更改。",
        "",
        "浅蓝表示尚未达到熔化判据的 Ag，包括 0 ps 已为非 FCC 的初始结构失序；灰色表示初始 FCC 原子加热后新失序但尚未达到红色判据；红色半透明表示满足逐原子迁移/熔化联合判据的 Ag。",
        "",
        *table,
        "",
        f"分类与指标审计：`{'PASS' if audit_gate['pass'] else 'FAIL'}`。具体时间步、Q6 映射误差和门控结果见 `audit_20_40ps.csv`、`audit_method.json`；逐原子数据保存在 `per_atom_classification/`。",
        "",
    ]
    (HERE / "README.md").write_text("\n".join(readme), encoding="utf-8")
    subprocess.run(["python3", str(HERE / "compose_montage.py")], check=True)


if __name__ == "__main__":
    main()
