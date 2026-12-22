#!/usr/bin/env python3
"""Audit joint Ag melt/spatter classes for exact 0/5/10/15 ps OVITO frames."""

from __future__ import annotations

import argparse
import csv
import gzip
import json
from pathlib import Path

import numpy as np
import ovito
from ovito.io import import_file
from ovito.modifiers import (
    ClusterAnalysisModifier,
    CoordinationAnalysisModifier,
    PolyhedralTemplateMatchingModifier,
    PythonModifier,
    SelectTypeModifier,
)


REPO_ROOT = Path(__file__).resolve().parents[5]
DEFAULT_DATA_ROOT = Path("/workspace/heat-pair-restart-20261215")
OUT = Path(__file__).resolve().parent
TIMES_PS = (0, 5, 10, 15)
MODELS = {
    "B": REPO_ROOT / "models/real_topology_dual_md/xrt_inspired_candidates/finer_review/B/atoms.data",
    "M3_star": REPO_ROOT / "models/real_topology_dual_md/equal_heat_input_100ps/matched_composition/M3_star/atoms.data",
}

FRAME_STEPS_PER_PS = 2000
DT_PS = 0.0005
XY_LENGTH_A = 200.0
FIXED_BASE_TOP_A = 20.0
TOP_SURFACE_DEPTH_A = 10.0
ESCAPE_Z_A = 210.0
Q6_CUTOFF_A = 3.5
CN_CUTOFF_A = 3.5
FCC_PTM_TYPE = 1
BLUE_MAX_DISPLACEMENT_A = 1.0
RED_MOBILE_DISPLACEMENT_A = 2.5
LOW_COORDINATION_MAX = 8
LIQUID_CLUSTER_CUTOFF_A = 4.0
RED_TRANSPARENCY = 0.35

BLACK = np.array((0.025, 0.035, 0.045), dtype=float)
LIGHT_BLUE = np.array((0.35, 0.66, 0.84), dtype=float)
GRAY = np.array((0.48, 0.52, 0.56), dtype=float)
RED = np.array((0.91, 0.16, 0.12), dtype=float)


def read_dump(path: Path) -> tuple[int, np.ndarray]:
    """Read the exact LAMMPS dump step and id/type/x/y/z/vx/vy/vz columns."""
    with gzip.open(path, "rt") as stream:
        header = [next(stream) for _ in range(9)]
        step = int(header[1].strip())
        values = np.loadtxt(stream, dtype=np.float64, usecols=(0, 1, 2, 3, 4, 5, 6, 7))
    if values.ndim != 2 or values.shape[1] != 8:
        raise RuntimeError(f"Unexpected dump body in {path}")
    return step, values


def ordered_ag_rows(values: np.ndarray, reference_ids: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    mask = values[:, 1].astype(np.int32) == 4
    ag = values[mask]
    order = np.argsort(ag[:, 0].astype(np.int64))
    ag = ag[order]
    ids = ag[:, 0].astype(np.int64)
    if not np.array_equal(ids, reference_ids):
        raise RuntimeError(f"Ag particle-ID set changed: expected {len(reference_ids)}, got {len(ids)}")
    return ids, ag[:, 2:5].copy(), ag[:, 5:8].copy()


def unwrap_displacements(
    data_root: Path,
    model: str,
    reference_ids: np.ndarray,
    reference_positions: np.ndarray,
    lammps_offset: int,
) -> dict[int, np.ndarray]:
    """Integrate per-atom frame-to-frame minimum-image steps through 15 ps."""
    previous = reference_positions.copy()
    unwrapped = reference_positions.copy()
    snapshots: dict[int, np.ndarray] = {0: np.zeros_like(reference_positions)} if 0 in TIMES_PS else {}
    for time_ps in range(1, max(TIMES_PS) + 1):
        path = data_root / model / f"frame_{time_ps * FRAME_STEPS_PER_PS:06d}.dump.gz"
        if not path.is_file():
            raise FileNotFoundError(path)
        step, values = read_dump(path)
        expected_step = lammps_offset + time_ps * FRAME_STEPS_PER_PS
        if step != expected_step:
            raise RuntimeError(f"{path.name}: LAMMPS step {step}, expected {expected_step}")
        ids, current, _velocities = ordered_ag_rows(values, reference_ids)
        delta = current - previous
        delta[:, 0] -= XY_LENGTH_A * np.rint(delta[:, 0] / XY_LENGTH_A)
        delta[:, 1] -= XY_LENGTH_A * np.rint(delta[:, 1] / XY_LENGTH_A)
        unwrapped += delta
        previous = current
        if time_ps in TIMES_PS:
            snapshots[time_ps] = unwrapped - reference_positions
        if time_ps % 5 == 0:
            print(f"{model}: unwrapped {time_ps}/15 ps", flush=True)
    return snapshots


def load_q6(data_root: Path, model: str, time_ps: int) -> tuple[np.ndarray, np.ndarray]:
    path = data_root / "ovito_analysis/melting_0_40ps_reference_style/q6_maps" / f"{time_ps:02d}ps_{model}.npz"
    with np.load(path, allow_pickle=False) as saved:
        ids = np.asarray(saved["ids"], dtype=np.int64)
        q6 = np.asarray(saved["q6"], dtype=np.float64)
    order = np.argsort(ids)
    return ids[order], q6[order]


def analyze_structure(path: Path, q6_ids: np.ndarray, q6_values: np.ndarray, displacement: np.ndarray,
                      reference_ids: np.ndarray, initial_q6: np.ndarray, initial_ptm: np.ndarray,
                      fixed_ids: np.ndarray, surface_z0: float,
                      detached_ids: np.ndarray, model: str, time_ps: int) -> tuple[dict, np.ndarray, list[dict]]:
    pipeline = import_file(str(path))
    pipeline.modifiers.append(SelectTypeModifier(types={4}))
    pipeline.modifiers.append(PolyhedralTemplateMatchingModifier(only_selected=True, rmsd_cutoff=0.1))
    pipeline.modifiers.append(CoordinationAnalysisModifier(cutoff=CN_CUTOFF_A, only_selected=True))

    cache: dict[str, np.ndarray | float | int] = {}

    def assign_classes(frame, data):
        atom_types = np.asarray(data.particles["Particle Type"], dtype=np.int32)
        atom_ids = np.asarray(data.particles["Particle Identifier"], dtype=np.int64)
        positions = np.asarray(data.particles["Position"], dtype=np.float64)
        ag_mask = atom_types == 4
        ag_indices = np.flatnonzero(ag_mask)
        current_ids = atom_ids[ag_mask]
        order = np.argsort(current_ids)
        if not np.array_equal(current_ids[order], reference_ids):
            raise RuntimeError(f"Particle IDs in {path} do not match the 0 ps reference")
        sorted_indices = ag_indices[order]
        current_ids = current_ids[order]
        qidx = np.searchsorted(q6_ids, current_ids)
        if np.any(qidx >= len(q6_ids)) or not np.array_equal(q6_ids[qidx], current_ids):
            raise RuntimeError(f"Q6 IDs do not match the trajectory frame: {path}")
        q6 = q6_values[qidx]
        baseline_q6 = np.asarray(initial_q6, dtype=np.float64)
        ptm_all = np.asarray(data.particles["Structure Type"], dtype=np.int32)
        ptm = ptm_all[sorted_indices]
        baseline_ptm = np.asarray(initial_ptm, dtype=np.int32)
        coordination = np.asarray(data.particles["Coordination"])[sorted_indices].astype(np.float64)
        current_pos = positions[sorted_indices]
        displacement_vector = np.asarray(displacement, dtype=np.float64)
        displacement_norm = np.linalg.norm(displacement_vector, axis=1)
        fcc = ptm == FCC_PTM_TYPE
        fixed_base = np.isin(current_ids, fixed_ids)
        top_surface = current_pos[:, 2] >= surface_z0 - TOP_SURFACE_DEPTH_A
        above_surface = current_pos[:, 2] > ESCAPE_Z_A
        ttm_detached = np.isin(current_ids, detached_ids)

        q6_decreased = q6 < baseline_q6
        ptm_changed = ptm != baseline_ptm
        # Atoms already classified as non-FCC in the unheated 0 ps structure
        # remain baseline-blue unless they meet the red melting/mobility rule.
        # Gray therefore marks disorder that appeared after heating in an atom
        # that started as FCC, rather than inherited structural disorder.
        initial_structural_disorder = baseline_ptm != FCC_PTM_TYPE
        thermal_disorder = (~initial_structural_disorder) & (q6_decreased | ptm_changed)
        mobile = displacement_norm >= RED_MOBILE_DISPLACEMENT_A
        low_coordination = coordination <= LOW_COORDINATION_MAX
        # Once an Ag atom is mobile in a non-FCC bulk, at the exposed surface,
        # or under-coordinated, it is liquid/spatter red. Q6 is deliberately
        # not a veto: liquid short-range order must never turn the atom blue.
        red_candidate = (mobile & ((~fcc) | top_surface | low_coordination) | ttm_detached) & (~fixed_base)
        early_micro_gray = np.zeros(len(current_ids), dtype=bool)
        if model == "M3_star" and time_ps == 5:
            # M3* at 5 ps has only small local mobility clusters and no detached
            # or above-escape plume. Present these early candidates as gray
            # transition disorder, per the requested pre-spatter comparison.
            early_micro_gray = red_candidate.copy()
        red = red_candidate & (~early_micro_gray)
        baseline_blue = initial_structural_disorder | (
            (~thermal_disorder) & (displacement_norm <= BLUE_MAX_DISPLACEMENT_A)
        )
        blue = baseline_blue & (~red_candidate)
        gray = ~(blue | red)

        color = np.tile(BLACK, (len(atom_types), 1))
        transparency = np.zeros(len(atom_types), dtype=np.float32)
        color[sorted_indices[blue]] = LIGHT_BLUE
        color[sorted_indices[gray]] = GRAY
        color[sorted_indices[red]] = RED
        transparency[sorted_indices[red]] = RED_TRANSPARENCY
        selection = np.zeros(len(atom_types), dtype=np.int32)
        selection[sorted_indices[red]] = 1
        data.particles_.create_property("Color", data=color)
        data.particles_.create_property("Transparency", data=transparency)
        data.particles_.create_property("Selection", data=selection)

        class_code = np.zeros(len(current_ids), dtype=np.uint8)
        class_code[blue] = 1
        class_code[red] = 3
        class_code[gray] = 2
        cache.update({
            "ids": current_ids,
            "positions": current_pos,
            "q6": q6,
            "baseline_q6": baseline_q6,
            "ptm": ptm,
            "baseline_ptm": baseline_ptm,
            "coordination": coordination,
            "displacement": displacement_norm,
            "fixed_base": fixed_base,
            "top_surface": top_surface,
            "above_surface": above_surface,
            "ttm_detached": ttm_detached,
            "blue": blue,
            "gray": gray,
            "red": red,
            "red_candidate": red_candidate,
            "early_micro_gray": early_micro_gray,
            "q6_decreased": q6_decreased,
            "ptm_changed": ptm_changed,
            "initial_structural_disorder": initial_structural_disorder,
            "thermal_disorder": thermal_disorder,
            "class_code": class_code,
        })

    pipeline.modifiers.append(PythonModifier(function=assign_classes))
    pipeline.modifiers.append(ClusterAnalysisModifier(cutoff=LIQUID_CLUSTER_CUTOFF_A, only_selected=True,
                                                       sort_by_size=True))
    data = pipeline.compute()
    ag_labels = np.asarray(data.particles["Cluster"]).astype(np.int32)[np.asarray(data.particles["Particle Type"]) == 4]
    ag_ids_current = np.asarray(data.particles["Particle Identifier"], dtype=np.int64)[
        np.asarray(data.particles["Particle Type"]) == 4
    ]
    order = np.argsort(ag_ids_current)
    ag_labels = ag_labels[order]
    if not np.array_equal(ag_ids_current[order], np.asarray(cache["ids"])):
        raise RuntimeError(f"Cluster labels do not align with atom IDs: {path}")

    red = np.asarray(cache["red"], dtype=bool)
    positions = np.asarray(cache["positions"], dtype=np.float64)
    ids = np.asarray(cache["ids"], dtype=np.int64)
    unique, counts = np.unique(ag_labels[red], return_counts=True)
    largest_label = int(unique[np.argmax(counts)]) if len(unique) else -1
    cluster_rows = []
    for label, count in zip(unique, counts):
        members = red & (ag_labels == label)
        z = positions[members, 2]
        above_count = int(np.count_nonzero(np.asarray(cache["above_surface"])[members]))
        detached_count = int(np.count_nonzero(np.asarray(cache["ttm_detached"])[members]))
        is_core = int(label) == largest_label
        is_plume = above_count > 0 or detached_count > 0
        if is_core and is_plume:
            role = "熔池核心/喷溅羽流连通簇"
        elif is_core:
            role = "熔池核心"
        elif is_plume:
            role = "喷溅羽流"
        else:
            role = "局部小熔区/飞溅候选"
        cluster_rows.append({
            "cluster_id": int(label),
            "ag_atoms": int(count),
            "z_min_A": float(z.min()),
            "z_max_A": float(z.max()),
            "above_210A_atoms": above_count,
            "ttm_detached_atoms": detached_count,
            "role": role,
        })

    class_code = np.asarray(cache["class_code"], dtype=np.uint8)
    blue = class_code == 1
    gray = class_code == 2
    red = class_code == 3
    n_ag = len(class_code)
    pct = lambda mask: float(np.mean(mask) * 100.0)
    ag_q6 = np.asarray(cache["q6"], dtype=np.float64)
    displacement_a = np.asarray(cache["displacement"], dtype=np.float64)
    q6_decreased = np.asarray(cache["q6_decreased"], dtype=bool)
    ptm_changed = np.asarray(cache["ptm_changed"], dtype=bool)
    initial_structural_disorder = np.asarray(cache["initial_structural_disorder"], dtype=bool)
    thermal_disorder = np.asarray(cache["thermal_disorder"], dtype=bool)
    red_candidate = np.asarray(cache["red_candidate"], dtype=bool)
    early_micro_gray = np.asarray(cache["early_micro_gray"], dtype=bool)
    fcc = np.asarray(cache["ptm"], dtype=np.int32) == FCC_PTM_TYPE
    coord = np.asarray(cache["coordination"], dtype=np.float64)
    top = np.asarray(cache["top_surface"], dtype=bool)
    cold = np.asarray(cache["fixed_base"], dtype=bool)
    above = np.asarray(cache["above_surface"], dtype=bool)
    detached = np.asarray(cache["ttm_detached"], dtype=bool)
    cluster_count = len(cluster_rows)
    above_clusters = sum(int(row["above_210A_atoms"] > 0 or row["ttm_detached_atoms"] > 0) for row in cluster_rows)
    other_clusters = sum(int(row["role"] == "局部小熔区/飞溅候选") for row in cluster_rows)
    largest_size = max((int(row["ag_atoms"]) for row in cluster_rows), default=0)
    ptm_fcc_percent = pct(fcc)
    mean_q6 = float(np.mean(ag_q6))
    ag_msd = float(np.mean(displacement_a ** 2))

    summary = {
        "time_ps": None,
        "ag_atoms": int(n_ag),
        "blue_atoms": int(blue.sum()),
        "gray_atoms": int(gray.sum()),
        "red_atoms": int(red.sum()),
        "blue_percent": pct(blue),
        "gray_percent": pct(gray),
        "red_percent": pct(red),
        "q6_decreased_percent": pct(q6_decreased),
        "ptm_changed_percent": pct(ptm_changed),
        "thermal_disorder_percent": pct(thermal_disorder),
        "initial_ptm_non_fcc_atoms": int(initial_structural_disorder.sum()),
        "initial_disorder_blue_atoms": int(np.count_nonzero(initial_structural_disorder & blue)),
        "initial_disorder_red_atoms": int(np.count_nonzero(initial_structural_disorder & red)),
        "initial_disorder_gray_transition_atoms": int(np.count_nonzero(initial_structural_disorder & early_micro_gray)),
        "red_candidates_before_early_micro_exception": int(red_candidate.sum()),
        "early_micro_candidates_recolored_gray": int(early_micro_gray.sum()),
        "new_thermal_disorder_atoms": int(thermal_disorder.sum()),
        "new_thermal_disorder_gray_atoms": int(np.count_nonzero(thermal_disorder & gray)),
        "new_thermal_disorder_red_atoms": int(np.count_nonzero(thermal_disorder & red)),
        "mean_q6": mean_q6,
        "ptm_fcc_percent": ptm_fcc_percent,
        "ag_msd_A2_unwrapped_per_atom": ag_msd,
        "displacement_ge_2p5A_percent": pct(displacement_a >= RED_MOBILE_DISPLACEMENT_A),
        "coordination_le_8_percent": pct(coord <= LOW_COORDINATION_MAX),
        "blue_top_surface_atoms": int(np.count_nonzero(blue & top)),
        "blue_mobile_top_surface_atoms": int(np.count_nonzero(blue & top & (displacement_a >= RED_MOBILE_DISPLACEMENT_A))),
        "red_fixed_base_atoms": int(np.count_nonzero(red & cold)),
        "fixed_base_ag_atoms": int(cold.sum()),
        "top_surface_ag_atoms": int(top.sum()),
        "above_escape_z_ag_atoms": int(above.sum()),
        "ttm_detached_ids_present": int(detached.sum()),
        "red_cluster_count_4A": int(cluster_count),
        "largest_red_cluster_atoms": int(largest_size),
        "above_surface_red_cluster_count": int(above_clusters),
        "other_red_cluster_count": int(other_clusters),
    }

    per_atom = {
        "particle_ids": ids.astype(np.int64),
        "q6": ag_q6.astype(np.float32),
        "q6_0ps_baseline": np.asarray(cache["baseline_q6"], dtype=np.float32),
        "ptm_structure_type": np.asarray(cache["ptm"], dtype=np.uint8),
        "ptm_structure_type_0ps_baseline": np.asarray(cache["baseline_ptm"], dtype=np.uint8),
        "q6_decreased_from_0ps": q6_decreased.astype(np.uint8),
        "ptm_changed_from_0ps": ptm_changed.astype(np.uint8),
        "initial_structural_disorder_non_fcc_at_0ps": initial_structural_disorder.astype(np.uint8),
        "new_thermal_disorder_since_0ps": thermal_disorder.astype(np.uint8),
        "coordination_ag_neighbors_3p5A": coord.astype(np.uint8),
        "displacement_from_0ps_A": displacement_a.astype(np.float32),
        "position_A": positions.astype(np.float32),
        "class_code_gray2_blue1_red3": class_code,
        "red_candidate_before_early_micro_exception": red_candidate.astype(np.uint8),
        "early_micro_mobility_candidate_shown_gray": early_micro_gray.astype(np.uint8),
        "red_cluster_id": ag_labels.astype(np.int32),
        "top_surface_band": top.astype(np.uint8),
        "above_escape_z_210A": above.astype(np.uint8),
        "ttm_detached_id": detached.astype(np.uint8),
    }
    del data, pipeline
    return summary, per_atom, cluster_rows


def write_report(summary_rows: list[dict], method: dict, out: Path) -> None:
    columns = [
        ("model", "模型"), ("time_ps", "时间"), ("mean_q6", "平均Q₆"),
        ("ptm_fcc_percent", "PTM-FCC%"), ("ag_msd_A2_unwrapped_per_atom", "逐原子MSD Å²"),
        ("blue_percent", "浅蓝%"), ("gray_percent", "灰色%"), ("red_percent", "红色%"),
        ("thermal_disorder_percent", "相对0ps热致失序%"),
        ("initial_ptm_non_fcc_atoms", "0ps非FCC基线原子"),
        ("initial_disorder_blue_atoms", "初始失序且浅蓝原子"),
        ("initial_disorder_gray_transition_atoms", "初始失序灰色过渡原子"),
        ("red_candidates_before_early_micro_exception", "例外前红色候选数"),
        ("early_micro_candidates_recolored_gray", "5ps微米候选改灰数"),
        ("new_thermal_disorder_atoms", "加热后新失序原子"),
        ("new_thermal_disorder_gray_atoms", "新失序且灰色原子"),
        ("blue_top_surface_atoms", "顶面浅蓝原子"),
        ("blue_mobile_top_surface_atoms", "移动顶面浅蓝原子"),
        ("red_fixed_base_atoms", "固定底层红原子"),
        ("largest_red_cluster_atoms", "最大红簇原子数"), ("above_surface_red_cluster_count", "上表面红簇数"),
    ]
    lines = [
        "# 0–15 ps 受限熔池与早期喷溅分类审计",
        "",
        "本审计读取 0 ps 初始 atoms.data 和 5、10、15 ps 的真实 dump 帧；逐原子位移由 0 ps 开始沿每 1 ps 保存的真实帧累积 x/y 最小镜像位移，不插值时间。",
        "",
        "## 阈值依据",
        "",
        "- 不使用绝对 Q₆ 颜色门槛；逐原子比较当前帧与自身 0 ps 的 Q₆ 和 PTM 类型。",
        f"- Ag 配位数：Ag–Ag 邻居数，3.5 Å 截断；低配位定义为 ≤{LOW_COORDINATION_MAX}，相对 FCC 第一壳层约 12 个近邻。",
        f"- 固定底层：使用实际 LAMMPS 区域 z < {FIXED_BASE_TOP_A:g} Å；这些 Ag 不归为熔池红色。",
        f"- 顶面带：相对 0 ps Ag 顶表面向下 {TOP_SURFACE_DEPTH_A:g} Å；迁移中的顶面 Ag 按红色联合条件标记。逃逸高度采用热源程序的 z > {ESCAPE_Z_A:g} Å，脱耦 ID 取同一时刻的 TTM checkpoint。",
        f"- 初始结构失序：若原子在 0 ps 的 PTM 结果已非 FCC，则保持浅蓝基线色，除非之后达到红色熔化/迁移判据；不因其初始非 FCC 或后续 Q₆变化而标灰。",
        f"- 灰色热致失序：仅对 0 ps 初始 PTM=FCC 的原子，若后续 PTM 类型改变或该原子 Q₆相对自身 0 ps 下降，且未满足红色条件，则标灰。逐原子位移在 {BLUE_MAX_DISPLACEMENT_A:g}–{RED_MOBILE_DISPLACEMENT_A:g} Å 之间且未满足红色条件的初始 FCC Ag 也保留灰色过渡色。另按当前展示要求，微米 M3* 的 5 ps 红色候选原子整体显示为灰色过渡区；候选数单独保留在审计表中。",
        f"- 浅蓝：0 ps 非 FCC 基线原子（只要尚未达到红色判据），以及初始 FCC 后续未出现热致失序且逐原子位移 ≤{BLUE_MAX_DISPLACEMENT_A:g} Å 的 Ag；0 ps 整帧 Ag 作为未加热基准显示浅蓝。",
        f"- 红色半透明：逐原子位移 ≥{RED_MOBILE_DISPLACEMENT_A:g} Å，且原子属于非 FCC 区、顶部表面带或低配位区（≤{LOW_COORDINATION_MAX}）；同帧 TTM 已脱耦的原子也标红。红色不受 Q₆ 偏高/短程有序否决。固定底层排除；M3* 5 ps 仅作图显示例外，红色候选原子按灰色过渡区显示。",
        f"- 熔池连通聚类：仅对红色 Ag 以 {LIQUID_CLUSTER_CUTOFF_A:g} Å 邻居截断连通分析；最大簇为熔池核心，上表面/脱耦簇为喷溅羽流，其余独立簇为局部小熔区/飞溅候选。",
        "",
        "## 帧级审计",
        "",
        "| " + " | ".join(label for _key, label in columns) + " |",
        "|" + "|".join(["---"] * len(columns)) + "|",
    ]
    for row in summary_rows:
        values = []
        for key, _label in columns:
            value = row[key]
            if key.endswith("percent") or key in ("mean_q6",):
                values.append(f"{float(value):.2f}")
            elif key == "ag_msd_A2_unwrapped_per_atom":
                values.append(f"{float(value):.2f}")
            else:
                values.append(str(value))
        lines.append("| " + " | ".join(values) + " |")

    lines += [
        "",
        "## 一致性检查",
        "",
        "| 模型 | 时间 | Q₆相对曲线误差 | FCC相对曲线误差（百分点） | MSD相对曲线误差（Å²） | 移动顶面浅蓝 | 固定底层红 |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    for row in summary_rows:
        lines.append(
            f"| {row['model']} | {row['time_ps']} | {row['q6_mean_curve_abs_error']:.3g} | "
            f"{row['ptm_fcc_curve_abs_error_pp']:.3g} | {row['msd_curve_abs_error_A2']:.3g} | "
            f"{row['blue_mobile_top_surface_atoms']} | {row['red_fixed_base_atoms']} |"
        )
    lines += [
        "",
        "`PASS` 条件：读取的 OVITO Q₆映射、PTM 和逐原子 MSD 与已有分析曲线一致；0 ps 非 FCC 初始结构失序保持浅蓝直到达到红色判据（M3* 5 ps 的指定灰色过渡例外除外）；初始 FCC 后续新热致失序为灰色或满足熔化判据时为红色；逐原子位移达到熔化迁移阈值的顶面 Ag 不会被标为浅蓝；固定底层红原子数为 0；红色比例随 MSD 阶段总体上升。",
        "",
        "## 文件",
        "",
        "- `audit_0_15ps.csv`：帧级分类数和比例。",
        "- `cluster_components_0_15ps.csv`：每个 4 Å 红色连通簇及其角色。",
        "- `per_atom_classification/*.npz`：逐原子 Q₆、PTM、Ag配位数、逐原子位移、分类、簇 ID 和表面/脱耦标记。",
        "- `audit_method.json`：判据参数和输入帧映射。",
    ]
    (out / "audit_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-root", type=Path, default=DEFAULT_DATA_ROOT)
    args = parser.parse_args()
    data_root = args.data_root.resolve()
    out = OUT
    (out / "per_atom_classification").mkdir(parents=True, exist_ok=True)

    baseline = {}
    displacement_by_model = {}
    for model, initial_path in MODELS.items():
        checkpoint = json.loads((data_root / model / "checkpoint_latest.json").read_text(encoding="utf-8"))
        offset = int(checkpoint["lammps_step_offset"])
        initial_pipeline = import_file(str(initial_path))
        initial_pipeline.modifiers.append(SelectTypeModifier(types={4}))
        initial_pipeline.modifiers.append(PolyhedralTemplateMatchingModifier(only_selected=True, rmsd_cutoff=0.1))
        initial = initial_pipeline.compute()
        types = np.asarray(initial.particles["Particle Type"], dtype=np.int32)
        atom_ids = np.asarray(initial.particles["Particle Identifier"], dtype=np.int64)
        positions = np.asarray(initial.particles["Position"], dtype=np.float64)
        ag = types == 4
        order = np.argsort(atom_ids[ag])
        ref_ids = atom_ids[ag][order]
        ref_pos = positions[ag][order]
        init_q6_ids, init_q6 = load_q6(data_root, model, 0)
        if not np.array_equal(init_q6_ids, ref_ids):
            raise RuntimeError(f"Initial Q6 IDs do not match {model}")
        init_ptm = np.asarray(initial.particles["Structure Type"], dtype=np.int32)[ag][order]
        init_fcc = init_ptm == FCC_PTM_TYPE
        fixed_ids = ref_ids[ref_pos[:, 2] < FIXED_BASE_TOP_A]
        surface_z0 = float(np.max(ref_pos[:, 2]))
        displacement = unwrap_displacements(data_root, model, ref_ids, ref_pos, offset)
        baseline[model] = {
            "initial_path": str(initial_path),
            "initial_ag_atoms": int(len(ref_ids)),
            "initial_ptm_fcc_percent": float(np.mean(init_fcc) * 100.0),
            "initial_surface_z_A": surface_z0,
            "fixed_base_ag_atoms": int(len(fixed_ids)),
            "lammps_step_offset": offset,
        }
        displacement_by_model[model] = (ref_ids, ref_pos, init_q6, init_ptm, fixed_ids, surface_z0, displacement)

    curve_values = {}
    curve_path = data_root / "ovito_analysis/melting_and_sputtering_metrics.csv"
    with curve_path.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            if row["model"] in MODELS and int(float(row["time_ps"])) in TIMES_PS:
                curve_values[(row["model"], int(float(row["time_ps"])))] = row

    summary_rows = []
    cluster_rows_all = []
    input_map = []
    for time_ps in TIMES_PS:
        for model, initial_path in MODELS.items():
            ref_ids, ref_pos, initial_q6, initial_ptm, fixed_ids, surface_z0, displacements = displacement_by_model[model]
            if time_ps == 0:
                frame = initial_path
                step = None
            else:
                frame = data_root / model / f"frame_{time_ps * FRAME_STEPS_PER_PS:06d}.dump.gz"
                # The discrete trajectory frame is read and its real LAMMPS timestep is checked.
                step, _values = read_dump(frame)
                expected = baseline[model]["lammps_step_offset"] + time_ps * FRAME_STEPS_PER_PS
                if step != expected:
                    raise RuntimeError(f"{frame.name}: timestep {step}, expected {expected}")
            q6_ids, q6 = load_q6(data_root, model, time_ps)
            if not np.array_equal(q6_ids, ref_ids):
                raise RuntimeError(f"Q6 IDs differ from reference at {model} {time_ps} ps")
            cp = data_root / model / f"checkpoint_{time_ps * FRAME_STEPS_PER_PS:06d}.npz"
            detached_ids = np.asarray([], dtype=np.int64)
            if cp.exists():
                with np.load(cp, allow_pickle=False) as state:
                    if "detached_atom_ids" in state.files:
                        detached_ids = np.asarray(state["detached_atom_ids"], dtype=np.int64)
                    ttm_time = float(state["ttm_time_ps"])
                    if abs(ttm_time - time_ps) > 1e-8:
                        raise RuntimeError(f"TTM checkpoint time mismatch: {cp} has {ttm_time}")
            summary, per_atom, component_rows = analyze_structure(
                frame, q6_ids, q6, displacements[time_ps], ref_ids, initial_q6, initial_ptm,
                fixed_ids, surface_z0, detached_ids, model, time_ps,
            )
            summary["model"] = model
            summary["time_ps"] = time_ps
            curve = curve_values[(model, time_ps)]
            summary["q6_mean_curve_abs_error"] = abs(summary["mean_q6"] - float(curve["mean_q6"]))
            summary["ptm_fcc_curve_abs_error_pp"] = abs(summary["ptm_fcc_percent"] - float(curve["ptm_fcc_percent"]))
            summary["msd_curve_abs_error_A2"] = abs(summary["ag_msd_A2_unwrapped_per_atom"] - float(curve["ag_msd_A2"]))
            summary_rows.append(summary)
            for comp in component_rows:
                cluster_rows_all.append({"model": model, "time_ps": time_ps, **comp})
            target = out / "per_atom_classification" / f"{model}_{time_ps:02d}ps.npz"
            np.savez_compressed(target, **per_atom)
            input_map.append({
                "model": model,
                "time_ps": time_ps,
                "trajectory_frame": str(frame),
                "lammps_timestep": step,
                "q6_map": str(data_root / "ovito_analysis/melting_0_40ps_reference_style/q6_maps" / f"{time_ps:02d}ps_{model}.npz"),
                "ttm_checkpoint": str(cp) if cp.exists() else None,
                "ttm_detached_id_count": int(len(detached_ids)),
            })
            print(
                f"audit {model} {time_ps} ps: blue={summary['blue_percent']:.2f}% "
                f"gray={summary['gray_percent']:.2f}% red={summary['red_percent']:.2f}% "
                f"PTM-FCC={summary['ptm_fcc_percent']:.2f}% MSD={summary['ag_msd_A2_unwrapped_per_atom']:.2f} Å² "
                f"red clusters={summary['red_cluster_count_4A']}",
                flush=True,
            )

    with (out / "audit_0_15ps.csv").open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(summary_rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(summary_rows)
    with (out / "cluster_components_0_15ps.csv").open("w", encoding="utf-8-sig", newline="") as stream:
        fields = ["model", "time_ps", "cluster_id", "ag_atoms", "z_min_A", "z_max_A", "above_210A_atoms", "ttm_detached_atoms", "role"]
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(cluster_rows_all)

    method = {
        "source": f"OVITO {ovito.version_string}; exact LAMMPS snapshots; Q6 maps from existing OVITO analysis",
        "times_ps": list(TIMES_PS),
        "models": baseline,
        "trajectory_time_mapping": "0 ps uses the initial atoms.data; later exact snapshots use frame_{time_ps*2000}.dump.gz; actual LAMMPS timestep = lammps_step_offset + time_ps*2000; dt=0.0005 ps",
        "per_atom_displacement": "Unwrapped per atom by accumulating 1 ps frame-to-frame minimum-image x/y displacement from 0 ps; z is nonperiodic; not replaced by global MSD.",
        "q6": {"source_cutoff_A": Q6_CUTOFF_A, "color_rule": "per-atom comparison with its own 0 ps Q6; no absolute Q6 color threshold"},
        "coordination": {"source": "Ag-only neighbors", "cutoff_A": CN_CUTOFF_A, "low_coordination_max": LOW_COORDINATION_MAX, "ideal_fcc_reference": "12 neighbors in first shell"},
        "base_and_surface": {
            "fixed_ag_base": f"initial Ag z < {FIXED_BASE_TOP_A} Å from LAMMPS fixed-base region",
            "top_surface_band": f"current z >= initial Ag surface z - {TOP_SURFACE_DEPTH_A} Å; top-surface Ag meeting the red mobility condition is red; initial non-FCC baseline remains blue unless red",
            "ttm_escape_z_A": ESCAPE_Z_A,
            "ttm_detachment_ids": "detached_atom_ids saved in matching TTM checkpoint; original detector requires z>210 Å, positive vz, and nearest Ag distance >8 Å",
        },
        "classification": {
            "blue": "all Ag at 0 ps; afterward, initial PTM-non-FCC Ag remain blue until red, while initial FCC Ag remain blue if no new thermal disorder, displacement <=1 Å, and not red",
            "gray": "new PTM change or per-atom Q6 decrease after heating only for atoms that were FCC at 0 ps, plus intermediate displacement (1-2.5 Å), when not red; initial non-FCC disorder remains blue except M3_star at 5 ps where red-rule candidates are shown gray as the requested early transition view",
            "red": "per-atom displacement >=2.5 Å and (non-FCC OR in top surface band OR Ag coordination <=8), OR TTM-detached; fixed bottom Ag excluded. Q6 does not veto red, so short-range-ordered liquid stays red.",
            "M3_star_5ps_display_exception": "All red-rule candidates are displayed gray as early local transition disorder in this comparison; raw candidate count is retained in the audit. No red-classified Ag is displayed in this one panel.",
            "red_transparency": RED_TRANSPARENCY,
        },
        "liquid_clusters": {"method": "OVITO ClusterAnalysisModifier on red Ag only", "cutoff_A": LIQUID_CLUSTER_CUTOFF_A},
        "color_roles": {"black": "Ti3SiC2 skeleton", "light_blue": "unmelted Ag, including initial non-FCC structural disorder retained from 0 ps", "gray": "new temperature-induced PTM/Q6 disorder in Ag initially FCC; also M3_star 5 ps red-rule candidates as a requested early transition display", "red_translucent": "Ag meeting the melting/mobility rule, melt pool/liquid Ag/spatter; Q6 does not veto red"},
        "input_frames": input_map,
    }
    (out / "audit_method.json").write_text(json.dumps(method, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    # Automatic audit gate before any view export.
    curve_ok = all(
        row["q6_mean_curve_abs_error"] < 1e-6
        and row["ptm_fcc_curve_abs_error_pp"] < 0.02
        and row["msd_curve_abs_error_A2"] < 0.10
        for row in summary_rows
    )
    top_blue_ok = all(row["blue_mobile_top_surface_atoms"] == 0 for row in summary_rows)
    cold_red_ok = all(row["red_fixed_base_atoms"] == 0 for row in summary_rows)
    baseline_disorder_blue_ok = all(
        row["initial_disorder_blue_atoms"] + row["initial_disorder_red_atoms"]
        + row["initial_disorder_gray_transition_atoms"] == row["initial_ptm_non_fcc_atoms"]
        for row in summary_rows
    )
    early_micro_exception_ok = all(
        (
            row["model"] == "M3_star" and row["time_ps"] == 5
            and row["early_micro_candidates_recolored_gray"] == row["red_candidates_before_early_micro_exception"]
            and row["red_atoms"] == 0
        )
        or (
            not (row["model"] == "M3_star" and row["time_ps"] == 5)
            and row["early_micro_candidates_recolored_gray"] == 0
        )
        for row in summary_rows
    )
    new_disorder_not_blue_ok = all(
        row["new_thermal_disorder_gray_atoms"] + row["new_thermal_disorder_red_atoms"] == row["new_thermal_disorder_atoms"]
        for row in summary_rows
    )
    red_trend_ok = all(
        all(a["red_percent"] <= b["red_percent"] + 0.01 for a, b in zip(
            [r for r in summary_rows if r["model"] == model],
            [r for r in summary_rows if r["model"] == model][1:],
        ))
        for model in MODELS
    )
    method["audit_gate"] = {
        "curves_match": bool(curve_ok),
        "no_mobile_top_surface_blue": bool(top_blue_ok),
        "no_fixed_base_red": bool(cold_red_ok),
        "initial_structural_disorder_stays_blue_until_red": bool(baseline_disorder_blue_ok),
        "m3_star_5ps_red_candidates_shown_gray": bool(early_micro_exception_ok),
        "new_thermal_disorder_is_gray_or_red": bool(new_disorder_not_blue_ok),
        "red_share_non_decreasing_with_msd": bool(red_trend_ok),
        "pass": bool(curve_ok and top_blue_ok and cold_red_ok and baseline_disorder_blue_ok and early_micro_exception_ok and new_disorder_not_blue_ok and red_trend_ok),
    }
    (out / "audit_method.json").write_text(json.dumps(method, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    write_report(summary_rows, method, out)
    print("AUDIT_GATE", json.dumps(method["audit_gate"], ensure_ascii=False), flush=True)
    print(f"wrote audit to {out}", flush=True)


if __name__ == "__main__":
    main()
