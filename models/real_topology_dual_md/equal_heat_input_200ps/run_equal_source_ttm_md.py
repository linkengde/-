#!/usr/bin/env python3
"""从已发布的 B 与 M3* 初始结构独立执行等总输入 TTM–MD 加热。

本脚本保留每 5 ps 检查点，并在用户指定的关键时刻写完整原子坐标帧。
它调用仓库中的 Python 参考 TTM 算法及 LAMMPS Python API；不是原生 LAMMPS TTM fix。
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import time
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parent
MODEL_RELEASE_ROOT = ROOT.parent
REPO_ROOT = ROOT.parents[2]
RUN_ROOT = Path("/tmp/ag_b_m3star_equal_source_200ps")
DT_PS = 0.0005
MATERIAL_LENGTHS_A = np.array([200.0, 200.0, 200.0])
BOX_LENGTHS_A = np.array([200.0, 200.0, 5000.0])
GRID_SHAPE = (20, 20, 20)
GRID_SPACING_A = (10.0, 10.0, 10.0)
SOURCE_PEAK_E_V_PS_A2 = 5.0
SOURCE_RADIUS_A = 30.0
SOURCE_SKIN_A = 20.0
SOURCE_TARGET_E_V_PS = 3200.0
SURFACE_Z_A = 200.0
TTM_Z_MIN_A = 40.0
TTM_Z_MAX_A = 200.0
DETACH_Z_A = 210.0
DETACH_MIN_NEAREST_AG_A = 8.0
FORCE_STOP_E_V_A = 500.0
CHECKPOINT_INTERVAL_STEPS = 10000  # 每 5 ps 写一对可续算检查点。
CSV_INTERVAL_STEPS = 100
KEY_TIMES_PS = (0.0, 20.0, 52.0, 55.0, 66.0, 70.0, 90.0, 100.0, 150.0, 200.0)
MODEL_INPUTS = {
    "B": MODEL_RELEASE_ROOT / "xrt_inspired_candidates/finer_review/B/atoms.data",
    "M3_star": MODEL_RELEASE_ROOT / "equal_heat_input_100ps/matched_composition/M3_star/atoms.data",
}
MODEL_SHA256 = {
    "B": "da9c556aaa8aeb1a50858e480785bb272400e36b4708ec2994d6552a9fe2d82c",
    "M3_star": "fc8d690de550bb4a3ca6507b2f92c748866c113526a8d313f996cc7e48171116",
}

import sys

sys.path.insert(0, str(ROOT / "ttm"))
from ag_ttm_reference import (  # noqa: E402
    AgParameters,
    AgTTMGrid,
    AtomGridMap,
    build_ag_grid_fields,
    lattice_temperature_by_cell,
    rescale_lattice_kinetic,
    KB_EV_K,
    M_VV2E_METAL,
)


def sha256(path: Path) -> str:
    """流式计算输入文件 SHA-256，记录本轮实际采用的模型版本。"""
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def save_json(path: Path, value: dict) -> None:
    """先写临时文件再替换，避免中断留下不完整报告。"""
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, ensure_ascii=False, indent=2) + "\n")
    temporary.replace(path)


def write_frame(lmp, path: Path) -> None:
    """输出包含 ID、类型、位置和速度的完整 OVITO 可读原子帧。"""
    lmp.command(
        f"write_dump all custom {path} id type x y z vx vy vz modify sort id"
    )


def create_lammps(model: str, resume: bool, restart_path: Path | None):
    """创建 LAMMPS 状态；骨架和 z<20 Å Ag 固定，其余 Ag 做 NVE。"""
    from lammps import lammps

    model_dir = RUN_ROOT / model
    log_path = model_dir / "lammps.log"
    lmp = lammps(
        cmdargs=["-screen", "none", "-log", str(log_path), "-sf", "omp"]
    )
    if resume:
        if restart_path is None:
            raise ValueError("续算时必须指定 LAMMPS restart 文件")
        lmp.command(f"read_restart {restart_path}")
        setup = [
            "atom_modify sort 0 0",
            f"include {ROOT / 'potential.geometry_wca_fixed_skeleton.inc'}",
            "neighbor 2.0 bin",
            "neigh_modify delay 0 every 1 check yes",
        ]
    else:
        setup = [
            "units metal",
            "atom_style atomic",
            "boundary p p f",
            "atom_modify sort 0 0",
            f"read_data {MODEL_INPUTS[model]}",
            f"include {ROOT / 'potential.geometry_wca_fixed_skeleton.inc'}",
            "neighbor 2.0 bin",
            "neigh_modify delay 0 every 1 check yes",
            "change_box all z final 0.0 5000.0 units box",
        ]
    setup += [
        "group Ag type 4",
        "group skeleton type 1 2 3",
        "region r_bottom block INF INF INF INF 0.0 20.0 units box",
        "group bottom region r_bottom",
        "group bottom_Ag intersect Ag bottom",
        "group mobile_Ag subtract Ag bottom_Ag",
        "fix freeze_skeleton skeleton setforce 0.0 0.0 0.0",
        "fix freeze_bottom_Ag bottom_Ag setforce 0.0 0.0 0.0",
        "mass 4 107.8682",
    ]
    if not resume:
        seed = 190427 if model == "B" else 190428
        setup.append(
            f"velocity mobile_Ag create 300.0 {seed} mom yes rot no dist gaussian"
        )
    setup += [
        f"timestep {DT_PS}",
        "fix integrate mobile_Ag nve",
        "thermo 100",
        "thermo_style custom step pe ke etotal temp",
        "thermo_modify lost error flush yes",
        "run 0",
    ]
    for command in setup:
        lmp.command(command)
    return lmp


def create_ttm_fields(lmp, nlocal: int):
    """按相同高斯空间形状建立 Ag 网格，再按总功率归一到 3200 eV/ps。"""
    x = lmp.numpy.extract_atom("x")
    atom_type = np.asarray(lmp.numpy.extract_atom("type")[:nlocal])
    ttm_idx = np.flatnonzero(
        (atom_type == 4)
        & (x[:nlocal, 2] >= TTM_Z_MIN_A)
        & (x[:nlocal, 2] <= TTM_Z_MAX_A)
    )
    if len(ttm_idx) < 1000:
        raise RuntimeError(f"TTM Ag 数量异常：{len(ttm_idx)}")
    xyz = np.array(x[:nlocal][ttm_idx], copy=True)
    r2 = (xyz[:, 0] - 100.0) ** 2 + (xyz[:, 1] - 100.0) ** 2
    q = (SOURCE_PEAK_E_V_PS_A2 / SOURCE_SKIN_A) * np.exp(
        -r2 / (SOURCE_RADIUS_A**2) - (SURFACE_Z_A - xyz[:, 2]) / SOURCE_SKIN_A
    )
    fields = build_ag_grid_fields(
        xyz,
        q,
        GRID_SHAPE,
        GRID_SPACING_A,
        4.09**3 / 4.0,
    )
    raw_power = float(fields.source_power_eV_ps.sum())
    if not math.isfinite(raw_power) or raw_power <= 0.0:
        raise RuntimeError(f"初始热源总功率无效：{raw_power}")
    scale = SOURCE_TARGET_E_V_PS / raw_power
    power = fields.source_power_eV_ps * scale
    if not np.isclose(power.sum(), SOURCE_TARGET_E_V_PS, rtol=1e-12, atol=1e-10):
        raise RuntimeError("网格热源归一化后总功率不等于目标值")
    return ttm_idx, fields, power, raw_power, scale


def key_step_map(target_ps: float) -> dict[int, float]:
    """把目标物理时间转成真实 MD 步号，不通过插值生成帧。"""
    result = {}
    for time_ps in KEY_TIMES_PS:
        if time_ps <= target_ps + 1e-12:
            step = round(time_ps / DT_PS)
            if not math.isclose(step * DT_PS, time_ps, abs_tol=1e-12):
                raise ValueError(f"关键时间不落在 MD 步上：{time_ps} ps")
            result[step] = time_ps
    return result


def checkpoint(lmp, model: str, step: int, grid: AgTTMGrid, spacing: np.ndarray,
               atom_ids: np.ndarray, atom_map: AtomGridMap, bottom_ids: np.ndarray,
               initial_md_e: float, source_total: float, transfer_total: float,
               fmax_seen: float, electron_temp_max: float, source_raw: float,
               source_scale: float, status: str) -> Path:
    """每 5 ps 写 LAMMPS 原子状态与 TTM 场，支持从同一步严格续算。"""
    folder = RUN_ROOT / model / "checkpoints"
    folder.mkdir(parents=True, exist_ok=True)
    tag = f"step_{step:07d}"
    restart = folder / f"{tag}.restart"
    restart_tmp = folder / f"{tag}.restart.tmp"
    state = folder / f"{tag}.npz"
    state_tmp = folder / f"{tag}.npz.tmp"
    lmp.command(f"write_restart {restart_tmp}")
    restart_tmp.replace(restart)
    with state_tmp.open("wb") as stream:
        np.savez_compressed(
            stream,
            step=step,
            electron_temperature_K=grid.temperature_K,
            fraction_ag=grid.f_ag,
            source_power_eV_ps=grid.source_power,
            spacing_A=spacing,
            atom_ids=atom_ids,
            map_cell_ids=atom_map.cell_ids,
            map_weights=atom_map.weights,
            bottom_ag_ids=bottom_ids,
            initial_md_energy_eV=initial_md_e,
            source_total_eV=source_total,
            transfer_total_eV=transfer_total,
            force_max_seen_eV_A=fmax_seen,
            electron_temperature_max_K=electron_temp_max,
            source_raw_eV_ps=source_raw,
            source_scale=source_scale,
            status=status,
        )
    state_tmp.replace(state)
    latest = {
        "model": model,
        "time_ps": step * DT_PS,
        "step": step,
        "lammps_restart": str(restart.relative_to(RUN_ROOT / model)),
        "ttm_state": str(state.relative_to(RUN_ROOT / model)),
        "status": status,
    }
    save_json(RUN_ROOT / model / "checkpoint_latest.json", latest)
    return restart


def main() -> None:
    global RUN_ROOT
    parser = argparse.ArgumentParser()
    parser.add_argument("--model", choices=tuple(MODEL_INPUTS), required=True)
    parser.add_argument("--target-ps", type=float, default=200.0)
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--output-dir", type=Path, default=RUN_ROOT)
    args = parser.parse_args()
    if args.target_ps <= 0 or args.target_ps > 200.0:
        raise ValueError("本轮目标时间必须在 (0, 200] ps")
    model = args.model
    RUN_ROOT = args.output_dir.expanduser().resolve()
    RUN_ROOT.mkdir(parents=True, exist_ok=True)
    model_dir = RUN_ROOT / model
    model_dir.mkdir(parents=True, exist_ok=True)
    actual_input_hash = sha256(MODEL_INPUTS[model])
    if actual_input_hash != MODEL_SHA256[model]:
        raise RuntimeError(
            f"{model} atoms.data SHA-256 与发布版不一致：{actual_input_hash}"
        )
    os.chdir(ROOT)

    saved = {}
    resume_restart = None
    if args.resume:
        latest = json.loads((model_dir / "checkpoint_latest.json").read_text())
        resume_restart = model_dir / latest["lammps_restart"]
        with np.load(model_dir / latest["ttm_state"], allow_pickle=False) as archive:
            saved = {key: np.array(archive[key], copy=True) for key in archive.files}
    lmp = create_lammps(model, args.resume, resume_restart)
    nlocal = int(lmp.extract_setting("nlocal"))
    x = lmp.numpy.extract_atom("x")
    v = lmp.numpy.extract_atom("v")
    f = lmp.numpy.extract_atom("f")
    atom_type = np.asarray(lmp.numpy.extract_atom("type")[:nlocal])
    atom_ids_all = np.asarray(lmp.numpy.extract_atom("id")[:nlocal], dtype=np.int64)
    id_to_index = {int(atom_id): i for i, atom_id in enumerate(atom_ids_all)}
    ag_idx = np.flatnonzero(atom_type == 4)
    mobile_idx = np.flatnonzero((atom_type == 4) & (x[:nlocal, 2] >= 20.0))
    bottom_ids = atom_ids_all[(atom_type == 4) & (x[:nlocal, 2] < 20.0)]
    fmax_seen = float(np.linalg.norm(np.asarray(f[:nlocal][mobile_idx]), axis=1).max())
    if not math.isfinite(fmax_seen) or fmax_seen > FORCE_STOP_E_V_A:
        raise RuntimeError(f"初始移动 Ag Fmax={fmax_seen:.6g} eV/Å，达到 500 eV/Å 停止线")

    if args.resume:
        step0 = int(saved["step"])
        ttm_ids = np.asarray(saved["atom_ids"], dtype=np.int64)
        missing = [int(atom_id) for atom_id in ttm_ids if int(atom_id) not in id_to_index]
        if missing:
            raise RuntimeError(f"LAMMPS restart 丢失 {len(missing)} 个 TTM Ag 原子")
        ttm_idx = np.asarray([id_to_index[int(atom_id)] for atom_id in ttm_ids], dtype=int)
        atom_map = AtomGridMap(saved["map_cell_ids"], saved["map_weights"], GRID_SHAPE)
        fraction = saved["fraction_ag"]
        source_power = saved["source_power_eV_ps"]
        raw_power = float(saved["source_raw_eV_ps"])
        source_scale = float(saved["source_scale"])
        spacing = saved["spacing_A"]
        params = AgParameters.from_csv(ROOT / "ttm/Ag_TTM_hybrid_figure_fit_300_20000K.csv",
                                       allow_low_temperature_extension=True)
        grid = AgTTMGrid(params, fraction, tuple(spacing), source_power, initial_temperature_K=300.0)
        grid.temperature_K = saved["electron_temperature_K"]
        grid.time_ps = step0 * DT_PS
        source_total = float(saved["source_total_eV"])
        transfer_total = float(saved["transfer_total_eV"])
        initial_md_e = float(saved["initial_md_energy_eV"])
        electron_temp_max = float(saved["electron_temperature_max_K"])
        fmax_seen = float(saved["force_max_seen_eV_A"])
    else:
        step0 = 0
        bottom_ids = atom_ids_all[(atom_type == 4) & (x[:nlocal, 2] < 20.0)].copy()
        ttm_idx, fields, source_power, raw_power, source_scale = create_ttm_fields(lmp, nlocal)
        atom_map = fields.atom_map
        spacing = np.asarray(GRID_SPACING_A, dtype=float)
        params = AgParameters.from_csv(ROOT / "ttm/Ag_TTM_hybrid_figure_fit_300_20000K.csv",
                                       allow_low_temperature_extension=True)
        grid = AgTTMGrid(params, fields.fraction_ag, GRID_SPACING_A, source_power,
                         initial_temperature_K=300.0)
        source_total = 0.0
        transfer_total = 0.0
        initial_md_e = float(lmp.get_thermo("etotal"))
        electron_temp_max = float(grid.temperature_K.max())

    if int(lmp.get_thermo("step")) != step0:
        raise RuntimeError("LAMMPS restart 步数与 TTM 检查点不一致")
    if not args.resume:
        write_frame(lmp, model_dir / "frame_000.000ps_step0000000.dump")

    frame_steps = key_step_map(args.target_ps)
    if args.resume:
        frame_steps = {step: t for step, t in frame_steps.items() if step > step0}
    stop_step = round(args.target_ps / DT_PS)
    if not math.isclose(stop_step * DT_PS, args.target_ps, abs_tol=1e-12):
        raise ValueError("目标模拟时长必须落在 0.5 fs 时间步上")
    metrics_path = model_dir / "step_metrics.csv"
    mode = "a" if args.resume else "w"
    status = "RUNNING"
    started = time.monotonic()
    with metrics_path.open(mode, newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        if not args.resume:
            writer.writerow([
                "step", "time_ps", "Ag_TTM_K", "Te_active_max_K", "source_power_eV_ps",
                "source_total_eV", "electron_to_lattice_eV", "Fmax_mobile_Ag_eV_A",
                "energy_ledger_residual_eV", "ttm_substeps", "detached_TTM_Ag_count",
            ])
        print(
            f"START model={model} t0={step0*DT_PS:.4f}ps target={args.target_ps:.4f}ps "
            f"atoms={lmp.get_natoms()} Ag={len(ag_idx)} TTM_Ag={len(ttm_idx)} "
            f"source_raw={raw_power:.9f}eV/ps scale={source_scale:.9f} "
            f"source_actual={float(grid.source_power.sum()):.9f}eV/ps "
            f"Fmax0={fmax_seen:.6f}eV/A", flush=True
        )
        for step in range(step0 + 1, stop_step + 1):
            lmp.command("run 1 pre no post no")
            fmax = float(np.linalg.norm(np.asarray(f[:nlocal][mobile_idx]), axis=1).max())
            fmax_seen = max(fmax_seen, fmax)
            if not math.isfinite(fmax) or fmax > FORCE_STOP_E_V_A:
                status = f"FORCE_SAFETY_STOP_{fmax:.6g}_eV_A"
                write_frame(lmp, model_dir / f"safety_stop_{step*DT_PS:010.4f}ps.dump")
                break

            # 只从确实离开主体的 Ag 中移除电子-晶格耦合映射；原子仍参与 MD。
            if step % 200 == 0 and len(ttm_idx):
                z = x[:nlocal][ttm_idx, 2]
                vz = v[:nlocal][ttm_idx, 2]
                candidates = ttm_idx[(z > DETACH_Z_A) & (vz > 0.0)]
                if len(candidates):
                    ag_xyz = np.array(x[:nlocal][ag_idx], copy=True)
                    ag_xyz[:, 0] %= BOX_LENGTHS_A[0]
                    ag_xyz[:, 1] %= BOX_LENGTHS_A[1]
                    ag_xyz[:, 2] += 1000.0
                    query_xyz = np.array(x[:nlocal][candidates], copy=True)
                    query_xyz[:, 0] %= BOX_LENGTHS_A[0]
                    query_xyz[:, 1] %= BOX_LENGTHS_A[1]
                    query_xyz[:, 2] += 1000.0
                    tree = cKDTree(ag_xyz, boxsize=[200.0, 200.0, 10000.0])
                    nearest = tree.query(query_xyz, k=2)[0][:, 1]
                    detached_mask = nearest > DETACH_MIN_NEAREST_AG_A
                    detached = candidates[detached_mask]
                    if len(detached):
                        keep = ~np.isin(ttm_idx, detached)
                        ttm_idx = ttm_idx[keep]
                        ttm_ids = atom_ids_all[ttm_idx]
                        masses = np.full(len(ttm_idx), 107.8682)
                        atom_map = AtomGridMap(
                            atom_map.cell_ids[keep], atom_map.weights[keep], GRID_SHAPE
                        )
                        if len(ttm_idx) < 1000:
                            status = "TTM_ATOM_COUNT_SAFETY_STOP"
                            break
                        with (model_dir / "detachment_events.csv").open("a", newline="") as event_stream:
                            event_writer = csv.writer(event_stream)
                            if event_stream.tell() == 0:
                                event_writer.writerow(["step", "time_ps", "atom_id", "z_A", "vz_A_ps", "nearest_Ag_A"])
                            for atom, distance in zip(detached, nearest[detached_mask]):
                                event_writer.writerow([
                                    step, f"{step*DT_PS:.6f}", int(atom_ids_all[atom]),
                                    f"{x[atom,2]:.8f}", f"{v[atom,2]:.8f}", f"{distance:.8f}",
                                ])

            velocity = np.array(v[:nlocal][ttm_idx], copy=True)
            masses = np.full(len(ttm_idx), 107.8682)
            lattice_t = lattice_temperature_by_cell(velocity, masses, atom_map, smoothing_radius_cells=1)
            accounting = grid.advance(DT_PS, lattice_t, heat_on=True)
            velocity_new, applied = rescale_lattice_kinetic(
                velocity, masses, atom_map, accounting.lattice_energy_per_cell_eV
            )
            v[:nlocal][ttm_idx] = velocity_new
            source_total += accounting.source_to_electron_eV
            transfer_total += float(applied.sum())
            electron_temp_max = max(electron_temp_max, float(grid.temperature_K.max()))
            e_md = float(lmp.get_thermo("etotal"))
            residual = e_md + float(applied.sum()) + float(grid.electron_energy_eV.sum()) \
                - initial_md_e - source_total
            if step % CSV_INTERVAL_STEPS == 0 or step in frame_steps or step == stop_step:
                kinetic = 0.5 * M_VV2E_METAL * 107.8682 * np.sum(velocity_new**2)
                t_ag = float(2.0 * kinetic / (3.0 * len(ttm_idx) * KB_EV_K))
                writer.writerow([
                    step, f"{step*DT_PS:.6f}", f"{t_ag:.8f}",
                    f"{float(grid.temperature_K.max()):.8f}", f"{float(grid.source_power.sum()):.10f}",
                    f"{source_total:.10f}", f"{transfer_total:.10f}", f"{fmax:.8f}",
                    f"{residual:.12g}", accounting.substeps, len(ag_idx)-len(ttm_idx),
                ])
                stream.flush()
            if step in frame_steps:
                frame_time = frame_steps[step]
                write_frame(lmp, model_dir / f"frame_{frame_time:07.3f}ps_step{step:07d}.dump")
                print(f"FRAME model={model} time={frame_time:.3f}ps step={step}", flush=True)
            if step % 100 == 0:
                print(
                    f"PROGRESS model={model} step={step}/{stop_step} t={step*DT_PS:.3f}ps "
                    f"source={source_total/1000:.3f}keV e2l={transfer_total/1000:.3f}keV "
                    f"Te_max={grid.temperature_K.max():.1f}K Fmax={fmax:.3f}eV/A "
                    f"TTM_Ag={len(ttm_idx)} elapsed={time.monotonic()-started:.1f}s",
                    flush=True,
                )
            if step % CHECKPOINT_INTERVAL_STEPS == 0 or step == stop_step:
                restart = checkpoint(
                    lmp, model, step, grid, spacing, atom_ids_all[ttm_idx], atom_map,
                    bottom_ids, initial_md_e, source_total, transfer_total, fmax_seen,
                    electron_temp_max, raw_power, source_scale, status,
                )
                print(f"CHECKPOINT model={model} time={step*DT_PS:.3f}ps file={restart.name}", flush=True)

    lmp.command("run 0 pre no post no")
    if status == "RUNNING":
        status = "COMPLETED"
    final_step = int(lmp.get_thermo("step"))
    final = {
        "model": model,
        "status": status,
        "input_atoms_data": str(MODEL_INPUTS[model].relative_to(REPO_ROOT)),
        "input_sha256": actual_input_hash,
        "atoms": int(lmp.get_natoms()),
        "Ag_atoms_initial": int(len(ag_idx)),
        "Ag_TTM_atoms_final": int(len(ttm_idx)),
        "time_ps": final_step * DT_PS,
        "dt_fs": DT_PS * 1000.0,
        "box_A": BOX_LENGTHS_A.tolist(),
        "ttm_grid": list(GRID_SHAPE),
        "ttm_spacing_A": list(GRID_SPACING_A),
        "source_target_eV_ps": SOURCE_TARGET_E_V_PS,
        "source_input_total_eV": source_total,
        "electron_to_lattice_total_eV": transfer_total,
        "source_raw_initial_eV_ps": raw_power,
        "source_scale_initial": source_scale,
        "force_max_mobile_Ag_eV_A": fmax_seen,
        "force_stop_threshold_eV_A": FORCE_STOP_E_V_A,
        "energy_ledger_residual_eV": float(lmp.get_thermo("etotal"))
            + float(grid.electron_energy_eV.sum()) - initial_md_e - source_total,
        "saved_key_times_ps": sorted(frame_steps.values()),
        "runtime_s": time.monotonic() - started,
        "method": "Python reference TTM coupled through LAMMPS Python API; fixed Ag-cell map between TTM detach events",
        "limitations": [
            "The B and M3* released atom coordinates are generated models; this run starts from their atoms.data with 300 K velocities.",
            "Ti3SiC2 atoms are fixed and Ag–skeleton interaction is repulsive WCA geometry support.",
            "The TTM is the repository's deterministic reference prototype, not a validated production fix.",
            "The force threshold is a safety stop at 500 eV/A, not evidence of physical validity.",
        ],
    }
    save_json(model_dir / "run_summary.json", final)
    print("FINAL " + json.dumps(final, ensure_ascii=False), flush=True)
    lmp.close()


if __name__ == "__main__":
    main()
