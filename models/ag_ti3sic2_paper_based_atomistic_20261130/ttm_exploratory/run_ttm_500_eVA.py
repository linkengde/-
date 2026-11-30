#!/usr/bin/env python3
"""Round7 347,464 原子模型：固定骨架 + 纯 Ag EAM + TTM 参考耦合探索试跑。

此处的 Ti/Si/C 骨架只作刚性几何支撑；Ag–骨架为排斥 WCA 理想壁。
Python TTM 是仓库数值参考耦合器，不是生产级原生 LAMMPS TTM fix。
"""

import csv
import json
import math
import os
import resource
import sys
import time
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.spatial import cKDTree


ROOT = Path(__file__).resolve().parents[2] / "ag_ti3sic2_qsgs_1to1_finer"
B_DIR = ROOT / "potential_validation/geometry_constraint_B"
TRIAL_DIR = Path(os.environ.get(
    "AG_TTM_TRIAL_OUTPUT_DIR",
    str(B_DIR / "ttm_trial_20261125/round7_347k"),
))
DATA = Path(os.environ.get(
    "AG_TTM_MODEL_DATA",
    str(TRIAL_DIR / "Ag_Ti3SiC2_bicontinuous_200x200x300.data"),
))
sys.path.insert(0, str(ROOT))

from mpi4py import MPI  # noqa: E402
from lammps import lammps  # noqa: E402
from ag_ttm_reference import (  # noqa: E402
    AtomGridMap,
    AgParameters,
    AgTTMGrid,
    build_ag_grid_fields,
    lattice_temperature_by_cell,
    rescale_lattice_kinetic,
    KB_EV_K,
    M_VV2E_METAL,
)


def save_json(path, payload):
    """原子替换写报告，防止异常退出留下截断 JSON。"""
    temp = path.with_suffix(path.suffix + ".tmp")
    temp.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n")
    temp.replace(path)


def write_frame(lmp, name):
    """保存 OVITO 可读的完整压缩原子帧，含位置、速度和受力。"""
    path = TRIAL_DIR / f"{name}.dump.gz"
    lmp.command(
        f"write_dump all custom/gz {path} id type x y z vx vy vz fx fy fz modify sort id"
    )
    return path


def bottom_ag_ids_from_data(path, z_limit=20.0):
    """Recover the original fixed Ag IDs when resuming an older checkpoint."""
    atom_section = False
    ids = []
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            text = line.strip()
            if text.startswith("Atoms"):
                atom_section = True
                continue
            if not atom_section:
                continue
            fields = text.split()
            if len(fields) >= 5 and fields[0].isdigit() and int(fields[1]) == 4:
                if float(fields[4]) < z_limit:
                    ids.append(int(fields[0]))
    if not ids:
        raise RuntimeError("Could not recover the original bottom Ag atom IDs")
    return np.asarray(ids, dtype=np.int64)


def main():
    os.chdir(ROOT)
    nsteps = int(os.environ.get("AG_TTM_TRIAL_STEPS", "2000"))
    source_scale = float(os.environ.get("AG_TTM_SOURCE_SCALE", "1.0"))
    resume_step = int(os.environ.get("AG_TTM_RESUME_STEP", "0"))
    dt_ps = 0.0005  # 0.5 fs
    force_abort_eVA = 500.0  # 本次续算阈值；提高阈值不代表模型已通过物理验证
    if nsteps <= 0 or not math.isfinite(source_scale) or source_scale < 0.0:
        raise ValueError("模拟步数或热源倍率不合法")

    lx, ly, lz_box = 200.0, 200.0, 300.0
    z_material_lo, z_material_hi = 0.0, 150.0
    expanded = False
    resume_state = {}
    if resume_step:
        checkpoint_path = TRIAL_DIR / f"checkpoint_{resume_step:05d}.npz"
        with np.load(checkpoint_path, allow_pickle=False) as saved:
            resume_state = {key: np.array(saved[key], copy=True) for key in saved.files}
        if int(resume_state["step"]) != resume_step:
            raise RuntimeError("Requested resume step does not match its TTM checkpoint")
        source_scale = float(resume_state.get("source_scale", np.asarray(source_scale)))
        expanded = bool(resume_state["expanded"])
        lz_box = 500.0 if expanded else 300.0
        bottom_ag_ids = resume_state.get("bottom_ag_ids")
        if bottom_ag_ids is None:
            bottom_ag_ids = bottom_ag_ids_from_data(DATA)
        else:
            bottom_ag_ids = np.asarray(bottom_ag_ids, dtype=np.int64)
    else:
        bottom_ag_ids = None

    # 1. 装入归档原始几何；所有 Ti/Si/C 固定，底部 Ag 薄层固定。
    #    Ag-Ag 使用 Foiles Ag_u3 EAM；Ag–骨架使用 WCA 纯排斥几何边界。
    lmp = lammps(cmdargs=["-screen", "none", "-log", "none", "-sf", "omp"], comm=MPI.COMM_WORLD)
    commands = ([f"read_restart {TRIAL_DIR / f'checkpoint_{resume_step:05d}.restart'}"]
                if resume_step else [
        "units metal", "atom_style atomic", "boundary p p f", "atom_modify sort 0 0",
        f"read_data {DATA}",
    ]) + [
        f"include {B_DIR}/potential.geometry_wca_fixed_skeleton.inc",
        "neighbor 2.0 bin",
        "neigh_modify delay 0 every 1 check yes",
        "group Ag type 4",
        "group skeleton type 1 2 3",
    ]
    if resume_step:
        id_list = " ".join(str(int(atom_id)) for atom_id in bottom_ag_ids)
        commands.append(f"group bottom_Ag id {id_list}")
    else:
        commands.extend([
            "region r_bottom block INF INF INF INF 0.0 20.0 units box",
            "group bottom region r_bottom",
            "group bottom_Ag intersect Ag bottom",
        ])
    commands.extend([
        "group mobile_Ag subtract Ag bottom_Ag",
        "fix freeze_skeleton skeleton setforce 0.0 0.0 0.0",
        "fix freeze_bottom_Ag bottom_Ag setforce 0.0 0.0 0.0",
        "mass 4 107.8682",
        *([] if resume_step else ["velocity mobile_Ag create 300.0 190427 mom yes rot no dist gaussian"]),
        "timestep 0.0005",
        "fix integrate mobile_Ag nve",
        "thermo 1",
        "thermo_style custom step pe ke etotal temp",
        "thermo_modify lost error flush yes",
        "run 0",
    ])
    for command in commands:
        lmp.command(command)

    nlocal = int(lmp.extract_setting("nlocal"))
    x = lmp.numpy.extract_atom("x")
    v = lmp.numpy.extract_atom("v")
    f = lmp.numpy.extract_atom("f")
    types = lmp.numpy.extract_atom("type")
    ids = np.asarray(lmp.numpy.extract_atom("id")[:nlocal], dtype=np.int64)
    id_to_index = {int(atom_id): i for i, atom_id in enumerate(ids)}
    if not resume_step:
        bottom_ag_ids = ids[(types[:nlocal] == 4) & (x[:nlocal, 2] < 20.0)].copy()
    mobile_idx = np.flatnonzero(
        (types[:nlocal] == 4) & ~np.isin(ids, bottom_ag_ids)
    )
    if resume_step:
        missing_ids = [int(atom_id) for atom_id in resume_state["atom_ids"]
                       if int(atom_id) not in id_to_index]
        if missing_ids:
            raise RuntimeError(f"Restart is missing {len(missing_ids)} Ag atoms from the TTM map")
        newton_idx = np.asarray([id_to_index[int(atom_id)] for atom_id in resume_state["atom_ids"]], dtype=int)
    else:
        newton_idx = np.flatnonzero(
            (types[:nlocal] == 4)
            & (x[:nlocal, 2] >= 40.0)
            & (x[:nlocal, 2] <= z_material_hi)
        )
    if len(mobile_idx) < 1000 or len(newton_idx) < 1000:
        raise RuntimeError(
            f"移动 Ag 或 TTM 层数量异常：mobile={len(mobile_idx)}, TTM={len(newton_idx)}"
        )

    mobile_force0 = float(np.linalg.norm(np.asarray(f[:nlocal][mobile_idx]), axis=1).max())
    if mobile_force0 > force_abort_eVA:
        raise RuntimeError(f"初始移动 Ag Fmax={mobile_force0:.6g} eV/A，超过安全停止线")

    # 2. 只在实际材料厚度 0–150 Å 建电子网格；真空区不进入 TTM。
    masses = np.full(len(newton_idx), 107.8682)
    if resume_step:
        shape = resume_state["fraction_ag"].shape
        spacing = resume_state["spacing_A"]
        atom_map = AtomGridMap(resume_state["map_cell_ids"], resume_state["map_weights"], tuple(shape))
        fields = SimpleNamespace(fraction_ag=resume_state["fraction_ag"],
                                 source_power_eV_ps=resume_state["source_power_eV_ps"],
                                 atom_map=atom_map)
    else:
        xyz_newton = np.array(x[:nlocal][newton_idx], copy=True)
        shape = np.ceil(np.array([lx, ly, z_material_hi - z_material_lo]) / 10.0).astype(int)
        spacing = np.array([lx, ly, z_material_hi - z_material_lo]) / shape
        r2 = (xyz_newton[:, 0] - lx / 2.0) ** 2 + (xyz_newton[:, 1] - ly / 2.0) ** 2
        source_per_atom = (5.0 * source_scale / 20.0) * np.exp(
            -r2 / (30.0**2) - (z_material_hi - xyz_newton[:, 2]) / 20.0
        )
        fields = build_ag_grid_fields(
            xyz_newton,
            source_per_atom,
            tuple(shape),
            tuple(spacing),
            4.09**3 / 4.0,
        )
        atom_map = fields.atom_map
    params = AgParameters.from_csv(
        ROOT / "ttm_data/Ag_TTM_hybrid_figure_fit_300_20000K.csv",
        allow_low_temperature_extension=True,
    )
    grid = AgTTMGrid(
        params,
        fields.fraction_ag,
        tuple(spacing),
        fields.source_power_eV_ps,
        initial_temperature_K=300.0,
    )
    if resume_step:
        grid.temperature_K = resume_state["electron_temperature_K"]
        grid.time_ps = resume_step * dt_ps
    ag_idx = np.flatnonzero(types[:nlocal] == 4)
    ag_count = len(ag_idx)
    skeleton_count = nlocal - ag_count

    e_md0 = float(resume_state["initial_md_energy_eV"]) if resume_step else float(lmp.get_thermo("etotal"))
    e_electron0 = float(resume_state["initial_electron_energy_eV"]) if resume_step else float(grid.electron_energy_eV.sum())
    source_total = float(resume_state["source_total_eV"]) if resume_step else 0.0
    transfer_total = float(resume_state["transfer_total_eV"]) if resume_step else 0.0
    force_max_seen = float(resume_state.get("force_max_seen_eV_A", mobile_force0)) if resume_step else mobile_force0
    electron_temperature_max = float(grid.temperature_K.max())
    active_cells = fields.fraction_ag.ravel() > 0.0
    hot_cells = fields.source_power_eV_ps.ravel() >= 0.01 * fields.source_power_eV_ps.max()
    source_weights = fields.source_power_eV_ps.ravel()[hot_cells]
    started = time.monotonic()
    status = "COMPLETED"
    completed_step = resume_step
    if resume_step and int(lmp.get_thermo("step")) != resume_step:
        raise RuntimeError("LAMMPS restart step does not match TTM checkpoint")

    metrics_file = TRIAL_DIR / "step_metrics.csv"
    with metrics_file.open("a" if resume_step else "w", newline="") as stream:
        writer = csv.writer(stream)
        if not resume_step:
            writer.writerow([
            "step", "time_ps", "T_newton_Ag_K", "Tl_source_weighted_K", "Tl_active_max_K",
            "Te_active_min_K", "Te_max_K", "Fmax_mobile_Ag_eV_A", "source_total_eV",
            "electron_to_lattice_eV", "energy_ledger_residual_eV", "ttm_substeps",
            ])
        print(
            f"INIT atoms={lmp.get_natoms()} Ag_mobile={len(mobile_idx)} Ag_TTM={len(newton_idx)} "
            f"grid={tuple(int(q) for q in shape)} source_power={fields.source_power_eV_ps.sum():.9f}eV/ps "
            f"Fmax={mobile_force0:.6f}eV/A", flush=True
        )
        if not resume_step:
            write_frame(lmp, "frame_00000_step0")

        for offset in range(1, nsteps + 1):
            step = resume_step + offset
            lmp.command("run 1 pre no post no")
            completed_step = step
            e_md = float(lmp.get_thermo("etotal"))
            if step % 20 == 0:
                candidates = newton_idx[(x[newton_idx, 2] > 160.0) & (v[newton_idx, 2] > 0)]
                if len(candidates):
                    points = np.array(x[ag_idx], copy=True)
                    query = np.array(x[candidates], copy=True)
                    for coordinates in (points, query):
                        coordinates[:, :2] %= [lx, ly]
                        coordinates[:, 2] += 100.0
                    nearest = cKDTree(points, boxsize=[lx, ly, 1000.0]).query(query, k=2)[0][:, 1]
                    detached = candidates[nearest > 8.0]
                    if len(detached):
                        keep = ~np.isin(newton_idx, detached)
                        newton_idx = newton_idx[keep]
                        masses = masses[keep]
                        atom_map = AtomGridMap(atom_map.cell_ids[keep], atom_map.weights[keep], tuple(shape))
                        if not expanded:
                            lmp.command("change_box all z final 0 500 units box")
                            lz_box = 500.0
                            expanded = True
                            lmp.command("run 0 post no")
                            x, v, f = (lmp.numpy.extract_atom(key) for key in ("x", "v", "f"))
                            save_json(TRIAL_DIR / "box_expansion.json", {
                                "step": step, "time_ps": step * dt_ps, "z_top_A": lz_box,
                                "trigger": "Ag z>160 A, vz>0 and nearest Ag distance >8 A",
                                "detached_atoms_at_trigger": len(detached),
                            })
                            print(f"BOX_EXPANDED step={step} z_top_A={lz_box}", flush=True)
            velocity = np.array(v[:nlocal][newton_idx], copy=True)
            fmax = float(np.linalg.norm(np.asarray(f[:nlocal][mobile_idx]), axis=1).max())
            force_max_seen = max(force_max_seen, fmax)
            if not math.isfinite(fmax) or fmax > force_abort_eVA:
                status = f"FORCE_SAFETY_STOP_FMAX_{fmax:.6g}_EV_A"
                write_frame(lmp, f"safety_stop_step{step:05d}")
                print(status, flush=True)
                break

            tl = lattice_temperature_by_cell(
                velocity, masses, atom_map, smoothing_radius_cells=1
            )
            increment = grid.advance(dt_ps, tl, heat_on=True)
            velocity_new, applied = rescale_lattice_kinetic(
                velocity, masses, atom_map, increment.lattice_energy_per_cell_eV
            )
            v[:nlocal][newton_idx] = velocity_new
            source_total += increment.source_to_electron_eV
            transfer_total += float(applied.sum())

            tl_flat = lattice_temperature_by_cell(
                velocity_new, masses, atom_map, smoothing_radius_cells=1
            ).ravel()
            te_active = grid.temperature_K.ravel()[active_cells]
            te_min = float(te_active.min())
            te_max = float(grid.temperature_K.max())
            electron_temperature_max = max(electron_temperature_max, te_max)
            if te_max > 20000.0:
                status = f"TTM_TABLE_RANGE_STOP_TE_{te_max:.6g}_K"
                write_frame(lmp, f"safety_stop_step{step:05d}")
                print(status, flush=True)
                break

            tl_source = float(np.average(tl_flat[hot_cells], weights=source_weights))
            tl_max = float(np.nanmax(tl_flat[active_cells]))
            kinetic = 0.5 * M_VV2E_METAL * np.sum(masses[:, None] * velocity_new**2)
            temp_ag = float(2.0 * kinetic / (3.0 * len(newton_idx) * KB_EV_K))
            combined = e_md + float(applied.sum()) + float(grid.electron_energy_eV.sum())
            residual = combined - (e_md0 + e_electron0) - source_total

            if step % 20 == 0 or (not resume_step and step == 1) or offset == nsteps:
                writer.writerow([
                    step, f"{step * dt_ps:.6f}", f"{temp_ag:.8f}", f"{tl_source:.8f}",
                    f"{tl_max:.8f}", f"{te_min:.8f}", f"{te_max:.8f}", f"{fmax:.8f}",
                    f"{source_total:.10f}", f"{transfer_total:.10f}", f"{residual:.12g}",
                    increment.substeps,
                ])
                stream.flush()
                elapsed = time.monotonic() - started
                peak_rss_gib = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024**2)
                print(
                    f"step={step} t={step*dt_ps:.5f}ps T_Ag={temp_ag:.2f}K "
                    f"Tl_source={tl_source:.2f}K Tl_max={tl_max:.2f}K "
                    f"Te_minmax={te_min:.2f},{te_max:.2f}K Fmax={fmax:.4f}eV/A "
                    f"source={source_total:.3f}eV e2l={transfer_total:.3f}eV "
                    f"ledger={residual:.6g}eV substeps={increment.substeps} "
                    f"elapsed={elapsed:.1f}s peak_RSS={peak_rss_gib:.3f}GiB",
                    flush=True,
                )

            if step % 500 == 0 or offset == nsteps:
                lmp.command("run 0 pre no post no")
                write_frame(lmp, f"frame_{step*dt_ps:06.3f}ps_step{step:05d}")
                lmp.command(f"write_restart {TRIAL_DIR}/checkpoint_{step:05d}.restart")
                np.savez_compressed(TRIAL_DIR / f"checkpoint_{step:05d}.npz",
                                    step=step, electron_temperature_K=grid.temperature_K,
                                    electron_energy_eV=grid.electron_energy_eV,
                                    fraction_ag=fields.fraction_ag, spacing_A=spacing,
                                    source_power_eV_ps=fields.source_power_eV_ps,
                                    atom_ids=lmp.numpy.extract_atom("id")[newton_idx],
                                    map_cell_ids=atom_map.cell_ids, map_weights=atom_map.weights,
                                    source_total_eV=source_total, transfer_total_eV=transfer_total,
                                    initial_md_energy_eV=e_md0, initial_electron_energy_eV=e_electron0,
                                    expanded=expanded, source_scale=source_scale,
                                    bottom_ag_ids=bottom_ag_ids,
                                    force_max_seen_eV_A=force_max_seen)

    lmp.command("run 0 pre no post no")
    e_mdf = float(lmp.get_thermo("etotal"))
    e_electronf = float(grid.electron_energy_eV.sum())
    residual_final = (e_mdf + e_electronf) - (e_md0 + e_electron0) - source_total
    v_final = np.array(v[:nlocal][newton_idx], copy=True)
    ke_final = 0.5 * M_VV2E_METAL * np.sum(masses[:, None] * v_final**2)
    elapsed = time.monotonic() - started
    summary = {
        "status": status,
        "model_input": str(DATA),
        "model_atoms": int(lmp.get_natoms()),
        "Ag_atoms": ag_count,
        "Ti3SiC2_atoms": skeleton_count,
        "Ag_mobile_atoms": int(len(mobile_idx)),
        "Ag_TTM_atoms": int(len(newton_idx)),
        "box_A": [lx, ly, lz_box],
        "material_z_A": [z_material_lo, z_material_hi],
        "skeleton_handling": "all Ti/Si/C atoms fixed as an ideal rigid support",
        "bottom_boundary": "Ag with initial z<20 A fixed; no separate thermostat during this source-on trial",
        "Ag_Ag_potential": "Foiles Ag_u3.eam",
        "Ag_skeleton_boundary": "repulsive WCA geometric support; not a fitted physical interface",
        "TTM_implementation": "repository Python reference operator coupled through LAMMPS Python API; not native LAMMPS fix ttm",
        "duration_requested_ps": (resume_step + nsteps) * dt_ps,
        "duration_completed_ps": completed_step * dt_ps,
        "segment_duration_ps": nsteps * dt_ps,
        "timestep_fs": dt_ps * 1000.0,
        "source_peak_eV_ps_A2": 5.0 * source_scale,
        "source_scale": source_scale,
        "source_profile": "XY circular Gaussian (R=30 A) times z surface exponential (skin=20 A)",
        "electron_grid_shape": [int(q) for q in shape],
        "electron_grid_spacing_A": [float(q) for q in spacing],
        "source_total_eV": source_total,
        "electron_to_lattice_energy_eV": transfer_total,
        "combined_energy_residual_eV": residual_final,
        "newton_Ag_temperature_final_K": float(2.0 * ke_final / (3.0 * len(newton_idx) * KB_EV_K)),
        "mobile_Ag_Fmax_max_eV_A": force_max_seen,
        "electron_temperature_max_K": electron_temperature_max,
        "force_abort_threshold_eV_A": force_abort_eVA,
        "atom_to_grid_map": "fixed at starting coordinates for this short exploratory run",
        "runtime_s": elapsed,
        "process_peak_RSS_GiB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024**2),
        "trajectory_frames": sorted(p.name for p in TRIAL_DIR.glob("frame_*.dump.gz")),
        "limitations": [
            "The source model was built as geometry only and has not passed force minimization or thermal equilibration.",
            "All Ti3SiC2 atoms are immobile, so the scaffold does not vibrationally conduct heat.",
            "The WCA wall provides only geometric exclusion and has no calibrated Ag/MAX-phase binding or adhesion.",
            "The TTM operator is a numerical reference prototype with deterministic mean-field energy handoff.",
            "The atom-to-grid map remains fixed as Ag moves; large structural changes invalidate a production interpretation.",
            "This run contains only the heat-on stage; it does not establish a stable melt pool, heat-off response, or resolidification.",
        ],
    }
    save_json(TRIAL_DIR / "trial_summary.json", summary)
    print("FINAL " + json.dumps(summary, ensure_ascii=False), flush=True)
    lmp.close()
    MPI.Finalize()


if __name__ == "__main__":
    main()
