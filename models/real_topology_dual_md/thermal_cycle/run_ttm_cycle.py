#!/usr/bin/env python3
"""Short TTM tests and 300 K sink / heat-off cycles for B and M3*."""
from __future__ import annotations

import argparse
import csv
import json
import math
import time
from collections import deque
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from runtime_common import (
    CASES, DT_PS, LAYER_FIXED_Z_HI_A, LAYER_SINK_Z_HI_A,
    MATERIAL_Z_HI_A, TTM_PARAMETERS, atom_arrays, lammps_common_commands,
    load_lammps, new_lammps, sha256, write_json, write_lammps_group_by_ids,
)


def make_parser():
    p = argparse.ArgumentParser()
    p.add_argument("--case", choices=["B", "M3star"], required=True)
    p.add_argument("--equilibrium-restart", type=Path)
    p.add_argument("--resume-checkpoint", type=Path)
    p.add_argument("--outdir", type=Path, required=True)
    p.add_argument("--mode", choices=["cold-test", "switch-test", "target", "scheduled"], default="switch-test")
    p.add_argument("--test-ps", type=float, default=0.1)
    p.add_argument("--switch-on-ps", type=float, default=0.1)
    p.add_argument("--switch-cool-ps", type=float, default=0.1)
    p.add_argument("--source-on-ps", type=float)
    p.add_argument("--max-heat-ps", type=float, default=100.0)
    p.add_argument("--cool-ps", type=float, default=350.0)
    p.add_argument("--output-ps", type=float, default=1.0)
    p.add_argument("--checkpoint-ps", type=float, default=10.0)
    p.add_argument("--source-scale", type=float, default=1.0)
    p.add_argument("--target-K", type=float, default=1600.0)
    p.add_argument("--moving-average-ps", type=float, default=1.0)
    p.add_argument("--force-stop-eV-A", type=float, default=50.0)
    return p


def make_fields(xyz, source_scale):
    from ag_ttm_reference import build_ag_grid_fields
    shape = (20, 20, 20)
    spacing = (10.0, 10.0, 10.0)
    r2 = (xyz[:, 0] - 100.0) ** 2 + (xyz[:, 1] - 100.0) ** 2
    q = (5.0 * source_scale / 20.0) * np.exp(-r2 / 30.0**2 - (MATERIAL_Z_HI_A - xyz[:, 2]) / 20.0)
    fields = build_ag_grid_fields(xyz, q, shape, spacing, 4.09**3 / 4.0)
    return fields


def initialize(lmp, source_scale):
    from ag_ttm_reference import AgParameters, AgTTMGrid
    ids, types, xyz, velocity, force, id_to_index = atom_arrays(lmp)
    mask = (types == 4) & (xyz[:, 2] >= LAYER_SINK_Z_HI_A) & (xyz[:, 2] <= MATERIAL_Z_HI_A)
    newton_ids = ids[mask].copy()
    newton_index = np.asarray([id_to_index[int(q)] for q in newton_ids], dtype=int)
    fields = make_fields(np.array(xyz[newton_index], copy=True), source_scale)
    params = AgParameters.from_csv(TTM_PARAMETERS, allow_low_temperature_extension=True)
    grid = AgTTMGrid(params, fields.fraction_ag, (10.0, 10.0, 10.0), fields.source_power_eV_ps, initial_temperature_K=300.0)
    hot = fields.source_power_eV_ps.ravel() >= 0.01 * fields.source_power_eV_ps.max()
    return {
        "grid": grid, "mapping": fields.atom_map, "newton_ids": newton_ids,
        "newton_index": newton_index, "masses": np.full(len(newton_index), 107.8682),
        "hot": hot, "hot_weights": fields.source_power_eV_ps.ravel()[hot],
        "active": fields.fraction_ag.ravel() > 0,
        "ids": ids, "types": types, "xyz": xyz, "velocity": velocity, "force": force,
        "id_to_index": id_to_index, "initial_xyz": np.array(xyz, copy=True),
        "initial_types": np.array(types, copy=True), "source_total": 0.0,
        "transfer_total": 0.0, "bath_offset": 0.0, "bath_total": 0.0,
        "bath_raw_total": 0.0, "force_max": 0.0,
        "md_initial": float(lmp.get_thermo("etotal")),
        "electron_initial": float(grid.electron_energy_eV.sum()),
        "completed_step": int(lmp.get_thermo("step")),
        "origin_step": int(lmp.get_thermo("step")), "window": deque(maxlen=2000),
        "off_step": None, "source_hit": False,
        "heat_start_step": int(lmp.get_thermo("step")),
        "base_ids": ids[(types == 4) & (xyz[:, 2] < LAYER_FIXED_Z_HI_A)].copy(),
        "sink_ids": ids[(types == 4) & (xyz[:, 2] >= LAYER_FIXED_Z_HI_A) & (xyz[:, 2] < LAYER_SINK_Z_HI_A)].copy(),
    }


def checkpoint(lmp, s, outdir, case, source_scale, sink_fix_e, phase):
    folder = outdir / "checkpoints" / f"step_{s['completed_step']:09d}"
    folder.mkdir(parents=True, exist_ok=False)
    restart = folder / "lammps.restart"
    lmp.command(f"write_restart {restart}")
    state_path = folder / "ttm_state.npz"
    with state_path.open("wb") as stream:
        np.savez_compressed(
            stream, completed_step=np.asarray(s["completed_step"]), dt_ps=np.asarray(DT_PS),
            ttm_time_ps=np.asarray(s["grid"].time_ps), fraction_ag=s["grid"].f_ag,
            grid_temperature_K=s["grid"].temperature_K, source_power_eV_ps=s["grid"].source_power,
            grid_spacing_A=s["grid"].spacing_A, grid_shape=np.asarray(s["grid"].temperature_K.shape),
            newton_ids=s["newton_ids"], map_cell_ids=s["mapping"].cell_ids, map_weights=s["mapping"].weights,
            source_scale=np.asarray(source_scale), source_total_eV=np.asarray(s["source_total"]),
            transfer_total_eV=np.asarray(s["transfer_total"]), bath_total_eV=np.asarray(s["bath_total"]),
            bath_raw_total_eV=np.asarray(s["bath_raw_total"]),
            bath_fix_scalar_eV=np.asarray(0.0), md_initial_eV=np.asarray(s["md_initial"]),
            electron_initial_eV=np.asarray(s["electron_initial"]), force_max_eV_A=np.asarray(s["force_max"]),
            initial_xyz=s["initial_xyz"], initial_types=s["initial_types"],
            moving_window_K=np.asarray(s["window"], dtype=float),
            off_step=np.asarray(-1 if s["off_step"] is None else s["off_step"]),
            source_hit=np.asarray(s["source_hit"]), base_ids=s["base_ids"], sink_ids=s["sink_ids"],
            heat_start_step=np.asarray(s["heat_start_step"]),
            origin_step=np.asarray(s["origin_step"]),
        )
    meta = {
        "case": case, "phase": phase, "completed_step": s["completed_step"],
        "time_ps": (s["completed_step"] - s["origin_step"]) * DT_PS, "source_scale": source_scale,
        "lammps_restart_sha256": sha256(restart), "ttm_state_sha256": sha256(state_path),
        "restart_file": str(restart), "ttm_state_file": str(state_path),
    }
    write_json(folder / "CHECKPOINT.json", meta)
    return folder


def restore(lmp, folder):
    from ag_ttm_reference import AgParameters, AgTTMGrid, AtomGridMap
    meta = json.loads((folder / "CHECKPOINT.json").read_text(encoding="utf-8"))
    restart = Path(meta["restart_file"])
    state_path = Path(meta["ttm_state_file"])
    if sha256(restart) != meta["lammps_restart_sha256"] or sha256(state_path) != meta["ttm_state_sha256"]:
        raise RuntimeError("Checkpoint hash mismatch")
    with np.load(state_path, allow_pickle=False) as a:
        base_ids = np.array(a["base_ids"], dtype=np.int64, copy=True)
        sink_ids = np.array(a["sink_ids"], dtype=np.int64, copy=True)
        newton_ids = np.array(a["newton_ids"], dtype=np.int64, copy=True)
        fraction = np.array(a["fraction_ag"], copy=True)
        source_power = np.array(a["source_power_eV_ps"], copy=True)
        spacing = tuple(float(q) for q in a["grid_spacing_A"])
        temperature = np.array(a["grid_temperature_K"], copy=True)
        mapping = AtomGridMap(np.array(a["map_cell_ids"], dtype=np.int64), np.array(a["map_weights"], dtype=float), tuple(int(q) for q in a["grid_shape"]))
        source_scale = float(a["source_scale"])
        source_total = float(a["source_total_eV"])
        transfer_total = float(a["transfer_total_eV"])
        bath_total = float(a["bath_total_eV"])
        bath_raw_total = float(a["bath_raw_total_eV"])
        _unused_old_fix = float(a["bath_fix_scalar_eV"])
        md_initial = float(a["md_initial_eV"])
        electron_initial = float(a["electron_initial_eV"])
        force_max = float(a["force_max_eV_A"])
        initial_xyz = np.array(a["initial_xyz"], dtype=float, copy=True)
        initial_types = np.array(a["initial_types"], dtype=np.int32, copy=True)
        completed = int(a["completed_step"])
        off_step_value = int(a["off_step"])
        source_hit = bool(a["source_hit"])
        heat_start_step = int(a["heat_start_step"])
        origin_step = int(a["origin_step"])
        window = np.array(a["moving_window_K"], dtype=float, copy=True)
        ttm_time = float(a["ttm_time_ps"])
    # Rebuild the groups and fixes before this function is called.
    ids, types, xyz, velocity, force, id_to_index = atom_arrays(lmp)
    if int(lmp.get_thermo("step")) != completed:
        raise RuntimeError("LAMMPS restart step and TTM saved step differ")
    newton_index = np.asarray([id_to_index[int(q)] for q in newton_ids], dtype=int)
    params = AgParameters.from_csv(TTM_PARAMETERS, allow_low_temperature_extension=True)
    grid = AgTTMGrid(params, fraction, spacing, source_power, initial_temperature_K=300.0)
    grid.temperature_K = temperature
    grid.time_ps = ttm_time
    active = fraction.ravel() > 0
    hot = source_power.ravel() >= 0.01 * source_power.max()
    return {
        "grid": grid, "mapping": mapping, "newton_ids": newton_ids, "newton_index": newton_index,
        "masses": np.full(len(newton_index), 107.8682), "hot": hot, "hot_weights": source_power.ravel()[hot],
        "active": active, "ids": ids, "types": types, "xyz": xyz, "velocity": velocity, "force": force,
        "id_to_index": id_to_index, "initial_xyz": initial_xyz, "initial_types": initial_types,
        "source_total": source_total, "transfer_total": transfer_total, "bath_offset": 0.0,
        "bath_total": bath_total, "bath_raw_total": bath_raw_total,
        "force_max": force_max, "md_initial": md_initial, "electron_initial": electron_initial,
        "completed_step": completed, "window": deque(window.tolist(), maxlen=max(1, len(window))),
        "off_step": None if off_step_value < 0 else off_step_value, "source_hit": source_hit,
        "base_ids": base_ids, "sink_ids": sink_ids, "source_scale": source_scale,
        "heat_start_step": heat_start_step,
        "origin_step": origin_step,
    }


def snapshot_metrics(s, phase, lmp, sink_fix_e, energy_residual):
    from ag_ttm_reference import lattice_temperature_by_cell
    tl = lattice_temperature_by_cell(s["velocity"][s["newton_index"]], s["masses"], s["mapping"], smoothing_radius_cells=1)
    source_temp = float(np.average(tl.ravel()[s["hot"]], weights=s["hot_weights"]))
    x, types, v = s["xyz"], s["types"], s["velocity"]
    mobile = (types == 4) & (s["initial_xyz"][:, 2] >= LAYER_FIXED_Z_HI_A)
    delta = x[mobile] - s["initial_xyz"][mobile]
    delta[:, :2] -= np.rint(delta[:, :2] / 200.0) * 200.0
    distance = np.linalg.norm(delta, axis=1)
    skel = types != 4
    ds = x[skel] - s["initial_xyz"][skel]
    all_ag = np.flatnonzero(types == 4)
    candidates = all_ag[(x[all_ag, 2] > MATERIAL_Z_HI_A + 10.0) & (v[all_ag, 2] > 0.0)]
    escaped = 0
    if len(candidates):
        pos = np.column_stack((np.mod(x[all_ag, 0], 200.0), np.mod(x[all_ag, 1], 200.0), x[all_ag, 2] + 1e6))
        tree = cKDTree(pos, boxsize=[200.0, 200.0, 2e6])
        query = np.column_stack((np.mod(x[candidates, 0], 200.0), np.mod(x[candidates, 1], 200.0), x[candidates, 2] + 1e6))
        escaped = int(np.count_nonzero(tree.query(query, k=2)[0][:, 1] > 8.0))
    te = s["grid"].temperature_K.ravel()[s["active"]]
    sink_total = s["bath_total"]
    return {
        "phase": phase,
        "Ag_T_newton_mean_K": float(np.mean(tl.ravel()[s["active"]])),
        "Ag_T_source_weighted_K": source_temp,
        "Ag_T_source_1ps_mean_K": float(np.mean(s["window"])) if s["window"] else source_temp,
        "Ag_T_source_1ps_mean_valid": bool(s["window"].maxlen and len(s["window"]) == s["window"].maxlen),
        "Ti3SiC2_T_local_K": "", "Te_mean_K": float(np.mean(te)), "Te_max_K": float(np.max(te)),
        "Ag_melt_fraction_est": "", "Ag_mean_migration_A": float(np.mean(distance)),
        "Ag_rms_migration_A": float(np.sqrt(np.mean(distance * distance))),
        "Ag_max_migration_A": float(np.max(distance, initial=0.0)),
        "spatter_atom_count_screen": escaped, "skeleton_retained_fraction": 1.0,
        "skeleton_max_displacement_A": float(np.linalg.norm(ds, axis=1).max(initial=0.0)),
        "source_input_total_eV": s["source_total"], "sink_langevin_total_eV": sink_total,
        "sink_langevin_tally_raw_eV": s["bath_raw_total"],
        "system_energy_balance_residual_eV": energy_residual, "mobile_Ag_Fmax_eV_A": s["force_max"],
        "LAMMPS_etotal_eV": float(lmp.get_thermo("etotal")),
        "electron_energy_eV": float(s["grid"].electron_energy_eV.sum()),
        "Ag_melt_fraction_note": "filled by OVITO PTM postprocess as baseline-relative non-FCC estimate",
    }


def run(args):
    if args.outdir.exists() and any(args.outdir.iterdir()):
        raise FileExistsError(f"Output directory is not empty: {args.outdir}")
    if args.resume_checkpoint is None:
        if args.equilibrium_restart is None or not args.equilibrium_restart.is_file():
            raise FileNotFoundError(args.equilibrium_restart)
        restart_to_read = args.equilibrium_restart
        restart_step = 0
    else:
        resume_meta = json.loads((args.resume_checkpoint / "CHECKPOINT.json").read_text(encoding="utf-8"))
        if resume_meta["case"] != args.case:
            raise ValueError("Checkpoint case does not match --case")
        restart_to_read = Path(resume_meta["restart_file"])
        restart_step = int(resume_meta["completed_step"])
    args.outdir.mkdir(parents=True, exist_ok=True)
    MPI, lammps_cls = load_lammps()
    lmp = None
    try:
        lmp = new_lammps(lammps_cls, args.outdir / "run.lammps.log")
        if args.resume_checkpoint is None:
            lammps_common_commands(lmp, "read_restart", restart_to_read)
        else:
            with np.load(args.resume_checkpoint / "ttm_state.npz", allow_pickle=False) as a:
                base_ids = np.array(a["base_ids"], dtype=np.int64, copy=True)
                sink_ids = np.array(a["sink_ids"], dtype=np.int64, copy=True)
            for command in [
                "units metal", "atom_style atomic", "boundary p p f", "atom_modify sort 0 0",
                f"read_restart {restart_to_read.resolve()}",
                f"include {Path(__file__).resolve().parents[3] / 'models' / 'ag_ti3sic2_qsgs_1to1_finer' / 'potential_validation' / 'geometry_constraint_B' / 'potential.geometry_wca_fixed_skeleton.inc'}",
                "neighbor 2.0 bin", "neigh_modify delay 0 every 1 check yes",
                "group Ag type 4", "group skeleton type 1 2 3",
            ]:
                lmp.command(command)
            write_lammps_group_by_ids(lmp, "base_Ag", base_ids)
            write_lammps_group_by_ids(lmp, "sink_Ag", sink_ids)
            for command in [
                "group mobile_Ag subtract Ag base_Ag",
                "fix freeze_skeleton skeleton setforce 0.0 0.0 0.0",
                "fix freeze_base base_Ag setforce 0.0 0.0 0.0",
                "mass 4 107.8682", f"timestep {DT_PS:.9f}",
            ]:
                lmp.command(command)
        for command in [
            "thermo 1", "compute Tmobile mobile_Ag temp", "compute Tsink sink_Ag temp",
            "fix integrate_mobile mobile_Ag nve",
            # LAMMPS does not checkpoint the Langevin RNG stream. Use a fresh,
            # checkpoint-derived seed on restore so resumed noise is not a
            # repeated segment of the original run's random sequence.
            f"fix sink_bath sink_Ag langevin 300.0 300.0 1.0 {CASES[args.case]['seed'] + 991 + restart_step} tally yes",
            "thermo_style custom step pe ke etotal c_Tmobile c_Tsink f_sink_bath",
            "thermo_modify temp Tmobile lost error flush yes", "run 0 pre no post no",
        ]:
            lmp.command(command)
        s = initialize(lmp, args.source_scale) if args.resume_checkpoint is None else restore(lmp, args.resume_checkpoint)
        source_scale = args.source_scale if args.resume_checkpoint is None else s["source_scale"]
        start_step = s["completed_step"]
        on_steps = int(round((args.source_on_ps if args.mode == "scheduled" else args.switch_on_ps) / DT_PS))
        moving_steps = max(1, int(round(args.moving_average_ps / DT_PS)))
        s["window"] = deque(s["window"], maxlen=moving_steps)
        if args.mode == "cold-test":
            end_step = start_step + max(1, int(round(args.test_ps / DT_PS)))
            off_step = start_step
        elif args.mode == "switch-test":
            off_step = s["off_step"] if s["off_step"] is not None else start_step + max(1, on_steps) + 1
            s["off_step"] = off_step
            end_step = off_step + max(1, int(round(args.switch_cool_ps / DT_PS))) - 1
        elif args.mode == "scheduled":
            if args.source_on_ps is None or args.source_on_ps <= 0:
                raise ValueError("scheduled mode requires positive --source-on-ps")
            off_step = s["off_step"] if s["off_step"] is not None else start_step + max(1, on_steps) + 1
            s["off_step"] = off_step
            end_step = off_step + int(round(args.cool_ps / DT_PS)) - 1
        else:
            off_step = s["off_step"]
            if s["source_hit"]:
                end_step = off_step + int(round(args.cool_ps / DT_PS)) - 1
            else:
                end_step = s["heat_start_step"] + int(round((args.max_heat_ps + args.cool_ps) / DT_PS))
        target_cool_end_step = None
        if args.mode == "target" and source_hit:
            target_cool_end_step = off_step + int(round(args.cool_ps / DT_PS)) - 1

        metrics_file = args.outdir / "metrics.csv"
        columns = ["step", "time_ps", "phase", "Ag_T_newton_mean_K", "Ag_T_source_weighted_K",
                   "Ag_T_source_1ps_mean_K", "Ag_T_source_1ps_mean_valid", "Ti3SiC2_T_local_K", "Te_mean_K", "Te_max_K",
                   "Ag_melt_fraction_est", "Ag_mean_migration_A", "Ag_rms_migration_A", "Ag_max_migration_A",
                   "spatter_atom_count_screen", "skeleton_retained_fraction", "skeleton_max_displacement_A",
                   "source_input_total_eV", "sink_langevin_total_eV", "sink_langevin_tally_raw_eV",
                   "system_energy_balance_residual_eV",
                   "mobile_Ag_Fmax_eV_A", "LAMMPS_etotal_eV", "electron_energy_eV", "Ag_melt_fraction_note"]
        output_steps = max(1, int(round(args.output_ps / DT_PS)))
        checkpoint_steps = max(1, int(round(args.checkpoint_ps / DT_PS)))
        previous_checkpoint = start_step
        started = time.monotonic()
        source_hit = bool(s["source_hit"])
        final_residual = 0.0
        with metrics_file.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=columns)
            writer.writeheader()
            for step in range(start_step + 1, end_step + 1):
                if args.mode == "cold-test":
                    heat_on, phase = False, "no_source_sink_on"
                elif args.mode == "switch-test":
                    heat_on = step < off_step
                    phase = "test_heating" if heat_on else "test_cooling_sink_on"
                elif args.mode == "scheduled":
                    heat_on = step < off_step
                    phase = "heating_fixed_duration" if heat_on else "cooling_sink_on"
                else:
                    heat_on = not source_hit
                    phase = "heating_source_on" if heat_on else "cooling_sink_on"
                lmp.command("run 1 pre no post no")
                e_md = float(lmp.get_thermo("etotal"))
                from lammps.constants import LMP_STYLE_GLOBAL, LMP_TYPE_SCALAR
                bath_fix = float(lmp.extract_fix("sink_bath", LMP_STYLE_GLOBAL, LMP_TYPE_SCALAR))
                # The fix tally resets at each run command; run 1 makes this the per-step exchange.
                s["bath_raw_total"] += bath_fix
                s["bath_total"] += 0.5 * bath_fix
                velocity = np.array(s["velocity"][s["newton_index"]], copy=True)
                mobile_mask = (s["types"] == 4) & (s["initial_xyz"][:, 2] >= LAYER_FIXED_Z_HI_A)
                fmax = float(np.linalg.norm(s["force"][mobile_mask], axis=1).max(initial=0.0))
                s["force_max"] = max(s["force_max"], fmax)
                if not np.isfinite(fmax) or fmax > args.force_stop_eV_A:
                    raise RuntimeError(f"Force safety stop at step {step}: Fmax={fmax:.6g} eV/A")
                from ag_ttm_reference import lattice_temperature_by_cell, rescale_lattice_kinetic
                tl = lattice_temperature_by_cell(velocity, s["masses"], s["mapping"], smoothing_radius_cells=1)
                increment = s["grid"].advance(DT_PS, tl, heat_on=heat_on, coupling_on=True)
                vnew, applied = rescale_lattice_kinetic(velocity, s["masses"], s["mapping"], increment.lattice_energy_per_cell_eV)
                s["velocity"][s["newton_index"]] = vnew
                s["source_total"] += increment.source_to_electron_eV
                s["transfer_total"] += float(applied.sum())
                s["completed_step"] = step
                if float(s["grid"].temperature_K.max()) > s["grid"].parameters.Tmax:
                    raise RuntimeError("TTM electronic temperature exceeded the parameter table")
                after = lattice_temperature_by_cell(vnew, s["masses"], s["mapping"], smoothing_radius_cells=1)
                source_t = float(np.average(after.ravel()[s["hot"]], weights=s["hot_weights"]))
                if args.mode == "target" and not source_hit:
                    s["window"].append(source_t)
                    if len(s["window"]) == moving_steps and float(np.mean(s["window"])) >= args.target_K:
                        off_step = step + 1
                        source_hit = True
                        s["off_step"] = off_step
                        s["source_hit"] = True
                        phase = "heating_target_reached"
                        write_json(args.outdir / "target_reached.json", {
                            "step": step, "source_off_step": off_step,
                            "time_ps": (step - s["origin_step"]) * DT_PS,
                            "source_off_time_ps": (off_step - s["origin_step"]) * DT_PS,
                            "moving_average_ps": args.moving_average_ps,
                            "moving_average_T_K": float(np.mean(s["window"])),
                            "instantaneous_T_K": source_t,
                        })
                        checkpoint(lmp, s, args.outdir, args.case, source_scale, bath_fix, "target_reached_source_off_next_step")
                        previous_checkpoint = step
                        end_step = off_step + int(round(args.cool_ps / DT_PS)) - 1
                        target_cool_end_step = end_step
                md_post = e_md + float(applied.sum())
                bath_total = s["bath_total"]
                residual = md_post + float(s["grid"].electron_energy_eV.sum()) - (s["md_initial"] + s["electron_initial"]) - s["source_total"] + bath_total
                final_residual = residual
                if step % output_steps == 0 or step == end_step or (source_hit and step == off_step - 1):
                    row = snapshot_metrics(s, phase, lmp, bath_fix, residual)
                    row["LAMMPS_etotal_eV"] = md_post
                    row["Ag_T_source_1ps_mean_K"] = float(np.mean(s["window"])) if s["window"] else source_t
                    elapsed_ps = (step - s["origin_step"]) * DT_PS
                    writer.writerow({"step": step, "time_ps": f"{elapsed_ps:.6f}", **row})
                    stream.flush()
                    traj = args.outdir / "trajectory"
                    traj.mkdir(exist_ok=True)
                    dump = traj / f"frame_{elapsed_ps:09.3f}ps_step{step:09d}.dump.gz"
                    lmp.command(f"write_dump all custom/gz {dump} id type x y z vx vy vz modify sort id")
                if step % checkpoint_steps == 0 and step != previous_checkpoint:
                    checkpoint(lmp, s, args.outdir, args.case, source_scale, bath_fix, phase)
                    previous_checkpoint = step
                if args.mode == "target" and not source_hit and step >= s["heat_start_step"] + int(round(args.max_heat_ps / DT_PS)):
                    raise RuntimeError(f"1600 K 1 ps moving-average target not reached within {args.max_heat_ps} ps")
                if args.mode == "target" and target_cool_end_step is not None and step >= target_cool_end_step:
                    break
        from lammps.constants import LMP_STYLE_GLOBAL, LMP_TYPE_SCALAR
        final_bath_fix = float(lmp.extract_fix("sink_bath", LMP_STYLE_GLOBAL, LMP_TYPE_SCALAR))
        final_path = args.outdir / "checkpoints" / f"step_{s['completed_step']:09d}"
        final_checkpoint = final_path if final_path.exists() else checkpoint(lmp, s, args.outdir, args.case, source_scale, final_bath_fix, "completed")
        result = {
            "case": args.case, "mode": args.mode, "status": "COMPLETED",
            "start_step": start_step, "final_step": s["completed_step"],
            "time_origin_step": s["origin_step"],
            "final_time_ps": (s["completed_step"] - s["origin_step"]) * DT_PS,
            "target_reached": source_hit,
            "source_off_step": s["off_step"] if args.mode != "cold-test" else None,
            "source_off_time_ps": None if args.mode == "cold-test" else (s["off_step"] - s["origin_step"]) * DT_PS,
            "source_input_total_eV": s["source_total"],
            "sink_langevin_total_eV": s["bath_total"],
            "sink_langevin_tally_raw_eV": s["bath_raw_total"],
            "electron_to_lattice_total_eV": s["transfer_total"],
            "final_energy_balance_residual_eV": final_residual,
            "max_mobile_Ag_force_eV_A": s["force_max"],
            "runtime_s": time.monotonic() - started,
            "metrics_csv": str(metrics_file), "trajectory_dir": str(args.outdir / "trajectory"),
            "final_checkpoint": str(final_checkpoint),
            "source_parameters": {"I0_eV_ps_A2": 5.0 * source_scale, "radius_A": 30.0, "skin_depth_A": 20.0, "material_z_top_A": MATERIAL_Z_HI_A},
            "sink_parameters": {"temperature_K": 300.0, "damping_ps": 1.0, "layer_z_A": [LAYER_FIXED_Z_HI_A, LAYER_SINK_Z_HI_A]},
            "limits": ["Rigid Ti/Si/C skeleton has no lattice degrees of freedom; its local temperature is undefined.",
                       "TTM uses the released Ag-only Python reference solver and its static initial atom-to-grid map.",
                       "Melt fraction is filled by the companion OVITO PTM postprocessor as baseline-relative disorder."]
        }
        write_json(args.outdir / "run_summary.json", result)
        print(json.dumps(result, indent=2, ensure_ascii=False), flush=True)
    finally:
        if lmp is not None:
            lmp.close()
        if not MPI.Is_finalized():
            MPI.Finalize()


if __name__ == "__main__":
    run(make_parser().parse_args())
