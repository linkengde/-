#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""150³ 保守热源限时加热探针；达到明确局部 Ag 熔化阈值后停止。"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import resource
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent
PHASE = PROJECT / "phase_change_validation"
SOLVER = PROJECT / "solver_optimization"
sys.path[:0] = [str(HERE), str(SOLVER), str(PHASE), str(PROJECT), "/tmp/solver-opt-deps"]

from material_database_v2.fast_materials import FastPankratzMaterials  # noqa: E402
from material_model import CONFIG  # noqa: E402
from optimized_solver import NumbaEnthalpyFVM  # noqa: E402
from profiled_advance import advance_profiled  # noqa: E402
from run_3d_phase_change import load_seed_ag, make_ag_fraction  # noqa: E402
from source_integration import fixed_qsgs_source_across_grids  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dt-s", type=float, default=5.0e-11)
    parser.add_argument("--melt-threshold", type=float, default=0.5,
                        help="stop when the maximum Ag liquid fraction reaches this value")
    parser.add_argument("--max-steps", type=int, default=100)
    parser.add_argument("--wall-limit-s", type=float, default=3600.0)
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    if args.dt_s <= 0 or not 0 < args.melt_threshold <= 1:
        parser.error("dt-s must be positive and melt-threshold must be in (0, 1]")

    from numba import set_num_threads
    set_num_threads(4)
    n = 150
    pulse = CONFIG["numerical_heating_test"]
    edge = float(CONFIG["domain_edge_m"]["ultrafine_500nm"])
    dx = edge / n
    seed = load_seed_ag()
    ag = np.ascontiguousarray(make_ag_fraction("bicontinuous_qsgs_seed1105", n, seed))
    geometry_sha256 = hashlib.sha256(memoryview(ag).cast("B")).hexdigest()
    source, source_metrics = fixed_qsgs_source_across_grids(
        seed, edge, n, float(pulse["source_rate_W_m3_at_10um"]),
        float(pulse["source_region_radius_fraction_of_edge"]) * edge)
    heat_end = float(pulse["heat_duration_s_at_10um"])
    materials = FastPankratzMaterials(1.0, profile=True)
    sim = NumbaEnthalpyFVM(
        ag, (dx,) * 3, materials=materials, initial_temperature_K=300.0,
        nonlinear_relative_tolerance=1.0e-8, linear_relative_tolerance=1.0e-8,
        maximum_nonlinear_iterations=48, maximum_linear_iterations=400)

    out = HERE / "results" / "stage6_150_melt_probe"
    out.mkdir(parents=True, exist_ok=True)
    state_path = out / "checkpoint_temperature.npz"
    records_path = out / "accepted_steps.csv"
    meta_path = out / "checkpoint_meta.json"
    summary_path = out / "summary.json"
    config = {"resolution": n, "seed": 1105, "geometry_sha256": geometry_sha256,
              "domain_edge_m": edge, "spacing_m": dx, "Ag_volume_fraction": float(ag.mean()),
              "materials": "Pankratz_v2", "source": source_metrics,
              "source_definition": "fixed 4e18 W/m3 in a 0.8 um sphere intersected with Ag; conservative volume remap from fixed 150^3 reference; no renormalization",
              "nominal_heating_dt_s": args.dt_s, "heating_duration_s": heat_end,
              "local_melt_stop_threshold": args.melt_threshold,
              "initial_temperature_K": 300.0, "interface_resistance_m2_K_W": 0.0,
              "solver": "Numba + EW-safe + FFT; implicit enthalpy; four threads"}
    records = []
    previous_wall = 0.0
    next_dt = args.dt_s
    restore_energy_residual_relative = None
    if args.resume:
        if not all(p.exists() for p in (state_path, records_path, meta_path)):
            raise FileNotFoundError("resume requires checkpoint, accepted_steps.csv and checkpoint_meta.json")
        meta = json.loads(meta_path.read_text(encoding="utf-8"))
        if meta.get("configuration", {}).get("geometry_sha256") != geometry_sha256:
            raise ValueError("checkpoint geometry does not match the regenerated seed-1105 geometry")
        with np.load(state_path) as state:
            sim.temperature_K[...] = state["temperature_K"]
            sim.enthalpy_density_J_m3[...] = state["enthalpy_density_J_m3"]
            sim.time_s = float(state["time_s"])
            sim.initial_stored_enthalpy_J = float(state["initial_stored_enthalpy_J"])
        sim.source_energy_J = float(meta["source_energy_J"])
        sim.boundary_energy_out_J = float(meta.get("boundary_energy_out_J", 0.0))
        records = list(csv.DictReader(records_path.open(newline="", encoding="utf-8")))
        sim.step_count = len(records)
        previous_wall = float(meta.get("wall_seconds", 0.0))
        next_dt = float(meta.get("next_dt_s", min(args.dt_s,
                         float(records[-1]["dt_s"]) * 1.5 if records else args.dt_s)))
        restored = float(np.sum(sim.enthalpy_density_J_m3) * sim.volume_m3
                         - sim.initial_stored_enthalpy_J
                         - sim.source_energy_J + sim.boundary_energy_out_J)
        restored_scale = max(abs(sim.source_energy_J), abs(sim.boundary_energy_out_J), 1.0e-30)
        restore_energy_residual_relative = abs(restored) / restored_scale
        if restore_energy_residual_relative > 1.0e-7:
            raise ValueError("restored enthalpy checkpoint fails the cumulative energy audit")

    started = time.perf_counter()
    cpu_started = time.process_time()
    status = "PARTIAL"
    stop_reason = "step_or_wall_limit"
    columns = ["time_s", "dt_s", "retry_count", "maximum_temperature_K",
               "Ag_max_liquid_fraction", "Ag_bulk_liquid_fraction", "Ag_liquid_volume_m3",
               "source_energy_J", "normalized_energy_residual", "nonlinear_iterations",
               "pcg_iterations", "step_wall_seconds", "peak_rss_MiB"]
    while len(records) < args.max_steps and sim.time_s < heat_end - 1.0e-18:
        if time.perf_counter() - started >= args.wall_limit_s:
            stop_reason = "wall_limit"
            break
        trial_dt = min(next_dt, heat_end - sim.time_s)
        failures = 0
        while True:
            try:
                solver_row, _ = advance_profiled(
                    sim, trial_dt, source, None, "ew_safe", fft_workers=4,
                    preconditioner_method="fft")
                break
            except RuntimeError:
                failures += 1
                trial_dt *= 0.5
                if failures > 20 or trial_dt < args.dt_s / 4096.0:
                    raise

        liquid = np.asarray(materials.liquid_fraction(sim.temperature_K))
        ag_sum = max(float(np.sum(ag)), 1.0e-30)
        max_lf = float(np.max(liquid[ag > 1.0e-12], initial=0.0))
        bulk_lf = float(np.sum(ag * liquid) / ag_sum)
        stored = float(np.sum(sim.enthalpy_density_J_m3) * sim.volume_m3
                       - sim.initial_stored_enthalpy_J)
        energy_scale = max(abs(stored), abs(sim.source_energy_J), 1.0e-30)
        row = {"time_s": float(sim.time_s), "dt_s": float(trial_dt),
               "retry_count": failures, "maximum_temperature_K": float(np.max(sim.temperature_K)),
               "Ag_max_liquid_fraction": max_lf, "Ag_bulk_liquid_fraction": bulk_lf,
               "Ag_liquid_volume_m3": float(np.sum(ag * liquid) * dx**3),
               "source_energy_J": float(sim.source_energy_J),
               "normalized_energy_residual": abs(stored - sim.source_energy_J) / energy_scale,
               "nonlinear_iterations": int(solver_row["nonlinear_iterations"]),
               "pcg_iterations": int(solver_row["pcg_iterations_total"]),
               "step_wall_seconds": float(solver_row["step_wall_seconds"]),
               "peak_rss_MiB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0}
        records.append(row)
        next_dt = min(args.dt_s, trial_dt * 1.5)
        with records_path.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=columns, lineterminator="\n")
            writer.writeheader(); writer.writerows(records)
        with (out / "checkpoint_temperature.tmp.npz").open("wb") as stream:
            np.savez_compressed(stream, temperature_K=sim.temperature_K,
                                enthalpy_density_J_m3=sim.enthalpy_density_J_m3,
                                initial_stored_enthalpy_J=np.asarray(sim.initial_stored_enthalpy_J),
                                time_s=np.asarray(sim.time_s))
        (out / "checkpoint_temperature.tmp.npz").replace(state_path)
        meta = {"status": "PARTIAL", "configuration": config, "time_s": sim.time_s,
                "source_energy_J": sim.source_energy_J,
                "boundary_energy_out_J": sim.boundary_energy_out_J,
                "initial_stored_enthalpy_J": sim.initial_stored_enthalpy_J,
                "wall_seconds": previous_wall + time.perf_counter() - started,
                "accepted_steps": len(records), "next_dt_s": next_dt}
        meta_path.write_text(json.dumps(meta, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        if max_lf >= args.melt_threshold:
            status = "CLEAR_LOCAL_MELT_REACHED"
            stop_reason = "maximum_Ag_liquid_fraction_threshold"
            break
    else:
        if sim.time_s >= heat_end - max(1.0e-18, heat_end * 1.0e-14):
            status = "HEATING_PULSE_COMPLETE_THRESHOLD_NOT_REACHED"
            stop_reason = "heating_duration_complete"

    final_liquid = np.asarray(materials.liquid_fraction(sim.temperature_K))
    source_geom_W = float(np.sum(source) * dx**3)
    stored = float(np.sum(sim.enthalpy_density_J_m3) * sim.volume_m3
                   - sim.initial_stored_enthalpy_J)
    first_melt_time = next((x["time_s"] for x in records
                            if float(x["Ag_max_liquid_fraction"]) > 0.0), None)
    summary = {"status": status, "stop_reason": stop_reason, "configuration": config,
               "physical_time_s": float(sim.time_s), "accepted_steps": len(records),
               "first_melt_time_s": None if first_melt_time is None else float(first_melt_time),
               "maximum_temperature_K": float(np.max(sim.temperature_K)),
               "Ag_max_liquid_fraction": float(np.max(final_liquid[ag > 1.0e-12], initial=0.0)),
               "Ag_bulk_liquid_fraction": float(np.sum(ag * final_liquid) / max(float(np.sum(ag)), 1e-30)),
               "Ag_liquid_volume_m3": float(np.sum(ag * final_liquid) * dx**3),
               "source_integral_W": source_geom_W, "source_energy_J": float(sim.source_energy_J),
               "normalized_energy_residual": abs(stored - sim.source_energy_J) /
                    max(abs(stored), abs(sim.source_energy_J), 1.0e-30),
               "checkpoint_restore_energy_residual_relative": restore_energy_residual_relative,
               "wall_seconds": previous_wall + time.perf_counter() - started,
               "segment_wall_seconds": time.perf_counter() - started,
               "cpu_seconds": time.process_time() - cpu_started,
               "peak_RSS_MiB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0,
               "cumulative_nonlinear_iterations": sum(int(x["nonlinear_iterations"]) for x in records),
               "cumulative_pcg_iterations": sum(int(x["pcg_iterations"]) for x in records),
               "full_cycle_started": False}
    summary_path.write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    meta_path.write_text(json.dumps({"status": status, "configuration": config,
                    "time_s": sim.time_s, "source_energy_J": sim.source_energy_J,
                    "boundary_energy_out_J": sim.boundary_energy_out_J,
                    "initial_stored_enthalpy_J": sim.initial_stored_enthalpy_J,
                    "wall_seconds": summary["wall_seconds"], "accepted_steps": len(records),
                    "next_dt_s": next_dt},
                    ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
