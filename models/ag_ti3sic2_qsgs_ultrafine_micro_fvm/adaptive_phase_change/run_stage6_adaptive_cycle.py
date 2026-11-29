#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""运行材料数据库v2的全程误差控制热循环；结果写入独立Stage 6目录。"""
from __future__ import annotations

import argparse
import json
import os
import resource
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent
PHASE = PROJECT / "phase_change_validation"
SOLVER = PROJECT / "solver_optimization"
for path in (str(PHASE), str(SOLVER), str(PROJECT)):
    if path in sys.path:
        sys.path.remove(path)
    sys.path.insert(0, path)
sys.path.insert(0, "/tmp/solver-opt-deps")

from adaptive_timestep import ErrorTolerances, StepDoublingController
from checkpointing import CheckpointStore
from diagnostics import phase_metrics
from implicit_enthalpy_fvm import BoundarySet
from material_database_v2.fast_materials import FastPankratzMaterials
from phase_change_validation.material_model import CONFIG
from optimized_solver import NumbaEnthalpyFVM
from run_3d_phase_change import load_seed_ag, make_ag_fraction
from source_integration import fixed_qsgs_source_across_grids


class FreezeEventStop(RuntimeError):
    """指定液相率完成事件后正常结束验证循环。"""


def _phase_metrics(sim) -> dict[str, float]:
    """返回RVE最大、Ag加权总体液相率和温度极值。"""
    liquid = np.asarray(sim.materials.liquid_fraction(sim.temperature_K), dtype=float)
    ag_sum = max(float(np.sum(sim.ag_fraction)), 1.0e-30)
    return {
        "ag_max_liquid_fraction": float(np.max(liquid[sim.ag_fraction > 1.0e-12], initial=0.0)),
        "ag_bulk_liquid_fraction": float(np.sum(sim.ag_fraction * liquid) / ag_sum),
        "maximum_temperature_K": float(np.max(sim.temperature_K)),
        "minimum_temperature_K": float(np.min(sim.temperature_K)),
    }


def _energy_balance(sim) -> dict[str, float]:
    stored = float(np.sum(sim.enthalpy_density_J_m3) * sim.volume_m3)
    residual = stored - sim.initial_stored_enthalpy_J - sim.source_energy_J + sim.boundary_energy_out_J
    scale = max(abs(stored), abs(sim.initial_stored_enthalpy_J), abs(sim.source_energy_J),
                abs(sim.boundary_energy_out_J), 1.0e-30)
    return {"energy_residual_J": residual, "normalized_energy_residual": abs(residual) / scale,
            "source_energy_J": float(sim.source_energy_J),
            "boundary_energy_out_J": float(sim.boundary_energy_out_J),
            "stored_enthalpy_J": stored}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, choices=(50, 100), default=50)
    parser.add_argument("--label", default="pankratz_v2_step_doubling")
    parser.add_argument("--wall-limit-s", type=float, default=1800.0)
    parser.add_argument("--max-steps", type=int, default=5000)
    parser.add_argument("--event-time-tolerance-s", type=float, default=1.0e-11)
    parser.add_argument("--stop-at-complete-freeze", action="store_true",
                        help="完整加热后冷却至局部Ag最大液相率≤1e-8即结束，不继续空跑冷却尾段")
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    if not args.label.replace("_", "").replace("-", "").isalnum():
        raise ValueError("label may contain only letters, digits, underscores and hyphens")

    from numba import set_num_threads
    set_num_threads(4)
    n = args.n
    seed = load_seed_ag()
    ag = np.ascontiguousarray(make_ag_fraction("bicontinuous_qsgs_seed1105", n, seed))
    edge_m = float(CONFIG["domain_edge_m"]["ultrafine_500nm"])
    spacing = edge_m / n
    pulse = CONFIG["numerical_heating_test"]
    source, source_metrics = fixed_qsgs_source_across_grids(
        seed, edge_m, n, float(pulse["source_rate_W_m3_at_10um"]),
        float(pulse["source_region_radius_fraction_of_edge"]) * edge_m)
    options = dict(nonlinear_relative_tolerance=1.0e-8, linear_relative_tolerance=1.0e-8,
                   maximum_nonlinear_iterations=48, maximum_linear_iterations=400)
    materials = FastPankratzMaterials(1.0, profile=True)
    sim = NumbaEnthalpyFVM(ag, (spacing,) * 3, materials=materials, **options)
    case_dir = HERE / "results" / "stage6_adaptive" / f"{args.label}_n{n}"
    case_dir.mkdir(parents=True, exist_ok=True)
    case = {"label": args.label, "resolution": n, "seed": 1105, "domain_edge_m": edge_m,
            "Ag_volume_fraction": float(np.mean(ag)), "material_set": "Pankratz_v2",
            "solver": "Numba + EW-safe + FFT, backward-Euler step doubling",
            "error_tolerances": ErrorTolerances().__dict__,
            "source_is_numerical_validation_pulse": True,
            "source_rate_W_m3": float(pulse["source_rate_W_m3_at_10um"]),
            "source_radius_fraction_of_edge": float(pulse["source_region_radius_fraction_of_edge"]),
            "source_integration": source_metrics,
            "heating_duration_s": float(pulse["heat_duration_s_at_10um"]),
            "cooling_duration_s": float(pulse["cool_duration_s_at_10um"]),
            "interface_resistance_m2_K_W": 0.0, "numba_threads": 4,
            "event_time_tolerance_s": args.event_time_tolerance_s,
            "controller_revision": "stage6_step_doubling_v4_split_energy_freeze_event_stop"}
    checkpoint_dir = case_dir / "checkpoint"
    store = CheckpointStore(checkpoint_dir, sim, source, case)
    if args.resume:
        meta = CheckpointStore.restore(checkpoint_dir / "latest_checkpoint.npz", sim, source)
        progress = meta.get("progress", {})
        phase = progress.get("phase", "heating")
        next_dt = float(meta["next_dt_s"])
        history_path = case_dir / "accepted_trials.json"
        history = json.loads(history_path.read_text(encoding="utf-8")) if history_path.exists() else []
    else:
        phase, next_dt, history = "heating", float(pulse["heat_duration_s_at_10um"]) / 20.0, []
        store.save(phase, next_dt, {"initial": True}, [],
                   {"phase": phase, "phase_elapsed_s": 0.0, "accepted_total": 0})

    tolerances = ErrorTolerances()
    controller = StepDoublingController(
        tolerances, maximum_accepted_steps=args.max_steps, maximum_rejections_per_step=30,
        linear_policy="ew_safe", fft_workers=4)
    heat_end = float(pulse["heat_duration_s_at_10um"])
    cool_end = heat_end + float(pulse["cool_duration_s_at_10um"])
    sink = BoundarySet(dirichlet_K={name: 300.0 for name in
                                    ("x_low", "x_high", "y_low", "y_high", "z_low", "z_high")})
    jobs = (("heating", heat_end, source, None), ("cooling", cool_end, 0.0, sink))
    start_wall = time.perf_counter()
    stop_reason = None
    event_records = []
    heat_end_metrics = None
    heat_state_path = case_dir / "heat_end_state.npz"
    # 从热端检查点恢复并继续冷却时，热端回调不会再次触发；从保存场重建
    # 热端诊断，确保自适应与固定步长比较使用同一组量。
    if (args.resume and sim.time_s >= heat_end - max(1.0e-18, heat_end * 1.0e-14)
            and heat_state_path.is_file()):
        with np.load(heat_state_path) as heat_state:
            heat_t = np.asarray(heat_state["temperature_K"])
            heat_liquid = np.asarray(heat_state["liquid_fraction"])
            heat_ag = np.asarray(heat_state["ag_fraction"])
            heat_h = np.asarray(heat_state["enthalpy_density_J_m3"])
        heat_stored_total = float(np.sum(heat_h) * sim.volume_m3)
        heat_stored_change = heat_stored_total - sim.initial_stored_enthalpy_J
        heat_scale = max(abs(heat_stored_change), abs(sim.source_energy_J), 1.0e-30)
        heat_ag_total = max(float(np.sum(heat_ag)), 1.0e-30)
        heat_end_metrics = {
            "ag_max_liquid_fraction": float(np.max(heat_liquid[heat_ag > 1.0e-12], initial=0.0)),
            "ag_bulk_liquid_fraction": float(np.sum(heat_ag * heat_liquid) / heat_ag_total),
            "maximum_temperature_K": float(np.max(heat_t)),
            "minimum_temperature_K": float(np.min(heat_t)),
            "energy_residual_J": heat_stored_change - sim.source_energy_J,
            "normalized_energy_residual": abs(heat_stored_change - sim.source_energy_J) / heat_scale,
            "source_energy_J": float(sim.source_energy_J),
            "boundary_energy_out_J": 0.0,
            "stored_enthalpy_J": heat_stored_total,
            "Ag_liquid_volume_m3": float(np.sum(heat_ag * heat_liquid) * sim.volume_m3),
        }
    for phase_name, end_time, phase_source, boundary in jobs:
        if sim.time_s >= end_time - max(1.0e-18, end_time * 1.0e-14):
            continue
        phase_offset = sim.time_s
        if phase_name == "heating" and next_dt <= 0.0:
            next_dt = (end_time - sim.time_s) / 20.0
        # 从加热阶段检查点转入冷却时，应重新给冷却阶段合适的初始估计；
        # 如果检查点已处于冷却阶段，则保留上次接受步长继续恢复。
        cooling_has_started = args.resume and phase == "cooling"
        if phase_name == "cooling" and not cooling_has_started:
            # 保留加热末步的误差控制尺度；直接从2 μs冷却尾段的1/20开始
            # 会给出100 ns试步，远大于刚穿越相变区的时间尺度。
            next_dt = (float(history[-1]["next_dt_s"]) if history
                       else (end_time - sim.time_s) / 20.0)

        def current_liquid() -> tuple[float, float]:
            liquid = np.asarray(sim.materials.liquid_fraction(sim.temperature_K), dtype=float)
            ag_total = max(float(np.sum(sim.ag_fraction)), 1.0e-30)
            max_local = float(np.max(liquid[sim.ag_fraction > 1.0e-12], initial=0.0))
            bulk = float(np.sum(sim.ag_fraction * liquid) / ag_total)
            return max_local, bulk

        if phase_name == "heating":
            event_functions = {
                "first_melt_f1e-8": lambda state: current_liquid()[0] - 1.0e-8,
                "local_liquid_f0p5": lambda state: current_liquid()[0] - 0.5,
            }
        else:
            event_functions = {
                "bulk_liquid_below_1e-4": lambda state: current_liquid()[1] - 1.0e-4,
                "bulk_liquid_below_1e-6": lambda state: current_liquid()[1] - 1.0e-6,
                "bulk_liquid_below_1e-8": lambda state: current_liquid()[1] - 1.0e-8,
                "local_max_liquid_below_1e-8": lambda state: current_liquid()[0] - 1.0e-8,
            }

        def on_accept(record, _state):
            nonlocal heat_end_metrics
            record["phase"] = phase_name
            record["phase_elapsed_s"] = sim.time_s - phase_offset
            record["maxrss_mib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
            history.append({k: v for k, v in record.items() if k != "accepted_half_steps"})
            event_records.extend({"phase": phase_name, "time_s": sim.time_s, "event": name,
                                  **details, "bracket_width_s": record["event_bracket_width_s"]}
                                 for name, details in record["events_detected"].items())
            (case_dir / "accepted_trials.json").write_text(
                json.dumps(history, indent=2, allow_nan=False), encoding="utf-8")
            (case_dir / "events.json").write_text(
                json.dumps(event_records, indent=2, allow_nan=False), encoding="utf-8")
            progress = {"phase": phase_name, "phase_elapsed_s": sim.time_s - phase_offset,
                        "accepted_total": len(history)}
            store.append_log(record, [])
            store.save(phase_name, record["next_dt_s"], record, [], progress)
            at_heat_end = (phase_name == "heating" and
                sim.time_s >= heat_end - max(1.0e-18, heat_end * 1.0e-14))
            if at_heat_end:
                liquid = np.asarray(sim.materials.liquid_fraction(sim.temperature_K), dtype=float)
                heat_end_metrics = {**_phase_metrics(sim), **_energy_balance(sim),
                    "Ag_liquid_volume_m3": float(np.sum(sim.ag_fraction * liquid) * sim.volume_m3)}
                np.savez_compressed(case_dir / "heat_end_state.npz",
                    temperature_K=sim.temperature_K, liquid_fraction=liquid,
                    ag_fraction=sim.ag_fraction, enthalpy_density_J_m3=sim.enthalpy_density_J_m3,
                    spacing_m=np.asarray((spacing,) * 3), time_s=sim.time_s)
            if (args.stop_at_complete_freeze and phase_name == "cooling"
                    and "local_max_liquid_below_1e-8" in record["events_detected"]):
                raise FreezeEventStop("cooling stopped at bracketed local-complete-freeze event")
            if time.perf_counter() - start_wall >= args.wall_limit_s:
                raise TimeoutError("Stage 6 adaptive cycle reached its wall limit after checkpoint")

        try:
            controller.integrate(
                sim, end_time - sim.time_s, next_dt, phase_source, boundary,
                event_times_s=(end_time,), callback=on_accept,
                event_functions=event_functions,
                event_time_tolerance_s=args.event_time_tolerance_s)
            if history:
                next_dt = float(history[-1]["next_dt_s"])
        except FreezeEventStop as exc:
            stop_reason = str(exc)
            break
        except (TimeoutError, RuntimeError) as exc:
            stop_reason = str(exc)
            break

    endpoint = _phase_metrics(sim)
    complete_to_requested_cool_end = sim.time_s >= cool_end - max(1.0e-18, cool_end * 1.0e-14)
    complete_freeze = (sim.time_s >= heat_end - 1.0e-18 and
                       endpoint["ag_max_liquid_fraction"] <= 1.0e-8 and
                       args.stop_at_complete_freeze)
    complete = complete_to_requested_cool_end or complete_freeze
    summary = {
        "status": "COMPLETE" if complete else "PARTIAL",
        "completion_definition": "requested full cooling duration" if complete_to_requested_cool_end else (
            "first bracketed event with local maximum Ag liquid fraction <= 1e-8" if complete_freeze else "incomplete"),
        "physical_time_s": sim.time_s,
        "simulated_cooling_duration_s": max(0.0, sim.time_s - heat_end),
        "accepted_macro_trials": len(history),
        "accepted_half_steps": 2 * len(history),
        "rejected_trials_before_accept": int(sum(x.get("rejected_trials_before_accept", 0) for x in history)),
        "total_trial_work_seconds": float(sum(x.get("trial_wall_seconds", 0.0) for x in history)),
        "wall_seconds": time.perf_counter() - start_wall,
        "peak_rss_mib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0,
        "endpoint_phase_metrics": endpoint,
        "energy_balance": _energy_balance(sim),
        "heat_end_metrics": heat_end_metrics,
        "events": event_records,
        "configuration": case,
        "source_interpretation": "numerical localized volumetric pulse; not an arc history",
        "stop_reason": stop_reason,
    }
    (case_dir / "run_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")
    np.savez_compressed(case_dir / "final_state.npz", temperature_K=sim.temperature_K,
                        liquid_fraction=sim.materials.liquid_fraction(sim.temperature_K),
                        ag_fraction=sim.ag_fraction, spacing_m=np.asarray((spacing,) * 3),
                        time_s=sim.time_s, enthalpy_density_J_m3=sim.enthalpy_density_J_m3)
    print(json.dumps(summary, indent=2, ensure_ascii=False, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
