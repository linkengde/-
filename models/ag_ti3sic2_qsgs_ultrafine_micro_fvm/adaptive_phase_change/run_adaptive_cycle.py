#!/usr/bin/env python3
"""Bounded adaptive 50^3 QGS heat/cool trial using the numerical pulse only."""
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
sys.path.insert(0, "/tmp/solver-opt-deps")
for p in (str(HERE), str(PHASE), str(SOLVER)):
    if p not in sys.path:
        sys.path.insert(0, p)

from adaptive_timestep import ErrorTolerances, StepDoublingController
from checkpointing import CheckpointStore
from diagnostics import phase_metrics
from implicit_enthalpy_fvm import BoundarySet
from material_model import CONFIG
from optimized_solver import FastCandidateMaterials, NumbaEnthalpyFVM
from run_3d_phase_change import load_seed_ag, make_ag_fraction, source_field

OUT = HERE / "results"
OUT.mkdir(exist_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, choices=(50, 100), default=50)
    parser.add_argument("--wall-limit-s", type=float, default=1800.0)
    parser.add_argument("--max-steps", type=int, default=2000)
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    from numba import set_num_threads
    set_num_threads(4)
    n = args.n
    seed = load_seed_ag()
    ag = np.ascontiguousarray(make_ag_fraction("bicontinuous_qsgs_seed1105", n, seed))
    edge_m = float(CONFIG["domain_edge_m"]["ultrafine_500nm"])
    dx = edge_m / n
    pulse = CONFIG["numerical_heating_test"]
    source = np.ascontiguousarray(source_field(
        ag, dx, float(pulse["source_rate_W_m3_at_10um"]),
        float(pulse["source_region_radius_fraction_of_edge"])))
    options = dict(nonlinear_relative_tolerance=1e-8, linear_relative_tolerance=1e-8,
                   maximum_nonlinear_iterations=48, maximum_linear_iterations=400)
    materials = FastCandidateMaterials(profile=True)
    sim = NumbaEnthalpyFVM(ag, (dx, dx, dx), materials=materials, **options)
    config = {"case": "bicontinuous_qsgs_seed1105", "resolution": n,
              "domain_edge_m": edge_m, "dt_method": "backward_euler_step_doubling",
              "error_tolerances": ErrorTolerances().__dict__, "source": "Stage4 numerical pulse; not an arc",
              "heat_duration_s": pulse["heat_duration_s_at_10um"],
              "cool_duration_s": pulse["cool_duration_s_at_10um"],
              "solver": "Numba + EW-safe, FFT preconditioner", "numba_threads": 4}
    checkpoint = OUT / f"adaptive_qgs_n{n}"
    store = CheckpointStore(checkpoint, sim, source, config)
    if args.resume:
        resumed = True
        meta = CheckpointStore.restore(checkpoint / "latest_checkpoint.npz", sim, source)
        progress = meta.get("progress", {})
        phase = progress.get("phase", "heating")
        phase_elapsed = float(progress.get("phase_elapsed_s", 0.0))
        next_dt = float(meta["next_dt_s"])
        history = json.loads((checkpoint / "accepted_trials.json").read_text()) if (checkpoint / "accepted_trials.json").exists() else []
    else:
        resumed = False
        phase, phase_elapsed = "heating", 0.0
        next_dt = float(pulse["heat_duration_s_at_10um"]) / 10.0
        history = []
        store.save(phase, next_dt, {"initial": True}, [], {"phase": phase, "phase_elapsed_s": 0.0,
                                                                  "accepted_total": 0})
    controller = StepDoublingController(
        ErrorTolerances(), maximum_accepted_steps=args.max_steps,
        maximum_rejections_per_step=24, linear_policy="ew_safe", fft_workers=4)
    sink = BoundarySet(dirichlet_K={"x_low": 300.0, "x_high": 300.0,
                                   "y_low": 300.0, "y_high": 300.0,
                                   "z_low": 300.0, "z_high": 300.0})
    heat_end = float(pulse["heat_duration_s_at_10um"])
    cool_end = heat_end + float(pulse["cool_duration_s_at_10um"])
    t_start = time.perf_counter()
    phase_jobs = [("heating", heat_end, source, None), ("cooling", cool_end, 0.0, sink)]
    heated_endpoint_metrics = None
    stop_reason = None
    for phase_name, absolute_end, phase_source, boundary in phase_jobs:
        if sim.time_s >= absolute_end - 1.0e-18:
            continue
        phase_duration = absolute_end - sim.time_s
        if phase_name == "cooling" and not resumed:
            next_dt = phase_duration / 20.0
        phase_offset = sim.time_s
        phase_records = []

        def on_accept(record, state):
            record["phase"] = phase_name
            record["phase_elapsed_s"] = state.time_s - phase_offset
            record["maxrss_mib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
            phase_records.append(record)
            history.append({k: v for k, v in record.items() if k != "accepted_half_steps"})
            (checkpoint / "accepted_trials.json").write_text(
                json.dumps(history, indent=2, allow_nan=False), encoding="utf-8")
            progress = {"phase": phase_name, "phase_elapsed_s": state.time_s - phase_offset,
                        "accepted_total": len(history)}
            store.append_log(record, [])
            store.save(phase_name, record["next_dt_s"], record, [], progress)
            if time.perf_counter() - t_start >= args.wall_limit_s:
                raise TimeoutError("Stage5 adaptive cycle reached its wall limit after checkpoint")

        try:
            controller.integrate(sim, phase_duration, next_dt, phase_source, boundary,
                                 event_times_s=(absolute_end,), callback=on_accept)
        except (TimeoutError, RuntimeError) as exc:
            stop_reason = str(exc)
            break
        if phase_records:
            next_dt = float(phase_records[-1]["next_dt_s"])
        phase_elapsed = sim.time_s - phase_offset
        if phase_name == "heating" and sim.time_s >= heat_end - 1.0e-18:
            heated_endpoint_metrics = phase_metrics(sim)
    complete = sim.time_s >= cool_end - max(1e-18, cool_end * 1e-14)
    summary = {
        "status": "COMPLETE" if complete else "PARTIAL",
        "resolution": n, "physical_time_s": sim.time_s,
        "heating_duration_s": heat_end,
        "cooling_duration_s": float(pulse["cool_duration_s_at_10um"]),
        "accepted_macro_trials": len(history),
        "accepted_half_steps": 2 * len(history),
        "rejected_trial_count": int(sum(x.get("rejected_trials_before_accept", 0) for x in history)),
        "wall_seconds": time.perf_counter() - t_start,
        "peak_rss_mib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0,
        "endpoint_metrics": phase_metrics(sim),
        "heated_endpoint_metrics": heated_endpoint_metrics,
        "run_configuration": config,
        "source_interpretation": "numerical localized volumetric pulse, not arc heating",
        "cooling_closure": "complete" if complete and phase_metrics(sim)["ag_bulk_liquid_fraction"] <= 1.0e-8 else "not established",
        "stop_reason": stop_reason,
    }
    (checkpoint / "run_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")
    print(json.dumps(summary, indent=2, ensure_ascii=False, allow_nan=False))


if __name__ == "__main__":
    main()
