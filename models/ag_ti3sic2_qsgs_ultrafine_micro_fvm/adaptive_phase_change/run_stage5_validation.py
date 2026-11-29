#!/usr/bin/env python3
"""Bounded numerical checks for Stage 5; no arc or fluid terms are enabled."""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import erf

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent
PHASE = PROJECT / "phase_change_validation"
SOLVER = PROJECT / "solver_optimization"
if "/tmp/solver-opt-deps" not in sys.path:
    sys.path.insert(0, "/tmp/solver-opt-deps")
for p in (str(HERE), str(PHASE), str(SOLVER)):
    if p not in sys.path:
        sys.path.insert(0, p)

from active_set_fvm import IsothermalActiveSetFVM
from adaptive_timestep import ErrorTolerances, StepDoublingController
from implicit_enthalpy_fvm import BoundarySet, ImplicitEnthalpyFVM
from material_model import CandidateMaterials, CONFIG
from optimized_solver import FastCandidateMaterials, NumbaEnthalpyFVM
from run_3d_phase_change import load_seed_ag, make_ag_fraction, source_field

OUT = HERE / "results"
OUT.mkdir(exist_ok=True)


def stefan_lambda(ste: float) -> float:
    def residual(lam):
        return np.sqrt(np.pi) * lam * np.exp(lam * lam) * erf(lam) - ste
    return float(brentq(residual, 1.0e-10, 3.0))


def stefan_front_check(mode: str, materials: CandidateMaterials) -> dict:
    """One-phase semi-infinite Stefan front, bounded by a finite 128-cell line."""
    n = 128
    dx = 1.0e-6
    t_end = 1.0e-5
    dt = 2.0e-7
    tm = materials.Tm_K
    q = IsothermalActiveSetFVM(np.ones(n), (dx,), materials=materials,
                               initial_temperature_K=(tm - 1.0e-6 if mode == "melt" else tm),
                               nonlinear_relative_tolerance=2.0e-9,
                               linear_relative_tolerance=1.0e-10,
                               maximum_nonlinear_iterations=24,
                               maximum_linear_iterations=100)
    if mode == "melt":
        boundary_temperature = tm + 50.0
        cp = materials.ag_cp_liquid_J_kg_K
        k = materials.ag_k_liquid_W_m_K
        distance = boundary_temperature - tm
    else:
        boundary_temperature = 300.0
        cp = float(np.interp(tm, materials.ag_T_K, materials.ag_cp_solid_J_kg_K))
        k = float(np.interp(tm, materials.ag_T_K, materials.ag_k))
        distance = tm - boundary_temperature
    ste = cp * distance / materials.Lf_J_kg
    lam = stefan_lambda(ste)
    alpha = k / (materials.rho_ag_solid_kg_m3 * cp)
    bc = BoundarySet(dirichlet_K={"x_low": boundary_temperature})
    started = time.perf_counter()
    nominal_dt = dt
    dt_min = nominal_dt / 4096.0
    count = 0
    rejected = 0
    dt_min_seen = nominal_dt
    while q.time_s < t_end - 1.0e-18:
        if count + rejected >= 2000:
            raise RuntimeError("Stefan check reached its hard trial cap")
        trial = min(dt, t_end - q.time_s)
        try:
            q.advance(trial, boundary=bc)
            count += 1
            dt_min_seen = min(dt_min_seen, trial)
            dt = min(nominal_dt, trial * 1.4)
        except RuntimeError:
            rejected += 1
            dt = 0.5 * trial
            if dt < dt_min:
                raise
    liquid = q.liquid_fraction_field()
    exact = 2.0 * lam * np.sqrt(alpha * t_end)
    if mode == "melt":
        melted = np.flatnonzero(liquid >= 0.5)
        measured = float((melted[-1] + 0.5) * dx) if melted.size else 0.0
    else:
        liquid_cells = np.flatnonzero(liquid >= 0.5)
        measured = float(liquid_cells[0] * dx) if liquid_cells.size else n * dx
    rel_error = abs(measured - exact) / max(exact, 1e-30)
    residual = q.enthalpy_density_J_m3.sum() * q.volume_m3 - q.initial_stored_enthalpy_J
    residual -= q.source_energy_J - q.boundary_energy_out_J
    return {
        "mode": mode, "grid_cells": n, "dx_m": dx, "duration_s": t_end,
        "steps": count, "rejected_steps": rejected, "minimum_accepted_dt_s": dt_min_seen,
        "Stefan_number": ste, "lambda": lam,
        "analytic_front_m": exact, "measured_front_m": measured,
        "relative_front_error": rel_error,
        "max_temperature_K": float(q.temperature_K.max()),
        "liquid_fraction_range": [float(liquid.min()), float(liquid.max())],
        "energy_residual_J": float(residual),
        "wall_seconds": time.perf_counter() - started,
    }


def qgs_small_comparison(n: int = 50) -> dict:
    """Compare one bounded source step and adaptive trial on the existing QGS geometry."""
    from numba import set_num_threads
    set_num_threads(1)
    seed = load_seed_ag()
    ag = np.ascontiguousarray(make_ag_fraction("bicontinuous_qsgs_seed1105", n, seed))
    edge = float(CONFIG["domain_edge_m"]["ultrafine_500nm"])
    dx = edge / n
    pulse = CONFIG["numerical_heating_test"]
    src = np.ascontiguousarray(source_field(
        ag, dx, float(pulse["source_rate_W_m3_at_10um"]),
        float(pulse["source_region_radius_fraction_of_edge"])))
    options = dict(nonlinear_relative_tolerance=1e-8, linear_relative_tolerance=1e-8,
                   maximum_nonlinear_iterations=48, maximum_linear_iterations=400)
    baseline = ImplicitEnthalpyFVM(ag, (dx, dx, dx), materials=CandidateMaterials(), **options)
    active = IsothermalActiveSetFVM(ag, (dx, dx, dx), materials=CandidateMaterials(), **options)
    optimized_material = FastCandidateMaterials(profile=True)
    optimized = NumbaEnthalpyFVM(ag, (dx, dx, dx), materials=optimized_material, **options)
    # Fixed interval is intentionally pre-melt and tests a common QGS heat update.
    dt = 1.0e-10
    start = time.perf_counter()
    rb = baseline.advance(dt, src)
    ra = active.advance(dt, src)
    rn = optimized.advance(dt, src)
    fixed_wall = time.perf_counter() - start
    diff = {
        "active_set_vs_regularized_max_abs_T_K": float(np.max(np.abs(active.temperature_K - baseline.temperature_K))),
        "numba_vs_regularized_max_abs_T_K": float(np.max(np.abs(optimized.temperature_K - baseline.temperature_K))),
        "active_set_max_liquid_fraction": float(np.max(active.liquid_fraction_field())),
        "regularized_max_liquid_fraction": float(np.max(baseline.materials.liquid_fraction(baseline.temperature_K))),
        "QGS_Ag_volume_fraction": float(np.mean(ag)),
        "max_temperature_K": float(active.temperature_K.max()),
        "energy_residual_active_set_J": float(ra["energy_residual_J"]),
        "energy_residual_regularized_J": float(rb["energy_residual_J"]),
        "energy_residual_numba_J": float(rn["energy_residual_J"]),
        "wall_seconds_for_three_solvers": fixed_wall,
    }
    controller = StepDoublingController(
        ErrorTolerances(temperature_atol_K=0.2, temperature_rtol=5e-4),
        maximum_accepted_steps=8, linear_policy="ew_safe")
    adaptive = NumbaEnthalpyFVM(ag, (dx, dx, dx), materials=FastCandidateMaterials(profile=True), **options)
    start = time.perf_counter()
    trial_dt = 2.5e-11
    trial_history = []
    trial = None
    for _ in range(10):
        trial = controller.trial(adaptive, trial_dt, src)
        trial_history.append({"dt_s": trial_dt, "accepted": trial["accepted"],
                              "error_norm": trial["comparison"]["error_norm"]})
        if trial["accepted"]:
            break
        trial_dt = min(trial["next_dt_s"], trial_dt * 0.5)
    diff["adaptive_trial"] = {
        "accepted": trial["accepted"], "dt_s": trial["trial_dt_s"],
        "error_norm": trial["comparison"]["error_norm"],
        "error_components": trial["comparison"]["error_components"],
        "steps_kept": adaptive.step_count,
        "rejected_trials": len(trial_history) - int(bool(trial["accepted"])),
        "trial_history": trial_history,
        "wall_seconds": time.perf_counter() - start,
        "maxrss_mib": __import__("resource").getrusage(__import__("resource").RUSAGE_SELF).ru_maxrss / 1024.0,
    }
    return diff


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--skip-stefan", action="store_true")
    parser.add_argument("--skip-qgs", action="store_true")
    args = parser.parse_args()
    mats = CandidateMaterials()
    payload = {
        "scope": "numerical candidate validation only; no arc, flow, evaporation or pressure",
        "materials": {"Ag_Tm_K": mats.Tm_K, "Ag_latent_heat_J_kg": mats.Lf_J_kg,
                      "Ti3SiC2_guard_K": mats.ti_Tmax_K},
        "checks": {},
    }
    if not args.skip_stefan:
        payload["checks"]["stefan_melt"] = stefan_front_check("melt", mats)
        payload["checks"]["stefan_freeze"] = stefan_front_check("freeze", mats)
    if not args.skip_qgs:
        payload["checks"]["qgs_50"] = qgs_small_comparison()
    output = OUT / "stage5_validation.json"
    output.write_text(json.dumps(payload, indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")
    print(json.dumps(payload, indent=2, ensure_ascii=False, allow_nan=False))


if __name__ == "__main__":
    main()
