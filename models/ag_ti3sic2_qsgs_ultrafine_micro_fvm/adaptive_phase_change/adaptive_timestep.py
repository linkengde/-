"""Error-controlled backward-Euler time stepping by full/half step doubling.

This module is deliberately separate from the Stage 4 solver. Accepted states
are the result of two half steps; the full step is only an error estimator.
"""
from __future__ import annotations

from dataclasses import dataclass
import time
import sys
from pathlib import Path

import numpy as np

PROJECT = Path(__file__).resolve().parent.parent
for _path in (PROJECT / "phase_change_validation", PROJECT / "solver_optimization"):
    if str(_path) not in sys.path:
        sys.path.insert(0, str(_path))
from profiled_advance import advance_profiled


@dataclass(frozen=True)
class ErrorTolerances:
    temperature_atol_K: float = 0.10
    temperature_rtol: float = 2.0e-4
    enthalpy_atol_fraction_latent: float = 2.0e-3
    liquid_fraction_atol: float = 2.0e-3
    liquid_fraction_rtol: float = 1.0e-2
    # Ag占比很小，不能用局部液相率的绝对容差替代RVE总体液相率误差。
    ag_bulk_liquid_fraction_atol: float = 1.0e-9
    ag_bulk_liquid_fraction_rtol: float = 2.0e-2
    # 冷却小时间窗的净能量常是多个大热流项相消；该局部比值独立于累计物理能量验收。
    step_energy_rtol: float = 5.0e-2
    energy_balance_rtol: float = 1.0e-3
    phase_band_K: float = 5.0


def _snapshot(sim) -> dict:
    return {
        "temperature_K": sim.temperature_K.copy(),
        "enthalpy_density_J_m3": sim.enthalpy_density_J_m3.copy(),
        "time_s": float(sim.time_s),
        "source_energy_J": float(sim.source_energy_J),
        "boundary_energy_out_J": float(sim.boundary_energy_out_J),
        "initial_stored_enthalpy_J": float(sim.initial_stored_enthalpy_J),
        "step_count": int(sim.step_count),
    }


def _restore(sim, state: dict) -> None:
    sim.temperature_K[...] = state["temperature_K"]
    sim.enthalpy_density_J_m3[...] = state["enthalpy_density_J_m3"]
    for key in ("time_s", "source_energy_J", "boundary_energy_out_J",
                "initial_stored_enthalpy_J", "step_count"):
        setattr(sim, key, state[key])


def _energy_residual_norm(sim) -> float:
    stored = float(np.sum(sim.enthalpy_density_J_m3) * sim.volume_m3)
    residual = stored - sim.initial_stored_enthalpy_J - sim.source_energy_J + sim.boundary_energy_out_J
    scale = max(abs(sim.initial_stored_enthalpy_J), abs(stored), abs(sim.source_energy_J),
                abs(sim.boundary_energy_out_J), 1.0e-30)
    return abs(residual) / scale


def _comparison(sim, full_state: dict, half_state: dict, full_records: list[dict], half_records: list[dict],
                tolerances: ErrorTolerances) -> dict:
    mat = sim.materials
    t_full, t_half = full_state["temperature_K"], half_state["temperature_K"]
    h_full, h_half = full_state["enthalpy_density_J_m3"], half_state["enthalpy_density_J_m3"]
    fl_full, fl_half = mat.liquid_fraction(t_full), mat.liquid_fraction(t_half)
    ag = sim.ag_fraction
    phase_cells = (ag > 1.0e-12) & ((t_full >= mat.Ts_K - tolerances.phase_band_K)
                                   | (t_half >= mat.Ts_K - tolerances.phase_band_K))
    if not np.any(phase_cells):
        phase_cells = ag > 1.0e-12
    tscale = tolerances.temperature_atol_K + tolerances.temperature_rtol * np.maximum(
        np.abs(t_full[phase_cells]), np.abs(t_half[phase_cells]))
    t_error = float(np.max(np.abs(t_full[phase_cells] - t_half[phase_cells]) / tscale))
    latent_density = max(float(mat.rho_ag_solid_kg_m3 * mat.Lf_J_kg), 1.0)
    hscale = tolerances.enthalpy_atol_fraction_latent * latent_density * np.maximum(
        ag[phase_cells], 1.0e-6) + 1.0e-10 * np.maximum(
            np.abs(h_full[phase_cells]), np.abs(h_half[phase_cells]))
    h_error = float(np.max(np.abs(h_full[phase_cells] - h_half[phase_cells]) / hscale))
    liquid_scale = tolerances.liquid_fraction_atol + tolerances.liquid_fraction_rtol * np.maximum(
        np.abs(fl_full[phase_cells]), np.abs(fl_half[phase_cells]))
    liquid_local_error = float(np.max(np.abs(fl_full[phase_cells] - fl_half[phase_cells]) / liquid_scale))
    ag_volume = max(float(np.sum(ag)), 1.0e-30)
    weighted_full = float(np.sum(ag * fl_full) / ag_volume)
    weighted_half = float(np.sum(ag * fl_half) / ag_volume)
    liquid_bulk_difference = abs(weighted_full - weighted_half)
    liquid_bulk_scale = max(
        tolerances.ag_bulk_liquid_fraction_atol,
        tolerances.ag_bulk_liquid_fraction_rtol * max(weighted_full, weighted_half))
    liquid_bulk_error = liquid_bulk_difference / liquid_bulk_scale

    # Compare independently accumulated energy increments over the trial interval.
    rec_full, rec_1, rec_2 = full_records[0], half_records[0], half_records[1]
    ef = (rec_full["source_energy_step_J"] - rec_full["boundary_energy_out_step_J"])
    eh = sum(r["source_energy_step_J"] - r["boundary_energy_out_step_J"] for r in (rec_1, rec_2))
    energy_scale = max(abs(ef), abs(eh), abs(rec_full["storage_change_step_J"]),
                       abs(rec_1["storage_change_step_J"] + rec_2["storage_change_step_J"]), 1.0e-30)
    energy_error = abs(ef - eh) / energy_scale
    cumulative_balance_error = max(_energy_residual_norm(sim),
                                   _energy_residual_norm_from_state(sim, full_state))
    energy_error_norm = max(cumulative_balance_error / tolerances.energy_balance_rtol,
                            energy_error / tolerances.step_energy_rtol)
    norms = {"temperature": t_error, "enthalpy": h_error,
             "local_liquid_fraction": liquid_local_error,
             "Ag_weighted_liquid_fraction": float(liquid_bulk_error),
             "energy_balance": float(energy_error_norm)}
    return {
        "error_norm": max(norms.values()), "error_components": norms,
        "active_Ag_cells": int(np.count_nonzero(phase_cells)),
        "full_step_temperature_max_K": float(np.max(t_full)),
        "half_step_temperature_max_K": float(np.max(t_half)),
        "full_step_Ag_weighted_liquid_fraction": weighted_full,
        "half_step_Ag_weighted_liquid_fraction": weighted_half,
        "Ag_weighted_liquid_fraction_absolute_difference": liquid_bulk_difference,
        "Ag_weighted_liquid_fraction_relative_difference": liquid_bulk_difference / max(
            weighted_full, weighted_half, tolerances.ag_bulk_liquid_fraction_atol),
        "step_energy_difference_relative": energy_error,
        "cumulative_energy_balance_full_step": _energy_residual_norm_from_state(sim, full_state),
        "cumulative_energy_balance_two_half_steps": _energy_residual_norm(sim),
        "full_step_energy_balance_norm": _energy_residual_norm_from_state(sim, full_state),
        "half_step_energy_balance_norm": _energy_residual_norm(sim),
        "full_step_nonlinear_iterations": int(sum(r["nonlinear_iterations"] for r in full_records)),
        "half_step_nonlinear_iterations": int(sum(r["nonlinear_iterations"] for r in half_records)),
        "full_step_linear_iterations": int(sum(r["pcg_iterations_total"] for r in full_records)),
        "half_step_linear_iterations": int(sum(r["pcg_iterations_total"] for r in half_records)),
    }


def _energy_residual_norm_from_state(sim, state: dict) -> float:
    stored = float(np.sum(state["enthalpy_density_J_m3"]) * sim.volume_m3)
    residual = stored - sim.initial_stored_enthalpy_J - state["source_energy_J"] + state["boundary_energy_out_J"]
    scale = max(abs(sim.initial_stored_enthalpy_J), abs(stored), abs(state["source_energy_J"]),
                abs(state["boundary_energy_out_J"]), 1.0e-30)
    return abs(residual) / scale


class StepDoublingController:
    """Adaptive implicit stepping with explicit events and a hard step budget."""

    def __init__(self, tolerances: ErrorTolerances | None = None, safety: float = 0.8,
                 minimum_factor: float = 1.0 / 4096.0, maximum_growth: float = 2.0,
                 maximum_accepted_steps: int = 10000, maximum_rejections_per_step: int = 24,
                 linear_policy: str = "ew_safe", fft_workers: int = 1):
        self.tolerances = tolerances or ErrorTolerances()
        if not (0.0 < safety <= 1.0 and 0.0 < minimum_factor < 1.0 and maximum_growth >= 1.0):
            raise ValueError("invalid adaptive controller factors")
        if maximum_accepted_steps <= 0 or maximum_rejections_per_step <= 0:
            raise ValueError("step and rejection limits must be positive")
        self.safety = float(safety)
        self.minimum_factor = float(minimum_factor)
        self.maximum_growth = float(maximum_growth)
        self.maximum_accepted_steps = int(maximum_accepted_steps)
        self.maximum_rejections_per_step = int(maximum_rejections_per_step)
        self.linear_policy = linear_policy
        self.fft_workers = int(fft_workers)

    def _advance(self, sim, dt_s, source, boundary):
        return advance_profiled(sim, dt_s, source, boundary, self.linear_policy,
                                fft_workers=self.fft_workers, preconditioner_method="fft")

    def trial(self, sim, dt_s: float, source=0.0, boundary=None) -> dict:
        """Try one interval. Rejected trials leave the simulation byte-for-byte unchanged."""
        if not np.isfinite(dt_s) or dt_s <= 0.0:
            raise ValueError("trial dt must be finite and positive")
        started = time.perf_counter()
        base = _snapshot(sim)
        try:
            full_record, full_profile = self._advance(sim, dt_s, source, boundary)
        except Exception:
            _restore(sim, base)
            raise
        full_state = _snapshot(sim)
        _restore(sim, base)
        half_records, half_profiles = [], []
        try:
            for _ in range(2):
                record, profile = self._advance(sim, 0.5 * dt_s, source, boundary)
                half_records.append(record)
                half_profiles.append(profile)
            half_state = _snapshot(sim)
            comparison = _comparison(sim, full_state, half_state, [full_record], half_records, self.tolerances)
        except Exception:
            _restore(sim, base)
            raise
        accepted = (comparison["error_norm"] <= 1.0
                    and comparison["half_step_energy_balance_norm"] <= self.tolerances.energy_balance_rtol
                    and max(comparison["half_step_nonlinear_iterations"],
                            comparison["full_step_nonlinear_iterations"]) <= sim.max_newton * 2)
        if accepted:
            # The second-order error estimate is O(dt^2) for backward Euler step doubling.
            growth = self.maximum_growth if comparison["error_norm"] == 0.0 else min(
                self.maximum_growth, max(0.5, self.safety / np.sqrt(comparison["error_norm"])))
            selected_profile = half_profiles
            selected_records = half_records
        else:
            _restore(sim, base)
            growth = max(0.5, self.safety / np.sqrt(max(comparison["error_norm"], 1.0)))
            selected_profile, selected_records = [], []
        return {
            "accepted": bool(accepted), "trial_dt_s": float(dt_s),
            "next_dt_s": float(dt_s * growth), "comparison": comparison,
            "accepted_records": selected_records, "iteration_profiles": selected_profile,
            "full_step_profile": full_profile,
            "trial_wall_seconds": time.perf_counter() - started,
        }

    def integrate(self, sim, duration_s: float, initial_dt_s: float, source=0.0,
                  boundary=None, event_times_s: tuple[float, ...] = (),
                  callback=None, maximum_dt_s: float | None = None,
                  minimum_dt_s: float | None = None,
                  event_functions: dict[str, object] | None = None,
                  event_time_tolerance_s: float = 0.0) -> list[dict]:
        """Integrate to ``duration_s`` relative to the current time, stopping at events.

        The event list is absolute simulation time. An explicit accepted-step
        cap prevents runaway integrations; callers must resume deliberately.
        """
        if duration_s <= 0 or initial_dt_s <= 0 or not np.isfinite(duration_s + initial_dt_s):
            raise ValueError("duration and initial dt must be finite and positive")
        end_time = sim.time_s + duration_s
        events = sorted(float(e) for e in event_times_s if sim.time_s < float(e) < end_time)
        # 默认上限为本段时长；若沿用初始dt作为上限，检查点恢复后步长永远无法长大。
        dt_cap = float(max(duration_s, initial_dt_s) if maximum_dt_s is None else maximum_dt_s)
        if not np.isfinite(dt_cap) or dt_cap <= 0.0 or initial_dt_s > dt_cap:
            raise ValueError("maximum_dt_s must be finite, positive, and at least initial_dt_s")
        # 最小步长必须独立于初始步长；大的冷却初始估计不能阻止误差控制继续缩步。
        dt_floor = float(max(1.0e-18, duration_s * 1.0e-14) if minimum_dt_s is None else minimum_dt_s)
        if not np.isfinite(dt_floor) or dt_floor <= 0.0 or dt_floor > initial_dt_s:
            raise ValueError("minimum_dt_s must be finite, positive, and no larger than initial_dt_s")
        if event_time_tolerance_s < 0.0 or not np.isfinite(event_time_tolerance_s):
            raise ValueError("event_time_tolerance_s must be finite and non-negative")
        event_functions = event_functions or {}
        if any(not callable(fn) for fn in event_functions.values()):
            raise ValueError("event_functions values must be callables returning finite scalars")
        dt = float(initial_dt_s)
        records = []
        rejects = 0
        while sim.time_s < end_time - max(1.0e-18, duration_s * 1.0e-14):
            if len(records) >= self.maximum_accepted_steps:
                raise RuntimeError("adaptive integration reached maximum_accepted_steps")
            next_event = next((e for e in events if e > sim.time_s + 1.0e-18), end_time)
            trial_dt = min(dt, dt_cap, next_event - sim.time_s, end_time - sim.time_s)
            if trial_dt <= 0:
                raise RuntimeError("event scheduler produced a non-positive step")
            if trial_dt < dt_floor:
                raise RuntimeError(f"adaptive step reached minimum_dt_s={dt_floor:.9e}s at t={sim.time_s:.9e}s")
            base_state = _snapshot(sim)
            event_before = {name: float(fn(sim)) for name, fn in event_functions.items()}
            if any(not np.isfinite(value) for value in event_before.values()):
                raise ValueError("event functions must return finite values")
            try:
                result = self.trial(sim, trial_dt, source, boundary)
            except RuntimeError as exc:
                rejects += 1
                if rejects > self.maximum_rejections_per_step or trial_dt <= dt_floor:
                    raise RuntimeError(f"adaptive solver failure at t={sim.time_s:.9e}s: {exc}") from exc
                dt = max(dt_floor, trial_dt * 0.5)
                continue
            if not result["accepted"]:
                rejects += 1
                if rejects > self.maximum_rejections_per_step or trial_dt <= dt_floor:
                    raise RuntimeError(f"adaptive error tolerance failed at t={sim.time_s:.9e}s")
                dt = max(dt_floor, min(result["next_dt_s"], trial_dt * 0.5))
                continue
            event_crossings = {}
            for name, fn in event_functions.items():
                after = float(fn(sim))
                if not np.isfinite(after):
                    _restore(sim, base_state)
                    raise ValueError(f"event function {name!r} returned a non-finite value")
                before = event_before[name]
                if before != 0.0 and after != 0.0 and before * after <= 0.0:
                    event_crossings[name] = {"value_before": before, "value_after": after}
            if event_crossings and event_time_tolerance_s > 0.0 and trial_dt > event_time_tolerance_s:
                _restore(sim, base_state)
                rejects += 1
                if rejects > self.maximum_rejections_per_step or trial_dt * 0.5 < dt_floor:
                    raise RuntimeError("adaptive event locator exceeded maximum_rejections_per_step")
                dt = max(dt_floor, min(0.5 * trial_dt, result["next_dt_s"]))
                continue
            rejected_before_accept = rejects
            rejects = 0
            dt = min(result["next_dt_s"], dt_cap)
            record = {
                "time_s": sim.time_s, "dt_s": trial_dt,
                "next_dt_s": dt, "rejected_trials_before_accept": rejected_before_accept,
                "comparison": result["comparison"],
                "events_detected": event_crossings,
                "event_bracket_width_s": trial_dt if event_crossings else None,
                "accepted_half_steps": result["accepted_records"],
                "trial_wall_seconds": result["trial_wall_seconds"],
            }
            records.append(record)
            if callback is not None:
                callback(record, sim)
        return records
