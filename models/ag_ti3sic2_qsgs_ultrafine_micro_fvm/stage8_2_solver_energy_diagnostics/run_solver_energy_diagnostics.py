#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Stage 8.2：对微米RVE前10 μs做四组求解器残差诊断。"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent
STAGE8 = PROJECT / "stage8_rve_transient_convergence"
STAGE8_1 = PROJECT / "stage8_1_energy_audit"
OUT = HERE / "results"
sys.path.insert(0, str(STAGE8_1))
sys.path.insert(0, str(STAGE8))

import run_stage8_cases as stage8  # noqa: E402
import profiled_advance_stage8_2 as profiled  # noqa: E402

base = stage8.base
ADVANCE_ORIGINAL = profiled.advance_profiled
SOLVER_ORIGINAL = base.NumbaEnthalpyFVM
MACRO_ORIGINAL = base._advance_macro_interval
CONFIG_HASH_ORIGINAL = base._config_hash

CASES = {
    "A": {"nonlinear_rtol": 1.0e-5, "linear_policy": "ew_safe",
          "ew_safe_initial_rtol_floor": 5.0e-3,
          "purpose": "原Stage 8基线"},
    "B": {"nonlinear_rtol": 1.0e-7, "linear_policy": "ew_safe",
          "ew_safe_initial_rtol_floor": 5.0e-3,
          "purpose": "检查非线性容差影响"},
    "C": {"nonlinear_rtol": 1.0e-8, "linear_policy": "fixed",
          "ew_safe_initial_rtol_floor": 5.0e-3,
          "purpose": "固定PCG rtol=1e-8，检查线性求解精度影响"},
    "D": {"nonlinear_rtol": 1.0e-8, "linear_policy": "ew_safe",
          "ew_safe_initial_rtol_floor": 1.0e-6,
          "purpose": "收紧每个时间步首次EW-safe PCG容差"},
}

ACTIVE_CASE: dict = {}
RAW_FVM_STEPS: list[dict] = []
MACRO_STEPS: list[dict] = []
ACCEPTED_FVM_STEPS: list[dict] = []
NEWTON_STEPS: list[dict] = []


def _advance_with_fvm_diagnostics(sim, dt_s, source_W_m3=0.0, boundary=None,
                                  linear_policy="ew_safe", fft_workers=1,
                                  preconditioner_method="fft"):
    """记录一次已接受Newton-PCG步的离散方程残差和真实PCG残差。"""
    old_enthalpy = sim.enthalpy_density_J_m3.copy()
    source = np.broadcast_to(np.asarray(source_W_m3, dtype=np.float64), sim.shape)
    boundary = boundary or base.BoundarySet()
    requested_policy = ACTIVE_CASE["linear_policy"]
    records, profile_data = ADVANCE_ORIGINAL(
        sim, dt_s, source_W_m3=source, boundary=boundary,
        linear_policy=requested_policy, fft_workers=fft_workers,
        preconditioner_method=preconditioner_method,
        ew_safe_initial_rtol_floor=ACTIVE_CASE["ew_safe_initial_rtol_floor"],
    )
    residual, _, _, fields = sim._residual(
        sim.temperature_K, old_enthalpy, dt_s, source, boundary)
    max_local = float(np.max(np.abs(residual), initial=0.0))
    residual_scale = max(
        float(np.max(np.abs(old_enthalpy), initial=0.0)),
        float(np.max(np.abs(dt_s * source), initial=0.0)),
        float(np.max(np.abs(dt_s * fields["conduction"]), initial=0.0)),
        1.0e5,
    )
    fvm_integral = float(np.sum(residual, dtype=np.float64) * sim.volume_m3)
    absolute_integral = float(np.sum(np.abs(residual), dtype=np.float64) * sim.volume_m3)
    component_storage = float(np.sum(fields["enthalpy"] - old_enthalpy, dtype=np.float64)
                             * sim.volume_m3)
    component_source = float(dt_s * np.sum(source, dtype=np.float64) * sim.volume_m3)
    component_conduction_in = float(dt_s * np.sum(fields["conduction"], dtype=np.float64)
                                    * sim.volume_m3)
    boundary_out_from_surface = float(dt_s * sim._boundary_out_rate_W(
        sim.temperature_K, fields["conductivity"], boundary))
    conduction_in_longdouble = float(
        np.sum(fields["conduction"].astype(np.longdouble), dtype=np.longdouble)
        * np.longdouble(sim.volume_m3) * np.longdouble(dt_s))
    boundary_faces = sim._boundary_face_conductance_density(fields["conductivity"], boundary)
    boundary_out_longdouble_rate = np.longdouble(0.0)
    for face, conductance in boundary_faces.items():
        axis = "xyz".index(face[0])
        selector = [slice(None)] * sim.ndim
        selector[axis] = 0 if face.endswith("low") else -1
        temperature_surface = sim.temperature_K[tuple(selector)].astype(np.longdouble)
        conductance_surface = conductance.astype(np.longdouble)
        temperature_boundary = np.longdouble(boundary.dirichlet_K[face])
        boundary_out_longdouble_rate += np.sum(
            conductance_surface * (temperature_surface - temperature_boundary),
            dtype=np.longdouble) * np.longdouble(sim.volume_m3)
    boundary_out_longdouble = float(boundary_out_longdouble_rate * np.longdouble(dt_s))
    component_energy_residual = component_storage - component_source - component_conduction_in
    profile_rows = []
    for item in profile_data["newton_iterations"]:
        profile_rows.append({
            "newton_iteration": int(item["newton_iteration"]),
            "nonlinear_relative_residual": float(item["relative_residual"]),
            "pcg_iterations": int(item["pcg_iterations"]),
            "pcg_actual_relative_residual": float(item["pcg_relative_residual"]),
            "pcg_requested_rtol": float(item["linear_rtol"]),
            "already_converged": bool(item.get("already_converged", False)),
        })
    row = {
        "time_s": float(sim.time_s),
        "dt_s": float(dt_s),
        "substep_storage_change_J": float(records["storage_change_step_J"]),
        "substep_source_energy_J": float(records["source_energy_step_J"]),
        "substep_boundary_energy_out_J": float(records["boundary_energy_out_step_J"]),
        "R_FVM_signed_integral_J": fvm_integral,
        "R_FVM_from_integrated_terms_J": component_energy_residual,
        "R_FVM_vs_integrated_terms_abs_difference_J": abs(fvm_integral - component_energy_residual),
        "storage_change_from_cellwise_delta_J": component_storage,
        "source_energy_from_cell_integral_J": component_source,
        "net_conduction_in_energy_J": component_conduction_in,
        "boundary_energy_out_from_surface_flux_J": boundary_out_from_surface,
        "net_conduction_in_energy_longdouble_J": conduction_in_longdouble,
        "boundary_energy_out_longdouble_J": boundary_out_longdouble,
        "net_conduction_vs_boundary_abs_difference_J": abs(
            component_conduction_in + boundary_out_from_surface),
        "net_conduction_vs_boundary_longdouble_abs_difference_J": abs(
            conduction_in_longdouble + boundary_out_longdouble),
        "R_FVM_absolute_integral_J": absolute_integral,
        "R_FVM_max_local_abs_J_m3": max_local,
        "nonlinear_residual_scale_J_m3": residual_scale,
        "R_FVM_max_local_relative": max_local / residual_scale,
        "reported_nonlinear_relative_residual": float(records["nonlinear_relative_residual"]),
        "max_PCG_actual_relative_residual": float(records["pcg_relative_residual_max"]),
        "Newton_iterations": int(records["nonlinear_iterations"]),
        "PCG_iterations": int(records["pcg_iterations_total"]),
        "_newton_profiles": profile_rows,
    }
    RAW_FVM_STEPS.append(row)
    return records, profile_data


def _select_final_substeps(raw_rows: list[dict], interval_s: float) -> list[dict]:
    """若宏观步触发回退子步，选取最终成功重试路径的后缀。"""
    selected = []
    covered = 0.0
    tolerance = max(1.0e-15, abs(interval_s) * 1.0e-9)
    for row in reversed(raw_rows):
        selected.append(row)
        covered += row["dt_s"]
        if covered >= interval_s - tolerance:
            break
    if abs(covered - interval_s) > tolerance:
        raise RuntimeError(
            f"无法将PCG诊断记录和成功宏观区间对齐：区间{interval_s:g} s，记录{covered:g} s")
    return list(reversed(selected))


def _diagnostic_macro_interval(sim, t0, t1, start_values, end_values):
    """在原宏观步上增加同口径能量账本和R_FVM对照。"""
    raw_start = len(RAW_FVM_STEPS)
    storage_before = float(np.sum(sim.enthalpy_density_J_m3, dtype=np.float64) * sim.volume_m3)
    source_before = float(sim.source_energy_J)
    boundary_before = float(sim.boundary_energy_out_J)
    result = MACRO_ORIGINAL(sim, t0, t1, start_values, end_values)
    storage_after = float(np.sum(sim.enthalpy_density_J_m3, dtype=np.float64) * sim.volume_m3)
    storage_step = storage_after - storage_before
    source_step = float(sim.source_energy_J) - source_before
    boundary_step = float(sim.boundary_energy_out_J) - boundary_before
    step_residual = storage_step - source_step + boundary_step
    cumulative_residual = (storage_after - float(sim.initial_stored_enthalpy_J)
                           - float(sim.source_energy_J) + float(sim.boundary_energy_out_J))
    terms = {
        "stored_enthalpy_J": abs(storage_after),
        "initial_stored_enthalpy_J": abs(float(sim.initial_stored_enthalpy_J)),
        "source_energy_J": abs(float(sim.source_energy_J)),
        "boundary_energy_out_J": abs(float(sim.boundary_energy_out_J)),
        "floor_1e-30_J": 1.0e-30,
    }
    denominator = max(terms.values())
    final_substeps = _select_final_substeps(RAW_FVM_STEPS[raw_start:], float(t1 - t0))
    fvm_sum = float(sum(row["R_FVM_signed_integral_J"] for row in final_substeps))
    identity_error = fvm_sum - step_residual
    step_energy_scale = max(abs(storage_step), abs(source_step), abs(boundary_step), 1.0e-30)
    integrated_terms_sum = float(sum(row["R_FVM_from_integrated_terms_J"]
                                    for row in final_substeps))
    cellwise_storage_sum = float(sum(row["storage_change_from_cellwise_delta_J"]
                                     for row in final_substeps))
    cellwise_source_sum = float(sum(row["source_energy_from_cell_integral_J"]
                                    for row in final_substeps))
    surface_boundary_sum = float(sum(row["boundary_energy_out_from_surface_flux_J"]
                                     for row in final_substeps))
    longdouble_conduction_sum = float(sum(row["net_conduction_in_energy_longdouble_J"]
                                          for row in final_substeps))
    longdouble_surface_boundary_sum = float(sum(row["boundary_energy_out_longdouble_J"]
                                                for row in final_substeps))
    surface_terms_sum = cellwise_storage_sum - cellwise_source_sum + surface_boundary_sum
    macro_index = len(MACRO_STEPS) + 1
    for row in final_substeps:
        accepted = {key: value for key, value in row.items() if not key.startswith("_")}
        accepted["case"] = ACTIVE_CASE["case"]
        accepted["macro_step"] = macro_index
        accepted["macro_time_s"] = float(t1)
        ACCEPTED_FVM_STEPS.append(accepted)
        for profile_row in row["_newton_profiles"]:
            NEWTON_STEPS.append({
                "case": ACTIVE_CASE["case"], "macro_step": macro_index,
                "time_s": row["time_s"], "dt_s": row["dt_s"],
                **profile_row,
            })
    MACRO_STEPS.append({
        "case": ACTIVE_CASE["case"], "macro_step": macro_index,
        "time_s": float(t1), "dt_s": float(t1 - t0),
        "storage_change_step_J": storage_step,
        "source_energy_step_J": source_step,
        "boundary_energy_out_step_J": boundary_step,
        "step_energy_residual_J": step_residual,
        "R_FVM_integral_J": fvm_sum,
        "R_FVM_from_integrated_terms_J": integrated_terms_sum,
        "R_FVM_integrated_terms_vs_ledger_abs_difference_J": abs(
            integrated_terms_sum - step_residual),
        "R_FVM_integrated_terms_vs_ledger_relative_difference": abs(
            integrated_terms_sum - step_residual) / step_energy_scale,
        "R_FVM_vs_ledger_abs_difference_J": abs(identity_error),
        "R_FVM_vs_ledger_relative_difference": abs(identity_error) / step_energy_scale,
        "R_FVM_vs_integrated_terms_abs_difference_J": float(sum(
            row["R_FVM_vs_integrated_terms_abs_difference_J"] for row in final_substeps)),
        "R_FVM_vs_integrated_terms_relative_difference": float(sum(
            row["R_FVM_vs_integrated_terms_abs_difference_J"] for row in final_substeps)
            / step_energy_scale),
        "cellwise_storage_change_J": cellwise_storage_sum,
        "macro_storage_reduction_difference_J": cellwise_storage_sum - storage_step,
        "surface_boundary_energy_out_J": surface_boundary_sum,
        "macro_boundary_flux_difference_J": surface_boundary_sum - boundary_step,
        "cellwise_source_energy_J": cellwise_source_sum,
        "macro_source_integration_difference_J": cellwise_source_sum - source_step,
        "R_FVM_from_surface_terms_J": surface_terms_sum,
        "R_FVM_surface_terms_vs_ledger_abs_difference_J": abs(surface_terms_sum - step_residual),
        "net_conduction_vs_boundary_abs_difference_J": float(sum(
            row["net_conduction_vs_boundary_abs_difference_J"] for row in final_substeps)),
        "net_conduction_vs_boundary_relative_difference": float(sum(
            row["net_conduction_vs_boundary_abs_difference_J"] for row in final_substeps)
            / max(abs(boundary_step), 1.0e-30)),
        "net_conduction_vs_boundary_longdouble_abs_difference_J": float(sum(
            row["net_conduction_vs_boundary_longdouble_abs_difference_J"]
            for row in final_substeps)),
        "net_conduction_vs_boundary_longdouble_relative_difference": abs(
            longdouble_conduction_sum + longdouble_surface_boundary_sum)
            / max(abs(boundary_step), 1.0e-30),
        "R_FVM_absolute_integral_J": float(sum(row["R_FVM_absolute_integral_J"]
                                                 for row in final_substeps)),
        "R_FVM_max_local_abs_J_m3": float(max(row["R_FVM_max_local_abs_J_m3"]
                                               for row in final_substeps)),
        "R_FVM_max_local_relative": float(max(row["R_FVM_max_local_relative"]
                                               for row in final_substeps)),
        "max_PCG_actual_relative_residual": float(max(
            row["max_PCG_actual_relative_residual"] for row in final_substeps)),
        "maximum_reported_nonlinear_relative_residual": float(max(
            row["reported_nonlinear_relative_residual"] for row in final_substeps)),
        "maximum_PCG_iterations_per_substep": int(max(row["PCG_iterations"]
                                                       for row in final_substeps)),
        "Newton_iterations_total": int(sum(row["Newton_iterations"] for row in final_substeps)),
        "PCG_iterations_total": int(sum(row["PCG_iterations"] for row in final_substeps)),
        "cumulative_energy_residual_J": cumulative_residual,
        "normalization_denominator_J": denominator,
        "normalization_denominator_dominant_term": max(terms, key=terms.get),
        "normalized_cumulative_energy_residual": abs(cumulative_residual) / denominator,
        "Tmax_K": float(np.max(sim.temperature_K)),
        "Ag_mean_temperature_K": float(np.sum(sim.ag_fraction * sim.temperature_K)
                                         / max(float(np.sum(sim.ag_fraction)), 1.0e-30)),
        "accepted_substep_count": len(final_substeps),
        "retry_depth": int(result["retry_depth"]),
    })
    return result


def _diagnostic_solver(*args, **kwargs):
    """只在本诊断运行覆盖Newton容差，固定PCG基准为1e-8。"""
    kwargs["nonlinear_relative_tolerance"] = ACTIVE_CASE["nonlinear_rtol"]
    kwargs["linear_relative_tolerance"] = 1.0e-8
    return SOLVER_ORIGINAL(*args, **kwargs)


def _diagnostic_config_hash(*args, **kwargs):
    original = CONFIG_HASH_ORIGINAL(*args, **kwargs)
    token = json.dumps({key: ACTIVE_CASE[key] for key in
                        ("case", "nonlinear_rtol", "linear_policy",
                         "ew_safe_initial_rtol_floor")}, sort_keys=True)
    return hashlib.sha256((original + token).encode()).hexdigest()


def _write_csv(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    fields = list(rows[0])
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run_case(case_id: str, max_steps: int = 10) -> dict:
    """运行一个隔离的微米RVE配置，时间范围固定从0推进到至多10 μs。"""
    global ACTIVE_CASE
    ACTIVE_CASE = {"case": case_id, **CASES[case_id]}
    RAW_FVM_STEPS.clear()
    MACRO_STEPS.clear()
    ACCEPTED_FVM_STEPS.clear()
    NEWTON_STEPS.clear()

    base.NumbaEnthalpyFVM = _diagnostic_solver
    base.advance_profiled = _advance_with_fvm_diagnostics
    base._advance_macro_interval = _diagnostic_macro_interval
    base._config_hash = _diagnostic_config_hash
    stage8.OUT_ROOT = OUT / "transient"
    label = f"stage8_2_v4_{case_id}_{max_steps}steps"
    argv = ["run_stage8_cases.py", "--step-us", "1", "--boundary", "matched",
            "--scale", "micro_200um", "--max-steps", str(max_steps),
            "--output-label", label]
    old_argv = sys.argv
    try:
        sys.argv = argv
        stage8.main()
    finally:
        sys.argv = old_argv

    case_root = OUT / "transient" / "matched" / f"dt_1us_R0e+00_{label}"
    case_dir = OUT / "cases" / case_id
    case_dir.mkdir(parents=True, exist_ok=True)
    _write_csv(case_dir / "macro_energy_diagnostics.csv", MACRO_STEPS)
    _write_csv(case_dir / "fvm_substep_diagnostics.csv", ACCEPTED_FVM_STEPS)
    _write_csv(case_dir / "newton_pcg_diagnostics.csv", NEWTON_STEPS)
    stage8_summary = json.loads((case_root / "micro_200um" / "summary.json").read_text(encoding="utf-8"))
    result = {
        **ACTIVE_CASE,
        "requested_duration_us": float(max_steps),
        "completed_steps": len(MACRO_STEPS),
        "completed_time_us": float(stage8_summary["physical_time_s"] * 1.0e6),
        "completed_full_1ms_history": bool(stage8_summary["completed_full_history"]),
        "maximum_step_normalized_energy_residual": float(max(
            abs(row["step_energy_residual_J"]) / max(
                abs(row["storage_change_step_J"]), abs(row["source_energy_step_J"]),
                abs(row["boundary_energy_out_step_J"]), 1.0e-30) for row in MACRO_STEPS)),
        "maximum_cumulative_normalized_energy_residual": float(max(
            row["normalized_cumulative_energy_residual"] for row in MACRO_STEPS)),
        "maximum_R_FVM_vs_ledger_abs_difference_J": float(max(
            row["R_FVM_vs_ledger_abs_difference_J"] for row in MACRO_STEPS)),
        "maximum_R_FVM_vs_ledger_relative_difference": float(max(
            row["R_FVM_vs_ledger_relative_difference"] for row in MACRO_STEPS)),
        "maximum_R_FVM_integrated_terms_vs_ledger_relative_difference": float(max(
            row["R_FVM_integrated_terms_vs_ledger_relative_difference"] for row in MACRO_STEPS)),
        "maximum_R_FVM_vs_integrated_terms_relative_difference": float(max(
            row["R_FVM_vs_integrated_terms_relative_difference"] for row in MACRO_STEPS)),
        "maximum_net_conduction_vs_boundary_relative_difference": float(max(
            row["net_conduction_vs_boundary_relative_difference"] for row in MACRO_STEPS)),
        "maximum_net_conduction_vs_boundary_longdouble_relative_difference": float(max(
            row["net_conduction_vs_boundary_longdouble_relative_difference"]
            for row in MACRO_STEPS)),
        "maximum_R_FVM_local_relative_residual": float(max(
            row["R_FVM_max_local_relative"] for row in MACRO_STEPS)),
        "maximum_PCG_actual_relative_residual": float(max(
            row["max_PCG_actual_relative_residual"] for row in MACRO_STEPS)),
        "maximum_reported_nonlinear_relative_residual": float(max(
            row["maximum_reported_nonlinear_relative_residual"] for row in MACRO_STEPS)),
        "final_Tmax_K": float(stage8_summary["final_metrics"]["Tmax_K"]),
        "final_Ag_mean_temperature_K": float(MACRO_STEPS[-1]["Ag_mean_temperature_K"]),
        "final_maximum_normalized_energy_residual": float(
            stage8_summary["maximum_intermediate_normalized_energy_balance_residual"]),
        "case_output": str(case_root.relative_to(HERE)),
        "diagnostic_output": str(case_dir.relative_to(HERE)),
    }
    (case_dir / "case_summary.json").write_text(
        json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, ensure_ascii=False), flush=True)
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=tuple(CASES), action="append",
                        help="只运行指定诊断组；默认依次运行A/B/C/D")
    parser.add_argument("--steps", type=int, default=10, choices=tuple(range(1, 11)),
                        help="仅允许推进前1–10个1 μs宏观步；默认前10 μs")
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    case_ids = args.case or list(CASES)
    new_results = [run_case(case_id, args.steps) for case_id in case_ids]
    existing_cases = {}
    old_manifest = OUT / "stage8_2_run_manifest.json"
    if old_manifest.exists():
        old_data = json.loads(old_manifest.read_text(encoding="utf-8"))
        existing_cases.update({row["case"]: row for row in old_data.get("cases", [])})
    existing_cases.update({row["case"]: row for row in new_results})
    results = [existing_cases[key] for key in CASES if key in existing_cases]
    (OUT / "stage8_2_run_manifest.json").write_text(
        json.dumps({"stage": "8.2", "RVE": "micro_200um 100^3",
                    "boundary": "matched ultrafine macro temperature history",
                    "time_step_us": 1.0, "requested_steps": args.steps,
                    "requested_physical_duration_us": float(args.steps),
                    "cases": results}, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")


if __name__ == "__main__":
    main()
