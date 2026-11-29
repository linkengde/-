#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Run the Stage 8.3 micro-RVE D-configuration full 1 ms validation.

All instrumentation is installed at runtime. Shared Stage 5–8 source files are
not edited. The checkpoint is written by the Stage 8 driver every ten steps;
diagnostic CSV rows are flushed each step and fsynced before each checkpoint.
"""
from __future__ import annotations

import csv
import hashlib
import json
import os
import resource
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent
STAGE8_2 = PROJECT / "stage8_2_solver_energy_diagnostics"
STAGE8 = PROJECT / "stage8_rve_transient_convergence"
sys.path.insert(0, str(STAGE8_2))

import run_solver_energy_diagnostics as diag  # noqa: E402

base = diag.base
stage8 = diag.stage8
ORIGINAL_SOLVER = diag.SOLVER_ORIGINAL
OUT = HERE / "results"
LABEL = "stage8_3_full_1ms_D"
CASE_ROOT = OUT / "transient" / "matched" / f"dt_1us_R0e+00_{LABEL}"
CASE_DIR = CASE_ROOT / "micro_200um"
LEDGER = OUT / "macro_energy_ledger.csv"
FVM_CSV = OUT / "fvm_substep_diagnostics.csv"
NEWTON_CSV = OUT / "newton_pcg_diagnostics.csv"
RESUME_JSON = OUT / "resume_validation.json"
PROGRESS_JSON = OUT / "run_progress.json"
RUN_JSON = OUT / "run_manifest.json"

EXPECTED_COMMIT = "c67191295a48cdd75d28e571205ef98ffd15e81d"
EXPECTED_BRANCH = "codex/stage8-3-full-1ms-validation"
TOTAL_STEPS = 1000
CHECKPOINT_STRIDE = 10
NEWTON_RTOL = 1.0e-8
EW_INITIAL_RTOL_FLOOR = 1.0e-6

DIAG_FIELDS = ("case", "nonlinear_rtol", "linear_policy", "ew_safe_initial_rtol_floor")
INT_FIELDS = {
    "macro_step", "accepted_substep_count", "retry_depth", "Newton_iterations_total",
    "PCG_iterations_total", "maximum_PCG_iterations_per_substep",
}
TEXT_FIELDS = {"case", "normalization_denominator_dominant_term"}

_streams: dict[str, object] = {}
_writers: dict[str, csv.DictWriter] = {}
_step_started = 0.0
_session_started = 0.0
_last_checkpoint_step = 0


def _atomic_json(path: Path, data: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(path.name + ".tmp")
    temp.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    os.replace(temp, path)


def _write_fresh_csv(path: Path, fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(path.name + ".tmp")
    with temp.open("w", newline="", encoding="utf-8") as stream:
        csv.writer(stream, lineterminator="\n").writerow(fields)
        stream.flush()
        os.fsync(stream.fileno())
    os.replace(temp, path)


def _read_csv_clean(path: Path) -> list[dict]:
    if not path.exists() or path.stat().st_size == 0:
        return []
    rows: list[dict] = []
    with path.open("r", newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream, strict=True)
        fields = reader.fieldnames or []
        for row in reader:
            if None in row or any(value is None for value in row.values()):
                break  # discard a possibly interrupted trailing CSV row
            rows.append({key: _parse_cell(key, value) for key, value in row.items()})
    if not rows and fields:
        return []
    return rows


def _parse_cell(key: str, value: str):
    if value == "":
        return ""
    if key in TEXT_FIELDS:
        return value
    if value in {"True", "False"}:
        return value == "True"
    try:
        number = float(value)
    except ValueError:
        return value
    if key in INT_FIELDS:
        return int(number)
    return number


def _rewrite_rows(path: Path, rows: list[dict]) -> None:
    if rows:
        fields = list(rows[0])
        temp = path.with_name(path.name + ".tmp")
        with temp.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temp, path)
    else:
        temp = path.with_name(path.name + ".tmp")
        temp.write_text("", encoding="utf-8")
        os.replace(temp, path)


def _open_append(key: str, path: Path, row: dict):
    if key not in _streams:
        path.parent.mkdir(parents=True, exist_ok=True)
        fresh = not path.exists() or path.stat().st_size == 0
        stream = path.open("a", newline="", encoding="utf-8")
        fields = list(row)
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        if fresh:
            writer.writeheader()
            stream.flush()
        _streams[key] = stream
        _writers[key] = writer
    writer = _writers[key]
    writer.writerow(row)
    _streams[key].flush()
    return _streams[key]


def _close_streams(sync: bool = False) -> None:
    for stream in list(_streams.values()):
        try:
            stream.flush()
            if sync:
                os.fsync(stream.fileno())
            stream.close()
        except (OSError, ValueError):
            pass
    _streams.clear()
    _writers.clear()


def _load_rows_for_resume(checkpoint_step: int) -> None:
    rows = _read_csv_clean(LEDGER)
    rows = [row for row in rows if int(row.get("macro_step", 0)) <= checkpoint_step]
    if len(rows) != checkpoint_step or [int(row["macro_step"]) for row in rows] != list(
            range(1, checkpoint_step + 1)):
        raise RuntimeError(
            f"Stage 8.3能量账本与检查点不连续：checkpoint={checkpoint_step}, ledger rows={len(rows)}")
    _rewrite_rows(LEDGER, rows)
    diag.MACRO_STEPS[:] = rows

    fvm_rows = [row for row in _read_csv_clean(FVM_CSV)
                if int(row.get("macro_step", 0)) <= checkpoint_step]
    newton_rows = [row for row in _read_csv_clean(NEWTON_CSV)
                   if int(row.get("macro_step", 0)) <= checkpoint_step]
    _rewrite_rows(FVM_CSV, fvm_rows)
    _rewrite_rows(NEWTON_CSV, newton_rows)
    diag.ACCEPTED_FVM_STEPS[:] = fvm_rows
    diag.NEWTON_STEPS[:] = newton_rows
    diag.RAW_FVM_STEPS.clear()


def _validate_checkpoint_state(path: Path, state: dict) -> dict:
    """Cross-check checkpoint totals and recomputed enthalpy against its ledger row."""
    step = int(state["step"])
    if step == 0:
        return {"step": 0, "validated": True, "reason": "fresh initial state"}
    rows = diag.MACRO_STEPS
    last = rows[-1]
    checks = {
        "time_s": (float(last["time_s"]), step * 1.0e-6),
        "source_energy_J": (float(last["source_energy_J"]), float(state["source_energy_J"])),
        "boundary_energy_out_J": (float(last["boundary_energy_out_J"]),
                                  float(state["boundary_energy_out_J"])),
        "maximum_normalized_energy_balance_residual": (
            max(float(row["normalized_cumulative_energy_residual"]) for row in rows),
            float(state["max_normalized_energy_balance_residual"])),
    }
    errors = {}
    for key, (actual, expected) in checks.items():
        tolerance = max(abs(expected) * 2.0e-12, 1.0e-24 if key != "time_s" else 1.0e-15)
        errors[key] = {"ledger": actual, "checkpoint": expected,
                       "absolute_difference": abs(actual - expected), "tolerance": tolerance}
        if abs(actual - expected) > tolerance:
            raise RuntimeError(f"checkpoint continuity mismatch for {key}: {errors[key]}")

    ag, edge, _ = base._load_ag(base.GEOMETRIES["micro_200um"])
    materials = base.FastPankratzMaterials(1.0)
    enthalpy = materials.enthalpy_density_J_m3(
        np.asarray(state["temperature_K"], dtype=np.float64), ag)
    recomputed_stored = float(np.sum(enthalpy, dtype=np.float64) * (edge / 100.0) ** 3)
    ledger_stored = float(last["stored_enthalpy_J"])
    stored_tolerance = max(abs(ledger_stored) * 5.0e-12, 1.0e-20)
    errors["stored_enthalpy_J"] = {
        "ledger": ledger_stored, "checkpoint_recomputed": recomputed_stored,
        "absolute_difference": abs(ledger_stored - recomputed_stored),
        "tolerance": stored_tolerance,
    }
    if abs(ledger_stored - recomputed_stored) > stored_tolerance:
        raise RuntimeError(f"checkpoint enthalpy continuity mismatch: {errors['stored_enthalpy_J']}")

    cumulative = (recomputed_stored - float(state["initial_stored_enthalpy_J"])
                  - float(state["source_energy_J"])
                  + float(state["boundary_energy_out_J"]))
    ledger_cumulative = float(last["cumulative_energy_residual_J"])
    residual_tolerance = max(abs(ledger_cumulative) * 2.0e-10, 1.0e-20)
    errors["cumulative_energy_residual_J"] = {
        "ledger": ledger_cumulative, "checkpoint_recomputed": cumulative,
        "absolute_difference": abs(ledger_cumulative - cumulative),
        "tolerance": residual_tolerance,
    }
    if abs(ledger_cumulative - cumulative) > residual_tolerance:
        raise RuntimeError(f"checkpoint cumulative energy continuity mismatch: {errors['cumulative_energy_residual_J']}")

    series = state["series"]
    if len(series) != step + 1 or abs(float(series[-1]["time_s"]) - step * 1.0e-6) > 1.0e-15:
        raise RuntimeError("checkpoint temperature history does not end at its saved step")

    record = {"step": step, "time_s": step * 1.0e-6, "validated": True,
              "temperature_history_rows": len(series),
              "checks": errors, "ledger_rows": len(rows)}
    previous = json.loads(RESUME_JSON.read_text(encoding="utf-8")) if RESUME_JSON.exists() else []
    previous.append(record)
    _atomic_json(RESUME_JSON, previous)
    return record


def _wrapped_load_state(path, config_hash):
    state = diag.base._load_state_original_stage83(path, config_hash)
    diag.MACRO_STEPS.clear()
    diag.ACCEPTED_FVM_STEPS.clear()
    diag.NEWTON_STEPS.clear()
    diag.RAW_FVM_STEPS.clear()
    if state is None:
        _load_rows_for_resume(0)
        return None
    _load_rows_for_resume(int(state["step"]))
    validation = _validate_checkpoint_state(path, state)
    print(f"Stage 8.3 checkpoint resume verified: step {state['step']}/1000", flush=True)
    return state


def _wrapped_macro_interval(sim, t0, t1, start_values, end_values):
    global _step_started
    started = time.perf_counter()
    prior_macro_count = len(diag.MACRO_STEPS)
    prior_fvm_count = len(diag.ACCEPTED_FVM_STEPS)
    prior_newton_count = len(diag.NEWTON_STEPS)
    diag.RAW_FVM_STEPS.clear()
    result = diag._diagnostic_macro_interval(sim, t0, t1, start_values, end_values)
    row = diag.MACRO_STEPS[-1]
    row["stored_enthalpy_J"] = float(np.sum(sim.enthalpy_density_J_m3, dtype=np.float64)
                                      * sim.volume_m3)
    row["initial_stored_enthalpy_J"] = float(sim.initial_stored_enthalpy_J)
    row["source_energy_J"] = float(sim.source_energy_J)
    row["boundary_energy_out_J"] = float(sim.boundary_energy_out_J)
    row["normalized_step_energy_residual"] = abs(float(row["step_energy_residual_J"])) / max(
        abs(float(row["storage_change_step_J"])), abs(float(row["source_energy_step_J"])),
        abs(float(row["boundary_energy_out_step_J"])), 1.0e-30)
    row["wall_seconds_step"] = time.perf_counter() - started
    row["process_peak_rss_MiB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0

    if len(diag.MACRO_STEPS) != prior_macro_count + 1:
        raise RuntimeError("internal Stage 8.3 ledger row count mismatch")
    _open_append("ledger", LEDGER, row)
    for fvm_row in diag.ACCEPTED_FVM_STEPS[prior_fvm_count:]:
        _open_append("fvm", FVM_CSV, fvm_row)
    for newton_row in diag.NEWTON_STEPS[prior_newton_count:]:
        _open_append("newton", NEWTON_CSV, newton_row)

    step = int(row["macro_step"])
    if step % CHECKPOINT_STRIDE == 0:
        for stream in _streams.values():
            stream.flush()
            os.fsync(stream.fileno())
        _atomic_json(PROGRESS_JSON, {
            "stage": "8.3", "status": "RUNNING", "completed_steps": step,
            "target_steps": TOTAL_STEPS, "physical_time_s": float(t1),
            "maximum_cumulative_normalized_energy_residual": max(
                float(item["normalized_cumulative_energy_residual"])
                for item in diag.MACRO_STEPS),
            "maximum_step_normalized_energy_residual": max(
                float(item["normalized_step_energy_residual"])
                for item in diag.MACRO_STEPS),
            "elapsed_session_seconds": time.perf_counter() - _session_started,
            "peak_rss_MiB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0,
        })
    return result


def _wrapped_save_state(path, config_hash, state):
    step = int(state["step"])
    if len(diag.MACRO_STEPS) != step:
        raise RuntimeError(f"refusing checkpoint: ledger has {len(diag.MACRO_STEPS)} rows for step {step}")
    for stream in _streams.values():
        stream.flush()
        os.fsync(stream.fileno())
    result = diag.base._save_state_original_stage83(path, config_hash, state)
    global _last_checkpoint_step
    _last_checkpoint_step = step
    return result


_DETAILED_METRICS_ORIGINAL = stage8.detailed_metrics


def _all_step_metrics(sim, interface=False, detailed=True):
    # Force the already-defined Stage 8 diagnostics on every accepted macro step.
    return _DETAILED_METRICS_ORIGINAL(sim, interface=interface, detailed=True)


def _activate_instrumentation() -> None:
    diag.ACTIVE_CASE = {
        "case": "D_full_1ms", "nonlinear_rtol": NEWTON_RTOL,
        "linear_policy": "ew_safe",
        "ew_safe_initial_rtol_floor": EW_INITIAL_RTOL_FLOOR,
        "purpose": "Stage 8.3 full 1 ms validation",
    }
    base._load_state_original_stage83 = diag.stage8.base._load_state_original_stage83 \
        if hasattr(diag.stage8.base, "_load_state_original_stage83") else base._load_state
    base._save_state_original_stage83 = diag.stage8.base._save_state_original_stage83 \
        if hasattr(diag.stage8.base, "_save_state_original_stage83") else base._save_state
    diag.SOLVER_ORIGINAL = ORIGINAL_SOLVER
    base.NumbaEnthalpyFVM = diag._diagnostic_solver
    base.advance_profiled = diag._advance_with_fvm_diagnostics
    base._advance_macro_interval = _wrapped_macro_interval
    base._load_state = _wrapped_load_state
    base._save_state = _wrapped_save_state
    base._config_hash = diag._diagnostic_config_hash
    stage8.detailed_metrics = _all_step_metrics
    diag.MACRO_STEPS.clear()
    diag.ACCEPTED_FVM_STEPS.clear()
    diag.NEWTON_STEPS.clear()
    diag.RAW_FVM_STEPS.clear()


def _run_segment(max_steps: int | None, log_path: Path) -> None:
    _activate_instrumentation()
    stage8.OUT_ROOT = OUT / "transient"
    argv = ["run_stage8_cases.py", "--step-us", "1", "--boundary", "matched",
            "--scale", "micro_200um", "--output-label", LABEL]
    if max_steps is not None:
        argv.extend(["--max-steps", str(max_steps)])
    old_argv = sys.argv
    try:
        sys.argv = argv
        with log_path.open("a", encoding="utf-8") as log:
            original_stdout = sys.stdout
            sys.stdout = log
            try:
                stage8.main()
                log.flush()
                os.fsync(log.fileno())
            finally:
                sys.stdout = original_stdout
    finally:
        sys.argv = old_argv
        _close_streams(sync=True)


def _checkpoint_step() -> int:
    path = CASE_DIR / "checkpoint.npz"
    if not path.exists():
        return 0
    with np.load(path, allow_pickle=False) as data:
        return int(data["step"])


def main() -> int:
    global _session_started
    OUT.mkdir(parents=True, exist_ok=True)
    if not CASE_ROOT.exists():
        CASE_ROOT.mkdir(parents=True)
    expected = {
        "stage": "8.3", "baseline_commit": EXPECTED_COMMIT,
        "branch": EXPECTED_BRANCH, "case": "micro_200um", "grid": [100, 100, 100],
        "edge_m": 200.0e-6, "time_step_s": 1.0e-6, "total_time_s": 1.0e-3,
        "target_steps": TOTAL_STEPS, "newton_rtol": NEWTON_RTOL,
        "pcg_policy": "EW-safe", "ew_safe_first_iteration_requested_rtol_floor": EW_INITIAL_RTOL_FLOOR,
        "boundary": "matched six-face Dirichlet temperature history from ultrafine_10um",
        "interface_resistance_m2_K_W": 0.0,
        "shared_stage5_to_stage8_sources_modified": False,
    }
    if RUN_JSON.exists():
        existing = json.loads(RUN_JSON.read_text(encoding="utf-8"))
        if any(existing.get(key) != value for key, value in expected.items()):
            raise RuntimeError("现有Stage 8.3运行清单配置与本次目标不一致")
    else:
        _atomic_json(RUN_JSON, expected)

    start_commit = os.popen("git rev-parse HEAD").read().strip()
    start_branch = os.popen("git branch --show-current").read().strip()
    if start_commit != EXPECTED_COMMIT or start_branch != EXPECTED_BRANCH:
        raise RuntimeError(f"基线不匹配：{start_branch}@{start_commit}")
    _session_started = time.perf_counter()

    checkpoint = _checkpoint_step()
    if checkpoint < 500:
        print(f"Starting/resuming the isolated Stage 8.3 0–500 μs segment from step {checkpoint}.",
              flush=True)
        _run_segment(500, OUT / "segment_0_500us.log")
    else:
        print(f"Checkpoint already reached step {checkpoint}; skipping the 500 μs segment.",
              flush=True)

    checkpoint = _checkpoint_step()
    if checkpoint < TOTAL_STEPS or not (CASE_DIR / "final_field.npz").exists():
        print(f"Starting/resuming the full-history segment from step {checkpoint} to {TOTAL_STEPS}.",
              flush=True)
        _run_segment(None, OUT / "segment_500_1000us.log")
    else:
        print("A complete 1 ms checkpoint and final field already exist; rechecking the summary.",
              flush=True)
        _run_segment(None, OUT / "segment_500_1000us.log")

    final_step = _checkpoint_step()
    _atomic_json(PROGRESS_JSON, {
        "stage": "8.3", "status": "COMPUTATION_FINISHED" if final_step == TOTAL_STEPS else "INCOMPLETE",
        "completed_steps": final_step, "target_steps": TOTAL_STEPS,
        "physical_time_s": final_step * 1.0e-6,
        "elapsed_session_seconds": time.perf_counter() - _session_started,
        "peak_rss_MiB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0,
    })
    print(f"Stage 8.3 computation ended at {final_step}/{TOTAL_STEPS} steps.", flush=True)
    return 0 if final_step == TOTAL_STEPS else 2


if __name__ == "__main__":
    raise SystemExit(main())
