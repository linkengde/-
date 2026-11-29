#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Analyze the completed/incomplete Stage 8.3 run and write its audit report."""
from __future__ import annotations

import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
CASE = OUT / "transient" / "matched" / "dt_1us_R0e+00_stage8_3_full_1ms_D" / "micro_200um"
OLD = (HERE.parent / "stage8_1_energy_audit" / "results" / "transient" / "matched"
       / "dt_2.5us_R0e+00_stage8_1_energy_ledger" / "micro_200um")
TOTAL_STEPS = 1000


def read_csv(path: Path) -> list[dict]:
    if not path.exists():
        return []
    with path.open("r", newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def number(row: dict, key: str) -> float:
    value = row.get(key, "")
    return float(value) if value not in (None, "") else math.nan


def write_csv(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    fields = list(rows[0])
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    ledger = read_csv(OUT / "macro_energy_ledger.csv")
    history = read_csv(CASE / "history.csv")
    resume = json.loads((OUT / "resume_validation.json").read_text(encoding="utf-8")) \
        if (OUT / "resume_validation.json").exists() else []
    summary_path = CASE / "summary.json"
    summary = json.loads(summary_path.read_text(encoding="utf-8")) if summary_path.exists() else {}
    progress_path = OUT / "run_progress.json"
    progress = json.loads(progress_path.read_text(encoding="utf-8")) \
        if progress_path.exists() else {}

    completed = int(summary.get("completed_steps", progress.get("completed_steps", 0)))
    full = completed == TOTAL_STEPS and bool(summary.get("completed_full_history", False))
    if not full:
        verdict = "INCOMPLETE"
    else:
        verdict = "PASS"

    step_residuals = [number(row, "normalized_step_energy_residual") for row in ledger]
    cumulative_residuals = [number(row, "normalized_cumulative_energy_residual") for row in ledger]
    fvm_identity = [number(row, "R_FVM_vs_ledger_relative_difference") for row in ledger]
    fvm_terms_identity = [number(row, "R_FVM_integrated_terms_vs_ledger_relative_difference")
                          for row in ledger]
    gates = {
        "all_1000_steps_completed": full,
        "ledger_has_one_row_per_accepted_step": len(ledger) == completed,
        "all_step_energy_residuals_below_0p1_percent": bool(
            step_residuals and all(math.isfinite(x) and x < 1.0e-3 for x in step_residuals)),
        "all_cumulative_energy_residuals_below_0p1_percent": bool(
            cumulative_residuals and all(math.isfinite(x) and x < 1.0e-3
                                          for x in cumulative_residuals)),
        "maximum_FVM_direct_integral_vs_ledger_relative_difference_below_0p1_percent": bool(
            fvm_identity and max(fvm_identity) < 1.0e-3),
        "maximum_FVM_integrated_terms_vs_ledger_relative_difference_below_0p1_percent": bool(
            fvm_terms_identity and max(fvm_terms_identity) < 1.0e-3),
        "maximum_direct_FVM_vs_integrated_terms_identity_error_below_1e-12": bool(
            [number(row, "R_FVM_vs_integrated_terms_relative_difference") for row in ledger]
            and max(number(row, "R_FVM_vs_integrated_terms_relative_difference")
                    for row in ledger) < 1.0e-12),
        "checkpoint_resume_continuity_verified_at_500": any(
            int(row.get("step", -1)) == 500 and row.get("validated") for row in resume),
    }

    final_field_comparison = {"available": False}
    new_field_path = CASE / "final_field.npz"
    old_field_path = OLD / "final_field.npz"
    if new_field_path.exists() and old_field_path.exists():
        with np.load(new_field_path, allow_pickle=False) as new, np.load(
                old_field_path, allow_pickle=False) as old:
            new_t = np.asarray(new["temperature_K"], dtype=np.float64)
            old_t = np.asarray(old["temperature_K"], dtype=np.float64)
            if new_t.shape != old_t.shape:
                raise ValueError(f"final temperature shape mismatch: {new_t.shape} vs {old_t.shape}")
            delta = new_t - old_t
            final_field_comparison = {
                "available": True, "time_s": 1.0e-3, "grid_shape": list(new_t.shape),
                "max_abs_temperature_difference_K": float(np.max(np.abs(delta))),
                "rms_temperature_difference_K": float(np.sqrt(np.mean(delta * delta))),
                "p99_abs_temperature_difference_K": float(np.quantile(np.abs(delta), 0.99)),
                "new_Tmax_K": float(np.max(new_t)), "stage8_1_Tmax_K": float(np.max(old_t)),
            }

    old_history = read_csv(OLD / "history.csv")
    old_by_time = {round(number(row, "time_s") * 1e9): row for row in old_history
                   if math.isfinite(number(row, "time_s"))}
    new_by_time = {round(number(row, "time_s") * 1e9): row for row in history
                   if math.isfinite(number(row, "time_s"))}
    common = sorted(set(old_by_time) & set(new_by_time))
    common_rows = []
    metric_fields = ["Tmax_K", "T99_K", "T99_9_K", "Ag_volume_weighted_mean_temperature_K",
                     "Ti3SiC2_volume_weighted_mean_temperature_K",
                     "temperature_gradient_p99_K_m", "temperature_gradient_max_K_m"]
    for time_ns in common:
        old_row, new_row = old_by_time[time_ns], new_by_time[time_ns]
        row = {"time_s": time_ns * 1e-9}
        for field in metric_fields:
            old_value, new_value = number(old_row, field), number(new_row, field)
            row[f"stage8_1_2.5us_{field}"] = "" if not math.isfinite(old_value) else old_value
            row[f"stage8_3_1us_{field}"] = "" if not math.isfinite(new_value) else new_value
            row[f"difference_{field}"] = ("" if not (math.isfinite(old_value) and math.isfinite(new_value))
                                           else new_value - old_value)
        common_rows.append(row)
    write_csv(OUT / "temperature_common_time_comparison.csv", common_rows)

    metrics = summary.get("final_metrics", {})
    old_metrics = json.loads((OLD / "summary.json").read_text(encoding="utf-8")) \
        .get("final_metrics", {}) if (OLD / "summary.json").exists() else {}
    old_tmax = float(old_metrics.get("Tmax_K", math.nan))
    new_tmax = float(metrics.get("Tmax_K", math.nan))
    initial_t = 300.0
    rise_difference_pct = (abs((new_tmax - initial_t) - (old_tmax - initial_t))
                           / max(abs(old_tmax - initial_t), 1.0e-30) * 100.0)
    old_grad = float(old_metrics.get("temperature_gradient_p99_K_m", math.nan))
    new_grad = float(metrics.get("temperature_gradient_p99_K_m", math.nan))
    grad_difference_pct = (abs(new_grad - old_grad) / max(abs(old_grad), 1.0e-30) * 100.0)
    gates["Tmax_temperature_rise_diff_vs_stage8_1_below_3_percent"] = bool(
        math.isfinite(rise_difference_pct) and rise_difference_pct < 3.0)
    gates["temperature_gradient_P99_diff_vs_stage8_1_below_3_percent"] = bool(
        math.isfinite(grad_difference_pct) and grad_difference_pct < 3.0)

    temperature_checks = {"finite": False, "minimum_K": math.nan, "maximum_K": math.nan,
                          "liquid_fraction_finite_and_bounded": False}
    if new_field_path.exists():
        with np.load(new_field_path, allow_pickle=False) as data:
            temperature = np.asarray(data["temperature_K"], dtype=np.float64)
            liquid = np.asarray(data["liquid_fraction"], dtype=np.float64)
        temperature_checks = {
            "finite": bool(np.all(np.isfinite(temperature))),
            "minimum_K": float(np.min(temperature)), "maximum_K": float(np.max(temperature)),
            "liquid_fraction_finite_and_bounded": bool(np.all(np.isfinite(liquid))
                and float(np.min(liquid)) >= -1.0e-12 and float(np.max(liquid)) <= 1.0 + 1.0e-12),
            "Ag_max_liquid_fraction": float(metrics.get("Ag_max_liquid_fraction", math.nan)),
            "Ag_weighted_bulk_liquid_fraction": float(
                metrics.get("Ag_weighted_bulk_liquid_fraction", math.nan)),
            "temperature_gradient_P99_K_m": float(
                metrics.get("temperature_gradient_p99_K_m", math.nan)),
        }
    gates["temperature_and_gradient_finite"] = bool(
        temperature_checks["finite"] and math.isfinite(temperature_checks["temperature_gradient_P99_K_m"]))
    gates["temperature_above_solver_lower_bound_100_K"] = bool(
        temperature_checks["finite"] and temperature_checks["minimum_K"] >= 100.0)
    gates["liquid_fraction_in_physical_range"] = bool(
        temperature_checks["liquid_fraction_finite_and_bounded"])

    if (CASE / "history.csv").exists():
        (OUT / "temperature_history.csv").write_bytes((CASE / "history.csv").read_bytes())

    if full and not all(gates.values()):
        verdict = "FAIL"

    max_macro_step = max((int(float(row["macro_step"])) for row in ledger), default=0)
    totals = {
        "macro_steps": len(ledger), "maximum_step_normalized_energy_residual":
            max(step_residuals, default=math.nan),
        "maximum_cumulative_normalized_energy_residual": max(cumulative_residuals, default=math.nan),
        "maximum_R_FVM_vs_ledger_relative_difference": max(fvm_identity, default=math.nan),
        "maximum_R_FVM_integrated_terms_vs_ledger_relative_difference":
            max(fvm_terms_identity, default=math.nan),
        "maximum_R_FVM_vs_integrated_terms_relative_difference": max(
            (number(row, "R_FVM_vs_integrated_terms_relative_difference") for row in ledger),
            default=math.nan),
        "Newton_iterations_total": int(sum(number(row, "Newton_iterations_total") for row in ledger
                                            if math.isfinite(number(row, "Newton_iterations_total")))),
        "PCG_iterations_total": int(sum(number(row, "PCG_iterations_total") for row in ledger
                                         if math.isfinite(number(row, "PCG_iterations_total")))),
        "maximum_PCG_actual_relative_residual": max(
            (number(row, "max_PCG_actual_relative_residual") for row in ledger), default=math.nan),
        "maximum_reported_nonlinear_relative_residual": max(
            (number(row, "maximum_reported_nonlinear_relative_residual") for row in ledger), default=math.nan),
        "maximum_step_wall_seconds": max((number(row, "wall_seconds_step") for row in ledger), default=math.nan),
        "measured_peak_RSS_MiB": max((number(row, "process_peak_rss_MiB") for row in ledger), default=math.nan),
        "Stage8_summary_elapsed_wall_seconds": float(summary.get("elapsed_wall_seconds", math.nan)),
        "Stage8_summary_peak_RSS_MiB": float(summary.get("process_peak_rss_MiB", math.nan)),
    }

    report_data = {
        "stage": "8.3", "verdict": verdict, "completed_steps": completed,
        "completed_time_s": float(summary.get("physical_time_s", completed * 1.0e-6)),
        "target_time_s": 1.0e-3, "gates": gates, "energy": totals,
        "final_metrics": metrics, "temperature_checks": temperature_checks,
        "comparison_with_stage8_1_2p5us": {
            "common_scalar_history_rows": len(common_rows),
            "common_time_step_s": 5.0e-6,
            "Tmax_rise_difference_percent": rise_difference_pct,
            "temperature_gradient_P99_difference_percent": grad_difference_pct,
            "full_temperature_field_comparison_at_final_1ms": final_field_comparison,
            "limitation": "Stage 8.1 archive contains full field only at 1 ms; at intermediate shared times only scalar history is compared.",
        },
        "checkpoint_resume": resume,
        "configuration": json.loads((OUT / "run_manifest.json").read_text(encoding="utf-8"))
            if (OUT / "run_manifest.json").exists() else {},
        "stage8_summary": summary,
        "known_interpretation_limit": "This is solid-state/enthalpy-model numerical validation under the archived synthetic matched boundary. It is not a calibrated arc or welding prediction.",
    }
    (OUT / "stage8_3_summary.json").write_text(
        json.dumps(report_data, ensure_ascii=False, indent=2, allow_nan=True) + "\n", encoding="utf-8")

    report = [
        "# Stage 8.3：微米RVE完整 1 ms 能量守恒验收",
        "",
        f"**结论：{verdict}**",
        "",
        f"- 完成步数：{completed}/{TOTAL_STEPS}；末态物理时间：{report_data['completed_time_s']:.9g} s。",
        f"- 最大逐步归一化能量残差：{totals['maximum_step_normalized_energy_residual']:.9g} "
        f"（{totals['maximum_step_normalized_energy_residual'] * 100:.6g}%）。",
        f"- 最大累计归一化能量残差：{totals['maximum_cumulative_normalized_energy_residual']:.9g} "
        f"（{totals['maximum_cumulative_normalized_energy_residual'] * 100:.6g}%）。",
        f"- FVM直接积分与能量账本的最大相对差："
        f"{totals['maximum_R_FVM_vs_ledger_relative_difference']:.9g} "
        f"（{totals['maximum_R_FVM_vs_ledger_relative_difference'] * 100:.6g}%）；"
        f"FVM积分与单元项重构的相对差："
        f"{totals['maximum_R_FVM_vs_integrated_terms_relative_difference']:.9g}。",
        f"- Newton / PCG总迭代数：{totals['Newton_iterations_total']} / {totals['PCG_iterations_total']}。",
        f"- 最长单步耗时：{totals['maximum_step_wall_seconds']:.6g} s；进程峰值RSS："
        f"{totals['measured_peak_RSS_MiB']:.3f} MiB。",
        f"- 1 μs与Stage 8.1的2.5 μs末态温升差：{rise_difference_pct:.6g}%；"
        f"温度梯度P99差：{grad_difference_pct:.6g}%。",
        "",
        "## 验收门槛",
        "",
    ]
    report.extend(f"- {'通过' if passed else '未通过'}：{name}" for name, passed in gates.items())
    report.extend([
        "", "## 温度场与液相率", "",
        f"- 末态 Tmax：{metrics.get('Tmax_K', math.nan):.9g} K；T99：{metrics.get('T99_K', math.nan):.9g} K。",
        f"- Ag最大液相率：{metrics.get('Ag_max_liquid_fraction', math.nan):.9g}；"
        f"Ag体积加权液相率：{metrics.get('Ag_weighted_bulk_liquid_fraction', math.nan):.9g}。",
        f"- Stage 8.1在1 ms保存了完整场，因此该共同时间点温度场最大绝对差为："
        f"{final_field_comparison.get('max_abs_temperature_difference_K', math.nan):.9g} K，"
        f"RMS差为{final_field_comparison.get('rms_temperature_difference_K', math.nan):.9g} K。",
        "- Stage 8.1未保存中间时刻完整温度场；中间共同时间点仅比较归档标量历史（约每5 μs）。",
        "",
        "## 解释范围", "",
        "该算例检查微米RVE在Stage 8.1相同合成匹配边界下的固态/焓法数值闭合，不等于真实电弧热源校准，也没有验证液态Ag流动或触头熔焊预测。",
        "",
        "## 文件", "",
        "- `macro_energy_ledger.csv`：逐宏观时间步能量、归一化残差和运行耗时。",
        "- `fvm_substep_diagnostics.csv`、`newton_pcg_diagnostics.csv`：离散残差及PCG/Newton实际诊断。",
        "- `temperature_common_time_comparison.csv`：与Stage 8.1共同时间点标量历史对比。",
        "- `resume_validation.json`：检查点恢复时的源能、边界能、焓与累计残差连续性核对。",
        "- `transient/.../micro_200um/final_field.npz`：末态温度、Ag相分数及液相率。",
        "",
    ])
    (OUT / "STAGE8_3_REPORT_CN.md").write_text("\n".join(report), encoding="utf-8")

    checksum_paths = [path for path in OUT.rglob("*") if path.is_file()
                      and path.name != "SHA256SUMS.txt"]
    lines = [f"{sha256(path)}  {path.relative_to(OUT).as_posix()}"
             for path in sorted(checksum_paths)]
    (OUT / "SHA256SUMS.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Stage 8.3 verdict: {verdict}")
    return 0 if verdict == "PASS" else 2 if verdict == "FAIL" else 3


if __name__ == "__main__":
    raise SystemExit(main())
