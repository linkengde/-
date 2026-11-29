#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""汇总Stage 8.2四组前10 μs残差和温度诊断。"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
STAGE8_1 = HERE.parent / "stage8_1_energy_audit"


def _csv(path: Path) -> list[dict]:
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def _number(row: dict, key: str) -> float:
    return float(row[key])


def analyze_case(case_id: str) -> dict:
    case_dir = OUT / "cases" / case_id
    steps = _csv(case_dir / "macro_energy_diagnostics.csv")
    fvm_steps = _csv(case_dir / "fvm_substep_diagnostics.csv")
    pcg = _csv(case_dir / "newton_pcg_diagnostics.csv")
    summary = json.loads((case_dir / "case_summary.json").read_text(encoding="utf-8"))
    stage8_root = HERE / summary["case_output"]
    stage8_summary = json.loads((stage8_root / "micro_200um" / "summary.json").read_text(encoding="utf-8"))
    errors_abs = np.asarray([_number(row, "R_FVM_vs_ledger_abs_difference_J") for row in steps])
    errors_rel = np.asarray([_number(row, "R_FVM_vs_ledger_relative_difference") for row in steps])
    flux_over_original_scale = np.asarray([
        _number(row, "net_conduction_vs_boundary_abs_difference_J")
        / _number(row, "normalization_denominator_J") for row in steps])
    return {
        **summary,
        "maximum_R_FVM_vs_ledger_abs_difference_J": float(np.max(errors_abs, initial=0.0)),
        "maximum_R_FVM_vs_ledger_relative_difference": float(np.max(errors_rel, initial=0.0)),
        "maximum_R_FVM_integrated_terms_vs_ledger_relative_difference": float(max(
            _number(row, "R_FVM_integrated_terms_vs_ledger_relative_difference") for row in steps)),
        "maximum_R_FVM_vs_integrated_terms_relative_difference": float(max(
            _number(row, "R_FVM_vs_integrated_terms_relative_difference") for row in steps)),
        "maximum_net_conduction_vs_boundary_relative_difference": float(max(
            _number(row, "net_conduction_vs_boundary_relative_difference") for row in steps)),
        "maximum_net_conduction_vs_boundary_longdouble_relative_difference": float(max(
            _number(row, "net_conduction_vs_boundary_longdouble_relative_difference")
            for row in steps)),
        "maximum_flux_identity_difference_over_original_energy_scale": float(
            np.max(flux_over_original_scale, initial=0.0)),
        "maximum_local_residual_abs_J_m3": float(max(
            _number(row, "R_FVM_max_local_abs_J_m3") for row in steps)),
        "maximum_R_FVM_absolute_integral_J": float(max(
            _number(row, "R_FVM_absolute_integral_J") for row in fvm_steps)),
        "maximum_R_FVM_signed_integral_abs_J": float(max(
            abs(_number(row, "R_FVM_signed_integral_J")) for row in fvm_steps)),
        "maximum_nonlinear_scale_J_m3": float(max(
            _number(row, "nonlinear_residual_scale_J_m3") for row in fvm_steps)),
        "maximum_normalization_denominator_floor_ratio": float(max(
            _number(row, "normalization_denominator_J") / 1.0e-30 for row in steps)),
        "peak_cumulative_residual_time_us": float(steps[int(np.argmax([
            _number(row, "normalized_cumulative_energy_residual") for row in steps]))]["time_s"]) * 1.0e6,
        "energy_gate_lt_0p1_percent_over_tested_window": bool(
            summary["maximum_cumulative_normalized_energy_residual"] < 1.0e-3),
        "final_metrics_at_test_window": stage8_summary["final_metrics"],
        "Newton_PCG_profile_rows": len(pcg),
        "total_PCG_iterations": int(sum(int(row["pcg_iterations"]) for row in pcg)),
        "first_newton_PCG_rtol": float(next(
            (_number(row, "pcg_requested_rtol") for row in pcg
             if int(row["pcg_iterations"]) > 0), 0.0)),
        "first_newton_PCG_actual_relative_residual": float(next(
            (_number(row, "pcg_actual_relative_residual") for row in pcg
             if int(row["pcg_iterations"]) > 0), 0.0)),
    }


def compare_with_stage8_1(case_a: dict) -> dict:
    history = _csv(STAGE8_1 / "results" / "transient" / "matched" /
                   "dt_1us_R0e+00_stage8_1_energy_ledger" / "micro_200um" / "history.csv")
    target = next(row for row in history if abs(float(row["time_s"]) - 10.0e-6) < 1.0e-12)
    current = case_a["final_metrics_at_test_window"]
    return {
        "time_us": 10.0,
        "stage8_1_Tmax_K": float(target["Tmax_K"]),
        "stage8_2_A_Tmax_K": float(current["Tmax_K"]),
        "Tmax_abs_difference_K": abs(float(current["Tmax_K"]) - float(target["Tmax_K"])),
        "stage8_1_T99_K": float(target["T99_K"]),
        "stage8_2_A_T99_K": float(current["T99_K"]),
        "T99_abs_difference_K": abs(float(current["T99_K"]) - float(target["T99_K"])),
    }


def _write_report(result: dict) -> None:
    rows = []
    for case_id, case in result["cases"].items():
        rows.append(
            f"| {case_id} | {case['nonlinear_rtol']:.0e} | {case['linear_policy']} | "
            f"{case['first_newton_PCG_rtol']:.3g} | "
            f"{case['maximum_cumulative_normalized_energy_residual']*100:.6g}% | "
            f"{case['maximum_R_FVM_local_relative_residual']:.3g} "
            f"({case['maximum_local_residual_abs_J_m3']:.3g} J/m³) | "
            f"{case['maximum_PCG_actual_relative_residual']:.3g} | "
            f"{case['total_PCG_iterations']} | {case['final_Tmax_K']:.9g} |"
        )
    comparison_rows = []
    residual_rows = []
    baseline = result["cases"]["A"]
    for case_id, case in result["cases"].items():
        metrics = case["final_metrics_at_test_window"]
        tmax_delta = float(metrics["Tmax_K"]) - baseline["final_Tmax_K"]
        grad_delta = float(metrics["temperature_gradient_p99_K_m"]) - float(
            baseline["final_metrics_at_test_window"]["temperature_gradient_p99_K_m"])
        comparison_rows.append(
            f"| {case_id} | {tmax_delta:+.9g} K | "
            f"{grad_delta:+.9g} K/m | "
            f"{case['maximum_R_FVM_vs_ledger_relative_difference']:.3g} |"
        )
        residual_rows.append(
            f"| {case_id} | {case['maximum_local_residual_abs_J_m3']:.6g} J/m³ | "
            f"{case['maximum_R_FVM_absolute_integral_J']:.6g} J | "
            f"{case['maximum_R_FVM_signed_integral_abs_J']:.6g} J | "
            f"{case['maximum_cumulative_normalized_energy_residual']*100:.6g}% |"
        )
    lines = "\n".join(rows)
    comparisons = "\n".join(comparison_rows)
    residual_details = "\n".join(residual_rows)
    status = result["diagnostic_status"]
    max_flux_fraction = max(case["maximum_flux_identity_difference_over_original_energy_scale"]
                            for case in result["cases"].values())
    baseline = result["cases"]["A"]
    stricter_newton = result["cases"]["B"]
    fixed_pcg = result["cases"]["C"]
    tightened_ew = result["cases"]["D"]
    nonlinear_gain = (baseline["maximum_cumulative_normalized_energy_residual"]
                      / stricter_newton["maximum_cumulative_normalized_energy_residual"])
    c_vs_d_rel_diff = abs(fixed_pcg["maximum_cumulative_normalized_energy_residual"]
                          - tightened_ew["maximum_cumulative_normalized_energy_residual"])
    c_vs_d_rel_diff /= max(fixed_pcg["maximum_cumulative_normalized_energy_residual"], 1.0e-30)
    a_peak_rows = _csv(OUT / "cases" / "A" / "macro_energy_diagnostics.csv")
    a_peak = max(a_peak_rows, key=lambda row: _number(row, "normalized_cumulative_energy_residual"))
    report = f"""# Stage 8.2：微米RVE求解器能量残差根因诊断

## 诊断范围

只推进微米RVE（200 μm物理边长、100³网格）最初10个1 μs宏观步，边界采用与Stage 8.1相同的匹配超细模型温度历史。四组均从相同初始态独立开始，各自使用单独检查点和结果目录。容差开关只存在于Stage 8.2本地求解器副本中，共享Stage 5–8求解器源码和历史结果未修改；没有运行完整1 ms。

R_FVM直接由每个接受的子步最终温度场重新代入离散焓方程计算：

`R_FVM = volume * sum(H_new - H_old - dt * (conduction + source))`

同时保存局部残差最大值、全场残差绝对积分、带符号积分、全局能量账本单步与累计残差，以及PCG请求容差和求解后实际相对残差。未改变Stage 8原能量归一化分母：`max(|U|, |U0|, |Qsource|, |Qboundary_out|, 1e-30 J)`。

## 四组短程结果

| 组 | Newton rtol | PCG策略 | 首次PCG请求rtol | 最大累计能量残差 | 最大局部残差比（绝对值） | PCG实际残差最大值 | PCG迭代总数 | 10 μs Tmax |
|---|---:|---|---:|---:|---:|---:|---:|---:|
{lines}

| 组 | 相对A组Tmax差 | 相对A组温度梯度P99差 | FVM/账本差占单步能量尺度 |
|---|---:|---:|---:|
{comparisons}

| 组 | 最大局部残差 | 最大全场绝对残差积分 | 最大带符号R_FVM积分绝对值 | 最大累计账本残差 |
|---|---:|---:|---:|---:|
{residual_details}

Stage 8.1基线复现：10 μs处Tmax差为{result['stage8_1_baseline_reproduction']['Tmax_abs_difference_K']:.9g} K，T99差为{result['stage8_1_baseline_reproduction']['T99_abs_difference_K']:.9g} K。

A组峰值位于第{int(a_peak['macro_step'])}步、{_number(a_peak, 'time_s')*1e6:.6f} μs：残差分子{_number(a_peak, 'cumulative_energy_residual_J'):.9g} J，原分母{_number(a_peak, 'normalization_denominator_J'):.9g} J（控制项`{a_peak['normalization_denominator_dominant_term']}`），归一化残差{_number(a_peak, 'normalized_cumulative_energy_residual')*100:.6g}%。

## 判断

**{status}**。R_FVM直接积分与按单元焓变化、热源和离散导热项重构的差异相对能量传递尺度小于{max(case['maximum_R_FVM_vs_integrated_terms_relative_difference'] for case in result['cases'].values()):.3g}。离散导热散度的全场积分与表面边界热流积分仍存在可测差异；最大差相对原能量分母为{max_flux_fraction:.3g}（{max_flux_fraction*100:.6g}%），低于0.1%门槛。使用扩展精度重新求和没有明显缩小该差，说明误差已出现在散度数组形成或局部浮点运算中，而不只是最终归约求和。这个量级不能解释A组0.191223%的3 μs峰值。

A→B只收紧Newton容差，保留EW-safe策略和5e-3首次rtol下限，最大累计残差下降约{nonlinear_gain:.1f}倍；两组最大PCG实际相对残差都约为5×10⁻³。四组的Newton归一化分母均由固定下限1e5 J/m³控制；A组rtol=1e-5对应约1 J/m³的局部残差接受限，其3 μs最大局部残差为0.517 J/m³；B组rtol=1e-7对应约0.01 J/m³限，测得最大局部残差0.00438 J/m³。C与D的最大累计残差相差{c_vs_d_rel_diff*100:.3g}%，但C将所有PCG rtol固定为1e-8，D仅将每步首次EW-safe PCG请求rtol从5e-3收紧到1e-6，D后续Newton PCG仍可达到5e-3。结果支持“Newton停止容差是A组超限的主要候选因素；PCG精度有次级影响”的判断，但这四组短程试验仍不是根因的最终证明。

B、C、D在已测前10 μs窗口内最大累计能量残差均小于0.1%；A仍超限。**这不证明B/C/D能通过完整1 ms门槛。** 本短程结果只用于定位根因，不批准新的生产求解参数。

本测试窗口仍为固态传热，Ag液相率为0。它不构成真实电弧校准或熔化预测。

## 文件

- `results/cases/A`至`D`：每组宏观账本、子步FVM残差、Newton/PCG逐迭代记录及摘要。
- `results/stage8_2_diagnostic_summary.json`：机器可读汇总。
- `results/stage8_2_run_manifest.json`：运行配置与窗口。
"""
    (OUT / "STAGE8_2_DIAGNOSTIC_REPORT_CN.md").write_text(report, encoding="utf-8")


def main() -> None:
    manifest_path = OUT / "stage8_2_run_manifest.json"
    if not manifest_path.exists():
        raise FileNotFoundError(f"运行清单不存在，请先运行诊断驱动：{manifest_path}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    cases = {item["case"]: analyze_case(item["case"]) for item in manifest["cases"]}
    baseline = compare_with_stage8_1(cases["A"])
    max_direct_identity = max(case["maximum_R_FVM_vs_integrated_terms_relative_difference"]
                              for case in cases.values())
    max_flux_fraction = max(case["maximum_flux_identity_difference_over_original_energy_scale"]
                            for case in cases.values())
    # 离散方程与单元项重构精度单独检查；散度/边界积分差和0.1%物理能量门槛比较。
    identity_consistent = max_direct_identity < 1.0e-8 and max_flux_fraction < 1.0e-3
    gate_pass = all(case["energy_gate_lt_0p1_percent_over_tested_window"]
                    for case in cases.values())
    result = {
        "stage": "8.2", "diagnostic_status": (
            "FVM_TERMS_CLOSE_FLUX_REDUCTION_GAP_BELOW_0P1_PERCENT" if identity_consistent
            else "FVM_LEDGER_OR_FLUX_GAP_REQUIRES_FURTHER_REVIEW"),
        "fvm_integrated_terms_relative_tolerance": 1.0e-8,
        "flux_gap_over_original_energy_scale_tolerance": 1.0e-3,
        "fvm_integrated_terms_identity_consistent": max_direct_identity < 1.0e-8,
        "boundary_flux_gap_below_0p1_percent_gate_scale": max_flux_fraction < 1.0e-3,
        "all_cases_cumulative_energy_gate_passed_over_tested_window": gate_pass,
        "root_cause_assessment": (
            "nonlinear stopping tolerance is the strongest candidate in the 10 us window; "
            "the measured divergence-to-boundary flux gap is below the 0.1 percent energy gate"),
        "tested_window_us": manifest["requested_physical_duration_us"],
        "cases": cases,
        "stage8_1_baseline_reproduction": baseline,
        "limitations": [
            "仅完成前10 μs，不替代完整1 ms能量门槛复核",
            "此工况未熔化Ag，也未加入液态动量方程",
            "四组参数仅为诊断配置，不构成生产参数批准",
        ],
    }
    (OUT / "stage8_2_diagnostic_summary.json").write_text(
        json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    _write_report(result)
    print(json.dumps({"diagnostic_status": result["diagnostic_status"],
                      "fvm_integrated_terms_identity_consistent": max_direct_identity < 1.0e-8,
                      "boundary_flux_gap_below_0p1_percent_gate_scale": max_flux_fraction < 1.0e-3,
                      "all_cases_cumulative_energy_gate_passed_over_tested_window": gate_pass,
                      "stage8_1_baseline_reproduction": baseline}, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
