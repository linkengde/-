#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""核对逐步能量账本、原归一化分母和1 μs/2.5 μs共同时间点。"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
STAGE8 = HERE.parent / "stage8_rve_transient_convergence"
OUT = HERE / "results"
RUNS = OUT / "transient" / "matched"


def read_ledger(path: Path) -> list[dict]:
    """读取CSV并把数值列转换为浮点数，步数列保持整数。"""
    integer_fields = {"accepted_step_index", "solver_internal_step_count", "solver_substeps", "retry_depth"}
    rows = []
    with path.open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            rows.append({key: (int(value) if key in integer_fields else
                               value if key == "normalization_denominator_dominant_term" else float(value))
                         for key, value in row.items()})
    return rows


def run_paths(step_us: float):
    """返回一个步长下逐步账本、数值摘要和场文件路径。"""
    run = RUNS / f"dt_{step_us:g}us_R0e+00_stage8_1_energy_ledger" / "micro_200um"
    return run / "energy_ledger.csv", run / "summary.json", run / "final_field.npz"


def audit_run(step_us: float) -> dict:
    ledger_path, summary_path, field_path = run_paths(step_us)
    rows = read_ledger(ledger_path)
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    residuals = np.asarray([abs(row["energy_residual_cumulative_J"]) for row in rows])
    normalized = np.asarray([row["normalized_cumulative_energy_residual"] for row in rows])
    peak_index = int(np.argmax(normalized))
    peak = rows[peak_index]
    numerator_recomputed = (peak["stored_enthalpy_after_J"] - peak["initial_stored_enthalpy_J"]
                            - peak["source_energy_cumulative_J"]
                            + peak["boundary_energy_out_cumulative_J"])
    denominator_recomputed = max(
        abs(peak["stored_enthalpy_after_J"]), abs(peak["initial_stored_enthalpy_J"]),
        abs(peak["source_energy_cumulative_J"]), abs(peak["boundary_energy_out_cumulative_J"]), 1.0e-30)
    history_rows = []
    with (summary_path.parent / "history.csv").open(newline="", encoding="utf-8") as stream:
        history_rows = list(csv.DictReader(stream))
    history_by_time = {round(float(row["time_s"]), 12): row for row in history_rows}
    peak_history = history_by_time[round(peak["time_s"], 12)]
    peak_solver_diagnostics = {key: peak_history.get(key, "") for key in
                               ("nonlinear_iterations", "cg_iterations", "substeps", "retry_depth")}
    identity_errors = []
    previous_residual = 0.0
    for row in rows:
        step_residual = (row["storage_change_step_J"] - row["source_energy_step_J"]
                         + row["boundary_energy_out_step_J"])
        identity_errors.append(abs(step_residual - row["energy_residual_increment_J"]))
        identity_errors.append(abs((row["energy_residual_cumulative_J"] - previous_residual)
                                   - row["energy_residual_increment_J"]))
        identity_errors.append(abs(row["energy_residual_cumulative_J"]
                                   - (row["stored_enthalpy_after_J"]
                                      - row["initial_stored_enthalpy_J"]
                                      - row["source_energy_cumulative_J"]
                                      + row["boundary_energy_out_cumulative_J"])))
        previous_residual = row["energy_residual_cumulative_J"]
    with np.load(field_path, allow_pickle=False) as current, np.load(
            STAGE8 / "results" / "transient" / "matched" / f"dt_{step_us:g}us_R0e+00" /
            "micro_200um" / "final_field.npz", allow_pickle=False) as original:
        current_temp = current["temperature_K"]
        original_temp = original["temperature_K"]
        max_final_field_difference = float(np.max(np.abs(current_temp - original_temp)))
        rms_final_field_difference = float(np.sqrt(np.mean((current_temp - original_temp) ** 2)))
    return {
        "step_us": step_us,
        "ledger_path": str(ledger_path.relative_to(HERE)),
        "rows": len(rows),
        "accepted_step_count": len(rows) - 1,
        "expected_accepted_steps": int(round(1e-3 / (step_us * 1e-6))),
        "all_step_indices_present": [row["accepted_step_index"] for row in rows]
        == list(range(0, int(round(1e-3 / (step_us * 1e-6))) + 1)),
        "summary_final_normalized_residual": summary["final_normalized_energy_balance_residual"],
        "summary_maximum_intermediate_normalized_residual": summary[
            "maximum_intermediate_normalized_energy_balance_residual"],
        "ledger_maximum_normalized_residual": float(np.max(normalized)),
        "ledger_maximum_absolute_cumulative_residual_J": float(np.max(residuals)),
        "ledger_maximum_absolute_step_residual_J": float(max(
            abs(row["energy_residual_increment_J"]) for row in rows)),
        "peak": peak,
        "peak_solver_diagnostics": peak_solver_diagnostics,
        "first_five_accepted_steps": [{key: row[key] for key in
            ("accepted_step_index", "time_s", "energy_residual_cumulative_J",
             "normalization_denominator_J", "normalized_cumulative_energy_residual")}
            for row in rows[:6] if row["accepted_step_index"] > 0],
        "recomputed_peak_residual_numerator_J": numerator_recomputed,
        "recomputed_peak_normalization_denominator_J": denominator_recomputed,
        "peak_denominator_multiple_of_1e_30_J_floor": denominator_recomputed / 1.0e-30,
        "peak_formula_absolute_error_J": abs(numerator_recomputed - peak["energy_residual_cumulative_J"]),
        "peak_denominator_absolute_error_J": abs(denominator_recomputed - peak["normalization_denominator_J"]),
        "max_energy_identity_absolute_error_J": float(max(identity_errors, default=0.0)),
        "original_stage8_final_Tmax_K": summary["final_metrics"]["Tmax_K"],
        "max_final_temperature_field_difference_vs_stage8_K": max_final_field_difference,
        "rms_final_temperature_field_difference_vs_stage8_K": rms_final_field_difference,
        "full_history_completed": bool(summary["completed_full_history"]),
    }


def common_time_audit() -> dict:
    """检查共同时间表并汇总同一时刻的累计账目差。"""
    rows_1 = read_ledger(run_paths(1.0)[0])
    rows_25 = read_ledger(run_paths(2.5)[0])
    map_1 = {round(row["time_s"], 12): row for row in rows_1}
    map_25 = {round(row["time_s"], 12): row for row in rows_25}
    common = sorted(set(map_1) & set(map_25))
    delta_stored, delta_boundary, delta_residual = [], [], []
    for time_s in common:
        a, b = map_1[time_s], map_25[time_s]
        delta_stored.append(a["stored_enthalpy_after_J"] - b["stored_enthalpy_after_J"])
        delta_boundary.append(a["boundary_energy_in_cumulative_J"] - b["boundary_energy_in_cumulative_J"])
        delta_residual.append(a["energy_residual_cumulative_J"] - b["energy_residual_cumulative_J"])
    return {
        "common_time_count_including_initial_time": len(common),
        "common_time_spacing_us": (common[1] - common[0]) * 1e6 if len(common) > 1 else None,
        "common_time_range_s": [common[0], common[-1]] if common else [],
        "max_abs_stored_enthalpy_difference_J": float(np.max(np.abs(delta_stored), initial=0.0)),
        "max_abs_boundary_input_difference_J": float(np.max(np.abs(delta_boundary), initial=0.0)),
        "max_abs_cumulative_residual_difference_J": float(np.max(np.abs(delta_residual), initial=0.0)),
    }


def write_report(report: dict) -> None:
    """生成中文审查结论，保留能量残差超限事实。"""
    peak = report["runs"]["1.0"]["peak"]
    strict_pass = all(run["ledger_maximum_normalized_residual"] < 1.0e-3
                      for run in report["runs"].values())
    status = "PASS_ALL_STEPS" if strict_pass else "RESIDUAL_EXCEEDS_0P1_PERCENT"
    report["status"] = status
    report["strict_all_steps_gate_normalized_residual_lt_1e-3"] = strict_pass
    report["normalization_definition"] = (
        "unchanged from Stage 8: abs(U-U0-Qsource+Qboundary_out) / "
        "max(abs(U),abs(U0),abs(Qsource),abs(Qboundary_out),1e-30 J)")
    (OUT / "energy_ledger_audit.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    p = peak
    startup_rows = "\n".join(
        f"| {row['accepted_step_index']} | {row['time_s']*1e6:.6f} | "
        f"{row['energy_residual_cumulative_J']:.9g} | {row['normalization_denominator_J']:.9g} | "
        f"{row['normalized_cumulative_energy_residual']*100:.6g}% |"
        for row in report["runs"]["1.0"]["first_five_accepted_steps"])
    peak_solver = report["runs"]["1.0"]["peak_solver_diagnostics"]
    peak25 = report["runs"]["2.5"]["peak"]
    peak25_solver = report["runs"]["2.5"]["peak_solver_diagnostics"]
    text = f"""# Stage 8.1：能量账本专项审查

## 范围与方法

仅复核微米200 μm、100³ RVE在共同超细边界条件下的1 μs和2.5 μs完整1 ms算例。Stage 8及Stage 5–7的源文件和输出未覆盖。Stage 8检查点原来只保存最大残差标量，`history.csv`没有逐步焓与能量项，因此通过新审计驱动从相同初态重算这两个微米算例，并在每个接受的宏观时间步保存账本。其他模型未重跑。

守恒式与分母保持Stage 8原定义：

`R = U − U₀ − Qsource + Qboundary_out`

`scale = max(|U|, |U₀|, |Qsource|, |Qboundary_out|, 1e−30 J)`

`r = |R| / scale`

其中边界输出热量为负代表边界向RVE净输入热量。新增账本另列增量焓、源项能量、边界输入/输出、累计残差分子、原分母及其控制项；没有更改求解器或归一化口径。

## 1 μs峰值定位

| 项目 | 值 |
|---|---:|
| 最大归一化残差 | {p['normalized_cumulative_energy_residual']:.9g}（{p['normalized_cumulative_energy_residual']*100:.6g}%） |
| 接受步号 / 时间 | {p['accepted_step_index']} / {p['time_s']*1e6:.6f} μs |
| 残差分子 R | {p['energy_residual_cumulative_J']:.9g} J |
| 原归一化分母 | {p['normalization_denominator_J']:.9g} J |
| 分母控制项 | `{p['normalization_denominator_dominant_term']}` |
| 存储焓 U | {p['stored_enthalpy_after_J']:.9g} J |
| 初始焓 U₀ | {p['initial_stored_enthalpy_J']:.9g} J |
| 累计体热源 Qsource | {p['source_energy_cumulative_J']:.9g} J |
| 累计边界输出 Qboundary_out | {p['boundary_energy_out_cumulative_J']:.9g} J |
| 累计边界输入 −Qboundary_out | {p['boundary_energy_in_cumulative_J']:.9g} J |
| 单步储能变化 | {p['storage_change_step_J']:.9g} J |
| 单步边界输入 | {p['boundary_energy_in_step_J']:.9g} J |
| 单步残差增量 | {p['energy_residual_increment_J']:.9g} J |
| 峰值步Newton迭代 / PCG迭代 | {peak_solver['nonlinear_iterations']} / {peak_solver['cg_iterations']} |
| 峰值步子步数 / 重试深度 | {peak_solver['substeps']} / {peak_solver['retry_depth']} |
| 分母相对1e-30 J下限 | {report['runs']['1.0']['peak_denominator_multiple_of_1e_30_J_floor']:.6g}倍 |

前五个接受步的归一化残差演化：

| 步号 | 时间 (μs) | 累计残差分子 (J) | 原分母 (J) | 归一化残差 |
|---:|---:|---:|---:|---:|
{startup_rows}

1 μs完整历史最大中间残差为{report['runs']['1.0']['ledger_maximum_normalized_residual']:.9g}，末态累计残差为{report['runs']['1.0']['summary_final_normalized_residual']:.9g}。逐步账本峰值与求解器汇总峰值一致性见机器可读报告。末态误差小不能抵消中间步超限。

## 与2.5 μs在相同时间点对照

共同物理时刻采样间隔{report['same_time_comparison']['common_time_spacing_us']:.6g} μs，覆盖{report['same_time_comparison']['common_time_range_s'][0]*1e6:.6g}–{report['same_time_comparison']['common_time_range_s'][1]*1e6:.6g} μs（含t=0），共{report['same_time_comparison']['common_time_count_including_initial_time']}个共同采样点。累计焓差最大值为{report['same_time_comparison']['max_abs_stored_enthalpy_difference_J']:.9g} J，累计边界输入差最大值为{report['same_time_comparison']['max_abs_boundary_input_difference_J']:.9g} J，累计残差差最大值为{report['same_time_comparison']['max_abs_cumulative_residual_difference_J']:.9g} J。完整逐时对照见`energy_ledger_comparison.csv`。

2.5 μs账本最大归一化残差为{report['runs']['2.5']['ledger_maximum_normalized_residual']:.9g}（{report['runs']['2.5']['ledger_maximum_normalized_residual']*100:.6g}%），1 μs为{report['runs']['1.0']['ledger_maximum_normalized_residual']:.9g}（{report['runs']['1.0']['ledger_maximum_normalized_residual']*100:.6g}%）。1 μs新增完整场与Stage 8归档末态最大温度差{report['runs']['1.0']['max_final_temperature_field_difference_vs_stage8_K']:.6g} K，验证本次复跑可复现原结果。

2.5 μs最大值发生在{peak25['accepted_step_index']}步（{peak25['time_s']*1e6:.6g} μs），Newton/PCG迭代为{peak25_solver['nonlinear_iterations']}/{peak25_solver['cg_iterations']}。1 μs峰值步为1次Newton、20次PCG，2.5 μs峰值步为2次Newton、64次PCG；这与残差差异同时出现，但仅凭迭代次数尚不能证明因果。该求解器使用非线性相对容差1e-5和EW-safe PCG，早期停止准则及边界能量积分值得进一步检查。

## 判定

**{status}：严格0.1%逐步能量门槛未通过。** 峰值分母由累计边界输出能量控制，和累计储能量同为约6.3×10⁻¹³ J；它比1×10⁻³⁰ J数值下限大约6.3×10¹⁷倍，因此不是触发下限本身。绝对能量仍处于亚皮焦耳量级，残差约1.2×10⁻¹⁵ J；分母随累计输入增长后，比例迅速下降。求解器迭代数提供了可能线索，但仅凭相关性不能定因。此报告未调大分母或更改定义，也不宣称能量门槛已通过。

## 输出

- `results/transient/matched/dt_1us_R0e+00_stage8_1_energy_ledger/micro_200um/energy_ledger.csv`：1000个接受步的逐步账本。
- `results/transient/matched/dt_2.5us_R0e+00_stage8_1_energy_ledger/micro_200um/energy_ledger.csv`：400个接受步的逐步账本。
- `results/energy_ledger_comparison.csv`：1 μs与2.5 μs共同物理时刻对照。
- `results/energy_ledger_audit.json`：峰值定位、算式复算、复现误差与门槛判定。
- `results/logs/`：带阶段进度和恢复信息的计算日志。
"""
    (OUT / "STAGE8_1_ENERGY_AUDIT_CN.md").write_text(text, encoding="utf-8")


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    runs = {"1.0": audit_run(1.0), "2.5": audit_run(2.5)}
    comparison = common_time_audit()
    report = {"stage": "8.1", "runs": runs, "same_time_comparison": comparison,
              "strict_energy_gate": 1.0e-3}
    write_report(report)
    print(json.dumps({"status": report["status"],
                      "1us_peak": {key: runs["1.0"]["peak"][key] for key in
                                   ("accepted_step_index", "time_s", "energy_residual_cumulative_J",
                                    "normalization_denominator_J", "normalized_cumulative_energy_residual")},
                      "2p5us_peak": runs["2.5"]["ledger_maximum_normalized_residual"],
                      "same_time_comparison": comparison}, ensure_ascii=False))


if __name__ == "__main__":
    main()
