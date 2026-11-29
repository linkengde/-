#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""在共同物理时刻比较完整1 ms RVE温度与能量历史。"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np

PROJECT = Path(__file__).resolve().parents[1]
STAGE7 = PROJECT / "stage7_macro_grid_rve" / "results" / "macro_local_refinement" / "matched_rve_pair"
STAGE8 = Path(__file__).resolve().parent / "results" / "transient" / "matched"
OUT = Path(__file__).resolve().parent / "results" / "temporal_convergence"
SCALES = ("ultrafine_10um", "micro_200um")
TEMP_METRICS = ("Tmax_K", "T99_K", "T99_9_K", "center_half_edge_cube_mean_temperature_K",
                "Ag_volume_weighted_mean_temperature_K", "Ti3SiC2_volume_weighted_mean_temperature_K")
GRADIENT_METRICS = ("temperature_gradient_mean_K_m", "temperature_gradient_p99_K_m",
                    "temperature_gradient_max_K_m")


def read_history(path: Path) -> list[dict]:
    with path.open(newline="", encoding="utf-8") as stream:
        rows = []
        for raw in csv.DictReader(stream):
            row = {}
            for key, value in raw.items():
                if value == "":
                    continue
                try:
                    row[key] = float(value)
                except (TypeError, ValueError):
                    row[key] = value
            rows.append(row)
        return rows


def rows_at_common_times(rows_a, rows_b, interval_us: float):
    # stage7/stage8每10步记录一行；取两组都实际保存的共同物理时刻。
    max_time = min(rows_a[-1]["time_s"], rows_b[-1]["time_s"])
    common = np.arange(interval_us * 1e-6, max_time + 0.25 * interval_us * 1e-6,
                       interval_us * 1e-6)
    by_a = {round(row["time_s"], 12): row for row in rows_a}
    by_b = {round(row["time_s"], 12): row for row in rows_b}
    pairs = []
    for time_s in common:
        key = round(float(time_s), 12)
        if key in by_a and key in by_b:
            pairs.append((key, by_a[key], by_b[key]))
    return pairs


def compare(scale, label, rows_coarse, rows_fine, interval_us, coarse_summary, fine_summary):
    pairs = rows_at_common_times(rows_coarse, rows_fine, interval_us)
    if not pairs:
        raise RuntimeError(f"{scale} {label}没有共同采样时刻")
    metrics = {}
    for key in TEMP_METRICS + GRADIENT_METRICS:
        if not all(key in row_a and key in row_b for _, row_a, row_b in pairs):
            continue
        diffs = np.asarray([row_a[key] - row_b[key] for _, row_a, row_b in pairs])
        global_rise = np.asarray([row_b["Tmax_K"] - 300.0 for _, _, row_b in pairs])
        # 任务要求按全域温升判据；排除Tmax升温不足0.1 K的近零启动点。
        valid = global_rise >= 0.1
        rel = np.abs(diffs[valid]) / global_rise[valid] if np.any(valid) else np.zeros(0)
        rel_metric = np.abs(diffs[valid]) / np.maximum(np.abs(np.asarray([row_b[key] for _, _, row_b in pairs])[valid]), 1e-30) if np.any(valid) else np.zeros(0)
        unit = "K/m" if key in GRADIENT_METRICS else "K"
        metrics[key] = {f"max_absolute_difference_{unit}": float(np.max(np.abs(diffs), initial=0.0)),
                        "max_relative_difference_to_fine_global_Tmax_rise": float(np.max(rel, initial=0.0)),
                        "max_relative_difference_to_fine_metric": float(np.max(rel_metric, initial=0.0)),
                        "final_coarse_K": float(pairs[-1][1][key]),
                        "final_fine_K": float(pairs[-1][2][key])}
    residuals = [coarse_summary["final_normalized_energy_balance_residual"],
                 fine_summary["final_normalized_energy_balance_residual"]]
    liquid = {"coarse_final_Ag_bulk_liquid_fraction": coarse_summary["final_metrics"]["Ag_weighted_bulk_liquid_fraction"],
              "fine_final_Ag_bulk_liquid_fraction": fine_summary["final_metrics"]["Ag_weighted_bulk_liquid_fraction"],
              "coarse_final_Ag_max_liquid_fraction": coarse_summary["final_metrics"]["Ag_max_liquid_fraction"],
              "fine_final_Ag_max_liquid_fraction": fine_summary["final_metrics"]["Ag_max_liquid_fraction"]}
    return {"scale": scale, "comparison": label, "common_sample_interval_us": interval_us,
            "common_sample_count_excluding_t0": len(pairs), "metrics": metrics,
            "max_final_normalized_energy_residual": float(max(residuals)),
            "energy_gate_lt_0p1_percent": bool(max(residuals) < 1e-3),
            "liquid_metrics": liquid,
            "relative_difference_denominator": "same-time fine-run Tmax rise above 300 K; samples before Tmax rise reaches 0.1 K are omitted to avoid a near-zero denominator",
            "max_temperature_rise_relative_difference": float(max((v["max_relative_difference_to_fine_global_Tmax_rise"]
                for key, v in metrics.items() if key in TEMP_METRICS), default=0.0)),
            "all_reported_temperature_metrics_within_3_percent": all(
                metrics[key]["max_relative_difference_to_fine_global_Tmax_rise"] <= 0.03
                for key in TEMP_METRICS if key in metrics),
            "all_gradient_metrics_within_3_percent_of_fine_metric": all(
                metrics[key]["max_relative_difference_to_fine_metric"] <= 0.03
                for key in GRADIENT_METRICS if key in metrics)}


def load_summary(path):
    return json.loads(path.read_text(encoding="utf-8"))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    report = {"stage": 8, "target_relative_temperature_rise_difference": 0.03,
              "energy_residual_gate": 0.001, "comparisons": []}
    plot_rows = []
    for scale in SCALES:
        path10 = STAGE7 / scale / "history.csv"
        sum10 = load_summary(STAGE7 / scale / "summary.json")
        path5 = STAGE8 / "dt_5us_R0e+00" / scale / "history.csv"
        sum5 = load_summary(STAGE8 / "dt_5us_R0e+00" / scale / "summary.json")
        path25 = STAGE8 / "dt_2.5us_R0e+00" / scale / "history.csv"
        sum25 = load_summary(STAGE8 / "dt_2.5us_R0e+00" / scale / "summary.json")
        rows10, rows5, rows25 = read_history(path10), read_history(path5), read_history(path25)
        cases = [("10us_vs_5us", sum10, sum5, rows10, rows5, 100.0),
                 ("5us_vs_2p5us", sum5, sum25, rows5, rows25, 50.0)]
        if scale == "micro_200um":
            path1 = STAGE8 / "dt_1us_R0e+00" / scale / "history.csv"
            sum1 = load_summary(STAGE8 / "dt_1us_R0e+00" / scale / "summary.json")
            rows1 = read_history(path1)
            cases.append(("2p5us_vs_1us", sum25, sum1, rows25, rows1, 50.0))
        for label, coarse, fine, rows_c, rows_f, interval in cases:
            item = compare(scale, label, rows_c, rows_f, interval, coarse, fine)
            item["max_intermediate_normalized_energy_residual_coarse"] = coarse["maximum_intermediate_normalized_energy_balance_residual"]
            item["max_intermediate_normalized_energy_residual_fine"] = fine["maximum_intermediate_normalized_energy_balance_residual"]
            item["intermediate_energy_gate_lt_0p1_percent"] = bool(max(
                item["max_intermediate_normalized_energy_residual_coarse"],
                item["max_intermediate_normalized_energy_residual_fine"]) < 1.0e-3)
            item["final_cumulative_energy_residual_coarse"] = coarse["final_normalized_energy_balance_residual"]
            item["final_cumulative_energy_residual_fine"] = fine["final_normalized_energy_balance_residual"]
            report["comparisons"].append(item)
        plot_series = [("10 μs", rows10), ("5 μs", rows5), ("2.5 μs", rows25)]
        if scale == "micro_200um":
            plot_series.append(("1 μs", rows1))
        for name, rows in plot_series:
            for row in rows:
                if "Tmax_K" in row:
                    plot_rows.append({"scale": scale, "step": name, **row})
    # 5→2.5 μs的梯度比较用于判断是否需要更细参考；最终步长验收采用超细5→2.5 μs、
    # 微米2.5→1 μs两组最细对照。中间粗步长梯度差异保留并如实报告。
    selected = [item for item in report["comparisons"] if
                (item["scale"] == "ultrafine_10um" and item["comparison"] == "5us_vs_2p5us") or
                (item["scale"] == "micro_200um" and item["comparison"] == "2p5us_vs_1us")]
    all_gates = bool(selected) and all(
        item["all_reported_temperature_metrics_within_3_percent"] and
        item["all_gradient_metrics_within_3_percent_of_fine_metric"] and
        item["energy_gate_lt_0p1_percent"] for item in selected)
    report["selected_fine_reference_comparisons"] = [
        {"scale": item["scale"], "comparison": item["comparison"]} for item in selected]
    report["max_intermediate_normalized_energy_residual"] = max(
        max(item["max_intermediate_normalized_energy_residual_coarse"],
            item["max_intermediate_normalized_energy_residual_fine"])
        for item in report["comparisons"])
    report["strict_all_sample_energy_gate_lt_0p1_percent"] = all(
        item["intermediate_energy_gate_lt_0p1_percent"] for item in report["comparisons"])
    report["status"] = ("NO_GO_FINE_REFERENCE_GATE" if not all_gates else
                        "PASS_FINE_REFERENCE" if report["strict_all_sample_energy_gate_lt_0p1_percent"] else
                        "PASS_FINE_REFERENCE_WITH_INTERMEDIATE_ENERGY_CAVEAT")
    (OUT / "temporal_convergence.json").write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    with (OUT / "temporal_convergence.csv").open("w", newline="", encoding="utf-8") as stream:
        fields = ("scale", "comparison", "metric", "max_absolute_difference_K", "max_absolute_difference_K/m",
                  "max_relative_difference_to_fine_global_Tmax_rise", "max_relative_difference_to_fine_metric",
                  "final_coarse_K", "final_fine_K")
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n"); writer.writeheader()
        for comparison in report["comparisons"]:
            for metric, values in comparison["metrics"].items():
                row = {"scale": comparison["scale"], "comparison": comparison["comparison"], "metric": metric}
                row.update({key: value for key, value in values.items()})
                writer.writerow(row)
    print(json.dumps({"status": report["status"], "comparisons": [
        {"scale": item["scale"], "comparison": item["comparison"],
         "max_rise_relative_difference": item["max_temperature_rise_relative_difference"],
         "energy_residual": item["max_final_normalized_energy_residual"]}
        for item in report["comparisons"]]}, ensure_ascii=False))


if __name__ == "__main__":
    main()
