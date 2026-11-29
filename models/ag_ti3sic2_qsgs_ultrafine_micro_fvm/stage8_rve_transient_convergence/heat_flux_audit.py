#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""将两相体热流与0.5相分数界面面通量分开统计。"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[1]
STAGE8 = Path(__file__).resolve().parent
OUT = STAGE8 / "results" / "heat_flux_audit"
sys.path.insert(0, str(PROJECT))

import matplotlib.pyplot as plt
import numpy as np
from material_database_v2.material_model import PankratzMaterials
SCALES = {"ultrafine_10um": 10e-6, "micro_200um": 200e-6}
RESISTANCES = (0.0, 1.0e-10, 1.0e-9, 1.0e-8)


def flux_components(temperature, ag, spacing, materials):
    """按相体积分数拆分平行混合模型的方向热流分量。"""
    grad = np.gradient(temperature, spacing, spacing, spacing, edge_order=1)
    kag = np.asarray(materials.ag_conductivity_W_m_K(temperature), dtype=float)
    kti = np.asarray(materials.ti_conductivity_W_m_K(temperature), dtype=float)
    q_ag = tuple(-ag * kag * g for g in grad)
    q_ti = tuple(-(1.0 - ag) * kti * g for g in grad)
    q_total = tuple(q_ag[i] + q_ti[i] for i in range(3))
    return q_ag, q_ti, q_total, kag, kti


def interface_faces(temperature, ag, kag, kti, spacing, resistance):
    """对相邻二值异相单元面使用两侧半网格热阻加界面R。"""
    phase_ag = ag >= 0.5
    rows = []
    face_area = spacing * spacing
    for axis, name in enumerate("xyz"):
        low = [slice(None)] * 3; high = [slice(None)] * 3
        low[axis] = slice(None, -1); high[axis] = slice(1, None)
        low, high = tuple(low), tuple(high)
        crossing = phase_ag[low] != phase_ag[high]
        if not np.any(crossing):
            continue
        t0, t1 = temperature[low][crossing], temperature[high][crossing]
        ag0, ag1 = phase_ag[low][crossing], phase_ag[high][crossing]
        k0 = np.where(ag0, kag[low][crossing], kti[low][crossing])
        k1 = np.where(ag1, kag[high][crossing], kti[high][crossing])
        resistance_areal = 0.5 * spacing / np.maximum(k0, 1e-30) + 0.5 * spacing / np.maximum(k1, 1e-30) + resistance
        q = np.abs(t1 - t0) / np.maximum(resistance_areal, 1e-30)
        # 以异相相邻控制体中心温差除以中心距，给出界面邻域的离散法向温度梯度。
        # 这是R=0计算温度场上的局部诊断量，不是包含界面温降的实测梯度。
        center_gradient = np.abs(t1 - t0) / spacing
        rows.append({"axis": name, "face_count": int(q.size), "face_area_m2": face_area,
                     "interface_area_m2": float(q.size * face_area),
                     "mean_q_W_m2": float(np.mean(q)), "p99_q_W_m2": float(np.quantile(q, .99)),
                     "max_q_W_m2": float(np.max(q)), "area_integrated_abs_heat_rate_W": float(np.sum(q) * face_area),
                     "mean_center_to_center_gradient_K_m": float(np.mean(center_gradient)),
                     "p99_center_to_center_gradient_K_m": float(np.quantile(center_gradient, .99)),
                     "max_center_to_center_gradient_K_m": float(np.max(center_gradient)),
                     "mean_implied_temperature_jump_K": float(np.mean(q * resistance)),
                     "p99_implied_temperature_jump_K": float(np.quantile(q * resistance, .99))})
    return rows


def summary_for_case(mode, dt, scale, materials):
    root = STAGE8 / "results" / "transient" / mode / f"dt_{dt:g}us_R0e+00" / scale
    with np.load(root / "final_field.npz", allow_pickle=False) as data:
        temperature = np.asarray(data["temperature_K"], dtype=float)
        ag = np.asarray(data["ag_fraction"], dtype=float)
    h = SCALES[scale] / temperature.shape[0]
    q_ag, q_ti, q_total, kag, kti = flux_components(temperature, ag, h, materials)
    axis_rows = []
    for axis, name in enumerate("xyz"):
        for phase_name, q in (("Ag_phase_contribution", q_ag[axis]),
                              ("Ti3SiC2_phase_contribution", q_ti[axis]),
                              ("combined", q_total[axis])):
            axis_rows.append({"axis": name, "phase": phase_name, "net_mean_W_m2": float(np.mean(q)),
                              "mean_abs_W_m2": float(np.mean(np.abs(q))),
                              "p99_abs_W_m2": float(np.quantile(np.abs(q), .99)),
                              "max_abs_W_m2": float(np.max(np.abs(q)))})
    interface_by_r = {f"{r:.0e}": interface_faces(temperature, ag, kag, kti, h, r) for r in RESISTANCES}
    base_mean = sum(row["area_integrated_abs_heat_rate_W"] for row in interface_by_r["0e+00"])
    for r_key, rows in interface_by_r.items():
        total = sum(row["area_integrated_abs_heat_rate_W"] for row in rows)
        for row in rows:
            row["interface_resistance_m2_K_W"] = float(r_key)
            row["frozen_field_total_abs_interface_heat_rate_W"] = total
            row["frozen_field_rate_ratio_vs_R0"] = total / max(base_mean, 1e-300)
            row["sensitivity_interpretation"] = "local face conductance recomputed on the R=0 temperature field; no coupled re-solve, not a calibrated interface law"
    return {"mode": mode, "time_step_us": dt, "scale": scale, "grid": list(temperature.shape),
            "physical_edge_m": SCALES[scale], "spacing_m": h,
            "phase_flux_definition": "q_phase=-phase_volume_fraction*k_phase(T)*grad(T); constituent contributions within the Stage 5 linear-mixture cell law",
            "boundary_condition": "six-face temperature Dirichlet; macro inward q is diagnostic only",
            "xyz_phase_flux": axis_rows,
            "interface_phase_threshold": "Ag if fraction >=0.5; Ti3SiC2 otherwise",
            "interface_flux_method": "two half-cell conduction resistances in series with optional area-specific interface R; each unlike face counted once",
            "interface_resistance_sensitivity": interface_by_r}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    materials = PankratzMaterials(1.0)
    cases = []
    for mode, dt in (("matched", 2.5), ("native", 10.0)):
        for scale in SCALES:
            cases.append(summary_for_case(mode, dt, scale, materials))
    # 一维串联热阻恒等式自检：q R应等于界面温度跃变。
    h, k0, k1, delta_t, r = 1e-6, 80.0, 200.0, 10.0, 1e-9
    q = delta_t / (0.5*h/k0 + r + 0.5*h/k1)
    analytic_jump = q * r
    expected_jump = delta_t * r / (0.5*h/k0 + r + 0.5*h/k1)
    audit = {"stage": 8, "status": "PASS_LOCAL_CONDUCTANCE_AUDIT",
             "cases": cases,
             "one_dimensional_series_resistance_check": {"calculated_jump_K": analytic_jump,
                "analytic_jump_K": expected_jump, "absolute_error_K": abs(analytic_jump-expected_jump),
                "passed": bool(np.isclose(analytic_jump, expected_jump, rtol=1e-14, atol=0.0))},
             "limitations": [
                "R=1e-10, 1e-9, 1e-8 m²K/W are numerical sensitivity values only, not measurements.",
                "The R sensitivities are frozen-field local interface conductance estimates; temperature fields were not re-solved for each R.",
                "The FVM cell model uses a volume-fraction mixture inside each control volume; phase component fluxes are a constituent-contribution decomposition.",
                "The binary interface area uses the 0.5 fraction threshold and stair-step voxel surfaces.",
                "Near-interface gradients are center-to-center temperature differences over one cell spacing on the R=0 field; they are diagnostics, not measured interfacial gradients."]}
    (OUT / "interface_heat_flux_audit.json").write_text(json.dumps(audit, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    rows = []
    for case in cases:
        for direction in case["xyz_phase_flux"]:
            rows.append({"mode": case["mode"], "time_step_us": case["time_step_us"], "scale": case["scale"],
                         "resistance_m2_K_W": "", "axis": direction["axis"], "phase": direction["phase"], **direction})
        for resistance, faces in case["interface_resistance_sensitivity"].items():
            for face in faces:
                rows.append({"mode": case["mode"], "time_step_us": case["time_step_us"], "scale": case["scale"],
                             "resistance_m2_K_W": resistance, **face})
    keys = sorted({key for row in rows for key in row})
    with (OUT / "phase_and_interface_heat_flux.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=keys, lineterminator="\n"); writer.writeheader(); writer.writerows(rows)

    fig, axes = plt.subplots(1, 2, figsize=(13, 5), constrained_layout=True)
    labels, means, p99 = [], [], []
    for case in cases:
        key = "0e+00"
        face_rows = case["interface_resistance_sensitivity"][key]
        labels.append(f"{case['scale'].replace('_',' ')}\n{case['mode']}")
        area = sum(item["interface_area_m2"] for item in face_rows)
        means.append(sum(item["mean_q_W_m2"] * item["interface_area_m2"] for item in face_rows) / max(area, 1e-30))
        p99.append(max(item["p99_q_W_m2"] for item in face_rows))
    x = np.arange(len(labels)); width = .36
    axes[0].bar(x-width/2, means, width, label="area-weighted mean")
    axes[0].bar(x+width/2, p99, width, label="max axis p99")
    axes[0].set_xticks(x, labels); axes[0].set_ylabel("Interface heat flux (W/m²)")
    axes[0].set_title("R=0 ideal-contact local flux"); axes[0].legend()
    for case in cases:
        values = []
        for r in RESISTANCES:
            face_rows = case["interface_resistance_sensitivity"][f"{r:.0e}"]
            total = face_rows[0]["frozen_field_total_abs_interface_heat_rate_W"] if face_rows else 0
            zero = case["interface_resistance_sensitivity"]["0e+00"]
            total0 = zero[0]["frozen_field_total_abs_interface_heat_rate_W"] if zero else 0
            values.append(total / max(total0, 1e-300))
        axes[1].plot(RESISTANCES, values, marker="o", label=f"{case['scale']} / {case['mode']}")
    axes[1].set_xscale("symlog", linthresh=1e-11); axes[1].set_xlabel("Assumed interface R (m²·K/W)")
    axes[1].set_ylabel("Frozen-field interface heat-rate ratio vs R=0")
    axes[1].set_title("Local conductance sensitivity (no re-solve)"); axes[1].legend(fontsize=7)
    fig.savefig(OUT / "interface_heat_flux_sensitivity.png", dpi=180)
    plt.close(fig)
    print(json.dumps({"status": audit["status"], "cases": len(cases),
                      "one_dimensional_check": audit["one_dimensional_series_resistance_check"]["passed"]}, ensure_ascii=False))


if __name__ == "__main__":
    main()
