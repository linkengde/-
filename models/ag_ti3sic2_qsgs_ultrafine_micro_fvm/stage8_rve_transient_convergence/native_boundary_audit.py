#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""对同一宏观中心的10 μm与200 μm六面边界历史作逐面审计。"""
from __future__ import annotations

import csv
import json
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

PROJECT = Path(__file__).resolve().parents[1]
STAGE7 = PROJECT / "stage7_macro_grid_rve"
STAGE8 = Path(__file__).resolve().parent
OUT = STAGE8 / "results" / "native_boundary_mapping"
FACES = tuple(f"{axis}_{side}" for axis in "xyz" for side in ("low", "high"))


def load_faces():
    path = STAGE7 / "results" / "macro_local_refinement" / "fine_macro_rve_faces.csv"
    values = defaultdict(dict)
    with path.open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            key = (row["scale"], row["face"], row["mode"])
            values[key][float(row["time_s"])] = float(row["value"])
    return values


def stage8_summary(mode, scale):
    path = STAGE8 / "results" / "transient" / mode / "dt_10us_R0e+00" / scale / "summary.json"
    if not path.exists() and mode == "matched":
        case = STAGE7 / "results" / "macro_local_refinement" / "matched_rve_pair" / scale
        result = json.loads((case / "summary.json").read_text(encoding="utf-8"))
        with np.load(case / "final_field.npz", allow_pickle=False) as data:
            temperature = np.asarray(data["temperature_K"], dtype=float)
            ag = np.asarray(data["ag_fraction"], dtype=float)
        n = temperature.shape[0]; lo, hi = n // 4, 3 * n // 4
        spacing = float(result["spacing_m"])
        gradients = np.gradient(temperature, spacing, spacing, spacing, edge_order=1)
        grad_mag = np.sqrt(sum(g * g for g in gradients))
        result["final_metrics"].update({
            "center_half_edge_cube_mean_temperature_K": float(np.mean(temperature[lo:hi, lo:hi, lo:hi])),
            "Ag_volume_weighted_mean_temperature_K": float(np.sum(ag * temperature) / np.sum(ag)),
            "Ti3SiC2_volume_weighted_mean_temperature_K": float(np.sum((1 - ag) * temperature) / np.sum(1 - ag)),
            "temperature_gradient_mean_K_m": float(np.mean(grad_mag)),
            "temperature_gradient_p99_K_m": float(np.quantile(grad_mag, .99)),
            "temperature_gradient_max_K_m": float(np.max(grad_mag)),
        })
        return result
    return json.loads(path.read_text(encoding="utf-8"))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    # Stage7公共推进例程会写通用边界描述；Stage8在独立文件中修正为实际边界来源。
    native_root = STAGE8 / "results" / "transient" / "native" / "dt_10us_R0e+00"
    native_pair = json.loads((native_root / "stage8_run_summary.json").read_text(encoding="utf-8"))
    for case in native_pair["cases"]:
        case["matched_boundary_source"] = None
        case["native_scale_history_used_as_BC"] = True
        case["BC_mode"] = "all six faces prescribed own-scale area-averaged temperature; q histories are diagnostic and not applied"
        (native_root / case["scale"] / "summary.json").write_text(
            json.dumps(case, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    (native_root / "stage8_run_summary.json").write_text(json.dumps(native_pair, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    values = load_faces()
    times = np.asarray(sorted(values[("ultrafine_10um", "x_low", "temperature_K")]), dtype=float)
    rows, summary = [], {"stage": 8, "macro_mapping_center_m": {"r": 0.30e-3, "z": 5.80e-3},
        "macro_history_spacing_s": float(times[1] - times[0]),
        "temperature_is_active_boundary": True, "inward_heat_flux_is_applied": False,
        "note": "native boundary area averages are extracted at each RVE physical edge; heat flux is diagnostic only"}
    grouped = {}
    for mode in ("temperature_K", "inward_heat_flux_W_m2"):
        grouped[mode] = {}
        for scale in ("ultrafine_10um", "micro_200um"):
            face_values = np.vstack([np.asarray([values[(scale, face, mode)][float(t)] for t in times]) for face in FACES])
            grouped[mode][scale] = face_values
            summary.setdefault("native_face_history", {}).setdefault(scale, {})[mode] = {
                "face_order": list(FACES),
                "per_face_initial": {face: float(face_values[i, 0]) for i, face in enumerate(FACES)},
                "per_face_final": {face: float(face_values[i, -1]) for i, face in enumerate(FACES)},
                "per_face_min": {face: float(np.min(face_values[i])) for i, face in enumerate(FACES)},
                "per_face_max": {face: float(np.max(face_values[i])) for i, face in enumerate(FACES)},
                "six_face_mean_history_min": float(np.min(np.mean(face_values, axis=0))),
                "six_face_mean_history_max": float(np.max(np.mean(face_values, axis=0))),
                "six_face_mean_history_final": float(np.mean(face_values[:, -1])),
            }
        difference = grouped[mode]["micro_200um"] - grouped[mode]["ultrafine_10um"]
        units = "K" if mode == "temperature_K" else "W/m^2"
        summary.setdefault("native_vs_ultrafine_face_history_difference", {})[mode] = {
            "unit": units, "max_absolute_face_time_difference": float(np.max(np.abs(difference))),
            "mean_absolute_face_time_difference": float(np.mean(np.abs(difference))),
            "six_face_mean_final_difference_micro_minus_ultrafine": float(np.mean(difference[:, -1])),
            "per_face_final_difference_micro_minus_ultrafine": {face: float(difference[i, -1]) for i, face in enumerate(FACES)},
        }
        for ti, time_s in enumerate(times):
            for i, face in enumerate(FACES):
                rows.append({"time_s": float(time_s), "scale": "ultrafine_10um", "face": face,
                             "field": mode, "value": float(grouped[mode]["ultrafine_10um"][i, ti]), "units": units})
                rows.append({"time_s": float(time_s), "scale": "micro_200um", "face": face,
                             "field": mode, "value": float(grouped[mode]["micro_200um"][i, ti]), "units": units})

    matched = stage8_summary("matched", "micro_200um")
    native = stage8_summary("native", "micro_200um")
    fm, fn = matched["final_metrics"], native["final_metrics"]
    summary["micro_200um_rve_response_native_minus_matched_at_dt10us"] = {
        key: float(fn[key] - fm[key]) for key in (
            "Tmax_K", "T99_K", "T99_9_K", "center_half_edge_cube_mean_temperature_K",
            "Ag_volume_weighted_mean_temperature_K", "Ti3SiC2_volume_weighted_mean_temperature_K",
            "temperature_gradient_mean_K_m", "temperature_gradient_p99_K_m", "temperature_gradient_max_K_m")}
    summary["micro_200um_final_native_Tmax_K"] = fm_native = float(fn["Tmax_K"])
    summary["micro_200um_final_matched_Tmax_K"] = float(fm["Tmax_K"])
    summary["micro_200um_final_native_minus_matched_Tmax_K"] = fm_native - float(fm["Tmax_K"])
    (OUT / "native_boundary_mapping.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    with (OUT / "native_boundary_faces.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=("time_s", "scale", "face", "field", "value", "units"), lineterminator="\n")
        writer.writeheader(); writer.writerows(rows)

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), constrained_layout=True)
    for scale, label in (("ultrafine_10um", "10 μm native"), ("micro_200um", "200 μm native")):
        color = "#2563eb" if scale == "ultrafine_10um" else "#ea580c"
        face_t = grouped["temperature_K"][scale]
        face_q = grouped["inward_heat_flux_W_m2"][scale]
        axes[0].plot(times * 1e3, np.mean(face_t, axis=0), label=f"{label}: six-face mean", color=color, lw=2)
        axes[0].fill_between(times * 1e3, np.min(face_t, axis=0), np.max(face_t, axis=0), color=color, alpha=.15)
        axes[1].plot(times * 1e3, np.mean(face_q, axis=0), label=label, color=color, lw=2)
    axes[0].set_xlabel("Physical time (ms)"); axes[0].set_ylabel("Area-averaged face temperature (K)")
    axes[0].set_title("Native six-face temperatures"); axes[0].legend()
    axes[1].set_xlabel("Physical time (ms)"); axes[1].set_ylabel("Six-face mean inward q (W/m²)")
    axes[1].set_title("Mapped heat flux (diagnostic only)"); axes[1].legend()
    fig.savefig(OUT / "native_boundary_mapping.png", dpi=180)
    plt.close(fig)
    print(json.dumps({"status": "NATIVE_MAP_AUDITED", "rve_native_minus_matched_Tmax_K":
                      summary["micro_200um_final_native_minus_matched_Tmax_K"],
                      "max_face_temperature_history_difference_K": summary["native_vs_ultrafine_face_history_difference"]["temperature_K"]["max_absolute_face_time_difference"]}, ensure_ascii=False))


if __name__ == "__main__":
    main()
