#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""轴对称均质宏观数值验证、网格对照及可恢复的单向RVE边界提取。"""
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
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent
sys.path[:0] = [str(HERE), str(PROJECT / "material_database_v2")]
from axisymmetric_enthalpy import AxisymmetricEnthalpyFVM, RVEConductivityTable
from conservative_face_mapping import area_average_rve_face_history
from material_model import PankratzMaterials

OUT = HERE / "results" / "axisymmetric_validation"
RVE_TABLE = HERE / "HIGH_TEMPERATURE_EFFECTIVE_CONDUCTIVITY.csv"


def _atomic_npz(path: Path, **arrays):
    """写入临时npz并原子替换，避免环境中断留下半个检查点。"""
    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("wb") as stream:
        np.savez_compressed(stream, **arrays)
        stream.flush()
        os.fsync(stream.fileno())
    os.replace(tmp, path)


def _write_vti(path: Path, model: AxisymmetricEnthalpyFVM, field: np.ndarray):
    """输出以r为x、z为z的二维ImageData VTI单元场。"""
    values = np.asarray(field, dtype=float).T.ravel(order="C")
    payload = " ".join(f"{x:.12g}" for x in values)
    text = f'''<?xml version="1.0"?>
<VTKFile type="ImageData" version="1.0" byte_order="LittleEndian">
 <ImageData WholeExtent="0 {model.nr} 0 1 0 {model.nz}" Origin="0 0 0" Spacing="{model.dr:.12g} 1 {model.dz:.12g}">
  <Piece Extent="0 {model.nr} 0 1 0 {model.nz}">
   <CellData Scalars="temperature_K"><DataArray type="Float64" Name="temperature_K" format="ascii">{payload}</DataArray></CellData>
   <PointData/>
  </Piece>
 </ImageData>
</VTKFile>
'''
    path.write_text(text, encoding="utf-8")


def _map_one_state(model: AxisymmetricEnthalpyFVM, temperature: np.ndarray,
                   face_side_m: float = 10.0e-6):
    """对单个时刻作与正式RVE接口一致的面面积平均。"""
    radius, zpos, face = 0.30e-3, 3.0e-3, "z_high"
    qr, qz = model.cell_centered_heat_flux(temperature)
    _, kz = model.conductivity_table.evaluate(temperature)
    t_hist = np.asarray(temperature, dtype=float)[None, :, :]
    inward_flux_hist = (-np.asarray(qz, dtype=float))[None, :, :]  # z_high内法向取负号
    kz_hist = np.asarray(kz, dtype=float)[None, :, :]
    return area_average_rve_face_history(model.r_centers, model.z_centers, t_hist,
               radius, zpos, face, face_side_m)[0], \
           area_average_rve_face_history(model.r_centers, model.z_centers, inward_flux_hist,
               radius, zpos, face, face_side_m)[0], \
           area_average_rve_face_history(model.r_centers, model.z_centers, kz_hist,
               radius, zpos, face, face_side_m)[0]


def _mapping_values(model, temperature):
    values = {}
    for scale, edge in (("ultrafine_10um", 10.0e-6), ("micro_200um", 200.0e-6)):
        tval, qval, kval = _map_one_state(model, temperature, edge)
        values[f"mapped_{scale}_dirichlet_temperature"] = float(tval)
        values[f"mapped_{scale}_neumann_heat_flux"] = float(qval)
        values[f"mapped_{scale}_gradient_K_m"] = float(-qval / max(kval, 1.0e-30))
    return values


def _read_case_checkpoint(path: Path, config_hash: str):
    if not path.exists():
        return None
    with np.load(path, allow_pickle=False) as data:
        saved_hash = str(data["config_hash"].item())
        if saved_hash != config_hash:
            raise RuntimeError(f"检查点配置与当前网格/物性不同，拒绝恢复：{path}")
        return {
            "completed_steps": int(data["completed_steps"]),
            "temperature_K": data["temperature_K"].copy(),
            "step_count": int(data["step_count"]),
            "sum_iterations": int(data["sum_iterations"]),
            "max_iterations": int(data["max_iterations"]),
            "max_energy_residual": float(data["max_energy_residual"]),
            "times": data["times"].copy(),
            "mapping": json.loads(str(data["mapping_json"].item())),
            "sample_indices": data["sample_indices"].copy(),
            "sample_temperatures_K": data["sample_temperatures_K"].copy(),
            "elapsed_wall_seconds": float(data["elapsed_wall_seconds"]),
            "peak_rss_MiB": float(data["peak_rss_MiB"]),
            "previous_peak_rss_MiB": float(data["peak_rss_MiB"]),
            "case_result": json.loads(str(data["case_result_json"].item())),
        }


def _save_case_checkpoint(path: Path, config_hash: str, state: dict):
    _atomic_npz(path,
        config_hash=np.asarray(config_hash),
        completed_steps=np.asarray(state["completed_steps"], dtype=np.int64),
        temperature_K=np.asarray(state["temperature_K"], dtype=float),
        step_count=np.asarray(state["step_count"], dtype=np.int64),
        sum_iterations=np.asarray(state["sum_iterations"], dtype=np.int64),
        max_iterations=np.asarray(state["max_iterations"], dtype=np.int64),
        max_energy_residual=np.asarray(state["max_energy_residual"], dtype=float),
        times=np.asarray(state["times"], dtype=float),
        mapping_json=np.asarray(json.dumps(state["mapping"], separators=(",", ":"))),
        sample_indices=np.asarray(state["sample_indices"], dtype=np.int64),
        sample_temperatures_K=np.asarray(state["sample_temperatures_K"], dtype=float),
        elapsed_wall_seconds=np.asarray(state["elapsed_wall_seconds"], dtype=float),
        peak_rss_MiB=np.asarray(state["peak_rss_MiB"], dtype=float),
        case_result_json=np.asarray(json.dumps(state["case_result"], ensure_ascii=False,
                                               separators=(",", ":"))))


def _history_energy(values, times, face_area_m2):
    values, times = np.asarray(values, float), np.asarray(times, float)
    energy = np.zeros_like(times)
    if times.size > 1:
        energy[1:] = np.cumsum(0.5 * (values[:-1] + values[1:]) * np.diff(times)) * face_area_m2
    return energy


def _write_case_mapping_csv(path: Path, nr: int, nz: int, times: np.ndarray, mapping: dict):
    rows = []
    for scale, edge in (("ultrafine_10um", 10.0e-6), ("micro_200um", 200.0e-6)):
        for mode, suffix in (("dirichlet_temperature", "dirichlet_temperature"),
                             ("neumann_heat_flux", "neumann_heat_flux")):
            key = f"mapped_{scale}_{suffix}"
            vals = np.asarray(mapping[key], float)
            cumulative = _history_energy(vals, times, edge**2) if mode == "neumann_heat_flux" else np.zeros_like(times)
            rows.extend({"nr": nr, "nz": nz, "scale": scale, "mode": mode,
                         "time_s": float(t), "value": float(v),
                         "units": "K" if mode == "dirichlet_temperature" else "W/m^2",
                         "energy_to_date_J": float(e), "mapped_face_area_m2": edge**2,
                         "face_name": "z_high", "inward_flux_sign_applied": mode == "neumann_heat_flux"}
                        for t, v, e in zip(times, vals, cumulative))
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _run_case(nr: int, nz: int, table: RVEConductivityTable,
              materials: PankratzMaterials, config: dict, config_hash: str):
    model = AxisymmetricEnthalpyFVM(nr, nz, config["radius_m"], config["height_m"], materials, table)
    flux, integrated = model.top_disk_heat_flux(config["source_radius_m"], config["absorbed_power_W"],
                                                gaussian_radius_m=config["gaussian_radius_m"])
    bc = {"z_high": {"type": "heat_flux", "heat_flux_in_W_m2": flux},
          "z_low": {"type": "contact", "ambient_temperature_K": 300.0,
                    "contact_resistance_m2_K_W": config["bottom_contact_resistance_m2_K_W"]}}
    steps = int(round(config["pulse_duration_s"] / config["dt_s"]))
    sample_indices = np.unique(np.rint(np.linspace(0, steps, min(11, steps + 1))).astype(int))
    checkpoint_path = OUT / f"case_{nr}x{nz}_checkpoint.npz"
    loaded = _read_case_checkpoint(checkpoint_path, config_hash)
    if loaded is None:
        initial_mapping = _mapping_values(model, model.temperature_K)
        state = {"completed_steps": 0, "temperature_K": model.temperature_K.copy(),
                 "step_count": 0, "sum_iterations": 0, "max_iterations": 0,
                 "max_energy_residual": 0.0, "times": np.asarray([0.0]),
                 "mapping": {k: [v] for k, v in initial_mapping.items()},
                 "sample_indices": sample_indices,
                 "sample_temperatures_K": model.temperature_K[None, :, :].copy(),
                 "elapsed_wall_seconds": 0.0, "peak_rss_MiB": 0.0,
                 "previous_peak_rss_MiB": 0.0,
                 "case_result": {}}
    else:
        state = loaded
        if state["completed_steps"] > steps:
            raise RuntimeError(f"检查点步数超过当前算例设置：{checkpoint_path}")
        model.temperature_K = state["temperature_K"].copy()
        model.time_s = float(state["times"][-1])
        if not np.array_equal(state["sample_indices"], sample_indices):
            raise RuntimeError(f"检查点快照索引与当前设置不同：{checkpoint_path}")
        print(f"恢复网格 {nr}x{nz}：从第{state['completed_steps']}/{steps}步继续", flush=True)

    start = time.perf_counter()
    for step_index in range(state["completed_steps"], steps):
        record = model.advance_implicit(config["dt_s"], boundary_conditions=bc,
                                        max_iterations=100, tolerance=2.0e-9,
                                        energy_tolerance=1.0e-8)
        state["completed_steps"] = step_index + 1
        state["temperature_K"] = model.temperature_K.copy()
        state["step_count"] += 1
        state["sum_iterations"] += int(record["nonlinear_iterations"])
        state["max_iterations"] = max(state["max_iterations"], int(record["nonlinear_iterations"]))
        state["max_energy_residual"] = max(state["max_energy_residual"],
                                            float(record["normalized_energy_residual"]))
        state["times"] = np.append(state["times"], float(record["time_s"]))
        current_mapping = _mapping_values(model, model.temperature_K)
        for key, value in current_mapping.items():
            state["mapping"][key].append(value)
        if state["completed_steps"] in sample_indices:
            state["sample_temperatures_K"] = np.concatenate(
                (state["sample_temperatures_K"], model.temperature_K[None, :, :]), axis=0)
        # 每100步及终点写原子检查点；被环境重启后最多重算100步。
        if state["completed_steps"] % 100 == 0 or state["completed_steps"] == steps:
            state["elapsed_wall_seconds"] += time.perf_counter() - start
            start = time.perf_counter()
            state["peak_rss_MiB"] = max(state["previous_peak_rss_MiB"],
                                         float(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0))
            _save_case_checkpoint(checkpoint_path, config_hash, state)
            state["previous_peak_rss_MiB"] = state["peak_rss_MiB"]
            print(f"网格 {nr}x{nz}: {state['completed_steps']}/{steps} 步，"
                  f"t={record['time_s']:.6g} s，Tmax={record['maximum_temperature_K']:.6g} K，"
                  f"能量残差={record['normalized_energy_residual']:.3e}，已保存检查点", flush=True)
        # 只保留当前时刻，避免把每一步的大场历史都留在内存中。
        model.history_time_s = [float(record["time_s"])]
        model.temperature_history_K = [model.temperature_K.copy()]
        qr, qz = model.cell_centered_heat_flux(model.temperature_K)
        model.radial_heat_flux_history_W_m2 = [qr]
        model.axial_heat_flux_history_W_m2 = [qz]

    if state["completed_steps"] != steps:
        raise RuntimeError(f"网格 {nr}x{nz} 未完成：{state['completed_steps']}/{steps}")
    # 汇总指标写入可恢复检查点；重复启动时可直接跳过已完成网格。
    mapping = {k: np.asarray(v, dtype=float) for k, v in state["mapping"].items()}
    times = np.asarray(state["times"], dtype=float)
    result = {"nr": nr, "nz": nz, "wall_seconds": float(state["elapsed_wall_seconds"]),
              "integrated_source_power_W": float(integrated),
              "final_maximum_temperature_K": float(np.max(state["temperature_K"])),
              "final_minimum_temperature_K": float(np.min(state["temperature_K"])),
              "maximum_normalized_energy_residual": float(state["max_energy_residual"]),
              "mean_nonlinear_iterations": float(state["sum_iterations"] / max(state["step_count"], 1)),
              "maximum_nonlinear_iterations": int(state["max_iterations"]),
              "process_peak_rss_MiB": float(state["peak_rss_MiB"]), "step_count": int(steps)}
    for scale, edge in (("ultrafine_10um", 10.0e-6), ("micro_200um", 200.0e-6)):
        key = f"mapped_{scale}_neumann_heat_flux"
        result[f"{scale}_neumann_heat_flux_energy_J"] = float(np.trapezoid(mapping[key], times) * edge**2)
    state["case_result"] = result
    _save_case_checkpoint(checkpoint_path, config_hash, state)
    model.temperature_K = state["temperature_K"].copy()
    model.time_s = float(times[-1])
    return model, integrated, integrated, result, times, mapping, \
           state["sample_indices"], state["sample_temperatures_K"].copy()


def main():
    if not RVE_TABLE.exists():
        raise FileNotFoundError(f"run high_temperature_rve.py first: {RVE_TABLE}")
    OUT.mkdir(parents=True, exist_ok=True)
    config = {
        "case_type": "numerical_validation_only_not_a_real_contact_or_arc_case",
        "radius_m": 3.0e-3, "height_m": 6.0e-3,
        "nr": [48, 96, 192], "nz": [96, 192, 384],
        "Ag_volume_fraction": 0.70, "Ti3SiC2_volume_fraction": 0.30,
        "RVE_scale": "ultrafine_10um", "interface_resistance_m2_K_W": 0.0,
        "source_type": "truncated_axisymmetric_Gaussian_surface_flux",
        "source_radius_m": 0.6e-3, "gaussian_radius_m": 0.25e-3,
        "absorbed_power_W": 10.0, "pulse_duration_s": 1.0e-3, "dt_s": 1.0e-6,
        "bottom_contact_resistance_m2_K_W": 1.0e-5,
        "no_experimental_electrical_input_used": True,
        "note": "3 mm radius and 6 mm height are arbitrary discretization test dimensions only",
    }
    config_payload = json.dumps(config, sort_keys=True).encode() + RVE_TABLE.read_bytes()
    config_hash = hashlib.sha256(config_payload).hexdigest()
    materials = PankratzMaterials(1.0)
    table = RVEConductivityTable.from_csv(RVE_TABLE, config["RVE_scale"], 0.0)
    constant_table = RVEConductivityTable(np.asarray([300.0, 1400.0]),
        np.asarray([200.0, 200.0]), np.asarray([180.0, 180.0]), "manufactured_constant")
    grid_rows = []
    for nr, nz in zip(config["nr"], config["nz"]):
        model = AxisymmetricEnthalpyFVM(nr, nz, config["radius_m"], config["height_m"],
                                        materials, constant_table)
        solved = model.solve_steady({"z_low": {"type": "dirichlet", "temperature_K": 300.0},
                                     "z_high": {"type": "dirichlet", "temperature_K": 360.0}})
        exact = 300.0 + 60.0 * model.z_centers[None, :] / model.height_m
        grid_rows.append({"nr": nr, "nz": nz, "cells": nr*nz,
                          "linear_solution_max_error_K": float(np.max(np.abs(solved["temperature_K"]-exact)))})

    case_results, all_mapping_rows = [], []
    finest_samples = None
    finest_sample_indices = None
    for nr, nz in zip(config["nr"], config["nz"]):
        model, flux, integrated, result, times, mapping, sample_indices, samples = \
            _run_case(nr, nz, table, materials, config, config_hash)
        case_results.append(result)
        _write_case_mapping_csv(OUT / f"rve_boundary_histories_{nr}x{nz}.csv", nr, nz, times, mapping)
        for scale, edge in (("ultrafine_10um", 10.0e-6), ("micro_200um", 200.0e-6)):
            for mode in ("dirichlet_temperature", "neumann_heat_flux"):
                key = f"mapped_{scale}_{mode}"
                vals = mapping[key]
                energy = _history_energy(vals, times, edge**2) if mode == "neumann_heat_flux" else np.zeros_like(times)
                all_mapping_rows.extend({"nr": nr, "nz": nz, "scale": scale, "mode": mode,
                    "time_s": float(t), "value": float(v), "units": "K" if mode == "dirichlet_temperature" else "W/m^2",
                    "energy_to_date_J": float(e), "mapped_face_area_m2": edge**2,
                    "face_name": "z_high", "inward_flux_sign_applied": mode == "neumann_heat_flux"}
                    for t, v, e in zip(times, vals, energy))
        if nr == config["nr"][-1]:
            finest_samples = samples
            finest_sample_indices = sample_indices

    with (OUT / "rve_boundary_histories.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(all_mapping_rows[0]), lineterminator="\n")
        writer.writeheader(); writer.writerows(all_mapping_rows)
    with (OUT / "grid_convergence.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(grid_rows[0]), lineterminator="\n")
        writer.writeheader(); writer.writerows(grid_rows)

    # 从最细网格检查映射指标，并写只含11个宏观场快照的紧凑结果文件。
    fine_case = case_results[-1]
    mapping_flux_energy = {scale: fine_case[f"{scale}_neumann_heat_flux_energy_J"]
                           for scale in ("ultrafine_10um", "micro_200um")}
    # 单个网格完整检查点已保留映射历程；复读其中的最终状态用于打包展示文件。
    with np.load(OUT / f"case_{config['nr'][-1]}x{config['nz'][-1]}_checkpoint.npz", allow_pickle=False) as cp:
        fine_mapping = json.loads(str(cp["mapping_json"].item()))
        fine_times = cp["times"].copy()
    mapped_arrays = {key: np.asarray(value, dtype=float) for key, value in fine_mapping.items()}
    fine_peak = fine_case["final_maximum_temperature_K"]
    for row in case_results:
        row["peak_temperature_relative_difference_vs_finest"] = abs(
            row["final_maximum_temperature_K"]-fine_peak)/max(abs(fine_peak-300.0),1.0e-30)
    source_integral_error = max(abs(x["integrated_source_power_W"]-config["absorbed_power_W"])
                                for x in case_results)
    max_grid_difference = max(x["peak_temperature_relative_difference_vs_finest"] for x in case_results[:-1])
    finest_two_grid_difference = abs(case_results[-1]["final_maximum_temperature_K"]
        - case_results[-2]["final_maximum_temperature_K"])/max(abs(fine_peak-300.0),1.0e-30)
    summary = {"status": "PASS_NUMERICAL_VALIDATION" if source_integral_error < 1e-10 and
               max(x["maximum_normalized_energy_residual"] for x in case_results) < 1e-8 and
               finest_two_grid_difference < 0.03 else "CHECK",
        "configuration": config, "grid_manufactured_solution": grid_rows,
        "macro_transient_cases": case_results,
        "source_power_max_absolute_error_W": source_integral_error,
        "mapping": "area-averaged RVE face temperature or inward normal flux over the physical square face; alternatives, never simultaneous",
        "finest_grid_mapped_neumann_energy_by_RVE_scale_J": mapping_flux_energy,
        "coarse_peak_temperature_relative_difference_vs_finest": max_grid_difference,
        "finest_two_grid_peak_temperature_relative_difference": finest_two_grid_difference,
        "grid_acceptance": "finest two successive grids differ by <3%; coarser grids are shown as trend, not individually required to be within 3%",
        "scope": "homogeneous 70/30-equivalent medium; not a real contact or arc calculation"}
    (OUT / "macro_validation_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
    finest = AxisymmetricEnthalpyFVM(config["nr"][-1], config["nz"][-1], config["radius_m"],
                                    config["height_m"], materials, table)
    finest.temperature_K = np.asarray(finest_samples[-1])
    _write_vti(OUT / "MACRO_VALIDATION_FINAL.vti", finest, finest.temperature_K)
    _atomic_npz(OUT / "macro_histories.npz", time_s=fine_times[finest_sample_indices],
        temperature_K=finest_samples, source_history_sample_indices=finest_sample_indices,
        r_centers_m=finest.r_centers, z_centers_m=finest.z_centers, **mapped_arrays)
    fig, ax = plt.subplots(figsize=(6.2, 4.2), constrained_layout=True)
    mesh = ax.pcolormesh(finest.r_faces*1e3, finest.z_faces*1e3, finest.temperature_K.T,
                         shading="flat", cmap="inferno")
    ax.set_xlabel("r (mm)"); ax.set_ylabel("z (mm)")
    ax.set_title("Numerical macro validation, final T (K)")
    fig.colorbar(mesh, ax=ax, label="Temperature (K)")
    fig.savefig(OUT / "MACRO_VALIDATION_TEMPERATURE.png", dpi=180)
    plt.close(fig)
    print(json.dumps(summary, indent=2, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
