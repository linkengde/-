#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""运行Stage 8双尺度、双边界模式的完整RVE热史。"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

PROJECT = Path(__file__).resolve().parents[1]
STAGE7 = PROJECT / "stage7_macro_grid_rve"
sys.path.insert(0, str(STAGE7))
sys.path.insert(0, "/tmp/solver-opt-deps")
import run_stage7_rve_pair as base  # noqa: E402

OUT_ROOT = Path(__file__).resolve().parent / "results" / "transient"
MACRO_FINE = STAGE7 / "results" / "macro_local_refinement" / "fine_checkpoint.npz"
FACES = base.FACES
STAGE7_METRICS = base._metrics
SNAPSHOT_SCALE = None


def detailed_metrics(sim, interface=False, detailed=True):
    """增加相平均温度、固定中心区温度和温度梯度诊断。"""
    row = STAGE7_METRICS(sim, interface=interface, detailed=detailed)
    if SNAPSHOT_SCALE is not None:
        # 快照在每个接受步检查，统计量仍按求解器原有间隔计算。
        targets = (0.00025, 0.0005, 0.00075, 0.001)
        for target in targets:
            if abs(float(sim.time_s) - target) <= 5.0e-10:
                directory = base.OUT / SNAPSHOT_SCALE / "snapshots"
                directory.mkdir(parents=True, exist_ok=True)
                np.savez_compressed(directory / f"temperature_{target * 1e6:.0f}us.npz",
                                    temperature_K=sim.temperature_K,
                                    ag_fraction=sim.ag_fraction,
                                    time_s=np.asarray(float(sim.time_s)),
                                    physical_edge_m=np.asarray(float(sim.spacing_m[0] * sim.shape[0])))
    if not detailed:
        return row
    t = sim.temperature_K
    ag = sim.ag_fraction
    ti = 1.0 - ag
    # 归一化坐标中心50%立方区；每个RVE内空间范围固定，随时间不变。
    n = t.shape[0]
    lo, hi = n // 4, (3 * n) // 4
    row["center_half_edge_cube_mean_temperature_K"] = float(np.mean(t[lo:hi, lo:hi, lo:hi]))
    ag_volume = max(float(np.sum(ag)), 1.0e-30)
    ti_volume = max(float(np.sum(ti)), 1.0e-30)
    row["Ag_volume_weighted_mean_temperature_K"] = float(np.sum(ag * t) / ag_volume)
    row["Ti3SiC2_volume_weighted_mean_temperature_K"] = float(np.sum(ti * t) / ti_volume)
    grad = np.gradient(t, *sim.spacing_m, edge_order=1)
    magnitude = np.sqrt(grad[0] * grad[0] + grad[1] * grad[1] + grad[2] * grad[2])
    row["temperature_gradient_mean_K_m"] = float(np.mean(magnitude))
    row["temperature_gradient_p99_K_m"] = float(np.quantile(magnitude, 0.99))
    row["temperature_gradient_max_K_m"] = float(np.max(magnitude))
    return row


def load_boundary_histories():
    """读取Stage 7细网格检查点中已保存的1 μs宏观面边界。"""
    if not MACRO_FINE.exists():
        raise FileNotFoundError(f"先恢复Stage 7宏观检查点：{MACRO_FINE}")
    with np.load(MACRO_FINE, allow_pickle=False) as data:
        times = np.asarray(data["times_s"], dtype=float)
        maps = json.loads(str(data["maps_json"].item()))
    histories = {
        scale: {face: np.asarray(maps[scale]["temperature_K"][face], dtype=float)
                for face in FACES}
        for scale in ("ultrafine_10um", "micro_200um")
    }
    for scale in histories:
        if any(values.shape != times.shape for values in histories[scale].values()):
            raise ValueError(f"{scale}面温度历史长度和宏观时间轴不一致")
    return times, histories


def sample_history(times, values, step_us):
    """在线性插值后的固定步长时间轴取面温度。"""
    steps = int(round((times[-1] - times[0]) / (step_us * 1.0e-6)))
    if not np.isclose(steps * step_us * 1.0e-6, times[-1] - times[0], rtol=0, atol=1e-12):
        raise ValueError("步长必须整除宏观完整物理时间")
    local_times = times[0] + np.arange(steps + 1) * step_us * 1.0e-6
    sampled = {face: np.interp(local_times, times, values[face]).tolist() for face in FACES}
    return local_times, sampled


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--step-us", type=float, required=True, choices=(10.0, 5.0, 2.5, 1.0))
    parser.add_argument("--boundary", choices=("matched", "native"), default="matched")
    parser.add_argument("--scale", choices=("both", "ultrafine_10um", "micro_200um"), default="both")
    parser.add_argument("--max-steps", type=int, default=None, help="只用于受限短测；结果会标为未完成")
    parser.add_argument("--interface-resistance", type=float, default=0.0,
                        help="数值敏感性参数，单位m²·K/W；0作为基线")
    parser.add_argument("--save-snapshots", action="store_true",
                        help="保存0.25/0.5/0.75/1 ms的完整局部温度场")
    parser.add_argument("--output-label", default="", help="在运行目录名追加独立标记，便于保留不同归档")
    args = parser.parse_args()
    if args.interface_resistance < 0:
        raise ValueError("界面热阻必须非负")

    macro_times, source_histories = load_boundary_histories()
    local_times, histories = {}, {}
    for scale in source_histories:
        local_times[scale], histories[scale] = sample_history(
            macro_times, source_histories[scale], args.step_us)

    # 把诊断协议和边界模式写入检查点散列，防止跨配置误续算。
    old_hash = base._config_hash
    def stage8_hash(scale, edge, boundary, checkpoint, geometry_path, stride):
        import hashlib
        return hashlib.sha256((old_hash(scale, edge, boundary, checkpoint, geometry_path, stride)
                               + f"|stage8|{args.boundary}|{args.interface_resistance:.17g}|diag-v1").encode()).hexdigest()
    base._config_hash = stage8_hash
    base._metrics = detailed_metrics
    original_solver = base.NumbaEnthalpyFVM
    def stage8_solver(*solver_args, **solver_kwargs):
        solver_kwargs["interface_resistance_m2_K_W"] = args.interface_resistance
        return original_solver(*solver_args, **solver_kwargs)
    base.NumbaEnthalpyFVM = stage8_solver
    label = f"_{args.output_label}" if args.output_label else ""
    base.OUT = OUT_ROOT / args.boundary / f"dt_{args.step_us:g}us_R{args.interface_resistance:.0e}{label}"

    from numba import set_num_threads
    set_num_threads(4)
    materials = base.FastPankratzMaterials(1.0)
    scales = (("ultrafine_10um", 10e-6), ("micro_200um", 200e-6))
    if args.scale != "both":
        scales = tuple(item for item in scales if item[0] == args.scale)

    results = []
    global SNAPSHOT_SCALE
    for scale, edge in scales:
        ag, source_edge, geometry = base._load_ag(base.GEOMETRIES[scale])
        if not np.isclose(source_edge, edge, rtol=0.0, atol=1.0e-15):
            raise ValueError(f"{scale}几何物理尺寸不匹配：{source_edge:g} m")
        boundary = histories["ultrafine_10um"] if args.boundary == "matched" else histories[scale]
        # native_boundary仅留作来源审计；温度和热流不在同一面同时施加。
        native = histories[scale]
        base.OUT.mkdir(parents=True, exist_ok=True)
        SNAPSHOT_SCALE = scale if args.save_snapshots else None
        print(f"Stage 8 {scale}: dt={args.step_us:g} μs, boundary={args.boundary}, "
              f"R={args.interface_resistance:g} m²K/W, 100³", flush=True)
        row = base._run_scale(scale, edge, ag, native, boundary, local_times[scale],
                              materials, args.max_steps, args.step_us)
        row["boundary_mode"] = args.boundary
        row["boundary_history_source"] = ("ultrafine_10um" if args.boundary == "matched" else scale)
        row["matched_boundary_source"] = "ultrafine_10um" if args.boundary == "matched" else None
        row["native_scale_history_used_as_BC"] = args.boundary == "native"
        row["BC_mode"] = f"all six faces prescribed area-averaged {args.boundary} temperature; q histories are diagnostic and not applied"
        row["interface_resistance_m2_K_W"] = args.interface_resistance
        row["physical_time_step_s"] = args.step_us * 1.0e-6
        row["macro_temperature_history_interpolation"] = "piecewise linear from saved 1 μs macro samples"
        row["geometry_remap_audit"] = geometry
        # 更新逐例JSON中的来源信息；Stage 7结果目录不会被触碰。
        (base.OUT / scale / "summary.json").write_text(
            json.dumps(row, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        results.append(row)

    complete = all(row["completed_full_history"] for row in results)
    energy_ok = all(row["final_normalized_energy_balance_residual"] < 1.0e-3 for row in results)
    report = {
        "stage": 8,
        "status": "COMPLETE" if complete and energy_ok else "INCOMPLETE" if not complete else "ENERGY_GATE_FAIL",
        "boundary_mode": args.boundary,
        "time_step_us": args.step_us,
        "interface_resistance_m2_K_W": args.interface_resistance,
        "requested_physical_duration_s": float(macro_times[-1] - macro_times[0]),
        "temperature_only_dirichlet_boundary": True,
        "macro_temperature_history_interpolation": "piecewise linear from saved 1 μs macro samples",
        "energy_gate_final_normalized_lt_0p1_percent": energy_ok,
        "cases": results,
        "interpretation": "Numerical solid-state or phase-change response under Stage 7 synthetic 10 W load; not a calibrated arc prediction.",
    }
    (base.OUT / "stage8_run_summary.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(report, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
