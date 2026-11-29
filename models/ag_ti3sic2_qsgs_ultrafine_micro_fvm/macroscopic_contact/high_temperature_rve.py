#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""在三组既有QSGS几何上计算Ag/Ti₃SiC₂高温稳态RVE导热张量。

温度采样是纯固/纯液参考态；相变温区内尚无独立液相拓扑RVE闭合。
"""
from __future__ import annotations

import argparse
import csv
import itertools
import json
import os
import resource
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent
sys.path.insert(0, str(PROJECT / "thermal_validation"))
sys.path.insert(0, str(PROJECT / "material_database_v2"))
from steady_periodic_fvm import PeriodicConductivityFVM
from material_model import PankratzMaterials

GEOMETRY = PROJECT / "geometry_generation"
OUT = HERE / "results" / "high_temperature_rve"
SEEDS = (1105, 1136, 1182)
EDGE_BY_SCALE_M = {"ultrafine_10um": 10.0e-6, "micro_200um": 200.0e-6}
RESISTANCES = (0.0, 1.0e-10, 1.0e-9, 1.0e-8)


def temperature_states(materials: PankratzMaterials) -> list[tuple[str, float, str]]:
    """按v2一开尔文数值糊状区两侧定义7个可复现采样态。"""
    return [
        ("300K", 300.0, "solid"), ("600K", 600.0, "solid"),
        ("900K", 900.0, "solid"), ("1100K", 1100.0, "solid"),
        ("Ag_solidus_side", materials.Ts_K, "solid"),
        ("Ag_liquidus_side", materials.Tl_K, "liquid"),
        ("1400K", 1400.0, "liquid"),
    ]


def run_case(task: tuple) -> dict:
    """单个RVE任务；子进程返回求解器残差、迭代数、张量和RSS。"""
    seed, scale, t_label, temp_K, phase, resistance, tolerance, max_iterations = task
    with np.load(GEOMETRY / f"qsgs_seed_{seed}.npz") as data:
        mask = np.asarray(data["skeleton"], dtype=bool)
    n = int(mask.shape[0])
    edge = EDGE_BY_SCALE_M[scale]
    spacing = (edge / n,) * 3
    props = PankratzMaterials(1.0)
    if phase == "solid":
        k_ag = float(props.ag_conductivity_W_m_K(temp_K))
    else:
        k_ag = float(np.interp(temp_K, props.ag_liquid_T_K, props.ag_k_liquid_table_W_m_K))
    k_ti = float(props.ti_conductivity_W_m_K(temp_K))
    solver = PeriodicConductivityFVM(mask, spacing, k_ag, k_ti, resistance, fft_workers=1)
    result = solver.solve_effective_tensor(relative_tolerance=tolerance,
                                           maximum_iterations=max_iterations)
    tensor = np.asarray(result["effective_conductivity_tensor_W_m_K"], dtype=float)
    solve_info = result["solver"]
    row = {
        "seed": seed, "scale": scale, "domain_edge_m": edge, "grid": f"{n}^3",
        "temperature_label": t_label, "temperature_K": temp_K, "Ag_phase_endpoint": phase,
        "Ag_conductivity_W_m_K": k_ag, "Ti3SiC2_conductivity_W_m_K": k_ti,
        "interface_resistance_m2_K_W": resistance,
        **{f"k_{axis}{axis}_W_m_K": float(tensor[i, i]) for i, axis in enumerate("xyz")},
        **{f"k_{a}{b}_W_m_K": float(tensor[i, j]) for i, a in enumerate("xyz")
           for j, b in enumerate("xyz") if i != j},
        "max_solver_iterations": max(int(x["iterations"]) for x in solve_info),
        "max_relative_residual": max(float(x["relative_residual"]) for x in solve_info),
        "solver_wall_s": sum(float(x["wall_seconds"]) for x in solve_info),
        "process_peak_rss_MiB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0,
        "converged": all(float(x["relative_residual"]) <= tolerance * 1.05 for x in solve_info),
    }
    return row


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--limit", type=int, default=0, help="仅运行前N个组合用于性能预检")
    parser.add_argument("--tolerance", type=float, default=2.0e-8)
    parser.add_argument("--max-iterations", type=int, default=300)
    args = parser.parse_args()
    if not (1 <= args.workers <= 4) or args.tolerance <= 0 or args.max_iterations <= 0:
        raise ValueError("workers须为1–4，迭代参数必须为正")
    OUT.mkdir(parents=True, exist_ok=True)
    props = PankratzMaterials(1.0)
    combinations = list(itertools.product(
        SEEDS, EDGE_BY_SCALE_M, temperature_states(props), RESISTANCES))
    tasks = [(seed, scale, label, temperature, phase, resistance,
              args.tolerance, args.max_iterations)
             for seed, scale, (label, temperature, phase), resistance in combinations]
    if args.limit:
        tasks = tasks[:args.limit]
    start = time.perf_counter()
    rows = []
    failures = []
    csv_path = HERE / "HIGH_TEMPERATURE_EFFECTIVE_CONDUCTIVITY.csv"

    def save_checkpoint():
        if rows:
            ordered = sorted(rows, key=lambda x: (x.get("scale", ""), x.get("seed", 0),
                x.get("temperature_K", 0.0), x.get("interface_resistance_m2_K_W", 0.0)))
            fieldnames = list(dict.fromkeys(k for row in ordered for k in row))
            with csv_path.open("w", newline="", encoding="utf-8") as stream:
                writer = csv.DictWriter(stream, fieldnames=fieldnames, lineterminator="\n")
                writer.writeheader(); writer.writerows(ordered)
        summary = {
            "status": "COMPLETE" if len(rows) == 168 and all(r.get("converged", False) for r in rows) else "PARTIAL_OR_FAILED",
            "completed_cases": len(rows), "planned_cases": 168,
            "failed_cases": failures, "all_cg_converged": bool(rows) and all(r.get("converged", False) for r in rows),
            "wall_seconds": time.perf_counter() - start, "workers": args.workers,
            "maximum_rss_mib_across_rows": max((r.get("process_peak_rss_MiB", 0.0) for r in rows), default=0.0),
            "temperatures": [list(x) for x in temperature_states(props)],
            "interface_resistances_m2_K_W": list(RESISTANCES), "seed_ids": list(SEEDS),
            "closure_limit": "only pure solid/liquid Ag endpoints were homogenized; partially molten topology is not independently validated",
        }
        (OUT / "high_temperature_rve_summary.json").write_text(
            json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    if args.workers == 1:
        for task in tasks:
            try:
                row = run_case(task)
            except Exception as exc:
                seed, scale, label, temp, phase, resistance, *_ = task
                row = {"seed": seed, "scale": scale, "temperature_label": label,
                       "temperature_K": temp, "Ag_phase_endpoint": phase,
                       "interface_resistance_m2_K_W": resistance,
                       "converged": False, "error": repr(exc)}
                failures.append(row)
            rows.append(row); save_checkpoint()
            print(json.dumps(row, ensure_ascii=False), flush=True)
    else:
        # 每个进程只用一个FFT worker，避免超出云端四核配额。
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            futures = [pool.submit(run_case, task) for task in tasks]
            task_by_future = {future: task for future, task in zip(futures, tasks)}
            for future in as_completed(futures):
                try:
                    row = future.result()
                except Exception as exc:
                    seed, scale, label, temp, phase, resistance, *_ = task_by_future[future]
                    row = {"seed": seed, "scale": scale, "temperature_label": label,
                           "temperature_K": temp, "Ag_phase_endpoint": phase,
                           "interface_resistance_m2_K_W": resistance,
                           "converged": False, "error": repr(exc)}
                    failures.append(row)
                rows.append(row); save_checkpoint()
                print(json.dumps(row, ensure_ascii=False), flush=True)
    save_checkpoint()
    print((OUT / "high_temperature_rve_summary.json").read_text(encoding="utf-8"), flush=True)


if __name__ == "__main__":
    main()
