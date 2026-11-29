#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""只重跑微米RVE的1 μs与2.5 μs工况，并逐个接受步保存能量账本。"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from contextlib import redirect_stdout
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
STAGE8 = HERE.parent / "stage8_rve_transient_convergence"
OUT = HERE / "results"
LEDGER: list[dict] = []
CURRENT_DT_US = 1.0
MAX_STEPS: int | None = None

sys.path.insert(0, str(STAGE8))
import run_stage8_cases as stage8  # noqa: E402

base = stage8.base
_config_hash_original = base._config_hash
_advance_original = base._advance_macro_interval
_save_original = base._save_state
_load_original = base._load_state


def _stored_energy_J(sim) -> float:
    """按求解器相同的体积积分计算当前焓储能。"""
    return float(np.sum(sim.enthalpy_density_J_m3) * sim.volume_m3)


def initial_ledger_row(time_s: float, initial_stored: float) -> dict:
    """增加t=0基线行，完整覆盖共同能量时间轴的起点。"""
    denominator = max(abs(initial_stored), 1.0e-30)
    return {
        "accepted_step_index": 0, "time_s": float(time_s), "dt_s": 0.0,
        "solver_internal_step_count": 0, "solver_substeps": 0, "retry_depth": 0,
        "initial_stored_enthalpy_J": float(initial_stored),
        "stored_enthalpy_before_J": float(initial_stored),
        "stored_enthalpy_after_J": float(initial_stored), "storage_change_step_J": 0.0,
        "source_energy_step_J": 0.0, "source_energy_cumulative_J": 0.0,
        "boundary_energy_out_step_J": 0.0, "boundary_energy_out_cumulative_J": 0.0,
        "boundary_energy_in_step_J": 0.0, "boundary_energy_in_cumulative_J": 0.0,
        "energy_residual_increment_J": 0.0, "energy_residual_cumulative_J": 0.0,
        "normalization_denominator_J": denominator,
        "normalization_denominator_dominant_term": (
            "initial_stored_enthalpy_J" if abs(initial_stored) >= 1.0e-30 else "floor_1e-30_J"),
        "normalized_cumulative_energy_residual": 0.0,
    }


def audited_advance(sim, t0, t1, start_values, end_values):
    """接受宏观时间区间后记录前后能量、增量和原定义残差。"""
    stored_before = _stored_energy_J(sim)
    source_before = float(sim.source_energy_J)
    boundary_out_before = float(sim.boundary_energy_out_J)
    if not LEDGER:
        LEDGER.append(initial_ledger_row(t0, float(sim.initial_stored_enthalpy_J)))
    result = _advance_original(sim, t0, t1, start_values, end_values)

    stored_after = _stored_energy_J(sim)
    source_after = float(sim.source_energy_J)
    boundary_out_after = float(sim.boundary_energy_out_J)
    initial_stored = float(sim.initial_stored_enthalpy_J)
    source_step = source_after - source_before
    boundary_out_step = boundary_out_after - boundary_out_before
    storage_step = stored_after - stored_before

    # 保持Stage 7/8既有的守恒式与分母，不在审计中重新定义归一化。
    residual = stored_after - initial_stored - source_after + boundary_out_after
    denominator_components = {
        "stored_enthalpy_J": abs(stored_after),
        "initial_stored_enthalpy_J": abs(initial_stored),
        "source_energy_J": abs(source_after),
        "boundary_energy_out_J": abs(boundary_out_after),
        "floor_1e-30_J": 1.0e-30,
    }
    denominator = max(denominator_components.values())
    step_residual = storage_step - source_step + boundary_out_step
    ledger_row = {
        "accepted_step_index": int(round(t1 / (CURRENT_DT_US * 1.0e-6))),
        "time_s": float(t1),
        "dt_s": float(t1 - t0),
        "solver_internal_step_count": int(sim.step_count),
        "solver_substeps": int(result["substeps"]),
        "retry_depth": int(result["retry_depth"]),
        "initial_stored_enthalpy_J": initial_stored,
        "stored_enthalpy_before_J": stored_before,
        "stored_enthalpy_after_J": stored_after,
        "storage_change_step_J": storage_step,
        "source_energy_step_J": source_step,
        "source_energy_cumulative_J": source_after,
        "boundary_energy_out_step_J": boundary_out_step,
        "boundary_energy_out_cumulative_J": boundary_out_after,
        "boundary_energy_in_step_J": -boundary_out_step,
        "boundary_energy_in_cumulative_J": -boundary_out_after,
        "energy_residual_increment_J": step_residual,
        "energy_residual_cumulative_J": residual,
        "normalization_denominator_J": denominator,
        "normalization_denominator_dominant_term": max(
            denominator_components, key=denominator_components.get),
        "normalized_cumulative_energy_residual": abs(residual) / denominator,
    }
    LEDGER.append(ledger_row)
    return result


def _write_ledger(path: Path) -> None:
    """原子保存当前账本，便于从Stage 8.1检查点续算。"""
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    fields = list(LEDGER[0]) if LEDGER else ["accepted_step_index", "time_s"]
    with temporary.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(LEDGER)
        stream.flush()
    temporary.replace(path)


def audited_save_state(path, config_hash, state):
    """沿用原检查点格式，并同步保存到该检查点步号的完整账本。"""
    _save_original(path, config_hash, state)
    _write_ledger(path.parent / "energy_ledger.csv")


def audited_load_state(path, config_hash):
    """恢复状态时只载入与最后一个已提交检查点一致的账本行。"""
    state = _load_original(path, config_hash)
    if state is None:
        LEDGER.clear()
        return None
    ledger_path = path.parent / "energy_ledger.csv"
    if not ledger_path.exists():
        raise RuntimeError(f"检查点存在但逐步能量账本缺失，不能安全续算：{ledger_path}")
    with ledger_path.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    rows = [row for row in rows if int(row["accepted_step_index"]) <= state["step"]]
    if state["step"] and (not rows or int(rows[-1]["accepted_step_index"]) != state["step"]):
        raise RuntimeError("账本末行与数值检查点步号不一致，拒绝续算")
    LEDGER.clear()
    for row in rows:
        LEDGER.append({
            key: (int(value) if key in {"accepted_step_index", "solver_internal_step_count",
                                       "solver_substeps", "retry_depth"} else value)
            for key, value in row.items()
        })
    if not LEDGER or LEDGER[0]["accepted_step_index"] != 0:
        LEDGER.insert(0, initial_ledger_row(0.0, float(state["initial_stored_enthalpy_J"])))
        _write_ledger(ledger_path)
    return state


def _read_csv(path: Path) -> list[dict]:
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def _write_comparison(path: Path, path_1us: Path, path_25us: Path) -> dict:
    """在相同物理时刻比较两个微米RVE账本。"""
    rows_1 = _read_csv(path_1us)
    rows_25 = _read_csv(path_25us)
    lookup_1 = {round(float(row["time_s"]), 12): row for row in rows_1}
    lookup_25 = {round(float(row["time_s"]), 12): row for row in rows_25}
    common = sorted(set(lookup_1) & set(lookup_25))
    fields = [
        "time_s",
        "1us_stored_enthalpy_J", "2p5us_stored_enthalpy_J",
        "stored_enthalpy_difference_J",
        "1us_boundary_energy_in_cumulative_J", "2p5us_boundary_energy_in_cumulative_J",
        "boundary_energy_in_difference_J",
        "1us_energy_residual_cumulative_J", "2p5us_energy_residual_cumulative_J",
        "energy_residual_difference_J",
        "1us_normalization_denominator_J", "2p5us_normalization_denominator_J",
        "1us_normalized_residual", "2p5us_normalized_residual",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for time_key in common:
            a, b = lookup_1[time_key], lookup_25[time_key]
            ua, ub = float(a["stored_enthalpy_after_J"]), float(b["stored_enthalpy_after_J"])
            ba, bb = float(a["boundary_energy_in_cumulative_J"]), float(b["boundary_energy_in_cumulative_J"])
            ra, rb = float(a["energy_residual_cumulative_J"]), float(b["energy_residual_cumulative_J"])
            writer.writerow({
                "time_s": time_key,
                "1us_stored_enthalpy_J": ua, "2p5us_stored_enthalpy_J": ub,
                "stored_enthalpy_difference_J": ua - ub,
                "1us_boundary_energy_in_cumulative_J": ba,
                "2p5us_boundary_energy_in_cumulative_J": bb,
                "boundary_energy_in_difference_J": ba - bb,
                "1us_energy_residual_cumulative_J": ra,
                "2p5us_energy_residual_cumulative_J": rb,
                "energy_residual_difference_J": ra - rb,
                "1us_normalization_denominator_J": a["normalization_denominator_J"],
                "2p5us_normalization_denominator_J": b["normalization_denominator_J"],
                "1us_normalized_residual": a["normalized_cumulative_energy_residual"],
                "2p5us_normalized_residual": b["normalized_cumulative_energy_residual"],
            })
    return {"common_sample_count_including_t0": len(common),
            "common_sample_interval_us": (common[1] - common[0]) * 1e6 if len(common) > 1 else None}


class Tee:
    """同时把运行进度写到屏幕和日志文件。"""
    def __init__(self, *streams):
        self.streams = streams

    def write(self, value):
        for stream in self.streams:
            stream.write(value)
            stream.flush()
        return len(value)

    def flush(self):
        for stream in self.streams:
            stream.flush()


def run_case(step_us: float) -> None:
    """用Stage 8已有驱动运行单个尺度，输出路径独立于Stage 8。"""
    global CURRENT_DT_US
    CURRENT_DT_US = step_us
    stage8.OUT_ROOT = OUT / "transient"
    # 每个步长都从Stage 7原始配置哈希开始，保证中断续算时散列稳定。
    base._config_hash = _config_hash_original
    base._advance_macro_interval = audited_advance
    base._save_state = audited_save_state
    base._load_state = audited_load_state
    log_dir = OUT / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    log_path = log_dir / f"micro_200um_dt_{step_us:g}us.log"
    argv = ["run_stage8_cases.py", "--step-us", str(step_us), "--boundary", "matched",
            "--scale", "micro_200um", "--output-label", "stage8_1_energy_ledger"]
    if MAX_STEPS is not None:
        argv.extend(["--max-steps", str(MAX_STEPS)])
    old_argv = sys.argv
    try:
        sys.argv = argv
        with log_path.open("a", encoding="utf-8") as log_stream:
            with redirect_stdout(Tee(sys.__stdout__, log_stream)):
                stage8.main()
    finally:
        sys.argv = old_argv


def main() -> None:
    global MAX_STEPS
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--steps-us", nargs="+", type=float, default=[1.0, 2.5],
                        choices=(1.0, 2.5), help="只允许重跑1 μs和/或2.5 μs微米RVE")
    parser.add_argument("--max-steps", type=int, default=None,
                        help="用于短检查或断点恢复；省略时完成所选时间步的1 ms全历史")
    args = parser.parse_args()
    MAX_STEPS = args.max_steps
    for step in args.steps_us:
        run_case(step)

    run_root = OUT / "transient" / "matched"
    path_1 = run_root / "dt_1us_R0e+00_stage8_1_energy_ledger" / "micro_200um" / "energy_ledger.csv"
    path_25 = run_root / "dt_2.5us_R0e+00_stage8_1_energy_ledger" / "micro_200um" / "energy_ledger.csv"
    if not path_1.exists() or not path_25.exists():
        print("当前指定的账本已生成；完整对照需同时有1 μs和2.5 μs结果。")
        return
    metadata = _write_comparison(OUT / "energy_ledger_comparison.csv", path_1, path_25)
    (OUT / "energy_ledger_comparison.json").write_text(
        json.dumps(metadata, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    import analyze_energy_ledger
    analyze_energy_ledger.main()
    print(json.dumps({"status": "LEDGERS_AND_COMMON_TIME_COMPARISON_WRITTEN", **metadata}, ensure_ascii=False))


if __name__ == "__main__":
    main()
