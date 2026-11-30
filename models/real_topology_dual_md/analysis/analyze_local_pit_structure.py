#!/usr/bin/env python3
"""计算熔坑候选区附近 Ag 的局部温度、Q6 与 PTM 结构分类。"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from analyze_regions import local_order, read_frame


AG_MASS_AMU = 107.8682
KB_EV_K = 8.617333262e-5
# 1 amu·(Å/ps)^2 换算为 eV。
AMU_A2_PS2_TO_EV = 1.0364269e-4
BOX_XY_A = 200.0


def kinetic_temperature(velocities: np.ndarray) -> float | None:
    """去除区域质心漂移后，按3N-3自由度计算 Ag 动能温度。"""
    count = len(velocities)
    if count < 2:
        return None
    relative = velocities - velocities.mean(axis=0)
    kinetic_eV = 0.5 * AG_MASS_AMU * AMU_A2_PS2_TO_EV * float(np.square(relative).sum())
    return 2.0 * kinetic_eV / ((3 * count - 3) * KB_EV_K)


def summarize_region(name: str, mask: np.ndarray, positions: np.ndarray,
                     velocities: np.ndarray, q6: np.ndarray,
                     qbar6: np.ndarray, ptm: np.ndarray,
                     structure_names: dict[int, str]) -> dict:
    """汇总一个空间分区的热状态和结构指标。"""
    count = int(mask.sum())
    counts = {
        structure_names.get(int(code), str(int(code))): int(np.count_nonzero(ptm[mask] == code))
        for code in np.unique(ptm[mask])
    }
    return {
        "name": name,
        "atom_count": count,
        "mean_z_A": float(positions[mask, 2].mean()) if count else None,
        "drift_corrected_temperature_K": kinetic_temperature(velocities[mask]),
        "mean_q6_3p6A": float(q6[mask].mean()) if count else None,
        "mean_qbar6_3p6A": float(qbar6[mask].mean()) if count else None,
        "ptm_counts": counts,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("frame", type=Path, help="待分析的LAMMPS轨迹帧")
    parser.add_argument("output", type=Path, help="JSON输出文件")
    parser.add_argument("--model", required=True, choices=("nano", "micro"))
    parser.add_argument("--center-x", type=float, required=True,
                        help="局部熔坑候选中心x坐标，单位Å")
    parser.add_argument("--center-y", type=float, required=True,
                        help="局部熔坑候选中心y坐标，单位Å")
    args = parser.parse_args()

    # 先读取原子坐标，再沿用现有3.6 Å邻居范围计算Q6及OVITO PTM。
    frame = read_frame(args.frame)
    ag = frame["types"] == 4
    atom_ids = frame["ids"][ag]
    positions = frame["positions"][ag]
    velocities = frame["velocities"][ag]
    q6, qbar6, ptm, structure_names = local_order(args.frame, atom_ids)

    # x/y 使用周期最短距离；空间分区的高度范围限定在原始材料区内。
    dx = (positions[:, 0] - args.center_x + BOX_XY_A / 2) % BOX_XY_A - BOX_XY_A / 2
    dy = (positions[:, 1] - args.center_y + BOX_XY_A / 2) % BOX_XY_A - BOX_XY_A / 2
    radius = np.sqrt(dx**2 + dy**2)
    in_material = (positions[:, 2] >= 0.0) & (positions[:, 2] < 200.0)
    regions = {
        "pit_bottom": in_material & (radius <= 15.0)
        & (positions[:, 2] >= 50.0) & (positions[:, 2] < 150.0),
        "pit_wall": in_material & (radius <= 20.0)
        & (positions[:, 2] >= 80.0) & (positions[:, 2] < 180.0),
        "rim": in_material & (radius >= 15.0) & (radius <= 35.0)
        & (positions[:, 2] >= 130.0),
        "nearby_all": in_material & (radius <= 35.0)
        & (positions[:, 2] >= 50.0),
    }
    report = {
        "model": args.model,
        "frame": str(args.frame.resolve()),
        "pit_center_xy_A": [args.center_x, args.center_y],
        "q6_neighbor_cutoff_A": 3.6,
        "temperature_method": "Ag动能温度；逐区减去质心速度；使用3N-3自由度",
        "region_definitions": {
            "pit_bottom": "r≤15 Å，50≤z<150 Å",
            "pit_wall": "r≤20 Å，80≤z<180 Å",
            "rim": "15≤r≤35 Å，130≤z<200 Å",
            "nearby_all": "r≤35 Å，50≤z<200 Å",
        },
        "regions": [
            summarize_region(name, mask, positions, velocities, q6, qbar6,
                             ptm, structure_names)
            for name, mask in regions.items()
        ],
        "interpretation_note": (
            "PTM判为Other且Q6偏低支持局部强无序，但表面与非晶结构也会被归入Other；"
            "应与持续的几何凹陷、温度和团簇演化合并判断。"
        ),
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n",
                           encoding="utf-8")
    print(json.dumps(report, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
