#!/usr/bin/env python3
"""建立等组成 B*/M3* 几何：保留 B，调整 M3 的相分数并复核原子质量比。"""

import json
import shutil
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
WORK = Path(__file__).resolve().parent / "matched_composition"
SOURCE = ROOT / "xrt_inspired_candidates"
sys.path.insert(0, str(ROOT))

from build_xrt_candidates import atomize, grow, measure  # noqa: E402


def main():
    """复制已选 B 原子模型，并生成实际质量比接近 B 的粗骨架 M3*。"""
    b_source = SOURCE / "finer_review" / "B"
    b_report = json.loads((b_source / "geometry_report.json").read_text(encoding="utf-8"))
    target_ratio = float(b_report["atomic_model"]["Ag_to_ceramic_mass_ratio"])
    target_fraction = float(b_report["candidate"]["ceramic_fraction"])
    WORK.mkdir(parents=True, exist_ok=True)

    # B*沿用用户选中的细骨架几何和原子坐标，仅在独立目录重新做冷态验证。
    b_star = WORK / "B_star"
    b_star.mkdir(exist_ok=True)
    for name in ("atoms.data", "phase_field.npz"):
        shutil.copy2(b_source / name, b_star / name)
    shutil.copy2(b_source / "geometry_report.json", b_star / "source_geometry_report.json")

    # M3*保留 M3 的低成核概率（粗分支特征）和相同随机种子，
    # 只调整陶瓷目标相分数，使原子填充后的实际质量比匹配 B。
    # 每次原子化后根据质量比误差修正体素相分数，最多迭代五次。
    probability = 0.0025
    seed = 20261203
    fraction = target_fraction
    history = []
    final = None
    m3_star = WORK / "M3_star"
    m3_star.mkdir(exist_ok=True)

    # 如果上次运行中断，读取已写出的独立尝试报告继续搜索，不丢弃诊断数据。
    for previous_dir in sorted(WORK.glob("M3_star_attempt_*")):
        previous_report = previous_dir / "geometry_report.json"
        if not previous_report.exists():
            continue
        previous = json.loads(previous_report.read_text(encoding="utf-8"))
        if (previous.get("core_probability") == probability
                and abs(previous.get("target_mass_ratio_from_B", -1.0) - target_ratio) < 1.0e-8):
            history.append(previous)

    # M3 原模型提供同 seed、同粗骨架成核概率下的另一组成校准点。
    m3_report = json.loads((SOURCE / "micro_review" / "M3" / "geometry_report.json")
                           .read_text(encoding="utf-8"))
    calibration = {
        "requested_ceramic_voxel_fraction": float(m3_report["candidate"]["ceramic_fraction"]),
        "atomic_model": m3_report["atomic_model"],
    }

    def next_fraction(points, current_fraction):
        """用质量比-相分数的局部割线估计下一次 QSGS 相分数。"""
        pairs = [(float(p["requested_ceramic_voxel_fraction"]),
                  float(p["atomic_model"]["Ag_to_ceramic_mass_ratio"])) for p in points]
        pairs.append((float(calibration["requested_ceramic_voxel_fraction"]),
                      float(calibration["atomic_model"]["Ag_to_ceramic_mass_ratio"])))
        below = [pair for pair in pairs if pair[1] <= target_ratio]
        above = [pair for pair in pairs if pair[1] > target_ratio]
        if below and above:
            # 选择最靠近目标的上、下界，避免远距离外推。
            low_ratio_point = max(below, key=lambda pair: pair[1])
            high_ratio_point = min(above, key=lambda pair: pair[1])
            f1, r1 = low_ratio_point
            f2, r2 = high_ratio_point
            if abs(r2 - r1) > 1.0e-12:
                estimate = f1 + (target_ratio - r1) * (f2 - f1) / (r2 - r1)
                if 0.50 <= estimate <= 0.65 and abs(estimate - current_fraction) > 1.0e-4:
                    return float(estimate)
        # 单侧数据时只作小幅修正，保证五次内仍可稳定收敛。
        last = points[-1]
        error = ((float(last["atomic_model"]["Ag_to_ceramic_mass_ratio"]) - target_ratio)
                 / target_ratio)
        return float(np.clip(current_fraction + np.clip(error * 0.08, -0.01, 0.01),
                             0.50, 0.65))

    if history:
        fraction = next_fraction(history, target_fraction)

    for iteration in range(len(history) + 1, len(history) + 6):
        mask = grow(fraction, probability, seed)
        phases, interface_density = measure(mask)
        actual_fraction = float(mask.mean())
        if not all(all(info["spans_xyz"]) and info["largest_fraction"] >= 0.999
                   for info in phases.values()):
            raise RuntimeError(f"第 {iteration} 次 M3* 候选未通过双相贯通检查")

        candidate_dir = WORK / f"M3_star_attempt_{iteration}"
        candidate_dir.mkdir(exist_ok=True)
        # 每次尝试用独立目录，保留失败诊断，不覆盖历史结果。
        atomic = atomize(mask, candidate_dir)
        report = {
            "iteration": iteration,
            "seed": seed,
            "core_probability": probability,
            "requested_ceramic_voxel_fraction": fraction,
            "actual_ceramic_voxel_fraction": actual_fraction,
            "interface_area_density_A_inv": interface_density,
            "phases": phases,
            "atomic_model": atomic,
            "target_mass_ratio_from_B": target_ratio,
            "mass_ratio_relative_error": (
                atomic["Ag_to_ceramic_mass_ratio"] - target_ratio
            ) / target_ratio,
        }
        (candidate_dir / "geometry_report.json").write_text(
            json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
        )
        history.append(report)
        print(json.dumps({
            "iteration": iteration,
            "ceramic_voxel_fraction": actual_fraction,
            "interface_area_density_A_inv": interface_density,
            "atomic_mass_ratio": atomic["Ag_to_ceramic_mass_ratio"],
            "Ag_atoms": atomic["Ag_atoms"],
            "ceramic_atoms": atomic["ceramic_atoms"],
        }, ensure_ascii=False), flush=True)

        ratio_error = (atomic["Ag_to_ceramic_mass_ratio"] - target_ratio) / target_ratio
        if abs(ratio_error) <= 0.005:
            final = (candidate_dir, report, mask)
            break

        # 增加骨架体积分数通常降低 Ag/陶瓷质量比；用小步长避免破坏贯通性。
        fraction = next_fraction(history, fraction)

    (WORK / "M3_star_search.json").write_text(
        json.dumps({"target_mass_ratio": target_ratio, "attempts": history},
                   indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    if final is None:
        raise RuntimeError("五次迭代内未能使 M3* 实际 Ag/陶瓷质量比达到 B* 的 0.5% 误差内")

    candidate_dir, report, mask = final
    for name in ("atoms.data",):
        shutil.copy2(candidate_dir / name, m3_star / name)
    np.savez_compressed(m3_star / "phase_field.npz", skeleton=mask,
                        size_A=np.asarray([200.0, 200.0, 200.0]))
    report["variant"] = "M3_star_matched_composition"
    report["source_candidate_directory"] = candidate_dir.name
    (m3_star / "geometry_report.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print(f"等组成几何已准备：{b_star} 与 {m3_star}", flush=True)


if __name__ == "__main__":
    main()
