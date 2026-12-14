#!/usr/bin/env python3
"""从仓库中的 QSGS 方法重建已选纳米 B 与等组成微米 M3* 模型。

本脚本只生成几何相场和原子坐标，不运行分子动力学或加热。
输出默认写入独立目录；不会改写仓库内已发布的模型与轨迹。
"""

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

from build_xrt_candidates import GRID, SIZE, atomize, grow, measure  # noqa: E402


# 这两个参数组对应已选中的 B 与 M3*；M3* 相分数来自六轮质量比匹配记录。
B_PARAMETERS = {"target_fraction": 0.530, "seed_probability": 0.012, "seed": 20261203}
M3_STAR_PARAMETERS = {
    "target_fraction": 0.5619066714810139,
    "seed_probability": 0.0025,
    "seed": 20261203,
}
CANONICAL = {
    "B": ROOT / "xrt_inspired_candidates/finer_review/B",
    "M3_star": ROOT / "equal_heat_input_100ps/matched_composition/M3_star",
}


def sha256(path):
    """分块计算文件 SHA-256，避免一次读入大型坐标文件。"""
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def grow_to_fraction(parameters, compensate_cleanup):
    """沿原候选筛选方法微调起始生长分数，控制清孤岛后的相分数。"""
    requested = parameters["target_fraction"]
    growth_fraction = requested
    for _ in range(5 if compensate_cleanup else 1):
        mask = grow(growth_fraction, parameters["seed_probability"], parameters["seed"])
        error = float(mask.mean()) - requested
        if not compensate_cleanup or abs(error) <= 0.001:
            return mask, growth_fraction
        growth_fraction -= error
    raise RuntimeError(
        f"清理后的陶瓷体素分数未收敛到 {requested:.6f} ± 0.001"
    )


def build_one(
    name, parameters, destination, reference_mass_ratio=None, compensate_cleanup=True
):
    """生成一个模型并保存相场、Lammps 坐标和可审计几何报告。"""
    destination.mkdir(parents=True, exist_ok=False)
    mask, growth_fraction = grow_to_fraction(parameters, compensate_cleanup)
    phases, interface_density = measure(mask)
    if not all(
        all(phase["spans_xyz"]) and phase["largest_fraction"] >= 0.999
        for phase in phases.values()
    ):
        raise RuntimeError(f"{name} 未通过两相贯通性检查")

    np.savez_compressed(destination / "phase_field.npz", skeleton=mask, size_A=SIZE)
    atomic = atomize(mask, destination)
    ratio_error = None
    if reference_mass_ratio is not None:
        ratio_error = (
            atomic["Ag_to_ceramic_mass_ratio"] - reference_mass_ratio
        ) / reference_mass_ratio
        if abs(ratio_error) > 0.005:
            raise RuntimeError(
                f"{name} 的 Ag/陶瓷质量比误差 {ratio_error:.3%} 超过 0.5%"
            )

    report = {
        "model": name,
        "method": "QSGS single ceramic phase with Ag as complement; atomized using repository CIF and FCC Ag",
        "grid": list(GRID),
        "material_region_A": SIZE.tolist(),
        "requested_ceramic_voxel_fraction": parameters["target_fraction"],
        "growth_fraction_before_cleanup": growth_fraction,
        "actual_ceramic_voxel_fraction": float(mask.mean()),
        "core_probability": parameters["seed_probability"],
        "random_seed": parameters["seed"],
        "interface_area_density_A_inv": interface_density,
        "phases": phases,
        "atomic_model": atomic,
        "matched_to_B_mass_ratio": reference_mass_ratio,
        "mass_ratio_relative_error_vs_B": ratio_error,
    }
    (destination / "geometry_report.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    canonical = CANONICAL[name]
    checks = {}
    if canonical.is_dir():
        # NPZ 容器含时间戳，因此逐数组比对内容；坐标文件逐字节比对。
        reference_atoms = canonical / "atoms.data"
        checks["atoms_data_sha256_matches_canonical"] = (
            sha256(destination / "atoms.data") == sha256(reference_atoms)
        )
        with np.load(destination / "phase_field.npz", allow_pickle=False) as new_field:
            with np.load(canonical / "phase_field.npz", allow_pickle=False) as old_field:
                checks["phase_field_arrays_match_canonical"] = all(
                    key in old_field.files
                    and np.array_equal(new_field[key], old_field[key])
                    for key in ("skeleton", "size_A")
                )
        if not all(checks.values()):
            raise RuntimeError(f"{name} 重建结果与仓库的已发布模型不一致：{checks}")

    report["reproduction_checks"] = checks
    (destination / "geometry_report.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        type=Path,
        default=ROOT / "reproduced_pair",
        help="新建输出目录；目录必须不存在，默认写到本脚本旁的 reproduced_pair",
    )
    args = parser.parse_args()
    output = args.output.resolve()
    if output.exists():
        parser.error(f"输出目录已存在，为防止覆盖而停止：{output}")
    output.mkdir(parents=True)

    b_report = build_one("B", B_PARAMETERS, output / "B")
    b_ratio = b_report["atomic_model"]["Ag_to_ceramic_mass_ratio"]
    m3_report = build_one(
        "M3_star",
        M3_STAR_PARAMETERS,
        output / "M3_star",
        reference_mass_ratio=b_ratio,
        compensate_cleanup=False,
    )
    summary = {
        "output_directory": str(output),
        "B_Ag_to_ceramic_mass_ratio": b_ratio,
        "M3_star_Ag_to_ceramic_mass_ratio": m3_report["atomic_model"][
            "Ag_to_ceramic_mass_ratio"
        ],
        "mass_ratio_relative_error": m3_report["mass_ratio_relative_error_vs_B"],
        "models": {
            name: {
                "atoms_sha256": sha256(output / name / "atoms.data"),
                "phase_field_sha256": sha256(output / name / "phase_field.npz"),
                "geometry_report": f"{name}/geometry_report.json",
            }
            for name in ("B", "M3_star")
        },
    }
    (output / "REPRODUCTION_SUMMARY.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
