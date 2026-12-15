#!/usr/bin/env python3
"""从当前 B/M3* 加热检查点只读提取 Q6、PTM-FCC 与 MSD 数据。"""

from __future__ import annotations

import argparse
import csv
import gc
import os
import tempfile
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from scipy.special import sph_harm_y
from lammps import lammps
from ovito.io import import_file
from ovito.modifiers import PolyhedralTemplateMatchingModifier, SelectTypeModifier


MODEL_NAMES = {"B": "纳米 B", "M3_star": "微米 M3*"}
TIMES_PS = tuple(range(0, 41, 5))
DT_PS = 0.0005
LENGTH_XY_A = 200.0
LENGTH_Z_A = 5000.0
Q6_CUTOFF_A = 3.6


def read_lammps_dump(path: Path) -> tuple[int, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """读取排序后的 LAMMPS 帧，返回步数、ID、类型、包裹/展开坐标。"""
    with path.open("r", encoding="utf-8") as stream:
        header = [next(stream).strip() for _ in range(9)]
    step = int(header[1])
    columns = header[8].split()[2:]
    values = np.loadtxt(path, skiprows=9)
    index = {name: i for i, name in enumerate(columns)}
    ids = values[:, index["id"]].astype(np.int64)
    types = values[:, index["type"]].astype(np.int32)
    wrapped = values[:, [index["x"], index["y"], index["z"]]]
    if all(name in index for name in ("xu", "yu", "zu")):
        unwrapped = values[:, [index["xu"], index["yu"], index["zu"]]]
    else:
        # 初始帧没有跨周期历史，包裹坐标就是 MSD 的参考坐标。
        unwrapped = wrapped.copy()
    return step, ids, types, wrapped, unwrapped


def export_checkpoint_frame(run_dir: Path, model: str, time_ps: int,
                            output: Path, log_dir: Path) -> None:
    """只读载入已写好的 LAMMPS restart 并导出坐标，不执行 MD 步进。"""
    step = round(time_ps / DT_PS)
    restart = run_dir / model / "checkpoints" / f"step_{step:07d}.restart"
    if not restart.is_file():
        raise FileNotFoundError(f"缺少 {model} 的 {time_ps} ps 检查点：{restart}")
    log_dir.mkdir(parents=True, exist_ok=True)
    lmp = lammps(cmdargs=["-screen", "none", "-log",
                          str(log_dir / f"{model}_{time_ps:03d}ps.log"), "-sf", "omp"])
    try:
        lmp.command("atom_modify sort 0 0")
        lmp.command(f"read_restart {restart}")
        lmp.command(f"include {run_dir / 'potential.geometry_wca_fixed_skeleton.inc'}")
        if int(lmp.get_thermo("step")) != step:
            raise RuntimeError(f"{model} 检查点步数不匹配：目标 {step}")
        lmp.command(
            f"write_dump all custom {output} id type x y z xu yu zu "
            "modify sort id"
        )
    finally:
        lmp.close()


def compute_mean_q6(position: np.ndarray) -> tuple[float, int, int]:
    """用 Ag-Ag 3.6 Å 邻居和 Steinhardt l=6 定义计算平均局部 Q6。"""
    wrapped = np.asarray(position, dtype=float).copy()
    wrapped[:, 0] %= LENGTH_XY_A
    wrapped[:, 1] %= LENGTH_XY_A
    tree = cKDTree(wrapped, boxsize=(LENGTH_XY_A, LENGTH_XY_A, LENGTH_Z_A))
    pairs = tree.query_pairs(Q6_CUTOFF_A, output_type="ndarray")
    if len(pairs) == 0:
        return float("nan"), 0, len(position)

    # 将无向邻居对展开成有向边，以便对每个原子分别平均球谐函数。
    center = np.concatenate((pairs[:, 0], pairs[:, 1]))
    neighbor = np.concatenate((pairs[:, 1], pairs[:, 0]))
    vector = wrapped[neighbor] - wrapped[center]
    vector[:, 0] -= LENGTH_XY_A * np.rint(vector[:, 0] / LENGTH_XY_A)
    vector[:, 1] -= LENGTH_XY_A * np.rint(vector[:, 1] / LENGTH_XY_A)
    radius = np.linalg.norm(vector, axis=1)
    valid = (radius > 1.0e-12) & (radius <= Q6_CUTOFF_A + 1.0e-10)
    center, vector, radius = center[valid], vector[valid], radius[valid]
    theta = np.arccos(np.clip(vector[:, 2] / radius, -1.0, 1.0))
    phi = np.mod(np.arctan2(vector[:, 1], vector[:, 0]), 2.0 * np.pi)

    qlm = np.zeros((len(position), 13), dtype=np.complex128)
    for column, order in enumerate(range(-6, 7)):
        values = sph_harm_y(6, order, theta, phi)
        qlm[:, column] = np.bincount(center, weights=values.real, minlength=len(position)) \
            + 1j * np.bincount(center, weights=values.imag, minlength=len(position))
    neighbor_count = np.bincount(center, minlength=len(position))
    valid_atoms = neighbor_count > 0
    qlm[valid_atoms] /= neighbor_count[valid_atoms, None]
    q6 = np.full(len(position), np.nan)
    q6[valid_atoms] = np.sqrt((4.0 * np.pi / 13.0) * np.sum(np.abs(qlm[valid_atoms]) ** 2, axis=1))
    return float(np.nanmean(q6)), int(valid_atoms.sum()), int((~valid_atoms).sum())


def compute_ptm_fcc_fraction(path: Path, ag_count: int) -> tuple[float, dict[str, int]]:
    """用 OVITO 默认 PTM 模板与 0.1 RMSD 阈值，仅识别 Ag 原子。"""
    pipeline = import_file(str(path))
    pipeline.modifiers.append(SelectTypeModifier(types={4}))
    ptm = PolyhedralTemplateMatchingModifier()
    ptm.only_selected = True
    ptm.rmsd_cutoff = 0.1
    pipeline.modifiers.append(ptm)
    data = pipeline.compute()
    selection = np.asarray(data.particles["Selection"], dtype=bool)
    structure = np.asarray(data.particles["Structure Type"])
    fcc_code = int(PolyhedralTemplateMatchingModifier.Type.FCC)
    counts = {
        "Ag总数": int(selection.sum()),
        "FCC": int(np.count_nonzero(selection & (structure == fcc_code))),
        "非FCC及未识别": int(np.count_nonzero(selection & (structure != fcc_code))),
    }
    if counts["Ag总数"] != ag_count:
        raise RuntimeError(f"PTM 统计到 {counts['Ag总数']} 个 Ag，但帧中有 {ag_count} 个")
    return 100.0 * counts["FCC"] / counts["Ag总数"], counts


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, default=Path("/workspace/ag_b_m3star_reheat_0_200ps"))
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).resolve().parent / "current_q6_ptm_msd_0_40ps")
    args = parser.parse_args()
    run_dir = args.run_dir.resolve()
    out_dir = args.output_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    frame_dir = Path(tempfile.mkdtemp(prefix="current_q6_ptm_msd_"))
    log_dir = frame_dir / "lammps_logs"
    metrics: dict[str, dict[int, dict]] = {model: {} for model in MODEL_NAMES}
    displacements: dict[str, dict[int, tuple[np.ndarray, np.ndarray]]] = {model: {} for model in MODEL_NAMES}
    frame_records: list[dict] = []

    try:
        for model in MODEL_NAMES:
            reference_ids = None
            reference_positions = None
            for time_ps in TIMES_PS:
                if time_ps == 0:
                    frame = run_dir / model / "frame_000.000ps_step0000000.dump"
                else:
                    frame = frame_dir / f"{model}_{time_ps:03d}ps.dump"
                    export_checkpoint_frame(run_dir, model, time_ps, frame, log_dir)
                step, ids, types, wrapped, unwrapped = read_lammps_dump(frame)
                ag = types == 4
                ag_ids = ids[ag]
                ag_wrapped = wrapped[ag]
                ag_unwrapped = unwrapped[ag]
                if reference_ids is None:
                    reference_ids = ag_ids.copy()
                    reference_positions = ag_unwrapped.copy()
                elif not np.array_equal(ag_ids, reference_ids):
                    raise RuntimeError(f"{model} 在 {time_ps} ps 的 Ag 原子 ID 集合与 0 ps 不一致")

                q6, q6_count, q6_no_neighbor = compute_mean_q6(ag_wrapped)
                ptm_fcc, ptm_counts = compute_ptm_fcc_fraction(frame, len(ag_ids))
                metrics[model][time_ps] = {
                    "step": step,
                    "q6": q6,
                    "q6_atoms_with_neighbors": q6_count,
                    "q6_atoms_without_neighbors": q6_no_neighbor,
                    "ptm_fcc_percent": ptm_fcc,
                    "ptm_counts": ptm_counts,
                    "ag_count": len(ag_ids),
                }
                displacements[model][time_ps] = (ag_ids.copy(), ag_unwrapped.copy())
                if time_ps == 0:
                    source_path = run_dir / model / "frame_000.000ps_step0000000.dump"
                else:
                    source_path = run_dir / model / "checkpoints" / f"step_{step:07d}.restart"
                frame_records.append({
                    "model": model, "time_ps": step * DT_PS, "step": step,
                    "frame_source": str(source_path), "Ag_count": len(ag_ids),
                })
                if time_ps:
                    frame.unlink(missing_ok=True)
                del wrapped, unwrapped, ids, types, ag_wrapped, ag_unwrapped
                gc.collect()

        # 以各模型自己的 0 ps 为参考；去除 Ag 整体平移后计算三维 MSD。
        msd: dict[str, dict[int, float]] = {model: {} for model in MODEL_NAMES}
        for model in MODEL_NAMES:
            ref_ids, ref_xyz = displacements[model][0]
            for time_ps in TIMES_PS:
                ids, xyz = displacements[model][time_ps]
                if not np.array_equal(ids, ref_ids):
                    raise RuntimeError(f"{model} 在 {time_ps} ps 的 MSD 原子序列与参考帧不一致")
                delta = xyz - ref_xyz
                delta -= delta.mean(axis=0)
                msd[model][time_ps] = float(np.mean(np.einsum("ij,ij->i", delta, delta)))

        csv_path = out_dir / "Q6_PTM_MSD_current_model.csv"
        with csv_path.open("w", newline="", encoding="utf-8-sig") as stream:
            fields = [
                "时间(ps)", "步数", "纳米B_Q6", "微米M3*_Q6",
                "纳米B_PTM_FCC(%)", "微米M3*_PTM_FCC(%)",
                "纳米B_MSD(Å²)", "微米M3*_MSD(Å²)",
                "纳米B_Ag数", "微米M3*_Ag数",
            ]
            writer = csv.DictWriter(stream, fieldnames=fields)
            writer.writeheader()
            for time_ps in TIMES_PS:
                writer.writerow({
                    "时间(ps)": time_ps,
                    "步数": metrics["B"][time_ps]["step"],
                    "纳米B_Q6": f"{metrics['B'][time_ps]['q6']:.9f}",
                    "微米M3*_Q6": f"{metrics['M3_star'][time_ps]['q6']:.9f}",
                    "纳米B_PTM_FCC(%)": f"{metrics['B'][time_ps]['ptm_fcc_percent']:.8f}",
                    "微米M3*_PTM_FCC(%)": f"{metrics['M3_star'][time_ps]['ptm_fcc_percent']:.8f}",
                    "纳米B_MSD(Å²)": f"{msd['B'][time_ps]:.8f}",
                    "微米M3*_MSD(Å²)": f"{msd['M3_star'][time_ps]:.8f}",
                    "纳米B_Ag数": metrics["B"][time_ps]["ag_count"],
                    "微米M3*_Ag数": metrics["M3_star"][time_ps]["ag_count"],
                })

        with (out_dir / "KEYFRAME_METADATA.csv").open("w", newline="", encoding="utf-8-sig") as stream:
            writer = csv.DictWriter(stream, fieldnames=["model", "time_ps", "step", "frame_source", "Ag_count"])
            writer.writeheader()
            writer.writerows(frame_records)

        report_lines = [
            "# 当前 B 与 M3* 模型的 Q6、PTM-FCC、MSD 三联图数据",
            "",
            "- 使用当前等外部热源加热任务已经写入的模型检查点；未运行 MD、未修改检查点。",
            "- 两模型使用共同时间点：0、5、10、15、20、25、30、35、40 ps（步数分别为时间×2000）。",
            "- Q6：只统计 Ag；Ag-Ag 邻居截断 3.6 Å；采用 Steinhardt l=6 局部 Q6，不做时间平滑。",
            "- PTM：只统计 Ag；OVITO 默认 PTM 模板，RMSD cutoff=0.1；图中为 FCC Ag / 全部 Ag × 100%。未识别不等于液态。",
            "- MSD：全部 Ag；以各自 0 ps 为参考；使用 LAMMPS unwrapped 坐标；扣除 Ag 整体位移后计算三维均方位移。",
            "- 周期条件：Q6 邻居计算使用 x/y 周期最短距离，z 非周期；MSD 使用展开坐标避免 x/y 跨边界跳变。",
            "- 两模型当前结构中的 Ag 数分别为 B=138762、M3*=148780；组成并非完全相同，差异不应单独归因于骨架拓扑。",
            "- 完整逐时刻数据见 Q6_PTM_MSD_current_model.csv；帧步数及来源见 KEYFRAME_METADATA.csv。",
            "",
            "## 数据覆盖说明",
            "本图只覆盖两套运行在本次提取时均已落盘的共同检查点 0–40 ps。更晚时间的数据不混入本图，也没有从 CSV 监控量伪造结构指标。",
        ]
        (out_dir / "README.md").write_text("\n".join(report_lines) + "\n", encoding="utf-8")
        print(f"数据已写入：{out_dir}")
        print(csv_path.read_text(encoding="utf-8-sig").splitlines()[-3:])
    finally:
        # 临时帧与 LAMMPS 日志均属于后处理缓存，不触及正在加热的运行目录。
        import shutil
        shutil.rmtree(frame_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
