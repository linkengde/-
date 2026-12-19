#!/usr/bin/env python3
"""Export the six sputtering metrics from real saved LAMMPS checkpoints via OVITO.

No MD steps are run here. Binary LAMMPS restart files are converted one at a
time to temporary dumps, analyzed by OVITO's ClusterAnalysisModifier, and then
deleted. The CSV contains only actual saved frames; no interpolation is used.
"""

from __future__ import annotations

import argparse
import csv
import fcntl
import json
import os
import re
import tempfile
import time
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from ovito.io import import_file
from ovito.modifiers import ClusterAnalysisModifier, ExpressionSelectionModifier


ROOT = Path(__file__).resolve().parent
MODELS = {"nano_model": "纳米", "micro_topology_model": "微米"}
DT_PS = 0.0005
SURFACE_Z_A = 200.0
CLUSTER_CUTOFF_A = 4.0
ESCAPE_Z_A = 210.0
MIN_NEAREST_AG_A = 8.0
BOX_XY_A = 200.0
OUTPUT = ROOT / "ovito_sputtering_metrics_0_150ps"
CSV_NAME = "sputtering_metrics_ovito_0_150ps.csv"
PNG_NAME = "sputtering_metrics_6panel_0_150ps.png"
PDF_NAME = "sputtering_metrics_6panel_0_150ps.pdf"
REPORT_NAME = "OVITO_EXPORT_REPORT.md"

CSV_FIELDS = [
    "模型", "模型ID", "步数", "时间_ps", "总原子数", "Ag原子数", "重复原子ID数",
    "表面以上脱离组件数", "表面以上单原子组件数", "多原子脱离团簇数",
    "多原子团簇Ag数", "最大脱离团簇Ag数", "Ag最高z_A", "Ag最高z_atom_id",
    "Ag高于初始表面数", "TTM瞬时脱耦候选数", "采样时累计曾脱离Ag唯一ID数",
    "轨迹文件", "表面以上4Å连通团簇数", "采样间隔_ps", "团簇中Ag原子总数",
    "高于逃逸高度Ag原子数", "高于表面且向上运动Ag原子数",
    "表面以上Ag最近邻距离最小值_A", "瞬时动态脱耦判据候选原子数",
]


def restart_steps(model: str, max_step: int) -> dict[int, Path]:
    folder = ROOT / model / "checkpoints"
    result: dict[int, Path] = {}
    for path in folder.glob("step_*.restart"):
        match = re.fullmatch(r"step_(\d+)\.restart", path.name)
        if match:
            step = int(match.group(1))
            if step <= max_step:
                result[step] = path
    return result


def latest_complete_step(model: str, target_step: int) -> int:
    state_path = ROOT / model / "checkpoint_latest.json"
    if not state_path.exists():
        return 0
    state = json.loads(state_path.read_text(encoding="utf-8"))
    return min(int(state["step"]), target_step)


def is_completed_to_target(model: str, target_step: int) -> bool:
    summary_path = ROOT / model / "run_summary.json"
    if not summary_path.exists():
        return False
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    return summary.get("status") == "COMPLETED" and int(
        round(float(summary.get("time_ps", 0.0)) / DT_PS)
    ) >= target_step


def wait_for_models(target_step: int, poll_s: int = 30) -> None:
    while not all(is_completed_to_target(model, target_step) for model in MODELS):
        progress = []
        for model in MODELS:
            step = latest_complete_step(model, target_step)
            progress.append(f"{MODELS[model]} {step * DT_PS:.1f}/{target_step * DT_PS:.1f} ps")
        print("等待两模型到达目标时间：" + "；".join(progress), flush=True)
        time.sleep(poll_s)


def read_detachment_first_steps(model: str) -> dict[int, int]:
    """Return each atom's first TTM decoupling-event step for cumulative counts."""
    path = ROOT / model / "detachment_events.csv"
    first: dict[int, int] = {}
    if not path.exists():
        return first
    with path.open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            atom_id = int(row["atom_id"])
            step = int(row["step"])
            first[atom_id] = min(step, first.get(atom_id, step))
    return first


def write_restart_as_dump(model: str, restart: Path, output_dump: Path) -> None:
    """Convert one saved binary restart to an OVITO-readable dump without MD."""
    from lammps import lammps

    os.chdir(ROOT)
    lmp = lammps(cmdargs=["-screen", "none", "-log", "none", "-sf", "omp"])
    try:
        lmp.command(f"read_restart {restart}")
        # Match the simulation's current nonperiodic, minimum-size shrink-wrap z boundary.
        lmp.command("change_box all boundary p p m")
        lmp.command("atom_modify sort 0 0")
        lmp.command(f"include {ROOT / 'potential.geometry_wca_fixed_skeleton.inc'}")
        lmp.command("neighbor 2.0 bin")
        lmp.command("neigh_modify delay 0 every 1 check yes")
        lmp.command("run 0")
        lmp.command(
            f"write_dump all custom {output_dump} id type x y z vx vy vz modify sort id"
        )
    finally:
        lmp.close()


def nearest_ag_distances(xyz_ag: np.ndarray, vz_ag: np.ndarray) -> tuple[np.ndarray, int, float]:
    """Compute nearest-other-Ag distances with periodic x/y and open z."""
    n = len(xyz_ag)
    distances = np.full(n, np.nan, dtype=float)
    if n < 2:
        return distances, 0, float("nan")
    tree_xyz = np.array(xyz_ag, dtype=float, copy=True)
    tree_xyz[:, 0] %= BOX_XY_A
    tree_xyz[:, 1] %= BOX_XY_A
    z_min = float(tree_xyz[:, 2].min())
    z_max = float(tree_xyz[:, 2].max())
    z_span = z_max - z_min
    z_shift = 1000.0 - z_min
    tree_xyz[:, 2] += z_shift
    z_period = max(10000.0, z_span + 2000.0)
    tree = cKDTree(tree_xyz, boxsize=[BOX_XY_A, BOX_XY_A, z_period])

    above = xyz_ag[:, 2] > SURFACE_Z_A
    escaping = (xyz_ag[:, 2] > ESCAPE_Z_A) & (vz_ag > 0.0)
    query_indices = np.flatnonzero(above | escaping)
    if query_indices.size:
        query_dist, _ = tree.query(tree_xyz[query_indices], k=2, workers=1)
        distances[query_indices] = query_dist[:, 1]
    above_min = float(np.nanmin(distances[above])) if np.any(above) else float("nan")
    candidate_count = int(np.count_nonzero(escaping & (distances > MIN_NEAREST_AG_A)))
    return distances, candidate_count, above_min


def analyze_dump(model: str, step: int, time_ps: float, dump_path: Path,
                 source_path: str, spacing_ps: float,
                 detached_first_steps: dict[int, int]) -> dict[str, object]:
    """Import one frame in OVITO and compute the reference six-panel quantities."""
    pipeline = import_file(str(dump_path), multiple_frames=False)
    pipeline.modifiers.append(ExpressionSelectionModifier(expression="ParticleType == 4"))
    pipeline.modifiers.append(
        ClusterAnalysisModifier(cutoff=CLUSTER_CUTOFF_A, only_selected=True, sort_by_size=True)
    )
    data = pipeline.compute()
    positions = np.asarray(data.particles["Position"], dtype=float)
    velocities = np.asarray(data.particles["Velocity"], dtype=float)
    types = np.asarray(data.particles["Particle Type"], dtype=int)
    atom_ids = np.asarray(data.particles["Particle Identifier"], dtype=np.int64)
    cluster_ids = np.asarray(data.particles["Cluster"], dtype=np.int64)

    ag = types == 4
    xyz_ag = positions[ag]
    vz_ag = velocities[ag, 2]
    ids_ag = atom_ids[ag]
    cluster_ag = cluster_ids[ag]
    if xyz_ag.size == 0:
        raise RuntimeError(f"OVITO 帧中未找到 Ag 原子：{dump_path}")
    duplicate_ids = int(len(atom_ids) - len(np.unique(atom_ids)))
    if duplicate_ids:
        raise RuntimeError(f"检查点存在重复原子 ID（{duplicate_ids}）：{dump_path}")

    valid_clusters = cluster_ag >= 0
    unique_clusters, inverse, sizes = np.unique(
        cluster_ag[valid_clusters], return_inverse=True, return_counts=True
    )
    cluster_min_z = np.full(len(unique_clusters), np.inf, dtype=float)
    np.minimum.at(cluster_min_z, inverse, xyz_ag[valid_clusters, 2])
    detached_sizes = sizes[cluster_min_z > SURFACE_Z_A]
    multi_sizes = detached_sizes[detached_sizes >= 2]

    nearest, dynamic_candidate_count, nearest_above_min = nearest_ag_distances(xyz_ag, vz_ag)
    above = xyz_ag[:, 2] > SURFACE_Z_A
    above_escape = xyz_ag[:, 2] > ESCAPE_Z_A
    above_up = above & (vz_ag > 0.0)
    highest = int(np.argmax(xyz_ag[:, 2]))
    cumulative_detached_ids = sum(first_step <= step for first_step in detached_first_steps.values())

    pipeline.modifiers.clear()
    del data, pipeline
    return {
        "模型": MODELS[model],
        "模型ID": model,
        "步数": step,
        "时间_ps": f"{time_ps:.6f}",
        "总原子数": int(len(atom_ids)),
        "Ag原子数": int(np.count_nonzero(ag)),
        "重复原子ID数": duplicate_ids,
        "表面以上脱离组件数": int(len(detached_sizes)),
        "表面以上单原子组件数": int(np.count_nonzero(detached_sizes == 1)),
        "多原子脱离团簇数": int(len(multi_sizes)),
        "多原子团簇Ag数": int(multi_sizes.sum()) if len(multi_sizes) else 0,
        "最大脱离团簇Ag数": int(detached_sizes.max()) if len(detached_sizes) else 0,
        "Ag最高z_A": f"{float(xyz_ag[highest, 2]):.8f}",
        "Ag最高z_atom_id": int(ids_ag[highest]),
        "Ag高于初始表面数": int(np.count_nonzero(above)),
        "TTM瞬时脱耦候选数": dynamic_candidate_count,
        "采样时累计曾脱离Ag唯一ID数": int(cumulative_detached_ids),
        "轨迹文件": source_path,
        "表面以上4Å连通团簇数": int(len(detached_sizes)),
        "采样间隔_ps": f"{spacing_ps:.6f}",
        "团簇中Ag原子总数": int(detached_sizes.sum()) if len(detached_sizes) else 0,
        "高于逃逸高度Ag原子数": int(np.count_nonzero(above_escape)),
        "高于表面且向上运动Ag原子数": int(np.count_nonzero(above_up)),
        "表面以上Ag最近邻距离最小值_A": (
            f"{nearest_above_min:.8f}" if np.isfinite(nearest_above_min) else ""
        ),
        "瞬时动态脱耦判据候选原子数": dynamic_candidate_count,
    }


def set_chinese_font(matplotlib) -> None:
    from matplotlib import font_manager

    for path in (
        Path("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc"),
        Path("/usr/share/fonts/truetype/noto/NotoSansCJK-Regular.ttc"),
    ):
        if path.exists():
            font_manager.fontManager.addfont(str(path))
            matplotlib.rcParams["font.family"] = font_manager.FontProperties(fname=str(path)).get_name()
            break
    matplotlib.rcParams["axes.unicode_minus"] = False
    matplotlib.rcParams.update({
        "font.size": 12, "axes.titlesize": 14, "axes.labelsize": 12,
        "xtick.labelsize": 10, "ytick.labelsize": 10, "legend.fontsize": 10,
        "lines.linewidth": 1.8,
    })


def plot_results(output_dir: Path, target_ps: float, csv_path: Path) -> None:
    os.environ.setdefault("MPLCONFIGDIR", "/tmp/ag_md_matplotlib_cache")
    os.environ.setdefault("XDG_CACHE_HOME", "/tmp/ag_md_xdg_cache")
    Path(os.environ["MPLCONFIGDIR"]).mkdir(parents=True, exist_ok=True)
    Path(os.environ["XDG_CACHE_HOME"]).mkdir(parents=True, exist_ok=True)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    set_chinese_font(matplotlib)

    with csv_path.open(newline="", encoding="utf-8-sig") as stream:
        rows = list(csv.DictReader(stream))
    panels = [
        ("表面以上4Å连通团簇数", "组件数", "(a) 表面以上 4 Å 连通团簇数"),
        ("团簇中Ag原子总数", "Ag 原子数", "(b) 完全高于初始表面的组分 Ag 总数"),
        ("瞬时动态脱耦判据候选原子数", "瞬时判据筛出原子数", "(c) 原动态判据筛出的 TTM 脱耦原子数"),
        ("Ag最高z_A", "最高 z（Å）", "(d) Ag 最高位置"),
        ("多原子团簇Ag数", "Ag 原子数", "(e) 多原子脱离团簇内 Ag 数"),
        ("最大脱离团簇Ag数", "Ag 原子数", "(f) 最大脱离团簇尺寸"),
    ]
    labels = {"nano_model": "纳米", "micro_topology_model": "微米"}
    colors = {"nano_model": "#2468a2", "micro_topology_model": "#d84b37"}
    fig, axes = plt.subplots(3, 2, figsize=(15.5, 14.5), constrained_layout=True)
    axes = axes.ravel()
    for model in MODELS:
        model_rows = sorted(
            (r for r in rows if r["模型ID"] == model), key=lambda r: float(r["时间_ps"])
        )
        x = [float(r["时间_ps"]) for r in model_rows]
        for ax, (column, _ylabel, _title) in zip(axes, panels):
            ax.plot(
                x, [float(r[column]) for r in model_rows], "-",
                color=colors[model], label=labels[model],
            )

    first_actual = {}
    for model in MODELS:
        events = ROOT / model / "detachment_events.csv"
        if events.exists():
            with events.open(newline="", encoding="utf-8") as stream:
                times = [float(r["time_ps"]) for r in csv.DictReader(stream)]
            if times:
                first_actual[model] = min(times)
    for ax, (_column, ylabel, title) in zip(axes, panels):
        ax.set(title=title, xlabel="时间（ps）", ylabel=ylabel, xlim=(0, target_ps))
        ax.set_xticks(np.arange(0, target_ps + 0.1, 25.0))
        ax.axvline(100, color="#666666", lw=1.0)
        ax.grid(alpha=0.25)
        ax.legend(loc="upper left")
    if 2 in range(len(axes)):
        for model in MODELS:
            if model in first_actual:
                axes[2].axvline(first_actual[model], color=colors[model], ls="--", lw=1.2, alpha=0.8)
        if first_actual:
            note = "首次实际 TTM 脱耦：" + "；".join(
                f"{labels[m]} {first_actual[m]:.2f} ps" for m in MODELS if m in first_actual
            )
            axes[2].text(
                0.98, 0.97, note, transform=axes[2].transAxes,
                ha="right", va="top", fontsize=9,
                bbox={"facecolor": "white", "alpha": 0.9, "edgecolor": "none"},
            )
    fig.suptitle(f"Ag 表面脱离与喷溅统计（0–{target_ps:g} ps）", fontsize=16)
    fig.savefig(output_dir / PNG_NAME, dpi=350, bbox_inches="tight")
    fig.savefig(output_dir / PDF_NAME, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="从纳米/微米模型检查点导出OVITO喷溅指标")
    parser.add_argument("--target-ps", type=float, default=150.0)
    parser.add_argument("--output", type=Path, default=OUTPUT)
    parser.add_argument("--wait-for-completion", action="store_true")
    parser.add_argument("--skip-plot", action="store_true", help="只导出 CSV；图表由独立绘图脚本生成")
    args = parser.parse_args()
    target_step = round(args.target_ps / DT_PS)
    if not np.isclose(target_step * DT_PS, args.target_ps):
        raise ValueError("target-ps 必须落在 0.5 fs 的 MD 步点上")
    output_dir = args.output.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    lock_handle = (output_dir / ".ovito_export.lock").open("w")
    try:
        fcntl.flock(lock_handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError as exc:
        raise RuntimeError("已有 OVITO 导出进程正在写这个结果目录") from exc
    csv_path = output_dir / CSV_NAME

    if args.wait_for_completion:
        wait_for_models(target_step)

    limit_steps = {m: latest_complete_step(m, target_step) for m in MODELS}
    step_maps = {m: restart_steps(m, limit_steps[m]) for m in MODELS}
    common_steps = set.intersection(*(set(step_maps[m]) for m in MODELS))
    initial_step = 0
    common_steps.add(initial_step)
    ordered_steps = sorted(common_steps)
    if not ordered_steps or ordered_steps[-1] == 0:
        raise RuntimeError("未找到可共同分析的模型检查点")

    prior_rows: dict[tuple[str, int], dict[str, str]] = {}
    if csv_path.exists():
        with csv_path.open(newline="", encoding="utf-8-sig") as stream:
            for row in csv.DictReader(stream):
                prior_rows[(row["模型ID"], int(row["步数"]))] = row
        if prior_rows and not set(CSV_FIELDS).issubset(next(iter(prior_rows.values())).keys()):
            raise RuntimeError(f"已有 CSV 字段与当前导出格式不一致：{csv_path}")
    mode = "a" if csv_path.exists() else "w"
    expected_counts: dict[str, tuple[int, int]] = {}
    for model in MODELS:
        initial = prior_rows.get((model, 0))
        if initial:
            expected_counts[model] = (int(initial["总原子数"]), int(initial["Ag原子数"]))
    first_steps = {m: read_detachment_first_steps(m) for m in MODELS}
    actual_sources: dict[tuple[str, int], tuple[Path, str]] = {}
    for model in MODELS:
        initial_dump = ROOT / model / "frame_000.000ps_step0000000.dump"
        actual_sources[(model, 0)] = (initial_dump, str(initial_dump.relative_to(ROOT)))
        for step, restart in step_maps[model].items():
            actual_sources[(model, step)] = (restart, str(restart.relative_to(ROOT)))

    with csv_path.open(mode, newline="", encoding="utf-8-sig") as stream:
        writer = csv.DictWriter(stream, fieldnames=CSV_FIELDS)
        if mode == "w":
            writer.writeheader()
        processed = 0
        previous_step = {step: (ordered_steps[i - 1] if i else step) for i, step in enumerate(ordered_steps)}
        for step in ordered_steps:
            time_ps = step * DT_PS
            interval_ps = (step - previous_step[step]) * DT_PS
            for model in MODELS:
                if (model, step) in prior_rows:
                    continue
                source, source_rel = actual_sources[(model, step)]
                if step == 0:
                    dump_path = source
                    row = analyze_dump(
                        model, step, time_ps, dump_path, source_rel, interval_ps,
                        first_steps[model],
                    )
                else:
                    with tempfile.NamedTemporaryFile(
                        suffix=".dump", prefix="ovito_checkpoint_", dir=output_dir, delete=False
                    ) as temp:
                        dump_path = Path(temp.name)
                    try:
                        write_restart_as_dump(model, source, dump_path)
                        row = analyze_dump(
                            model, step, time_ps, dump_path, source_rel, interval_ps,
                            first_steps[model],
                        )
                    finally:
                        dump_path.unlink(missing_ok=True)
                counts = (int(row["总原子数"]), int(row["Ag原子数"]))
                if step == 0:
                    expected_counts[model] = counts
                elif counts != expected_counts.get(model):
                    raise RuntimeError(
                        f"{MODELS[model]} {time_ps:.3f} ps 原子数与初始帧不一致："
                        f"当前 {counts}，初始 {expected_counts.get(model)}"
                    )
                writer.writerow(row)
                stream.flush()
                processed += 1
                print(
                    f"OVITO 已导出 {MODELS[model]} {time_ps:.3f} ps "
                    f"(step {step}); 新增 {processed} 帧",
                    flush=True,
                )

    if not args.skip_plot:
        plot_results(output_dir, args.target_ps, csv_path)
    sample_times = [f"{s * DT_PS:.3f}" for s in ordered_steps]
    actual_end_ps = ordered_steps[-1] * DT_PS
    run_state = {
        model: json.loads((ROOT / model / "checkpoint_latest.json").read_text(encoding="utf-8"))
        for model in MODELS
    }
    report = [
        f"# OVITO 喷溅数据导出（0–{actual_end_ps:g} ps）",
        "",
        "两模型使用相同的真实检查点步号。每个 LAMMPS 二进制 restart 仅导出为临时 dump，再由 OVITO 导入；临时 dump 随即删除。MD 没有重新运行，未插值、平滑或伪造坐标。",
        "",
        "## 本次模型和数据完整性",
        "",
        "- 数据源仅为 `nano_model` 与 `micro_topology_model` 目录中的当前模型检查点及其 0 ps 初始帧；未使用旧仓库 B/M3* 曲线数据。",
        f"- 纳米最新检查点：{run_state['nano_model']['time_ps']:.3f} ps（step {run_state['nano_model']['step']}）；微米：{run_state['micro_topology_model']['time_ps']:.3f} ps（step {run_state['micro_topology_model']['step']}）。",
        f"- 导出检查了每帧原子 ID 唯一性，并核对总原子数和 Ag 原子数与各自 0 ps 帧一致；计数分别为纳米 {expected_counts.get('nano_model')}、微米 {expected_counts.get('micro_topology_model')}（总原子数，Ag 数）。",
        "",
        "## 指标定义",
        "",
        "- (a) 对 Ag 使用 OVITO `ClusterAnalysisModifier`，连通距离 4.0 Å；统计所有原子均高于初始表面 z=200 Å 的连通组分数。",
        "- (b) 同一组分内 Ag 原子数之和。",
        "- (c) 瞬时动态脱耦筛选：z>210 Å、vz>0，且到最近其他 Ag 的距离>8 Å；x/y 周期，z 非周期。",
        "- (d) OVITO 帧中 Ag 的最大 z 坐标。",
        "- (e) (b) 中含至少 2 个 Ag 原子的组分内原子数。",
        "- (f) (b) 中最大组分的 Ag 原子数。",
        "",
        "## 时间点",
        "",
        f"实际共同分析时间点共 {len(ordered_steps)} 个（ps）：{', '.join(sample_times)}。两套模型逐点对应；间隔沿用已有完整检查点：早段 5 ps，之后 1 ps。没有可用检查点的时间未插值补点。",
        (f"当前提取到 {actual_end_ps:g} ps，尚未达到目标 {args.target_ps:g} ps；新增检查点完成后再次运行导出脚本，会从已有 CSV 继续补齐。" if actual_end_ps < args.target_ps else f"已覆盖目标时间 {args.target_ps:g} ps。"),
        "",
        "## 输出文件",
        "",
        f"- `{CSV_NAME}`：六项指标及审计字段。",
        f"- `{PNG_NAME}` 和 `{PDF_NAME}`：按参考图排布的六联图，横坐标 0–{args.target_ps:g} ps。",
        "- `../export_ovito_sputtering_metrics.py`：可复现 OVITO 导出脚本。",
        "- `../plot_ovito_sputtering_metrics.py`：CSV 重绘脚本（使用系统 Python 和 Matplotlib）。",
        "",
    ]
    (output_dir / REPORT_NAME).write_text("\n".join(report), encoding="utf-8")
    print(f"完成：{len(ordered_steps)} 个共同时间点，CSV={csv_path}", flush=True)


if __name__ == "__main__":
    main()
