#!/usr/bin/env python3
"""比较 B 与 M3 的表面凹陷候选和动态 Ag 脱耦演化。

所有凹陷面积均为固定表面窗口内的二维投影面积；末帧飞离计数只表示满足
瞬时高度、邻距和向上速度条件的已脱耦 Ag 原子，不等同于液滴或团簇喷溅。
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree


HERE = Path(__file__).resolve().parent
XRT_ROOT = HERE.parent
MD_ROOT = XRT_ROOT.parent
sys.path.insert(0, str(MD_ROOT / "analysis"))
sys.path.insert(0, str(HERE))
from analyze_regions import read_frame  # noqa: E402
from compare_melt_pit_roi import candidate_mask, roi_statistics  # noqa: E402


for _font_path in (
    Path("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc"),
    Path("/usr/share/fonts/truetype/wqy/wqy-zenhei.ttc"),
):
    if _font_path.is_file():
        font_manager.fontManager.addfont(str(_font_path))
        plt.rcParams["font.family"] = font_manager.FontProperties(fname=str(_font_path)).get_name()
        break

MODELS = {
    "纳米 B": XRT_ROOT / "finer_review" / "B",
    "微米 M3": XRT_ROOT / "micro_review" / "M3",
}
TIMES = (32.1, 32.6, 38.6, 39.1, 40.1)
SURFACE_Z_A = 200.0
ESCAPE_Z_A = 210.0
MIN_NEAREST_A = 8.0
BOX_XY_A = 200.0


def tag_for_time(time_ps: float) -> str:
    """返回检查点目录使用的时间标签。"""
    return f"{time_ps:.1f}".replace(".", "p") + "ps"


def frame_and_summary(model_root: Path, time_ps: float) -> tuple[Path, dict, Path]:
    """读取指定检查点的末帧和累计 TTM 状态。"""
    folder = model_root / f"heat_to_{tag_for_time(time_ps)}"
    frames = sorted(folder.glob("frame_*.dump.gz"))
    if not frames:
        raise FileNotFoundError(f"没有找到 {time_ps:.1f} ps 的 OVITO 帧：{folder}")
    summary_path = folder / "continuation_summary.json"
    if not summary_path.is_file():
        raise FileNotFoundError(summary_path)
    return frames[-1], json.loads(summary_path.read_text(encoding="utf-8")), summary_path


def end_state_escape_count(frame_path: Path, detached_ids: list[int]) -> dict:
    """计算已脱耦 Ag 中末帧仍高于表面、远离 Ag 且向上运动的个数。"""
    frame = read_frame(frame_path)
    is_ag = frame["types"] == 4
    ag_ids = frame["ids"][is_ag]
    positions = frame["positions"][is_ag]
    velocities = frame["velocities"][is_ag]
    if not detached_ids:
        return {"ttm_detached_count": 0, "above_surface_separated_upward_count": 0,
                "detached_max_z_A": None, "all_detached_min_pair_A": None,
                "detached_cluster_count_at_4A": 0}

    id_to_index = {int(atom_id): index for index, atom_id in enumerate(ag_ids)}
    indices = np.asarray([id_to_index[int(atom_id)] for atom_id in detached_ids], dtype=int)
    detached_positions = positions[indices]
    detached_velocities = velocities[indices]

    # 用 x/y 周期边界和非周期 z 建树，z 平移只是为 cKDTree 周期盒构造服务。
    coords = np.column_stack((positions[:, 0] % BOX_XY_A,
                              positions[:, 1] % BOX_XY_A,
                              positions[:, 2] + 5000.0))
    tree = cKDTree(coords, boxsize=[BOX_XY_A, BOX_XY_A, 10000.0])
    query = np.column_stack((detached_positions[:, 0] % BOX_XY_A,
                             detached_positions[:, 1] % BOX_XY_A,
                             detached_positions[:, 2] + 5000.0))
    nearest_distances, _ = tree.query(query, k=2)
    nearest_other_ag = nearest_distances[:, 1]
    active = (
        (detached_positions[:, 2] > ESCAPE_Z_A)
        & (nearest_other_ag > MIN_NEAREST_A)
        & (detached_velocities[:, 2] > 0.0)
    )

    # 已脱耦原子之间按同一 4 Å 连通准则计数，防止把分散原子称为团簇。
    detached_coords = np.column_stack((detached_positions[:, 0] % BOX_XY_A,
                                       detached_positions[:, 1] % BOX_XY_A,
                                       detached_positions[:, 2] + 5000.0))
    pairs = cKDTree(detached_coords, boxsize=[BOX_XY_A, BOX_XY_A, 10000.0]).query_pairs(
        4.0, output_type="ndarray"
    )
    graph = coo_matrix(
        (np.ones(len(pairs), dtype=np.uint8), (pairs[:, 0], pairs[:, 1])),
        shape=(len(detached_ids), len(detached_ids)),
    ).tocsr()
    component_count, labels = connected_components(graph, directed=False)
    sizes = np.bincount(labels) if len(labels) else np.array([], dtype=int)
    cluster_count = int(np.count_nonzero(sizes > 1))

    if len(detached_ids) > 1:
        delta = detached_positions[:, None, :] - detached_positions[None, :, :]
        delta[:, :, :2] -= BOX_XY_A * np.rint(delta[:, :, :2] / BOX_XY_A)
        pair_distances = np.sqrt(np.sum(delta * delta, axis=2))
        np.fill_diagonal(pair_distances, np.inf)
        min_pair = float(pair_distances.min())
    else:
        min_pair = None

    return {
        "ttm_detached_count": int(len(detached_ids)),
        "above_surface_separated_upward_count": int(active.sum()),
        "detached_max_z_A": float(detached_positions[:, 2].max()),
        "all_detached_min_pair_A": min_pair,
        "detached_cluster_count_at_4A": cluster_count,
        "escape_filter": (
            f"已脱耦 Ag 且 z>{ESCAPE_Z_A:.0f} Å、最近其他 Ag>{MIN_NEAREST_A:.0f} Å、vz>0"
        ),
    }


def scan_detachment_events() -> list[dict]:
    """合并所有已保存的分段日志中的新 TTM 脱耦事件。"""
    events = []
    for model_name, model_root in MODELS.items():
        for summary_path in sorted(model_root.glob("heat_to_*/continuation_summary.json")):
            summary = json.loads(summary_path.read_text(encoding="utf-8"))
            for event in summary.get("detachment_events_this_segment", []):
                events.append({"model": model_name, **event,
                               "checkpoint": str(summary_path.parent.relative_to(XRT_ROOT))})
    return sorted(events, key=lambda row: (row["model"], row["time_ps"]))


def main() -> None:
    cold = {
        name: root / "cold_checkpoint" / "frame_0.dump.gz"
        for name, root in MODELS.items()
    }
    results = {name: [] for name in MODELS}
    for model_name, model_root in MODELS.items():
        for time_ps in TIMES:
            heated, summary, summary_path = frame_and_summary(model_root, time_ps)
            stats = roi_statistics(candidate_mask(cold[model_name], heated))
            escape = end_state_escape_count(heated, summary["detached_atom_ids_from_ttm"])
            results[model_name].append({
                "time_ps": time_ps,
                "frame": str(heated.relative_to(XRT_ROOT)),
                "summary": str(summary_path.relative_to(XRT_ROOT)),
                "roi_surface_candidate": stats,
                "detachment_endpoint": escape,
                "source_total_eV": summary["source_total_eV"],
                "electron_to_lattice_total_eV": summary["electron_to_lattice_total_eV"],
                "energy_ledger_residual_eV": summary["energy_ledger_residual_eV"],
                "maximum_force_seen_eV_A": summary["mobile_ag_force_max_seen_eV_A"],
            })

    out_dir = HERE / "continuation_to_40p1ps"
    out_dir.mkdir(parents=True, exist_ok=True)
    events = scan_detachment_events()
    payload = {
        "window_A": [50.0, 150.0, 10.0, 115.0],
        "surface_candidate_rule": (
            "5 Å 网格；初始表面z≥180 Å、表面退缩≥5 Å、邻近35 Å局部边缘高差≥10 Å；"
            "窗口内二维八邻接，不跨窗口边界连接"
        ),
        "active_detachment_rule": (
            "仅对已从TTM网格脱耦Ag统计末帧 z>210 Å、最近其他Ag>8 Å、vz>0 的原子"
        ),
        "times_ps": list(TIMES),
        "models": results,
        "events": events,
        "interpretation_limit": (
            "表面候选是二维投影指标，不是三维熔池体积；TTM脱耦计数与末帧仍上升的单原子数"
            "均不是多原子喷溅团簇数。两模型吸收总热量不同，拓扑因果比较需谨慎。"
        ),
    }
    (out_dir / "comparison.json").write_text(
        json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    with (out_dir / "detachment_events.csv").open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=[
            "model", "time_ps", "step", "atom_id", "z_A", "vz_A_ps",
            "nearest_Ag_A", "checkpoint"
        ])
        writer.writeheader()
        writer.writerows(events)

    fig, axes = plt.subplots(2, 1, figsize=(9.5, 8.0), sharex=True, constrained_layout=True)
    colors = {"纳米 B": "#2369a1", "微米 M3": "#d94f3d"}
    for model_name, rows in results.items():
        times = [row["time_ps"] for row in rows]
        largest = [row["roi_surface_candidate"]["largest_component_area_A2"] for row in rows]
        raw = [row["detachment_endpoint"]["ttm_detached_count"] for row in rows]
        active = [row["detachment_endpoint"]["above_surface_separated_upward_count"] for row in rows]
        axes[0].plot(times, largest, "o-", color=colors[model_name], linewidth=2,
                     label=model_name)
        axes[1].plot(times, raw, "o-", color=colors[model_name], linewidth=1.8,
                     label=f"{model_name}：累计 TTM 脱耦")
        axes[1].plot(times, active, "s--", color=colors[model_name], linewidth=1.8,
                     label=f"{model_name}：末帧仍离面上升")

    axes[0].set_title("固定窗口内最大连续表面凹陷候选面积")
    axes[0].set_ylabel("二维投影面积（Å²）")
    axes[0].grid(True, alpha=0.25)
    axes[0].legend(frameon=False, ncol=2)
    axes[1].set_title("TTM 脱耦与末帧飞离候选数量")
    axes[1].set_xlabel("时间（ps）")
    axes[1].set_ylabel("Ag 原子数")
    axes[1].grid(True, alpha=0.25)
    axes[1].legend(frameon=False, ncol=2, fontsize=9)
    axes[1].set_xticks(TIMES)
    fig.suptitle("纳米 B 与微米 M3：32.1–40.1 ps 对照", fontsize=14)
    fig.text(0.5, -0.015,
             "凹陷面积不是三维熔池体积；脱耦原子不是喷溅团簇。",
             ha="center", fontsize=10)
    fig.savefig(out_dir / "B_M3_32p1_to_40p1ps_progress.png", dpi=220, bbox_inches="tight")
    plt.close(fig)
    print(json.dumps({
        model: [{
            "time_ps": row["time_ps"],
            "largest_area_A2": row["roi_surface_candidate"]["largest_component_area_A2"],
            "raw_detached": row["detachment_endpoint"]["ttm_detached_count"],
            "end_active": row["detachment_endpoint"]["above_surface_separated_upward_count"],
        } for row in rows] for model, rows in results.items()
    }, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
