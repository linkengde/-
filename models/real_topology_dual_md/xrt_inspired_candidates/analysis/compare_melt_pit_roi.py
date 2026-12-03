#!/usr/bin/env python3
"""对比 B 与 M3 在固定表面窗口内的凹陷候选面积。"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import ListedColormap
from matplotlib.patches import Rectangle
import numpy as np
from scipy.ndimage import label, maximum_filter


HERE = Path(__file__).resolve().parent
XRT_ROOT = HERE.parent
MD_ROOT = XRT_ROOT.parent
sys.path.insert(0, str(MD_ROOT / "analysis"))
from analyze_melt_pit import surface_fields  # noqa: E402

for _font_path in (
    Path("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc"),
    Path("/usr/share/fonts/truetype/wqy/wqy-zenhei.ttc"),
):
    if _font_path.is_file():
        font_manager.fontManager.addfont(str(_font_path))
        plt.rcParams["font.family"] = font_manager.FontProperties(fname=str(_font_path)).get_name()
        break


BIN_A = 5.0
BOX_A = 200.0
ROI_A = (50.0, 150.0, 10.0, 115.0)
TIMES = {
    "32.1 ps": ("32p1ps", "32.100ps_step64200"),
    "32.6 ps": ("32p6ps", "32.600ps_step65200"),
}
MODELS = {
    "纳米 B": XRT_ROOT / "finer_review" / "B",
    "微米 M3": XRT_ROOT / "micro_review" / "M3",
}


def candidate_mask(initial_path: Path, heated_path: Path) -> np.ndarray:
    """用与主筛查脚本相同的高度退缩规则生成二维候选掩膜。"""
    bins = int(BOX_A / BIN_A)
    _, initial_height, _, _ = surface_fields(initial_path, bins, 20.0)
    _, heated_height, _, _ = surface_fields(heated_path, bins, 20.0)
    valid = np.isfinite(initial_height) & (initial_height >= 180.0)
    heated_filled = np.nan_to_num(heated_height, nan=0.0)
    height_drop = heated_filled - initial_height
    rim_height = maximum_filter(heated_filled, size=7, mode="wrap")
    return valid & (height_drop <= -5.0) & ((rim_height - heated_filled) >= 10.0)


def roi_statistics(mask: np.ndarray) -> dict:
    """在固定观察窗口内统计候选面积及最大八邻接连续区。"""
    x0, x1, y0, y1 = (int(round(value / BIN_A)) for value in ROI_A)
    cropped = mask[x0:x1, y0:y1]
    labels, count = label(cropped, structure=np.ones((3, 3), dtype=int))
    sizes = np.bincount(labels.ravel())[1:] if count else np.array([], dtype=int)
    return {
        "roi_A": list(ROI_A),
        "candidate_cells": int(cropped.sum()),
        "candidate_area_A2": float(cropped.sum() * BIN_A**2),
        "largest_component_cells": int(sizes.max()) if len(sizes) else 0,
        "largest_component_area_A2": float(sizes.max() * BIN_A**2) if len(sizes) else 0.0,
        "connectivity": "二维八邻接，不跨观察窗口边界连接",
    }


def main() -> None:
    initial_frames = {
        label_text: root / "cold_checkpoint" / "frame_0.dump.gz"
        for label_text, root in MODELS.items()
    }
    results: dict[str, dict] = {}
    masks: dict[tuple[str, str], np.ndarray] = {}
    for model_name, root in MODELS.items():
        results[model_name] = {}
        for time_label, (folder, frame_stub) in TIMES.items():
            heated_frame = root / f"heat_to_{folder}" / f"frame_{frame_stub}.dump.gz"
            if not heated_frame.is_file():
                raise FileNotFoundError(heated_frame)
            mask = candidate_mask(initial_frames[model_name], heated_frame)
            masks[(model_name, time_label)] = mask
            results[model_name][time_label] = roi_statistics(mask)

    out_dir = HERE / "melt_pit_32p6ps"
    out_dir.mkdir(parents=True, exist_ok=True)
    json_path = out_dir / "roi_comparison.json"
    json_path.write_text(json.dumps(results, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    # 用统一色标和同一视角并排显示两个时间点，虚线框表示统一统计窗口。
    fig, axes = plt.subplots(2, 2, figsize=(11, 8), constrained_layout=False)
    colors = ListedColormap(["#f4f4f4", "#e67822"])
    for row, model_name in enumerate(MODELS):
        for col, time_label in enumerate(TIMES):
            axis = axes[row, col]
            axis.imshow(
                masks[(model_name, time_label)].T.astype(int),
                origin="lower",
                extent=(0, BOX_A, 0, BOX_A),
                interpolation="nearest",
                aspect="equal",
                cmap=colors,
                vmin=0,
                vmax=1,
            )
            x0, x1, y0, y1 = ROI_A
            axis.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0,
                                     fill=False, edgecolor="#1d3557", linewidth=1.6,
                                     linestyle="--"))
            stat = results[model_name][time_label]
            axis.set_title(
                f"{model_name}｜{time_label}\n"
                f"窗口内候选 {stat['candidate_area_A2']:.0f} Å²；"
                f"最大连续区 {stat['largest_component_area_A2']:.0f} Å²"
            )
            axis.set_xlabel("x (Å)")
            axis.set_ylabel("y (Å)")
            axis.tick_params(labelsize=9)
            axis.set_xlim(0, BOX_A)
            axis.set_ylim(0, BOX_A)
    fig.suptitle("Ag 表面凹陷候选的二维投影对照", fontsize=15, y=0.97)
    fig.subplots_adjust(left=0.08, right=0.98, top=0.90, bottom=0.12,
                        wspace=0.30, hspace=0.35)
    fig.text(
        0.5,
        0.035,
        "橙色为满足表面退缩筛查规则的格点；蓝色虚线框为统一统计窗口。候选面积不代表三维熔池体积。",
        ha="center",
        fontsize=10,
    )
    fig.savefig(out_dir / "B_M3_melt_pit_ROI_32p1_32p6ps.png", dpi=220, bbox_inches="tight")
    plt.close(fig)
    print(json.dumps(results, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
