#!/usr/bin/env python3
"""跟踪指定表面位置的局部退缩，并绘制熔坑候选区演化图。"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import convolve

from analyze_melt_pit import BOX_XY_A, surface_fields


def local_average(field: np.ndarray, valid: np.ndarray, kernel: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """按初始表面有效格点计算周期边界下的局部平均值和覆盖率。"""
    weights = valid.astype(float)
    numerator = convolve(np.nan_to_num(field, nan=0.0) * weights, kernel, mode="wrap")
    denominator = convolve(weights, kernel, mode="wrap")
    area = float(kernel.sum())
    average = np.full_like(numerator, np.nan, dtype=float)
    coverage = denominator / area
    np.divide(numerator, denominator, out=average, where=denominator > 0)
    return average, coverage


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path, help="冷态初始帧")
    parser.add_argument("output", type=Path, help="图像及JSON输出目录")
    parser.add_argument("--frame", action="append", required=True,
                        help="以标签=路径指定一个加热帧，可重复")
    parser.add_argument("--center-x", type=float, required=True,
                        help="局部熔坑候选中心x坐标，单位Å")
    parser.add_argument("--center-y", type=float, required=True,
                        help="局部熔坑候选中心y坐标，单位Å")
    parser.add_argument("--bin-a", type=float, default=5.0,
                        help="表面网格尺寸，单位Å")
    args = parser.parse_args()

    # 中心圆盘半径为10 Å；参照环带位于15–35 Å，用中心与环带的差分
    # 消除整个表面共同下移的影响。
    bin_count = int(round(BOX_XY_A / args.bin_a))
    grid = np.arange(-7, 8, dtype=float)
    xx, yy = np.meshgrid(grid, grid, indexing="ij")
    radius = np.sqrt(xx**2 + yy**2)
    center_kernel = (radius <= 2.0).astype(float)
    rim_kernel = ((radius >= 3.0) & (radius <= 7.0)).astype(float)

    _, initial_height, _, ag_total = surface_fields(args.reference, bin_count, 20.0)
    valid = np.isfinite(initial_height) & (initial_height >= 180.0)
    initial_center, center_coverage = local_average(initial_height, valid, center_kernel)
    initial_rim, rim_coverage = local_average(initial_height, valid, rim_kernel)
    ix = int((args.center_x % BOX_XY_A) / args.bin_a)
    iy = int((args.center_y % BOX_XY_A) / args.bin_a)

    frames: list[tuple[str, Path]] = []
    for item in args.frame:
        if "=" not in item:
            raise ValueError("--frame 格式必须为 标签=文件路径")
        label, path = item.split("=", 1)
        frames.append((label, Path(path)))

    reports = []
    crops = [("Initial", initial_height)]
    x0, y0 = ix, iy
    crop_radius = max(1, int(round(40.0 / args.bin_a)))
    row_indices = (np.arange(x0 - crop_radius, x0 + crop_radius + 1) % bin_count)
    col_indices = (np.arange(y0 - crop_radius, y0 + crop_radius + 1) % bin_count)
    for label, path in frames:
        _, heated_height, _, heated_ag_total = surface_fields(path, bin_count, 20.0)
        if heated_ag_total != ag_total:
            raise RuntimeError(f"{label}帧的Ag总数与冷态帧不一致")
        center_mean, center_cov = local_average(heated_height, valid, center_kernel)
        rim_mean, rim_cov = local_average(heated_height, valid, rim_kernel)
        center_drop = initial_center - center_mean
        rim_drop = initial_rim - rim_mean
        excess_recession = center_drop - rim_drop
        result = {
            "label": label,
            "frame": str(path.resolve()),
            "pit_center_xy_A": [args.center_x, args.center_y],
            "center_mean_surface_z_A": float(center_mean[ix, iy]),
            "rim_mean_surface_z_A": float(rim_mean[ix, iy]),
            "center_recession_A": float(center_drop[ix, iy]),
            "rim_recession_A": float(rim_drop[ix, iy]),
            "center_minus_rim_recession_A": float(excess_recession[ix, iy]),
            "center_valid_coverage": float(center_cov[ix, iy]),
            "rim_valid_coverage": float(rim_cov[ix, iy]),
            "candidate_rule": "中心半径≤10 Å，环带15–35 Å；中心退缩≥20 Å且超过环带退缩≥15 Å",
        }
        reports.append(result)
        crops.append((label, heated_height))

    # 绘制同一位置的冷态和加热表面高度，显示凹陷是否具有固定位置和持续性。
    args.output.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(1, len(crops), figsize=(4.1 * len(crops), 4.2),
                             constrained_layout=True, squeeze=False)
    last_image = None
    for axis, (label, heights) in zip(axes[0], crops):
        crop = heights[np.ix_(row_indices, col_indices)]
        last_image = axis.imshow(
            crop.T, origin="lower", interpolation="nearest", aspect="equal",
            extent=[args.center_x - crop_radius * args.bin_a,
                    args.center_x + (crop_radius + 1) * args.bin_a,
                    args.center_y - crop_radius * args.bin_a,
                    args.center_y + (crop_radius + 1) * args.bin_a],
            vmin=0.0, vmax=200.0, cmap="viridis",
        )
        axis.scatter([args.center_x], [args.center_y], marker="+", s=70,
                     color="red", linewidths=1.7)
        axis.set_title(label)
        axis.set_xlabel("x (Å)")
        axis.set_ylabel("y (Å)")
    if last_image is not None:
        fig.colorbar(last_image, ax=axes[0].tolist(), label="Maximum Ag surface height z (Å)", shrink=0.82)
    image_path = args.output / "local_surface_evolution.png"
    fig.savefig(image_path, dpi=180)
    plt.close(fig)

    summary = {
        "reference_frame": str(args.reference.resolve()),
        "pit_center_xy_A": [args.center_x, args.center_y],
        "surface_grid_bin_A": args.bin_a,
        "center_disk_radius_A": 10.0,
        "rim_annulus_A": [15.0, 35.0],
        "initial_center_mean_surface_z_A": float(initial_center[ix, iy]),
        "initial_rim_mean_surface_z_A": float(initial_rim[ix, iy]),
        "initial_center_valid_coverage": float(center_coverage[ix, iy]),
        "initial_rim_valid_coverage": float(rim_coverage[ix, iy]),
        "frames": reports,
        "interpretation_note": (
            "局部中心相对环带持续退缩是表面熔坑候选的几何证据；"
            "仍需结合原子结构和更长时间的稳定性判断，不能单独证明液相或真实蒸发。"
        ),
        "plot": str(image_path.resolve()),
    }
    (args.output / "local_surface_evolution.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
