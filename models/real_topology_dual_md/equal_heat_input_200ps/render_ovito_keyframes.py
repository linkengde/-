#!/usr/bin/env python3
"""用 OVITO 将 B 与 M3* 加热轨迹的指定时刻导出为三维对照图。"""

from __future__ import annotations

import argparse
import csv
import gc
import os
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont
from ovito.io import import_file
from ovito.modifiers import ComputePropertyModifier
from ovito.vis import TachyonRenderer, Viewport


ROOT = Path(__file__).resolve().parent
OUTPUT = ROOT / "ovito_keyframes_3d"
RUN_DIR = Path("/tmp/ag_b_m3star_equal_source_200ps")
FONT_PATH = "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc"
AG_COLOR = (94, 174, 232)
SKELETON_COLOR = (0, 0, 0)
RENDER_SIZE = (1200, 900)
KEY_TIMES_PS = (0, 20, 52, 55, 66, 70, 90, 100, 150, 200)


def frame_path(model: str, time_ps: int) -> Path:
    """按模拟脚本的真实时间和步号命名规则查找 OVITO dump 帧。"""
    step = round(time_ps / 0.0005)
    return RUN_DIR / model / f"frame_{time_ps:07.3f}ps_step{step:07d}.dump"


def styled_pipeline(path: Path):
    """导入单帧并设置 Ag 与 Ti3SiC2 骨架的统一颜色和半径。"""
    pipeline = import_file(str(path))
    pipeline.source.data.cell.display.enabled = False
    pipeline.modifiers.append(
        ComputePropertyModifier(
            output_property="Color",
            expressions=[
                "(ParticleType == 4) ? 0.369 : 0.0",
                "(ParticleType == 4) ? 0.682 : 0.0",
                "(ParticleType == 4) ? 0.910 : 0.0",
            ],
        )
    )
    pipeline.modifiers.append(
        ComputePropertyModifier(
            output_property="Radius",
            expressions=["(ParticleType == 4) ? 1.55 : 1.45"],
        )
    )
    pipeline.add_to_scene()
    return pipeline


def render_view(pipeline, output: Path, target: np.ndarray, offset: np.ndarray,
                fov: float) -> None:
    """使用 Tachyon 离屏渲染器导出固定视角的 OVITO 三维结构帧。"""
    viewport = Viewport(type=Viewport.Type.PERSPECTIVE)
    viewport.camera_pos = target + offset
    viewport.camera_dir = -offset
    viewport.camera_up = (0.0, 0.0, 1.0)
    viewport.fov = fov
    viewport.render_image(
        size=RENDER_SIZE,
        filename=str(output),
        renderer=TachyonRenderer(),
        background=(1.0, 1.0, 1.0),
    )


def make_comparison(png_b: Path, png_m: Path, output: Path, time_ps: int,
                    view_label: str) -> None:
    """将相同 OVITO 视角的两模型渲染帧并排并添加中文标注。"""
    font_title = ImageFont.truetype(FONT_PATH, 30)
    font_label = ImageFont.truetype(FONT_PATH, 30)
    font_small = ImageFont.truetype(FONT_PATH, 22)
    images = [Image.open(png_b).convert("RGB"), Image.open(png_m).convert("RGB")]
    canvas = Image.new("RGB", (RENDER_SIZE[0] * 2, RENDER_SIZE[1] + 160), "white")
    draw = ImageDraw.Draw(canvas)
    draw.text((36, 18), f"Ag/Ti3SiC2 结构演化｜{time_ps} ps｜{view_label}",
              fill=(25, 31, 37), font=font_title)
    for index, (image, name, color) in enumerate(
        zip(images, ("纳米 B", "微米 M3*"), ((42, 104, 173), (194, 75, 61)))
    ):
        x = index * RENDER_SIZE[0]
        canvas.paste(image, (x, 110))
        draw.rounded_rectangle((x + 18, 122, x + 188, 166), radius=6,
                               fill=(255, 255, 255), outline=(215, 215, 215), width=2)
        draw.text((x + 30, 127), name, fill=color, font=font_label)
    legend_y = RENDER_SIZE[1] + 135
    draw.ellipse((1200, legend_y - 11, 1222, legend_y + 11), fill=AG_COLOR)
    draw.text((1232, legend_y - 16), "Ag（浅蓝）", fill=(40, 45, 50), font=font_small)
    draw.ellipse((1430, legend_y - 11, 1452, legend_y + 11), fill=SKELETON_COLOR)
    draw.text((1462, legend_y - 16), "Ti3SiC2 骨架（黑）", fill=(40, 45, 50), font=font_small)
    output.parent.mkdir(parents=True, exist_ok=True)
    canvas.save(output, quality=95)


def render_time(time_ps: int, output_dir: Path) -> dict[str, str | int]:
    """为一个物理时刻导出全域喷溅视图与材料区细节视图。"""
    path_b = frame_path("B", time_ps)
    path_m = frame_path("M3_star", time_ps)
    for path in (path_b, path_m):
        if not path.exists():
            raise FileNotFoundError(f"缺少真实 MD 帧，未生成插值帧：{path}")

    pipeline_b = styled_pipeline(path_b)
    pipeline_m = styled_pipeline(path_m)
    data_b = pipeline_b.compute()
    data_m = pipeline_m.compute()
    z_b = np.asarray(data_b.particles["Position"])[:, 2]
    z_m = np.asarray(data_m.particles["Position"])[:, 2]
    z_max = float(max(z_b.max(), z_m.max()))
    z_min = float(min(z_b.min(), z_m.min()))
    z_span = max(250.0, z_max - z_min)

    prefix = f"t{time_ps:03d}ps"
    temp_b = output_dir / f".{prefix}_B.png"
    temp_m = output_dir / f".{prefix}_M3star.png"

    # 全域图按两模型合并后的高度范围调整相机，保证同一时刻使用同一比例。
    overview_target = np.array([100.0, 100.0, (z_min + z_max) / 2.0])
    distance = max(650.0, z_span * 1.8)
    overview_offset = np.array([distance * 0.70, -distance, distance * 0.48])
    # OVITO 的 perspective fov 单位是弧度，不是角度。
    render_view(pipeline_b, temp_b, overview_target, overview_offset, 0.58)
    render_view(pipeline_m, temp_m, overview_target, overview_offset, 0.58)
    overview_output = output_dir / f"{prefix}_3D_overview.png"
    make_comparison(temp_b, temp_m, overview_output, time_ps, "全域喷溅视图")

    # 细节图固定对准触头材料区，便于比较骨架、Ag 通道和近表面变化。
    detail_target = np.array([100.0, 100.0, 150.0])
    detail_offset = np.array([340.0, -520.0, 300.0])
    render_view(pipeline_b, temp_b, detail_target, detail_offset, 0.54)
    render_view(pipeline_m, temp_m, detail_target, detail_offset, 0.54)
    detail_output = output_dir / f"{prefix}_3D_detail.png"
    make_comparison(temp_b, temp_m, detail_output, time_ps, "材料区细节视图")

    pipeline_b.remove_from_scene()
    pipeline_m.remove_from_scene()
    for path in (temp_b, temp_m):
        path.unlink(missing_ok=True)
    del data_b, data_m, pipeline_b, pipeline_m
    gc.collect()
    return {
        "time_ps": time_ps,
        "B_dump": str(path_b.relative_to(ROOT)),
        "M3_star_dump": str(path_m.relative_to(ROOT)),
        "overview_png": str(overview_output.relative_to(ROOT)),
        "detail_png": str(detail_output.relative_to(ROOT)),
        "combined_z_max_A": f"{z_max:.6f}",
    }


def main() -> None:
    global RUN_DIR
    parser = argparse.ArgumentParser(description="导出 B 与 M3* 的 OVITO 三维关键帧")
    parser.add_argument("--times", nargs="+", type=int, default=list(KEY_TIMES_PS))
    parser.add_argument("--output", type=Path, default=OUTPUT)
    parser.add_argument("--run-dir", type=Path, default=RUN_DIR)
    args = parser.parse_args()
    # 服务器没有桌面会话时，使用已下载的 Xvfb 与 Mesa 软件 Vulkan 驱动。
    os.environ.setdefault("QT_QPA_PLATFORM", "xcb")
    RUN_DIR = args.run_dir.expanduser().resolve()
    output_dir = args.output
    output_dir.mkdir(parents=True, exist_ok=True)
    rows = [render_time(time_ps, output_dir) for time_ps in args.times]
    with (output_dir / "ovito_keyframes_index.csv").open(
        "w", newline="", encoding="utf-8-sig"
    ) as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    (output_dir / "README.md").write_text(
        "# OVITO 三维关键帧\n\n"
        "图片直接由 OVITO 读取对应 MD dump 帧并用 Tachyon 渲染；没有插值原子坐标。"
        "每个时刻包含全域喷溅视图与材料区细节视图。纳米 B 为蓝色标签，微米拓扑代表模型 M3* 为红色标签；"
        "两者都显示在相同的 200×200×300 Å 模拟盒中，M3* 不是字面尺寸的微米模型。"
        "结构中 Ag 为浅蓝色，Ti₃SiC₂ 固定骨架为黑色。\n",
        encoding="utf-8",
    )
    print(f"已导出 {len(rows)} 个真实时间帧，每帧两种相机视图：{output_dir}")


if __name__ == "__main__":
    main()
