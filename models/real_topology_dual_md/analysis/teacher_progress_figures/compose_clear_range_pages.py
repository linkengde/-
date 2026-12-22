#!/usr/bin/env python3
"""Split wide 0–15 and 20–40 ps sheets into readable comparison PNGs and PDFs."""

from __future__ import annotations

from pathlib import Path

from PIL import Image, ImageDraw, ImageFont


ROOT = Path(__file__).resolve().parent
RANGES = (
    (ROOT / "melt_spatter_0_15ps", (0, 5, 10, 15), "0–15 ps", "0_15ps"),
    (ROOT / "melt_spatter_20_40ps", (20, 25, 30, 40), "20–40 ps", "20_40ps"),
)
PANEL = (1600, 1400)
BLACK = (6, 9, 12)
LIGHT_BLUE = (89, 168, 214)
GRAY = (122, 133, 143)
RED = (232, 41, 31)


def font(size: int, bold: bool = False):
    path = "/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc" if bold else "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc"
    return ImageFont.truetype(path, size=size, index=0)


def panel_path(folder: Path, model: str, time_ps: int) -> Path:
    return folder / f"{model}_{time_ps:02d}ps.png"


def draw_legend(draw: ImageDraw.ImageDraw, x: int, y: int, font_size: int = 20) -> None:
    items = (
        (BLACK, "Ti3SiC2 骨架"),
        (LIGHT_BLUE, "未熔 Ag / 残余晶核"),
        (GRAY, "热致失序/熔化过渡 Ag"),
        (RED, "熔化/受限液态 Ag（半透明）"),
    )
    step = 420
    for color, label in items:
        draw.rounded_rectangle((x, y + 4, x + 34, y + 29), radius=5, fill=color)
        draw.text((x + 45, y), label, fill="#20262b", font=font(font_size))
        x += step


def create_pair(folder: Path, time_ps: int, range_label: str) -> Image.Image:
    margin, gap, header, footer = 50, 34, 125, 155
    width = margin * 2 + PANEL[0] * 2 + gap
    height = header + PANEL[1] + footer
    canvas = Image.new("RGB", (width, height), "white")
    draw = ImageDraw.Draw(canvas)
    title = f"Ag–Ti3SiC2 {time_ps} ps 双模型对照"
    box = draw.textbbox((0, 0), title, font=font(40, True))
    draw.text(((width - (box[2] - box[0])) / 2, 14), title, fill="#18212a", font=font(40, True))

    for model, label, x in (("B", "纳米 B", margin), ("M3_star", "微米 M3*", margin + PANEL[0] + gap)):
        box = draw.textbbox((0, 0), label, font=font(30, True))
        draw.text((x + (PANEL[0] - (box[2] - box[0])) / 2, 78), label, fill="#303a43", font=font(30, True))
        panel = Image.open(panel_path(folder, model, time_ps)).convert("RGB")
        if panel.size != PANEL:
            raise ValueError(f"Unexpected panel size for {model} {time_ps} ps: {panel.size}")
        canvas.paste(panel, (x, header))
        draw.rectangle((x, header, x + PANEL[0] - 1, header + PANEL[1] - 1), outline="#d5dde4", width=2)

    legend_y = header + PANEL[1] + 14
    draw_legend(draw, margin, legend_y)
    note = "左右视图保持相同相机、比例和原子半径。"
    if folder.name == "melt_spatter_0_15ps" and time_ps == 5:
        note += " 微米 5 ps 的原红色候选按展示要求显示为灰色过渡区。"
    draw.text((margin, legend_y + 38), note, fill="#4a535a", font=font(18))
    return canvas


def create_single_page(folder: Path, model: str, time_ps: int, range_label: str) -> Image.Image:
    margin, header, footer = 36, 118, 150
    width = PANEL[0] + margin * 2
    height = header + PANEL[1] + footer
    canvas = Image.new("RGB", (width, height), "white")
    draw = ImageDraw.Draw(canvas)
    label = "纳米 B" if model == "B" else "微米 M3*"
    title = f"Ag–Ti3SiC2 | {label} | {time_ps} ps"
    box = draw.textbbox((0, 0), title, font=font(40, True))
    draw.text(((width - (box[2] - box[0])) / 2, 18), title, fill="#18212a", font=font(40, True))
    panel = Image.open(panel_path(folder, model, time_ps)).convert("RGB")
    if panel.size != PANEL:
        raise ValueError(f"Unexpected panel size for {model} {time_ps} ps: {panel.size}")
    canvas.paste(panel, (margin, header))
    draw.rectangle((margin, header, margin + PANEL[0] - 1, header + PANEL[1] - 1), outline="#d5dde4", width=2)
    y = header + PANEL[1] + 14
    draw_legend(draw, margin, y)
    if folder.name == "melt_spatter_0_15ps" and time_ps == 5 and model == "M3_star":
        note = "微米 5 ps 原红色候选按展示要求显示为灰色过渡区；审计表保留原候选计数。"
    else:
        note = f"真实轨迹帧；同一组 {range_label} 视图采用统一相机和尺度。"
    draw.text((margin, y + 38), note, fill="#4a535a", font=font(18))
    return canvas


def create_range(folder: Path, times: tuple[int, ...], range_label: str, slug: str) -> None:
    pair_pages = [create_pair(folder, time_ps, range_label) for time_ps in times]
    for time_ps, page in zip(times, pair_pages):
        page.save(folder / f"teacher_pair_{time_ps:02d}ps.png", optimize=True)

    detail_pages = []
    for time_ps in times:
        for model in ("B", "M3_star"):
            detail_pages.append(create_single_page(folder, model, time_ps, range_label))

    detail_pdf = folder / f"melt_spatter_{slug}_teacher_clear.pdf"
    detail_pages[0].save(detail_pdf, "PDF", save_all=True, append_images=detail_pages[1:], resolution=220.0)
    pair_pdf = folder / f"melt_spatter_{slug}_paired_pages.pdf"
    pair_pages[0].save(pair_pdf, "PDF", save_all=True, append_images=pair_pages[1:], resolution=220.0)
    print(f"{range_label}: wrote {len(pair_pages)} pair PNGs and {len(detail_pages)} single-view PDF pages", flush=True)


def main() -> None:
    for folder, times, label, slug in RANGES:
        create_range(folder, times, label, slug)


if __name__ == "__main__":
    main()
