#!/usr/bin/env python3
"""Compose OVITO-rendered PNGs into a labeled teacher-ready comparison sheet."""

from pathlib import Path

from PIL import Image, ImageDraw, ImageFont


HERE = Path(__file__).resolve().parent
TIMES = (0, 5, 10, 15)
SIZE = (1600, 1400)
BLACK = (6, 9, 12)
LIGHT_BLUE = (89, 168, 214)
GRAY = (122, 133, 143)
RED = (232, 41, 31)


def font(size: int, bold: bool = False):
    path = "/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc" if bold else "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc"
    return ImageFont.truetype(path, size=size, index=0)


def shared_content_crop() -> tuple[int, int, int, int]:
    boxes = []
    for model in ("B", "M3_star"):
        for time_ps in TIMES:
            image = Image.open(HERE / f"{model}_{time_ps:02d}ps.png").convert("L")
            box = image.point(lambda value: 255 if value < 245 else 0).getbbox()
            if box is not None:
                boxes.append(box)
    left, top = min(box[0] for box in boxes), min(box[1] for box in boxes)
    right, bottom = max(box[2] for box in boxes), max(box[3] for box in boxes)
    pad = int(max(right - left, bottom - top) * 0.07)
    crop_width, crop_height = right - left + 2 * pad, bottom - top + 2 * pad
    aspect = SIZE[0] / SIZE[1]
    if crop_width / crop_height < aspect:
        crop_width = int(crop_height * aspect + 0.999)
    else:
        crop_height = int(crop_width / aspect + 0.999)
    center_x, center_y = (left + right) / 2, (top + bottom) / 2
    x0, y0 = round(center_x - crop_width / 2), round(center_y - crop_height / 2)
    return x0, y0, x0 + crop_width, y0 + crop_height


def fit_panel(image: Image.Image, crop: tuple[int, int, int, int]) -> Image.Image:
    x0, y0, x1, y1 = crop
    background = Image.new("RGB", (x1 - x0, y1 - y0), "white")
    background.paste(image, (-x0, -y0))
    return background.resize((1360, 1190), Image.Resampling.LANCZOS)


def main() -> None:
    margin, side, head, foot, gap = 54, 138, 145, 220, 15
    width = margin * 2 + side + 4 * SIZE[0] + 3 * gap
    height = head + 2 * SIZE[1] + 3 * gap + foot
    canvas = Image.new("RGB", (width, height), "white")
    draw = ImageDraw.Draw(canvas)

    title = "Ag–Ti3SiC2 熔化与早期喷溅（0–15 ps）"
    box = draw.textbbox((0, 0), title, font=font(62, True))
    draw.text(((width - (box[2] - box[0])) / 2, 17), title, fill="#18212a", font=font(62, True))

    for col, time_ps in enumerate(TIMES):
        x = margin + side + col * (SIZE[0] + gap)
        label = f"{time_ps} ps"
        box = draw.textbbox((0, 0), label, font=font(44, True))
        draw.text((x + (SIZE[0] - (box[2] - box[0])) / 2, 82), label, fill="#303a43", font=font(44, True))

    crop = shared_content_crop()
    for row, (model, label) in enumerate((("B", "纳米"), ("M3_star", "微米"))):
        y = head + row * (SIZE[1] + gap)
        box = draw.textbbox((0, 0), label, font=font(46, True))
        draw.text((margin + (side - (box[2] - box[0])) / 2, y + SIZE[1] // 2 - 28), label,
                  fill="#2376a7", font=font(46, True))
        for col, time_ps in enumerate(TIMES):
            x = margin + side + col * (SIZE[0] + gap)
            image = Image.open(HERE / f"{model}_{time_ps:02d}ps.png").convert("RGB")
            if image.size != SIZE:
                raise ValueError(f"{model} {time_ps} ps panel size {image.size}, expected {SIZE}")
            # Use one crop for the whole range so every complete model is visible at a readable scale.
            fitted = fit_panel(image, crop)
            canvas.paste(fitted, (x + 120, y + 105))
            draw.rectangle((x, y, x + SIZE[0] - 1, y + SIZE[1] - 1), outline="#d5dde4", width=2)

    legend_y = head + 2 * SIZE[1] + 2 * gap + 24
    legend_items = [
        (BLACK, "Ti3SiC2 骨架"),
        (LIGHT_BLUE, "未熔 Ag（含初始结构失序）"),
        (GRAY, "加热新失序/熔化过渡 Ag"),
        (RED, "达到熔化判据的液态 Ag/喷溅熔滴（半透明）"),
    ]
    legend_start = margin + side
    legend_step = (width - legend_start - margin) // len(legend_items)
    for index, (color, label) in enumerate(legend_items):
        x = legend_start + index * legend_step
        draw.rounded_rectangle((x, legend_y + 5, x + 48, legend_y + 41), radius=6, fill=color)
        draw.text((x + 62, legend_y), label, fill="#20262b", font=font(30, True))
    note = "0 ps 已非 FCC 的 Ag 未达红色熔化判据前保持浅蓝；初始 FCC 加热新失序为灰色；满足迁移/熔化判据后标红。M3* 5 ps 的红色候选按灰色过渡区显示。Q6 偏高不会否决其他帧的红色液态分类。"
    draw.text((margin + side, legend_y + 56), note, fill="#303a43", font=font(23, True))

    png = HERE / "melt_spatter_0_15ps_nano_micro_rows.png"
    pdf = HERE / "melt_spatter_0_15ps_nano_micro_rows.pdf"
    canvas.save(png, optimize=True)
    canvas.save(pdf, "PDF", resolution=220.0)
    print(f"wrote {png} and {pdf}")


if __name__ == "__main__":
    main()
