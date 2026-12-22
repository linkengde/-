#!/usr/bin/env python3
"""Compose the exact 20/25/30/40 ps OVITO frames into a labeled comparison."""

from pathlib import Path

from PIL import Image, ImageDraw, ImageFont


HERE = Path(__file__).resolve().parent
TIMES = (20, 25, 30, 40)
SIZE = (1600, 1400)
BLACK = (6, 9, 12)
LIGHT_BLUE = (89, 168, 214)
GRAY = (122, 133, 143)
RED = (232, 41, 31)


def font(size: int, bold: bool = False):
    path = "/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc" if bold else "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc"
    return ImageFont.truetype(path, size=size, index=0)


def main() -> None:
    margin, side, head, foot, gap = 54, 118, 100, 188, 15
    width = margin * 2 + side + 4 * SIZE[0] + 3 * gap
    height = head + 2 * SIZE[1] + 3 * gap + foot
    canvas = Image.new("RGB", (width, height), "white")
    draw = ImageDraw.Draw(canvas)
    title = "Ag–Ti3SiC2 形貌对照（20–40 ps）"
    box = draw.textbbox((0, 0), title, font=font(42, True))
    draw.text(((width - (box[2] - box[0])) / 2, 18), title, fill="#18212a", font=font(42, True))

    for col, time_ps in enumerate(TIMES):
        x = margin + side + col * (SIZE[0] + gap)
        label = f"{time_ps} ps"
        box = draw.textbbox((0, 0), label, font=font(30, True))
        draw.text((x + (SIZE[0] - (box[2] - box[0])) / 2, 64), label, fill="#303a43", font=font(30, True))

    for row, (model, row_label) in enumerate((("B", "纳米"), ("M3_star", "微米"))):
        y = head + row * (SIZE[1] + gap)
        box = draw.textbbox((0, 0), row_label, font=font(32, True))
        draw.text((margin + (side - (box[2] - box[0])) / 2, y + SIZE[1] // 2 - 20), row_label,
                  fill="#2376a7", font=font(32, True))
        for col, time_ps in enumerate(TIMES):
            x = margin + side + col * (SIZE[0] + gap)
            image = Image.open(HERE / f"{model}_{time_ps:02d}ps.png").convert("RGB")
            if image.size != SIZE:
                raise ValueError(f"Unexpected {model} {time_ps} ps panel size {image.size}")
            canvas.paste(image, (x, y))
            draw.rectangle((x, y, x + SIZE[0] - 1, y + SIZE[1] - 1), outline="#d5dde4", width=2)

    legend_y = head + 2 * SIZE[1] + 2 * gap + 17
    legend_items = [
        (BLACK, "Ti3SiC2 骨架"),
        (LIGHT_BLUE, "未熔 Ag（含初始结构失序）"),
        (GRAY, "加热新失序/熔化过渡 Ag"),
        (RED, "达到熔化判据的液态 Ag/喷溅熔滴"),
    ]
    x = margin + side
    for color, label in legend_items:
        draw.rounded_rectangle((x, legend_y + 4, x + 36, legend_y + 31), radius=5, fill=color)
        draw.text((x + 46, legend_y), label, fill="#20262b", font=font(19))
        x += 290 if len(label) <= 12 else 400 if len(label) <= 15 else 520

    note = (
        "0 ps 非 FCC 原子未达到红色判据前保持浅蓝；初始 FCC 加热新失序为灰色；满足迁移/熔化联合判据后标红。\n"
        "红色判据结合逐原子位移、PTM、配位数、表面位置和 TTM 脱耦；Q6 偏高或短程有序不会阻止标红。"
    )
    draw.multiline_text((margin + side, legend_y + 47), note, fill="#4a535a", font=font(18), spacing=5)

    png = HERE / "melt_spatter_20_40ps_nano_micro_rows.png"
    pdf = HERE / "melt_spatter_20_40ps_nano_micro_rows.pdf"
    canvas.save(png, optimize=True)
    canvas.save(pdf, "PDF", resolution=220.0)
    print(f"wrote {png} and {pdf}")


if __name__ == "__main__":
    main()
