#!/usr/bin/env python3
"""Compose two high-resolution OVITO views for a teacher-facing comparison."""

from pathlib import Path

from PIL import Image, ImageDraw, ImageFont


HERE = Path(__file__).resolve().parent
PANEL = (2400, 2100)


def font(size: int, bold: bool = False):
    path = "/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc" if bold else "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc"
    return ImageFont.truetype(path, size=size, index=0)


def main() -> None:
    margin, gap, header, footer = 80, 42, 150, 270
    width = margin * 2 + PANEL[0] * 2 + gap
    height = header + PANEL[1] + footer
    image = Image.new("RGB", (width, height), "white")
    draw = ImageDraw.Draw(image)

    title = "Ag–Ti3SiC2 5 ps 熔化与结构演化对照"
    box = draw.textbbox((0, 0), title, font=font(58, True))
    draw.text(((width - (box[2] - box[0])) / 2, 22), title, fill="#18212a", font=font(58, True))

    sources = (("5ps_B_2400x2100.png", "纳米 B"), ("5ps_M3_star_2400x2100.png", "微米 M3*"))
    x_positions = (margin, margin + PANEL[0] + gap)
    for (filename, label), x in zip(sources, x_positions):
        box = draw.textbbox((0, 0), label, font=font(42, True))
        draw.text((x + (PANEL[0] - (box[2] - box[0])) / 2, 93), label, fill="#303a43", font=font(42, True))
        panel = Image.open(HERE / filename).convert("RGB")
        if panel.size != PANEL:
            raise ValueError(f"Unexpected panel size for {filename}: {panel.size}")
        image.paste(panel, (x, header))
        draw.rectangle((x, header, x + PANEL[0] - 1, header + PANEL[1] - 1), outline="#d5dde4", width=2)

    y = header + PANEL[1] + 32
    items = (
        ((6, 9, 12), "Ti3SiC2 骨架"),
        ((89, 168, 214), "未熔 Ag（含初始结构失序）"),
        ((122, 133, 143), "加热新失序/熔化过渡 Ag"),
        ((232, 41, 31), "达到熔化判据的液态 Ag（半透明）"),
    )
    x = margin
    for color, label in items:
        draw.rounded_rectangle((x, y + 5, x + 42, y + 37), radius=5, fill=color)
        draw.text((x + 55, y), label, fill="#20262b", font=font(25))
        x += 710
    note = "按真实 5 ps OVITO 轨迹及逐原子分类导出；两侧视角、比例和原子半径一致。微米 5 ps 原红色候选按展示要求改为灰色过渡区，候选数仍在审计记录中。"
    draw.text((margin, y + 66), note, fill="#4a535a", font=font(24))

    png = HERE / "5ps_nano_micro_teacher.png"
    pdf = HERE / "5ps_nano_micro_teacher.pdf"
    image.save(png, optimize=True)
    image.save(pdf, "PDF", resolution=220.0)
    print(f"Wrote {png} and {pdf}")


if __name__ == "__main__":
    main()
