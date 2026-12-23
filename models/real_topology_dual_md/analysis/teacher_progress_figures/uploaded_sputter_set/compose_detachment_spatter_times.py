#!/usr/bin/env python3
"""Reflow the existing paired images into a two-row time comparison."""

from __future__ import annotations

from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont


HERE = Path(__file__).resolve().parent
SOURCE = HERE / "paired_by_moment"
OUTPUT_PNG = HERE / "Ag_sputter_detachment_teacher_onepage.png"
OUTPUT_PDF = HERE / "Ag_sputter_detachment_teacher_onepage.pdf"

TIMES = (
    ("30.19 ps", "脱耦_纳米微米对照_1.png"),
    ("40.56 ps", "脱耦_纳米微米对照_2.png"),
    ("51.6 ps", "早期喷溅_纳米微米对照_1.png"),
    ("65.1 ps", "早期喷溅_纳米微米对照_2.png"),
    ("100 ps", "100ps喷溅对比_纳米微米.png"),
)

PANEL_W = 900
PANEL_H = 900
LEFT = 190
RIGHT = 80
GAP_X = 26
HEADER_H = 245
GAP_Y = 42
BOTTOM = 54


def font(size: int, bold: bool = False) -> ImageFont.FreeTypeFont:
    name = "NotoSansCJK-Bold.ttc" if bold else "NotoSansCJK-Regular.ttc"
    return ImageFont.truetype(f"/usr/share/fonts/opentype/noto/{name}", size=size, index=0)


def model_half(path: Path, is_micro: bool) -> Image.Image:
    image = Image.open(path).convert("RGB")
    midpoint = image.width // 2
    return image.crop((midpoint if is_micro else 0, 0, image.width if is_micro else midpoint, image.height))


def content_box(image: Image.Image) -> tuple[int, int, int, int]:
    arr = np.asarray(image)
    # The 3D atom colors and yellow markers are saturated or dark; this excludes
    # the pale card outlines while keeping the entire original model and spray.
    rgb_max = arr.max(axis=2)
    rgb_min = arr.min(axis=2)
    mask = ((rgb_max - rgb_min) > 38) | (rgb_min < 175)
    mask[:420, :] = False
    mask[1850:, :] = False
    ys, xs = np.where(mask)
    if len(xs) == 0:
        raise ValueError("Could not locate the model in a source panel")
    return int(xs.min()), int(ys.min()), int(xs.max()) + 1, int(ys.max()) + 1


def shared_crop(images: list[Image.Image]) -> tuple[int, int, int, int]:
    boxes = [content_box(image) for image in images]
    x0 = min(box[0] for box in boxes)
    y0 = min(box[1] for box in boxes)
    x1 = max(box[2] for box in boxes)
    y1 = max(box[3] for box in boxes)
    pad_x = int((x1 - x0) * 0.12)
    pad_y = int((y1 - y0) * 0.09)
    x0, y0, x1, y1 = x0 - pad_x, y0 - pad_y, x1 + pad_x, y1 + pad_y

    # Every snapshot receives the same crop, scale, and camera framing.
    desired = PANEL_W / PANEL_H
    width, height = x1 - x0, y1 - y0
    if width / height < desired:
        width = int(height * desired + 0.5)
    else:
        height = int(width / desired + 0.5)
    center_x, center_y = (x0 + x1) / 2, (y0 + y1) / 2
    return round(center_x - width / 2), round(center_y - height / 2), round(center_x + width / 2), round(center_y + height / 2)


def panel_image(image: Image.Image, crop: tuple[int, int, int, int]) -> Image.Image:
    x0, y0, x1, y1 = crop
    tile = Image.new("RGB", (x1 - x0, y1 - y0), "white")
    tile.paste(image, (-x0, -y0))
    tile = tile.resize((PANEL_W - 36, PANEL_H - 36), Image.Resampling.LANCZOS)
    panel = Image.new("RGB", (PANEL_W, PANEL_H), "white")
    panel.paste(tile, (18, 18))
    ImageDraw.Draw(panel).rectangle((1, 1, PANEL_W - 2, PANEL_H - 2), outline="#dce6ed", width=2)
    return panel


def main() -> None:
    source_images: list[tuple[Image.Image, Image.Image]] = []
    for _, filename in TIMES:
        path = SOURCE / filename
        source_images.append((model_half(path, False), model_half(path, True)))

    crop = shared_crop([image for pair in source_images for image in pair])
    canvas_w = LEFT + len(TIMES) * PANEL_W + (len(TIMES) - 1) * GAP_X + RIGHT
    canvas_h = HEADER_H + 2 * PANEL_H + GAP_Y + BOTTOM
    canvas = Image.new("RGB", (canvas_w, canvas_h), "white")
    draw = ImageDraw.Draw(canvas)

    title = "脱耦和喷溅形貌对照"
    title_font = font(76, True)
    title_box = draw.textbbox((0, 0), title, font=title_font)
    draw.text(((canvas_w - (title_box[2] - title_box[0])) / 2, 20), title, fill="#1b2934", font=title_font)

    time_font = font(52, True)
    for column, (time_label, _) in enumerate(TIMES):
        x = LEFT + column * (PANEL_W + GAP_X)
        box = draw.textbbox((0, 0), time_label, font=time_font)
        draw.text((x + (PANEL_W - (box[2] - box[0])) / 2, 142), time_label, fill="#24313a", font=time_font)

    row_labels = (("纳米", 0), ("微米", 1))
    for label, row in row_labels:
        y = HEADER_H + row * (PANEL_H + GAP_Y)
        row_font = font(56, True)
        box = draw.textbbox((0, 0), label, font=row_font)
        draw.text(((LEFT - (box[2] - box[0])) / 2, y + (PANEL_H - (box[3] - box[1])) / 2 - box[1]),
                  label, fill="#1c6e9a", font=row_font)

    for column, (nano_image, micro_image) in enumerate(source_images):
        x = LEFT + column * (PANEL_W + GAP_X)
        for row, image in enumerate((nano_image, micro_image)):
            y = HEADER_H + row * (PANEL_H + GAP_Y)
            canvas.paste(panel_image(image, crop), (x, y))

    canvas.save(OUTPUT_PNG, optimize=True)
    canvas.save(OUTPUT_PDF, "PDF", resolution=300.0)
    print(f"wrote {OUTPUT_PNG} and {OUTPUT_PDF} ({canvas_w}x{canvas_h})")


if __name__ == "__main__":
    main()
