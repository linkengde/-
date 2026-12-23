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
    # Match the left/right order in the user's correct Nano and Micro PDFs.
    ("30.19 ps", "脱耦_纳米微米对照_1.png"),
    ("40.56 ps", "脱耦_纳米微米对照_2.png"),
    ("51.6 ps", "早期喷溅_纳米微米对照_1.png"),
    ("65.1 ps", "早期喷溅_纳米微米对照_2.png"),
    ("100 ps", "100ps喷溅对比_纳米微米.png"),
)

EXPORT_SCALE = 2
PANEL_W = 1100 * EXPORT_SCALE
CORE_DISPLAY_W = 360 * EXPORT_SCALE
LEFT = 190 * EXPORT_SCALE
RIGHT = 80 * EXPORT_SCALE
GAP_X = 28 * EXPORT_SCALE
HEADER_H = 245 * EXPORT_SCALE
GAP_Y = 42 * EXPORT_SCALE
BOTTOM = 54 * EXPORT_SCALE


def font(size: int, bold: bool = False) -> ImageFont.FreeTypeFont:
    name = "NotoSansCJK-Bold.ttc" if bold else "NotoSansCJK-Regular.ttc"
    return ImageFont.truetype(f"/usr/share/fonts/opentype/noto/{name}", size=size * EXPORT_SCALE, index=0)


def model_half(path: Path, is_micro: bool) -> Image.Image:
    image = Image.open(path).convert("RGB")
    midpoint = image.width // 2
    return image.crop((midpoint if is_micro else 0, 0, image.width if is_micro else midpoint, image.height))


def content_box(image: Image.Image) -> tuple[int, int, int, int]:
    arr = np.asarray(image)
    r, g, b = arr[:, :, 0], arr[:, :, 1], arr[:, :, 2]
    dark = (r < 155) & (g < 165) & (b < 175)
    blue = (b > r + 35) & (g > r + 12) & (b < 250)
    orange = (r > g + 38) & (g > b + 12) & (g < 240)
    yellow = (r > 145) & (g > 100) & (b < 155)
    mask = dark | blue | orange | yellow
    mask[:420, :] = False
    mask[1850:, :] = False
    mask[:, :250] = False
    mask[:, 1850:] = False
    ys, xs = np.where(mask)
    if len(xs) == 0:
        raise ValueError("Could not locate the model in a source panel")
    return int(xs.min()), int(ys.min()), int(xs.max()) + 1, int(ys.max()) + 1


def core_width(image: Image.Image) -> int:
    """Measure the dense dark scaffold/body, excluding the sparse spray plume."""
    arr = np.asarray(image)
    r, g, b = arr[:, :, 0], arr[:, :, 1], arr[:, :, 2]
    mask = (r < 80) & (g < 90) & (b < 105)
    mask[:1000, :] = False
    mask[1800:, :] = False
    mask[:, :250] = False
    mask[:, 1850:] = False
    ys, xs = np.where(mask)
    if len(xs) == 0:
        raise ValueError("Could not locate the dense model body in a source panel")
    return int(xs.max()) + 1 - int(xs.min())


def padded_box(image: Image.Image) -> tuple[int, int, int, int]:
    x0, y0, x1, y1 = content_box(image)
    pad_x = int((x1 - x0) * 0.08)
    pad_y = int((y1 - y0) * 0.06)
    return max(0, x0 - pad_x), max(0, y0 - pad_y), min(image.width, x1 + pad_x), min(image.height, y1 + pad_y)


def prepare_all_pairs(
    pairs: list[tuple[Image.Image, Image.Image]],
) -> tuple[list[tuple[Image.Image, Image.Image]], int]:
    """Use one scaffold scale for every model and expand cells for tall spray plumes."""
    specs: list[tuple[Image.Image, tuple[int, int, int, int], tuple[int, int]]] = []
    max_scaled_height = 0
    max_scaled_width = 0
    for pair in pairs:
        for image in pair:
            box = padded_box(image)
            scale = CORE_DISPLAY_W / core_width(image)
            size = (
                max(1, round((box[2] - box[0]) * scale)),
                max(1, round((box[3] - box[1]) * scale)),
            )
            specs.append((image, box, size))
            max_scaled_width = max(max_scaled_width, size[0])
            max_scaled_height = max(max_scaled_height, size[1])

    if max_scaled_width > PANEL_W - 70 * EXPORT_SCALE:
        raise ValueError("The common model scale does not fit the panel width")
    panel_h = max(1800 * EXPORT_SCALE, max_scaled_height + 80 * EXPORT_SCALE)

    panels: list[Image.Image] = []
    for image, box, size in specs:
        crop = image.crop(box).resize(size, Image.Resampling.LANCZOS)
        panel = Image.new("RGB", (PANEL_W, panel_h), "white")
        x = (PANEL_W - crop.width) // 2
        y = panel_h - crop.height - 35 * EXPORT_SCALE
        panel.paste(crop, (x, y))
        ImageDraw.Draw(panel).rectangle((1, 1, PANEL_W - 2, panel_h - 2), outline="#dce6ed", width=2 * EXPORT_SCALE)
        panels.append(panel)
    paired_panels = [tuple(panels[i:i + 2]) for i in range(0, len(panels), 2)]
    return paired_panels, panel_h


def main() -> None:
    raw_images: list[tuple[Image.Image, Image.Image]] = []
    for _, filename in TIMES:
        path = SOURCE / filename
        raw_images.append((model_half(path, False), model_half(path, True)))

    # Correct the two crossed Nano/Micro pairs identified by the user.
    source_images = [
        (raw_images[0][0], raw_images[1][0]),
        (raw_images[0][1], raw_images[1][1]),
        (raw_images[2][0], raw_images[3][0]),
        (raw_images[2][1], raw_images[3][1]),
        raw_images[4],
    ]

    source_images, panel_h = prepare_all_pairs(source_images)
    canvas_w = LEFT + len(TIMES) * PANEL_W + (len(TIMES) - 1) * GAP_X + RIGHT
    canvas_h = HEADER_H + 2 * panel_h + GAP_Y + BOTTOM
    canvas = Image.new("RGB", (canvas_w, canvas_h), "white")
    draw = ImageDraw.Draw(canvas)

    title = "脱耦和喷溅形貌对照"
    title_font = font(76, True)
    title_box = draw.textbbox((0, 0), title, font=title_font)
    draw.text(((canvas_w - (title_box[2] - title_box[0])) / 2, 20 * EXPORT_SCALE), title, fill="#1b2934", font=title_font)

    time_font = font(52, True)
    for column, (time_label, _) in enumerate(TIMES):
        x = LEFT + column * (PANEL_W + GAP_X)
        box = draw.textbbox((0, 0), time_label, font=time_font)
        draw.text((x + (PANEL_W - (box[2] - box[0])) / 2, 142 * EXPORT_SCALE), time_label, fill="#24313a", font=time_font)

    row_labels = (("纳米", 0), ("微米", 1))
    for label, row in row_labels:
        y = HEADER_H + row * (panel_h + GAP_Y)
        row_font = font(56, True)
        box = draw.textbbox((0, 0), label, font=row_font)
        draw.text(((LEFT - (box[2] - box[0])) / 2, y + (panel_h - (box[3] - box[1])) / 2 - box[1]),
                  label, fill="#1c6e9a", font=row_font)

    for column, (nano_image, micro_image) in enumerate(source_images):
        x = LEFT + column * (PANEL_W + GAP_X)
        for row, image in enumerate((nano_image, micro_image)):
            y = HEADER_H + row * (panel_h + GAP_Y)
            canvas.paste(image, (x, y))

    canvas.save(OUTPUT_PNG, optimize=True)
    canvas.save(OUTPUT_PDF, "PDF", resolution=300.0 * EXPORT_SCALE)
    print(f"wrote {OUTPUT_PNG} and {OUTPUT_PDF} ({canvas_w}x{canvas_h}); common scaffold width={CORE_DISPLAY_W}px; panel height={panel_h}px; PDF={300 * EXPORT_SCALE} dpi")


if __name__ == "__main__":
    main()
