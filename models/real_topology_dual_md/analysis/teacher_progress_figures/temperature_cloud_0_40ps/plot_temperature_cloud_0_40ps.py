#!/usr/bin/env python3
"""Plot saved Ag lattice-temperature fields at the irradiated surface, 0–40 ps."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.font_manager import FontProperties


HERE = Path(__file__).resolve().parent
DATA_ROOT = Path("/workspace/heat-pair-restart-20261215")
MODELS = (("B", "纳米 B"), ("M3_star", "微米 M3*"))
TIMES_PS = tuple(range(0, 41, 5))
GRID_STEP_PER_PS = 2000
GRID_SHAPE = (20, 20, 20)
GRID_SPACING_A = (10.0, 10.0, 10.0)
SURFACE_Z_INDEX = 19  # Grid cell z=190–200 Å; laser source peaks at z=200 Å.
VMIN_K = 300.0
VMAX_K = 5000.0
REGULAR_FONT = "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc"
BOLD_FONT = "/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc"


def f_regular(size: float) -> FontProperties:
    return FontProperties(fname=REGULAR_FONT, size=size)


def f_bold(size: float) -> FontProperties:
    return FontProperties(fname=BOLD_FONT, size=size)


def validate_grid(model: str) -> None:
    checkpoint = DATA_ROOT / model / "checkpoint_010000.npz"
    with np.load(checkpoint) as state:
        fraction = np.asarray(state["fraction_ag"], dtype=float)
        spacing = tuple(np.asarray(state["grid_spacing_A"], dtype=float))
    if fraction.shape != GRID_SHAPE or not np.allclose(spacing, GRID_SPACING_A):
        raise ValueError(f"Unexpected Ag TTM grid in {checkpoint}")


def load_surface_field(model: str, time_ps: int) -> tuple[np.ndarray, str]:
    if time_ps == 0:
        field = np.full(GRID_SHAPE[:2], 300.0, dtype=float)
        return np.ma.array(field.T), "initial lattice setpoint: 300 K"

    grid_path = DATA_ROOT / model / f"grid_{time_ps * GRID_STEP_PER_PS:06d}.npz"
    with np.load(grid_path) as saved:
        saved_time = float(saved["time_ps"])
        if not np.isclose(saved_time, time_ps, atol=1.0e-8):
            raise ValueError(f"{grid_path.name} contains time {saved_time}, expected {time_ps} ps")
        if np.asarray(saved["Tl"]).shape != GRID_SHAPE:
            raise ValueError(f"Unexpected lattice-temperature grid shape in {grid_path}")
        surface = np.asarray(saved["Tl"][:, :, SURFACE_Z_INDEX], dtype=float)

    return np.ma.array(surface.T, mask=~np.isfinite(surface.T)), str(grid_path)


def main() -> None:
    records: list[dict[str, object]] = []
    fields: dict[tuple[str, int], np.ma.MaskedArray] = {}

    for model, row_label in MODELS:
        validate_grid(model)
        for time_ps in TIMES_PS:
            field, source = load_surface_field(model, time_ps)
            fields[(model, time_ps)] = field
            valid = np.asarray(field.compressed(), dtype=float)
            if valid.size == 0:
                raise ValueError(f"No Ag lattice-temperature values at {model} {time_ps} ps")
            records.append(
                {
                    "model": model,
                    "row_label": row_label,
                    "time_ps": time_ps,
                    "valid_surface_cells": int(valid.size),
                    "min_Tl_K": float(valid.min()),
                    "mean_Tl_K": float(valid.mean()),
                    "max_Tl_K": float(valid.max()),
                    "source": source,
                }
            )

    cmap = matplotlib.colormaps["jet"].copy()
    cmap.set_bad("#f5f7fb")
    fig, axes = plt.subplots(2, len(TIMES_PS), figsize=(26, 7.0), squeeze=False)
    fig.subplots_adjust(left=0.065, right=0.995, bottom=0.07, top=0.75, wspace=0.055, hspace=0.12)
    fig.suptitle(
        "Ag–Ti3SiC2 表层 Ag 局部晶格温度云图（0–40 ps）",
        y=0.985,
        fontproperties=f_bold(20),
        color="#17212b",
    )
    fig.text(
        0.5,
        0.94,
        "TTM 保存的 Tl 场，XY 表面层 z=190–200 Å（10 Å 网格）；0 ps 为模型 300 K 初始设定",
        ha="center",
        va="center",
        fontproperties=f_regular(10),
        color="#34414d",
    )

    image = None
    for row, (model, row_label) in enumerate(MODELS):
        for col, time_ps in enumerate(TIMES_PS):
            ax = axes[row, col]
            image = ax.imshow(
                fields[(model, time_ps)],
                origin="lower",
                extent=(0.0, 200.0, 0.0, 200.0),
                cmap=cmap,
                vmin=VMIN_K,
                vmax=VMAX_K,
                interpolation="bilinear",
                aspect="equal",
            )
            ax.set_title(f"{time_ps} ps", fontproperties=f_bold(11), color="#27323d", pad=5)
            ax.set_xticks([])
            ax.set_yticks([])
            for spine in ax.spines.values():
                spine.set_color("#d5dde4")
                spine.set_linewidth(0.8)

    for row, (_, row_label) in enumerate(MODELS):
        box = axes[row, 0].get_position()
        fig.text(
            0.008,
            box.y0 + box.height / 2.0,
            row_label,
            ha="left",
            va="center",
            fontproperties=f_bold(13),
            color="#176a9a",
        )

    colorbar_axis = fig.add_axes((0.40, 0.845, 0.22, 0.02))
    colorbar = fig.colorbar(image, cax=colorbar_axis, orientation="horizontal")
    colorbar.set_label("Ag 局部晶格温度 / K", fontproperties=f_bold(10), labelpad=4, color="#17212b")
    colorbar.ax.xaxis.set_label_position("top")
    colorbar.set_ticks((300, 1000, 2000, 3000, 4000, 5000))
    colorbar.ax.tick_params(labelsize=9, length=2, pad=2)

    png_path = HERE / "Ag_temperature_cloud_0_40ps.png"
    pdf_path = HERE / "Ag_temperature_cloud_0_40ps.pdf"
    csv_path = HERE / "temperature_cloud_0_40ps_data_audit.csv"
    metadata_path = HERE / "temperature_cloud_0_40ps_method.json"

    fig.savefig(png_path, dpi=320, facecolor="white")
    fig.savefig(pdf_path, dpi=320, facecolor="white")
    plt.close(fig)

    with csv_path.open("w", newline="", encoding="utf-8-sig") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)

    metadata = {
        "temperature_field": "Tl: saved coarse-grained Ag lattice-temperature field",
        "source_root": str(DATA_ROOT),
        "models": {"B": "nano", "M3_star": "micro"},
        "times_ps": list(TIMES_PS),
        "field_view": "XY slice at z grid index 19 (190–200 Å), laser-facing surface layer",
        "grid_shape": list(GRID_SHAPE),
        "grid_spacing_A": list(GRID_SPACING_A),
        "color_scale_K": [VMIN_K, VMAX_K],
        "initial_state": "0 ps uses the model's 300 K initialization setpoint; 5–40 ps uses saved Tl fields.",
        "spatial_rendering": "Bilinear display interpolation only; no time interpolation.",
        "masked_cells": "Only non-finite saved Tl cells are blank; the coarse-grained Tl field is kept as stored.",
    }
    metadata_path.write_text(json.dumps(metadata, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"wrote {png_path}, {pdf_path}, {csv_path}, and {metadata_path}")


if __name__ == "__main__":
    main()
