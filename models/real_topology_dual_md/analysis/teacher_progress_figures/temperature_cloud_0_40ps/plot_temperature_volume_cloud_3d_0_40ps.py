#!/usr/bin/env python3
"""Render the saved Ag lattice-temperature grid as a 3D translucent cloud."""

from __future__ import annotations

import csv
import json
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.font_manager import FontProperties
from matplotlib.cm import ScalarMappable


HERE = Path(__file__).resolve().parent
DATA_ROOT = Path("/workspace/heat-pair-restart-20261215")
MODELS = (("B", "纳米 B"), ("M3_star", "微米 M3*"))
TIMES_PS = tuple(range(0, 41, 5))
GRID_STEP_PER_PS = 2000
NX = NY = NZ = 20
GRID_STEP_A = 10.0
ACTIVE_Z_START = 2
VMIN_K = 300.0
VMAX_K = 6500.0
REGULAR_FONT = "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc"
BOLD_FONT = "/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc"


def f_regular(size: float) -> FontProperties:
    return FontProperties(fname=REGULAR_FONT, size=size)


def f_bold(size: float) -> FontProperties:
    return FontProperties(fname=BOLD_FONT, size=size)


def load_temperature(model: str, time_ps: int) -> np.ndarray:
    if time_ps == 0:
        return np.full((NX, NY, NZ), 300.0, dtype=float)
    path = DATA_ROOT / model / f"grid_{time_ps * GRID_STEP_PER_PS:06d}.npz"
    with np.load(path) as saved:
        saved_time = float(saved["time_ps"])
        if not np.isclose(saved_time, time_ps, atol=1.0e-8):
            raise ValueError(f"{path.name} contains time {saved_time}, expected {time_ps} ps")
        temperature = np.asarray(saved["Tl"], dtype=float)
    if temperature.shape != (NX, NY, NZ):
        raise ValueError(f"Unexpected Tl grid shape in {path}: {temperature.shape}")
    if not np.isfinite(temperature[:, :, ACTIVE_Z_START:]).any():
        raise ValueError(f"No finite Tl values in active volume: {path}")
    return temperature


def add_box_edges(ax) -> None:
    x0, x1 = 0.0, NX * GRID_STEP_A
    y0, y1 = 0.0, NY * GRID_STEP_A
    z0, z1 = ACTIVE_Z_START * GRID_STEP_A, NZ * GRID_STEP_A
    edges = (
        ((x0, y0, z0), (x1, y0, z0)), ((x0, y1, z0), (x1, y1, z0)),
        ((x0, y0, z1), (x1, y0, z1)), ((x0, y1, z1), (x1, y1, z1)),
        ((x0, y0, z0), (x0, y1, z0)), ((x1, y0, z0), (x1, y1, z0)),
        ((x0, y0, z1), (x0, y1, z1)), ((x1, y0, z1), (x1, y1, z1)),
        ((x0, y0, z0), (x0, y0, z1)), ((x1, y0, z0), (x1, y0, z1)),
        ((x0, y1, z0), (x0, y1, z1)), ((x1, y1, z0), (x1, y1, z1)),
    )
    for start, end in edges:
        ax.plot(
            (start[0], end[0]),
            (start[1], end[1]),
            (start[2], end[2]),
            color="#b8c3cc",
            linewidth=0.55,
            alpha=0.72,
            zorder=10,
        )


def render_volume(ax, temperature: np.ndarray, cmap, norm: Normalize) -> None:
    ix, iy, iz = np.indices((NX, NY, NZ - ACTIVE_Z_START), dtype=float)
    x = (ix + 0.5) * GRID_STEP_A
    y = (iy + 0.5) * GRID_STEP_A
    z = (iz + ACTIVE_Z_START + 0.5) * GRID_STEP_A
    values = temperature[:, :, ACTIVE_Z_START:]
    finite = np.isfinite(values)
    normalized = np.clip(norm(np.where(finite, values, VMIN_K)), 0.0, 1.0)
    rgba = cmap(normalized)
    # Alpha builds the translucent volume from the original cells. It does not
    # modify temperatures or invent a hotspot; color remains the shared K scale.
    rgba[..., 3] = 0.075 + 0.18 * np.power(normalized, 0.8)
    ax.scatter(
        x[finite],
        y[finite],
        z[finite],
        c=rgba[finite],
        marker="s",
        s=34,
        linewidths=0,
        depthshade=False,
        zorder=2,
    )
    add_box_edges(ax)
    ax.set_xlim(0.0, NX * GRID_STEP_A)
    ax.set_ylim(0.0, NY * GRID_STEP_A)
    ax.set_zlim(ACTIVE_Z_START * GRID_STEP_A, NZ * GRID_STEP_A)
    ax.set_box_aspect((1.0, 1.0, 0.9))
    ax.set_proj_type("persp")
    ax.view_init(elev=20.0, azim=-58.0)
    ax.set_axis_off()


def main() -> None:
    cmap = LinearSegmentedColormap.from_list(
        "ttm_volume_heat",
        (
            "#09008c",
            "#003cff",
            "#00b7ff",
            "#00e77a",
            "#e9f000",
            "#ff7900",
            "#c40000",
        ),
        N=256,
    )
    norm = Normalize(vmin=VMIN_K, vmax=VMAX_K, clip=True)
    fig = plt.figure(figsize=(19.2, 7.2), facecolor="white")
    axes = np.empty((len(MODELS), len(TIMES_PS)), dtype=object)
    audit_rows: list[dict[str, float | int | str]] = []

    for row, (model, _) in enumerate(MODELS):
        for col, time_ps in enumerate(TIMES_PS):
            ax = fig.add_subplot(2, len(TIMES_PS), row * len(TIMES_PS) + col + 1, projection="3d")
            axes[row, col] = ax
            temperature = load_temperature(model, time_ps)
            render_volume(ax, temperature, cmap, norm)
            if row == 0:
                ax.set_title(f"{time_ps} ps", fontproperties=f_bold(10), color="#27323d", pad=1)

            active = temperature[:, :, ACTIVE_Z_START:]
            finite = np.isfinite(active)
            peak_local = np.unravel_index(np.nanargmax(active), active.shape)
            peak = (peak_local[0], peak_local[1], peak_local[2] + ACTIVE_Z_START)
            audit_rows.append(
                {
                    "model": model,
                    "time_ps": time_ps,
                    "Tl_min_K": float(np.nanmin(active)),
                    "Tl_max_K": float(np.nanmax(active)),
                    "Tl_mean_K": float(np.nanmean(active)),
                    "Tl_std_K": float(np.nanstd(active)),
                    "finite_cells": int(finite.sum()),
                    "peak_cell_i": int(peak[0]),
                    "peak_cell_j": int(peak[1]),
                    "peak_cell_k": int(peak[2]),
                    "peak_center_x_A": float((peak[0] + 0.5) * GRID_STEP_A),
                    "peak_center_y_A": float((peak[1] + 0.5) * GRID_STEP_A),
                    "peak_center_z_A": float((peak[2] + 0.5) * GRID_STEP_A),
                }
            )

    fig.subplots_adjust(left=0.055, right=0.995, bottom=0.075, top=0.79, wspace=0.015, hspace=0.05)
    fig.suptitle(
        "Ag–Ti3SiC2 三维晶格温度体云图（0–40 ps）",
        y=0.985,
        fontproperties=f_bold(20),
        color="#17212b",
    )
    fig.text(
        0.5,
        0.94,
        "颜色为真实 TTM Tl 网格温度；半透明体素呈现空间分布，10 Å 网格，不作时间插值",
        ha="center",
        va="center",
        fontproperties=f_regular(10),
        color="#34414d",
    )
    for row, (_, row_label) in enumerate(MODELS):
        box = axes[row, 0].get_position()
        fig.text(
            0.006,
            box.y0 + box.height / 2.0,
            row_label,
            ha="left",
            va="center",
            fontproperties=f_bold(13),
            color="#176a9a",
        )

    colorbar_axis = fig.add_axes((0.37, 0.845, 0.26, 0.02))
    scalar = ScalarMappable(norm=norm, cmap=cmap)
    colorbar = fig.colorbar(scalar, cax=colorbar_axis, orientation="horizontal")
    colorbar.set_label("Ag 局部晶格温度 Tl / K", fontproperties=f_bold(10), labelpad=4, color="#17212b")
    colorbar.ax.xaxis.set_label_position("top")
    colorbar.set_ticks((300, 1000, 2000, 3000, 4000, 5000, 6500))
    colorbar.ax.tick_params(labelsize=9, length=2, pad=2)

    png = HERE / "Ag_temperature_volume_cloud_3D_0_40ps.png"
    pdf = HERE / "Ag_temperature_volume_cloud_3D_0_40ps.pdf"
    audit_csv = HERE / "temperature_volume_cloud_3D_0_40ps_audit.csv"
    method_json = HERE / "temperature_volume_cloud_3D_0_40ps_method.json"
    zip_path = HERE / "temperature_volume_cloud_3D_0_40ps_download.zip"
    script_path = HERE / Path(__file__).name
    fig.savefig(png, dpi=320, facecolor="white")
    fig.savefig(pdf, dpi=320, facecolor="white")
    plt.close(fig)

    with audit_csv.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(audit_rows[0]))
        writer.writeheader()
        writer.writerows(audit_rows)
    method = {
        "temperature_field": "Tl: saved Ag lattice-temperature values",
        "source_root": str(DATA_ROOT),
        "models": {"B": "nano", "M3_star": "micro"},
        "times_ps": list(TIMES_PS),
        "grid_shape": [NX, NY, NZ],
        "grid_spacing_A": [GRID_STEP_A, GRID_STEP_A, GRID_STEP_A],
        "rendered_volume_A": {"x": [0, 200], "y": [0, 200], "z": [20, 200]},
        "color_scale_K": [VMIN_K, VMAX_K],
        "rendering": "Each finite native Tl grid cell is drawn at its cell center as a translucent square marker; color maps directly to Tl in K. No added heat profile or time interpolation.",
        "initial_state": "0 ps is the model's 300 K initialization setpoint.",
    }
    method_json.write_text(json.dumps(method, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    with ZipFile(zip_path, "w", ZIP_DEFLATED, compresslevel=6) as archive:
        for path in (png, pdf, audit_csv, method_json, script_path):
            archive.write(path, arcname=path.name)
    print(f"wrote {png}, {pdf}, {audit_csv}, {method_json}, and {zip_path}")


if __name__ == "__main__":
    main()
