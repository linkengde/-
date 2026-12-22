#!/usr/bin/env python3
"""Render 0–40 ps Ag TTM lattice temperatures on 3D grid-box surfaces."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import Normalize
from matplotlib.font_manager import FontProperties
from mpl_toolkits.mplot3d.art3d import Poly3DCollection


HERE = Path(__file__).resolve().parent
DATA_ROOT = Path("/workspace/heat-pair-restart-20261215")
MODELS = (("B", "纳米 B"), ("M3_star", "微米 M3*"))
TIMES_PS = tuple(range(0, 41, 5))
GRID_STEP_PER_PS = 2000
NX = NY = NZ = 20
GRID_STEP_A = 10.0
ACTIVE_Z_START = 2  # Surface TTM grid spans z=20–200 Å.
VMIN_K = 300.0
VMAX_K = 2500.0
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
        raise ValueError(f"Unexpected Tl grid shape in {path}")
    active = temperature[:, :, ACTIVE_Z_START:]
    if not np.isfinite(active).any():
        raise ValueError(f"No finite Tl values in active TTM volume: {path}")
    return temperature


def colored_surface(ax, temperature: np.ndarray, cmap, norm: Normalize) -> None:
    """Draw the six outer faces using the saved 10 Å cell temperatures."""
    x_edges = np.arange(NX + 1, dtype=float) * GRID_STEP_A
    y_edges = np.arange(NY + 1, dtype=float) * GRID_STEP_A
    z_edges = np.arange(ACTIVE_Z_START, NZ + 1, dtype=float) * GRID_STEP_A
    faces: list[list[tuple[float, float, float]]] = []
    colors: list[tuple[float, float, float, float]] = []

    def add_face(vertices, value: float) -> None:
        faces.append(vertices)
        # Cells outside the Ag TTM domain are NaN in the saved data. Leave
        # those quads transparent instead of assigning them a made-up value.
        colors.append(cmap(norm(value)) if np.isfinite(value) else (1.0, 1.0, 1.0, 0.0))

    for ix in range(NX):
        for iy in range(NY):
            x0, x1 = x_edges[ix], x_edges[ix + 1]
            y0, y1 = y_edges[iy], y_edges[iy + 1]
            add_face(
                [(x0, y0, z_edges[-1]), (x1, y0, z_edges[-1]), (x1, y1, z_edges[-1]), (x0, y1, z_edges[-1])],
                temperature[ix, iy, NZ - 1],
            )
            add_face(
                [(x0, y0, z_edges[0]), (x0, y1, z_edges[0]), (x1, y1, z_edges[0]), (x1, y0, z_edges[0])],
                temperature[ix, iy, ACTIVE_Z_START],
            )

    for iy in range(NY):
        y0, y1 = y_edges[iy], y_edges[iy + 1]
        for iz in range(ACTIVE_Z_START, NZ):
            z0, z1 = z_edges[iz - ACTIVE_Z_START], z_edges[iz - ACTIVE_Z_START + 1]
            add_face(
                [(x_edges[0], y0, z0), (x_edges[0], y1, z0), (x_edges[0], y1, z1), (x_edges[0], y0, z1)],
                temperature[0, iy, iz],
            )
            add_face(
                [(x_edges[-1], y0, z0), (x_edges[-1], y0, z1), (x_edges[-1], y1, z1), (x_edges[-1], y1, z0)],
                temperature[NX - 1, iy, iz],
            )

    for ix in range(NX):
        x0, x1 = x_edges[ix], x_edges[ix + 1]
        for iz in range(ACTIVE_Z_START, NZ):
            z0, z1 = z_edges[iz - ACTIVE_Z_START], z_edges[iz - ACTIVE_Z_START + 1]
            add_face(
                [(x0, y_edges[0], z0), (x1, y_edges[0], z0), (x1, y_edges[0], z1), (x0, y_edges[0], z1)],
                temperature[ix, 0, iz],
            )
            add_face(
                [(x0, y_edges[-1], z0), (x0, y_edges[-1], z1), (x1, y_edges[-1], z1), (x1, y_edges[-1], z0)],
                temperature[ix, NY - 1, iz],
            )

    poly = Poly3DCollection(faces, facecolors=colors, edgecolors="none", linewidths=0.0, zsort="average")
    ax.add_collection3d(poly)

    # Faint box edges reproduce the reference's 3D cube outline.
    xmin, xmax = x_edges[0], x_edges[-1]
    ymin, ymax = y_edges[0], y_edges[-1]
    zmin, zmax = z_edges[0], z_edges[-1]
    edge_color = "#d9c9bd"
    for x in (xmin, xmax):
        for y in (ymin, ymax):
            ax.plot((x, x), (y, y), (zmin, zmax), color=edge_color, linewidth=0.65, alpha=0.9)
    for z in (zmin, zmax):
        ax.plot((xmin, xmax), (ymin, ymin), (z, z), color=edge_color, linewidth=0.65, alpha=0.9)
        ax.plot((xmin, xmax), (ymax, ymax), (z, z), color=edge_color, linewidth=0.65, alpha=0.9)
        ax.plot((xmin, xmin), (ymin, ymax), (z, z), color=edge_color, linewidth=0.65, alpha=0.9)
        ax.plot((xmax, xmax), (ymin, ymax), (z, z), color=edge_color, linewidth=0.65, alpha=0.9)


def main() -> None:
    cmap = matplotlib.colormaps["jet"]
    norm = Normalize(VMIN_K, VMAX_K, clip=True)
    fig = plt.figure(figsize=(26, 8.0), facecolor="white")
    axes = np.empty((2, len(TIMES_PS)), dtype=object)

    for row, (model, _) in enumerate(MODELS):
        for col, time_ps in enumerate(TIMES_PS):
            ax = fig.add_subplot(2, len(TIMES_PS), row * len(TIMES_PS) + col + 1, projection="3d")
            axes[row, col] = ax
            temperature = load_temperature(model, time_ps)
            colored_surface(ax, temperature, cmap, norm)
            ax.set_xlim(0.0, NX * GRID_STEP_A)
            ax.set_ylim(0.0, NY * GRID_STEP_A)
            ax.set_zlim(ACTIVE_Z_START * GRID_STEP_A, NZ * GRID_STEP_A)
            ax.set_box_aspect((200.0, 200.0, 180.0))
            ax.set_proj_type("persp")
            ax.view_init(elev=20.0, azim=-58.0)
            ax.set_axis_off()
            if row == 0:
                ax.set_title(f"{time_ps} ps", fontproperties=f_bold(10), color="#27323d", pad=1)

    fig.subplots_adjust(left=0.06, right=0.995, bottom=0.06, top=0.77, wspace=0.015, hspace=0.08)
    fig.suptitle(
        "Ag–Ti3SiC2 三维表层温度云图（0–40 ps）",
        y=0.985,
        fontproperties=f_bold(20),
        color="#17212b",
    )
    fig.text(
        0.5,
        0.94,
        "真实 TTM Tl 网格映射到 3D 外表面；10 Å 网格，z=20–200 Å；0 ps 为模型 300 K 初始设定",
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

    colorbar_axis = fig.add_axes((0.40, 0.845, 0.22, 0.02))
    scalar = matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap)
    colorbar = fig.colorbar(scalar, cax=colorbar_axis, orientation="horizontal")
    colorbar.set_label("Ag 局部晶格温度 / K", fontproperties=f_bold(10), labelpad=4, color="#17212b")
    colorbar.ax.xaxis.set_label_position("top")
    colorbar.set_ticks((300, 500, 1000, 1500, 2000, 2500))
    colorbar.ax.tick_params(labelsize=9, length=2, pad=2)

    png = HERE / "Ag_temperature_cloud_3D_0_40ps.png"
    pdf = HERE / "Ag_temperature_cloud_3D_0_40ps.pdf"
    metadata_path = HERE / "temperature_cloud_3D_0_40ps_method.json"
    fig.savefig(png, dpi=320, facecolor="white")
    fig.savefig(pdf, dpi=320, facecolor="white")
    plt.close(fig)

    metadata = {
        "temperature_field": "Tl: saved coarse-grained Ag lattice-temperature field",
        "source_root": str(DATA_ROOT),
        "models": {"B": "nano", "M3_star": "micro"},
        "times_ps": list(TIMES_PS),
        "grid_shape": [NX, NY, NZ],
        "grid_spacing_A": [GRID_STEP_A, GRID_STEP_A, GRID_STEP_A],
        "rendered_volume_A": {"x": [0, 200], "y": [0, 200], "z": [20, 200]},
        "visible_surfaces": "The six exterior faces of the active Ag TTM grid, colored from saved Tl cell values; cells with non-finite Tl are transparent.",
        "color_scale_K": [VMIN_K, VMAX_K],
        "over_range": "Tl values above 2500 K are clipped to the color scale maximum.",
        "initial_state": "0 ps uses the model's 300 K initialization setpoint; 5–40 ps uses saved Tl fields.",
        "spatial_rendering": "Each visible quad represents a 10 Å grid cell; no time interpolation.",
    }
    metadata_path.write_text(json.dumps(metadata, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"wrote {png}, {pdf}, and {metadata_path}")


if __name__ == "__main__":
    main()
