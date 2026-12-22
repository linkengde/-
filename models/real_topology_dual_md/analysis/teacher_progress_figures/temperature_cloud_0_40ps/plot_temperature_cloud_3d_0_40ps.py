#!/usr/bin/env python3
"""Render 0–40 ps Ag TTM lattice temperatures on 3D grid-box surfaces."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm
from matplotlib.font_manager import FontProperties
from matplotlib.ticker import FuncFormatter, NullFormatter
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


def colored_surface(ax, temperature: np.ndarray, cmap, norm: LogNorm) -> None:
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

    # Smooth only the top surface in space so a real localized warm region is
    # visible at this viewing scale. Source temperatures remain the saved Tl
    # grid values; there is no interpolation between time frames.
    top = temperature[:, :, NZ - 1]
    factor = 4
    x_old = np.arange(NX, dtype=float)
    y_old = np.arange(NY, dtype=float)
    x_new = np.linspace(0.0, NX - 1.0, NX * factor)
    y_new = np.linspace(0.0, NY - 1.0, NY * factor)
    along_x = np.empty((NX * factor, NY), dtype=float)
    for iy in range(NY):
        along_x[:, iy] = np.interp(x_new, x_old, top[:, iy])
    top_fine = np.empty((NX * factor, NY * factor), dtype=float)
    for ix in range(NX * factor):
        top_fine[ix, :] = np.interp(y_new, y_old, along_x[ix, :])
    x_fine_edges = np.linspace(0.0, NX * GRID_STEP_A, NX * factor + 1)
    y_fine_edges = np.linspace(0.0, NY * GRID_STEP_A, NY * factor + 1)
    for ix in range(NX * factor):
        for iy in range(NY * factor):
            x0, x1 = x_fine_edges[ix], x_fine_edges[ix + 1]
            y0, y1 = y_fine_edges[iy], y_fine_edges[iy + 1]
            add_face(
                [(x0, y0, z_edges[-1]), (x1, y0, z_edges[-1]), (x1, y1, z_edges[-1]), (x0, y1, z_edges[-1])],
                top_fine[ix, iy],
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

    # Isotherm contours on the top face make the radial spread readable while
    # keeping every contour tied to saved Tl values.
    x_centers = (np.arange(NX, dtype=float) + 0.5) * GRID_STEP_A
    y_centers = (np.arange(NY, dtype=float) + 0.5) * GRID_STEP_A
    x_grid, y_grid = np.meshgrid(x_centers, y_centers)
    contour_levels = tuple(
        level for level in (500, 750, 1000, 1500, 2000, 2500)
        if np.nanmin(top) < level < np.nanmax(top)
    )
    if contour_levels:
        ax.contour(
            x_grid,
            y_grid,
            top.T,
            levels=contour_levels,
            zdir="z",
            offset=z_edges[-1] + 0.15,
            colors="#263442",
            linewidths=0.9,
            alpha=0.72,
        )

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
    norm = LogNorm(vmin=VMIN_K, vmax=VMAX_K, clip=True)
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
            ax.view_init(elev=35.0, azim=-58.0)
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
        "真实 TTM Tl 网格映射到 3D 外表面；顶面空间平滑并叠加真实等温线；色标 300–2500 K（对数映射），超过上限按红色显示",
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
    colorbar.ax.xaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:.0f}"))
    colorbar.ax.xaxis.set_minor_formatter(NullFormatter())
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
        "spatial_rendering": "Side faces use the saved 10 Å grid; top face is bilinearly interpolated 4x for display only; no time interpolation.",
        "top_surface_display": "Top surface is bilinearly interpolated 4x in space for visual smoothness; underlying values are the saved Tl grid.",
        "top_isotherms_K": [500, 750, 1000, 1500, 2000, 2500],
        "color_normalization": "LogNorm; tick labels remain in Kelvin.",
    }
    metadata_path.write_text(json.dumps(metadata, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"wrote {png}, {pdf}, and {metadata_path}")


if __name__ == "__main__":
    main()
