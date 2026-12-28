#!/usr/bin/env python3
"""Render full-plume and near-surface temperature maps from saved LAMMPS dumps."""

from __future__ import annotations

import csv
import gc
import json
import math
import os
import sys
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
OVITO_SITE = Path("/workspace/.ovito-view/lib/python3.12/site-packages")
if OVITO_SITE.is_dir() and str(OVITO_SITE) not in sys.path:
    sys.path.insert(0, str(OVITO_SITE))
os.environ.setdefault("MPLCONFIGDIR", "/tmp/ag-sputter-temperature-mpl")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from matplotlib.font_manager import FontProperties
from ovito.io import import_file
from ovito.modifiers import PythonModifier
from ovito.vis import OpenGLRenderer, Viewport
from PIL import Image

import plot_temperature_atomic_tl_3d_0_40ps as base


REPO_ROOT = HERE.parents[4]
DATA_ROOT = REPO_ROOT / "models/real_topology_dual_md/trajectory_dumps/snapshots_0_150ps_every_5ps"
OUT_DIR = HERE / "temperature_cloud_sputter_30_100ps"
PANEL_DIR = OUT_DIR / "panels"
TIMES = (
    ("30.19 ps", 30),
    ("40.56 ps", 40),
    ("51.6 ps", 50),
    ("65.1 ps", 65),
    ("100 ps", 100),
)
MODELS = ("B", "M3_star")
MODEL_LABELS = {"B": "纳米", "M3_star": "微米"}
PANEL_SIZE = (2200, 2700)
FIGURE_SIZE = (22.0, 10.4)
VEC = np.asarray((0.52, -0.71, 0.48), dtype=float)
VEC /= np.linalg.norm(VEC)
INVALID_COLOR = np.asarray((0.78, 0.80, 0.82), dtype=float)
COLOR_MIN_K = 300.0
MIN_BIN_ATOMS = 10
FONT_CJK = "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc"
FONT_CJK_BOLD = "/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc"
FONT_SERIF = "/usr/share/fonts/truetype/liberation/LiberationSerif-Regular.ttf"

# Extend the earlier TTM-region binning through the saved non-periodic plume.
base.DATA_ROOT = DATA_ROOT
base.Z_LENGTH_A = 1800.0
base.NZ = 180
base.MIN_BIN_ATOMS = MIN_BIN_ATOMS
base.MODEL_LABELS = MODEL_LABELS


def load_offsets() -> dict[str, int]:
    offsets: dict[str, set[int]] = {model: set() for model in MODELS}
    with (DATA_ROOT / "manifest.csv").open(encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle):
            model = row["model"]
            time_ps = int(row["time_ps"])
            if model in offsets and time_ps in {frame for _, frame in TIMES}:
                offsets[model].add(int(row["dump_step"]) - time_ps * base.FRAME_STEPS_PER_PS)
    result = {}
    for model, values in offsets.items():
        if len(values) != 1:
            raise RuntimeError(f"Manifest has inconsistent timestep offsets for {model}: {sorted(values)}")
        result[model] = values.pop()
    return result


def prepare_temperatures(offsets: dict[str, int]):
    masses = {model: base.read_masses(base.MODELS[model]) for model in MODELS}
    frames: dict[tuple[str, int], tuple[np.ndarray, np.ndarray]] = {}
    summaries: list[dict[str, int | float | str]] = []
    all_valid: list[np.ndarray] = []

    for model in MODELS:
        for time_label, frame_ps in TIMES:
            path, step = base.check_dump_time(model, frame_ps, offsets[model])
            ids, types, positions, velocities, _ = base.read_dump(path)
            temperature, diagnostics = base.local_bin_temperature(
                types, positions, velocities, masses[model], ttm_tl=None
            )
            ag_mask = (types == 4) & np.isfinite(temperature)
            ag_values = temperature[ag_mask]
            temperature, skeleton = base.map_skeleton_temperature_from_nearby_ag(
                types, positions, temperature
            )
            valid = np.isfinite(temperature)
            values = temperature[valid]
            all_valid.append(values.copy())
            order = np.argsort(ids)
            frames[(model, frame_ps)] = (ids[order], temperature[order])
            summaries.append({
                "model": model,
                "row_label": MODEL_LABELS[model],
                "requested_time_label": time_label,
                "source_frame_ps": frame_ps,
                "lammps_dump_step": int(step),
                "atom_count": int(len(ids)),
                "measured_valid_atoms": int(valid.sum()),
                "invalid_atoms_rendered_light_gray": int((~valid).sum()),
                "Ag_valid_atoms": int(ag_mask.sum()),
                "Ag_mean_K": float(np.mean(ag_values)) if ag_values.size else math.nan,
                "Ag_p99_K": float(np.percentile(ag_values, 99)) if ag_values.size else math.nan,
                "Ag_max_K": float(np.max(ag_values)) if ag_values.size else math.nan,
                "all_valid_min_K": float(np.min(values)) if values.size else math.nan,
                "all_valid_max_K": float(np.max(values)) if values.size else math.nan,
                "valid_local_velocity_bins": int(diagnostics["valid_kinetic_bins"]),
                "fixed_skeleton_atoms_mapped_from_nearby_Ag": int(skeleton["skeleton_atoms_mapped_from_nearby_Ag"]),
                "fixed_skeleton_atoms_without_nearby_Ag": int(skeleton["skeleton_atoms_without_nearby_Ag"]),
                "fixed_Ag_base_atoms_300K": int(diagnostics["fixed_ag_base_300K"]),
                "bin_width_A": base.BIN_STEP_A,
                "minimum_atoms_per_bin": MIN_BIN_ATOMS,
            })
            print(
                f"temperature data ready: {model} request {time_label}, frame {frame_ps} ps, "
                f"Ag mean {summaries[-1]['Ag_mean_K']:.1f} K, "
                f"valid {int(valid.sum())}/{len(ids)}, step {int(step)}",
                flush=True,
            )
            del ids, types, positions, velocities, temperature
            gc.collect()

    pooled = np.concatenate(all_valid)
    p9995 = float(np.percentile(pooled, 99.95))
    color_max = float(math.ceil(p9995 / 1000.0) * 1000.0)
    if color_max <= COLOR_MIN_K:
        raise RuntimeError(f"Temperature range is too narrow: {COLOR_MIN_K:g}–{color_max:g} K")
    print(
        f"shared color scale: {COLOR_MIN_K:.0f}–{color_max:.0f} K "
        f"(pooled p99.95={p9995:.1f} K; observed max={float(np.max(pooled)):.1f} K)",
        flush=True,
    )
    return frames, summaries, color_max, p9995, float(np.max(pooled))


def render_panel(
    model: str,
    frame_ps: int,
    ids_sorted: np.ndarray,
    temperature_sorted: np.ndarray,
    norm: Normalize,
    cmap,
    target: Path,
    center_z: float,
    half_height: float,
) -> None:
    source = DATA_ROOT / model / f"frame_{frame_ps * base.FRAME_STEPS_PER_PS:06d}.dump.gz"
    pipeline = import_file(str(source))

    def color_atoms(frame, data):
        ids = np.asarray(data.particles["Particle Identifier"], dtype=np.int64)
        loc = np.searchsorted(ids_sorted, ids)
        if np.any(loc >= len(ids_sorted)) or not np.array_equal(ids_sorted[loc], ids):
            raise RuntimeError(f"Particle IDs differ in {model} frame {frame_ps} ps")
        atom_temperature = temperature_sorted[loc]
        finite = np.isfinite(atom_temperature)
        colors = np.tile(INVALID_COLOR, (len(ids), 1))
        if finite.any():
            colors[finite] = cmap(norm(atom_temperature[finite]))[:, :3]
        data.particles_.create_property("Local Tl (K)", data=atom_temperature)
        data.particles_.create_property("Color", data=colors)
        radius = np.full(len(ids), base.PARTICLE_RADIUS_A, dtype=np.float32)
        transparency = np.zeros(len(ids), dtype=np.float32)
        # Sparse/invalid plume atoms remain visible in gray but no longer hide
        # temperature-colored atoms behind them in the 2D projection.
        radius[~finite] *= 0.45
        transparency[~finite] = 0.55
        data.particles_.create_property("Radius", data=radius)
        data.particles_.create_property("Transparency", data=transparency)
        if data.cell is not None:
            data.cell.vis.enabled = False

    pipeline.modifiers.append(PythonModifier(function=color_atoms))
    pipeline.compute()
    pipeline.add_to_scene()
    center = np.asarray((100.0, 100.0, center_z), dtype=float)
    viewport = Viewport(type=Viewport.Type.Ortho)
    viewport.camera_pos = tuple(center + VEC * 2600.0)
    viewport.camera_dir = tuple(-VEC)
    viewport.camera_up = (0.0, 0.0, 1.0)
    viewport.fov = half_height
    renderer = OpenGLRenderer()
    renderer.antialiasing_level = 2
    renderer.order_independent_transparency = True
    target.parent.mkdir(parents=True, exist_ok=True)
    viewport.render_image(
        filename=str(target),
        size=PANEL_SIZE,
        background=(1.0, 1.0, 1.0),
        renderer=renderer,
    )
    with Image.open(target) as source_image:
        source_image.convert("RGB").save(target, dpi=(600, 600), optimize=True)
    pipeline.remove_from_scene()
    del pipeline
    gc.collect()


def compose_version(
    version: str,
    camera: dict[str, float],
    frames: dict[tuple[str, int], tuple[np.ndarray, np.ndarray]],
    color_max: float,
    cmap,
) -> tuple[Path, Path, Path]:
    panel_dir = PANEL_DIR / version
    panel_dir.mkdir(parents=True, exist_ok=True)
    norm = Normalize(vmin=COLOR_MIN_K, vmax=color_max, clip=True)
    panel_paths: dict[tuple[str, int], Path] = {}
    reuse_panels = os.environ.get("REUSE_OVITO_PANELS") == "1"
    for model in MODELS:
        for _, frame_ps in TIMES:
            path = panel_dir / f"{model}_{frame_ps:03d}ps_temperature.png"
            panel_paths[(model, frame_ps)] = path
            if reuse_panels and path.is_file():
                print(f"reusing {version}: {MODEL_LABELS[model]} frame {frame_ps} ps", flush=True)
                continue
            ids, temp = frames[(model, frame_ps)]
            render_panel(
                model, frame_ps, ids, temp, norm, cmap, path,
                center_z=camera["center_z"], half_height=camera["half_height"],
            )
            print(f"rendered {version}: {MODEL_LABELS[model]} frame {frame_ps} ps", flush=True)

    fig = plt.figure(figsize=FIGURE_SIZE, facecolor="white")
    grid = fig.add_gridspec(
        2, 5, left=0.070, right=0.90, bottom=0.065, top=0.87,
        wspace=0.025, hspace=0.12,
    )
    time_axes = []
    row_axes = []
    for row, model in enumerate(MODELS):
        first_axis = None
        for col, (time_label, frame_ps) in enumerate(TIMES):
            axis = fig.add_subplot(grid[row, col])
            panel = plt.imread(panel_paths[(model, frame_ps)])
            axis.imshow(panel, interpolation="lanczos")
            axis.set_xticks([])
            axis.set_yticks([])
            axis.set_facecolor("white")
            for spine in axis.spines.values():
                spine.set_visible(True)
                spine.set_color("#e8edf2")
                spine.set_linewidth(0.75)
            if first_axis is None:
                first_axis = axis
            if row == 0:
                time_axes.append((axis, time_label, frame_ps))
        row_axes.append((first_axis, MODEL_LABELS[model]))

    for axis, label, frame_ps in time_axes:
        box = axis.get_position()
        fig.text(
            box.x0 + box.width / 2.0, box.y1 + 0.016, label,
            ha="center", va="bottom",
            fontproperties=FontProperties(fname=FONT_CJK_BOLD, size=12.5),
            color="#202a34",
        )
    for axis, label in row_axes:
        box = axis.get_position()
        fig.text(
            0.013, box.y0 + box.height / 2.0, label,
            ha="left", va="center",
            fontproperties=FontProperties(fname=FONT_CJK_BOLD, size=14),
            color="#176a9a",
        )

    scalar = ScalarMappable(norm=norm, cmap=cmap)
    scalar.set_array([])
    colorbar_axis = fig.add_axes((0.925, 0.18, 0.014, 0.64))
    colorbar = fig.colorbar(scalar, cax=colorbar_axis)
    colorbar.set_label(
        "Ag局部晶格温度（K）",
        fontproperties=FontProperties(fname=FONT_CJK, size=11),
        labelpad=8,
    )
    colorbar.set_ticks(np.linspace(COLOR_MIN_K, color_max, 6))
    colorbar.ax.tick_params(labelsize=9, length=2, pad=2)
    for tick_label in colorbar.ax.get_yticklabels():
        tick_label.set_fontproperties(FontProperties(fname=FONT_CJK, size=9))
    colorbar.outline.set_visible(False)

    label = "full" if version == "full" else "near_surface_zoom"
    stem = f"Ag_sputter_temperature_cloud_{label}_30_100ps"
    png_path = OUT_DIR / f"{stem}.png"
    pdf_path = OUT_DIR / f"{stem}.pdf"
    tif_path = OUT_DIR / f"{stem}_600dpi.tif"
    fig.savefig(png_path, dpi=600, facecolor="white")
    fig.savefig(pdf_path, dpi=600, facecolor="white")
    fig.savefig(tif_path, dpi=600, facecolor="white", pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    return png_path, pdf_path, tif_path


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    offsets = load_offsets()
    frames, summaries, color_max, p9995, observed_max = prepare_temperatures(offsets)
    cmap = base.make_colormap()
    full_outputs = compose_version(
        "full", {"center_z": 760.0, "half_height": 850.0}, frames, color_max, cmap
    )
    zoom_outputs = compose_version(
        "near_surface", {"center_z": 350.0, "half_height": 450.0}, frames, color_max, cmap
    )

    audit_csv = OUT_DIR / "sputter_temperature_cloud_audit.csv"
    with audit_csv.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(summaries[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(summaries)

    method = {
        "renderer": "OVITO OpenGLRenderer using Debian Mesa Lavapipe software Vulkan driver; antialiasing level 2; white background; shadows and simulation box edges omitted",
        "fonts": {"English": "Liberation Serif (Times New Roman-compatible; Times New Roman is not installed in this environment)", "Chinese": "Noto Sans CJK"},
        "models": {"B": "nanometer B", "M3_star": "micrometer M3*"},
        "requested_time_labels_and_available_source_frames_ps": [
            {"label": label, "source_frame_ps": frame} for label, frame in TIMES
        ],
        "source_data_root": str(DATA_ROOT),
        "time_mapping_note": "The repository trajectory snapshots are stored every 5 ps. Each requested morphology/event time is rendered from the nearest available saved frame: 30.19→30, 40.56→40, 51.6→50, 65.1→65, and 100→100 ps. The actual source frame is also written below every requested time label and recorded in the audit CSV.",
        "local_temperature_method": "For each model independently, Ag and mobile substrate atoms use 10 Å spatial bins. The mass-weighted local COM velocity is subtracted within each material group, then T=1.202723013814228*sum(m*|v-vCOM|^2)/(3*N-3) K. Bins with fewer than 10 atoms are invalid. This uses actual dump velocities and no electronic TTM temperature.",
        "fixed_skeleton_display": "The fixed Ti3SiC2 skeleton has no kinetic temperature; for visualization only, each skeleton atom is assigned an inverse-square-distance-weighted average from up to 8 nearest Ag atoms within 10 Å. Atoms without reliable local data are light gray.",
        "no_vacuum_interpolation": "Only existing atoms are rendered. No temperature voxels or particles are created in vacuum, and invalid/sparse-bin atoms are light gray.",
        "common_temperature_color_scale_K": [COLOR_MIN_K, color_max],
        "color_scale_upper_selection": {
            "basis": "pooled 99.95th percentile of valid local temperature values across both models and all selected frames, rounded upward to the nearest 1000 K",
            "pooled_p99_95_K": p9995,
            "observed_valid_max_K": observed_max,
            "values_above_color_max": "clipped to red",
        },
        "colormap": ["deep blue", "blue", "cyan", "green", "yellow", "orange", "red"],
        "view": {
            "projection": "orthographic",
            "individual_panel_size_px": list(PANEL_SIZE),
            "camera_direction": VEC.tolist(),
            "full_plume": {"center_z_A": 760.0, "visible_vertical_span_A": 1700.0},
            "near_surface_zoom": {"center_z_A": 350.0, "visible_vertical_span_A": 900.0},
            "same_camera_for_all_models_and_times_within_each_version": True,
            "simulation_coordinates_modified": False,
            "simulation_box_and_axes_visible": False,
        },
        "outputs": [p.name for p in (*full_outputs, *zoom_outputs)] + [audit_csv.name],
    }
    method_path = OUT_DIR / "sputter_temperature_cloud_method.json"
    method_path.write_text(json.dumps(method, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    zip_path = OUT_DIR / "Ag_sputter_temperature_cloud_30_100ps_download.zip"
    with ZipFile(zip_path, "w", ZIP_DEFLATED, compresslevel=5) as archive:
        for path in (*full_outputs, *zoom_outputs, audit_csv, method_path, Path(__file__)):
            archive.write(path, arcname=path.name)
        for path in sorted(PANEL_DIR.rglob("*.png")):
            archive.write(path, arcname=f"panels/{path.parent.name}/{path.name}")
    print(f"wrote both cloud-map versions, 20 individual panels, audit and method to {OUT_DIR}", flush=True)


if __name__ == "__main__":
    main()
    sys.stdout.flush()
    os._exit(0)
