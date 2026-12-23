#!/usr/bin/env python3
"""Render exact atomic snapshots colored by local lattice temperature Tl."""

from __future__ import annotations

import csv
import gc
import gzip
import json
import math
import os
import sys
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

OVITO_SITE = Path("/workspace/.ovito-view/lib/python3.12/site-packages")
if OVITO_SITE.is_dir() and str(OVITO_SITE) not in sys.path:
    sys.path.insert(0, str(OVITO_SITE))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.font_manager import FontProperties
from matplotlib.cm import ScalarMappable
from matplotlib.patches import Patch
from PIL import Image, ImageDraw, ImageFont
from ovito.io import import_file
from ovito.modifiers import PythonModifier
from ovito.vis import OpenGLRenderer, Viewport
from scipy.spatial import cKDTree


HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[4]
DATA_ROOT = Path(os.environ.get("AG_TTM_DATA_ROOT", "/workspace/heat-pair-restart-20261215"))
MODELS = {
    "B": REPO_ROOT / "models/real_topology_dual_md/xrt_inspired_candidates/finer_review/B/atoms.data",
    "M3_star": REPO_ROOT / "models/real_topology_dual_md/equal_heat_input_100ps/matched_composition/M3_star/atoms.data",
}
MODEL_LABELS = {"B": "纳米 B", "M3_star": "微米 M3*"}
TIMES_PS = tuple(range(0, 41, 5))
FRAME_STEPS_PER_PS = 2000
FIXED_BASE_TOP_A = 20.0
XY_LENGTH_A = 200.0
Z_LENGTH_A = 300.0
BIN_STEP_A = 10.0
NX, NY, NZ = 20, 20, 30
MIN_BIN_ATOMS = 10
KINETIC_TO_K = 1.202723013814228  # amu*(Å/ps)^2 to K
SKELETON_NEARBY_AG_COUNT = 8
SKELETON_NEARBY_AG_CUTOFF_A = 10.0
PARTICLE_RADIUS_A = 0.72
PANEL_SIZE = (1600, 1400)
VIEW_VECTOR = np.array((0.52, -0.71, 0.48), dtype=float)
VIEW_VECTOR /= np.linalg.norm(VIEW_VECTOR)
REGULAR_FONT = "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc"
BOLD_FONT = "/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc"
INVALID_COLOR = np.array((0.48, 0.51, 0.55), dtype=float)


def f_regular(size: float) -> FontProperties:
    return FontProperties(fname=REGULAR_FONT, size=size)


def f_bold(size: float) -> FontProperties:
    return FontProperties(fname=BOLD_FONT, size=size)


def read_masses(model_data: Path) -> dict[int, float]:
    result: dict[int, float] = {}
    inside = False
    with model_data.open(encoding="utf-8") as stream:
        for line in stream:
            stripped = line.strip()
            if stripped.startswith("Masses"):
                inside = True
                continue
            if inside:
                if not stripped:
                    if result:
                        break
                    continue
                if stripped.startswith("#"):
                    continue
                fields = stripped.split()
                if len(fields) >= 2 and fields[0].isdigit():
                    result[int(fields[0])] = float(fields[1])
    if not result:
        raise RuntimeError(f"No LAMMPS masses found in {model_data}")
    return result


def read_initial_data(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            if line.lstrip().startswith("Atoms"):
                break
        else:
            raise RuntimeError(f"No Atoms section in {path}")
        values = np.loadtxt(stream, dtype=np.float64, usecols=(0, 1, 2, 3, 4), ndmin=2)
    return values[:, 0].astype(np.int64), values[:, 1].astype(np.int32), values[:, 2:5].copy()


def check_dump_time(model: str, time_ps: int, offset: int) -> tuple[Path, int]:
    path = DATA_ROOT / model / f"frame_{time_ps * FRAME_STEPS_PER_PS:06d}.dump.gz"
    with gzip.open(path, "rt", encoding="ascii") as stream:
        header = [stream.readline().strip() for _ in range(9)]
    if header[0] != "ITEM: TIMESTEP" or header[2] != "ITEM: NUMBER OF ATOMS":
        raise RuntimeError(f"Invalid LAMMPS dump header in {path}")
    step = int(header[1])
    expected = offset + time_ps * FRAME_STEPS_PER_PS
    if step != expected:
        raise RuntimeError(f"{path.name}: LAMMPS step {step}, expected {expected}")
    return path, step


def read_dump(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    with gzip.open(path, "rt", encoding="ascii") as stream:
        header = [stream.readline().strip() for _ in range(9)]
        count = int(header[3])
        if header[8] != "ITEM: ATOMS id type x y z vx vy vz":
            raise RuntimeError(f"Unexpected atom columns in {path}: {header[8]}")
        values = np.loadtxt(stream, dtype=np.float64, usecols=tuple(range(8)), ndmin=2)
    if values.shape != (count, 8):
        raise RuntimeError(f"{path.name}: expected {count} atoms, loaded {values.shape}")
    return (
        values[:, 0].astype(np.int64),
        values[:, 1].astype(np.int32),
        values[:, 2:5].copy(),
        values[:, 5:8].copy(),
        np.asarray([int(header[1])], dtype=np.int64),
    )


def load_ttm_tl(model: str, time_ps: int) -> np.ndarray:
    path = DATA_ROOT / model / f"grid_{time_ps * FRAME_STEPS_PER_PS:06d}.npz"
    with np.load(path, allow_pickle=False) as saved:
        saved_time = float(saved["time_ps"])
        if not np.isclose(saved_time, time_ps, atol=1.0e-8):
            raise RuntimeError(f"TTM state {path.name} time {saved_time} does not match {time_ps} ps")
        tl = np.asarray(saved["Tl"], dtype=float)
    if tl.shape != (20, 20, 20):
        raise RuntimeError(f"Unexpected TTM Tl grid shape in {path}: {tl.shape}")
    return tl


def local_bin_temperature(
    types: np.ndarray,
    positions: np.ndarray,
    velocities: np.ndarray,
    masses_by_type: dict[int, float],
    ttm_tl: np.ndarray | None,
) -> tuple[np.ndarray, dict[str, int]]:
    """Use TTM Tl for mapped Ag cells and mass-weighted local kinetic T elsewhere."""
    n_atoms = len(types)
    temp = np.full(n_atoms, np.nan, dtype=np.float64)
    x, y, z = positions.T
    in_box = (
        (x >= 0.0) & (x <= XY_LENGTH_A)
        & (y >= 0.0) & (y <= XY_LENGTH_A)
        & (z >= 0.0) & (z < Z_LENGTH_A)
    )
    fixed = in_box & (z < FIXED_BASE_TOP_A)
    mobile = in_box & ~fixed

    # x/y are periodic; z is non-periodic. Bins match the 10 Å TTM grid.
    x_wrapped = np.mod(x, XY_LENGTH_A)
    y_wrapped = np.mod(y, XY_LENGTH_A)
    ix = np.minimum((x_wrapped / BIN_STEP_A).astype(np.int32), NX - 1)
    iy = np.minimum((y_wrapped / BIN_STEP_A).astype(np.int32), NY - 1)
    iz = np.minimum((np.maximum(z, 0.0) / BIN_STEP_A).astype(np.int32), NZ - 1)
    bin_id = ix + NX * (iy + NY * iz)
    n_bins = NX * NY * NZ
    masses = np.zeros(n_atoms, dtype=np.float64)
    for atom_type, mass in masses_by_type.items():
        masses[types == atom_type] = mass
    if np.any(masses <= 0.0):
        raise RuntimeError("Unknown LAMMPS atom type encountered while computing Tl")

    valid_kinetic_atoms = np.zeros(n_atoms, dtype=bool)
    kinetic_bin_count = 0
    kinetic_bins: dict[int, np.ndarray] = {}
    for material_group, group_mask in (
        ("TSC", (types >= 1) & (types <= 3)),
        ("Ag", types == 4),
    ):
        selected = np.flatnonzero(mobile & group_mask)
        if selected.size == 0:
            continue
        selected_bins = bin_id[selected]
        atom_masses = masses[selected]
        atom_velocities = velocities[selected]
        counts = np.bincount(selected_bins, minlength=n_bins)
        mass_sum = np.bincount(selected_bins, weights=atom_masses, minlength=n_bins)
        momentum = np.column_stack(
            [
                np.bincount(
                    selected_bins,
                    weights=atom_masses * atom_velocities[:, axis],
                    minlength=n_bins,
                )
                for axis in range(3)
            ]
        )
        center_velocity = np.divide(
            momentum,
            mass_sum[:, None],
            out=np.zeros_like(momentum),
            where=mass_sum[:, None] > 0.0,
        )
        residual = atom_velocities - center_velocity[selected_bins]
        kinetic_sum = np.bincount(
            selected_bins,
            weights=atom_masses * np.einsum("ij,ij->i", residual, residual),
            minlength=n_bins,
        )
        dof = 3 * counts - 3
        valid_bins = (counts >= MIN_BIN_ATOMS) & (dof > 0) & (kinetic_sum > 1.0e-10)
        local_t = np.full(n_bins, np.nan, dtype=np.float64)
        local_t[valid_bins] = KINETIC_TO_K * kinetic_sum[valid_bins] / dof[valid_bins]
        atom_t = local_t[selected_bins]
        temp[selected] = atom_t
        valid_kinetic_atoms[selected] = np.isfinite(atom_t)
        kinetic_bin_count += int(valid_bins.sum())
        kinetic_bins[1 if material_group == "TSC" else 4] = valid_bins

    # Ti3SiC2 is fixed in these runs, so its thermal velocity is undefined.
    # Show the model's 300 K baseline for the full fixed skeleton.
    fixed_skeleton = in_box & (types >= 1) & (types <= 3)
    fixed_ag_base = in_box & (types == 4) & (z < FIXED_BASE_TOP_A)
    temp[fixed_skeleton | fixed_ag_base] = 300.0
    ttm_ag = np.zeros(n_atoms, dtype=bool)
    if ttm_tl is not None:
        ttm_region = (types == 4) & in_box & (z >= 20.0) & (z < 200.0)
        idx = np.flatnonzero(ttm_region)
        if idx.size:
            grid_x = np.minimum((x_wrapped[idx] / BIN_STEP_A).astype(np.int32), 19)
            grid_y = np.minimum((y_wrapped[idx] / BIN_STEP_A).astype(np.int32), 19)
            grid_z = np.minimum((z[idx] / BIN_STEP_A).astype(np.int32), 19)
            grid_values = ttm_tl[grid_x, grid_y, grid_z]
            mapped = np.isfinite(grid_values)
            temp[idx[mapped]] = grid_values[mapped]
            temp[idx[~mapped]] = np.nan
            ttm_ag[idx[mapped]] = True

    diagnostics = {
        "fixed_tsc_skeleton_300K": int(fixed_skeleton.sum()),
        "fixed_ag_base_300K": int(fixed_ag_base.sum()),
        "ttm_ag_atoms": int(ttm_ag.sum()),
        "kinetic_binned_atoms": int(valid_kinetic_atoms.sum()),
        "invalid_atoms": int(np.count_nonzero(~np.isfinite(temp))),
        "valid_kinetic_bins": kinetic_bin_count,
    }
    return temp, diagnostics


def initial_or_frame(model: str, time_ps: int, offset: int, masses: dict[int, float]):
    if time_ps == 0:
        ids, types, positions = read_initial_data(MODELS[model])
        velocities = np.zeros_like(positions)
        temperature = np.full(len(ids), 300.0, dtype=np.float64)
        return ids, types, positions, temperature, {
            "fixed_tsc_skeleton_300K": int(np.count_nonzero((types >= 1) & (types <= 3))),
            "fixed_ag_base_300K": int(np.count_nonzero((types == 4) & (positions[:, 2] < FIXED_BASE_TOP_A))),
            "ttm_ag_atoms": 0,
            "kinetic_binned_atoms": 0,
            "invalid_atoms": 0,
            "valid_kinetic_bins": 0,
            "dump_step": "initial_data",
        }
    frame_path, _ = check_dump_time(model, time_ps, offset)
    ids, types, positions, velocities, step_array = read_dump(frame_path)
    ttm_tl = load_ttm_tl(model, time_ps)
    temperature, diagnostics = local_bin_temperature(types, positions, velocities, masses, ttm_tl)
    diagnostics["dump_step"] = int(step_array[0])
    return ids, types, positions, temperature, diagnostics


def map_skeleton_temperature_from_nearby_ag(
    types: np.ndarray,
    positions: np.ndarray,
    temperature: np.ndarray,
) -> tuple[np.ndarray, dict[str, float | int]]:
    """For display, assign fixed TSC atoms a local value from nearby Ag atoms."""
    result = temperature.copy()
    skeleton_ids = np.flatnonzero((types >= 1) & (types <= 3))
    ag_ids = np.flatnonzero((types == 4) & np.isfinite(temperature))
    if not len(skeleton_ids) or not len(ag_ids):
        return result, {
            "skeleton_atoms_total": int(len(skeleton_ids)),
            "skeleton_atoms_mapped_from_nearby_Ag": 0,
            "skeleton_atoms_without_nearby_Ag": int(len(skeleton_ids)),
            "skeleton_proxy_Tl_min_K": math.nan,
            "skeleton_proxy_Tl_p50_K": math.nan,
            "skeleton_proxy_Tl_p95_K": math.nan,
            "skeleton_proxy_Tl_max_K": math.nan,
        }

    ag_xyz = positions[ag_ids].copy()
    skeleton_xyz = positions[skeleton_ids].copy()
    ag_xyz[:, :2] %= XY_LENGTH_A
    skeleton_xyz[:, :2] %= XY_LENGTH_A
    # x/y are periodic; z is effectively open because the period is much larger
    # than the complete simulation box height.
    tree = cKDTree(ag_xyz, boxsize=(XY_LENGTH_A, XY_LENGTH_A, 1.0e6))
    distances, neighbors = tree.query(
        skeleton_xyz,
        k=min(SKELETON_NEARBY_AG_COUNT, len(ag_ids)),
        distance_upper_bound=SKELETON_NEARBY_AG_CUTOFF_A,
        workers=-1,
    )
    if distances.ndim == 1:
        distances = distances[:, None]
        neighbors = neighbors[:, None]
    valid = np.isfinite(distances) & (neighbors < len(ag_ids))
    neighbor_t = np.zeros_like(distances, dtype=np.float64)
    neighbor_t[valid] = temperature[ag_ids[neighbors[valid]]]
    weights = np.zeros_like(distances, dtype=np.float64)
    weights[valid] = 1.0 / np.maximum(distances[valid], 0.5) ** 2
    weight_sum = weights.sum(axis=1)
    mapped = weight_sum > 0.0
    proxy_t = np.full(len(skeleton_ids), np.nan, dtype=np.float64)
    proxy_t[mapped] = (weights[mapped] * neighbor_t[mapped]).sum(axis=1) / weight_sum[mapped]
    result[skeleton_ids] = proxy_t
    values = proxy_t[mapped]
    return result, {
        "skeleton_atoms_total": int(len(skeleton_ids)),
        "skeleton_atoms_mapped_from_nearby_Ag": int(mapped.sum()),
        "skeleton_atoms_without_nearby_Ag": int((~mapped).sum()),
        "skeleton_proxy_Tl_min_K": float(values.min()) if values.size else math.nan,
        "skeleton_proxy_Tl_p50_K": float(np.percentile(values, 50)) if values.size else math.nan,
        "skeleton_proxy_Tl_p95_K": float(np.percentile(values, 95)) if values.size else math.nan,
        "skeleton_proxy_Tl_max_K": float(values.max()) if values.size else math.nan,
    }


def make_colormap():
    return LinearSegmentedColormap.from_list(
        "tl_atomic_heat",
        ("#08008e", "#003cff", "#00b9ff", "#00e77a", "#e9ef00", "#ff7600", "#c40000"),
        N=256,
    )


def render_panel(model: str, time_ps: int, ids_sorted: np.ndarray, temp_sorted: np.ndarray,
                 norm: Normalize, cmap, target: Path, show_header: bool = True) -> None:
    source_path = MODELS[model] if time_ps == 0 else DATA_ROOT / model / f"frame_{time_ps * FRAME_STEPS_PER_PS:06d}.dump.gz"
    pipeline = import_file(str(source_path))

    def assign_temperature(frame, data):
        particle_ids = np.asarray(data.particles["Particle Identifier"], dtype=np.int64)
        loc = np.searchsorted(ids_sorted, particle_ids)
        if np.any(loc >= len(ids_sorted)) or not np.array_equal(ids_sorted[loc], particle_ids):
            raise RuntimeError(f"Particle IDs changed in {model} at {time_ps} ps")
        atom_t = temp_sorted[loc]
        valid = np.isfinite(atom_t)
        colors = np.tile(INVALID_COLOR, (len(atom_t), 1))
        if valid.any():
            colors[valid] = cmap(norm(atom_t[valid]))[:, :3]
        data.particles_.create_property("Local Tl (K)", data=atom_t)
        data.particles_.create_property("Color", data=colors)
        data.particles_.create_property("Radius", data=np.full(len(atom_t), PARTICLE_RADIUS_A, dtype=np.float32))
        data.particles_.create_property(
            "Transparency",
            data=np.where(valid, 0.12, 0.35).astype(np.float32),
        )
        if data.cell is not None:
            data.cell.vis.enabled = False

    pipeline.modifiers.append(PythonModifier(function=assign_temperature))
    pipeline.compute()
    pipeline.add_to_scene()
    camera_center = np.array((100.0, 100.0, 150.0))
    camera_pos = camera_center + VIEW_VECTOR * 500.0
    viewport = Viewport(type=Viewport.Type.Perspective)
    viewport.camera_pos = tuple(camera_pos)
    viewport.camera_dir = tuple(-VIEW_VECTOR)
    viewport.camera_up = (0.0, 0.0, 1.0)
    viewport.fov = np.deg2rad(53.0)
    renderer = OpenGLRenderer()
    renderer.antialiasing_level = 1
    renderer.order_independent_transparency = True
    target.parent.mkdir(parents=True, exist_ok=True)
    raw = target.with_name(f".{target.stem}_raw.png")
    viewport.render_image(filename=str(raw), size=PANEL_SIZE, background=(1.0, 1.0, 1.0), renderer=renderer)
    pipeline.remove_from_scene()

    if show_header:
        with Image.open(raw) as source:
            source = source.convert("RGB")
            header_h = 106
            panel = Image.new("RGB", (source.width, source.height + header_h), "white")
            panel.paste(source, (0, header_h))
            draw = ImageDraw.Draw(panel)
            font = ImageFont.truetype(BOLD_FONT, 54)
            draw.text((40, 18), f"{MODEL_LABELS[model]}    {time_ps} ps", font=font, fill=(25, 35, 45))
            panel.save(target, dpi=(600, 600), optimize=True)
        raw.unlink(missing_ok=True)
    else:
        raw.replace(target)


def main() -> None:
    output_frames = HERE / "temperature_atomic_tl_frames"
    checkpoint = {model: json.loads((DATA_ROOT / model / "checkpoint_latest.json").read_text()) for model in MODELS}
    masses = {model: read_masses(path) for model, path in MODELS.items()}
    frame_data: dict[tuple[str, int], tuple[np.ndarray, np.ndarray, dict]] = {}
    summaries: list[dict[str, float | int | str]] = []
    global_min = math.inf
    global_max = -math.inf

    for model in MODELS:
        offset = int(checkpoint[model]["lammps_step_offset"])
        for time_ps in TIMES_PS:
            ids, types, positions, temperature, diagnostics = initial_or_frame(model, time_ps, offset, masses[model])
            temperature, skeleton_proxy = map_skeleton_temperature_from_nearby_ag(types, positions, temperature)
            diagnostics.update(skeleton_proxy)
            diagnostics["invalid_atoms"] = int(np.count_nonzero(~np.isfinite(temperature)))
            order = np.argsort(ids)
            ids_sorted = ids[order]
            temp_sorted = temperature[order]
            frame_data[(model, time_ps)] = (ids_sorted, temp_sorted, diagnostics)
            valid = np.isfinite(temp_sorted)
            values = temp_sorted[valid]
            if values.size:
                global_min = min(global_min, float(values.min()))
                global_max = max(global_max, float(values.max()))
                row = {
                    "model": model,
                    "time_ps": time_ps,
                    "dump_step": diagnostics["dump_step"],
                    "atom_count": len(ids),
                    "valid_temperature_atoms": int(values.size),
                    "invalid_sparse_or_out_of_box_atoms": diagnostics["invalid_atoms"],
                    "skeleton_atoms_total": diagnostics["skeleton_atoms_total"],
                    "skeleton_atoms_mapped_from_nearby_Ag": diagnostics["skeleton_atoms_mapped_from_nearby_Ag"],
                    "skeleton_atoms_without_nearby_Ag": diagnostics["skeleton_atoms_without_nearby_Ag"],
                    "skeleton_proxy_Tl_min_K": diagnostics["skeleton_proxy_Tl_min_K"],
                    "skeleton_proxy_Tl_p50_K": diagnostics["skeleton_proxy_Tl_p50_K"],
                    "skeleton_proxy_Tl_p95_K": diagnostics["skeleton_proxy_Tl_p95_K"],
                    "skeleton_proxy_Tl_max_K": diagnostics["skeleton_proxy_Tl_max_K"],
                    "fixed_Ag_base_atoms_300K": diagnostics["fixed_ag_base_300K"],
                    "Ag_atoms_mapped_to_TTM_Tl": diagnostics["ttm_ag_atoms"],
                    "atoms_from_velocity_bins": diagnostics["kinetic_binned_atoms"],
                    "valid_local_velocity_bins": diagnostics["valid_kinetic_bins"],
                    "Tl_min_K": float(values.min()),
                    "Tl_p50_K": float(np.percentile(values, 50)),
                    "Tl_p95_K": float(np.percentile(values, 95)),
                    "Tl_p99_K": float(np.percentile(values, 99)),
                    "Tl_max_K": float(values.max()),
                }
                summaries.append(row)
            del ids, types, positions, temperature
            print(
                f"prepared {model} {time_ps:02d} ps: valid={int(valid.sum())}, "
                f"range={float(np.nanmin(temp_sorted)):.1f}–{float(np.nanmax(temp_sorted)):.1f} K, "
                f"skeleton-near-Ag mapped={diagnostics['skeleton_atoms_mapped_from_nearby_Ag']}/"
                f"{diagnostics['skeleton_atoms_total']}",
                flush=True,
            )
            gc.collect()

    if not np.isfinite(global_min) or not np.isfinite(global_max):
        raise RuntimeError("No valid local temperatures found")
    vmin = max(0.0, math.floor(global_min / 50.0) * 50.0)
    vmax = max(vmin + 500.0, math.ceil(global_max / 500.0) * 500.0)
    norm = Normalize(vmin=vmin, vmax=vmax, clip=True)
    cmap = make_colormap()
    print(f"shared temperature range: {vmin:.0f}–{vmax:.0f} K", flush=True)

    panel_paths: dict[tuple[str, int], Path] = {}
    for model in MODELS:
        for time_ps in TIMES_PS:
            ids_sorted, temp_sorted, _ = frame_data[(model, time_ps)]
            target = output_frames / f"{model}_{time_ps:02d}ps_local_Tl.png"
            render_panel(model, time_ps, ids_sorted, temp_sorted, norm, cmap, target)
            panel_paths[(model, time_ps)] = target
            print(f"rendered {model} {time_ps:02d} ps", flush=True)

    fig, axes = plt.subplots(2, len(TIMES_PS), figsize=(18.0, 7.3), facecolor="white")
    for row, model in enumerate(MODELS):
        for col, time_ps in enumerate(TIMES_PS):
            image = plt.imread(panel_paths[(model, time_ps)])
            axes[row, col].imshow(image)
            axes[row, col].set_axis_off()
            if row == 0:
                axes[row, col].set_title(f"{time_ps} ps", fontproperties=f_bold(10), color="#27323d", pad=2)
    fig.subplots_adjust(left=0.045, right=0.91, bottom=0.115, top=0.82, wspace=0.015, hspace=0.035)
    fig.suptitle(
        "Ag–Ti3SiC2 原子尺度局部晶格温度场演化（0–40 ps）",
        y=0.985,
        fontproperties=f_bold(20),
        color="#17212b",
    )
    fig.text(
        0.5,
        0.94,
        "Ag 温度数据：TTM 区域使用实际 Tl；TTM 外使用 10 Å 分箱温度并扣除局部质心速度",
        ha="center",
        va="center",
        fontproperties=f_regular(9.5),
        color="#34414d",
    )
    for row, model in enumerate(MODELS):
        box = axes[row, 0].get_position()
        fig.text(
            0.005,
            box.y0 + box.height / 2.0,
            MODEL_LABELS[model],
            ha="left",
            va="center",
            fontproperties=f_bold(12),
            color="#176a9a",
        )

    colorbar_axis = fig.add_axes((0.93, 0.245, 0.015, 0.49))
    scalar = ScalarMappable(norm=norm, cmap=cmap)
    colorbar = fig.colorbar(scalar, cax=colorbar_axis, orientation="vertical")
    colorbar.set_label("Lattice temperature Tl (K)", fontproperties=f_bold(10), labelpad=8, color="#17212b")
    ticks = np.linspace(vmin, vmax, 6)
    colorbar.set_ticks(ticks)
    colorbar.ax.tick_params(labelsize=8, length=2, pad=2)
    fig.legend(
        handles=[Patch(facecolor=INVALID_COLOR, edgecolor="none", label=f"灰色：分箱原子数不足 {MIN_BIN_ATOMS}，或无有效温度")],
        loc="lower center",
        bbox_to_anchor=(0.5, 0.035),
        frameon=False,
        prop=f_regular(8.5),
    )

    combined_png = HERE / "Ag_temperature_atomic_Tl_3D_0_40ps.png"
    combined_pdf = HERE / "Ag_temperature_atomic_Tl_3D_0_40ps.pdf"
    combined_tif = HERE / "Ag_temperature_atomic_Tl_3D_0_40ps_600dpi.tif"
    audit_csv = HERE / "temperature_atomic_Tl_3D_0_40ps_audit.csv"
    method_json = HERE / "temperature_atomic_Tl_3D_0_40ps_method.json"
    zip_path = HERE / "temperature_atomic_Tl_3D_0_40ps_download.zip"
    script_path = HERE / Path(__file__).name
    fig.savefig(combined_png, dpi=600, facecolor="white")
    fig.savefig(combined_pdf, dpi=600, facecolor="white")
    fig.savefig(combined_tif, dpi=600, facecolor="white", pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)

    with audit_csv.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(summaries[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(summaries)
    method = {
        "renderer": "OVITO Standard Vulkan renderer using Mesa software Vulkan, antialiasing level 1",
        "models": {"B": "nano B", "M3_star": "micro M3*"},
        "times_ps": list(TIMES_PS),
        "same_camera_particle_radius_and_color_scale": True,
        "panel_size_px": list(PANEL_SIZE),
        "particle_radius_A": PARTICLE_RADIUS_A,
        "simulation_box_A": {"x": [0, 200], "y": [0, 200], "z": [0, 300]},
        "bin_size_A": BIN_STEP_A,
        "local_temperature_method": "For Ag atoms inside the saved TTM domain (20 <= z < 200 Å), use the actual saved Tl cell value. For Ag outside the TTM domain, calculate mass-weighted bin kinetic temperature as 1.202723013814228*sum(m*|v-vCOM|^2)/(3*N-3), after subtracting each bin's mass-weighted COM velocity. For display, each fixed Ti3SiC2 atom is assigned an inverse-square-distance-weighted average of the local Tl values of up to 8 nearest Ag atoms within 10 Å. This visual transfer does not represent a kinetic temperature measurement of the fixed skeleton.",
        "skeleton_temperature_display_mapping": {
            "method": "inverse-square-distance-weighted local Tl average of nearest valid Ag atoms",
            "maximum_neighbors": SKELETON_NEARBY_AG_COUNT,
            "cutoff_A": SKELETON_NEARBY_AG_CUTOFF_A,
            "unmapped_atoms": "Gray when no valid Ag temperature is found within the cutoff",
        },
        "minimum_bin_atoms": MIN_BIN_ATOMS,
        "invalid_bins": "Ag bins with fewer than 10 atoms or zero thermal velocity variance are invalid; atoms with no valid temperature or skeleton neighbor mapping are gray. No vacuum interpolation is performed.",
        "fixed_atoms": "Ag atoms below z=20 Å are colored at the model's 300 K baseline because they have no thermal velocities. Fixed skeleton atoms receive their nearby Ag temperature for color display only.",
        "temperature_range_K": [vmin, vmax],
        "frame_timing": "0 ps uses original atoms.data at the 300 K baseline; later times use exact frame_{time_ps*2000}.dump.gz snapshots validated against each checkpoint's LAMMPS step offset.",
        "source_data_root": str(DATA_ROOT),
        "source_data_root_environment_variable": "AG_TTM_DATA_ROOT",
        "spray_and_vacuum": "All atoms in each trajectory frame are rendered at their original coordinates, including atoms above the Ag surface and the vacuum region to z=300 Å.",
        "outputs": [combined_png.name, combined_pdf.name, combined_tif.name, audit_csv.name],
    }
    method_json.write_text(json.dumps(method, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    with ZipFile(zip_path, "w", ZIP_DEFLATED, compresslevel=5) as archive:
        for path in (combined_png, audit_csv, method_json, script_path):
            archive.write(path, arcname=path.name)
    print(
        f"wrote {combined_png}, {combined_pdf}, {combined_tif}, {audit_csv}, {method_json}, {zip_path}",
        flush=True,
    )


if __name__ == "__main__":
    main()
    sys.stdout.flush()
    # Avoid a teardown crash in the bundled headless OVITO runtime after a successful render.
    os._exit(0)
