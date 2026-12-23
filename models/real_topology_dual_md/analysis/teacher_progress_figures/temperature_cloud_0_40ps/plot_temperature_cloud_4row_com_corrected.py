#!/usr/bin/env python3
"""Render a four-row, COM-corrected 0–30 ps local temperature comparison."""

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

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from matplotlib.patches import Rectangle

import plot_temperature_atomic_tl_3d_0_40ps as base

base.MODEL_LABELS = {"B": "纳米", "M3_star": "微米"}
base.PANEL_SIZE = (2200, 1800)


TIMES_EARLY = (0, 5, 10, 15)
TIMES_LATE = (20, 25, 30)
ROWS = (
    ("B", TIMES_EARLY, "纳米"),
    ("M3_star", TIMES_EARLY, "微米"),
    ("B", TIMES_LATE, "纳米"),
    ("M3_star", TIMES_LATE, "微米"),
)
OUT_DIR = HERE / "temperature_cloud_4row_com_corrected_0_30ps"
PANELS_DIR = OUT_DIR / "panels"
COLOR_MAX_K = 3000.0


def fill_missing_display_temperature(
    positions: np.ndarray,
    temperature: np.ndarray,
) -> tuple[np.ndarray, int]:
    """Color existing atoms with the nearest valid local-temperature sample.

    This is a rendering-only nearest-neighbor estimate for atoms that fall in
    an under-populated 10 Å bin. It adds no points to empty space and does not
    replace the unfilled measurements reported in the audit table.
    """
    result = temperature.copy()
    missing = ~np.isfinite(result)
    valid = ~missing
    if not missing.any():
        return result, 0
    if not valid.any():
        raise RuntimeError("No valid local temperature samples are available for display")

    valid_xyz = positions[valid].copy()
    query_xyz = positions[missing].copy()
    valid_xyz[:, :2] %= base.XY_LENGTH_A
    query_xyz[:, :2] %= base.XY_LENGTH_A
    # x/y are periodic; the large z period keeps the open surface nonperiodic.
    tree = base.cKDTree(valid_xyz, boxsize=(base.XY_LENGTH_A, base.XY_LENGTH_A, 1.0e6))
    _, nearest = tree.query(query_xyz, k=1, workers=-1)
    result[missing] = result[valid][nearest]
    return result, int(missing.sum())


def prepare_frame(model: str, time_ps: int, offset: int, masses: dict[int, float]):
    if time_ps == 0:
        ids, types, positions, temperature, diagnostics = base.initial_or_frame(
            model, time_ps, offset, masses
        )
    else:
        path, _ = base.check_dump_time(model, time_ps, offset)
        ids, types, positions, velocities, step = base.read_dump(path)
        # Recompute every Ag bin from the trajectory so TTM and plume atoms use
        # the same thermal estimator, with each bin's mass-weighted COM removed.
        temperature, diagnostics = base.local_bin_temperature(
            types, positions, velocities, masses, ttm_tl=None
        )
        diagnostics["dump_step"] = int(step[0])
        del velocities

    temperature, skeleton_proxy = base.map_skeleton_temperature_from_nearby_ag(
        types, positions, temperature
    )
    diagnostics.update(skeleton_proxy)
    measured_finite = np.isfinite(temperature)
    display_temperature, interpolated_atoms = fill_missing_display_temperature(
        positions, temperature
    )
    order = np.argsort(ids)
    ids_sorted = ids[order]
    temperature_sorted = display_temperature[order]

    ag_mask = (types == 4) & measured_finite
    skeleton_mask = (types >= 1) & (types <= 3) & measured_finite
    ag_values = temperature[ag_mask]
    skeleton_values = temperature[skeleton_mask]
    values = display_temperature[np.isfinite(display_temperature)]
    summary = {
        "model": model,
        "time_ps": time_ps,
        "dump_step": diagnostics["dump_step"],
        "atom_count": int(len(ids)),
        "valid_temperature_atoms": int(measured_finite.sum()),
        "invalid_temperature_atoms": int((~measured_finite).sum()),
        "display_nearest_temperature_estimates": interpolated_atoms,
        "Ag_valid_atoms": int(ag_mask.sum()),
        "Ag_mean_K": float(np.mean(ag_values)) if ag_values.size else math.nan,
        "Ag_min_K": float(np.min(ag_values)) if ag_values.size else math.nan,
        "Ag_max_K": float(np.max(ag_values)) if ag_values.size else math.nan,
        "Ag_atoms_above_color_max": int(np.count_nonzero(ag_values > COLOR_MAX_K)),
        "skeleton_proxy_atoms": int(skeleton_mask.sum()),
        "skeleton_proxy_mean_K": float(np.mean(skeleton_values)) if skeleton_values.size else math.nan,
        "all_display_min_K": float(np.min(values)) if values.size else math.nan,
        "all_display_max_K": float(np.max(values)) if values.size else math.nan,
        "fixed_Ag_base_atoms_300K": int(diagnostics["fixed_ag_base_300K"]),
        "fixed_skeleton_atoms": int(diagnostics["fixed_tsc_skeleton_300K"]),
        "valid_local_velocity_bins": int(diagnostics["valid_kinetic_bins"]),
        "minimum_atoms_per_velocity_bin": base.MIN_BIN_ATOMS,
        "bin_width_A": base.BIN_STEP_A,
    }
    return ids_sorted, temperature_sorted, summary


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    PANELS_DIR.mkdir(parents=True, exist_ok=True)
    checkpoints = {
        model: json.loads((base.DATA_ROOT / model / "checkpoint_latest.json").read_text())
        for model in base.MODELS
    }
    masses = {model: base.read_masses(path) for model, path in base.MODELS.items()}
    selected_times = tuple(dict.fromkeys(TIMES_EARLY + TIMES_LATE))
    frames: dict[tuple[str, int], tuple[np.ndarray, np.ndarray]] = {}
    summaries: list[dict[str, int | float | str]] = []
    minimum = math.inf
    maximum = -math.inf

    for model in base.MODELS:
        offset = int(checkpoints[model]["lammps_step_offset"])
        for time_ps in selected_times:
            ids, temperature, summary = prepare_frame(model, time_ps, offset, masses[model])
            frames[(model, time_ps)] = (ids, temperature)
            summaries.append(summary)
            minimum = min(minimum, float(summary["all_display_min_K"]))
            maximum = max(maximum, float(summary["all_display_max_K"]))
            print(
                f"prepared {model} {time_ps:02d} ps: "
                f"Ag mean={summary['Ag_mean_K']:.1f} K, "
                f"range={summary['all_display_min_K']:.1f}–{summary['all_display_max_K']:.1f} K, "
                f"valid bins={summary['valid_local_velocity_bins']}",
                flush=True,
            )
            gc.collect()

    if not (np.isfinite(minimum) and np.isfinite(maximum)):
        raise RuntimeError("No finite local temperatures were calculated")
    # The requested display range uses the simulation's 300 K baseline.
    vmin = 300.0
    vmax = COLOR_MAX_K
    if vmax <= vmin:
        raise RuntimeError(f"Requested color maximum {vmax:g} K is not above data-derived minimum {vmin:g} K")
    norm = Normalize(vmin=vmin, vmax=vmax, clip=True)
    cmap = base.make_colormap()
    print(f"shared displayed-atom temperature scale: {vmin:.0f}–{vmax:.0f} K", flush=True)

    panel_paths: dict[tuple[str, int], Path] = {
        (model, time_ps): PANELS_DIR / f"{model}_{time_ps:02d}ps_local_COM_corrected.png"
        for model in base.MODELS
        for time_ps in selected_times
    }
    reuse_panels = os.environ.get("REUSE_RENDERED_PANELS") == "1"
    if reuse_panels and not all(path.is_file() for path in panel_paths.values()):
        raise FileNotFoundError("REUSE_RENDERED_PANELS=1 but one or more rendered panels are missing")
    if reuse_panels:
        print("reusing the existing OVITO panels", flush=True)
    else:
        for model in base.MODELS:
            for time_ps in selected_times:
                ids, temperature = frames[(model, time_ps)]
                target = panel_paths[(model, time_ps)]
                base.render_panel(model, time_ps, ids, temperature, norm, cmap, target, show_header=False)
                print(f"rendered {model} {time_ps:02d} ps", flush=True)

    fig = plt.figure(figsize=(19.0, 16.0), facecolor="white")
    grid = fig.add_gridspec(4, 8)
    row_label_anchors = []
    time_label_anchors = []
    for row_index, (model, times, row_label) in enumerate(ROWS):
        columns = (0, 2, 4, 6) if len(times) == 4 else (1, 3, 5)
        axes = []
        for column_index, (time_ps, start_column) in enumerate(zip(times, columns)):
            axis = fig.add_subplot(grid[row_index, start_column : start_column + 2])
            panel = plt.imread(panel_paths[(model, time_ps)])
            axis.imshow(panel)
            axis.set_axis_off()
            axis.add_patch(
                Rectangle(
                    (0.0, 0.0), 1.0, 1.0,
                    transform=axis.transAxes,
                    fill=False,
                    edgecolor="#e1e7ec",
                    linewidth=1.0,
                    zorder=10,
                )
            )
            axes.append(axis)
            if row_index in (0, 2):
                time_label_anchors.append((axis, time_ps))
        row_label_anchors.append((axes[0], row_label))

    fig.subplots_adjust(left=0.09, right=0.90, bottom=0.075, top=0.91, wspace=0.012, hspace=0.12)
    for label_axis, row_label in row_label_anchors:
        box = label_axis.get_position()
        fig.text(
            0.006,
            box.y0 + box.height / 2.0,
            row_label,
            ha="left",
            va="center",
            fontproperties=base.f_bold(16),
            color="#176a9a",
        )
    for time_axis, time_ps in time_label_anchors:
        box = time_axis.get_position()
        fig.text(
            box.x0 + box.width / 2.0,
            box.y1 + 0.003,
            f"{time_ps} ps",
            ha="center",
            va="bottom",
            fontproperties=base.f_bold(16),
            color="#26323d",
        )
    fig.suptitle(
        "Ag–Ti3SiC2 三维局部温度场演化（0–30 ps）",
        y=0.982,
        fontproperties=base.f_bold(25),
        color="#17212b",
    )
    fig.text(
        0.5,
        0.949,
        "Ag 局部热运动温度 · 统一色标",
        ha="center",
        va="center",
        fontproperties=base.f_regular(13),
        color="#34414d",
    )

    colorbar_axis = fig.add_axes((0.925, 0.20, 0.017, 0.62))
    scalar = ScalarMappable(norm=norm, cmap=cmap)
    colorbar = fig.colorbar(scalar, cax=colorbar_axis, orientation="vertical")
    colorbar.set_label("Ag 局部热运动温度 (K)", fontproperties=base.f_bold(14), labelpad=12, color="#17212b")
    ticks = [vmin, *[tick for tick in (1000, 2000, 3000) if vmin < tick < vmax], vmax]
    colorbar.set_ticks(ticks)
    colorbar.ax.tick_params(labelsize=12, length=4, pad=5)

    stem = "Ag_temperature_3D_4rows_COM_corrected_0_30ps"
    png_path = OUT_DIR / f"{stem}.png"
    pdf_path = OUT_DIR / f"{stem}.pdf"
    tif_path = OUT_DIR / f"{stem}_600dpi.tif"
    csv_path = OUT_DIR / f"{stem}_audit.csv"
    method_path = OUT_DIR / f"{stem}_method.json"
    zip_path = OUT_DIR / f"{stem}_download.zip"

    fig.savefig(png_path, dpi=600, facecolor="white")
    fig.savefig(pdf_path, dpi=600, facecolor="white")
    fig.savefig(tif_path, dpi=600, facecolor="white", pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)

    with csv_path.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(summaries[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(summaries)

    method = {
        "times_ps": list(selected_times),
        "four_rows": [
            {"model": model, "times_ps": list(times), "label": label}
            for model, times, label in ROWS
        ],
        "local_temperature_method": (
            "All Ag atoms use raw dump velocities in 10 Å spatial bins. Within each material group, "
            "subtract the mass-weighted local bin COM velocity and calculate T as "
            "1.202723013814228*sum(m*|v-vCOM|^2)/(3*N-3). Bins with fewer than 10 atoms are invalid. "
            "The saved TTM Tl field is not used for particle colors, so Ag in the TTM region and plume "
            "use the same post-processing definition."
        ),
        "skeleton_temperature_display_mapping": (
            "The Ti3SiC2 skeleton is fixed and has no kinetic temperature. Its displayed value is the "
            "inverse-square-distance-weighted temperature of up to 8 nearest valid Ag atoms within 10 Å."
        ),
        "missing_temperature_display_mapping": (
            "Atoms without a valid measured local temperature (under-populated spatial bin or no Ag "
            "within the skeleton proxy cutoff) are colored using the nearest atom with a valid local "
            "temperature. This rendering-only estimate applies only at existing atom positions; no "
            "vacuum points are created. Raw measured valid/invalid counts remain in the audit CSV."
        ),
        "initial_frame": "The 0 ps atoms.data has no velocities; all atoms use the 300 K baseline for display.",
        "color_scale_K": [vmin, vmax],
        "observed_display_temperature_range_K": [minimum, maximum],
        "color_scale_selection": "The lower bound is fixed at the 300 K base temperature. The upper bound is fixed at the user's requested 3000 K; Normalize(clip=True) saturates values below 300 K or above 3000 K at the corresponding endpoint color.",
        "Ag_atoms_above_color_max": int(sum(int(row["Ag_atoms_above_color_max"]) for row in summaries)),
        "color_map_shared_with_colorbar": True,
        "minimum_atoms_per_velocity_bin": base.MIN_BIN_ATOMS,
        "bin_width_A": base.BIN_STEP_A,
        "particle_radius_A": base.PARTICLE_RADIUS_A,
        "source_data_root": str(base.DATA_ROOT),
        "outputs": [png_path.name, pdf_path.name, tif_path.name, csv_path.name],
    }
    method_path.write_text(json.dumps(method, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    with ZipFile(zip_path, "w", ZIP_DEFLATED, compresslevel=5) as archive:
        # Keep the convenience ZIP below GitHub's per-file limit; the full
        # 600 dpi TIFF remains available as a separate download.
        for path in (png_path, pdf_path, csv_path, method_path, Path(__file__)):
            archive.write(path, arcname=path.name)
    print(f"wrote {png_path}\n{pdf_path}\n{tif_path}\n{csv_path}\n{zip_path}", flush=True)


if __name__ == "__main__":
    main()
    sys.stdout.flush()
    # Keep process exit clean under the bundled headless OVITO runtime.
    os._exit(0)
