#!/usr/bin/env python3
"""Render plume maps using detached-droplet COM/rotation-corrected temperatures."""

from __future__ import annotations

import csv
import gc
import json
import math
import os
import sys
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import plot_sputter_temperature_cloud_30_100ps as render
import plot_temperature_atomic_tl_3d_0_40ps as base


OUT_DIR = HERE / "temperature_cloud_sputter_droplet_internal_30_100ps"
render.OUT_DIR = OUT_DIR
render.PANEL_DIR = OUT_DIR / "panels"
DATA_ROOT = render.DATA_ROOT
MODEL_LABELS = render.MODEL_LABELS
MODELS = render.MODELS
TIMES = render.TIMES

AG_TYPE = 4
AG_CLUSTER_CUTOFF_A = 4.0
SPUTTER_REFERENCE_Z_A = 210.0
MIN_DROPLET_ATOMS = 10
USER_COLOR_MAX_K = 10000.0
XY_PERIOD_A = base.XY_LENGTH_A
Z_TREE_PERIOD_A = 10000.0
Z_TREE_OFFSET_A = Z_TREE_PERIOD_A / 2.0


def ag_components(types: np.ndarray, positions: np.ndarray):
    """Find 4 Å Ag connected components with periodic x/y and open z."""
    ag_indices = np.flatnonzero(types == AG_TYPE)
    xyz = positions[ag_indices].copy()
    if not len(ag_indices):
        return ag_indices, np.empty(0, dtype=np.int32), np.empty(0, dtype=np.int64)
    xyz[:, 0] %= XY_PERIOD_A
    xyz[:, 1] %= XY_PERIOD_A
    xyz[:, 2] += Z_TREE_OFFSET_A
    tree = cKDTree(xyz, boxsize=(XY_PERIOD_A, XY_PERIOD_A, Z_TREE_PERIOD_A))
    pairs = tree.query_pairs(AG_CLUSTER_CUTOFF_A, output_type="ndarray")
    graph = coo_matrix(
        (np.ones(len(pairs), dtype=np.uint8), (pairs[:, 0], pairs[:, 1])),
        shape=(len(ag_indices), len(ag_indices)),
    ).tocsr()
    count, labels = connected_components(graph, directed=False)
    sizes = np.bincount(labels, minlength=count).astype(np.int64)
    return ag_indices, labels.astype(np.int32), sizes


def cluster_internal_temperature(
    positions: np.ndarray,
    velocities: np.ndarray,
    masses: np.ndarray,
    global_indices: np.ndarray,
) -> dict[str, float | int | np.ndarray]:
    """Remove mass COM translation and rigid rotation from one Ag droplet."""
    xyz_raw = positions[global_indices].astype(np.float64, copy=True)
    vel = velocities[global_indices].astype(np.float64, copy=False)
    mass = masses[global_indices].astype(np.float64, copy=False)
    n = len(global_indices)
    if n < MIN_DROPLET_ATOMS:
        raise ValueError(f"A reliable droplet needs at least {MIN_DROPLET_ATOMS} atoms")

    # Unwrap a cluster across periodic x/y boundaries around its first atom.
    delta = xyz_raw - xyz_raw[0]
    delta[:, :2] -= XY_PERIOD_A * np.rint(delta[:, :2] / XY_PERIOD_A)
    xyz = xyz_raw[0] + delta
    total_mass = float(mass.sum())
    center = np.sum(mass[:, None] * xyz, axis=0) / total_mass
    v_com = np.sum(mass[:, None] * vel, axis=0) / total_mass
    r = xyz - center
    v_no_translation = vel - v_com

    inertia = np.zeros((3, 3), dtype=np.float64)
    angular_momentum = np.zeros(3, dtype=np.float64)
    for atom_mass, rel, rel_vel in zip(mass, r, v_no_translation):
        inertia += atom_mass * (np.dot(rel, rel) * np.eye(3) - np.outer(rel, rel))
        angular_momentum += atom_mass * np.cross(rel, rel_vel)

    eigvals, eigvecs = np.linalg.eigh(inertia)
    max_eigenvalue = float(max(eigvals[-1], 0.0))
    active_axes = eigvals > max(max_eigenvalue * 1.0e-10, 1.0e-14)
    rotational_rank = int(active_axes.sum())
    if rotational_rank:
        omega = eigvecs[:, active_axes] @ (
            (eigvecs[:, active_axes].T @ angular_momentum) / eigvals[active_axes]
        )
    else:
        omega = np.zeros(3, dtype=np.float64)
    v_rotation = np.cross(np.broadcast_to(omega, r.shape), r)
    v_internal = v_no_translation - v_rotation

    kinetic_com = float(np.sum(mass * np.einsum("ij,ij->i", v_no_translation, v_no_translation)))
    kinetic_rotation = float(np.sum(mass * np.einsum("ij,ij->i", v_rotation, v_rotation)))
    kinetic_internal = float(np.sum(mass * np.einsum("ij,ij->i", v_internal, v_internal)))
    dof_com = 3 * n - 3
    dof_internal = dof_com - rotational_rank
    if dof_internal <= 0:
        raise RuntimeError(f"Non-positive internal degrees of freedom for {n}-atom droplet")
    temp_com = base.KINETIC_TO_K * kinetic_com / dof_com
    temp_internal = base.KINETIC_TO_K * kinetic_internal / dof_internal
    rot_energy_fraction = kinetic_rotation / kinetic_com if kinetic_com > 0.0 else 0.0

    return {
        "atom_count": int(n),
        "com_position_A": center,
        "com_velocity_A_ps": v_com,
        "com_speed_A_ps": float(np.linalg.norm(v_com)),
        "angular_velocity_rad_ps": omega,
        "angular_speed_rad_ps": float(np.linalg.norm(omega)),
        "rotational_rank": rotational_rank,
        "dof_com_only": int(dof_com),
        "dof_rotation_removed": int(dof_internal),
        "temperature_com_only_K": float(temp_com),
        "temperature_internal_rotation_removed_K": float(temp_internal),
        "temperature_rotation_delta_K": float(temp_internal - temp_com),
        "rotation_kinetic_fraction": float(rot_energy_fraction),
        "rotation_kinetic_sum_amu_A2_ps2": kinetic_rotation,
    }


def prepare_temperatures(offsets: dict[str, int]):
    masses_by_model = {model: base.read_masses(base.MODELS[model]) for model in MODELS}
    frames = {}
    summaries: list[dict] = []
    droplet_rows: list[dict] = []
    pooled_temperature: list[np.ndarray] = []

    for model in MODELS:
        for requested_label, frame_ps in TIMES:
            path, step = base.check_dump_time(model, frame_ps, offsets[model])
            ids, types, positions, velocities, _ = base.read_dump(path)
            mass_lookup = masses_by_model[model]
            masses = np.asarray([mass_lookup[int(t)] for t in types], dtype=np.float64)
            temperature, diagnostics = base.local_bin_temperature(
                types, positions, velocities, mass_lookup, ttm_tl=None
            )

            ag_indices, component_labels, component_sizes = ag_components(types, positions)
            if len(ag_indices):
                main_label = int(np.argmax(component_sizes))
                z_by_component = np.full(len(component_sizes), -np.inf, dtype=np.float64)
                ag_z = positions[ag_indices, 2]
                np.maximum.at(z_by_component, component_labels, ag_z)
                sorted_local_indices = np.argsort(component_labels, kind="stable")
                component_members = np.split(
                    sorted_local_indices, np.cumsum(component_sizes[:-1], dtype=np.int64)
                )
                detached = (np.arange(len(component_sizes)) != main_label) & (
                    z_by_component > SPUTTER_REFERENCE_Z_A
                )
                reliable = detached & (component_sizes >= MIN_DROPLET_ATOMS)
                unreliable_detached_atoms = int(
                    np.sum(component_sizes[detached & ~reliable])
                )
                detached_components = np.flatnonzero(reliable)
            else:
                main_label = -1
                detached = np.zeros(0, dtype=bool)
                reliable = np.zeros(0, dtype=bool)
                unreliable_detached_atoms = 0
                detached_components = np.empty(0, dtype=np.int32)

            # Detached plume atoms that are too sparse for a cluster temperature are gray.
            if len(ag_indices) and unreliable_detached_atoms:
                unreliable_by_atom = (detached & ~reliable)[component_labels]
                temperature[ag_indices[unreliable_by_atom]] = np.nan

            frame_droplets = []
            for component_id in detached_components:
                member_local = component_members[int(component_id)]
                global_indices = ag_indices[member_local]
                thermal = cluster_internal_temperature(
                    positions, velocities, masses, global_indices
                )
                droplet_temp = float(thermal["temperature_internal_rotation_removed_K"])
                temperature[global_indices] = droplet_temp
                row = {
                    "model": model,
                    "row_label": MODEL_LABELS[model],
                    "requested_time_label": requested_label,
                    "source_frame_ps": frame_ps,
                    "lammps_dump_step": int(step),
                    "cluster_id_this_frame": int(component_id),
                    "detachment_definition": "4 Å Ag connectivity component outside largest Ag component; component z_max > 210 Å",
                    "Ag_atom_count": int(thermal["atom_count"]),
                    "z_min_A": float(np.min(positions[global_indices, 2])),
                    "z_max_A": float(np.max(positions[global_indices, 2])),
                    "com_x_A": float(thermal["com_position_A"][0]),
                    "com_y_A": float(thermal["com_position_A"][1]),
                    "com_z_A": float(thermal["com_position_A"][2]),
                    "com_vx_A_ps": float(thermal["com_velocity_A_ps"][0]),
                    "com_vy_A_ps": float(thermal["com_velocity_A_ps"][1]),
                    "com_vz_A_ps": float(thermal["com_velocity_A_ps"][2]),
                    "com_speed_A_ps": float(thermal["com_speed_A_ps"]),
                    "angular_speed_rad_ps": float(thermal["angular_speed_rad_ps"]),
                    "temperature_com_only_K": float(thermal["temperature_com_only_K"]),
                    "temperature_internal_rotation_removed_K": droplet_temp,
                    "temperature_rotation_delta_K": float(thermal["temperature_rotation_delta_K"]),
                    "rotation_kinetic_fraction": float(thermal["rotation_kinetic_fraction"]),
                    "rotational_rank_removed": int(thermal["rotational_rank"]),
                    "internal_degrees_of_freedom": int(thermal["dof_rotation_removed"]),
                }
                frame_droplets.append(row)
                droplet_rows.append(row)

            # Skeleton display follows nearby Ag after droplet atoms receive their cluster Tl.
            ag_valid_mask = (types == AG_TYPE) & np.isfinite(temperature)
            ag_values = temperature[ag_valid_mask]
            temperature, skeleton = base.map_skeleton_temperature_from_nearby_ag(
                types, positions, temperature
            )
            valid = np.isfinite(temperature)
            valid_values = temperature[valid]
            pooled_temperature.append(valid_values.copy())

            cluster_t = np.asarray(
                [r["temperature_internal_rotation_removed_K"] for r in frame_droplets],
                dtype=np.float64,
            )
            cluster_com_speeds = np.asarray(
                [r["com_speed_A_ps"] for r in frame_droplets], dtype=np.float64
            )
            cluster_atoms = np.asarray(
                [r["Ag_atom_count"] for r in frame_droplets], dtype=np.float64
            )
            cluster_com_t = np.asarray(
                [r["temperature_com_only_K"] for r in frame_droplets], dtype=np.float64
            )
            rotation_fraction = np.asarray(
                [r["rotation_kinetic_fraction"] for r in frame_droplets], dtype=np.float64
            )
            hottest_index = int(np.argmax(cluster_t)) if len(cluster_t) else -1
            summaries.append({
                "model": model,
                "row_label": MODEL_LABELS[model],
                "requested_time_label": requested_label,
                "source_frame_ps": frame_ps,
                "lammps_dump_step": int(step),
                "Ag_connected_component_cutoff_A": AG_CLUSTER_CUTOFF_A,
                "detached_component_z_max_threshold_A": SPUTTER_REFERENCE_Z_A,
                "minimum_reliable_droplet_atoms": MIN_DROPLET_ATOMS,
                "qualifying_detached_droplet_count": int(len(frame_droplets)),
                "qualifying_droplet_total_Ag_atoms": int(cluster_atoms.sum()) if len(cluster_atoms) else 0,
                "unreliable_detached_atoms_rendered_gray": unreliable_detached_atoms,
                "droplet_cluster_weighted_mean_internal_T_K": float(np.mean(cluster_t)) if len(cluster_t) else math.nan,
                "droplet_atom_weighted_mean_internal_T_K": float(np.average(cluster_t, weights=cluster_atoms)) if len(cluster_t) else math.nan,
                "droplet_cluster_weighted_mean_COM_only_T_K": float(np.mean(cluster_com_t)) if len(cluster_com_t) else math.nan,
                "hottest_droplet_internal_T_K": float(cluster_t[hottest_index]) if len(cluster_t) else math.nan,
                "hottest_droplet_cluster_id": int(frame_droplets[hottest_index]["cluster_id_this_frame"]) if len(cluster_t) else "",
                "hottest_droplet_Ag_atom_count": int(frame_droplets[hottest_index]["Ag_atom_count"]) if len(cluster_t) else 0,
                "hottest_droplet_COM_speed_A_ps": float(frame_droplets[hottest_index]["com_speed_A_ps"]) if len(cluster_t) else math.nan,
                "mean_droplet_COM_speed_A_ps": float(np.mean(cluster_com_speeds)) if len(cluster_com_speeds) else math.nan,
                "max_droplet_COM_speed_A_ps": float(np.max(cluster_com_speeds)) if len(cluster_com_speeds) else math.nan,
                "mean_rotation_kinetic_fraction": float(np.mean(rotation_fraction)) if len(rotation_fraction) else math.nan,
                "valid_Ag_atoms_including_droplets": int(ag_valid_mask.sum()),
                "Ag_mean_temperature_K": float(np.mean(ag_values)) if len(ag_values) else math.nan,
                "Ag_p99_temperature_K": float(np.percentile(ag_values, 99)) if len(ag_values) else math.nan,
                "Ag_max_temperature_K": float(np.max(ag_values)) if len(ag_values) else math.nan,
                "all_valid_atom_count_including_skeleton_proxy": int(valid.sum()),
                "invalid_atoms_rendered_light_gray": int((~valid).sum()),
                "valid_local_velocity_bins": int(diagnostics["valid_kinetic_bins"]),
                "fixed_skeleton_atoms_mapped_from_nearby_Ag": int(skeleton["skeleton_atoms_mapped_from_nearby_Ag"]),
                "fixed_skeleton_atoms_without_nearby_Ag": int(skeleton["skeleton_atoms_without_nearby_Ag"]),
                "fixed_Ag_base_atoms_300K": int(diagnostics["fixed_ag_base_300K"]),
                "bin_width_A": base.BIN_STEP_A,
                "minimum_atoms_per_local_bin": render.MIN_BIN_ATOMS,
            })
            order = np.argsort(ids)
            frames[(model, frame_ps)] = (ids[order], temperature[order])
            print(
                f"{model} request {requested_label} (frame {frame_ps}): "
                f"droplets {len(frame_droplets)}, droplet Ag atoms "
                f"{int(cluster_atoms.sum()) if len(cluster_atoms) else 0}, "
                f"droplet T mean/max "
                f"{np.mean(cluster_t):.1f}/{np.max(cluster_t):.1f} K" if len(cluster_t) else
                f"{model} request {requested_label} (frame {frame_ps}): no qualifying droplets",
                flush=True,
            )
            del ids, types, positions, velocities, temperature, masses
            gc.collect()

    pooled = np.concatenate(pooled_temperature)
    p9995 = float(np.percentile(pooled, 99.95))
    color_max = float(math.ceil(p9995 / 1000.0) * 1000.0)
    observed_max = float(np.max(pooled))
    return frames, summaries, droplet_rows, color_max, p9995, observed_max


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError(f"No rows to write to {path}")
    with path.open("w", newline="", encoding="utf-8-sig") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    offsets = render.load_offsets()
    frames, summaries, droplet_rows, _data_derived_color_max, p9995, observed_max = prepare_temperatures(offsets)
    color_max = USER_COLOR_MAX_K
    cmap = base.make_colormap()
    full_outputs = render.compose_version(
        "full", {"center_z": 760.0, "half_height": 850.0}, frames, color_max, cmap
    )
    zoom_outputs = render.compose_version(
        "near_surface", {"center_z": 350.0, "half_height": 450.0}, frames, color_max, cmap
    )

    summary_csv = OUT_DIR / "detached_droplet_temperature_summary.csv"
    cluster_csv = OUT_DIR / "detached_droplet_temperature_by_cluster.csv"
    write_csv(summary_csv, summaries)
    if droplet_rows:
        write_csv(cluster_csv, droplet_rows)
    else:
        cluster_csv.write_text("No qualifying detached droplets in selected frames.\n", encoding="utf-8")

    method = {
        "renderer": "OVITO OpenGLRenderer using Mesa Lavapipe software Vulkan driver; white background, no shadows or simulation box edges",
        "temperature_color_scale_K": [render.COLOR_MIN_K, color_max],
        "figure_layout": {
            "grid": "2 rows × 5 columns",
            "row_order": ["纳米", "微米"],
            "time_labels_above_columns": [label for label, _frame in TIMES],
            "panel_borders": "thin light gray",
            "colorbar_label": "Ag局部晶格温度（K）",
            "in_figure_language": "Chinese; ps and K retained as units",
            "canvas_size_in": list(render.FIGURE_SIZE),
            "panel_render_size_px": list(render.PANEL_SIZE),
            "time_label_font_pt": 16,
            "row_label_font_pt": 18,
            "colorbar_label_font_pt": 15,
            "colorbar_tick_font_pt": 12,
        },
        "color_scale_upper_selection": {
            "basis": "fixed at the requested 10000 K for visual comparison; data-derived pooled p99.95 is recorded for reference",
            "pooled_p99_95_K": p9995,
            "observed_max_K": observed_max,
            "values_above_color_max": "clipped to red in the rendering; original temperature values are preserved in the CSV files",
        },
        "saved_trajectory_time_mapping": [
            {"requested_time_label": label, "source_snapshot_ps": frame} for label, frame in TIMES
        ],
        "substrate_temperature_method": "10 Å spatial bins, separated by Ag and Ti3SiC2 material groups, mass-weighted local COM velocity removed; bins with <10 atoms invalid",
        "detached_droplet_definition": {
            "atom_type": AG_TYPE,
            "connectivity_cutoff_A": AG_CLUSTER_CUTOFF_A,
            "periodic_dimensions": "x and y periodic; z open",
            "detached_from_substrate": "component is not the largest Ag connectivity component and has z_max > 210 Å",
            "minimum_reliable_cluster_size_atoms": MIN_DROPLET_ATOMS,
            "smaller_detached_components": "their atoms are assigned NaN and rendered light gray",
        },
        "detached_droplet_temperature_method": {
            "center_of_mass_translation_removed": True,
            "whole_cluster_rotation_removed": True,
            "rotation_fit": "mass-weighted rigid-body angular velocity omega = pseudoinverse(inertia tensor) times angular momentum",
            "degrees_of_freedom": "3N - 3 - rotational inertia tensor rank",
            "temperature_com_only_also_reported": True,
            "temperature_assigned_for_cloud_rendering": "one scalar rotation-corrected internal temperature per droplet, assigned to its Ag atoms",
            "com_speed_unit": "Å/ps",
            "angular_speed_unit": "rad/ps",
            "local_kinetic_factor_K_per_amu_A2_ps2": base.KINETIC_TO_K,
        },
        "fixed_skeleton_display": "nearest Ag-derived temperature proxy as in prior map; not a measured kinetic temperature because skeleton atoms are fixed",
        "invalid_atoms": "light gray at the same particle radius and fully opaque so all atoms remain visible; only existing atoms are rendered and no vacuum values are interpolated",
        "summary_columns": {
            "droplet_cluster_weighted_mean_internal_T_K": "arithmetic mean across qualifying detached droplet clusters",
            "droplet_atom_weighted_mean_internal_T_K": "mean weighted by droplet Ag atom count",
            "hottest_droplet_internal_T_K": "maximum rotation-corrected droplet-level temperature; the scalar internal T of that cluster",
        },
        "outputs": [p.name for p in (*full_outputs, *zoom_outputs)] + [summary_csv.name, cluster_csv.name],
        "download_archives": {
            "composites_and_data": "Ag_sputter_cloud_droplet_internal_30_100ps_download.zip",
            "20_individual_panels": "Ag_sputter_cloud_droplet_panels_30_100ps_download.zip",
        },
    }
    method_path = OUT_DIR / "detached_droplet_temperature_method.json"
    method_path.write_text(json.dumps(method, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    zip_path = OUT_DIR / "Ag_sputter_cloud_droplet_internal_30_100ps_download.zip"
    with ZipFile(zip_path, "w", ZIP_DEFLATED, compresslevel=5) as archive:
        for path in (*full_outputs, *zoom_outputs, summary_csv, cluster_csv, method_path, Path(__file__)):
            archive.write(path, arcname=path.name)
    panel_zip_path = OUT_DIR / "Ag_sputter_cloud_droplet_panels_30_100ps_download.zip"
    with ZipFile(panel_zip_path, "w", ZIP_DEFLATED, compresslevel=5) as archive:
        for path in sorted(render.PANEL_DIR.rglob("*.png")):
            archive.write(path, arcname=f"panels/{path.parent.name}/{path.name}")
    print(f"wrote corrected droplet temperature maps, tables and split downloads in {OUT_DIR}", flush=True)


if __name__ == "__main__":
    main()
