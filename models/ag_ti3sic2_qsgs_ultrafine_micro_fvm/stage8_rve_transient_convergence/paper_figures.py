#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""生成Stage 8双尺度RVE论文图件（仅为数值固态热传导结果）。"""
from __future__ import annotations

import csv
import json
import shutil
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import colors
from scipy.ndimage import map_coordinates

PROJECT = Path(__file__).resolve().parents[1]
HERE = Path(__file__).resolve().parent
STAGE7 = PROJECT / "stage7_macro_grid_rve"
OUT = HERE / "results" / "paper_figures"
sys.path.insert(0, str(PROJECT))
sys.path.insert(0, str(HERE))
from heat_flux_audit import flux_components  # noqa: E402
from material_database_v2.material_model import PankratzMaterials  # noqa: E402

SCALES = {"ultrafine_10um": 10e-6, "micro_200um": 200e-6}
NATIVE = HERE / "results" / "transient" / "native" / "dt_10us_R0e+00_figure_snapshots"
MATCHED = HERE / "results" / "transient" / "matched"
FIG = HERE / "results" / "heat_flux_audit" / "interface_heat_flux_sensitivity.png"


def csv_rows(path):
    with path.open(newline="", encoding="utf-8") as stream:
        out = []
        for raw in csv.DictReader(stream):
            row = {}
            for key, value in raw.items():
                try:
                    row[key] = float(value)
                except (ValueError, TypeError):
                    row[key] = value
            out.append(row)
        return out


def load_field(mode, dt, scale, root=NATIVE):
    path = root / scale / "final_field.npz" if root == NATIVE else root / f"dt_{dt:g}us_R0e+00" / scale / "final_field.npz"
    with np.load(path, allow_pickle=False) as data:
        return data["temperature_K"].copy(), data["ag_fraction"].copy()


def load_history(mode, dt, scale, root=NATIVE):
    path = root / scale / "history.csv" if root == NATIVE else root / f"dt_{dt:g}us_R0e+00" / scale / "history.csv"
    return csv_rows(path)


def figure_01_two_phase_geometry():
    from geometry_remap_audit import remap_conservative
    fig = plt.figure(figsize=(12, 5), constrained_layout=True)
    for col, (scale, edge) in enumerate(SCALES.items(), 1):
        path = (PROJECT / "ultrafine_500nm" / "fvm_inputs" / "qsgs_seed_1105_fvm.npz"
                if scale == "ultrafine_10um" else PROJECT / "micro_10um" / "fvm_inputs" / "qsgs_seed_1105_fvm.npz")
        with np.load(path, allow_pickle=False) as data:
            ag = remap_conservative(data["ag_fraction"], 100)
        coarse = ag[::4, ::4, ::4]
        coords = (np.indices(coarse.shape).reshape(3, -1).T + .5) * (edge / 25) * 1e6
        phase = coarse.ravel() >= .5
        rng = np.random.default_rng(815 + col)
        ag_idx, ti_idx = np.flatnonzero(phase), np.flatnonzero(~phase)
        ag_idx = rng.choice(ag_idx, min(1800, ag_idx.size), replace=False)
        ti_idx = rng.choice(ti_idx, min(1800, ti_idx.size), replace=False)
        ax = fig.add_subplot(1, 2, col, projection="3d")
        ax.scatter(*coords[ti_idx].T, s=2, c="#0f766e", alpha=.26, label="Ti₃SiC₂")
        ax.scatter(*coords[ag_idx].T, s=2, c="#cbd5e1", alpha=.38, label="Ag")
        ax.set_title(f"{scale.replace('_',' ')}; edge = {edge*1e6:g} μm\n150³ source conservatively remapped to 100³; display sampled")
        ax.set_xlabel("x (μm)"); ax.set_ylabel("y (μm)"); ax.set_zlabel("z (μm)")
        ax.set_box_aspect((1, 1, 1)); ax.legend(markerscale=3, loc="upper left")
    fig.suptitle("Two-phase QSGS RVE geometries; Ag 70 vol%, Ti₃SiC₂ 30 vol%")
    fig.savefig(OUT / "fig01_three_dimensional_two_phase_geometries.png", dpi=180)
    plt.close(fig)


def figure_02_temperature_snapshots():
    times_us = (250, 500, 750, 1000)
    fig, axes = plt.subplots(2, 5, figsize=(17, 7), constrained_layout=True)
    images = []
    for i, (scale, edge) in enumerate(SCALES.items()):
        initial = np.full((100, 100, 100), 300.0)
        frames = [(0, initial)]
        for time_us in times_us:
            path = NATIVE / scale / "snapshots" / f"temperature_{time_us}us.npz"
            with np.load(path, allow_pickle=False) as data:
                frames.append((time_us, data["temperature_K"].copy()))
        for j, (time_us, field) in enumerate(frames):
            ax = axes[i, j]
            image = ax.imshow(field[:, :, field.shape[2] // 2].T, origin="lower", cmap="inferno",
                              vmin=300, vmax=311, extent=(0, edge*1e6, 0, edge*1e6), interpolation="nearest")
            images.append(image)
            ax.set_title(f"{time_us/1000:g} ms")
            ax.set_xlabel("x (μm)"); ax.set_ylabel("y (μm)")
            if j == 0: ax.text(.02, .98, f"{scale.replace('_',' ')}\nedge={edge*1e6:g} μm", transform=ax.transAxes,
                               ha="left", va="top", color="white", fontsize=9)
    fig.colorbar(images[-1], ax=axes, label="Temperature (K)", shrink=.8)
    fig.suptitle("Native-scale boundary mapping: local midplane temperature snapshots (no melting)")
    fig.savefig(OUT / "fig02_native_1ms_temperature_snapshots.png", dpi=180)
    plt.close(fig)


def figure_03_phase_temperatures():
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), constrained_layout=True)
    for ax, (scale, _) in zip(axes, SCALES.items()):
        rows = load_history("native", 10, scale)
        t = np.asarray([r["time_s"] for r in rows]) * 1e3
        ax.plot(t, [r.get("Ag_volume_weighted_mean_temperature_K", np.nan) for r in rows], label="Ag volume-weighted mean", lw=2)
        ax.plot(t, [r.get("Ti3SiC2_volume_weighted_mean_temperature_K", np.nan) for r in rows], label="Ti₃SiC₂ volume-weighted mean", lw=2)
        ax.plot(t, [r.get("center_half_edge_cube_mean_temperature_K", np.nan) for r in rows], label="center half-edge cube mean", lw=1.6, ls="--")
        ax.set_title(f"{scale.replace('_',' ')}; native boundary")
        ax.set_xlabel("Physical time (ms)"); ax.set_ylabel("Temperature (K)"); ax.grid(alpha=.25); ax.legend(fontsize=8)
    fig.suptitle("Phase-average and fixed-region temperature histories; numerical 10 W load")
    fig.savefig(OUT / "fig03_ag_ti3sic2_mean_temperature.png", dpi=180)
    plt.close(fig)


def figure_04_percentile_temperatures():
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), constrained_layout=True)
    for ax, (scale, _) in zip(axes, SCALES.items()):
        rows = load_history("native", 10, scale)
        t = np.asarray([r["time_s"] for r in rows]) * 1e3
        for key, label, style in (("Tmax_K", "Tmax", "-"), ("T99_K", "T99", "--"), ("T99_9_K", "T99.9", ":")):
            ax.plot(t, [r.get(key, np.nan) for r in rows], label=label, ls=style, lw=2)
        ax.set_title(f"{scale.replace('_',' ')}; native boundary")
        ax.set_xlabel("Physical time (ms)"); ax.set_ylabel("Temperature (K)"); ax.grid(alpha=.25); ax.legend()
    fig.suptitle("Peak and high-percentile temperature histories")
    fig.savefig(OUT / "fig04_tmax_t99_t999_evolution.png", dpi=180)
    plt.close(fig)


def figure_05_3d_temperature_slices():
    materials = PankratzMaterials(1.0)
    fields = [load_field("native", 10, scale) for scale in SCALES]
    vmin = min(float(np.min(t)) for t, _ in fields); vmax = max(float(np.max(t)) for t, _ in fields)
    norm = colors.Normalize(vmin=vmin, vmax=vmax); cmap = plt.get_cmap("inferno")
    fig = plt.figure(figsize=(12, 5), constrained_layout=True)
    for idx, ((scale, edge), (temperature, _)) in enumerate(zip(SCALES.items(), fields), 1):
        ax = fig.add_subplot(1, 2, idx, projection="3d")
        stride = 4; u = np.linspace(0, edge*1e6, 100)[::stride]
        I, J = np.meshgrid(u, u, indexing="ij"); mid = edge*1e6/2
        Txy = temperature[::stride, ::stride, 50]
        ax.plot_surface(I, J, np.full_like(I, mid), facecolors=cmap(norm(Txy)), rstride=1, cstride=1, shade=False)
        ax.plot_surface(np.full_like(I, mid), I, J, facecolors=cmap(norm(temperature[50, ::stride, ::stride])), shade=False)
        ax.plot_surface(I, np.full_like(I, mid), J, facecolors=cmap(norm(temperature[::stride, 50, ::stride])), shade=False)
        ax.set_xlim(0, edge*1e6); ax.set_ylim(0, edge*1e6); ax.set_zlim(0, edge*1e6)
        ax.set_xlabel("x (μm)"); ax.set_ylabel("y (μm)"); ax.set_zlabel("z (μm)")
        ax.set_box_aspect((1, 1, 1)); ax.set_title(f"{scale.replace('_',' ')}; edge={edge*1e6:g} μm; t=1 ms")
    mappable = plt.cm.ScalarMappable(norm=norm, cmap=cmap); fig.colorbar(mappable, ax=fig.axes, label="Temperature (K)", shrink=.75)
    fig.suptitle("Orthogonal 3D temperature cuts; solid-state response")
    fig.savefig(OUT / "fig05_final_three_dimensional_temperature_slices.png", dpi=180)
    plt.close(fig)


def trace_paths(q_components, start, max_steps=240):
    """沿q方向以三线性插值执行简化RK2路径追踪。"""
    shape = q_components[0].shape
    point = np.asarray(start, dtype=float)
    path = [point.copy()]
    def sample(vector, p):
        return np.asarray([map_coordinates(component, p[:, None], order=1, mode="nearest")[0]
                           for component in vector])
    for _ in range(max_steps):
        q1 = sample(q_components, point)
        mag = np.linalg.norm(q1)
        if mag < 1e-12: break
        d1 = q1 / mag
        middle = point + .45 * d1
        q2 = sample(q_components, middle)
        mag2 = np.linalg.norm(q2)
        if mag2 < 1e-12: break
        nxt = point + .45 * q2 / mag2
        if np.any(nxt < 0) or np.any(nxt > np.asarray(shape) - 1): break
        point = nxt; path.append(point.copy())
        if len(path) > 2 and np.linalg.norm(path[-1] - path[-2]) < 1e-8: break
    return np.asarray(path)


def figure_06_heat_flow_paths():
    materials = PankratzMaterials(1.0)
    fig = plt.figure(figsize=(12, 5), constrained_layout=True)
    rng = np.random.default_rng(531)
    for col, (scale, edge) in enumerate(SCALES.items(), 1):
        temperature, ag = load_field("native", 10, scale)
        h = edge / temperature.shape[0]
        _, _, q, _, _ = flux_components(temperature, ag, h, materials)
        hist_path = NATIVE / scale / "history.csv"
        final = csv_rows(hist_path)[-1]
        # 边界热输入未知于RVE内部；从内部高温边界面附近按计算q场追迹。
        face_map = {}
        macro_rows = csv_rows(HERE / "results" / "native_boundary_mapping" / "native_boundary_faces.csv")
        for row in macro_rows:
            if row["scale"] == scale and row["field"] == "temperature_K" and abs(row["time_s"] - .001) < 1e-12:
                face_map[row["face"]] = row["value"]
        mean_t = float(np.mean(temperature)); hot_faces = [f for f,v in face_map.items() if v >= mean_t]
        ax = fig.add_subplot(1, 2, col, projection="3d")
        all_paths = []
        for face in hot_faces:
            axis = "xyz".index(face[0]); edge_idx = 0 if face.endswith("low") else 99
            for a in (15, 35, 50, 65, 85):
                for b in (20, 40, 60, 80):
                    start = [0.0, 0.0, 0.0]; start[axis] = edge_idx
                    others = [k for k in range(3) if k != axis]
                    start[others[0]] = a; start[others[1]] = b
                    path = trace_paths(q, start)
                    if len(path) > 8: all_paths.append(path)
        for path in all_paths[:40]:
            xyz = (path + .5) * h * 1e6
            ax.plot(xyz[:, 0], xyz[:, 1], xyz[:, 2], color="#f97316", alpha=.52, lw=.7)
        # 淡色点云标出Ti₃SiC₂骨架位置，线表示局部q=-k∇T方向。
        mask = (ag[::5, ::5, ::5] < .5)
        inds = np.argwhere(mask)
        if inds.size:
            inds = inds[::max(1, len(inds)//1600)]
            pts = (inds + .5) * (edge/20) * 1e6
            ax.scatter(*pts.T, s=1, c="#0f766e", alpha=.10)
        ax.set_xlim(0, edge*1e6); ax.set_ylim(0, edge*1e6); ax.set_zlim(0, edge*1e6)
        ax.set_xlabel("x (μm)"); ax.set_ylabel("y (μm)"); ax.set_zlabel("z (μm)")
        ax.set_box_aspect((1,1,1)); ax.set_title(f"{scale.replace('_',' ')}; t=1 ms; {len(all_paths)} paths")
    fig.suptitle("3D heat-flow direction paths from q=−k∇T; visual diagnostic, no fluid flow")
    fig.savefig(OUT / "fig06_three_dimensional_heat_flow_paths.png", dpi=180)
    plt.close(fig)


def figure_07_temperature_gradient():
    materials = PankratzMaterials(1.0)
    fig, axes = plt.subplots(1, 2, figsize=(12, 5), constrained_layout=True)
    ims = []
    for ax, (scale, edge) in zip(axes, SCALES.items()):
        temperature, _ = load_field("native", 10, scale)
        grad = np.gradient(temperature, edge/100, edge/100, edge/100, edge_order=1)
        mag = np.sqrt(sum(g*g for g in grad))
        im = ax.imshow(mag[:, :, 50].T, origin="lower", extent=(0,edge*1e6,0,edge*1e6), cmap="magma")
        ims.append(im); ax.set_xlabel("x (μm)"); ax.set_ylabel("y (μm)")
        ax.set_title(f"{scale.replace('_',' ')}; t=1 ms; z midplane")
    fig.colorbar(ims[-1], ax=axes, label="|∇T| (K/m)")
    fig.suptitle("Local temperature-gradient magnitude; native boundary map")
    fig.savefig(OUT / "fig07_local_temperature_gradient.png", dpi=180)
    plt.close(fig)


def figure_12_ag_local_temperature():
    """按二值相阈值显示Ag局部温度，避免把全域均温误作Ag温度场。"""
    fields = [load_field("native", 10, scale) for scale in SCALES]
    ag_temperatures = [np.where(ag[:, :, 50] >= 0.5, temperature[:, :, 50], np.nan)
                       for temperature, ag in fields]
    fig, axes = plt.subplots(1, 2, figsize=(12, 5), constrained_layout=True)
    images = []
    for ax, (scale, edge), masked in zip(axes, SCALES.items(), ag_temperatures):
        image = ax.imshow(masked.T, origin="lower", extent=(0, edge*1e6, 0, edge*1e6),
                          cmap="inferno", vmin=300, vmax=311, interpolation="nearest")
        images.append(image)
        ax.set_xlabel("x (μm)"); ax.set_ylabel("y (μm)")
        ax.set_title(f"{scale.replace('_',' ')}; Ag cells; z midplane; t=1 ms")
    fig.colorbar(images[-1], ax=axes, label="Ag local temperature (K)", shrink=.9)
    fig.suptitle("Ag-only local temperature under native macro boundary mapping; phase display threshold Ag ≥ 0.5")
    fig.savefig(OUT / "fig12_ag_local_temperature.png", dpi=180)
    plt.close(fig)


def figure_09_boundary_comparison():
    map_path = HERE / "results" / "native_boundary_mapping" / "native_boundary_mapping.json"
    mapping = json.loads(map_path.read_text(encoding="utf-8"))
    rows = csv_rows(HERE / "results" / "native_boundary_mapping" / "native_boundary_faces.csv")
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.7), constrained_layout=True)
    for scale, label in (("ultrafine_10um", "10 μm native"), ("micro_200um", "200 μm native")):
        subset = [r for r in rows if r["scale"] == scale and r["field"] == "temperature_K"]
        times = sorted({r["time_s"] for r in subset})
        means = [np.mean([r["value"] for r in subset if r["time_s"] == t]) for t in times]
        lows = [min(r["value"] for r in subset if r["time_s"] == t) for t in times]
        highs = [max(r["value"] for r in subset if r["time_s"] == t) for t in times]
        color = "#2563eb" if scale == "ultrafine_10um" else "#ea580c"
        axes[0].plot(np.asarray(times)*1e3, means, label=label, color=color)
        axes[0].fill_between(np.asarray(times)*1e3, lows, highs, color=color, alpha=.15)
    axes[0].set_xlabel("Physical time (ms)"); axes[0].set_ylabel("Mapped face temperature (K)")
    axes[0].set_title("Macro boundary histories; same macro center"); axes[0].legend()
    # RVE响应对照：包含Stage 7共同边界基线与Stage 8微米原生边界结果；超细原生历史单独显示。
    cases = (("ultrafine_10um", "native", NATIVE, "10 μm native", "#2563eb"),
             ("micro_200um", "matched", MATCHED, "200 μm matched", "#64748b"),
             ("micro_200um", "native", NATIVE, "200 μm native", "#ea580c"))
    for scale, mode, root, label, color in cases:
        rows_c = load_history(mode, 10 if mode == "native" else 5 if scale == "micro_200um" else 5,
                              scale, root=root) if root == NATIVE else load_history(mode, 5, scale, root=root)
        t = np.asarray([r["time_s"] for r in rows_c]) * 1e3
        axes[1].plot(t, [r["Tmax_K"] for r in rows_c], label=label, color=color, lw=1.8)
    axes[1].set_xlabel("Physical time (ms)"); axes[1].set_ylabel("Tmax (K)")
    axes[1].set_title("RVE peak response; boundary modes kept separate"); axes[1].legend(fontsize=8)
    fig.savefig(OUT / "fig09_matched_vs_native_boundary_scale_comparison.png", dpi=180)
    plt.close(fig)


def figure_10_time_convergence():
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6), constrained_layout=True)
    cases = (("10 μs", STAGE7 / "results" / "macro_local_refinement" / "matched_rve_pair", "#2563eb"),
             ("5 μs", MATCHED / "dt_5us_R0e+00", "#ea580c"),
             ("2.5 μs", MATCHED / "dt_2.5us_R0e+00", "#16a34a"),
             ("1 μs", MATCHED / "dt_1us_R0e+00", "#7c3aed"))
    for ax, scale in zip(axes, SCALES):
        for label, root, color in cases:
            if label == "1 μs" and scale != "micro_200um": continue
            path = root / scale / "history.csv"
            rows = csv_rows(path)
            t = np.asarray([r["time_s"] for r in rows]) * 1e3
            ax.plot(t, [r["Tmax_K"] - 300 for r in rows], label=label, color=color, lw=1.5)
        ax.set_xlabel("Physical time (ms)"); ax.set_ylabel("Tmax rise above 300 K")
        ax.set_title(scale.replace("_", " ")); ax.grid(alpha=.25); ax.legend(title="Δt")
    fig.suptitle("Full 1 ms time-step convergence; same six-face temperature history")
    fig.savefig(OUT / "fig10_full_history_timestep_convergence.png", dpi=180)
    plt.close(fig)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    figure_01_two_phase_geometry()
    figure_02_temperature_snapshots()
    figure_03_phase_temperatures()
    figure_04_percentile_temperatures()
    figure_05_3d_temperature_slices()
    figure_06_heat_flow_paths()
    figure_07_temperature_gradient()
    figure_12_ag_local_temperature()
    shutil.copy2(FIG, OUT / "fig08_interface_flux_and_resistance_sensitivity.png")
    figure_09_boundary_comparison()
    figure_10_time_convergence()
    shutil.copy2(HERE / "results" / "geometry_remap" / "geometry_remap_audit.png",
                 OUT / "fig11_150_to_100_geometry_remap.png")
    print(json.dumps({"status": "PAPER_FIGURES_WRITTEN", "count": len(list(OUT.glob("*.png"))),
                      "directory": str(OUT)}, ensure_ascii=False))


if __name__ == "__main__":
    main()
