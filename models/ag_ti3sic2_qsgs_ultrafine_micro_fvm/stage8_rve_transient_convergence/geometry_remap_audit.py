#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""对150³→100³保守几何重映射进行连通、界面和局部厚度审查。"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy import ndimage

PROJECT = Path(__file__).resolve().parents[1]
STAGE7 = PROJECT / "stage7_macro_grid_rve"
OUT = Path(__file__).resolve().parent / "results" / "geometry_remap"
GEOMETRIES = {
    "ultrafine_10um": PROJECT / "ultrafine_500nm" / "fvm_inputs" / "qsgs_seed_1105_fvm.npz",
    "micro_200um": PROJECT / "micro_10um" / "fvm_inputs" / "qsgs_seed_1105_fvm.npz",
}


def remap_conservative(field: np.ndarray, target_n: int) -> np.ndarray:
    """逐轴重叠体积平均，保守保持各相体积分数。"""
    from scipy.sparse import csr_matrix
    value = np.asarray(field, dtype=np.float64).copy()
    for axis, source_n in enumerate(value.shape):
        rows, cols, data = [], [], []
        for j in range(target_n):
            lo, hi = j / target_n, (j + 1) / target_n
            for i in range(max(0, int(np.floor(lo * source_n))),
                           min(source_n - 1, int(np.ceil(hi * source_n) - 1)) + 1):
                overlap = max(0.0, min(hi, (i + 1) / source_n) - max(lo, i / source_n))
                if overlap:
                    rows.append(j); cols.append(i); data.append(overlap * target_n)
        matrix = csr_matrix((data, (rows, cols)), shape=(target_n, source_n))
        moved = np.moveaxis(value, axis, 0)
        value = np.moveaxis(np.asarray(matrix @ moved.reshape(source_n, -1)).reshape(
            (target_n,) + moved.shape[1:]), 0, axis)
    return np.ascontiguousarray(np.clip(value, 0.0, 1.0))


def topology(binary: np.ndarray) -> dict:
    """6邻接连通分量、各轴贯通性及最大分量比例。"""
    structure = ndimage.generate_binary_structure(3, 1)
    labels, count = ndimage.label(binary, structure=structure)
    counts = np.bincount(labels.ravel())[1:] if count else np.zeros(0, dtype=np.int64)
    spans = {}
    for axis, name in enumerate("xyz"):
        low = np.take(labels, 0, axis=axis).ravel()
        high = np.take(labels, -1, axis=axis).ravel()
        low_ids = set(np.unique(low[low > 0]).tolist())
        high_ids = set(np.unique(high[high > 0]).tolist())
        spans[name] = bool(low_ids.intersection(high_ids))
    voxels = int(np.count_nonzero(binary))
    return {"binary_voxel_fraction": float(np.mean(binary)),
            "component_count_6_neighbor": int(count),
            "largest_component_fraction_of_phase": float(np.max(counts, initial=0) / max(voxels, 1)),
            "spans_xyz": spans}


def local_ball_peaks(binary: np.ndarray, spacing_m: float) -> dict:
    """用距离变换局部峰估计局部内接球直径；不把它称作连接颈宽。"""
    distance = ndimage.distance_transform_edt(binary, sampling=spacing_m)
    peaks = binary & (distance > 0) & (distance == ndimage.maximum_filter(distance, size=3, mode="constant"))
    peak_labels, count = ndimage.label(peaks, structure=ndimage.generate_binary_structure(3, 3))
    values = ndimage.maximum(distance, labels=peak_labels, index=np.arange(1, count + 1)) if count else np.zeros(0)
    diameters_um = 2.0 * np.asarray(values, dtype=float) * 1e6
    if diameters_um.size == 0:
        return {"local_inscribed_ball_peak_count": 0}
    return {"local_inscribed_ball_peak_count": int(diameters_um.size),
            "local_inscribed_ball_peak_diameter_P10_um": float(np.percentile(diameters_um, 10)),
            "local_inscribed_ball_peak_diameter_P50_um": float(np.percentile(diameters_um, 50)),
            "local_inscribed_ball_peak_diameter_P90_um": float(np.percentile(diameters_um, 90)),
            "local_inscribed_ball_peak_diameter_samples_um": diameters_um}


def phase_geometry(ag: np.ndarray, edge_m: float) -> tuple[dict, dict]:
    """用二值0.5界面作拓扑统计，同时保留分数体积分数与混合单元比例。"""
    n = ag.shape[0]
    h = edge_m / n
    labels = ag >= 0.5
    face_count = sum(int(np.count_nonzero(np.take(labels, range(n - 1), axis=ax)
                                   != np.take(labels, range(1, n), axis=ax))) for ax in range(3))
    interface_area = face_count * h * h
    volume = edge_m ** 3
    shared = {"Ag_volume_fraction": float(np.mean(ag)),
              "Ti3SiC2_volume_fraction": float(1.0 - np.mean(ag)),
              "mixed_cell_fraction_0p05_to_0p95": float(np.mean((ag > 0.05) & (ag < 0.95))),
              "binary_interface_face_count": face_count,
              "binary_interface_area_m2": interface_area,
              "binary_interface_area_density_m_inverse": interface_area / volume,
              "grid_spacing_m": h,
              "neck_width_distribution": "NOT_ESTIMATED: minimum local inscribed-sphere diameter is not a connection-neck width; validated medial-axis throat extraction is not available in this workflow"}
    result = {"shared": shared, "Ag": topology(labels), "Ti3SiC2": topology(~labels)}
    for phase_name, mask in (("Ag", labels), ("Ti3SiC2", ~labels)):
        peaks = local_ball_peaks(mask, h)
        samples = peaks.pop("local_inscribed_ball_peak_diameter_samples_um", np.zeros(0))
        result[phase_name].update(peaks)
        result[phase_name]["local_inscribed_ball_diameter_samples_um"] = samples.tolist()
    return result, labels


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    summaries, plot_data = {}, {}
    csv_rows = []
    for scale, path in GEOMETRIES.items():
        with np.load(path, allow_pickle=False) as data:
            source = np.asarray(data["ag_fraction"], dtype=float)
            edge = float(np.asarray(data["size_m"], dtype=float)[0])
            seed = int(np.asarray(data["seed"]).item())
        mapped = remap_conservative(source, 100)
        scale_summary = {"source_grid": [150] * 3, "target_grid": [100] * 3,
                         "seed": seed, "physical_edge_m": edge,
                         "source": phase_geometry(source, edge)[0],
                         "conservative_100": phase_geometry(mapped, edge)[0],
                         "remap_volume_fraction_absolute_error": abs(float(np.mean(source) - np.mean(mapped)))}
        for grid_name in ("source", "conservative_100"):
            s = scale_summary[grid_name]
            for phase in ("Ag", "Ti3SiC2"):
                for key, value in s[phase].items():
                    if key != "local_inscribed_ball_diameter_samples_um":
                        csv_rows.append({"scale": scale, "grid": grid_name, "phase": phase,
                                         "metric": key, "value": json.dumps(value, ensure_ascii=False)})
            for key, value in s["shared"].items():
                csv_rows.append({"scale": scale, "grid": grid_name, "phase": "shared",
                                 "metric": key, "value": json.dumps(value, ensure_ascii=False)})
        summaries[scale] = scale_summary
        plot_data[scale] = (source, mapped)

    audit = {"stage": 8, "status": "AUDITED_WITH_LIMITATIONS",
             "threshold_definition": "binary Ag if conservative cell Ag fraction >= 0.5; Ti3SiC2 otherwise",
             "connectivity": "6-neighbor voxel connectivity; percolation is a voxel-scale geometric diagnostic",
             "interface_area": "axis-aligned unlike binary-neighbor faces; stair-step voxel surface estimate",
             "local_thickness": "distance-transform local maxima approximate inscribed-ball diameters; these do not measure throat width",
             "cases": summaries}
    (OUT / "geometry_remap_audit.json").write_text(json.dumps(audit, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    with (OUT / "geometry_remap_metrics.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=("scale", "grid", "phase", "metric", "value"), lineterminator="\n")
        writer.writeheader(); writer.writerows(csv_rows)

    fig, axes = plt.subplots(2, 3, figsize=(14, 8), constrained_layout=True)
    for row, (scale, (source, mapped)) in enumerate(plot_data.items()):
        for col, (field, label) in enumerate(((source, "150³ source"), (mapped, "100³ remap"))):
            axes[row, col].imshow(field[:, :, field.shape[2] // 2].T, origin="lower", vmin=0, vmax=1, cmap="viridis")
            axes[row, col].set_title(f"{scale}: {label}; z midplane")
            axes[row, col].set_xlabel("x cell index"); axes[row, col].set_ylabel("y cell index")
        p50_src = summaries[scale]["source"]["Ti3SiC2"].get("local_inscribed_ball_peak_diameter_P50_um", np.nan)
        p50_dst = summaries[scale]["conservative_100"]["Ti3SiC2"].get("local_inscribed_ball_peak_diameter_P50_um", np.nan)
        axes[row, 2].bar(["150³", "100³"], [p50_src, p50_dst], color=["#2563eb", "#f97316"])
        axes[row, 2].set_title("Ti₃SiC₂ local-ball peak P50")
        axes[row, 2].set_ylabel("estimated diameter (μm)")
    fig.suptitle("Conservative geometry remap audit — 0.5 phase threshold; throat width not inferred")
    fig.savefig(OUT / "geometry_remap_audit.png", dpi=180)
    plt.close(fig)
    print(json.dumps({"status": audit["status"], "output": str(OUT),
                      "scales": list(summaries)}, ensure_ascii=False))


if __name__ == "__main__":
    main()
