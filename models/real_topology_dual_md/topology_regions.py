"""提取骨架中心线分叉节点，并给原子建立互斥的拓扑区域标签。"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
from matplotlib import font_manager
import matplotlib.pyplot as plt
import numpy as np
from ase.io import read, write
from scipy.ndimage import convolve, distance_transform_edt, label
from scipy.spatial import cKDTree
from skimage.morphology import skeletonize


ROOT = Path(__file__).resolve().parent
BOX_XY_A = 200.0
JUNCTION_RADIUS_A = 5.0
TRANSITION_END_A = 15.0
REGION_NAMES = {
    0: "未分类",
    1: "分叉节点",
    2: "过渡区",
    3: "普通通道",
}
CJK_FONT = "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc"
font_manager.fontManager.addfont(CJK_FONT)
plt.rcParams["font.family"] = font_manager.FontProperties(fname=CJK_FONT).get_name()


def periodic_xy_skeleton(mask: np.ndarray) -> np.ndarray:
    """复制横向周期边界后做 Lee 三维细化，再裁出中央代表单元。"""
    tiled = np.tile(mask, (3, 3, 1))
    thinned = skeletonize(tiled, method="lee")
    nx, ny, _ = mask.shape
    return thinned[nx : 2 * nx, ny : 2 * ny, :]


def six_neighbor_degree(skeleton: np.ndarray) -> np.ndarray:
    """计算六面邻居度数，抑制数字骨架对角接触造成的伪分叉。"""
    padded_xy = np.pad(skeleton, ((1, 1), (1, 1), (0, 0)), mode="wrap")
    padded = np.pad(padded_xy, ((0, 0), (0, 0), (1, 1)), mode="constant")
    degree = np.zeros(skeleton.shape, dtype=np.uint8)
    for dx, dy, dz in (
        (1, 0, 0), (-1, 0, 0), (0, 1, 0),
        (0, -1, 0), (0, 0, 1), (0, 0, -1),
    ):
        source = tuple(
            slice(1 + offset, 1 + offset + skeleton.shape[axis])
            for axis, offset in enumerate((dx, dy, dz))
        )
        degree += padded[source]
    return degree


def periodic_distance_to_seed(seed: np.ndarray, spacing: np.ndarray) -> np.ndarray:
    """计算到分叉中心线的欧氏距离，并正确跨越 x/y 周期接缝。"""
    tiled = np.tile(seed, (3, 3, 1))
    distance = distance_transform_edt(~tiled, sampling=spacing)
    nx, ny, _ = seed.shape
    return distance[nx : 2 * nx, ny : 2 * ny, :]


def junction_components(seed: np.ndarray) -> tuple[np.ndarray, int]:
    """合并接触周期接缝的分叉像素，返回互相连接的节点编号。"""
    tiled = np.tile(seed, (3, 3, 1))
    labels, _ = label(tiled, structure=np.ones((3, 3, 3), dtype=bool))
    nx, ny, _ = seed.shape
    center = labels[nx : 2 * nx, ny : 2 * ny, :]
    ids = np.unique(center[center > 0])
    remapped = np.zeros(center.shape, dtype=np.int32)
    for index, old_id in enumerate(ids, start=1):
        remapped[center == old_id] = index
    return remapped, len(ids)


def centerline_atom_regions(
    atoms_path: Path,
    skeleton: np.ndarray,
    junction_seed: np.ndarray,
    distance_to_junction: np.ndarray,
    spacing: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, dict[str, int]]:
    """按到带标签中心线的最近距离互斥分类原子与体素。"""
    centerline = np.argwhere(skeleton)
    voxel_region = np.zeros(skeleton.shape, dtype=np.uint8)
    voxel_region[skeleton & (distance_to_junction <= JUNCTION_RADIUS_A)] = 1
    voxel_region[
        skeleton
        & (distance_to_junction > JUNCTION_RADIUS_A)
        & (distance_to_junction <= TRANSITION_END_A)
    ] = 2
    voxel_region[skeleton & (distance_to_junction > TRANSITION_END_A)] = 3
    centerline_regions = voxel_region[tuple(centerline.T)]

    centerline_xyz = (centerline + 0.5) * spacing
    shifts = np.array(
        [(dx, dy, 0.0) for dx in (-BOX_XY_A, 0.0, BOX_XY_A)
         for dy in (-BOX_XY_A, 0.0, BOX_XY_A)]
    )
    periodic_xyz = np.concatenate(
        [centerline_xyz + shift for shift in shifts], axis=0
    )
    periodic_regions = np.tile(centerline_regions, len(shifts))
    tree = cKDTree(periodic_xyz)

    atoms = read(
        atoms_path,
        format="lammps-data",
        atom_style="atomic",
        Z_of_type={1: 22, 2: 14, 3: 6, 4: 47},
    )
    atoms.set_pbc((True, True, False))
    atoms.new_array("atom_id", np.asarray(atoms.arrays["id"], dtype=np.int32))
    positions = np.asarray(atoms.positions)
    distances, nearest = tree.query(positions, workers=2)
    atom_regions = periodic_regions[nearest].astype(np.int32)
    atoms.new_array("topology_region", atom_regions)
    atoms.new_array("centerline_distance_A", distances.astype(np.float32))
    phase = np.isin(np.asarray(atoms.numbers), [22, 14, 6]).astype(np.int32)
    atoms.new_array("material_phase", phase)
    output = atoms_path.parent / "atoms_topology.extxyz"
    write(output, atoms, format="extxyz", columns=[
        "atom_id", "symbols", "positions", "material_phase", "topology_region",
        "centerline_distance_A",
    ])
    # 分块投影到几何栅格，便于复查三类区域互斥且覆盖全域。
    region_grid = np.zeros(skeleton.shape, dtype=np.uint8)
    total = int(region_grid.size)
    flat_regions = region_grid.ravel()
    for start in range(0, total, 100_000):
        stop = min(start + 100_000, total)
        flat = np.arange(start, stop, dtype=np.int64)
        ix, iy, iz = np.unravel_index(flat, skeleton.shape)
        points = np.column_stack((
            (ix + 0.5) * spacing[0],
            (iy + 0.5) * spacing[1],
            (iz + 0.5) * spacing[2],
        ))
        _, nearest = tree.query(points, workers=2)
        flat_regions[start:stop] = periodic_regions[nearest]
    voxel_counts = {
        REGION_NAMES[code]: int(np.count_nonzero(region_grid == code))
        for code in (1, 2, 3)
    }
    return atom_regions, centerline, centerline_regions, region_grid, voxel_counts


def render_regions(
    output: Path,
    mask: np.ndarray,
    skeleton: np.ndarray,
    branchpoints: np.ndarray,
    centerline_class: np.ndarray,
) -> None:
    """输出三维骨架网络及三个正交中心切面的区域图。"""
    output.parent.mkdir(parents=True, exist_ok=True)
    fig = plt.figure(figsize=(17, 11), constrained_layout=True)
    layout = fig.add_gridspec(3, 2, width_ratios=(1.35, 1.0))
    network = fig.add_subplot(layout[:, 0], projection="3d")
    colors = {1: "#e45b43", 2: "#e8bd50", 3: "#3691a8"}
    points = np.argwhere(skeleton)
    point_regions = centerline_class[tuple(points.T)]
    network.scatter(
        points[:, 0], points[:, 1], points[:, 2],
        c=[colors[int(region)] for region in point_regions],
        s=2, alpha=0.72, linewidths=0,
    )
    nodes = np.argwhere(branchpoints)
    if len(nodes):
        network.scatter(
            nodes[:, 0], nodes[:, 1], nodes[:, 2],
            c="#d92727", s=7, alpha=0.85, linewidths=0,
        )
    network.set_title("3D ceramic centerline and branch nodes")
    network.set_xlabel("x voxel")
    network.set_ylabel("y voxel")
    network.set_zlabel("z voxel")

    views = (
        (mask[:, :, mask.shape[2] // 2].T, centerline_class[:, :, mask.shape[2] // 2].T,
         branchpoints[:, :, mask.shape[2] // 2].T, "XY midplane"),
        (mask[:, mask.shape[1] // 2, :].T, centerline_class[:, mask.shape[1] // 2, :].T,
         branchpoints[:, mask.shape[1] // 2, :].T, "XZ midplane"),
        (mask[mask.shape[0] // 2, :, :].T, centerline_class[mask.shape[0] // 2, :, :].T,
         branchpoints[mask.shape[0] // 2, :, :].T, "YZ midplane"),
    )
    for row, (phase_slice, region_slice, branch_slice, title) in enumerate(views):
        panel = fig.add_subplot(layout[row, 1])
        panel.imshow(phase_slice, origin="lower", cmap="Greys", alpha=0.35)
        overlay = np.zeros((*region_slice.shape, 4), dtype=float)
        palette = {
            1: (0.89, 0.36, 0.26, 0.9),
            2: (0.91, 0.74, 0.31, 0.9),
            3: (0.21, 0.57, 0.66, 0.9),
        }
        for region, color in palette.items():
            overlay[region_slice == region] = color
        panel.imshow(overlay, origin="lower")
        if branch_slice.any():
            panel.contour(branch_slice, levels=[0.5], colors=["#8b1111"], linewidths=0.6)
        panel.set_title(title)
        panel.set_xticks([])
        panel.set_yticks([])
    handles = [
        plt.Line2D([0], [0], marker="o", color="none", markerfacecolor=colors[1],
                   markersize=7, label="Junction"),
        plt.Line2D([0], [0], marker="o", color="none", markerfacecolor=colors[2],
                   markersize=7, label="Transition"),
        plt.Line2D([0], [0], marker="o", color="none", markerfacecolor=colors[3],
                   markersize=7, label="Ordinary channel"),
    ]
    network.legend(handles=handles, loc="upper left")
    fig.savefig(output, dpi=220)
    plt.close(fig)


def process(model_name: str) -> dict:
    """构建每个模型的中心线、拓扑原子标签、图像与审计统计。"""
    model = ROOT / model_name
    with np.load(model / "phase_field.npz", allow_pickle=False) as archive:
        ceramic = np.asarray(archive["skeleton"], dtype=bool)
    report = json.loads((model / "geometry_report.json").read_text())
    spacing = 200.0 / np.asarray(ceramic.shape, dtype=float)
    skeleton = periodic_xy_skeleton(ceramic)
    degree = six_neighbor_degree(skeleton)
    branchpoints = skeleton & (degree >= 3)
    if not branchpoints.any():
        raise RuntimeError(f"{model_name} 的中心线没有找到度数≥3的分叉像素")
    node_ids, node_count = junction_components(branchpoints)
    distance = periodic_distance_to_seed(branchpoints, spacing)
    centerline_class = np.zeros(skeleton.shape, dtype=np.uint8)
    centerline_class[skeleton & (distance <= JUNCTION_RADIUS_A)] = 1
    centerline_class[
        skeleton
        & (distance > JUNCTION_RADIUS_A)
        & (distance <= TRANSITION_END_A)
    ] = 2
    centerline_class[skeleton & (distance > TRANSITION_END_A)] = 3
    atom_regions, centerline, centerline_regions, region_grid, voxel_counts = centerline_atom_regions(
        model / "atoms.data", skeleton, branchpoints, distance, spacing
    )
    np.savez_compressed(
        model / "topology_regions.npz",
        ceramic_phase=ceramic,
        centerline=skeleton,
        branchpoints=branchpoints,
        branch_node_id=node_ids,
        distance_to_junction_A=distance.astype(np.float32),
        centerline_region=centerline_class,
        spatial_region=region_grid,
    )
    render_regions(
        model / "topology_network.png", ceramic, skeleton, branchpoints, centerline_class
    )
    region_counts = {
        REGION_NAMES[code]: int(np.count_nonzero(atom_regions == code))
        for code in (1, 2, 3)
    }
    total_skeleton_length_A = float(len(centerline) * np.mean(spacing))
    metrics = {
        "model": model_name,
        "source": report["source"],
        "grid_shape": list(ceramic.shape),
        "voxel_spacing_A": spacing.tolist(),
        "ceramic_voxel_fraction": float(ceramic.mean()),
        "ceramic_component_count": report["voxel_connectivity"]["Ti3SiC2"]["components"],
        "ceramic_main_component_fraction": report["voxel_connectivity"]["Ti3SiC2"]["largest_fraction"],
        "centerline_voxels": int(skeleton.sum()),
        "branchpoint_voxels_degree_ge_3": int(branchpoints.sum()),
        "branchpoint_candidate_components": int(node_count),
        "branchpoints_per_skeleton_voxel": float(branchpoints.sum() / skeleton.sum()),
        "spatial_region_voxel_counts": voxel_counts,
        "branchpoint_candidate_nodes_per_material_volume_A3": float(
            node_count / (200.0**3)
        ),
        "scale_normalized_interface_area": float(
            report["interface_area_per_volume_A_inv"] * 200.0
        ),
        "scale_normalized_median_thickness": float(
            2.0 * report["voxel_connectivity"]["Ti3SiC2"]["median_edt_A"] / 200.0
        ),
        "approximate_centerline_length_A": total_skeleton_length_A,
        "junction_transition_lengths_A": {
            "junction_radius": JUNCTION_RADIUS_A,
            "transition_end": TRANSITION_END_A,
        },
        "atomic_region_counts": region_counts,
        "atomic_region_total": int(len(atom_regions)),
        "region_labels_mutually_exclusive": True,
        "atom_file": "atoms_topology.extxyz",
        "region_file": "topology_regions.npz",
        "figure": "topology_network.png",
    }
    (model / "topology_report.json").write_text(
        json.dumps(metrics, indent=2, ensure_ascii=False) + "\n"
    )
    return metrics


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("models", nargs="*", default=["nano_model", "micro_topology_model"])
    parser.add_argument("--compare-only", action="store_true")
    args = parser.parse_args()
    if args.compare_only:
        results = [
            json.loads((ROOT / name / "topology_report.json").read_text())
            for name in ("nano_model", "micro_topology_model")
        ]
    else:
        results = [process(name) for name in args.models]
    if len(results) == 2:
        comparison = {
            "normalization": "Both models use the same 200 Å cubic material region; geometric metrics are dimensionless ratios to that box length.",
            "models": results,
            "topology_difference": {
                "scale_normalized_interface_area_delta": (
                    results[0]["scale_normalized_interface_area"]
                    - results[1]["scale_normalized_interface_area"]
                ),
                "scale_normalized_median_thickness_delta": (
                    results[1]["scale_normalized_median_thickness"]
                    - results[0]["scale_normalized_median_thickness"]
                ),
                "branchpoint_candidate_component_ratio_nano_over_micro": (
                    results[0]["branchpoint_candidate_components"]
                    / max(results[1]["branchpoint_candidate_components"], 1)
                ),
            },
        }
        destination = ROOT / "comparison" / "topology_comparison.json"
        destination.write_text(json.dumps(comparison, indent=2, ensure_ascii=False) + "\n")
        print(destination)


if __name__ == "__main__":
    main()
