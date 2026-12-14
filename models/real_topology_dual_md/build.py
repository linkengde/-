"""用两个独立的 QSGS 源场生成固定盒尺寸的双相原子候选。"""
import argparse
import hashlib
import json
import shutil
import sys
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.build import bulk, make_supercell
from ase.io import read, write
from scipy.ndimage import distance_transform_edt, gaussian_filter, map_coordinates

ROOT = Path(__file__).resolve().parent
BASE = ROOT.parent / "ag_ti3sic2_qsgs_1to1_finer"
sys.path.insert(0, str(BASE))
import build_model as original

SIZE = np.array([200., 200., 200.])
CLEARANCE = 2.25
MICRO_COMMIT = "8097e9efe1ed497bbfd34b072bd6ddcca6946f78"


def phase_distance(mask):
    """周期平铺 xy，在非周期 z 方向维持自由表面。"""
    nx, ny, _ = mask.shape
    tiled = np.tile(mask, (3, 3, 1))
    center = np.s_[nx:2*nx, ny:2*ny, :]
    spacing = SIZE / mask.shape
    inside = distance_transform_edt(tiled, sampling=spacing)[center].copy()
    outside = distance_transform_edt(~tiled, sampling=spacing)[center].copy()
    return inside - outside


def sample(field, points):
    """插值有符号距离，避免直接放大粗网格的阶梯边界。"""
    padded = np.pad(field, ((1, 1), (1, 1), (0, 0)), mode="wrap")
    coordinates = points / SIZE * field.shape - .5
    coordinates[:, :2] += 1
    return map_coordinates(padded, coordinates.T, order=1, mode="nearest")


def audit_phase(mask, field):
    """测量实际体素场，并生成精确体素分数的名义致密参考。"""
    target_count = round(.6968 * field.size)
    flattened = field.ravel()
    threshold = np.partition(flattened, field.size - target_count)[field.size - target_count]
    nominal = flattened > threshold
    tied = np.flatnonzero(flattened == threshold)
    secondary = gaussian_filter(field, .85, mode=("wrap", "wrap", "nearest")).ravel()
    nominal[tied[np.argsort(-secondary[tied], kind="stable")[:target_count - nominal.sum()]]] = True
    nominal = nominal.reshape(mask.shape)
    actual_depth = phase_distance(mask)
    stats = {}
    for phase, phase_mask in (("Ti3SiC2", mask), ("Ag", ~mask)):
        labels, counts = original.periodic_labels(phase_mask)
        largest = labels == counts.argmax()
        stats[phase] = {
            "components": int(np.count_nonzero(counts)),
            "largest_fraction": float(largest.sum() / phase_mask.sum()),
            "touches_both_faces_xyz": [
                bool(np.take(largest, 0, axis).any() and np.take(largest, -1, axis).any())
                for axis in range(3)
            ],
            "xy_periodic_seam_faces": [
                int(np.count_nonzero(np.take(largest, 0, axis) & np.take(largest, -1, axis)))
                for axis in (0, 1)
            ],
            "surface_fraction": float(phase_mask[:, :, -1].mean()),
            "median_edt_A": float(np.median(np.abs(actual_depth[phase_mask]))),
        }
    return nominal, stats


def build(name, source):
    with source.open("rb") as stream:
        source_sha256 = hashlib.file_digest(stream, "sha256").hexdigest()
    out = ROOT / name
    packaged_source = out / "source_qsgs.npz"
    if source.resolve() != packaged_source.resolve():
        shutil.copy2(source, packaged_source)
    with np.load(source, allow_pickle=False) as source_data:
        field = phase_distance(source_data["skeleton"])
    original.SIZE = SIZE
    original.GRID = field.shape
    ceramic = make_supercell(read(original.SOURCE), [[1, 0, 0], [1, 2, 0], [0, 0, 1]])
    ceramic = ceramic.repeat((65, 38, 12))
    silver = bulk("Ag", "fcc", a=4.09, cubic=True).repeat((49, 49, 49))
    for crystal in (ceramic, silver):
        lengths = crystal.cell.lengths()
        lengths[:2] = SIZE[:2]
        crystal.set_cell(lengths, scale_atoms=True)
        crystal.positions[:, :2] %= SIZE[:2]
    ceramic = ceramic[ceramic.positions[:, 2] < SIZE[2]]
    silver = silver[silver.positions[:, 2] < SIZE[2]]
    cp, ap = ceramic.positions, silver.positions
    symbols = np.array(ceramic.get_chemical_symbols())
    cs, ags = sample(field, cp), sample(field, ap)
    low, high = np.quantile(field, [.27, .64])
    selected = None
    # 用统一界面偏移补偿排斥间隙，并保留实测偏差。
    for _ in range(11):
        cut = (low + high) / 2
        mask = field >= cut
        sites = cs >= cut
        p, sy, units, _ = original.stoichiometry(cp[sites], symbols[sites], mask)
        ag = ap[ags < cut]
        d = original.tree(p).query(ag, workers=3)[0]
        ag = ag[d >= CLEARANCE]
        desired = round(units * original.FORMULA_MASS / original.MASS["Ag"])
        if len(ag) >= 1.035 * desired:
            high = cut
            selected = p, sy, ag, mask
        else:
            low = cut
    if selected is None:
        raise RuntimeError("原子质量配比未找到可行的界面偏移")
    p, sy, ag, mask = selected
    for _ in range(8):
        keep, _ = original.component_filter(p)
        p, sy, units, trimmed = original.stoichiometry(p[keep], sy[keep], mask)
        if keep.all() and not trimmed:
            break
    else:
        raise RuntimeError("骨架连通性与化学计量未同时收敛")
    _, skeleton_conn = original.component_filter(p)
    keep, _ = original.component_filter(ag, cutoff=3.15)
    ag = ag[keep]
    distances = original.tree(p).query(ag, workers=3)[0]
    desired = round(units * original.FORMULA_MASS / original.MASS["Ag"])
    if len(ag) < desired:
        raise RuntimeError(f"连通 Ag 位点不足 {len(ag)} < {desired}")
    order = np.argsort(-distances, kind="stable")
    # 沿已有连通部分逐轮补足 Ag，避免裁剪后遗留孤立岛。
    chosen = ag[order[:desired]]
    keep, _ = original.component_filter(chosen, cutoff=3.15)
    occupied = np.zeros(len(ag), dtype=bool)
    occupied[order[:desired][keep]] = True
    while occupied.sum() < desired:
        free = order[~occupied[order]]
        nearest = original.tree(ag[occupied]).query(ag[free], workers=3)[0]
        frontier = free[nearest <= 3.15]
        if not len(frontier):
            raise RuntimeError("没有可用的连通 Ag 补充位点")
        occupied[frontier[:desired-int(occupied.sum())]] = True
    ag = ag[occupied]
    _, ag_conn = original.component_filter(ag, cutoff=3.15)
    if ag_conn["components"] != 1:
        raise RuntimeError(f"Ag 裁剪后通道断开 {ag_conn}")
    atoms = Atoms(sy.tolist() + ["Ag"] * len(ag), positions=np.vstack((p, ag)),
                  cell=[200., 200., 300.], pbc=[True, True, False])
    write(out / "atoms.data", atoms, format="lammps-data",
          specorder=["Ti", "Si", "C", "Ag"], masses=True)
    # 两相独立测量完整三维连通性、表面暴露和比界面面积。
    nominal, phase_stats = audit_phase(mask, field)
    spacing = SIZE / mask.shape
    faces = [np.count_nonzero(mask != np.roll(mask, 1, axis=i)) for i in (0, 1)]
    faces.append(np.count_nonzero(mask[:, :, 1:] != mask[:, :, :-1]))
    interface = float(np.dot(faces, np.prod(spacing) / spacing))
    ag_volume = len(ag) * 4.09**3 / 4
    sk_volume = units * ceramic.cell.volume / (len(ceramic) / 6) * (SIZE[2] / ceramic.cell.lengths()[2])
    occupied_volume = ag_volume + sk_volume
    report = dict(
        box_A=[200., 200., 300.], material_z_A=[0., 200.],
        source="source_qsgs.npz", source_archive=(
            "models/ag_ti3sic2_qsgs_1to1_finer/qsgs_morphology.npz"
            if name == "nano_model" else
            "models/ag_ti3sic2_qsgs_ultrafine_micro_fvm/micro_10um/fvm_inputs/qsgs_seed_1105_native.npz"
        ), source_sha256=source_sha256,
        micro_commit=MICRO_COMMIT if name.startswith("micro") else None,
        original_skeleton_fraction=float((field > 0).mean()),
        nominal_dense_skeleton_fraction=float(nominal.mean()),
        adjusted_skeleton_fraction=float(mask.mean()), interface_area_per_volume_A_inv=interface / np.prod(SIZE),
        ag_atoms=len(ag), skeleton_atoms=len(p), mass_ratio=len(ag)*original.MASS["Ag"]/(units*original.FORMULA_MASS),
        Ti_atoms=int(np.count_nonzero(sy == "Ti")),
        Si_atoms=int(np.count_nonzero(sy == "Si")),
        C_atoms=int(np.count_nonzero(sy == "C")),
        Ti3SiC2_formula_units=int(units),
        Ag_fcc_lattice_parameter_A=4.09,
        nominal_Ag_volume_fraction=.3032, nominal_Ti3SiC2_volume_fraction=.6968,
        estimated_Ag_atomic_cell_volume_fraction=float(ag_volume / np.prod(SIZE)),
        estimated_Ti3SiC2_formula_cell_volume_fraction=float(sk_volume / np.prod(SIZE)),
        estimated_unoccupied_fraction=float(1 - occupied_volume / np.prod(SIZE)),
        occupied_phase_fractions_normalized={
            "Ag": float(ag_volume / occupied_volume),
            "Ti3SiC2": float(sk_volume / occupied_volume),
        },
        nearest_A={"Ag_Ag": float(original.tree(ag).query(ag, k=2, workers=3)[0][:,1].min()),
                   "Ag_skeleton": float(original.tree(p).query(ag, workers=3)[0].min()),
                   "skeleton_skeleton": float(original.tree(p).query(p, k=2, workers=3)[0][:,1].min())},
        atom_connectivity={"Ag": ag_conn, "Ti3SiC2": skeleton_conn}, voxel_connectivity=phase_stats)
    (out / "geometry_report.json").write_text(json.dumps(report, indent=2) + "\n")
    np.savez_compressed(out / "phase_field.npz", skeleton=mask, nominal_dense_skeleton=nominal)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", choices=["nano_model", "micro_topology_model"])
    parser.add_argument("--micro-source", type=Path)
    args = parser.parse_args()
    if args.model == "micro_topology_model":
        source = args.micro_source or ROOT / "micro_topology_model/source_qsgs.npz"
        if not source.exists():
            parser.error("微米模型需要 --micro-source 或预先保存的 source_qsgs.npz")
    else:
        source = BASE / "qsgs_morphology.npz"
    build(args.model, source)
