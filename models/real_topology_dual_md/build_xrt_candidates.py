"""生成文献相分数约束的三维 QSGS 候选并对入选结构进行原子填充。"""
import itertools
import json
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.build import bulk, make_supercell
from ase.io import read, write

from build import CLEARANCE, SIZE, original, phase_distance, sample

OUT = Path(__file__).resolve().parent / "xrt_inspired_candidates"
GRID = (64, 64, 64)
GROUPS = {"micro": (0.588, (0.001, 0.0025)), "ultrafine": (0.530, (0.004, 0.008))}
OFFSETS = [(v, 0.18 / np.linalg.norm(v)) for v in
           itertools.product((-1, 0, 1), repeat=3) if any(v)]


def grow(fraction, seed_probability, seed):
    """生长陶瓷，Ag 取其补集。x/y 周期，z 保留自由表面。"""
    rng = np.random.default_rng(seed)
    phase = rng.random(GRID) < seed_probability
    target = round(phase.size * fraction)
    count = int(phase.sum())
    while count < target:
        frontier = np.zeros(GRID, dtype=bool)
        for offset, probability in OFFSETS:
            frontier |= original.shifted(phase, offset) & (rng.random(GRID) < probability)
        available = np.flatnonzero(frontier & ~phase)
        if not len(available):
            raise RuntimeError("当前候选停止生长")
        chosen = rng.choice(available, size=min(target-count, len(available)), replace=False)
        phase.flat[chosen] = True
        count += len(chosen)
    return original.clean_mask(phase)[0]


def measure(mask):
    """按统一体素口径比较贯通、局部距离与界面。"""
    field = phase_distance(mask)
    phases = {}
    for name, region in (("ceramic", mask), ("Ag", ~mask)):
        labels, counts = original.periodic_labels(region)
        largest = labels == counts.argmax()
        spans = [bool(np.take(largest, 0, axis).any() and
                      np.take(largest, -1, axis).any()) for axis in range(3)]
        phases[name] = {
            "largest_fraction": float(largest.sum()/region.sum()),
            "spans_xyz": spans,
            "distance_to_other_phase_A_p10_p50_p90": np.percentile(
                np.abs(field[region]), [10, 50, 90]).tolist(),
        }
    faces = sum(np.count_nonzero(mask != np.roll(mask, 1, axis=axis)) for axis in (0, 1))
    faces += np.count_nonzero(mask[:, :, 1:] != mask[:, :, :-1])
    return phases, faces * (200/GRID[0])**2 / 200**3


def atomize(mask, destination):
    """用仓库晶体填充既定相场，检查间隙、化学计量及最大连通体。"""
    original.SIZE, original.GRID = SIZE, GRID
    field = phase_distance(mask)
    parent = read(original.SOURCE)
    ceramic = make_supercell(parent, [[1, 0, 0], [1, 2, 0], [0, 0, 1]]).repeat((65, 38, 12))
    silver = bulk("Ag", "fcc", a=4.09, cubic=True).repeat((49, 49, 49))
    for crystal in (ceramic, silver):
        lengths = crystal.cell.lengths()
        lengths[:2] = SIZE[:2]
        crystal.set_cell(lengths, scale_atoms=True)
        crystal.positions[:, :2] %= SIZE[:2]
    sites = (ceramic.positions[:, 2] < SIZE[2]) & (sample(field, ceramic.positions) >= 0)
    p = ceramic.positions[sites]
    species = np.asarray(ceramic.get_chemical_symbols())[sites]
    before_ceramic = len(p)
    for _ in range(8):
        keep, _ = original.component_filter(p)
        p, species, units, trimmed = original.stoichiometry(p[keep], species[keep], mask)
        if keep.all() and not trimmed:
            break
    else:
        raise RuntimeError("骨架连通性与化学计量没有同时收敛")
    ag = silver.positions[silver.positions[:, 2] < SIZE[2]]
    ag = ag[sample(field, ag) < 0]
    before_ag = len(ag)
    ag = ag[original.tree(p).query(ag, workers=3)[0] >= CLEARANCE]
    after_clearance = len(ag)
    keep, _ = original.component_filter(ag, cutoff=3.15)
    ag = ag[keep]
    # 检查最终选择，而非只检查裁剪前的最大组分。
    _, ceramic_connectivity = original.component_filter(p)
    _, ag_connectivity = original.component_filter(ag, cutoff=3.15)
    crystal = Atoms(species.tolist() + ["Ag"] * len(ag),
                    positions=np.vstack((p, ag)), cell=[200., 200., 300.],
                    pbc=[True, True, False])
    write(destination / "atoms.data", crystal, format="lammps-data",
          specorder=["Ti", "Si", "C", "Ag"], masses=True)
    volume = units*parent.get_volume()/(len(parent)/6)
    ag_volume = len(ag)*4.09**3/4
    return {
        "box_A": [200, 200, 300], "Ag_atoms": len(ag), "ceramic_atoms": len(p),
        "Ti_Si_C": [units*3, units, units*2],
        "Ag_to_ceramic_mass_ratio": len(ag)*original.MASS["Ag"]/(units*original.FORMULA_MASS),
        "ceramic_fraction_of_occupied_volume_estimate": volume/(volume+ag_volume),
        "unoccupied_volume_estimate": 1-(volume+ag_volume)/200**3,
        "Ag_removed_for_clearance": before_ag-after_clearance,
        "Ag_removed_for_connectivity": after_clearance-len(ag),
        "ceramic_atoms_removed": before_ceramic-len(p),
        "atom_connectivity": {"Ag": ag_connectivity, "ceramic": ceramic_connectivity},
        "minimum_Ag_ceramic_distance_A": float(original.tree(p).query(ag, workers=3)[0].min()),
    }


def main():
    OUT.mkdir(exist_ok=True)
    catalogue = []
    for group, (target, probabilities) in GROUPS.items():
        accepted = []
        for probability in probabilities:
            for seed in (1105, 20261024, 20261202):
                # 补偿清理孤岛带来的相分数偏移，以清理后的几何作为验收口径。
                growth_fraction = target
                for _ in range(5):
                    mask = grow(growth_fraction, probability, seed)
                    error = float(mask.mean())-target
                    if abs(error) <= .001:
                        break
                    growth_fraction -= error
                phase, interface = measure(mask)
                fraction = float(mask.mean())
                passes = abs(fraction-target) <= .005 and all(
                    all(p["spans_xyz"]) and p["largest_fraction"] >= .999 for p in phase.values())
                name = f"{group}_p{probability:g}_seed{seed}"
                np.savez_compressed(OUT / f"{name}.npz", skeleton=mask, size_A=SIZE)
                result = dict(name=name, group=group, target=target, actual=fraction,
                              seed=seed, core_probability=probability, growth_fraction=growth_fraction, phases=phase,
                              interface_area_density_A_inv=interface, passes=passes)
                catalogue.append(result)
                if passes:
                    accepted.append(result)
        if not accepted:
            raise RuntimeError(f"{group} 没有通过体素门槛的候选")
        # 选组内界面面积密度接近中位数者，避免凭外观挑选极端样品。
        midpoint = np.median([r["interface_area_density_A_inv"] for r in accepted])
        selected = min(accepted, key=lambda r: abs(r["interface_area_density_A_inv"]-midpoint))
        selected["selected"] = True
        print(group, selected["name"], flush=True)
    (OUT / "catalogue.json").write_text(json.dumps(catalogue, indent=2) + "\n")
    for item in catalogue:
        if not item.get("selected"):
            continue
        folder = OUT / item["group"]
        folder.mkdir(exist_ok=True)
        with np.load(OUT / f"{item['name']}.npz") as data:
            report = atomize(data["skeleton"], folder)
        (folder / "geometry_report.json").write_text(
            json.dumps({"candidate": item, "atomic_model": report}, indent=2) + "\n")
        print(folder, report, flush=True)


if __name__ == "__main__":
    main()
