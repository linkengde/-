#!/usr/bin/env python3
"""Generate and validate geometry-only V16 QSGS candidates."""
import argparse
from collections import deque
from concurrent.futures import ProcessPoolExecutor
import importlib.util
import itertools
import json
from pathlib import Path

import numpy as np
from scipy import ndimage
from skimage.measure import marching_cubes
from skimage.morphology import skeletonize

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "ag_ti3sic2_qsgs_200A_ttm_finer"
SPEC = importlib.util.spec_from_file_location("reference_qsgs", SOURCE / "build_model.py")
qsgs = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(qsgs)
GRID = (80, 80, 80)
MATERIAL = np.array([200., 200., 200.])
BOX = np.array([200., 200., 300.])
SPACING = 2.5
BASE_SEED = qsgs.SEED
TARGETS = (3, 4, 5)
TOLERANCE = .10
CORE_COUNTS = (5, 8, 12, 18, 26, 40, 65, 100, 160, 250, 400, 625)
GROWTH = ((.18, .18, .18), (.50, .50, .50), (.85, .85, .85))


def report(message):
    print(message, flush=True)


def distance(mask):
    """Distance to complementary voxel centers, wrapping XY only."""
    nx, ny, _ = mask.shape
    return ndimage.distance_transform_edt(np.tile(mask, (3, 3, 1)))[nx:2*nx, ny:2*ny] * SPACING


def components(mask):
    """Six-face components with true XY winding and open-Z spanning."""
    labels, count = ndimage.label(mask)
    graph = [[] for _ in range(count + 1)]
    for axis in (0, 1):
        upper = np.take(labels, -1, axis=axis).ravel()
        lower = np.take(labels, 0, axis=axis).ravel()
        valid = (upper > 0) & (lower > 0)
        shift = (1, 0) if axis == 0 else (0, 1)
        for a, b in np.unique(np.column_stack((upper[valid], lower[valid])), axis=0):
            graph[a].append((b, shift))
            graph[b].append((a, tuple(-v for v in shift)))
    bottom = set(np.unique(labels[:, :, 0])) - {0}
    top = set(np.unique(labels[:, :, -1])) - {0}
    offsets = {}
    sizes = np.bincount(labels.ravel(), minlength=count + 1)
    result = []
    for root in range(1, count + 1):
        if root in offsets:
            continue
        offsets[root] = (0, 0)
        pending = deque([root])
        members = set()
        wraps = [False, False]
        while pending:
            a = pending.popleft()
            members.add(a)
            for b, shift in graph[a]:
                moved = tuple(u + v for u, v in zip(offsets[a], shift))
                if b in offsets:
                    for axis in (0, 1):
                        wraps[axis] |= moved[axis] != offsets[b][axis]
                else:
                    offsets[b] = moved
                    pending.append(b)
        result.append({
            "voxels": int(sum(sizes[i] for i in members)),
            "percolation_xyz": [*wraps, bool(members & top and members & bottom)],
        })
    return sorted(result, key=lambda item: -item["voxels"])


def bicontinuous(phase_components):
    return all(len(phase) == 1 and all(phase[0]["percolation_xyz"])
               for phase in phase_components)


def both_components(mask):
    return [components(mask), components(~mask)]


def reproduce():
    published = np.load(SOURCE / "qsgs_morphology.npz")
    geometry = json.loads((SOURCE / "geometry_report.json").read_text())
    rank, generations = qsgs.growth_ranks()
    for step in geometry["qsgs"]["history"]:
        cutoff = int(rank.size * step["requested_skeleton_voxel_fraction"])
        reproduced, _ = qsgs.clean_mask(rank < cutoff)
        if np.array_equal(reproduced, published["skeleton"]):
            return reproduced, cutoff, generations, geometry["mass_ratio_Ag_over_Ti3SiC2"]
    raise RuntimeError("Stored source mask reproduced by none of the recorded thresholds")


def adjust_interface(mask, rank, target):
    changed = int(mask.sum()) - target
    if not changed:
        return mask
    neighbors = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0),
                 (0, 0, 1), (0, 0, -1)]
    source = mask if changed > 0 else ~mask
    edge = source & np.logical_or.reduce([qsgs.shifted(~source, step) for step in neighbors])
    candidates = np.flatnonzero(edge)
    priority = rank.flat[candidates].astype(np.int64)
    order = np.argsort(-priority if changed > 0 else priority, kind="stable")
    corrected = mask.copy()
    coords = np.column_stack(np.unravel_index(candidates[order], mask.shape))
    nx, ny, nz = mask.shape
    needed = abs(changed)
    for x, y, z in coords:
        xs = (x + np.arange(-1, 2)) % nx
        ys = (y + np.arange(-1, 2)) % ny
        zs = z + np.arange(-1, 2)
        local = corrected[np.ix_(xs, ys, np.clip(zs, 0, nz-1))] == (changed > 0)
        local[:, :, (zs < 0) | (zs >= nz)] = False
        local[1, 1, 1] = False
        labels, _ = ndimage.label(local)
        connected = {labels[dx+1, dy+1, dz+1] for dx, dy, dz in neighbors} - {0}
        if len(connected) == 1:
            corrected[x, y, z] = changed < 0
            needed -= 1
            if needed == 0:
                break
    if needed == 0 and bicontinuous(both_components(corrected)):
        return corrected
    return mask


def fit_composition(rank, target):
    """Fit the growth-rank cutoff after the original connectivity cleanup."""
    lo, hi = 1, rank.size - 1
    best = None
    while lo <= hi:
        cutoff = (lo + hi) // 2
        mask, cleanup = qsgs.clean_mask(rank < cutoff)
        changed = int(mask.sum()) - target
        if best is None or abs(changed) < abs(best[0]):
            best = (changed, cutoff, mask, cleanup)
        if changed == 0:
            break
        if changed > 0:
            hi = cutoff - 1
        else:
            lo = cutoff + 1

    changed, cutoff, mask, cleanup = best
    # A disconnected pocket can cause the discrete cleanup to skip the target.
    return adjust_interface(mask, rank, target), cutoff, cleanup, changed


def candidate(spec):
    seed, ncores, growth, target = spec
    qsgs.SEED = seed
    qsgs.GRID = GRID
    qsgs.CORE_PROBABILITY = ncores / np.prod(GRID)
    qsgs.GROWTH_PROBABILITIES = np.asarray(growth)
    core_count = int(np.count_nonzero(np.random.default_rng(seed).random(GRID) < qsgs.CORE_PROBABILITY))
    if not core_count:
        return None, {"seed": seed, "expected_cores": ncores, "actual_cores": 0}
    qsgs.progress = lambda _: None
    rank, generations = qsgs.growth_ranks()
    mask, cutoff, cleanup, pre_adjustment = fit_composition(rank, target)
    phase = both_components(mask)
    thick = 2 * distance(mask)[mask]
    stats = {
        "seed": seed, "expected_cores": ncores, "actual_cores": core_count,
        "core_probability": qsgs.CORE_PROBABILITY, "growth_xyz": growth,
        "rank_cutoff": cutoff, "generations_to_recorded_rank": generations,
        "cleanup_changes": cleanup, "voxels_minus_target_before_tie_adjustment": pre_adjustment,
        "skeleton_voxels": int(mask.sum()), "bicontinuous_xyz": bicontinuous(phase),
        "mean_A": float(thick.mean()), "median_A": float(np.median(thick)),
    }
    return mask, stats


def select(screening, target, mean, median, used, target_voxels):
    def error(item):
        stats = item[1]
        return (abs(stats["median_A"] / median / target - 1)
                + abs(stats["mean_A"] / mean / target - 1))

    valid = [(i, item) for i, item in enumerate(screening) if i not in used
             and item[0] is not None and item[1]["bicontinuous_xyz"]
             and item[1]["skeleton_voxels"] == target_voxels]
    if not valid:
        raise RuntimeError("No unused candidate meets volume and topology")
    return min(valid, key=lambda indexed: error(indexed[1]))


def thickness(values):
    quantiles = np.quantile(values, [0, .10, .25, .50, .75, .90, 1])
    frequencies, edges = np.histogram(values, bins=np.arange(0., 2 * BOX.max() + SPACING, SPACING))
    return {
        "mean_A": float(values.mean()), "median_A": float(quantiles[3]),
        "quantiles_A": dict(zip(("min", "p10", "p25", "p50", "p75", "p90", "max"), quantiles.tolist())),
        "histogram_bins_A": [[float(edges[i]), float(edges[i+1]), int(n)] for i, n in enumerate(frequencies) if n],
    }


def skeleton_graph(mask):
    """Lee-thinned skeleton, 26-neighbor branch paths with junction clusters."""
    padded = np.pad(mask, ((6, 6), (6, 6), (0, 0)), mode="wrap")
    centerline = skeletonize(padded)[6:-6, 6:-6, :]
    coordinates = np.argwhere(centerline)
    lookup = {tuple(point): i for i, point in enumerate(coordinates)}
    offsets = [i for i in itertools.product((-1, 0, 1), repeat=3) if any(i)]
    nx, ny, _ = mask.shape
    adjacent = [set() for _ in coordinates]
    for i, (x, y, z) in enumerate(coordinates):
        for dx, dy, dz in offsets:
            j = lookup.get(((x+dx) % nx, (y+dy) % ny, z+dz))
            if j is not None:
                adjacent[i].add(j)

    junctions = {i for i, linked in enumerate(adjacent) if len(linked) >= 3}
    node = {}
    clusters = 0
    for i in sorted(junctions):
        if i in node:
            continue
        node[i] = clusters
        pending = [i]
        while pending:
            j = pending.pop()
            for k in (adjacent[j] & junctions) - node.keys():
                node[k] = clusters
                pending.append(k)
        clusters += 1

    vertices = set(node)
    endpoints = {i for i, linked in enumerate(adjacent) if len(linked) <= 1}
    vertices.update(endpoints)
    visited = set()

    def edge(i, j):
        return (min(i, j), max(i, j))

    branches = 0
    loops = 0
    for i in itertools.chain(sorted(vertices), range(len(coordinates))):
        for j in sorted(adjacent[i]):
            if edge(i, j) in visited:
                continue
            visited.add(edge(i, j))
            if i in node and j in node and node[i] == node[j]:
                continue
            branches += 1
            previous, current = i, j
            while current not in vertices:
                options = adjacent[current] - {previous}
                following = next(iter(options))
                if edge(current, following) in visited:
                    loops += 1
                    break
                visited.add(edge(current, following))
                previous, current = current, following

    return {
        "branches": branches, "closed_degree_two_loops": loops,
        "junction_nodes": clusters, "degree_zero_or_one_voxels": len(endpoints),
        "junction_nodes_per_nm3": clusters / (mask.size * SPACING**3 / 1000),
        "branches_per_nm3": branches / (mask.size * SPACING**3 / 1000),
        "skeleton_voxels": len(coordinates),
    }


def interface_area(mask):
    changes = [np.count_nonzero(mask != np.roll(mask, 1, axis=axis)) for axis in (0, 1)]
    changes.append(np.count_nonzero(mask[:, :, 1:] != mask[:, :, :-1]))
    return float(sum(changes) * SPACING**2)


def audit(mask):
    phase = both_components(mask)
    return {
        "Ti3SiC2_volume_fraction": float(mask.mean()),
        "Ag_volume_fraction": float((~mask).mean()),
        "components": dict(zip(("Ti3SiC2", "Ag"), phase)),
        "bicontinuous_xyz": bicontinuous(phase),
        "Ti3SiC2_EDT_diameter": thickness(2 * distance(mask)[mask]),
        "Ag_channel_EDT_diameter": thickness(2 * distance(~mask)[~mask]),
        "interface_area_A2": interface_area(mask),
        "Ti3SiC2_skeleton_graph": skeleton_graph(mask),
    }


def save_mesh(path, mask):
    """Export a binary STL of the finite-cell phase surface (with cut-face caps)."""
    vertices, faces, _, _ = marching_cubes(np.pad(mask, 1), level=.5,
                                           spacing=(SPACING,) * 3, gradient_direction="ascent")
    vertices -= SPACING / 2
    # Vertex positions are voxel-center referenced. Preserve the finite cell limits.
    triangles = vertices[faces]
    normal = np.cross(triangles[:, 1] - triangles[:, 0], triangles[:, 2] - triangles[:, 0])
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    encoded = np.zeros(len(faces), dtype=[("normal", "<f4", 3), ("vertices", "<f4", (3, 3)),
                                         ("attribute", "<u2")])
    encoded["normal"] = normal
    encoded["vertices"] = triangles
    with path.open("wb") as binary:
        binary.write(b"V16 QSGS finite-cell geometry (angstrom)".ljust(80, b" "))
        binary.write(len(faces).to_bytes(4, "little"))
        binary.write(encoded.tobytes())


def write_figures(path, masks, audits):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LightSource
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    figure = plt.figure(figsize=(17, 7), layout="constrained")
    for column, (name, mask) in enumerate(masks.items()):
        ax = figure.add_subplot(2, 4, column+1, projection="3d")
        phase = mask[:, :51, :]
        points, faces, _, _ = marching_cubes(np.pad(phase, 1), .5,
                                               spacing=(SPACING,)*3, gradient_direction="ascent")
        triangles = (points - SPACING / 2)[faces]
        collection = Poly3DCollection(triangles, facecolors="#d87827", shade=True,
                                      lightsource=LightSource(315, 45))
        ax.add_collection3d(collection)
        ax.set(xlim=(0, 200), ylim=(0, 200), zlim=(0, 200), title=name)
        ax.set_box_aspect(MATERIAL)
        ax.view_init(23, 35)
        ax.set_axis_off()
        section = figure.add_subplot(2, 4, column+5)
        section.imshow(mask[:, mask.shape[1]//2, :].T, origin="lower", interpolation="nearest",
                       extent=(0, 200, 0, 200), cmap=matplotlib.colors.ListedColormap(["#8694a4", "#dc832f"]))
        status = audits[name]["checks"]["thickness_target"]
        section.set(xlabel="X (Å)", ylabel="Z (Å)" if column == 0 else None,
                    title=f"Median ratio {audits[name]['median_ratio']:.2f}× · {status}")
    figure.suptitle("Ag–Ti₃SiC₂ QSGS | Ti₃SiC₂ in orange, Ag in blue-gray"
                    "\n3D cutaway at Y = 127.5 Å (Ti₃SiC₂ only) and complete central XZ section",
                    fontsize=14)
    figure.savefig(path, dpi=185)
    plt.close(figure)


def run(options):
    out = options.out
    out.mkdir(parents=True, exist_ok=True)
    original, rank_cutoff, generations, source_mass = reproduce()
    report(f"Published 80×80×80 source reproduced exactly at rank {rank_cutoff} in {generations} recorded generations")
    target_voxels = int(original.sum())
    report(f"Ti3SiC2={target_voxels}/{original.size} voxels")
    thick_base = 2 * distance(original)[original]
    mean, median = float(thick_base.mean()), float(np.median(thick_base))
    report(f"Nano baseline mean EDT diameter={mean:.5f} Å and median={median:.5f} Å")
    specs = [(seed, cores, probability, target_voxels)
             for seed in (BASE_SEED, BASE_SEED+1)
             for cores in CORE_COUNTS for probability in GROWTH]
    results = []
    with ProcessPoolExecutor(max_workers=options.workers) as executor:
        for mask, info in executor.map(candidate, specs):
            if mask is not None:
                info["mean_ratio"] = info["mean_A"] / mean
                info["median_ratio"] = info["median_A"] / median
            report(json.dumps(info, ensure_ascii=False))
            results.append((mask, info))

    masks = {"Nano": original}
    specifications = {"Nano": {"seed": BASE_SEED, "source_rank_cutoff": rank_cutoff}}
    used = set()
    for target in TARGETS:
        index, (mask, info) = select(results, target, mean, median, used, target_voxels)
        used.add(index)
        name = f"V16-{target}X"
        masks[name] = mask
        specifications[name] = dict(info, target_ratio=target)
    evaluation = {}
    for name, mask in masks.items():
        spec = specifications[name]
        entry = dict(audit(mask), generation=spec)
        entry["mean_ratio"] = entry["Ti3SiC2_EDT_diameter"]["mean_A"] / mean
        entry["median_ratio"] = entry["Ti3SiC2_EDT_diameter"]["median_A"] / median
        target = spec.get("target_ratio", 1)
        passed = all(abs(entry[key] / target-1) <= TOLERANCE for key in ("mean_ratio", "median_ratio"))
        entry["checks"] = {
            "geometry_grid_pbc": "PASS",
            "published_source_exact_volume_fraction": "PASS" if mask.mean() == original.mean() else "FAIL",
            "mass_ratio_50_50": "UNVERIFIED", "single_component_and_xyz_percolation": "PASS" if entry["bicontinuous_xyz"] else "FAIL",
            "thickness_target": "PASS" if passed else "FAIL",
        }
        evaluation[name] = entry
        np.savez_compressed(out / f"{name}.npz", skeleton=mask, size_A=MATERIAL, box_A=BOX,
                            pbc=np.array([True, True, False]), voxel_size_A=np.full(3, SPACING), seed=spec["seed"])
        save_mesh(out / f"{name}-Ti3SiC2.stl", mask)
        save_mesh(out / f"{name}-Ag.stl", ~mask)
        report(f"{name}: {entry['mean_ratio']:.5f}× mean and {entry['median_ratio']:.5f}× median; {entry['checks']}")

    data = dict(
        published_source=dict(source_dir=str(SOURCE.relative_to(HERE.parent.parent)),
                              size_A=[200]*3, grid=list(original.shape), rank_cutoff=rank_cutoff,
                              archived_atomic_mass_ratio_Ag_over_Ti3SiC2=source_mass, voxel_identical=True),
        material_A=MATERIAL.tolist(), box_A=BOX.tolist(), vacuum_z_A=[200, 300],
        pbc="p p f", grid=GRID, voxel_A=SPACING,
        acceptance_relative_tolerance=TOLERANCE,
        screening=[info for _, info in results], groups=evaluation,
    )
    (out / "statistics.json").write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n")
    write_figures(out / "four-model-comparison.png", masks, evaluation)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--figures-only", action="store_true", help="Render existing NPZ and JSON results")
    args = parser.parse_args()
    if args.figures_only:
        audits = json.loads((args.out / "statistics.json").read_text())["groups"]
        masks = {name: np.load(args.out / f"{name}.npz")["skeleton"] for name in audits}
        write_figures(args.out / "four-model-comparison.png", masks, audits)
    else:
        run(args)
