#!/usr/bin/env python3
"""Apply the archived 25.5 ps spray-branch cluster criterion to both runs."""

import gzip
import json
import re
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree


HERE = Path(__file__).resolve().parent
OUT = HERE / "analysis"
OUT.mkdir(exist_ok=True)


def read_atoms(path):
    with gzip.open(path, "rt") as stream:
        for line in stream:
            if line.startswith("ITEM: ATOMS"):
                # type,x,y,z are enough for the cluster criterion; skip the
                # unused velocity/force fields to reduce parsing time.
                return np.loadtxt(stream, usecols=(0, 1, 2, 3, 4))
    raise ValueError(f"Missing ATOMS section: {path}")


def analyze_frame(path):
    atoms = read_atoms(path)
    atom_ids = atoms[:, 0].astype(np.int64)
    is_ag = atoms[:, 1].astype(int) == 4
    ag_ids = atom_ids[is_ag]
    xyz = atoms[is_ag, 2:5].copy()
    xyz[:, 0] %= 200.0
    xyz[:, 1] %= 200.0
    z_original = xyz[:, 2].copy()
    # cKDTree requires finite box lengths. Shift the open-z coordinates into
    # a large artificial period so no two atoms in this slab can wrap in z.
    xyz[:, 2] += 1000.0

    # Match the archived analysis: Ag-Ag <= 4 A connectivity, periodic x/y,
    # open z; count components only if their entire z extent is above 150 A.
    tree = cKDTree(xyz, boxsize=[200.0, 200.0, 10000.0])
    pairs = tree.query_pairs(4.0, output_type="ndarray")
    if len(pairs):
        rows = np.concatenate((pairs[:, 0], pairs[:, 1]))
        cols = np.concatenate((pairs[:, 1], pairs[:, 0]))
        graph = coo_matrix((np.ones(len(rows), dtype=np.uint8), (rows, cols)),
                           shape=(len(xyz), len(xyz))).tocsr()
        component_count, labels = connected_components(graph, directed=False,
                                                        return_labels=True)
    else:
        component_count = len(xyz)
        labels = np.arange(len(xyz), dtype=np.int32)
    sizes = np.bincount(labels, minlength=component_count)
    inverse = labels
    minimum_z = np.full(len(sizes), np.inf)
    np.minimum.at(minimum_z, inverse, xyz[:, 2])
    # minimum_z belongs to the shifted tree coordinates; subtract the offset.
    detached = (minimum_z - 1000.0) > 150.0
    detached_sizes = sizes[detached]
    multi_sizes = detached_sizes[detached_sizes >= 2]
    largest_detached_ids = np.empty(0, dtype=np.int64)
    if len(detached_sizes):
        detached_component_indices = np.flatnonzero(detached)
        largest_component = detached_component_indices[int(np.argmax(detached_sizes))]
        largest_detached_ids = ag_ids[labels == largest_component]
    step_match = re.search(r"step(\d+)", path.name)
    if not step_match:
        raise ValueError(f"Could not read timestep from {path.name}")
    step = int(step_match.group(1))
    return {
        "model": path.parent.name,
        "step": step,
        "time_ps": step * 0.0005,
        "detached_cluster_count": int(detached.sum()),
        "detached_Ag_atoms": int(detached_sizes.sum()),
        "multiatom_detached_cluster_count": int(len(multi_sizes)),
        "multiatom_detached_Ag_atoms": int(multi_sizes.sum()),
        "largest_detached_cluster_atoms": int(detached_sizes.max()) if len(detached_sizes) else 0,
        "largest_detached_cluster_atom_ids": ";".join(str(int(atom_id)) for atom_id in largest_detached_ids),
        "Ag_above_surface_z150": int(np.count_nonzero(z_original > 150.0)),
        "Ag_z_max_A": float(z_original.max()),
    }


def analyze_job(job):
    model, label, path = job
    return model, label, analyze_frame(path)


models = {
    "nano": "纳米模型（细骨架）",
    "micro": "微米模型（粗骨架）",
}
paths_by_model = {}
for model, label in models.items():
    frames = list((HERE / model).glob("frame_*.dump.gz"))
    frames += list((HERE / model).glob("safety_stop_step*.dump.gz"))
    frames = sorted(frames,
                    key=lambda p: int(re.search(r"step(\d+)", p.name).group(1)))
    paths_by_model[model] = (label, frames)

rows = []
jobs = [(model, label, frame) for model, (label, frames) in paths_by_model.items()
        for frame in frames]
with ProcessPoolExecutor(max_workers=4) as pool:
    for index, (model, label, row) in enumerate(
        pool.map(analyze_job, jobs),
        start=1,
    ):
        row["label"] = label
        rows.append(row)
        if index % 20 == 0 or index == len(jobs):
            print(f"Analyzed {index}/{len(jobs)} frames", flush=True)

rows.sort(key=lambda row: (row["model"], row["step"]))
summary = {}
for model, label in models.items():
    series = [row for row in rows if row["model"] == model]
    onset = next((row for row in series if row["multiatom_detached_cluster_count"] > 0), None)
    any_onset = next((row for row in series if row["detached_cluster_count"] > 0), None)
    final = series[-1]
    substantial = next((row for row in series if row["largest_detached_cluster_atoms"] >= 10), None)
    persistent_substantial = None
    for end in range(2, len(series)):
        window = series[end - 2:end + 1]
        if not all(row["largest_detached_cluster_atoms"] >= 10 for row in window):
            continue
        overlaps = []
        for a, b in zip(window, window[1:]):
            ids_a = set(a["largest_detached_cluster_atom_ids"].split(";")) - {""}
            ids_b = set(b["largest_detached_cluster_atom_ids"].split(";")) - {""}
            overlaps.append(len(ids_a & ids_b))
        required = [max(3, int(np.ceil(0.2 * min(a["largest_detached_cluster_atoms"], b["largest_detached_cluster_atoms"]))))
                    for a, b in zip(window, window[1:])]
        if all(value >= minimum for value, minimum in zip(overlaps, required)):
            persistent_substantial = {
                "first_candidate_time_ps": window[0]["time_ps"],
                "confirmed_time_ps": window[-1]["time_ps"],
                "minimum_cluster_atoms": min(row["largest_detached_cluster_atoms"] for row in window),
                "adjacent_cluster_overlap_atoms": overlaps,
                "minimum_required_overlap_atoms": required,
            }
            break
    summary[model] = {
        "label": label,
        "first_any_fully_detached_cluster_ps": any_onset["time_ps"] if any_onset else None,
        "first_multiatom_detached_cluster_ps": onset["time_ps"] if onset else None,
        "first_detached_component_ge_10_atoms_ps": substantial["time_ps"] if substantial else None,
        "persistent_detached_component_ge_10_atoms": persistent_substantial,
        "largest_detached_cluster_atoms_observed": max(row["largest_detached_cluster_atoms"] for row in series),
        "final_time_ps": final["time_ps"],
        "final_detached_cluster_count": final["detached_cluster_count"],
        "final_detached_Ag_atoms": final["detached_Ag_atoms"],
        "final_multiatom_detached_Ag_atoms": final["multiatom_detached_Ag_atoms"],
        "final_largest_detached_cluster_atoms": final["largest_detached_cluster_atoms"],
    }

csv_path = OUT / "detached_cluster_timeseries.csv"
columns = list(rows[0]) if rows else []
with csv_path.open("w", newline="") as stream:
    import csv

    writer = csv.DictWriter(stream, fieldnames=columns, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)

report = {
    "validity_status": "DIAGNOSTIC_ONLY_INVALID_FOR_PHYSICAL_SPRAY_COMPARISON",
    "criterion_source": "Same geometric cluster criterion as archived ag_ttm_dynamic_escape_25p5ps/analyze_splash_crater.py",
    "criterion": "Ag-Ag distance <= 4 A connected components; count a component only when its minimum z > 150 A; x/y periodic and z open.",
    "heat_source": "same nominal source profile/scale for both models; absorbed source energy differs because initial Ag distributions differ",
    "models_are_paper_informed_geometric_proxies": True,
    "cold_state_gate_passed": False,
    "models": summary,
}
(OUT / "detached_cluster_summary.json").write_text(
    json.dumps(report, ensure_ascii=False, indent=2) + "\n"
)
print(json.dumps(report, ensure_ascii=False, indent=2))
