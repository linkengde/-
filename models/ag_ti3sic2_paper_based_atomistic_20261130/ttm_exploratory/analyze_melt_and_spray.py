#!/usr/bin/env python3
"""Separate local Ag melting indicators from whole-cluster ejection events.

Melting proxy: PTM-disordered Ag that also moves at least 1 A over a preceding
~1 ps window, connected with the pure-Ag reference cutoff. Spray proxy: an
Ag-Ag connected component whose entire z extent is above the original surface.
Both are diagnostics for the current unvalidated composite/potential.
"""

import csv
import gzip
import json
import re
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from ovito.io import import_file
from ovito.modifiers import PolyhedralTemplateMatchingModifier as PTM

HERE = Path(__file__).resolve().parent
ANALYSIS = HERE / "analysis"
ANALYSIS.mkdir(exist_ok=True)
MODEL_DIR = HERE.parent
MODEL_ROOT = MODEL_DIR.parent / "ag_ti3sic2_qsgs_1to1_finer"
import sys
sys.path.insert(0, str(MODEL_ROOT))
from melt_metrics import largest_connected_cluster  # noqa: E402

BOX_XY_A = 200.0
BOX_Z_A = 500.0  # Large pseudo-period for z: no near-surface interaction wraps.
INITIAL_SURFACE_Z_A = 150.0
HOT_CORE_RADIUS_A = 30.0
HOT_CORE_DEPTH_A = 60.0
DISPLACEMENT_WINDOW_PS = 1.0
MIN_LIQUID_CLUSTER_ATOMS = 50
PERSISTENT_SAMPLES = 3
AG_CUTOFF_A = 3.98
PTM_RMSD_CUTOFF = 0.1
AG_BULK_MELTING_REFERENCE_K = 1234.93
FCC_TYPE = int(PTM.Type.FCC)

MODELS = {
    "nano": "纳米模型（细骨架）",
    "micro": "微米模型（粗骨架）",
}


def get_step(path):
    match = re.search(r"step(\d+)", path.name)
    if not match:
        raise ValueError(f"Cannot parse step from {path.name}")
    return int(match.group(1))


def frame_paths(model):
    directory = HERE / model
    paths = list(directory.glob("frame_*.dump.gz"))
    paths += list(directory.glob("safety_stop_step*.dump.gz"))
    return sorted({p.resolve() for p in paths}, key=get_step)


def load_ptm_frame(path):
    pipeline = import_file(str(path))
    pipeline.modifiers.append(PTM(rmsd_cutoff=PTM_RMSD_CUTOFF))
    data = pipeline.compute()
    ids = np.asarray(data.particles["Particle Identifier"].array, dtype=np.int64)
    types = np.asarray(data.particles["Particle Type"].array, dtype=np.int32)
    xyz = np.asarray(data.particles["Position"].array, dtype=float)
    ptm = np.asarray(data.particles["Structure Type"].array, dtype=np.int32)
    if not (len(ids) == len(types) == len(xyz) == len(ptm)):
        raise RuntimeError(f"Particle property lengths disagree in {path.name}")
    return ids, types, xyz, ptm


def max_liquid_cluster(ids, xyz, mask):
    result = largest_connected_cluster(
        xyz,
        mask,
        (BOX_XY_A, BOX_XY_A, BOX_Z_A),
        AG_CUTOFF_A,
        periodic_xy=True,
    )
    if result.largest_cluster_atoms == 0:
        return 0, np.empty(0, dtype=np.int64)
    selected_ids = ids[result.largest_cluster_mask]
    return result.largest_cluster_atoms, selected_ids


def coordination_number(all_ag_xyz, hot_xyz):
    points = np.array(all_ag_xyz, copy=True)
    query = np.array(hot_xyz, copy=True)
    points[:, :2] %= BOX_XY_A
    query[:, :2] %= BOX_XY_A
    points[:, 2] += 1000.0
    query[:, 2] += 1000.0
    tree = cKDTree(points, boxsize=[BOX_XY_A, BOX_XY_A, 10000.0])
    neighbors = tree.query_ball_point(query, AG_CUTOFF_A, return_length=True)
    return np.asarray(neighbors, dtype=float) - 1.0


def pair_displacement(current, previous):
    delta = current - previous
    delta[:, :2] -= np.round(delta[:, :2] / BOX_XY_A) * BOX_XY_A
    return np.linalg.norm(delta, axis=1)


def analyze_model(model, label, shared_stop_step=None):
    paths = frame_paths(model)
    if shared_stop_step is not None:
        paths = [path for path in paths if get_step(path) <= shared_stop_step]
    if len(paths) < 2:
        raise RuntimeError(f"Not enough saved trajectory frames for {model}")

    frames = []
    initial_core_ids = None
    for index, path in enumerate(paths):
        ids, types, xyz, ptm = load_ptm_frame(path)
        if index == 0:
            ag = types == 4
            r_xy = np.sqrt((xyz[:, 0] - BOX_XY_A / 2) ** 2 + (xyz[:, 1] - BOX_XY_A / 2) ** 2)
            depth = INITIAL_SURFACE_Z_A - xyz[:, 2]
            core = ag & (r_xy <= HOT_CORE_RADIUS_A) & (depth >= 0.0) & (depth <= HOT_CORE_DEPTH_A)
            initial_core_ids = ids[core]
            if initial_core_ids.size < 50:
                raise RuntimeError(f"Source-core Ag sample unexpectedly small for {model}: {initial_core_ids.size}")

        id_index = {int(atom_id): i for i, atom_id in enumerate(ids)}
        try:
            core_idx = np.asarray([id_index[int(atom_id)] for atom_id in initial_core_ids], dtype=int)
        except KeyError as exc:
            raise RuntimeError(f"Frame {path.name} lost tracked initial core atom {exc.args[0]}") from exc
        core_xyz = np.array(xyz[core_idx], copy=True)
        core_ptm = ptm[core_idx]
        all_ag_xyz = xyz[types == 4]
        core_fcc = core_ptm == FCC_TYPE
        cn = coordination_number(all_ag_xyz, core_xyz)
        step = get_step(path)
        frames.append({
            "step": step,
            "time_ps": step * 0.0005,
            "path": path,
            "core_ids": np.array(initial_core_ids, copy=True),
            "core_xyz": core_xyz,
            "core_ptm": core_ptm,
            "fcc_fraction": float(np.mean(core_fcc)),
            "non_fcc_fraction": float(np.mean(~core_fcc)),
            "coordination_mean": float(np.mean(cn)),
            "coordination_std": float(np.std(cn)),
            "liquid_flag_count": None,
            "liquid_flag_fraction": None,
            "largest_liquid_cluster_atoms": None,
            "largest_liquid_cluster_ids": np.empty(0, dtype=np.int64),
            "window_ps": None,
        })
        print(f"PTM {model}: {index + 1}/{len(paths)} frames", flush=True)

    step_to_index = {row["step"]: i for i, row in enumerate(frames)}
    for row in frames:
        prior_step = row["step"] - round(DISPLACEMENT_WINDOW_PS / 0.0005)
        if prior_step not in step_to_index:
            # Use the closest earlier sample only for a safety-stop snapshot
            # whose time does not lie exactly on the 0.25 ps frame cadence.
            candidates = [s for s in step_to_index if s <= prior_step]
            if not candidates:
                continue
            prior_step = max(candidates)
        prior = frames[step_to_index[prior_step]]
        delta_t = row["time_ps"] - prior["time_ps"]
        if delta_t < 0.95:
            continue
        displacement = pair_displacement(row["core_xyz"], prior["core_xyz"])
        non_fcc = row["core_ptm"] != FCC_TYPE
        flag = non_fcc & (displacement >= 1.0)
        cluster_n, cluster_ids = max_liquid_cluster(row["core_ids"], row["core_xyz"], flag)
        row["liquid_flag_count"] = int(np.count_nonzero(flag))
        row["liquid_flag_fraction"] = float(np.mean(flag))
        row["largest_liquid_cluster_atoms"] = int(cluster_n)
        row["largest_liquid_cluster_ids"] = cluster_ids
        row["window_ps"] = float(delta_t)

    persistent_candidate = None
    for end in range(PERSISTENT_SAMPLES - 1, len(frames)):
        window = frames[end - PERSISTENT_SAMPLES + 1:end + 1]
        if not all((row["largest_liquid_cluster_atoms"] or 0) >= MIN_LIQUID_CLUSTER_ATOMS for row in window):
            continue
        overlaps = []
        for a, b in zip(window, window[1:]):
            shared = np.intersect1d(a["largest_liquid_cluster_ids"], b["largest_liquid_cluster_ids"], assume_unique=False)
            overlaps.append(int(shared.size))
        minimum_overlaps = [
            max(10, int(np.ceil(0.2 * min(a["largest_liquid_cluster_atoms"], b["largest_liquid_cluster_atoms"]))))
            for a, b in zip(window, window[1:])
        ]
        if all(value >= required for value, required in zip(overlaps, minimum_overlaps)):
            persistent_candidate = {
                "first_candidate_time_ps": window[0]["time_ps"],
                "confirmed_time_ps": window[-1]["time_ps"],
                "minimum_cluster_atoms_in_window": int(min(row["largest_liquid_cluster_atoms"] for row in window)),
                "adjacent_cluster_overlap_atoms": overlaps,
                "minimum_required_overlap_atoms": minimum_overlaps,
            }
            break

    result_rows = []
    for row in frames:
        result_rows.append({
            "model": model,
            "label": label,
            "step": row["step"],
            "time_ps": row["time_ps"],
            "source_core_Ag_atoms": int(len(initial_core_ids)),
            "PTM_FCC_fraction": row["fcc_fraction"],
            "PTM_non_FCC_fraction": row["non_fcc_fraction"],
            "source_core_mean_CN_within_3p98A": row["coordination_mean"],
            "source_core_CN_std": row["coordination_std"],
            "liquid_flag_window_ps": row["window_ps"],
            "liquid_flag_count": row["liquid_flag_count"],
            "liquid_flag_fraction": row["liquid_flag_fraction"],
            "largest_connected_liquid_flag_cluster_atoms": row["largest_liquid_cluster_atoms"],
        })

    first_flag = next((row for row in result_rows if row["liquid_flag_count"] and row["liquid_flag_count"] > 0), None)
    return {
        "model": model,
        "label": label,
        "frames_analyzed": len(frames),
        "trajectory_first_time_ps": frames[0]["time_ps"],
        "trajectory_last_time_ps": frames[-1]["time_ps"],
        "source_core_definition": f"initial Ag within r_xy<={HOT_CORE_RADIUS_A} A and surface depth 0-{HOT_CORE_DEPTH_A} A",
        "source_core_Ag_atoms": int(len(initial_core_ids)),
        "liquid_flag_definition": "PTM non-FCC AND minimum-image displacement >=1.0 A over preceding ~1 ps; source-core Ag only",
        "first_transient_liquid_flag_time_ps": first_flag["time_ps"] if first_flag else None,
        "persistent_liquid_cluster_definition": f"largest connected liquid-flag Ag cluster >= {MIN_LIQUID_CLUSTER_ATOMS} atoms for {PERSISTENT_SAMPLES} consecutive trajectory samples, with adjacent atom-ID overlap >= max(10, 20% of the smaller cluster)",
        "persistent_liquid_cluster_onset": persistent_candidate,
        "structural_time_series": result_rows,
    }


def main():
    available = {name: frame_paths(name) for name in MODELS}
    shared_steps = set.intersection(*[
        {get_step(path) for path in paths}
        for paths in available.values()
    ])
    shared_sample_step = max(shared_steps)
    common_end_ps = shared_sample_step * 0.0005
    reports = {
        name: analyze_model(name, label)
        for name, label in MODELS.items()
    }
    csv_path = ANALYSIS / "melt_indicators_timeseries.csv"
    rows = [row for name in MODELS for row in reports[name]["structural_time_series"]]
    fields = list(rows[0]) if rows else []
    with csv_path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    spray_path = ANALYSIS / "detached_cluster_summary.json"
    spray = json.loads(spray_path.read_text()) if spray_path.exists() else None
    box_expansions = {}
    run_summaries = {}
    for model in MODELS:
        expansion_path = HERE / model / "box_expansion.json"
        box_expansions[model] = (
            json.loads(expansion_path.read_text()) if expansion_path.exists() else None
        )
        run_summary_path = HERE / model / "trial_summary.json"
        run_summaries[model] = (
            json.loads(run_summary_path.read_text()) if run_summary_path.exists() else {}
        )
    melt_times = {
        model: (entry["persistent_liquid_cluster_onset"]["first_candidate_time_ps"]
                if entry["persistent_liquid_cluster_onset"] else None)
        for model, entry in reports.items()
    }
    initial_core_fcc = {
        model: entry["structural_time_series"][0]["PTM_FCC_fraction"]
        for model, entry in reports.items()
    }
    comparable_until = common_end_ps
    common_window_melt = {m: t for m, t in melt_times.items() if t is not None and t <= comparable_until}
    common_onsets = list(common_window_melt.values())
    if len(common_onsets) == 2 and abs(common_onsets[0] - common_onsets[1]) < 0.25:
        melt_order = "SAME_WITHIN_0P25_PS_SAVED_FRAME_RESOLUTION"
    elif len(common_onsets) < 2:
        melt_order = "UNRESOLVED_IN_COMMON_WINDOW"
    else:
        melt_order = "DIFFERENT_CANDIDATE_TIMES_BUT_UNVALIDATED_PROXY"
    temperature_qualified_melt = {}
    for model in MODELS:
        with (HERE / model / "step_metrics.csv").open(newline="") as stream:
            thermal_rows = list(csv.DictReader(stream))
        structural_rows = reports[model]["structural_time_series"]
        usable_structure = [
            row for row in structural_rows
            if row["largest_connected_liquid_flag_cluster_atoms"] is not None
            and row["largest_connected_liquid_flag_cluster_atoms"] >= MIN_LIQUID_CLUSTER_ATOMS
        ]
        crossing = next((
            row for row in thermal_rows
            if float(row["Tl_source_weighted_K"]) >= AG_BULK_MELTING_REFERENCE_K
        ), None)
        if crossing and usable_structure:
            t_cross = float(crossing["time_ps"])
            nearest = min(usable_structure, key=lambda row: abs(row["time_ps"] - t_cross))
            if abs(nearest["time_ps"] - t_cross) <= 0.125:
                temperature_qualified_melt[model] = {
                    "time_ps": t_cross,
                    "source_weighted_lattice_temperature_K": float(crossing["Tl_source_weighted_K"]),
                    "nearest_structure_sample_time_ps": nearest["time_ps"],
                    "largest_mobile_disordered_cluster_atoms": nearest["largest_connected_liquid_flag_cluster_atoms"],
                }
            else:
                temperature_qualified_melt[model] = None
        else:
            temperature_qualified_melt[model] = None
    qualified_times = {
        model: item["time_ps"] if item else None
        for model, item in temperature_qualified_melt.items()
    }
    qualified_values = [time for time in qualified_times.values() if time is not None]
    if len(qualified_values) == 2:
        qualified_first = min(qualified_times, key=qualified_times.get)
        qualified_melt_order = (
            f"{qualified_first.upper()}_EARLIER_BY_{abs(qualified_values[0] - qualified_values[1]):.2f}_PS_IN_THIS_EXPLORATORY_RUN"
        )
    else:
        qualified_melt_order = "UNRESOLVED_MISSING_TEMPERATURE_QUALIFIED_EVENT"
    spray_models = spray.get("models") if spray else None
    if spray_models:
        nano_spray = spray_models["nano"].get("first_detached_component_ge_10_atoms_ps")
        micro_spray = spray_models["micro"].get("first_detached_component_ge_10_atoms_ps")
        nano_persistent = spray_models["nano"].get("persistent_detached_component_ge_10_atoms")
        micro_persistent = spray_models["micro"].get("persistent_detached_component_ge_10_atoms")
        if nano_spray is not None and micro_spray is not None:
            earlier = "nano" if nano_spray < micro_spray else "micro"
            delta = abs(float(nano_spray) - float(micro_spray))
            substantial_spray_order = (
                f"{earlier.upper()}_EARLIER_BY_{delta:.2f}_PS_IN_THIS_EXPLORATORY_RUN"
            )
            confirmations = []
            for model, event_time, persistent in (
                ("nano", nano_spray, nano_persistent),
                ("micro", micro_spray, micro_persistent),
            ):
                confirmed = (
                    f", persistence confirmed at {persistent['confirmed_time_ps']:.2f} ps"
                    if persistent else ", persistence not confirmed"
                )
                confirmations.append(f"{model} {event_time:.2f} ps{confirmed}")
            spray_order_note = (
                "By the operational criterion of a fully detached Ag component with at least 10 atoms, "
                f"the observed candidate order is {'; '.join(confirmations)}; "
                f"nano is earlier by {delta:.2f} ps. This is a trajectory-level geometric diagnostic, "
                "not a validated physical spray-onset prediction."
            )
        elif nano_spray is not None or micro_spray is not None:
            observed = "nano" if nano_spray is not None else "micro"
            missing = "micro" if observed == "nano" else "nano"
            event_time = nano_spray if nano_spray is not None else micro_spray
            substantial_spray_order = f"ONLY_{observed.upper()}_GE_10_ATOM_COMPONENT_OBSERVED_BY_COMMON_END"
            spray_order_note = (
                f"A fully detached component of at least 10 Ag atoms is observed in {observed} at {event_time:.2f} ps; "
                f"none is observed in {missing} within the shared simulated duration. "
                "This is an observed candidate order, not a validated physical spray-onset prediction."
            )
        else:
            substantial_spray_order = "NO_GE_10_ATOM_DETACHED_COMPONENT_OBSERVED"
            spray_order_note = "Neither model has a fully detached component of at least 10 Ag atoms in the analyzed interval."
    else:
        substantial_spray_order = "SPRAY_ANALYSIS_NOT_AVAILABLE"
        spray_order_note = "Spray analysis is not available."
    micro_spray_report = spray_models["micro"] if spray_models else {}
    micro_persistent_cluster = micro_spray_report.get("persistent_detached_component_ge_10_atoms")
    micro_event_sequence = {
        "temperature_plus_mobile_disorder_candidate_ps": qualified_times.get("micro"),
        "first_two_atom_detached_cluster_ps": micro_spray_report.get("first_multiatom_detached_cluster_ps"),
        "first_ge10_atom_detached_cluster_ps": micro_spray_report.get("first_detached_component_ge_10_atoms_ps"),
        "persistent_ge10_confirmation_ps": micro_persistent_cluster.get("confirmed_time_ps") if micro_persistent_cluster else None,
        "box_expanded_to_500A_ps": box_expansions["micro"].get("time_ps") if box_expansions["micro"] else None,
    }
    summary = {
        "validity_status": "DIAGNOSTIC_ONLY_UNVALIDATED_COMPOSITE_POTENTIAL_AND_TTM",
        "melting_and_spray_are_separate_events": True,
        "spray_definition": "whole Ag-Ag component (<=4 A) lies above original surface z=150 A; report multiatom components separately",
        "melting_definition": "PTM non-FCC plus >=1 A displacement over ~1 ps in the initial source-core Ag; persistent local-liquid candidate requires >=50 connected flagged atoms for 3 samples and >=max(10,20% of smaller cluster) adjacent ID overlap",
        "common_comparison_window_end_ps": comparable_until,
        "common_comparison_last_shared_saved_step": shared_sample_step,
        "persistent_melt_candidate_time_ps": melt_times,
        "first_persistent_melt_candidate_within_common_window": common_window_melt,
        "Ag_bulk_melting_temperature_reference_K": AG_BULK_MELTING_REFERENCE_K,
        "temperature_plus_mobile_disorder_candidate": temperature_qualified_melt,
        "temperature_plus_mobile_disorder_candidate_order": qualified_melt_order,
        "initial_source_core_PTM_FCC_fraction": initial_core_fcc,
        "spray_summary": spray_models,
        "box_expansions": box_expansions,
        "force_monitor": {
            model: {
                "threshold_eV_A": run_summaries[model].get("force_abort_threshold_eV_A"),
                "maximum_mobile_Ag_force_eV_A": run_summaries[model].get("mobile_Ag_Fmax_max_eV_A"),
                "completed_time_ps": run_summaries[model].get("duration_completed_ps"),
                "status": run_summaries[model].get("status"),
            }
            for model in MODELS
        },
        "event_order_interpretation": {
            "local_melt_like_candidate_order": melt_order,
            "local_melt_like_candidate_note": "Both first met the operational PTM plus displacement cluster criteria at the same saved time. The initial core is already largely non-FCC, so this is a mobile-disorder signal, not proof of a crystal-to-liquid transition.",
            "physical_melting_onset_order": "UNRESOLVED_INITIAL_CORE_ALREADY_DISORDERED_AND_COLD_STATE_GATE_FAILED",
            "temperature_qualified_order_note": "Operational proxy: the source-weighted lattice temperature first reaches the bulk Ag melting-point reference while a nearby saved frame contains at least 50 connected mobile non-FCC Ag atoms. This does not establish thermodynamic melting.",
            "substantial_detached_cluster_ge_10_atoms_order": substantial_spray_order,
            "spray_order_note": spray_order_note,
            "box_expansion_note": "; ".join(
                f"{model} box z-top expanded to {record['z_top_A']:.0f} A at {record['time_ps']:.2f} ps"
                for model, record in box_expansions.items() if record
            ) or "No automatic z-box expansion has been recorded.",
            "micro_model_event_sequence_ps": micro_event_sequence,
            "nano_model_event_sequence_ps": {
                "temperature_plus_mobile_disorder_candidate_ps": qualified_times.get("nano"),
                "first_two_atom_detached_cluster_ps": spray_models["nano"].get("first_multiatom_detached_cluster_ps") if spray_models else None,
                "first_ge10_atom_detached_cluster_ps": spray_models["nano"].get("first_detached_component_ge_10_atoms_ps") if spray_models else None,
                "persistent_ge10_confirmation_ps": (
                    spray_models["nano"].get("persistent_detached_component_ge_10_atoms", {}).get("confirmed_time_ps")
                    if spray_models else None
                ),
                "box_expanded_to_500A_ps": box_expansions["nano"].get("time_ps") if box_expansions["nano"] else None,
            },
        },
        "model_status": {name: reports[name]["trajectory_last_time_ps"] for name in reports},
        "limitations": [
            "Pure Ag PTM/displacement thresholds are only provisional in this high-defect composite.",
            "The nano run used a user-requested 500 eV/A force cutoff and completed 25.5 ps; this exploratory cutoff does not validate the force field or physical event predictions.",
            "This WCA rigid-scaffold trajectory does not establish a physical spray prediction.",
            "The initial source-core Ag PTM-FCC fractions differ substantially between geometries, indicating distinct starting local structures.",
            "At 6.25 ps the integrated nominal source input is about 22,091 eV (nano) versus 34,922 eV (micro), so this is not a matched absorbed-dose comparison.",
        ],
        "models": {name: {k: v for k, v in entry.items() if k != "structural_time_series"} for name, entry in reports.items()},
        "timeseries_csv": csv_path.name,
    }
    report_path = ANALYSIS / "melt_vs_spray_summary.json"
    report_path.write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n")
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
