#!/usr/bin/env python3
"""Stage 7 local-refinement transient and six-face macro-to-RVE extraction.

This is a numerical boundary-condition study.  Its 10 W Gaussian surface input
is not calibrated to an electrical arc or an experimental contact.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import resource
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent
MACRO = PROJECT / "macroscopic_contact"
sys.path[:0] = [str(HERE), str(MACRO), str(PROJECT / "material_database_v2")]

from axisymmetric_enthalpy import RVEConductivityTable  # noqa: E402
from material_model import PankratzMaterials  # noqa: E402
from macro_rve_boundary import RVE_FACES, map_macro_faces  # noqa: E402
from mesh_metrics import build_local_refined_faces, temperature_metrics  # noqa: E402
from nonuniform_axisymmetric import NonuniformAxisymmetricEnthalpyFVM  # noqa: E402

RVE_TABLE = MACRO / "HIGH_TEMPERATURE_EFFECTIVE_CONDUCTIVITY.csv"
OUT = HERE / "results" / "macro_local_refinement"


def _atomic_npz(path: Path, **arrays):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("wb") as stream:
        np.savez_compressed(stream, **arrays)
        stream.flush()
        os.fsync(stream.fileno())
    os.replace(tmp, path)


def _case_config(label: str, dr_um: float, dz_um: float):
    return {
        "stage": 7, "case_label": label, "axisymmetric_domain_radius_m": 3.0e-3,
        "axisymmetric_domain_height_m": 6.0e-3, "Ag_volume_fraction": 0.70,
        "Ti3SiC2_volume_fraction": 0.30, "RVE_scale_for_macro_closure": "ultrafine_10um",
        "interface_resistance_m2_K_W": 0.0,
        "mesh": {"radial_local_step_m": dr_um*1e-6,
                 "axial_top_local_step_m": dz_um*1e-6,
                 "source_patch_r_m": 0.9e-3, "source_transition_r_m": 1.5e-3,
                 "source_patch_depth_m": 0.5e-3,
                 "source_transition_depth_m": 1.05e-3,
                 "far_field_step_m": 0.15e-3},
        "source": {"type": "truncated_Gaussian_surface_heat_flux",
                   "power_W": 10.0, "disk_radius_m": 0.6e-3,
                   "gaussian_radius_m": 0.25e-3,
                   "physical_arc_data_used": False},
        "time": {"initial_temperature_K": 300.0, "duration_s": 1.0e-3,
                 "dt_s": 1.0e-6},
        "bottom_contact_resistance_m2_K_W": 1.0e-5,
        "RVE_mapping_location_r_m": 0.30e-3,
        "RVE_mapping_location_z_m": 5.80e-3,
        "RVE_face_edges_m": {"ultrafine_10um": 10.0e-6, "micro_200um": 200.0e-6},
        "RVE_boundary_application": "six-face area-averaged Dirichlet T only; mapped q retained as diagnostic",
        "scope": "arbitrary numerical validation dimensions and heat input; not real arc/contact prediction",
    }


def _hash_config(config):
    digest = hashlib.sha256(json.dumps(config, sort_keys=True).encode())
    digest.update(RVE_TABLE.read_bytes())
    digest.update((PROJECT / "material_database_v2" / "material_parameters.json").read_bytes())
    return digest.hexdigest()


def _empty_maps():
    return {scale: {"temperature_K": {face: [] for face in RVE_FACES},
                    "inward_heat_flux_W_m2": {face: [] for face in RVE_FACES}}
            for scale in ("ultrafine_10um", "micro_200um")}


def _sample_maps(model, temperature, qr, qz):
    result = {}
    for scale, edge in (("ultrafine_10um", 10e-6), ("micro_200um", 200e-6)):
        tf, qf = map_macro_faces(model.r_centers, model.z_centers,
            np.asarray(temperature)[None, :, :], np.asarray(qr)[None, :, :],
            np.asarray(qz)[None, :, :], 0.30e-3, 5.80e-3, edge, quadrature_order=8)
        result[scale] = {"temperature_K": {k: float(v[0]) for k,v in tf.items()},
                         "inward_heat_flux_W_m2": {k: float(v[0]) for k,v in qf.items()}}
    return result


def _load_checkpoint(path, config_hash):
    if not path.exists():
        return None
    with np.load(path, allow_pickle=False) as data:
        if str(data["config_hash"].item()) != config_hash:
            raise RuntimeError(f"checkpoint input hash mismatch: {path}")
        return {"step": int(data["step"]), "temperature_K": data["temperature_K"].copy(),
                "times_s": data["times_s"].tolist(),
                "metrics": json.loads(str(data["metrics_json"].item())),
                "maps": json.loads(str(data["maps_json"].item())),
                "iteration_sum": int(data["iteration_sum"]),
                "max_energy_residual": float(data["max_energy_residual"]),
                "elapsed_s": float(data["elapsed_s"]),
                "peak_rss_MiB": float(data["peak_rss_MiB"])}


def _save_checkpoint(path, config_hash, state):
    _atomic_npz(path, config_hash=np.asarray(config_hash), step=np.asarray(state["step"]),
        temperature_K=state["temperature_K"], times_s=state["times_s"],
        metrics_json=np.asarray(json.dumps(state["metrics"], separators=(",", ":"))),
        maps_json=np.asarray(json.dumps(state["maps"], separators=(",", ":"))),
        iteration_sum=np.asarray(state["iteration_sum"]),
        max_energy_residual=np.asarray(state["max_energy_residual"]),
        elapsed_s=np.asarray(state["elapsed_s"]), peak_rss_MiB=np.asarray(state["peak_rss_MiB"]))


def _write_csv(path: Path, rows):
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _run_grid(label, dr_um, dz_um, materials, table, max_steps=None):
    config = _case_config(label, dr_um, dz_um)
    config_hash = _hash_config(config)
    r, z = build_local_refined_faces(3e-3, 6e-3, 0.6e-3, dr_um*1e-6, dz_um*1e-6)
    model = NonuniformAxisymmetricEnthalpyFVM(r, z, materials, table, 300.0, 0.70)
    qtop, integrated_source = model.top_disk_gaussian_flux(0.6e-3, 10.0, 0.25e-3)
    bc = {"z_high": {"type": "heat_flux", "heat_flux_in_W_m2": qtop},
          "z_low": {"type": "contact", "ambient_temperature_K": 300.0,
                    "contact_resistance_m2_K_W": 1e-5}}
    steps = int(round(1e-3/1e-6))
    if max_steps is not None:
        steps = min(steps, max_steps)
    cp = OUT / f"{label}_checkpoint.npz"
    state = _load_checkpoint(cp, config_hash)
    if state is None:
        qr, qz = model.cell_centered_heat_flux()
        maps = _empty_maps()
        for scale, face_data in _sample_maps(model, model.temperature_K, qr, qz).items():
            for group in ("temperature_K", "inward_heat_flux_W_m2"):
                for face in RVE_FACES:
                    maps[scale][group][face].append(face_data[group][face])
        state = {"step": 0, "temperature_K": model.temperature_K.copy(),
                 "times_s": [0.0], "metrics": [temperature_metrics(model)],
                 "maps": maps, "iteration_sum": 0, "max_energy_residual": 0.0,
                 "elapsed_s": 0.0, "peak_rss_MiB": 0.0}
    else:
        model.temperature_K = state["temperature_K"].copy()
        model.time_s = state["step"]*1e-6
        print(f"{label}: resume {state['step']}/{steps}", flush=True)
    start = time.perf_counter()
    for step in range(state["step"], steps):
        record = model.advance_implicit(1e-6, boundary_conditions=bc,
            max_iterations=40, tolerance=2e-9, energy_tolerance=1e-8)
        qr, qz = model.cell_centered_heat_flux()
        state["step"] = step+1
        state["temperature_K"] = model.temperature_K.copy()
        state["times_s"].append(float(record["time_s"]))
        state["metrics"].append(temperature_metrics(model))
        for scale, face_data in _sample_maps(model, model.temperature_K, qr, qz).items():
            for group in ("temperature_K", "inward_heat_flux_W_m2"):
                for face in RVE_FACES:
                    state["maps"][scale][group][face].append(face_data[group][face])
        state["iteration_sum"] += int(record["nonlinear_iterations"])
        state["max_energy_residual"] = max(state["max_energy_residual"],
                                               float(record["normalized_energy_residual"]))
        if state["step"] % 100 == 0 or state["step"] == steps:
            state["elapsed_s"] += time.perf_counter()-start
            state["peak_rss_MiB"] = max(state["peak_rss_MiB"],
                resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024.0)
            _save_checkpoint(cp, config_hash, state)
            start = time.perf_counter()
            print(f"{label}: {state['step']}/{steps}; Tmax={record['maximum_temperature_K']:.6f} K; "
                  f"max normalized energy residual={state['max_energy_residual']:.3e}", flush=True)
    for group in state["maps"].values():
        for faces in group.values():
            for face, values in faces.items():
                group_key = next(k for k,v in group.items() if v is faces)
                if len(values) != steps+1:
                    raise RuntimeError(f"incomplete macro history {group_key}/{face}")
    times = np.asarray(state["times_s"], dtype=float)
    metrics_rows = [{"time_s": t, **m} for t,m in zip(times,state["metrics"])]
    _write_csv(OUT / f"{label}_temperature_metrics.csv", metrics_rows)
    map_rows = []
    for scale, groups in state["maps"].items():
        for group, face_data in groups.items():
            units = "K" if group == "temperature_K" else "W/m^2 inward"
            for face, values in face_data.items():
                map_rows.extend({"time_s": float(t), "scale": scale, "face": face,
                                 "mode": group, "value": float(v), "units": units}
                                for t,v in zip(times,values))
    _write_csv(OUT / f"{label}_macro_rve_faces.csv", map_rows)
    _atomic_npz(OUT / f"{label}_final_field.npz", r_faces_m=r, z_faces_m=z,
                temperature_K=model.temperature_K, times_s=times)
    final_metrics = state["metrics"][-1]
    result = {"case": config, "mesh_cells": int(model.nr*model.nz),
        "radial_cells": model.nr, "axial_cells": model.nz,
        "source_integrated_power_W": integrated_source,
        "elapsed_wall_seconds": state["elapsed_s"],
        "process_peak_rss_MiB": state["peak_rss_MiB"],
        "mean_nonlinear_iterations": state["iteration_sum"]/max(state["step"],1),
        "maximum_normalized_energy_residual": state["max_energy_residual"],
        "final_time_s": float(times[-1]), "final_metrics": final_metrics,
        "checkpoint": str(cp.relative_to(HERE)),
        "completed": state["step"] == 1000}
    (OUT / f"{label}_summary.json").write_text(
        json.dumps(result, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-steps", type=int, default=None,
                        help="short diagnostic cap; default runs the full 1 ms numerical pulse")
    args = parser.parse_args()
    if not RVE_TABLE.exists():
        raise FileNotFoundError(RVE_TABLE)
    OUT.mkdir(parents=True, exist_ok=True)
    materials = PankratzMaterials(1.0)
    table = RVEConductivityTable.from_csv(RVE_TABLE, "ultrafine_10um", 0.0)
    specs = (("coarse",30.0,12.5),("mid",15.0,6.25),("fine",7.5,3.125))
    results = [_run_grid(label,dr,dz,materials,table,args.max_steps)
               for label,dr,dz in specs]
    fine, mid = results[-1], results[-2]
    gates = {}
    for metric in ("Tmax_K", "T99_K", "T99_9_K", "fixed_hotspot_mean_temperature_K"):
        a = float(mid["final_metrics"][metric]); b = float(fine["final_metrics"][metric])
        gates[metric] = {"mid_K": a, "fine_K": b, "absolute_difference_K": abs(a-b),
                         "difference_over_fine_rise_percent":
                            100.0*abs(a-b)/max(abs(b-300.0),0.1)}
    peak_converged = gates["Tmax_K"]["difference_over_fine_rise_percent"] < 3.0
    complete = all(row["completed"] for row in results)
    summary = {"stage": 7, "status": ("PASS_PEAK_GRID_CONVERGENCE" if complete and peak_converged
                 else "CHECK_PEAK_GRID_CONVERGENCE" if complete else "INCOMPLETE_SHORT_RUN"),
        "macro_grid_cases": results,
        "finest_two_grid_metrics": gates,
        "acceptance": {"Tmax_difference_over_fine_rise_percent_lt": 3.0,
                       "Tmax_is_required_gate": True,
                       "T99_T99_9_fixed_hotspot_mean_are_auxiliary": True,
                       "grid_pair": "fine vs mid; same outer domain, far-field step, source, time step, material table"},
        "mapping": {"location_r_m":0.30e-3,"location_z_m":5.80e-3,
                    "faces":"area-averaged on all six faces; inward q retained as diagnostic",
                    "matched_comparison_history":"10 um RVE face-temperature histories from fine macro grid, applied identically to both RVE scales",
                    "scale_specific_200um_history":"saved for native-scale diagnostics only"},
        "limitations":["10 W Gaussian numerical surface input is not an experimental arc",
                       "macro material closure uses the existing 10 um RVE conductivity table",
                       "no liquid flow, Marangoni force, arc pressure, or calibrated contact geometry"]}
    (OUT / "stage7_macro_summary.json").write_text(
        json.dumps(summary,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
    print(json.dumps(summary,ensure_ascii=False,indent=2))


if __name__ == "__main__":
    main()
