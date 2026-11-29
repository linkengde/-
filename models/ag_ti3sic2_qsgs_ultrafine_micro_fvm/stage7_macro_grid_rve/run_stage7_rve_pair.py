#!/usr/bin/env python3
"""Apply one identical macro-derived six-face temperature history to two RVEs."""
from __future__ import annotations

import argparse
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
PHASE = PROJECT / "phase_change_validation"
ADAPTIVE = PROJECT / "adaptive_phase_change"
SOLVER = PROJECT / "solver_optimization"
MACRO = PROJECT / "macroscopic_contact"
sys.path[:0] = [str(HERE), str(ADAPTIVE), str(PHASE), str(SOLVER), str(PROJECT), str(MACRO)]
sys.path.insert(0, "/tmp/solver-opt-deps")

from implicit_enthalpy_fvm import BoundarySet  # noqa: E402
from material_database_v2.fast_materials import FastPankratzMaterials  # noqa: E402
from optimized_solver import NumbaEnthalpyFVM  # noqa: E402
from profiled_advance import advance_profiled  # noqa: E402

GEOMETRIES = {
    "ultrafine_10um": PROJECT / "ultrafine_500nm" / "fvm_inputs" / "qsgs_seed_1105_fvm.npz",
    "micro_200um": PROJECT / "micro_10um" / "fvm_inputs" / "qsgs_seed_1105_fvm.npz",
}
MACRO_FINE = HERE / "results" / "macro_local_refinement" / "fine_checkpoint.npz"
OUT = HERE / "results" / "macro_local_refinement" / "matched_rve_pair"
FACES = tuple(f"{a}_{s}" for a in "xyz" for s in ("low", "high"))


def _atomic_npz(path, **arrays):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("wb") as stream:
        np.savez_compressed(stream, **arrays)
        stream.flush()
        os.fsync(stream.fileno())
    os.replace(tmp, path)


def _remap_fraction_conservative(field, target_n):
    """Separable sparse overlap remap; each target cell touches <=2 source cells here."""
    from scipy.sparse import csr_matrix
    value=np.asarray(field,dtype=np.float64).copy()
    for axis,n_source in enumerate(value.shape):
        rows=[];cols=[];data=[]
        for j in range(target_n):
            lo_t,hi_t=j/target_n,(j+1)/target_n
            first=max(0,int(np.floor(lo_t*n_source)))
            last=min(n_source-1,int(np.ceil(hi_t*n_source)-1))
            for i in range(first,last+1):
                overlap=max(0.0,min(hi_t,(i+1)/n_source)-max(lo_t,i/n_source))
                if overlap:
                    rows.append(j);cols.append(i);data.append(overlap*target_n)
        matrix=csr_matrix((data,(rows,cols)),shape=(target_n,n_source))
        moved=np.moveaxis(value,axis,0)
        remapped=matrix @ moved.reshape(n_source,-1)
        value=np.moveaxis(np.asarray(remapped).reshape((target_n,)+moved.shape[1:]),0,axis)
    # Remove only floating-point overshoot from convex overlap averages.
    return np.ascontiguousarray(np.clip(value,0.0,1.0))


def _config_hash(scale, edge, boundary, macro_checkpoint, geometry_path, macro_stride_us):
    h = hashlib.sha256()
    h.update(json.dumps({"scale": scale, "edge_m": edge, "n": 100,
                         "seed": 1105, "local_macro_stride_us": macro_stride_us,
                         "boundary_mode": "six-face Dirichlet temperature only",
                         "solver": "NumbaEnthalpyFVM with EW-safe PCG; nonlinear residual tolerance 1e-5",
                         "diagnostic_interval_steps":10,
                         "macro_face_temperature_history": boundary},
                        sort_keys=True, separators=(",", ":")).encode())
    h.update(macro_checkpoint.read_bytes())
    h.update(geometry_path.read_bytes())
    h.update((PROJECT / "material_database_v2" / "material_parameters.json").read_bytes())
    return h.hexdigest()


def _interface_flux_metrics(sim):
    ag = sim.ag_fraction
    phase = ag >= 0.5
    temperature = sim.temperature_K
    conductivity = sim.materials.conductivity_W_m_K(temperature, ag)
    samples = []
    for axis in range(3):
        lo = [slice(None)]*3; hi = [slice(None)]*3
        lo[axis] = slice(None,-1); hi[axis] = slice(1,None)
        lo, hi = tuple(lo), tuple(hi)
        crossing = phase[lo] != phase[hi]
        if not np.any(crossing):
            continue
        kl, kh = conductivity[lo][crossing], conductivity[hi][crossing]
        harmonic = 2.0*kl*kh/np.maximum(kl+kh,1e-30)
        distance = float(sim.spacing_m[axis])
        q = harmonic*np.abs(temperature[hi][crossing]-temperature[lo][crossing])/distance
        samples.append(q)
    if not samples:
        return {"interface_face_count": 0, "mean_interface_heat_flux_W_m2": 0.0,
                "max_interface_heat_flux_W_m2": 0.0,
                "definition": "ideal-contact harmonic-k flux across neighboring cell labels split at Ag fraction 0.5"}
    values = np.concatenate(samples)
    return {"interface_face_count": int(values.size),
            "mean_interface_heat_flux_W_m2": float(np.mean(values)),
            "max_interface_heat_flux_W_m2": float(np.max(values)),
            "definition": "ideal-contact harmonic-k flux across neighboring cell labels split at Ag fraction 0.5"}


def _metrics(sim, interface=False, detailed=True):
    t = sim.temperature_K
    result = {"Tmax_K": float(np.max(t))}
    if detailed:
        liquid = np.asarray(sim.materials.liquid_fraction(t), dtype=float)
        active_ag = sim.ag_fraction > 1e-12
        ag_sum = max(float(np.sum(sim.ag_fraction)), 1e-30)
        result.update({"T99_K":float(np.quantile(t,0.99)),
              "T99_9_K":float(np.quantile(t,0.999)),
              "Ag_max_liquid_fraction":float(np.max(liquid[active_ag],initial=0.0)),
              "Ag_weighted_bulk_liquid_fraction":float(np.sum(sim.ag_fraction*liquid)/ag_sum),
              "Ag_liquid_volume_m3":float(np.sum(sim.ag_fraction*liquid)*sim.volume_m3)})
    if interface:
        result.update(_interface_flux_metrics(sim))
    return result


def _load_state(path, config_hash):
    if not path.exists():
        return None
    with np.load(path, allow_pickle=False) as data:
        if str(data["config_hash"].item()) != config_hash:
            raise RuntimeError(f"RVE checkpoint configuration mismatch: {path}")
        return {"step": int(data["step"]), "temperature_K": data["temperature_K"].copy(),
                "series": json.loads(str(data["series_json"].item())),
                "elapsed_s": float(data["elapsed_s"]),
                "peak_rss_MiB": float(data["peak_rss_MiB"]),
                "source_energy_J":float(data["source_energy_J"]),
                "boundary_energy_out_J":float(data["boundary_energy_out_J"]),
                "initial_stored_enthalpy_J":float(data["initial_stored_enthalpy_J"]),
                "max_normalized_energy_balance_residual":float(data["max_normalized_energy_balance_residual"])}


def _save_state(path, config_hash, state):
    _atomic_npz(path, config_hash=np.asarray(config_hash), step=np.asarray(state["step"]),
        temperature_K=state["temperature_K"],
        series_json=np.asarray(json.dumps(state["series"], separators=(",", ":"))),
        elapsed_s=np.asarray(state["elapsed_s"]), peak_rss_MiB=np.asarray(state["peak_rss_MiB"]),
        source_energy_J=np.asarray(state["source_energy_J"]),
        boundary_energy_out_J=np.asarray(state["boundary_energy_out_J"]),
        initial_stored_enthalpy_J=np.asarray(state["initial_stored_enthalpy_J"]),
        max_normalized_energy_balance_residual=np.asarray(state["max_normalized_energy_balance_residual"]))


def _advance_macro_interval(sim, t0, t1, start_values, end_values):
    """Retry a hard macro interval with linear substepping if Newton stalls."""
    snapshot = {
        "temperature_K": sim.temperature_K.copy(),
        "enthalpy_density_J_m3": sim.enthalpy_density_J_m3.copy(),
        "time_s": sim.time_s, "source_energy_J": sim.source_energy_J,
        "boundary_energy_out_J": sim.boundary_energy_out_J,
        "step_count": sim.step_count,
    }
    last_error = None
    for depth in range(7):
        sim.temperature_K[...] = snapshot["temperature_K"]
        sim.enthalpy_density_J_m3[...] = snapshot["enthalpy_density_J_m3"]
        for key in ("time_s", "source_energy_J", "boundary_energy_out_J", "step_count"):
            setattr(sim,key,snapshot[key])
        nsub=1 << depth
        iterations=pcg=0
        try:
            for sub in range(nsub):
                fraction=(sub+1)/nsub
                bc=BoundarySet(dirichlet_K={face:
                    float(start_values[face]+fraction*(end_values[face]-start_values[face]))
                    for face in FACES})
                record,_=advance_profiled(sim,(t1-t0)/nsub,boundary=bc,
                    linear_policy="ew_safe",fft_workers=4)
                iterations+=int(record["nonlinear_iterations"])
                pcg+=int(record["pcg_iterations_total"])
            return {"nonlinear_iterations":iterations,"pcg_iterations_total":pcg,
                    "substeps":nsub,"retry_depth":depth,
                    "relative_residual":float(record["nonlinear_relative_residual"])}
        except RuntimeError as exc:
            last_error=exc
    sim.temperature_K[...] = snapshot["temperature_K"]
    sim.enthalpy_density_J_m3[...] = snapshot["enthalpy_density_J_m3"]
    for key in ("time_s", "source_energy_J", "boundary_energy_out_J", "step_count"):
        setattr(sim,key,snapshot[key])
    raise RuntimeError(f"macro interval {t0:g}–{t1:g} s failed after 64 substeps: {last_error}")


def _load_ag(path):
    with np.load(path, allow_pickle=False) as data:
        ag = np.asarray(data["ag_fraction"], dtype=np.float64)
        size = np.asarray(data["size_m"], dtype=float)
        seed = int(np.asarray(data["seed"]).item())
    if ag.shape != (150,150,150) or seed != 1105 or not np.allclose(size, size[0]):
        raise ValueError(f"unexpected QGS geometry metadata in {path}")
    if abs(float(np.mean(ag))-0.70) > 1e-12:
        raise ValueError(f"input Ag fraction is not 70 percent: {np.mean(ag)}")
    remapped = _remap_fraction_conservative(ag,100)
    if abs(float(np.mean(remapped))-0.70) > 1e-12:
        raise RuntimeError("conservative remap changed mean Ag fraction")
    return remapped, float(size[0]), {"source_shape":list(ag.shape),"target_shape":list(remapped.shape),
        "seed":seed,"Ag_volume_fraction_source":float(np.mean(ag)),
        "Ag_volume_fraction_target":float(np.mean(remapped)),
        "remap":"separable finite-volume overlap-weighted conservative averaging"}


def _run_scale(scale, edge, ag, native_boundary, matched_boundary, macro_times,
               materials, max_steps=None, macro_stride_us=10):
    # The controlled cross-scale experiment applies the ultrafine macro-derived
    # boundary to both RVEs. Native 200 um averages are archived separately.
    boundary_history = matched_boundary
    full_steps = len(macro_times)-1
    steps = full_steps
    if max_steps is not None:
        steps = min(steps,max_steps)
    if steps < 1:
        raise RuntimeError("macro boundary history needs at least one interval")
    config_hash = _config_hash(scale,edge,boundary_history,MACRO_FINE,GEOMETRIES[scale],macro_stride_us)
    case_dir = OUT / scale
    checkpoint = case_dir / "checkpoint.npz"
    spacing = edge/100
    sim = NumbaEnthalpyFVM(ag,(spacing,)*3,materials=materials,
        nonlinear_relative_tolerance=1e-5,linear_relative_tolerance=1e-8,
        maximum_nonlinear_iterations=40,maximum_linear_iterations=300)
    state = _load_state(checkpoint,config_hash)
    if state is None:
        state = {"step":0,"temperature_K":sim.temperature_K.copy(),
                 "series":[{"time_s":float(macro_times[0]),**_metrics(sim,True)}],
                 "elapsed_s":0.0,"peak_rss_MiB":0.0,
                 "source_energy_J":sim.source_energy_J,
                 "boundary_energy_out_J":sim.boundary_energy_out_J,
                 "initial_stored_enthalpy_J":sim.initial_stored_enthalpy_J,
                 "max_normalized_energy_balance_residual":0.0}
    else:
        if state["step"]>steps:
            raise RuntimeError(f"checkpoint step {state['step']} exceeds requested run target {steps}")
        sim.temperature_K = state["temperature_K"].copy()
        sim.enthalpy_density_J_m3 = sim.materials.enthalpy_density_J_m3(sim.temperature_K,sim.ag_fraction)
        sim.time_s = float(macro_times[state["step"]])
        sim.step_count = state["step"]
        sim.source_energy_J = state["source_energy_J"]
        sim.boundary_energy_out_J = state["boundary_energy_out_J"]
        sim.initial_stored_enthalpy_J = state["initial_stored_enthalpy_J"]
        print(f"{scale}: resume {state['step']}/{steps}",flush=True)
    start=time.perf_counter()
    for index in range(state["step"],steps):
        start_values={face:float(boundary_history[face][index]) for face in FACES}
        end_values={face:float(boundary_history[face][index+1]) for face in FACES}
        interval_record=_advance_macro_interval(sim,float(macro_times[index]),
            float(macro_times[index+1]),start_values,end_values)
        state["step"]=index+1
        sim.time_s=float(macro_times[index+1])
        detailed=(state["step"]%10==0 or state["step"]==steps)
        sample = _metrics(sim,interface=detailed,detailed=detailed)
        sample["time_s"]=float(macro_times[index+1])
        sample["nonlinear_iterations"]=interval_record["nonlinear_iterations"]
        sample["cg_iterations"]=interval_record["pcg_iterations_total"]
        sample["substeps"]=interval_record["substeps"]
        sample["retry_depth"]=interval_record["retry_depth"]
        state["series"].append(sample)
        state["temperature_K"]=sim.temperature_K.copy()
        state["source_energy_J"]=sim.source_energy_J
        state["boundary_energy_out_J"]=sim.boundary_energy_out_J
        stored=float(np.sum(sim.enthalpy_density_J_m3)*sim.volume_m3)
        energy_resid=stored-sim.initial_stored_enthalpy_J-sim.source_energy_J+sim.boundary_energy_out_J
        energy_scale=max(abs(stored),abs(sim.initial_stored_enthalpy_J),abs(sim.source_energy_J),
                         abs(sim.boundary_energy_out_J),1e-30)
        state["max_normalized_energy_balance_residual"]=max(
            state["max_normalized_energy_balance_residual"],abs(energy_resid)/energy_scale)
        if state["step"]%10==0 or state["step"]==steps:
            state["elapsed_s"] += time.perf_counter()-start
            state["peak_rss_MiB"]=max(state["peak_rss_MiB"],resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024.0)
            _save_state(checkpoint,config_hash,state)
            start=time.perf_counter()
            print(f"{scale}: {state['step']}/{steps} steps, t={sim.time_s:.6g} s, "
                  f"Tmax={np.max(sim.temperature_K):.6f} K, Ag-liquid={sample['Ag_weighted_bulk_liquid_fraction']:.3e}",flush=True)
    # Connected molten Ag uses six-neighbor face connectivity; retained as a
    # geometry diagnostic and is zero when no appreciable Ag liquid exists.
    from scipy import ndimage
    liquid = np.asarray(sim.materials.liquid_fraction(sim.temperature_K)) > 1e-6
    liquid_ag = liquid & (sim.ag_fraction > 0.5)
    labels,count=ndimage.label(liquid_ag,structure=ndimage.generate_binary_structure(3,1))
    counts=np.bincount(labels.ravel())[1:] if count else np.zeros(0,dtype=int)
    largest=int(np.max(counts,initial=0))
    last=_metrics(sim,True)
    stored=float(np.sum(sim.enthalpy_density_J_m3)*sim.volume_m3)
    energy_residual=stored-sim.initial_stored_enthalpy_J-sim.source_energy_J+sim.boundary_energy_out_J
    energy_scale=max(abs(stored),abs(sim.initial_stored_enthalpy_J),abs(sim.source_energy_J),
                     abs(sim.boundary_energy_out_J),1e-30)
    summary={"scale":scale,"physical_edge_m":edge,"grid_shape":list(sim.shape),
        "spacing_m":spacing,"completed_steps":state["step"],"requested_steps":full_steps,
        "run_target_steps":steps,"completed_full_history":state["step"]==full_steps,
        "physical_time_s":float(sim.time_s),"elapsed_wall_seconds":state["elapsed_s"],
        "process_peak_rss_MiB":state["peak_rss_MiB"],"final_metrics":last,
        "energy_balance_residual_J":energy_residual,
        "normalized_energy_balance_residual":abs(energy_residual)/energy_scale,
        "final_normalized_energy_balance_residual":abs(energy_residual)/energy_scale,
        "maximum_intermediate_normalized_energy_balance_residual":state["max_normalized_energy_balance_residual"],
        "stored_enthalpy_J":stored,"initial_stored_enthalpy_J":sim.initial_stored_enthalpy_J,
        "boundary_energy_out_J":sim.boundary_energy_out_J,"source_energy_J":sim.source_energy_J,
        "largest_6_connected_liquid_Ag_cell_count":largest,
        "largest_6_connected_liquid_Ag_volume_m3":largest*sim.volume_m3,
        "matched_boundary_source":"ultrafine_10um RVE face history from fine macro mesh",
        "native_boundary_diagnostic_available":native_boundary is not None,
        "native_scale_history_used_as_BC":False,
        "BC_mode":"all six faces prescribed area-averaged temperature; q histories are not applied",
        "interface_flux_definition":"ideal-contact harmonic conductivity flux across neighboring cells split at Ag fraction 0.5; not an independently calibrated interface law",
        "configuration_sha256":config_hash}
    case_dir.mkdir(parents=True,exist_ok=True)
    (case_dir/"summary.json").write_text(json.dumps(summary,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
    _atomic_npz(case_dir/"final_field.npz",ag_fraction=sim.ag_fraction,
        temperature_K=sim.temperature_K,liquid_fraction=sim.materials.liquid_fraction(sim.temperature_K))
    # One row per accepted timestep (interface flux is sampled every 10 steps).
    import csv
    keys=sorted({k for row in state["series"] for k in row})
    with (case_dir/"history.csv").open("w",newline="",encoding="utf-8") as f:
        writer=csv.DictWriter(f,fieldnames=keys,lineterminator="\n");writer.writeheader();writer.writerows(state["series"])
    return summary


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-steps",type=int,default=None,
                        help="short smoke cap; default follows the macro 1 ms history")
    parser.add_argument("--macro-stride-us",type=int,default=10,
                        help="sample the 1 us macro history every N intervals; default 10")
    args=parser.parse_args()
    if not MACRO_FINE.exists():
        raise FileNotFoundError("run_stage7_macro.py to completion before the paired RVE run")
    with np.load(MACRO_FINE,allow_pickle=False) as data:
        full_macro_times=data["times_s"].copy()
        state=json.loads(str(data["maps_json"].item()))
    stride=int(args.macro_stride_us)
    if stride<1:
        raise ValueError("macro stride must be positive")
    sample_indices=np.arange(0,len(full_macro_times),stride,dtype=int)
    if sample_indices[-1]!=len(full_macro_times)-1:
        sample_indices=np.r_[sample_indices,len(full_macro_times)-1]
    macro_times=full_macro_times[sample_indices]
    if not np.all(np.diff(macro_times)>0):
        raise ValueError("macro boundary times must increase strictly")
    # Match the physical history across the two scales. T is applied; mapped q
    # remains in the macro archive as a separate diagnostic quantity.
    matched={face:[state["ultrafine_10um"]["temperature_K"][face][i] for i in sample_indices]
             for face in FACES}
    native_micro={face:[state["micro_200um"]["temperature_K"][face][i] for i in sample_indices]
                  for face in FACES}
    all_results=[]
    from numba import set_num_threads
    set_num_threads(4)
    materials=FastPankratzMaterials(1.0)
    for scale,edge in (("ultrafine_10um",10e-6),("micro_200um",200e-6)):
        ag,source_edge,geom=_load_ag(GEOMETRIES[scale])
        if not np.isclose(source_edge,edge,rtol=0,atol=1e-15):
            raise ValueError(f"geometry size mismatch for {scale}: {source_edge:g} m")
        print(f"{scale}: source Ag={geom['Ag_volume_fraction_source']:.6f}; remapped Ag={geom['Ag_volume_fraction_target']:.6f}; grid=100^3",flush=True)
        native=native_micro if scale=="micro_200um" else matched
        all_results.append(_run_scale(scale,edge,ag,native,matched,macro_times,materials,
                                      args.max_steps,stride))
    liquid_any=any(r["final_metrics"]["Ag_weighted_bulk_liquid_fraction"]>0 for r in all_results)
    complete=all(r["completed_full_history"] for r in all_results)
    energy_ok=max(r["final_normalized_energy_balance_residual"] for r in all_results)<1e-4
    report={"stage":7,"status":"PAIRED_RVE_BOUNDARY_HISTORY_COMPLETE" if complete and energy_ok else "INCOMPLETE_SHORT_RUN" if not complete else "CHECK_PAIRED_RVE_ENERGY",
        "matched_physical_history":"identical six scalar face-temperature histories extracted from fine macro grid, center r=0.30 mm,z=5.80 mm; piecewise-linear interpolation between sampled macro times",
        "macro_history_source_dt_s":float(full_macro_times[1]-full_macro_times[0]),
        "local_macro_stride_us":stride,
        "local_time_step_s":float(macro_times[1]-macro_times[0]),
        "temperature_vs_flux":"six-face Dirichlet temperature is active; corresponding inward heat flux is retained for audit but not applied concurrently",
        "rve_cases":all_results,
        "energy_balance_gate":{"final_cumulative_normalized_residual_lt":1e-4,"passed":energy_ok},
        "time_step_limitation":"A 10 us vs 1 us startup interval comparison passed; this does not establish full-history time-step convergence.",
        "liquid_present_under_numerical_10W_case":liquid_any,
        "interpretation":"results are controlled numerical scale comparisons, not calibrated arc melting/welding predictions"}
    OUT.mkdir(parents=True,exist_ok=True)
    (OUT/"matched_rve_pair_summary.json").write_text(json.dumps(report,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
    print(json.dumps(report,indent=2,ensure_ascii=False))


if __name__=="__main__":
    main()
