#!/usr/bin/env python3
"""Verify the mapped six-face thermal history on a homogeneous RVE first."""
from __future__ import annotations

import csv
import json
import os
import resource
import sys
import time
from pathlib import Path

import numpy as np

HERE=Path(__file__).resolve().parent
PROJECT=HERE.parent
ADAPTIVE=PROJECT/"adaptive_phase_change"
PHASE=PROJECT/"phase_change_validation"
SOLVER=PROJECT/"solver_optimization"
sys.path[:0]=[str(HERE),str(ADAPTIVE),str(PHASE),str(SOLVER),str(PROJECT)]
sys.path.insert(0,"/tmp/solver-opt-deps")

from implicit_enthalpy_fvm import BoundarySet  # noqa: E402
from material_database_v2.fast_materials import FastPankratzMaterials  # noqa: E402
from optimized_solver import NumbaEnthalpyFVM  # noqa: E402
from profiled_advance import advance_profiled  # noqa: E402

MACRO_CP=HERE/"results"/"macro_local_refinement"/"fine_checkpoint.npz"
OUT=HERE/"results"/"macro_local_refinement"/"homogeneous_mapping"
FACES=tuple(f"{a}_{s}" for a in "xyz" for s in ("low","high"))


def main():
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid-n",type=int,default=32)
    parser.add_argument("--max-steps",type=int,default=None)
    args=parser.parse_args()
    if not MACRO_CP.is_file():
        raise FileNotFoundError("complete the Stage 7 fine macro case first")
    with np.load(MACRO_CP,allow_pickle=False) as cp:
        time_s=cp["times_s"].copy()
        mapping=json.loads(str(cp["maps_json"].item()))
    boundary={face:mapping["ultrafine_10um"]["temperature_K"][face] for face in FACES}
    n=min(len(time_s)-1,1000)
    if args.max_steps is not None:n=min(n,args.max_steps)
    from numba import set_num_threads
    set_num_threads(4)
    material=FastPankratzMaterials(1.0)
    ag=np.full((args.grid_n,)*3,0.70,dtype=np.float64)
    edge=10e-6; spacing=edge/args.grid_n
    sim=NumbaEnthalpyFVM(ag,(spacing,)*3,materials=material,
        nonlinear_relative_tolerance=1e-5,linear_relative_tolerance=1e-8,
        maximum_nonlinear_iterations=40,maximum_linear_iterations=300)
    rows=[]; max_energy=0.0; start=time.perf_counter()
    for i in range(n):
        bc=BoundarySet(dirichlet_K={face:float(boundary[face][i+1]) for face in FACES})
        record,_=advance_profiled(sim,float(time_s[i+1]-time_s[i]),boundary=bc,
                                  linear_policy="ew_safe",fft_workers=4)
        stored=float(np.sum(sim.enthalpy_density_J_m3)*sim.volume_m3)
        residual=stored-sim.initial_stored_enthalpy_J-sim.source_energy_J+sim.boundary_energy_out_J
        scale=max(abs(stored),abs(sim.initial_stored_enthalpy_J),abs(sim.source_energy_J),
                  abs(sim.boundary_energy_out_J),1e-30)
        normalized=abs(residual)/scale;max_energy=max(max_energy,normalized)
        if (i+1)%100==0 or i+1==n:
            rows.append({"time_s":float(time_s[i+1]),"Tmax_K":float(np.max(sim.temperature_K)),
                "Tmin_K":float(np.min(sim.temperature_K)),"Tmean_K":float(np.mean(sim.temperature_K)),
                "nonlinear_iterations":int(record["nonlinear_iterations"]),
                "pcg_iterations":int(record["pcg_iterations_total"]),
                "normalized_energy_balance_residual":normalized})
    OUT.mkdir(parents=True,exist_ok=True)
    with (OUT/"homogeneous_mapping_history.csv").open("w",newline="",encoding="utf-8") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n");writer.writeheader();writer.writerows(rows)
    final_scale=max(abs(stored),abs(sim.initial_stored_enthalpy_J),abs(sim.source_energy_J),
                    abs(sim.boundary_energy_out_J),1e-30)
    final_normalized=abs(residual)/final_scale
    summary={"status":"HOMOGENEOUS_MAPPING_PASS" if n==1000 and final_normalized<1e-4 else "CHECK",
        "homogeneous_material":"uniform Ag volume fraction 0.70 with Pankratz v2 enthalpy and conductivity",
        "grid_shape":list(sim.shape),"edge_m":edge,"time_steps":n,"dt_macro_s":1e-6,
        "physical_time_s":sim.time_s,"six_face_temperature_histories":"same area-averaged ultrafine-10um fine-macro histories later used for both morphology cases",
        "mapped_heat_flux_applied":False,"final_Tmax_K":float(np.max(sim.temperature_K)),
        "final_Tmin_K":float(np.min(sim.temperature_K)),"energy_residual_J":float(residual),
        "final_normalized_energy_balance_residual":final_normalized,
        "maximum_intermediate_normalized_energy_balance_residual":max_energy,
        "stored_enthalpy_J":stored,"initial_stored_enthalpy_J":sim.initial_stored_enthalpy_J,
        "boundary_energy_out_J":sim.boundary_energy_out_J,"source_energy_J":sim.source_energy_J,
        "elapsed_wall_seconds":time.perf_counter()-start,
        "process_peak_rss_MiB":resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024.0,
        "scope":"mapping/solver handoff check only; not a dual-phase geometry result or real arc prediction"}
    (OUT/"homogeneous_mapping_summary.json").write_text(json.dumps(summary,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
    print(json.dumps(summary,indent=2,ensure_ascii=False))


if __name__=="__main__":main()
