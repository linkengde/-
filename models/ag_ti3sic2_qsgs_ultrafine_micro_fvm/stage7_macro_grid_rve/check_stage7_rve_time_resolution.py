#!/usr/bin/env python3
"""Compare 1 us steps with one interpolated 10 us step on both 100^3 RVEs."""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

HERE=Path(__file__).resolve().parent
PROJECT=HERE.parent
sys.path[:0]=[str(HERE),str(PROJECT/"adaptive_phase_change"),
    str(PROJECT/"phase_change_validation"),str(PROJECT/"solver_optimization"),str(PROJECT)]
sys.path.insert(0,"/tmp/solver-opt-deps")

from material_database_v2.fast_materials import FastPankratzMaterials  # noqa: E402
from optimized_solver import NumbaEnthalpyFVM  # noqa: E402
from run_stage7_rve_pair import (  # noqa: E402
    FACES, GEOMETRIES, MACRO_FINE, _advance_macro_interval, _load_ag,
)


def _energy(sim):
    stored=float(np.sum(sim.enthalpy_density_J_m3)*sim.volume_m3)
    residual=stored-sim.initial_stored_enthalpy_J-sim.source_energy_J+sim.boundary_energy_out_J
    scale=max(abs(stored),abs(sim.initial_stored_enthalpy_J),abs(sim.source_energy_J),
              abs(sim.boundary_energy_out_J),1e-30)
    return residual,abs(residual)/scale


def main():
    import argparse
    from numba import set_num_threads
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid-n",type=int,default=100)
    parser.add_argument("--interval-us",type=int,default=10)
    args=parser.parse_args()
    set_num_threads(4)
    with np.load(MACRO_FINE,allow_pickle=False) as data:
        times=data["times_s"].copy()
        maps=json.loads(str(data["maps_json"].item()))
    count=args.interval_us
    results=[]
    material=FastPankratzMaterials(1.0)
    for scale,edge in (("ultrafine_10um",10e-6),("micro_200um",200e-6)):
        ag,source_edge,_=_load_ag(GEOMETRIES[scale])
        if args.grid_n!=100:
            # This focused temporal test uses the conservative shape already
            # returned by _load_ag; alternative sizes are intentionally blocked.
            raise ValueError("time-step comparison is fixed at the planned 100^3 local grid")
        start={f:float(maps["ultrafine_10um"]["temperature_K"][f][0]) for f in FACES}
        end={f:float(maps["ultrafine_10um"]["temperature_K"][f][count]) for f in FACES}
        baseline=NumbaEnthalpyFVM(ag,(edge/100,)*3,materials=material,
            nonlinear_relative_tolerance=1e-5,linear_relative_tolerance=1e-8,
            maximum_nonlinear_iterations=40,maximum_linear_iterations=300)
        coarse=NumbaEnthalpyFVM(ag,(edge/100,)*3,materials=material,
            nonlinear_relative_tolerance=1e-5,linear_relative_tolerance=1e-8,
            maximum_nonlinear_iterations=40,maximum_linear_iterations=300)
        started=time.perf_counter()
        for i in range(count):
            left={f:float(maps["ultrafine_10um"]["temperature_K"][f][i]) for f in FACES}
            right={f:float(maps["ultrafine_10um"]["temperature_K"][f][i+1]) for f in FACES}
            _advance_macro_interval(baseline,float(times[i]),float(times[i+1]),left,right)
        _advance_macro_interval(coarse,float(times[0]),float(times[count]),start,end)
        delta=coarse.temperature_K-baseline.temperature_K
        liq_b=np.asarray(baseline.materials.liquid_fraction(baseline.temperature_K))
        liq_c=np.asarray(coarse.materials.liquid_fraction(coarse.temperature_K))
        ebase=_energy(baseline);ecoarse=_energy(coarse)
        results.append({"scale":scale,"shape":list(ag.shape),"interval_s":float(times[count]-times[0]),
            "fine_step_count":count,"coarse_step_count":1,
            "temperature_max_abs_difference_K":float(np.max(np.abs(delta))),
            "temperature_rms_difference_K":float(np.sqrt(np.mean(delta**2))),
            "baseline_Tmax_K":float(np.max(baseline.temperature_K)),
            "coarse_Tmax_K":float(np.max(coarse.temperature_K)),
            "Ag_weighted_liquid_fraction_baseline":float(np.sum(ag*liq_b)/np.sum(ag)),
            "Ag_weighted_liquid_fraction_coarse":float(np.sum(ag*liq_c)/np.sum(ag)),
            "baseline_energy_residual_J":ebase[0],"baseline_final_normalized_energy_residual":ebase[1],
            "coarse_energy_residual_J":ecoarse[0],"coarse_final_normalized_energy_residual":ecoarse[1],
            "elapsed_wall_seconds":time.perf_counter()-started})
        print(f"{scale}: max |dT|={results[-1]['temperature_max_abs_difference_K']:.6g} K; "
              f"elapsed={results[-1]['elapsed_wall_seconds']:.1f} s",flush=True)
    report={"status":"PASS" if max(r["temperature_max_abs_difference_K"] for r in results)<0.05
            and max(max(r["baseline_final_normalized_energy_residual"],r["coarse_final_normalized_energy_residual"]) for r in results)<1e-4 else "CHECK",
        "comparison":"100^3 conservative QGS remap; full 1 us macro boundary samples vs one linear-endpoint 10 us backward-Euler interval at startup",
        "temperature_gate_K":0.05,"energy_gate_final_normalized":1e-4,
        "interpretation":"This only validates the early smooth-boundary interval and does not by itself prove a full-history 10 us time-step convergence.",
        "cases":results}
    out=HERE/"results"/"macro_local_refinement"/"rve_time_resolution_check.json"
    out.write_text(json.dumps(report,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
    print(json.dumps(report,indent=2,ensure_ascii=False))


if __name__=="__main__":main()
