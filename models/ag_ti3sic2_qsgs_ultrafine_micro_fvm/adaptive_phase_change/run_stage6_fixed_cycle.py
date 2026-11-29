#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""用固定步长从初始固态完成Pankratz-v2加热并冷却至Ag全局凝固。"""
from __future__ import annotations

import argparse
import json
import resource
import sys
import time
from pathlib import Path

import numpy as np

HERE=Path(__file__).resolve().parent
PROJECT=HERE.parent
PHASE=PROJECT/"phase_change_validation"; SOLVER=PROJECT/"solver_optimization"
sys.path[:0]=[str(HERE),str(SOLVER),str(PHASE),str(PROJECT),"/tmp/solver-opt-deps"]
from implicit_enthalpy_fvm import BoundarySet
from material_database_v2.fast_materials import FastPankratzMaterials
from phase_change_validation.material_model import CONFIG
from optimized_solver import NumbaEnthalpyFVM
from profiled_advance import advance_profiled
from run_3d_phase_change import load_seed_ag,make_ag_fraction
from source_integration import fixed_qsgs_source_across_grids


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n",type=int,choices=(50,100),default=100)
    p.add_argument("--dt-s",type=float,
                   help="兼容简写：加热和冷却使用相同名义步长")
    p.add_argument("--heat-dt-s",type=float,
                   help="加热名义步长；正式Stage 5配对基准为50 ps")
    p.add_argument("--cool-dt-s",type=float,
                   help="冷却名义步长；正式Stage 5配对基准为50 ns")
    p.add_argument("--label",required=True)
    p.add_argument("--wall-limit-s",type=float,default=1800.0)
    p.add_argument("--resume",action="store_true",
                   help="从同标签下最近一次保存的焓场和接受步记录继续")
    a=p.parse_args()
    if a.dt_s is not None and (a.heat_dt_s is not None or a.cool_dt_s is not None):
        p.error("use --dt-s or the paired --heat-dt-s/--cool-dt-s options, not both")
    heat_dt_s=a.heat_dt_s if a.heat_dt_s is not None else a.dt_s
    cool_dt_s=a.cool_dt_s if a.cool_dt_s is not None else a.dt_s
    if heat_dt_s is None or cool_dt_s is None or heat_dt_s<=0 or cool_dt_s<=0:
        p.error("provide positive --dt-s or both positive --heat-dt-s and --cool-dt-s")
    from numba import set_num_threads
    set_num_threads(4)
    n=a.n; heat=CONFIG["numerical_heating_test"]
    edge=float(CONFIG["domain_edge_m"]["ultrafine_500nm"]); dx=edge/n
    seed=load_seed_ag()
    ag=np.ascontiguousarray(make_ag_fraction("bicontinuous_qsgs_seed1105",n,seed))
    source,source_metrics=fixed_qsgs_source_across_grids(seed,edge,n,
        float(heat["source_rate_W_m3_at_10um"]),
        float(heat["source_region_radius_fraction_of_edge"])*edge)
    heat_end=float(heat["heat_duration_s_at_10um"])
    cool_end=heat_end+float(heat["cool_duration_s_at_10um"])
    materials=FastPankratzMaterials(1.0,profile=True)
    sim=NumbaEnthalpyFVM(ag,(dx,)*3,materials=materials,initial_temperature_K=300.0,
                         nonlinear_relative_tolerance=1e-8,linear_relative_tolerance=1e-8,
                         maximum_nonlinear_iterations=48,maximum_linear_iterations=400)
    sink=BoundarySet(dirichlet_K={f"{axis}_{side}":300.0 for axis in "xyz" for side in ("low","high")})
    case_dir=HERE/"results"/"stage6_fixed_cycles"/f"{a.label}_n{n}"
    case_dir.mkdir(parents=True,exist_ok=True)
    records=[]; previous_wall_seconds=0.0; stop="requested_time_limit"
    first_melt=None; event_bulk={1e-4:None,1e-6:None,1e-8:None}; freeze_event=None
    event_bulk_brackets={};freeze_bracket=None;previous_bulk=None;previous_max_liquid=None
    if a.resume:
        summary_path=case_dir/"summary.json"
        meta_path=case_dir/"checkpoint_meta.json"
        state_path=case_dir/"final_state.npz"
        steps_path=case_dir/"accepted_steps.json"
        if not (summary_path.is_file() and state_path.is_file() and steps_path.is_file()):
            raise FileNotFoundError("resume needs summary.json, final_state.npz, and accepted_steps.json")
        prior_path=meta_path if meta_path.is_file() else summary_path
        prior=json.loads(prior_path.read_text(encoding="utf-8"))
        if prior.get("status") == "COMPLETE_TO_FREEZE":
            raise ValueError("refusing to resume a cycle that is already complete")
        prior_heat=prior.get("requested_heat_dt_s",prior.get("requested_fixed_dt_s",-1.0))
        prior_cool=prior.get("requested_cool_dt_s",prior.get("requested_fixed_dt_s",-1.0))
        if prior.get("resolution") != n or not np.isclose(
                prior_heat, heat_dt_s, rtol=0.0, atol=1.0e-24) or not np.isclose(
                prior_cool, cool_dt_s, rtol=0.0, atol=1.0e-24):
            raise ValueError("resume resolution or nominal dt does not match the saved run")
        records=json.loads(steps_path.read_text(encoding="utf-8"))
        with np.load(state_path) as saved:
            temperature=np.ascontiguousarray(saved["temperature_K"])
            saved_ag=np.asarray(saved["ag_fraction"])
            if not np.array_equal(saved_ag,ag):
                raise ValueError("resume checkpoint Ag geometry differs from seed1105 source geometry")
            sim.temperature_K[...] = temperature
            # Stage 5 uses a single-valued regularized H(T) relation; rebuilding
            # it from the saved T reproduces the accepted enthalpy state.
            sim.enthalpy_density_J_m3[...] = materials.enthalpy_density_J_m3(temperature,ag)
            sim.time_s=float(saved["time_s"])
        sim.source_energy_J=float(prior["source_energy_J"])
        sim.boundary_energy_out_J=float(prior["boundary_energy_out_J"])
        sim.step_count=len(records)
        previous_wall_seconds=float(prior.get("wall_seconds",0.0))
        first_melt=prior.get("first_melt_time_s")
        event_bulk={float(k):v for k,v in prior.get("bulk_freeze_threshold_times_s",{}).items()}
        event_bulk_brackets=prior.get("bulk_freeze_event_brackets",{})
        freeze_event=prior.get("complete_freeze_time_s")
        freeze_bracket=prior.get("complete_freeze_event_bracket")
        if records:
            previous_bulk=records[-1]["Ag_bulk_liquid_fraction"]
            previous_max_liquid=records[-1]["Ag_max_liquid_fraction"]
        rebuilt=float(np.sum(sim.enthalpy_density_J_m3)*sim.volume_m3
                      -sim.initial_stored_enthalpy_J-sim.source_energy_J
                      +sim.boundary_energy_out_J)
        if abs(rebuilt)/max(abs(sim.source_energy_J),abs(sim.boundary_energy_out_J),1e-30)>1.0e-7:
            raise ValueError("rebuilt resume state fails the cumulative energy check")
    started=time.perf_counter()
    while sim.time_s < cool_end-max(1e-18,cool_end*1e-14):
        if time.perf_counter()-started>=a.wall_limit_s: break
        phase="heating" if sim.time_s<heat_end-1e-18 else "cooling"
        endpoint=heat_end if phase=="heating" else cool_end
        nominal_dt=heat_dt_s if phase=="heating" else cool_dt_s
        step=min(nominal_dt,endpoint-sim.time_s)
        source_now=source if phase=="heating" else 0.0
        boundary=None if phase=="heating" else sink
        attempted_dt=step;retry_count=0
        base={"temperature_K":sim.temperature_K.copy(),
              "enthalpy_density_J_m3":sim.enthalpy_density_J_m3.copy(),
              "time_s":sim.time_s,"source_energy_J":sim.source_energy_J,
              "boundary_energy_out_J":sim.boundary_energy_out_J,
              "initial_stored_enthalpy_J":sim.initial_stored_enthalpy_J,
              "step_count":sim.step_count}
        while True:
            try:
                record,_=advance_profiled(sim,step,source_now,boundary,"ew_safe",fft_workers=4,
                                          preconditioner_method="fft")
                break
            except RuntimeError:
                retry_count+=1
                for key,value in base.items():
                    if key=="temperature_K": sim.temperature_K[...]=value
                    elif key=="enthalpy_density_J_m3": sim.enthalpy_density_J_m3[...]=value
                    else: setattr(sim,key,value)
                step*=0.5
                if retry_count>20 or step<nominal_dt/4096.0:
                    raise
        liquid=np.asarray(materials.liquid_fraction(sim.temperature_K))
        ag_sum=max(float(np.sum(ag)),1e-30)
        max_liquid=float(np.max(liquid[ag>1e-12],initial=0.0))
        bulk=float(np.sum(ag*liquid)/ag_sum)
        stored=float(np.sum(sim.enthalpy_density_J_m3)*sim.volume_m3-sim.initial_stored_enthalpy_J)
        scale=max(abs(stored),abs(sim.source_energy_J),abs(sim.boundary_energy_out_J),1e-30)
        row={"phase":phase,"time_s":sim.time_s,"dt_s":step,
             "nominal_dt_s":nominal_dt,"nominal_heat_dt_s":heat_dt_s,
             "nominal_cool_dt_s":cool_dt_s,
             "failed_trial_dt_s":attempted_dt if retry_count else None,
             "retry_count_before_accept":retry_count,
             "maximum_temperature_K":float(np.max(sim.temperature_K)),
             "Ag_max_liquid_fraction":max_liquid,"Ag_bulk_liquid_fraction":bulk,
             "Ag_liquid_volume_m3":float(np.sum(ag*liquid)*dx**3),
             "source_energy_J":sim.source_energy_J,"boundary_energy_out_J":sim.boundary_energy_out_J,
             "energy_residual_J":record["energy_residual_J"],
             "normalized_cumulative_energy_residual":abs(stored-sim.source_energy_J+sim.boundary_energy_out_J)/scale,
             "nonlinear_iterations":record["nonlinear_iterations"],
             "pcg_iterations":record["pcg_iterations_total"],
             "step_wall_seconds":record["step_wall_seconds"],
             "peak_rss_MiB":resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024.0}
        records.append(row)
        if phase=="heating" and first_melt is None and max_liquid>0.0: first_melt=row["time_s"]
        # 保留精确热端状态，供不同时间步比较局部熔化分布，而不只比较体平均量。
        if phase=="heating" and sim.time_s>=heat_end-max(1.0e-18,heat_end*1.0e-14):
            with (case_dir/"heat_end_state.tmp.npz").open("wb") as f:
                np.savez_compressed(f,temperature_K=sim.temperature_K,ag_fraction=ag,
                    enthalpy_density_J_m3=sim.enthalpy_density_J_m3,
                    liquid_fraction=liquid,spacing_m=np.asarray([dx]*3),time_s=sim.time_s)
            (case_dir/"heat_end_state.tmp.npz").replace(case_dir/"heat_end_state.npz")
        if phase=="cooling":
            for threshold in event_bulk:
                if event_bulk[threshold] is None and bulk<=threshold:
                    event_bulk[threshold]=row["time_s"]
                    event_bulk_brackets[str(threshold)]={"lower_s":row["time_s"]-step,
                        "upper_s":row["time_s"],"width_s":step,
                        "previous_bulk_fraction":previous_bulk,"current_bulk_fraction":bulk}
            if max_liquid<=1e-8:
                freeze_event=row["time_s"]
                freeze_bracket={"lower_s":row["time_s"]-step,"upper_s":row["time_s"],
                                "width_s":step,"previous_max_liquid_fraction":previous_max_liquid,
                                "current_max_liquid_fraction":max_liquid}
                stop="complete_freeze_event"; break
        previous_bulk=bulk;previous_max_liquid=max_liquid
        # 每个已接受步都保存可恢复状态，异常退出时不必重算此前时段。
        steps_tmp=case_dir/"accepted_steps.json.tmp"
        steps_tmp.write_text(json.dumps(records,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
        steps_tmp.replace(case_dir/"accepted_steps.json")
        state_tmp=case_dir/"final_state.tmp.npz"
        with state_tmp.open("wb") as f:
            np.savez_compressed(f,temperature_K=sim.temperature_K,ag_fraction=ag,
                enthalpy_density_J_m3=sim.enthalpy_density_J_m3,
                liquid_fraction=liquid,spacing_m=np.asarray([dx]*3),time_s=sim.time_s)
        state_tmp.replace(case_dir/"final_state.npz")
        checkpoint_meta={"status":"PARTIAL","resolution":n,
            "requested_fixed_dt_s":heat_dt_s if heat_dt_s==cool_dt_s else None,
            "requested_heat_dt_s":heat_dt_s,"requested_cool_dt_s":cool_dt_s,
            "time_s":sim.time_s,
            "source_energy_J":sim.source_energy_J,
            "boundary_energy_out_J":sim.boundary_energy_out_J,
            "wall_seconds":previous_wall_seconds+time.perf_counter()-started,
            "first_melt_time_s":first_melt,
            "bulk_freeze_threshold_times_s":{str(k):v for k,v in event_bulk.items()},
            "bulk_freeze_event_brackets":event_bulk_brackets,
            "complete_freeze_time_s":freeze_event,
            "complete_freeze_event_bracket":freeze_bracket}
        meta_tmp=case_dir/"checkpoint_meta.json.tmp"
        meta_tmp.write_text(json.dumps(checkpoint_meta,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
        meta_tmp.replace(case_dir/"checkpoint_meta.json")
    complete=freeze_event is not None
    final_temp=sim.temperature_K.copy(); liquid=np.asarray(materials.liquid_fraction(final_temp))
    source_geom=float(np.sum(source)*dx**3)
    heating_rows=[x for x in records if x["phase"]=="heating"]
    heat_end_row=(heating_rows[-1] if heating_rows and
        abs(heating_rows[-1]["time_s"]-heat_end)<=max(1.0e-18,heat_end*1.0e-14) else None)
    heating_complete=heat_end_row is not None
    result={"status":"COMPLETE_TO_FREEZE" if complete else "PARTIAL",
        "resolution":n,"seed":1105,"domain_edge_m":edge,"grid_spacing_m":dx,
        "requested_fixed_dt_s":heat_dt_s if heat_dt_s==cool_dt_s else None,
        "requested_heat_dt_s":heat_dt_s,"requested_cool_dt_s":cool_dt_s,
        "accepted_steps":len(records),"first_melt_time_s":first_melt,
        "target_heating_end_time_s":heat_end,"heating_complete":heating_complete,
        "cooling_start_time_s":heat_end if heating_complete else None,
        "bulk_freeze_threshold_times_s":{str(k):v for k,v in event_bulk.items()},
        "bulk_freeze_event_brackets":event_bulk_brackets,
        "complete_freeze_time_s":freeze_event,"complete_freeze_event_bracket":freeze_bracket,
        "cooling_time_to_complete_freeze_s":None if freeze_event is None else freeze_event-heat_end,
        "heat_end_max_temperature_K":None if heat_end_row is None else heat_end_row["maximum_temperature_K"],
        "heat_end_bulk_liquid_fraction":None if heat_end_row is None else heat_end_row["Ag_bulk_liquid_fraction"],
        "heat_end_liquid_volume_m3":None if heat_end_row is None else heat_end_row["Ag_liquid_volume_m3"],
        "last_accepted_time_s":None if not records else records[-1]["time_s"],
        "last_accepted_phase":None if not records else records[-1]["phase"],
        "last_accepted_maximum_temperature_K":None if not records else records[-1]["maximum_temperature_K"],
        "last_accepted_Ag_max_liquid_fraction":None if not records else records[-1]["Ag_max_liquid_fraction"],
        "last_accepted_Ag_bulk_liquid_fraction":None if not records else records[-1]["Ag_bulk_liquid_fraction"],
        "final_maximum_temperature_K":float(final_temp.max()),
        "final_Ag_bulk_liquid_fraction":float(np.sum(ag*liquid)/max(float(np.sum(ag)),1e-30)),
        "source_integral_W":source_geom,"source_energy_J":sim.source_energy_J,
        "source_integration":source_metrics,
        "boundary_energy_out_J":sim.boundary_energy_out_J,
        "final_normalized_energy_residual":abs(float(np.sum(sim.enthalpy_density_J_m3)*sim.volume_m3
           -sim.initial_stored_enthalpy_J-sim.source_energy_J+sim.boundary_energy_out_J))/max(
           abs(sim.source_energy_J),abs(sim.boundary_energy_out_J),abs(float(np.sum(sim.enthalpy_density_J_m3)*sim.volume_m3)),1e-30),
        "peak_RSS_MiB":resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024.0,
        "wall_seconds":previous_wall_seconds+time.perf_counter()-started,
        "segment_wall_seconds":time.perf_counter()-started,
        "total_step_solver_seconds":sum(x["step_wall_seconds"] for x in records),
        "stop_reason":stop,"source_definition":"fixed volumetric W/m3 in centered sphere intersected with conservative-remapped Ag fraction; not an arc"}
    (case_dir/"accepted_steps.json").write_text(json.dumps(records,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
    (case_dir/"summary.json").write_text(json.dumps(result,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
    np.savez_compressed(case_dir/"final_state.npz",temperature_K=final_temp,ag_fraction=ag,
                        enthalpy_density_J_m3=sim.enthalpy_density_J_m3,
                        liquid_fraction=liquid,spacing_m=np.asarray([dx]*3),time_s=sim.time_s)
    meta_path=case_dir/"checkpoint_meta.json"
    meta_path.write_text(json.dumps({"status":result["status"],"resolution":n,
        "requested_fixed_dt_s":heat_dt_s if heat_dt_s==cool_dt_s else None,
        "requested_heat_dt_s":heat_dt_s,"requested_cool_dt_s":cool_dt_s,
        "source_energy_J":sim.source_energy_J,
        "boundary_energy_out_J":sim.boundary_energy_out_J,
        "wall_seconds":result["wall_seconds"],"first_melt_time_s":first_melt,
        "bulk_freeze_threshold_times_s":{str(k):v for k,v in event_bulk.items()},
        "bulk_freeze_event_brackets":event_bulk_brackets,
        "complete_freeze_time_s":freeze_event,
        "complete_freeze_event_bracket":freeze_bracket},indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
    print(json.dumps(result,indent=2,ensure_ascii=False),flush=True)


if __name__=="__main__": main()
