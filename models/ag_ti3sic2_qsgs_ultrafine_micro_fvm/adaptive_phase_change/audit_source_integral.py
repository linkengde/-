#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""对比原网格中心球源与固定150³连续源重映射的空间积分误差。"""
from __future__ import annotations
import csv,json,sys
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent; PROJECT=HERE.parent
PHASE=PROJECT/"phase_change_validation"
sys.path[:0]=[str(HERE),str(PHASE),str(PROJECT)]
from run_3d_phase_change import load_seed_ag,make_ag_fraction,source_field
from source_integration import fixed_qsgs_source_across_grids
from phase_change_validation.material_model import CONFIG

def main():
    pulse=CONFIG["numerical_heating_test"];edge=float(CONFIG["domain_edge_m"]["ultrafine_500nm"])
    seed=load_seed_ag();rows=[]
    for n in (50,100,150):
        spacing=edge/n;ag=np.ascontiguousarray(make_ag_fraction("bicontinuous_qsgs_seed1105",n,seed))
        old=source_field(ag,spacing,float(pulse["source_rate_W_m3_at_10um"]),
                         float(pulse["source_region_radius_fraction_of_edge"]))
        old_power=float(np.sum(old)*spacing**3)
        _,new=fixed_qsgs_source_across_grids(seed,edge,n,
             float(pulse["source_rate_W_m3_at_10um"]),
             float(pulse["source_region_radius_fraction_of_edge"])*edge)
        rows.append({"grid_n":n,"old_center_sampled_power_W":old_power,
                     "fixed_reference_integral_power_W":new["target_integral_W"],
                     "reference_remap_relative_error":new["conservative_remap_relative_error"],
                     "sphere_overlap_quadrature_relative_error":new["sphere_volume_relative_quadrature_error"],
                     "mixed_voxel_Ag_volume_fraction":float(ag.mean()),
                     "source_rate_W_m3":pulse["source_rate_W_m3_at_10um"],
                     "physical_radius_m":new["sphere_radius_m"]})
    fixed=np.asarray([r["fixed_reference_integral_power_W"] for r in rows])
    old=np.asarray([r["old_center_sampled_power_W"] for r in rows])
    summary={"fixed_source_relative_range":float((fixed.max()-fixed.min())/fixed.mean()),
             "old_center_sampling_relative_range":float((old.max()-old.min())/old.mean()),
             "definition":"fixed W/m3 source on Ag in a centered sphere; integrated on seed1105 150^3 reference geometry and volume-overlap remapped without renormalization",
             "rows":rows}
    out=HERE/"results"/"stage6_source_audit";out.mkdir(parents=True,exist_ok=True)
    (out/"SOURCE_INTEGRAL_AUDIT.json").write_text(json.dumps(summary,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
    with (out/"SOURCE_INTEGRAL_AUDIT.csv").open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n");w.writeheader();w.writerows(rows)
    print(json.dumps(summary,indent=2,ensure_ascii=False))

if __name__=="__main__":main()
