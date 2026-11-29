#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""以均质1D有限体积稳态导热验证宏观→RVE面积平均热流边界。"""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve

from conservative_face_mapping import make_rve_boundary_history
from rve_boundary_mapping import mapped_energy_J


def homogeneous_flux_slab(face_flux_W_m2: float, side_m: float,
                          conductivity_W_m_K: float=200.0,
                          cells: int=32, temperature_sink_K: float=300.0):
    """局部立方RVE沿法向作均质有限体积导热，侧边绝热、背面定温。"""
    if cells<2: raise ValueError("at least two local finite volumes are required")
    dx=side_m/cells; area=side_m**2
    g=conductivity_W_m_K*area/dx
    main=np.full(cells,2.0*g); lower=np.full(cells-1,-g); upper=np.full(cells-1,-g)
    # 左端定温半单元电导为2g；右端指定热流，不增加对角电导。
    main[0]=3.0*g
    main[-1]=g
    matrix=diags((lower,main,upper),(-1,0,1),format="csr")
    rhs=np.zeros(cells);rhs[0]+=2.0*g*temperature_sink_K;rhs[-1]+=face_flux_W_m2*area
    t=spsolve(matrix,rhs)
    exact=temperature_sink_K+face_flux_W_m2*(np.arange(cells)+0.5)*dx/conductivity_W_m_K
    return {"temperature_K":t,"exact_temperature_K":exact,
            "maximum_temperature_error_K":float(np.max(np.abs(t-exact))),
            "maximum_relative_rise_error":float(np.max(np.abs(t-exact))/max(abs(exact[-1]-temperature_sink_K),1e-30)),
            "steady_sink_power_W":float(face_flux_W_m2*area)}


def run_validation():
    times=np.array([0.0,1.0e-3])
    rcenters=np.linspace(0.2e-3,1.0e-3,9)
    zcenters=np.linspace(1.0e-3,5.0e-3,9)
    q=2.0e5
    temperature=np.full((2,len(rcenters),len(zcenters)),300.0)
    inward_q=np.full_like(temperature,q)
    rows=[]
    for scale,side in (("ultrafine_10um",10e-6),("micro_200um",200e-6)):
        history=make_rve_boundary_history(times,rcenters,zcenters,temperature,inward_q,
            0.6e-3,3.0e-3,"z_high","neumann_heat_flux",side)
        area_energy=mapped_energy_J(history,side**2)
        slab=homogeneous_flux_slab(float(history.values[0]),side)
        rows.append({"scale":scale,"face_side_m":side,"mapped_mean_flux_W_m2":float(np.mean(history.values)),
            "mapped_energy_J":area_energy,"expected_energy_J":q*(times[-1]-times[0])*side**2,
            "local_homogeneous_max_temperature_error_K":slab["maximum_temperature_error_K"],
            "local_homogeneous_relative_rise_error":slab["maximum_relative_rise_error"],
            "scope":"synthetic uniform boundary; numerical consistency test, not experimental heat history"})
    return rows


def main():
    rows=run_validation()
    summary={"status":"PASS" if all(abs(x["mapped_energy_J"]-x["expected_energy_J"])<1e-12*x["expected_energy_J"]
        and x["local_homogeneous_relative_rise_error"]<1e-9 for x in rows) else "FAIL",
        "rows":rows,"description":"area-averaged inward flux is applied once to a homogeneous local slab; FVM and exact linear field agree"}
    out=Path(__file__).resolve().parent/"results"/"homogeneous_mapping_validation"
    out.mkdir(parents=True,exist_ok=True)
    (out/"homogeneous_mapping_validation.json").write_text(json.dumps(summary,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
    print(json.dumps(summary,indent=2,ensure_ascii=False))

if __name__=="__main__":main()
