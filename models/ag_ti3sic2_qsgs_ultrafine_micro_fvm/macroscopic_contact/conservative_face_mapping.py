#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""将轴对称宏观场按RVE真实面面积积分成单一边界历程。"""
from __future__ import annotations
import numpy as np

from rve_boundary_mapping import RVEBoundaryHistory, bilinear_sample_history


def area_average_rve_face_history(r_centers_m, z_centers_m, field_history,
                                  radius_m: float, z_m: float, face_name: str,
                                  face_side_m: float, quadrature_order: int=8) -> np.ndarray:
    """在平面方形RVE截取面上对宏观标量/法向热流作保守面积平均。

    z法向面采用(r-azimuthal)方形的二维Gauss积分并计入r=sqrt(x²+y²)；
    r法向面沿z作Gauss积分，周向在轴对称场中不变。输入不允许越出宏观
    单元中心范围，从而不做边界外推。"""
    if face_side_m<=0 or not np.isfinite(face_side_m) or quadrature_order<2:
        raise ValueError("face side and quadrature order must be positive")
    if face_name not in {"r_low","r_high","z_low","z_high"}:
        raise ValueError("face_name must be r_low/r_high/z_low/z_high")
    history=np.asarray(field_history,dtype=float)
    nodes,weights=np.polynomial.legendre.leggauss(quadrature_order)
    offsets=0.5*face_side_m*nodes
    normalized=0.5*weights
    out=np.zeros(history.shape[0],dtype=float)
    if face_name.startswith("z_"):
        for i,x in enumerate(offsets):
            for j,y in enumerate(offsets):
                r=float(np.sqrt((radius_m+x)**2+y**2))
                out += normalized[i]*normalized[j]*bilinear_sample_history(
                    r_centers_m,z_centers_m,history,r,z_m)
    else:
        for i,dz in enumerate(offsets):
            out += normalized[i]*bilinear_sample_history(
                r_centers_m,z_centers_m,history,radius_m,z_m+float(dz))
    return out


def make_rve_boundary_history(time_s, r_centers_m, z_centers_m,
                              temperature_history_K, field_history,
                              radius_m: float, z_m: float, face_name: str,
                              mode: str, face_side_m: float,
                              source_boundary: str="macro_area_average") -> RVEBoundaryHistory:
    """建立温度或内向法向热流两者之一，避免同一面重复加热。"""
    times=np.asarray(time_s,dtype=float)
    if times.ndim!=1 or len(times)<2 or np.any(np.diff(times)<=0):
        raise ValueError("time history must be strictly increasing")
    if mode=="dirichlet_temperature":
        values=area_average_rve_face_history(r_centers_m,z_centers_m,
            temperature_history_K,radius_m,z_m,face_name,face_side_m)
        units="K"
    elif mode=="neumann_heat_flux":
        values=area_average_rve_face_history(r_centers_m,z_centers_m,
            field_history,radius_m,z_m,face_name,face_side_m)
        units="W/m^2"
    else:
        raise ValueError("mode must choose one thermal boundary condition")
    result=RVEBoundaryHistory(mode,times,values,units,(radius_m,z_m),face_name,source_boundary)
    return result.validate()
