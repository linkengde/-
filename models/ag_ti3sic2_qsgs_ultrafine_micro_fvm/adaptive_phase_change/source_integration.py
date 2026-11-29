#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""球形连续体热源与笛卡尔控制体的体积交叠积分。"""
from __future__ import annotations

import numpy as np


def sphere_cell_overlap_fractions(shape: tuple[int, int, int], spacing_m,
                                  radius_m: float, center_m=None,
                                  quadrature_order: int = 16) -> np.ndarray:
    """以x-y Gauss积分和z方向解析区间交叠求球体/单元交叠体积分数。

    对球外边界采用固定高阶积分，不按单元中心二值采样。结果不作总量归一化，
    因而保留连续球形物理源的离散积分误差供审计。
    """
    n = np.asarray(shape, dtype=int)
    d = np.asarray(spacing_m, dtype=float)
    if n.shape != (3,) or np.any(n < 1) or d.shape != (3,) or np.any(d <= 0):
        raise ValueError("shape and spacing must be three positive dimensions")
    if radius_m <= 0 or not np.isfinite(radius_m) or quadrature_order < 4:
        raise ValueError("radius must be positive and quadrature order at least four")
    lengths = n * d
    center = lengths / 2.0 if center_m is None else np.asarray(center_m, dtype=float)
    if center.shape != (3,) or np.any(center-radius_m < 0) or np.any(center+radius_m > lengths):
        raise ValueError("the integration sphere must lie fully inside the computational domain")
    nodes, weights = np.polynomial.legendre.leggauss(int(quadrature_order))
    fractions = np.zeros(tuple(n), dtype=np.float64)
    ix0=max(0,int(np.floor((center[0]-radius_m)/d[0]))); ix1=min(n[0],int(np.ceil((center[0]+radius_m)/d[0])))
    iy0=max(0,int(np.floor((center[1]-radius_m)/d[1]))); iy1=min(n[1],int(np.ceil((center[1]+radius_m)/d[1])))
    iz0=max(0,int(np.floor((center[2]-radius_m)/d[2]))); iz1=min(n[2],int(np.ceil((center[2]+radius_m)/d[2])))
    zlo_faces=np.arange(iz0,iz1,dtype=float)*d[2]
    zhi_faces=zlo_faces+d[2]
    for i in range(ix0,ix1):
        xlo=i*d[0]; xhi=xlo+d[0]
        xq=0.5*(xhi-xlo)*nodes+0.5*(xhi+xlo)
        wx=0.5*(xhi-xlo)*weights
        for j in range(iy0,iy1):
            ylo=j*d[1]; yhi=ylo+d[1]
            yq=0.5*(yhi-ylo)*nodes+0.5*(yhi+ylo)
            wy=0.5*(yhi-ylo)*weights
            rr=(xq[:,None]-center[0])**2+(yq[None,:]-center[1])**2
            inside=rr < radius_m**2
            half_z=np.sqrt(np.maximum(radius_m**2-rr,0.0))
            sphere_lo=center[2]-half_z
            sphere_hi=center[2]+half_z
            overlap=np.maximum(0.0,np.minimum(sphere_hi[...,None],zhi_faces)
                               -np.maximum(sphere_lo[...,None],zlo_faces))
            overlap*=inside[...,None]
            volume=np.einsum("i,j,ijk->k",wx,wy,overlap,optimize=True)
            fractions[i,j,iz0:iz1]=volume/float(np.prod(d))
    return np.clip(fractions,0.0,1.0)


def localized_ag_volumetric_source(ag_fraction: np.ndarray, spacing_m,
                                   rate_W_m3: float, radius_m: float,
                                   center_m=None, quadrature_order: int = 16):
    """构造固定W/m³连续球源乘单元Ag体积分数；不改变给定源密度。"""
    ag=np.asarray(ag_fraction,dtype=float)
    if ag.ndim!=3 or np.any((ag<0)|(ag>1)) or not np.isfinite(rate_W_m3):
        raise ValueError("Ag cell fractions must be in [0,1] and source rate finite")
    fractions=sphere_cell_overlap_fractions(ag.shape,spacing_m,radius_m,center_m,quadrature_order)
    q=np.ascontiguousarray(float(rate_W_m3)*ag*fractions)
    volume=float(np.prod(np.asarray(spacing_m,dtype=float)))
    total=float(np.sum(q)*volume)
    return q,{"source_rate_W_m3":float(rate_W_m3),"sphere_radius_m":float(radius_m),
              "source_power_W":total,"Ag_overlap_volume_m3":float(np.sum(ag*fractions)*volume),
              "sphere_discretized_volume_m3":float(np.sum(fractions)*volume),
              "sphere_analytic_volume_m3":float(4.0*np.pi*radius_m**3/3.0),
              "sphere_volume_relative_quadrature_error":abs(float(np.sum(fractions)*volume-4.0*np.pi*radius_m**3/3.0)/(4.0*np.pi*radius_m**3/3.0)),
              "method":"16-point Gauss-Legendre in x/y and exact z interval overlap; multiplied by cell-average Ag fraction; no normalization"}


def _conservative_axis_weights(n_source: int, n_target: int) -> np.ndarray:
    """生成目标单元对源单元的真实体积重叠平均权重。"""
    weights=np.zeros((n_target,n_source),dtype=np.float64)
    for j in range(n_target):
        lo_t,hi_t=j/n_target,(j+1)/n_target
        first=max(0,int(np.floor(lo_t*n_source)))
        last=min(n_source-1,int(np.ceil(hi_t*n_source)-1))
        for i in range(first,last+1):
            lo_s,hi_s=i/n_source,(i+1)/n_source
            weights[j,i]=max(0.0,min(hi_t,hi_s)-max(lo_t,lo_s))*n_target
        weights[j]/=weights[j].sum()
    return weights


def remap_scalar_field_conservative(field: np.ndarray, target_n: int) -> np.ndarray:
    """分方向按控制体重叠平均重映射任意标量密度并保持全域积分。"""
    value=np.asarray(field,dtype=np.float64)
    if value.ndim!=3 or target_n<1: raise ValueError("field must be 3D and target_n positive")
    result=value.copy()
    for axis,n_source in enumerate(value.shape):
        weights=_conservative_axis_weights(n_source,int(target_n))
        moved=np.moveaxis(result,axis,0)
        moved=np.tensordot(weights,moved,axes=(1,0))
        result=np.moveaxis(moved,0,axis)
    return result


def fixed_qsgs_source_across_grids(ag_reference: np.ndarray, edge_m: float,
                                    target_n: int, rate_W_m3: float,
                                    radius_m: float, quadrature_order: int=16):
    """先在同一150³参考几何积分连续源，再守恒重映射到对照网格。

    这消除网格中心球体采样引起的功率差；不做功率再归一化，有限体素几何
    的混合单元误差仍通过参考几何和Ag体积分数显式保留。
    """
    reference=np.asarray(ag_reference,dtype=float)
    spacing_ref=edge_m/reference.shape[0]
    q_ref,metrics=localized_ag_volumetric_source(reference,(spacing_ref,)*3,
        rate_W_m3,radius_m,quadrature_order=quadrature_order)
    q_target=remap_scalar_field_conservative(q_ref,int(target_n))
    spacing_target=edge_m/int(target_n)
    target_power=float(np.sum(q_target)*spacing_target**3)
    ref_power=float(np.sum(q_ref)*spacing_ref**3)
    metrics.update({"reference_grid":f"{reference.shape[0]}^3",
        "target_grid":f"{target_n}^3","reference_integral_W":ref_power,
        "target_integral_W":target_power,
        "conservative_remap_relative_error":abs(target_power-ref_power)/max(abs(ref_power),1e-30),
        "method":"continuous sphere/Ag source integrated once on fixed QSGS seed geometry then volume-overlap remapped; no power renormalization"})
    return np.ascontiguousarray(q_target),metrics
