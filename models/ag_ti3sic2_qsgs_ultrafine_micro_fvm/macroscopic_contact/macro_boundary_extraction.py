#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""从轴对称宏观场提取单一人工RVE边界的温度或法向热流历程。"""
from __future__ import annotations

import numpy as np

from rve_boundary_mapping import RVEBoundaryHistory, map_macro_history
from conservative_face_mapping import make_rve_boundary_history, area_average_rve_face_history


def extract_rve_boundary_history(model, radius_m: float, z_m: float,
                                 face_name: str, mode: str,
                                 face_side_m: float | None = None) -> tuple[RVEBoundaryHistory, dict]:
    """按指定RVE面法向将宏观局部热流转成指向RVE内部为正的Neumann历程。

    `dirichlet_temperature`和`neumann_heat_flux`只能二选一；此处不施加额外热量，
    而是采样宏观单元中心温度/热流并将唯一一组边界数据传入RVE。
    """
    times = np.asarray(model.history_time_s, dtype=float)
    temps = np.asarray(model.temperature_history_K, dtype=float)
    if mode == "dirichlet_temperature":
        if face_side_m is None:
            history = map_macro_history(times, model.r_centers, model.z_centers, temps,
                                        radius_m, z_m, face_name, mode)
        else:
            history = make_rve_boundary_history(times, model.r_centers, model.z_centers,
                temps, np.zeros_like(temps), radius_m, z_m, face_name, mode, face_side_m)
        gradient = None
    elif mode == "neumann_heat_flux":
        face_to_axis_sign = {"r_low": (0, 1.0), "r_high": (0, -1.0),
                             "z_low": (1, 1.0), "z_high": (1, -1.0)}
        if face_name not in face_to_axis_sign:
            raise ValueError("face_name must identify one r/z-oriented RVE face")
        axis, inward_sign = face_to_axis_sign[face_name]
        flux_cells = model.radial_heat_flux_history_W_m2 if axis == 0 else model.axial_heat_flux_history_W_m2
        vector_flux = inward_sign * np.asarray(flux_cells, dtype=float)
        if face_side_m is None:
            history = map_macro_history(times, model.r_centers, model.z_centers, temps,
                                        radius_m, z_m, face_name, mode,
                                        heat_flux_history_in_W_m2=vector_flux)
        else:
            history = make_rve_boundary_history(times, model.r_centers, model.z_centers,
                temps, vector_flux, radius_m, z_m, face_name, mode, face_side_m)
        # 用q=-k gradT估计宏观局部法向梯度；径向/轴向有效k按局部温度插值。
        kr, kz = model.conductivity_table.evaluate(temps)
        kval = kr if axis == 0 else kz
        # 双线性采样与热流使用同一定位规则，避免另一个边界位置造成偏差。
        if face_side_m is None:
            from rve_boundary_mapping import bilinear_sample_history
            k_local = bilinear_sample_history(model.r_centers, model.z_centers,
                                              kval, radius_m, z_m)
        else:
            k_local = area_average_rve_face_history(model.r_centers, model.z_centers,
                kval, radius_m, z_m, face_name, face_side_m)
        gradient = -np.asarray(history.values) / np.maximum(k_local, 1.0e-30)
        history = RVEBoundaryHistory(history.mode, history.time_s, history.values,
                                     history.units, history.macro_location_m,
                                     history.face_name, history.source_boundary)
    else:
        raise ValueError("mode must be dirichlet_temperature or neumann_heat_flux")
    history.validate()
    return history, {"normal_temperature_gradient_K_m": gradient,
                     "mapping_location_m": [radius_m, z_m],
                     "mapping_face": face_name, "mapping_mode": mode,
                     "mapping_energy_J_per_m2": (
                         float(np.trapezoid(history.values, history.time_s))
                         if mode == "neumann_heat_flux" else None)}
