#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""二维轴对称r-z变物性焓法FVM（宏观数值验证模块）。"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import csv

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve


@dataclass(frozen=True)
class RVEConductivityTable:
    """从三seed高温RVE CSV构造宏观径向/轴向导热插值；默认理想界面。"""
    temperature_K: np.ndarray
    k_radial_W_m_K: np.ndarray
    k_axial_W_m_K: np.ndarray
    scale: str
    interface_resistance_m2_K_W: float = 0.0
    ag_volume_fraction: float = 0.70

    @classmethod
    def from_csv(cls, path: str | Path, scale: str,
                 interface_resistance_m2_K_W: float = 0.0):
        rows = list(csv.DictReader(Path(path).open(newline="", encoding="utf-8")))
        selected = [r for r in rows if r["scale"] == scale and
                    float(r["interface_resistance_m2_K_W"]) == interface_resistance_m2_K_W]
        temperatures = sorted({float(r["temperature_K"]) for r in selected})
        if not temperatures:
            raise ValueError("requested scale/interface-resistance is absent from RVE table")
        kr, kz = [], []
        for temp in temperatures:
            group = [r for r in selected if float(r["temperature_K"]) == temp]
            if len({int(r["seed"]) for r in group}) != 3:
                raise ValueError(f"temperature {temp:g} K requires all three QSGS seeds")
            kx = np.mean([float(r["k_xx_W_m_K"]) for r in group])
            ky = np.mean([float(r["k_yy_W_m_K"]) for r in group])
            kr.append(0.5 * (kx + ky))
            kz.append(np.mean([float(r["k_zz_W_m_K"]) for r in group]))
        return cls(np.asarray(temperatures), np.asarray(kr), np.asarray(kz), scale,
                   interface_resistance_m2_K_W)

    def evaluate(self, temperature_K: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        t = np.asarray(temperature_K, dtype=float)
        if np.any(~np.isfinite(t)) or np.any(t < self.temperature_K[0]) or np.any(t > self.temperature_K[-1]):
            raise ValueError("temperature is outside the sampled RVE conductivity table; extrapolation is disabled")
        kr = np.interp(t, self.temperature_K, self.k_radial_W_m_K)
        kz = np.interp(t, self.temperature_K, self.k_axial_W_m_K)
        return np.maximum(kr, 1.0e-8), np.maximum(kz, 1.0e-8)

    def evaluate_with_derivative(self, temperature_K: np.ndarray):
        """返回分段线性插值的导热率和局部斜率，供Newton雅可比使用。"""
        t = np.asarray(temperature_K, dtype=float)
        kr, kz = self.evaluate(t)
        interval = np.searchsorted(self.temperature_K, t, side="right") - 1
        interval = np.clip(interval, 0, self.temperature_K.size - 2)
        dt = self.temperature_K[interval + 1] - self.temperature_K[interval]
        dkr = ((self.k_radial_W_m_K[interval + 1] - self.k_radial_W_m_K[interval]) / dt)
        dkz = ((self.k_axial_W_m_K[interval + 1] - self.k_axial_W_m_K[interval]) / dt)
        return kr, kz, dkr, dkz


class AxisymmetricEnthalpyFVM:
    """轴对称单温焓法FVM，体积焓按0.7H_Ag+0.3H_Ti3SiC2计算。

    边界通量取正表示进入计算域。Dirichlet、Neumann、Robin及热接触边界
    互斥；Robin阻抗与接触热阻串联。`conductivity_table`的液相端点数据
    仅提供相变两侧闭合，糊状区线性混合是数值假设，并非RVE直接验证结果。
    """

    def __init__(self, nr: int, nz: int, radius_m: float, height_m: float,
                 materials, conductivity_table: RVEConductivityTable,
                 initial_temperature_K: float = 300.0,
                 ag_volume_fraction: float = 0.70):
        if nr < 2 or nz < 2 or radius_m <= 0 or height_m <= 0:
            raise ValueError("positive dimensions and at least 2x2 axisymmetric cells are required")
        if not np.isclose(ag_volume_fraction, 0.70):
            raise ValueError("this 70/30 Ag/Ti3SiC2 validation model fixes Ag volume fraction at 0.70")
        self.nr, self.nz = int(nr), int(nz)
        self.radius_m, self.height_m = float(radius_m), float(height_m)
        self.dr, self.dz = self.radius_m / nr, self.height_m / nz
        self.materials = materials
        self.conductivity_table = conductivity_table
        self.ag_volume_fraction = float(ag_volume_fraction)
        self.r_faces = np.linspace(0.0, self.radius_m, nr + 1)
        self.r_centers = 0.5 * (self.r_faces[:-1] + self.r_faces[1:])
        self.z_faces = np.linspace(0.0, self.height_m, nz + 1)
        self.z_centers = 0.5 * (self.z_faces[:-1] + self.z_faces[1:])
        annulus_area = np.pi * (self.r_faces[1:]**2 - self.r_faces[:-1]**2)
        self.volumes_m3 = np.broadcast_to(annulus_area[:, None] * self.dz,
                                          (nr, nz)).copy()
        self.temperature_K = np.full((nr, nz), float(initial_temperature_K))
        self.time_s = 0.0
        self.history_time_s: list[float] = [0.0]
        self.temperature_history_K: list[np.ndarray] = [self.temperature_K.copy()]
        initial_qr, initial_qz = self.cell_centered_heat_flux(self.temperature_K)
        self.radial_heat_flux_history_W_m2: list[np.ndarray] = [initial_qr]
        self.axial_heat_flux_history_W_m2: list[np.ndarray] = [initial_qz]
        self._prepare_operator_pattern()

    def _prepare_operator_pattern(self):
        """预建五点轴对称稀疏矩阵索引，避免每个非线性步用Python逐面追加。"""
        index = np.arange(self.nr * self.nz, dtype=np.int32).reshape(self.nr, self.nz)
        radial_a, radial_b = index[:-1, :].ravel(), index[1:, :].ravel()
        axial_a, axial_b = index[:, :-1].ravel(), index[:, 1:].ravel()
        boundary = (index[0, :].ravel(), index[-1, :].ravel(),
                    index[:, 0].ravel(), index[:, -1].ravel())
        self._boundary_indices = boundary
        self._operator_rows = np.concatenate((
            index.ravel(), radial_a, radial_b, axial_a, axial_b, *boundary))
        self._operator_cols = np.concatenate((
            index.ravel(), radial_b, radial_a, axial_b, axial_a, *boundary))

    @property
    def total_enthalpy_J(self) -> float:
        h = self.materials.enthalpy_density_J_m3(self.temperature_K, self.ag_volume_fraction)
        return float(np.sum(h * self.volumes_m3))

    def solve_steady(self, boundary_conditions: dict,
                     source_W_m3: np.ndarray | float = 0.0,
                     max_iterations: int = 80, tolerance: float = 1.0e-10):
        """以Picard更新温度相关k，解稳态轴对称r-z热传导。"""
        if not any(spec.get("type") == "dirichlet" for spec in boundary_conditions.values()):
            raise ValueError("steady conduction requires a Dirichlet sink/reference")
        source = np.broadcast_to(np.asarray(source_W_m3, dtype=float), self.temperature_K.shape)
        if np.any(~np.isfinite(source)): raise ValueError("steady source must be finite")
        t = self.temperature_K.copy()
        scale = max(float(np.max(np.abs(source * self.volumes_m3))), 1.0e-16)
        for iteration in range(1, max_iterations + 1):
            matrix, rhs, _ = self._conductive_operator(t, boundary_conditions)
            rhs += source.ravel() * self.volumes_m3.ravel()
            updated = spsolve(matrix, rhs).reshape(t.shape)
            if np.max(np.abs(updated - t)) <= tolerance * max(1.0, np.max(np.abs(updated))):
                t = updated
                break
            t = 0.5 * t + 0.5 * updated
        else:
            raise RuntimeError("steady Picard iteration did not converge")
        self.temperature_K = t
        return {"iterations": iteration, "temperature_K": t.copy(),
                "maximum_temperature_K": float(np.max(t)),
                "minimum_temperature_K": float(np.min(t)), "source_scale_W": scale}

    def _idx(self, i: int, j: int) -> int:
        return i * self.nz + j

    def _conductive_operator(self, temp: np.ndarray, bc: dict,
                             with_jacobian_correction: bool = False):
        """向量化装配算子；可选返回温度相关导热率的Newton雅可比修正。"""
        if with_jacobian_correction:
            kr, kz, dkr, dkz = self.conductivity_table.evaluate_with_derivative(temp)
        else:
            kr, kz = self.conductivity_table.evaluate(temp)
        index = self._boundary_indices
        rhs = np.zeros(temp.size, dtype=float)
        flat_temp = np.asarray(temp, dtype=float).ravel()
        boundary_power_in = 0.0

        # 径向面面积2*pi*r*dz、轴向环形面积pi*(ro^2-ri^2)，均用数组计算。
        radial_area = 2.0 * np.pi * self.r_faces[1:-1, None] * self.dz
        radial_g = radial_area / (0.5 * self.dr / kr[:-1, :] + 0.5 * self.dr / kr[1:, :])
        annulus = np.pi * (self.r_faces[1:]**2 - self.r_faces[:-1]**2)
        axial_g = annulus[:, None] / (0.5 * self.dz / kz[:, :-1] + 0.5 * self.dz / kz[:, 1:])
        diagonal = np.zeros((self.nr, self.nz), dtype=float)
        diagonal[:-1, :] += radial_g; diagonal[1:, :] += radial_g
        diagonal[:, :-1] += axial_g; diagonal[:, 1:] += axial_g
        if with_jacobian_correction:
            radial_resistance = 0.5 * self.dr / kr[:-1, :] + 0.5 * self.dr / kr[1:, :]
            radial_dg_a = (radial_area * (0.5 * self.dr * dkr[:-1, :] / kr[:-1, :]**2)
                           / radial_resistance**2)
            radial_dg_b = (radial_area * (0.5 * self.dr * dkr[1:, :] / kr[1:, :]**2)
                           / radial_resistance**2)
            radial_delta = temp[:-1, :] - temp[1:, :]
            radial_diag_a = radial_dg_a * radial_delta
            radial_diag_b = -radial_dg_b * radial_delta
            radial_off_a = radial_dg_b * radial_delta
            radial_off_b = -radial_dg_a * radial_delta

            axial_resistance = 0.5 * self.dz / kz[:, :-1] + 0.5 * self.dz / kz[:, 1:]
            axial_dg_a = (annulus[:, None] * (0.5 * self.dz * dkz[:, :-1] / kz[:, :-1]**2)
                          / axial_resistance**2)
            axial_dg_b = (annulus[:, None] * (0.5 * self.dz * dkz[:, 1:] / kz[:, 1:]**2)
                          / axial_resistance**2)
            axial_delta = temp[:, :-1] - temp[:, 1:]
            axial_diag_a = axial_dg_a * axial_delta
            axial_diag_b = -axial_dg_b * axial_delta
            axial_off_a = axial_dg_b * axial_delta
            axial_off_b = -axial_dg_a * axial_delta
            derivative_diagonal = np.zeros((self.nr, self.nz), dtype=float)
            derivative_diagonal[:-1, :] += radial_diag_a
            derivative_diagonal[1:, :] += radial_diag_b
            derivative_diagonal[:, :-1] += axial_diag_a
            derivative_diagonal[:, 1:] += axial_diag_b
        else:
            derivative_diagonal = np.zeros_like(temp)
            radial_off_a = radial_off_b = np.zeros_like(radial_g)
            axial_off_a = axial_off_b = np.zeros_like(axial_g)

        allowed = {"r_low", "r_high", "z_low", "z_high"}
        if set(bc) - allowed:
            raise ValueError(f"unknown boundary faces: {sorted(set(bc) - allowed)}")

        boundary_diagonal = []
        boundary_derivative_diagonal = []

        def add_boundary(name: str, face_index: int, areas: np.ndarray,
                         conductivity: np.ndarray, distance: float):
            nonlocal boundary_power_in
            cells = index[face_index]
            spec = bc.get(name, {"type": "insulated"})
            kind = spec.get("type", "insulated")
            ar = np.asarray(areas, dtype=float)
            g = np.zeros_like(ar)
            dg = np.zeros_like(ar)
            if kind == "dirichlet":
                if "heat_flux_in_W_m2" in spec:
                    raise ValueError(f"{name}: temperature and heat flux cannot both be imposed")
                temp_bc = float(spec["temperature_K"])
                g = np.asarray(conductivity) * ar / distance
                if with_jacobian_correction:
                    dk = dkr[0, :] if name.startswith("r_") and face_index == 0 else (
                        dkr[-1, :] if name.startswith("r_") else
                        dkz[:, 0] if face_index == 2 else dkz[:, -1])
                    dg = dk * ar / distance
                rhs[cells] += g * temp_bc
                boundary_power_in += float(np.dot(g, temp_bc - flat_temp[cells]))
            elif kind == "heat_flux":
                if "temperature_K" in spec:
                    raise ValueError(f"{name}: temperature and heat flux cannot both be imposed")
                q = np.broadcast_to(np.asarray(spec["heat_flux_in_W_m2"], dtype=float), ar.shape)
                if np.any(~np.isfinite(q)): raise ValueError("boundary flux must be finite")
                power = q * ar
                rhs[cells] += power
                boundary_power_in += float(np.sum(power))
            elif kind in {"robin", "contact"}:
                if "heat_flux_in_W_m2" in spec or "temperature_K" in spec:
                    raise ValueError(f"{name}: Robin/contact cannot also prescribe flux or cell-face temperature")
                ambient = float(spec["ambient_temperature_K"])
                h = float(spec.get("heat_transfer_W_m2_K", np.inf))
                contact_r = float(spec.get("contact_resistance_m2_K_W", 0.0))
                if h <= 0 or contact_r < 0 or not np.isfinite(contact_r):
                    raise ValueError("Robin coefficient must be positive; contact resistance nonnegative")
                resistance_per_area = distance / np.asarray(conductivity) + contact_r
                if np.isfinite(h): resistance_per_area = resistance_per_area + 1.0 / h
                g = ar / resistance_per_area
                if with_jacobian_correction:
                    dk = dkr[0, :] if name.startswith("r_") and face_index == 0 else (
                        dkr[-1, :] if name.startswith("r_") else
                        dkz[:, 0] if face_index == 2 else dkz[:, -1])
                    dg = ar * distance * dk / np.asarray(conductivity)**2 / resistance_per_area**2
                rhs[cells] += g * ambient
                boundary_power_in += float(np.dot(g, ambient - flat_temp[cells]))
            elif kind != "insulated":
                raise ValueError(f"unsupported {kind!r} boundary on {name}")
            boundary_diagonal.append(g)
            if with_jacobian_correction:
                ambient = float(spec.get("temperature_K", spec.get("ambient_temperature_K", 0.0)))
                boundary_derivative_diagonal.append(dg * (flat_temp[cells] - ambient))
            else:
                boundary_derivative_diagonal.append(np.zeros_like(g))

        add_boundary("r_low", 0, 2.0 * np.pi * self.r_faces[0] * self.dz * np.ones(self.nz),
                     kr[0, :], 0.5 * self.dr)
        add_boundary("r_high", 1, 2.0 * np.pi * self.radius_m * self.dz * np.ones(self.nz),
                     kr[-1, :], 0.5 * self.dr)
        add_boundary("z_low", 2, annulus, kz[:, 0], 0.5 * self.dz)
        add_boundary("z_high", 3, annulus, kz[:, -1], 0.5 * self.dz)
        values = np.concatenate((diagonal.ravel(), -radial_g.ravel(), -radial_g.ravel(),
                                 -axial_g.ravel(), -axial_g.ravel(), *boundary_diagonal))
        matrix = coo_matrix((values, (self._operator_rows, self._operator_cols)),
                            shape=(self.nr * self.nz,) * 2).tocsr()
        if with_jacobian_correction:
            correction_values = np.concatenate((
                derivative_diagonal.ravel(), radial_off_a.ravel(), radial_off_b.ravel(),
                axial_off_a.ravel(), axial_off_b.ravel(), *boundary_derivative_diagonal))
            correction = coo_matrix((correction_values, (self._operator_rows, self._operator_cols)),
                                    shape=(self.nr * self.nz,) * 2).tocsr()
            return matrix, rhs, boundary_power_in, correction
        return matrix, rhs, boundary_power_in

    def advance_implicit(self, dt_s: float, source_W_m3: np.ndarray | float = 0.0,
                         boundary_conditions: dict | None = None,
                         max_iterations: int = 80, tolerance: float = 2.0e-9,
                         energy_tolerance: float = 1.0e-8):
        """对体积焓残差作阻尼Picard/Newton线性化并记录每步能量闭合。"""
        if dt_s <= 0 or not np.isfinite(dt_s): raise ValueError("dt_s must be finite and positive")
        old = self.temperature_K.copy()
        old_h = self.materials.enthalpy_density_J_m3(old, self.ag_volume_fraction)
        source = np.broadcast_to(np.asarray(source_W_m3, dtype=float), old.shape)
        if np.any(~np.isfinite(source)): raise ValueError("source must be finite")
        source_power = float(np.sum(source * self.volumes_m3))
        bc = boundary_conditions or {}
        t = old.copy()
        converged = False
        iteration_diagnostics = []
        for iteration in range(1, max_iterations + 1):
            k_matrix, boundary_rhs, boundary_power, k_jacobian_correction = \
                self._conductive_operator(t, bc, with_jacobian_correction=True)
            h = self.materials.enthalpy_density_J_m3(t, self.ag_volume_fraction)
            capacity = self.materials.volumetric_capacity_J_m3_K(t, self.ag_volume_fraction)
            diagonal = capacity * self.volumes_m3 / dt_s
            residual = ((h - old_h) * self.volumes_m3 / dt_s
                        + k_matrix.dot(t.ravel()).reshape(old.shape) - boundary_rhs.reshape(old.shape)
                        - source * self.volumes_m3)
            norm = float(np.max(np.abs(residual)))
            # 边界热流也能成为唯一的能量输入；残差尺度必须包含它，
            # 否则零体热源时会把机器精度附近的残差判为未收敛。
            scale = max(abs(source_power), abs(boundary_power),
                        abs(self.total_enthalpy_J) / dt_s, 1.0e-16)
            storage_iter = float(np.sum((h - old_h) * self.volumes_m3))
            energy_residual_iter = storage_iter - dt_s * (source_power + boundary_power)
            energy_scale_iter = max(abs(storage_iter), dt_s * abs(source_power),
                                    dt_s * abs(boundary_power), 1.0e-30)
            global_energy_error = abs(energy_residual_iter) / energy_scale_iter
            iteration_diagnostics.append((iteration, norm, global_energy_error, scale))
            if norm <= tolerance * scale and global_energy_error <= energy_tolerance:
                converged = True; break
            jacobian = k_matrix + k_jacobian_correction + coo_matrix((diagonal.ravel(),
                                  (np.arange(self.nr * self.nz), np.arange(self.nr * self.nz))),
                                  shape=(self.nr * self.nz,) * 2).tocsr()
            delta = spsolve(jacobian, -residual.ravel()).reshape(old.shape)
            damping = 1.0
            accepted = False
            while damping >= 1.0 / 64.0:
                trial = t + damping * delta
                try:
                    # 初始温度常恰在RVE表的300 K端点。稀疏求解可能产生约1e-13 K
                    # 的舍入下溢；仅在极小容差内投影到表端点，真实越界仍拒绝外推。
                    table_low = float(self.conductivity_table.temperature_K[0])
                    table_high = float(self.conductivity_table.temperature_K[-1])
                    bound_tolerance = 1.0e-10 * max(1.0, abs(table_low), abs(table_high))
                    if (np.any(trial < table_low - bound_tolerance)
                            or np.any(trial > table_high + bound_tolerance)):
                        raise ValueError("trial temperature is outside the RVE table")
                    trial = np.clip(trial, table_low, table_high)
                    trial_h = self.materials.enthalpy_density_J_m3(trial, self.ag_volume_fraction)
                    trial_k, trial_rhs, _ = self._conductive_operator(trial, bc)
                    trial_residual = ((trial_h - old_h) * self.volumes_m3 / dt_s
                                      + trial_k.dot(trial.ravel()).reshape(old.shape) - trial_rhs.reshape(old.shape)
                                      - source * self.volumes_m3)
                    trial_norm = float(np.max(np.abs(trial_residual)))
                except (ValueError, RuntimeError):
                    # RVE表范围或材料数据库范围之外的试探步无效；阻尼减半后重试。
                    trial_norm = np.inf
                if np.all(np.isfinite(trial)) and trial_norm < norm:
                    t = trial; accepted = True; break
                damping *= 0.5
            if not accepted:
                raise RuntimeError(f"macro nonlinear damping failed at iteration {iteration}, residual={norm:g}")
        if not converged:
            raise RuntimeError(f"macro nonlinear solve exceeded {max_iterations} iterations, "
                               f"residual={norm:g}, global_energy_error={global_energy_error:g}, "
                               f"Tmax={float(np.max(t)):g} K, "
                               f"last_iterations={iteration_diagnostics[-5:]}")
        # 收敛态重算各项，使能量报告使用最终热流和焓。
        k_matrix, boundary_rhs, boundary_power = self._conductive_operator(t, bc)
        new_h = self.materials.enthalpy_density_J_m3(t, self.ag_volume_fraction)
        storage = float(np.sum((new_h - old_h) * self.volumes_m3))
        bpower = self._integrated_boundary_power(t, bc)
        residual_J = storage - dt_s * (source_power + bpower)
        denominator = max(abs(storage), dt_s * abs(source_power), dt_s * abs(bpower), 1.0e-30)
        normalized_energy_residual = abs(residual_J) / denominator
        if normalized_energy_residual > energy_tolerance:
            raise RuntimeError("macro step failed global energy closure: "
                               f"{normalized_energy_residual:g} > {energy_tolerance:g}")
        self.temperature_K = t
        self.time_s += dt_s
        self.history_time_s.append(self.time_s)
        self.temperature_history_K.append(t.copy())
        qr, qz = self.cell_centered_heat_flux(t)
        self.radial_heat_flux_history_W_m2.append(qr)
        self.axial_heat_flux_history_W_m2.append(qz)
        return {"time_s": self.time_s, "nonlinear_iterations": iteration,
                "storage_change_J": storage, "source_power_W": source_power,
                "boundary_power_in_W": bpower, "energy_residual_J": residual_J,
                "normalized_energy_residual": normalized_energy_residual,
                "maximum_temperature_K": float(np.max(t)),
                "minimum_temperature_K": float(np.min(t))}

    def _integrated_boundary_power(self, temperature, bc):
        """积分离散边界通量，正值为输入；与焓增量作独立能量核对。"""
        power = 0.0
        kr, kz = self.conductivity_table.evaluate(temperature)
        for name, cells, areas, conductivity, distance in (
            ("r_high", [(self.nr-1,j) for j in range(self.nz)],
             2*np.pi*self.radius_m*self.dz*np.ones(self.nz), kr[-1,:], 0.5*self.dr),
            ("z_low", [(i,0) for i in range(self.nr)],
             np.pi*(self.r_faces[1:]**2-self.r_faces[:-1]**2), kz[:,0], 0.5*self.dz),
            ("z_high", [(i,self.nz-1) for i in range(self.nr)],
             np.pi*(self.r_faces[1:]**2-self.r_faces[:-1]**2), kz[:,-1], 0.5*self.dz)):
            spec = bc.get(name, {"type":"insulated"}); kind = spec.get("type","insulated")
            if kind == "heat_flux":
                power += float(np.dot(np.broadcast_to(np.asarray(spec["heat_flux_in_W_m2"],float),np.asarray(areas).shape),areas))
            elif kind == "dirichlet":
                q = np.asarray(conductivity)*np.asarray(areas)/(distance)*(float(spec["temperature_K"])-np.asarray([temperature[x] for x in cells]))
                power += float(np.sum(q))
            elif kind in {"robin","contact"}:
                h=float(spec.get("heat_transfer_W_m2_K",np.inf)); r=float(spec.get("contact_resistance_m2_K_W",0.0))
                resistance=distance/np.asarray(conductivity)+r
                if np.isfinite(h): resistance += 1.0/h
                q=np.asarray(areas)/resistance*(float(spec["ambient_temperature_K"])-np.asarray([temperature[x] for x in cells]))
                power += float(np.sum(q))
        return power

    def cell_centered_heat_flux(self, temperature_K: np.ndarray | None = None):
        """计算轴向和径向单元中心热流，供宏观→RVE局部映射。"""
        t = self.temperature_K if temperature_K is None else np.asarray(temperature_K)
        kr, kz = self.conductivity_table.evaluate(t)
        qr = np.zeros_like(t); qz = np.zeros_like(t)
        if self.nr > 1:
            face = -0.5 * (kr[:-1, :] + kr[1:, :]) * (t[1:, :] - t[:-1, :]) / self.dr
            qr[:-1, :] += 0.5 * face; qr[1:, :] += 0.5 * face
        if self.nz > 1:
            face = -0.5 * (kz[:, :-1] + kz[:, 1:]) * (t[:, 1:] - t[:, :-1]) / self.dz
            qz[:, :-1] += 0.5 * face; qz[:, 1:] += 0.5 * face
        return qr, qz

    def top_disk_heat_flux(self, radius_m: float, absorbed_power_W: float,
                           gaussian_radius_m: float | None = None) -> tuple[np.ndarray, float]:
        """返回严格归一化的均匀圆盘或轴对称高斯表面热流。"""
        if not (0.0 < radius_m <= self.radius_m) or absorbed_power_W < 0 or not np.isfinite(absorbed_power_W):
            raise ValueError("heat-source radius/power is outside the physical domain")
        r0, r1 = self.r_faces[:-1], self.r_faces[1:]
        if gaussian_radius_m is None:
            overlap = np.maximum(0.0, np.minimum(r1, radius_m)**2 - np.minimum(r0, radius_m)**2)
            power_i = np.pi * overlap / (radius_m**2) * absorbed_power_W
        else:
            if gaussian_radius_m <= 0: raise ValueError("Gaussian radius must be positive")
            lo, hi = np.minimum(r0, radius_m), np.minimum(r1, radius_m)
            lo = np.minimum(lo, radius_m); hi = np.minimum(hi, radius_m)
            active = r0 < radius_m
            power_i = np.zeros(self.nr)
            power_i[active] = (absorbed_power_W *
                (np.exp(-2.0 * lo[active]**2 / gaussian_radius_m**2)
                 - np.exp(-2.0 * hi[active]**2 / gaussian_radius_m**2)) /
                (1.0 - np.exp(-2.0 * radius_m**2 / gaussian_radius_m**2)))
        annulus_area = np.pi * (r1**2 - r0**2)
        flux = power_i / annulus_area
        integrated = float(np.dot(flux, annulus_area))
        if not np.isclose(integrated, absorbed_power_W, rtol=2.0e-13, atol=1.0e-28):
            raise RuntimeError("discrete radial heat source does not conserve absorbed power")
        return flux, integrated


def arc_absorbed_power_W(current_A: float, voltage_V: float, heat_partition: float) -> float:
    """独立电弧接口：Pabs=ηI(t)U(t)；本阶段不填入实验曲线。"""
    if (not np.isfinite(current_A+voltage_V+heat_partition) or current_A < 0
            or voltage_V < 0 or not 0 <= heat_partition <= 1):
        raise ValueError("current/voltage must be nonnegative and η must lie in [0,1]")
    return heat_partition * current_A * voltage_V


def contact_joule_power_W(current_A: float, contact_resistance_ohm: float) -> float:
    """闭合接触焦耳热接口，与电弧表面热源分开计算。"""
    if (not np.isfinite(current_A+contact_resistance_ohm)
            or current_A < 0 or contact_resistance_ohm < 0):
        raise ValueError("current and contact resistance must be nonnegative")
    return current_A**2 * contact_resistance_ohm
