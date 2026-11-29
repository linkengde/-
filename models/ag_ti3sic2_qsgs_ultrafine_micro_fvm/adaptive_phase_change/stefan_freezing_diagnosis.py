#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""用同一有限体积焓法区分Stefan常物性基准误差与v2变物性效应。"""
from __future__ import annotations

import csv
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent
PHASE = PROJECT / "phase_change_validation"
SOLVER = PROJECT / "solver_optimization"
for p in (str(SOLVER), str(PHASE), str(PROJECT)):
    if p in sys.path:
        sys.path.remove(p)
    sys.path.insert(0, p)

from implicit_enthalpy_fvm import BoundarySet, ImplicitEnthalpyFVM
from material_database_v2.fast_materials import FastPankratzMaterials
from material_database_v2.material_model import PankratzMaterials

OUT = HERE / "results" / "stage6_stefan_diagnosis"
OUT.mkdir(parents=True, exist_ok=True)


class ConstantAgReference:
    """使用Ag熔点处v2的ρ、Cp、k、Lf构造一相常物性解析基准。"""

    def __init__(self, width_K: float = 0.02):
        base = PankratzMaterials(1.0)
        self.Tm_K = base.Tm_K
        self.width_K = float(width_K)
        self.Ts_K = self.Tm_K - self.width_K
        self.Tl_K = self.Tm_K
        self.rho_ag_solid_kg_m3 = base.rho_ag_solid_kg_m3
        self.Lf_J_kg = base.Lf_J_kg
        self.cp_solid = base.ag_cp_solid_mid
        self.cp_liquid = base.ag_cp_liquid_J_kg_K
        self.k_constant = float(base.ag_k[-1])
        self.reference_temperature_K = 300.0
        self.ti_Tmax_K = base.ti_Tmax_K

    def liquid_fraction(self, temperature_K):
        t = np.asarray(temperature_K, dtype=float)
        f = np.clip((t - self.Ts_K) / self.width_K, 0.0, 1.0)
        return float(f) if t.ndim == 0 else f

    def ag_specific_enthalpy_J_kg(self, temperature_K):
        t = np.asarray(temperature_K, dtype=float)
        sensible = self.cp_solid * (np.minimum(t, self.Tm_K) - self.reference_temperature_K)
        sensible += self.cp_liquid * np.maximum(t - self.Tm_K, 0.0)
        h = sensible + self.Lf_J_kg * self.liquid_fraction(t)
        return float(h) if t.ndim == 0 else h

    def ag_apparent_cp_J_kg_K(self, temperature_K):
        t = np.asarray(temperature_K, dtype=float)
        cp = np.where(t < self.Ts_K, self.cp_solid, self.cp_liquid)
        cp = np.where((t >= self.Ts_K) & (t < self.Tl_K),
                      self.cp_solid + self.Lf_J_kg / self.width_K, cp)
        return float(cp) if t.ndim == 0 else cp

    def enthalpy_density_J_m3(self, temperature_K, ag_fraction):
        t, ag = np.broadcast_arrays(np.asarray(temperature_K, dtype=float),
                                    np.asarray(ag_fraction, dtype=float))
        return ag * self.rho_ag_solid_kg_m3 * self.ag_specific_enthalpy_J_kg(t)

    def volumetric_capacity_J_m3_K(self, temperature_K, ag_fraction):
        t, ag = np.broadcast_arrays(np.asarray(temperature_K, dtype=float),
                                    np.asarray(ag_fraction, dtype=float))
        return ag * self.rho_ag_solid_kg_m3 * self.ag_apparent_cp_J_kg_K(t)

    def conductivity_W_m_K(self, temperature_K, ag_fraction):
        t, ag = np.broadcast_arrays(np.asarray(temperature_K, dtype=float),
                                    np.asarray(ag_fraction, dtype=float))
        return np.full_like(t, self.k_constant)


def _stefan_lambda(number: float) -> float:
    return float(brentq(lambda x: math.sqrt(math.pi) * x * math.exp(x*x) * math.erf(x) - number,
                        1.0e-12, 3.0))


def _front_measures(liquid: np.ndarray, dx: float) -> dict[str, float]:
    active = np.flatnonzero(liquid >= 0.5)
    threshold_lower = float(active[0] * dx) if active.size else float(liquid.size * dx)
    if active.size and active[0] > 0:
        j = int(active[0])
        x0, x1 = (j - 0.5) * dx, (j + 0.5) * dx
        f0, f1 = float(liquid[j - 1]), float(liquid[j])
        iso = x0 + (0.5 - f0) * (x1 - x0) / max(f1 - f0, 1.0e-30)
    else:
        iso = threshold_lower
    # 一维单侧凝固时，液相体积分数积分可作控制体等效前沿位置。
    volume_front = float((liquid.size - np.sum(liquid)) * dx)
    return {"threshold_lower_face_m": threshold_lower,
            "liquid_fraction_0p5_interpolated_m": float(iso),
            "volume_equivalent_front_m": volume_front}


def run_case(model_name: str, n: int, dt_s: float, duration_s: float = 1.0e-5,
             mushy_width_K: float | None = None) -> dict:
    width = (0.02 if model_name == "constant_property_reference" else
             (1.0 if mushy_width_K is None else float(mushy_width_K)))
    materials = ConstantAgReference(width) if model_name == "constant_property_reference" else FastPankratzMaterials(width)
    length = 128.0e-6
    dx = length / n
    initial = materials.Tm_K if model_name == "constant_property_reference" else materials.Tl_K + 1.0e-6
    sim = ImplicitEnthalpyFVM(np.ones(n, dtype=np.float64), (dx,), materials=materials,
                              initial_temperature_K=initial, nonlinear_relative_tolerance=1.0e-8,
                              linear_relative_tolerance=1.0e-9, maximum_nonlinear_iterations=40,
                              maximum_linear_iterations=500)
    boundary = BoundarySet(dirichlet_K={"x_low": 300.0})
    nominal_dt = dt_s
    trial_dt = nominal_dt
    accepted = retries = 0
    start = time.perf_counter()
    while sim.time_s < duration_s - max(1.0e-18, duration_s * 1.0e-14):
        trial_dt = min(trial_dt, duration_s - sim.time_s)
        try:
            sim.advance(trial_dt, 0.0, boundary)
            accepted += 1
            trial_dt = min(nominal_dt, trial_dt * 1.4)
        except RuntimeError:
            retries += 1
            trial_dt *= 0.5
            if retries > 100 or trial_dt < nominal_dt / 4096.0:
                raise
    liquid = np.asarray(materials.liquid_fraction(sim.temperature_K), dtype=float)
    measured = _front_measures(liquid, dx)
    if model_name == "constant_property_reference":
        cp, k, rho, latent = (materials.cp_solid, materials.k_constant,
                              materials.rho_ag_solid_kg_m3, materials.Lf_J_kg)
    else:
        cp, k, rho, latent = (materials.ag_cp_solid_mid, float(materials.ag_k[-1]),
                              materials.rho_ag_solid_kg_m3, materials.Lf_J_kg)
    ste = cp * (materials.Tm_K - 300.0) / latent
    alpha = k / (rho * cp)
    analytic = 2.0 * _stefan_lambda(ste) * math.sqrt(alpha * duration_s)
    storage_change = float(np.sum(sim.enthalpy_density_J_m3) * sim.volume_m3
                           - sim.initial_stored_enthalpy_J)
    energy_residual = storage_change - sim.source_energy_J + sim.boundary_energy_out_J
    energy_scale = max(abs(storage_change), abs(sim.boundary_energy_out_J), 1.0e-30)
    row = {
        "model": model_name, "n": n, "dx_m": dx, "dt_nominal_s": nominal_dt,
        "duration_s": duration_s, "accepted_steps": accepted, "retries": retries,
        "initial_temperature_K": initial, "mushy_width_K": width,
        "solid_cp_at_Tm_J_kg_K": cp, "solid_k_at_Tm_W_m_K": k,
        "rho_ag_kg_m3": rho, "latent_heat_J_kg": latent,
        "Stefan_number_constant_property_reference": ste,
        "analytic_front_m_constant_property_reference": analytic,
        **measured,
        "volume_front_error_vs_constant_analytic": abs(measured["volume_equivalent_front_m"] - analytic) / analytic,
        "front_error_vs_constant_analytic": abs(measured["liquid_fraction_0p5_interpolated_m"] - analytic) / analytic,
        "normalized_energy_residual": abs(energy_residual) / energy_scale,
        "wall_seconds": time.perf_counter() - start,
    }
    return row


def main() -> None:
    rows = []
    # 同一熔点Cp、熔点k、密度和潜热下，常物性解析解单独检验FVM与前沿提取。
    rows.extend(run_case("constant_property_reference", n, 2.0e-7) for n in (64, 128, 256))
    # Pankratz v2变物性结果用细网格/细步长数值参考，不能再与常物性解混作同一验收。
    rows.extend((run_case("pankratz_v2_variable_property", 128, 2.0e-7),
                 run_case("pankratz_v2_variable_property", 128, 1.0e-7),
                 run_case("pankratz_v2_variable_property", 256, 5.0e-8),
                 run_case("pankratz_v2_variable_property", 512, 2.5e-8),
                 run_case("pankratz_v2_variable_property", 512, 1.25e-8)))
    # 0.02 K窄糊状区用于区分1 K数值过热与温度相关物性带来的解析偏差。
    rows.extend((run_case("pankratz_v2_narrow_mushy", 128, 1.0e-7, mushy_width_K=0.02),
                 run_case("pankratz_v2_narrow_mushy", 256, 5.0e-8, mushy_width_K=0.02),
                 run_case("pankratz_v2_narrow_mushy", 512, 2.5e-8, mushy_width_K=0.02),
                 run_case("pankratz_v2_narrow_mushy", 512, 1.25e-8, mushy_width_K=0.02)))
    for row in rows:
        print(json.dumps(row, ensure_ascii=False), flush=True)
    (OUT / "STEFAN_FREEZING_DIAGNOSIS.json").write_text(
        json.dumps(rows, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")
    with (OUT / "STEFAN_FREEZING_DIAGNOSIS.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
