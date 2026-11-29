"""Independent isothermal, enthalpy-primary candidate (not the Stage 4 solver)."""
from __future__ import annotations

import time

import numpy as np
from scipy.sparse.linalg import LinearOperator, gmres

from implicit_enthalpy_fvm import BoundarySet, ImplicitEnthalpyFVM
from material_model import CandidateMaterials


class IsothermalEnthalpyMaterial:
    """Candidate Ag enthalpy with an exact isothermal latent-heat plateau."""

    def __init__(self, base: CandidateMaterials | None = None):
        self.base = base or CandidateMaterials()
        for name in ("rho_ag_solid_kg_m3", "rho_ti_kg_m3", "Tm_K", "ti_Tmax_K",
                     "ti_Tmin_K", "reference_temperature_K", "Lf_J_kg"):
            setattr(self, name, getattr(self.base, name))
        self.width_K = 0.0
        self.Ts_K = self.Tm_K
        self.Tl_K = self.Tm_K
        self.ag_h_solid_Tm_J_kg = float(self.base._ag_solid_enthalpy(self.Tm_K))
        self.ag_cp_solid_Tm_J_kg_K = float(np.interp(
            self.Tm_K, self.base.ag_T_K, self.base.ag_cp_solid_J_kg_K))
        self.ag_cp_liquid_J_kg_K = self.base.ag_cp_liquid_J_kg_K

    def _ti_h(self, temperature_K):
        return self.base.ti_specific_enthalpy_J_kg(temperature_K)

    def _ti_cp(self, temperature_K):
        return self.base.ti_cp_J_kg_K(temperature_K)

    def enthalpy_density_J_m3(self, temperature_K, ag_fraction):
        t, ag = np.broadcast_arrays(np.asarray(temperature_K, dtype=float), np.asarray(ag_fraction, dtype=float))
        sc = 1.0 - ag
        ag_h = np.where(t < self.Tm_K,
                        self.base._ag_solid_enthalpy(t),
                        self.ag_h_solid_Tm_J_kg + self.Lf_J_kg
                        + self.ag_cp_liquid_J_kg_K * (t - self.Tm_K))
        h = ag * self.rho_ag_solid_kg_m3 * ag_h
        if np.any(sc > 1.0e-14):
            ti_t = np.where(sc > 1.0e-14, t, self.reference_temperature_K)
            h += sc * self.rho_ti_kg_m3 * self._ti_h(ti_t)
        return h

    def volumetric_capacity_J_m3_K(self, temperature_K, ag_fraction):
        t, ag = np.broadcast_arrays(np.asarray(temperature_K, dtype=float), np.asarray(ag_fraction, dtype=float))
        sc = 1.0 - ag
        ag_cp = np.where(t < self.Tm_K,
                         np.interp(t, self.base.ag_T_K, self.base.ag_cp_solid_J_kg_K),
                         self.ag_cp_liquid_J_kg_K)
        c = ag * self.rho_ag_solid_kg_m3 * ag_cp
        if np.any(sc > 1.0e-14):
            ti_t = np.where(sc > 1.0e-14, t, self.reference_temperature_K)
            c += sc * self.rho_ti_kg_m3 * self._ti_cp(ti_t)
        return c

    def conductivity_W_m_K(self, temperature_K, ag_fraction):
        # Same conductivity candidate as the regularized Stage 4 model.
        return self.base.conductivity_W_m_K(temperature_K, ag_fraction)

    def conductivity_from_enthalpy(self, temperature_K, ag_fraction, enthalpy_density_J_m3):
        t, ag, h = np.broadcast_arrays(np.asarray(temperature_K, dtype=float),
                                       np.asarray(ag_fraction, dtype=float),
                                       np.asarray(enthalpy_density_J_m3, dtype=float))
        liquid = self.liquid_fraction_from_enthalpy(h, ag)
        k_ag_solid = np.interp(t, self.base.ag_T_K, self.base.ag_k)
        k_ag = (1.0 - liquid) * k_ag_solid + liquid * self.base.ag_k_liquid_W_m_K
        sc = 1.0 - ag
        ti_t = np.where(sc > 1.0e-14, t, self.reference_temperature_K)
        k_ti = self.base.ti_conductivity_W_m_K(ti_t)
        return ag * k_ag + sc * k_ti

    def phase_enthalpy_limits_J_m3(self, ag_fraction):
        ag = np.asarray(ag_fraction, dtype=float)
        sc = 1.0 - ag
        ti_t = np.where(sc > 1.0e-14, self.Tm_K, self.reference_temperature_K)
        ti_h = self._ti_h(ti_t)
        solid = ag * self.rho_ag_solid_kg_m3 * self.ag_h_solid_Tm_J_kg
        solid += sc * self.rho_ti_kg_m3 * ti_h
        liquid = solid + ag * self.rho_ag_solid_kg_m3 * self.Lf_J_kg
        return solid, liquid

    def temperature_from_enthalpy_density(self, enthalpy_density_J_m3, ag_fraction,
                                          initial_temperature_K=None, max_iterations=32):
        target, ag = np.broadcast_arrays(np.asarray(enthalpy_density_J_m3, dtype=float),
                                         np.asarray(ag_fraction, dtype=float))
        if np.any(~np.isfinite(target)):
            raise ValueError("enthalpy must be finite")
        solid_limit, liquid_limit = self.phase_enthalpy_limits_J_m3(ag)
        plateau = (ag > 1.0e-14) & (target >= solid_limit) & (target <= liquid_limit)
        below = target < solid_limit
        lo = np.full(target.shape, 100.0)
        hi = np.full(target.shape, self.Tm_K)
        lo = np.where(below, lo, self.Tm_K)
        hi = np.where(below, hi, self.ti_Tmax_K if np.any(ag < 1.0 - 1e-14) else self.Tm_K + 1500.0)
        if initial_temperature_K is not None:
            guess = np.broadcast_to(np.asarray(initial_temperature_K, dtype=float), target.shape).copy()
        else:
            c = self.volumetric_capacity_J_m3_K(np.full(target.shape, self.Tm_K), ag)
            guess = self.Tm_K + (target - np.where(below, solid_limit, liquid_limit)) / np.maximum(c, 1.0)
        t = np.where(plateau, self.Tm_K, np.minimum(np.maximum(guess, lo), hi))
        active = ~plateau
        for _ in range(max_iterations):
            h = self.enthalpy_density_J_m3(t, ag)
            error = h - target
            cp = np.maximum(self.volumetric_capacity_J_m3_K(t, ag), 1.0)
            converged = np.abs(error) <= 2.0e-12 * np.maximum(np.abs(target), 1.0e6)
            active_now = active & ~converged
            if not np.any(active_now):
                break
            too_high = error > 0.0
            hi = np.where(active_now & too_high, t, hi)
            lo = np.where(active_now & ~too_high, t, lo)
            newton = t - error / cp
            midpoint = 0.5 * (lo + hi)
            valid_newton = (newton > lo) & (newton < hi) & np.isfinite(newton)
            t = np.where(active_now, np.where(valid_newton, newton, midpoint), t)
        residual = np.abs(self.enthalpy_density_J_m3(t, ag) - target)
        bad = active & (residual > 5.0e-9 * np.maximum(np.abs(target), 1.0e6))
        if np.any(bad):
            raise RuntimeError(f"enthalpy inversion failed for {np.count_nonzero(bad)} cells")
        return np.where(plateau, self.Tm_K, t)

    def liquid_fraction_from_enthalpy(self, enthalpy_density_J_m3, ag_fraction):
        h, ag = np.broadcast_arrays(np.asarray(enthalpy_density_J_m3, dtype=float),
                                    np.asarray(ag_fraction, dtype=float))
        hs, hl = self.phase_enthalpy_limits_J_m3(ag)
        latent = np.where(ag > 1.0e-14, hl - hs, 1.0)
        return np.where(ag > 1.0e-14, np.clip((h - hs) / latent, 0.0, 1.0), 0.0)


class IsothermalActiveSetFVM(ImplicitEnthalpyFVM):
    """Matrix-free GMRES on enthalpy with an active isothermal phase plateau."""

    def __init__(self, ag_fraction, spacing_m, materials=None, **kwargs):
        self.isothermal_materials = IsothermalEnthalpyMaterial(materials)
        super().__init__(ag_fraction, spacing_m, materials=self.isothermal_materials,
                         initial_temperature_K=kwargs.pop("initial_temperature_K", 300.0),
                         **kwargs)

    def liquid_fraction_field(self):
        return self.materials.liquid_fraction_from_enthalpy(
            self.enthalpy_density_J_m3, self.ag_fraction)

    def advance(self, dt_s, source_W_m3=0.0, boundary=None):
        if dt_s <= 0.0 or not np.isfinite(dt_s):
            raise ValueError("dt_s must be finite and positive")
        boundary = boundary or BoundarySet()
        boundary.validate(self.ndim)
        source = np.broadcast_to(np.asarray(source_W_m3, dtype=np.float64), self.shape)
        if np.any(~np.isfinite(source)):
            raise ValueError("source must be finite")
        h_old = self.enthalpy_density_J_m3
        h = h_old.copy()
        start = time.perf_counter()
        total_linear_iterations = 0
        line_search_fallbacks = 0
        residual_norm = np.inf
        for nonlinear_iteration in range(1, self.max_newton + 1):
            t = self.materials.temperature_from_enthalpy_density(h, self.ag_fraction,
                                                                  self.temperature_K)
            k = self.materials.conductivity_from_enthalpy(t, self.ag_fraction, h)
            faces, bfaces = self._face_conductances_density(k, boundary)
            conduction = self._net_conduction_density(t, faces, bfaces, boundary)
            residual = h - h_old - dt_s * (conduction + source)
            scale = max(float(np.max(np.abs(h_old))), float(np.max(np.abs(dt_s * source))),
                        float(np.max(np.abs(dt_s * conduction))), 1.0e5)
            residual_norm = float(np.max(np.abs(residual)) / scale)
            if residual_norm <= self.nonlinear_rtol:
                break
            capacity = self.materials.volumetric_capacity_J_m3_K(t, self.ag_fraction)
            hs, hl = self.materials.phase_enthalpy_limits_J_m3(self.ag_fraction)
            liquid_active = (self.ag_fraction > 1.0e-14) & (h >= hs) & (h <= hl)
            inverse_capacity = np.where(liquid_active, 0.0, 1.0 / np.maximum(capacity, 1.0))

            def matvec(flat):
                delta_h = flat.reshape(self.shape)
                delta_t = inverse_capacity * delta_h
                return (delta_h + dt_s * self._apply_laplacian(delta_t, faces, bfaces)).ravel()

            operator = LinearOperator((self.ag_fraction.size, self.ag_fraction.size),
                                      matvec=matvec, dtype=np.float64)
            diagonal_a = self._jacobi_diagonal(faces, bfaces)
            diagonal = 1.0 + dt_s * diagonal_a * inverse_capacity
            preconditioner = LinearOperator((self.ag_fraction.size, self.ag_fraction.size),
                                            matvec=lambda x: x / diagonal.ravel(),
                                            dtype=np.float64)
            counter = [0]
            def callback(_):
                counter[0] += 1
            delta, info = gmres(operator, -residual.ravel(), M=preconditioner,
                                rtol=self.linear_rtol, atol=0.0,
                                restart=min(40, self.ag_fraction.size),
                                maxiter=self.max_cg, callback=callback,
                                callback_type="pr_norm")
            total_linear_iterations += counter[0]
            if info != 0:
                raise RuntimeError(f"active-set GMRES failed (info={info})")
            delta = delta.reshape(self.shape)
            damping = 1.0
            accepted = False
            last_candidate_norm = np.inf
            candidate_trace = []
            for _ in range(28):
                candidate_h = h + damping * delta
                try:
                    candidate_t = self.materials.temperature_from_enthalpy_density(
                        candidate_h, self.ag_fraction, t)
                    candidate_k = self.materials.conductivity_from_enthalpy(
                        candidate_t, self.ag_fraction, candidate_h)
                    cf, cb = self._face_conductances_density(candidate_k, boundary)
                    cr = candidate_h - h_old - dt_s * (
                        self._net_conduction_density(candidate_t, cf, cb, boundary) + source)
                    candidate_norm = float(np.max(np.abs(cr)) / scale)
                except (ValueError, RuntimeError):
                    candidate_norm = np.inf
                last_candidate_norm = candidate_norm
                if len(candidate_trace) < 6:
                    candidate_trace.append((float(damping), float(candidate_norm)))
                if candidate_norm < residual_norm or candidate_norm <= self.nonlinear_rtol:
                    h = candidate_h
                    residual_norm = candidate_norm
                    accepted = True
                    break
                damping *= 0.5
            if not accepted:
                # k(T,f_l) varies sharply near the candidate transition. If the
                # frozen-k Newton direction is not a descent direction, try a
                # diagonally preconditioned residual step before rejecting dt.
                line_search_fallbacks += 1
                fallback_delta = -residual / diagonal
                damping = 1.0
                fallback_trace = []
                for _ in range(32):
                    candidate_h = h + damping * fallback_delta
                    try:
                        candidate_t = self.materials.temperature_from_enthalpy_density(
                            candidate_h, self.ag_fraction, t)
                        candidate_k = self.materials.conductivity_from_enthalpy(
                            candidate_t, self.ag_fraction, candidate_h)
                        cf, cb = self._face_conductances_density(candidate_k, boundary)
                        cr = candidate_h - h_old - dt_s * (
                            self._net_conduction_density(candidate_t, cf, cb, boundary) + source)
                        candidate_norm = float(np.max(np.abs(cr)) / scale)
                    except (ValueError, RuntimeError):
                        candidate_norm = np.inf
                    if len(fallback_trace) < 8:
                        fallback_trace.append((float(damping), float(candidate_norm)))
                    if candidate_norm < residual_norm or candidate_norm <= self.nonlinear_rtol:
                        h = candidate_h
                        residual_norm = candidate_norm
                        accepted = True
                        break
                    damping *= 0.5
            if not accepted:
                raise RuntimeError(f"active-set enthalpy line search failed: residual={residual_norm:.3e}, "
                                   f"fallback={fallback_trace}")
        else:
            raise RuntimeError(f"active-set enthalpy did not converge: {residual_norm:.3e}")

        t = self.materials.temperature_from_enthalpy_density(h, self.ag_fraction,
                                                              self.temperature_K)
        k = self.materials.conductivity_from_enthalpy(t, self.ag_fraction, h)
        faces, bfaces = self._face_conductances_density(k, boundary)
        final_conduction = self._net_conduction_density(t, faces, bfaces, boundary)
        final_residual = h - h_old - dt_s * (final_conduction + source)
        residual_norm = float(np.max(np.abs(final_residual)) / max(
            float(np.max(np.abs(h_old))), float(np.max(np.abs(dt_s * source))),
            float(np.max(np.abs(dt_s * final_conduction))), 1.0e5))
        if residual_norm > max(self.nonlinear_rtol * 1.05, 1.0e-12):
            raise RuntimeError(f"active-set final residual too high: {residual_norm:.3e}")
        ag_liquid = self.materials.liquid_fraction_from_enthalpy(h, self.ag_fraction)
        if np.min(ag_liquid) < -1e-12 or np.max(ag_liquid) > 1.0 + 1e-12:
            raise RuntimeError("active-set liquid fraction outside [0,1]")
        if np.any(self.ag_fraction < 1.0 - 1e-14) and np.max(t) > self.materials.ti_Tmax_K + 1e-8:
            raise RuntimeError("Ti3SiC2 candidate temperature limit exceeded")
        source_step = dt_s * float(np.sum(source) * self.volume_m3)
        boundary_rate = 0.0
        for key, gb in self._boundary_face_conductance_density(k, boundary).items():
            boundary_rate += float(np.sum(gb * (t - float(boundary.dirichlet_K[key])))
                                   * self.volume_m3)
        boundary_step = dt_s * boundary_rate
        storage_step = float(np.sum(h - h_old) * self.volume_m3)
        self.temperature_K = t
        self.enthalpy_density_J_m3 = h
        self.time_s += dt_s
        self.source_energy_J += source_step
        self.boundary_energy_out_J += boundary_step
        self.step_count += 1
        stored = float(np.sum(h) * self.volume_m3)
        energy_residual = stored - self.initial_stored_enthalpy_J - self.source_energy_J + self.boundary_energy_out_J
        return {
            "time_s": self.time_s, "dt_s": dt_s,
            "nonlinear_iterations": nonlinear_iteration,
            "pcg_iterations_total": total_linear_iterations,
            "line_search_fallbacks": line_search_fallbacks,
            "nonlinear_relative_residual": residual_norm,
            "max_temperature_K": float(np.max(t)),
            "ag_liquid_volume_fraction": float(np.sum(self.ag_fraction * ag_liquid)
                                                  / max(float(np.sum(self.ag_fraction)), 1.0e-30)),
            "max_ag_liquid_fraction": float(np.max(ag_liquid)),
            "source_energy_step_J": source_step,
            "boundary_energy_out_step_J": boundary_step,
            "storage_change_step_J": storage_step,
            "total_stored_enthalpy_J": stored,
            "cumulative_source_energy_J": self.source_energy_J,
            "cumulative_boundary_out_J": self.boundary_energy_out_J,
            "energy_residual_J": energy_residual,
            "step_wall_seconds": time.perf_counter() - start,
        }
