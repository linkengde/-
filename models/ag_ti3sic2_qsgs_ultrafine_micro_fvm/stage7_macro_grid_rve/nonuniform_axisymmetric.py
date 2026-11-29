#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Nonuniform axisymmetric enthalpy FVM isolated from the frozen Stage 6 solver."""
from __future__ import annotations

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve


class NonuniformAxisymmetricEnthalpyFVM:
    """r-z finite-volume enthalpy solver on cell-centred, nonuniform faces.

    Boundary flux is positive into the domain.  This Stage 7 implementation is
    additive: Stage 5/6 solver code and stored histories are left untouched.
    """

    def __init__(self, r_faces_m, z_faces_m, materials, conductivity_table,
                 initial_temperature_K=300.0, ag_volume_fraction=0.70):
        self.r_faces = np.asarray(r_faces_m, dtype=float)
        self.z_faces = np.asarray(z_faces_m, dtype=float)
        if (self.r_faces.ndim != 1 or self.z_faces.ndim != 1
                or self.r_faces.size < 3 or self.z_faces.size < 3
                or not np.isclose(self.r_faces[0], 0.0)
                or np.any(np.diff(self.r_faces) <= 0.0)
                or np.any(np.diff(self.z_faces) <= 0.0)):
            raise ValueError("r/z faces must be strictly increasing and start at r=0")
        if not np.isclose(ag_volume_fraction, 0.70):
            raise ValueError("Stage 7 macro validation fixes Ag volume fraction at 0.70")
        self.nr, self.nz = self.r_faces.size - 1, self.z_faces.size - 1
        self.radius_m, self.height_m = float(self.r_faces[-1]), float(self.z_faces[-1])
        # Radial centers are annular-volume centroids; z cells are Cartesian.
        ri, ro = self.r_faces[:-1], self.r_faces[1:]
        self.r_centers = (2.0 / 3.0) * (ro**3 - ri**3) / (ro**2 - ri**2)
        self.z_centers = 0.5 * (self.z_faces[:-1] + self.z_faces[1:])
        self.dr_cells = np.diff(self.r_faces)
        self.dz_cells = np.diff(self.z_faces)
        self.annulus_area_m2 = np.pi * (ro**2 - ri**2)
        self.volumes_m3 = self.annulus_area_m2[:, None] * self.dz_cells[None, :]
        self.materials = materials
        self.conductivity_table = conductivity_table
        self.ag_volume_fraction = float(ag_volume_fraction)
        self.temperature_K = np.full((self.nr, self.nz), float(initial_temperature_K))
        self.time_s = 0.0
        self._prepare_pattern()

    def _prepare_pattern(self):
        index = np.arange(self.nr * self.nz, dtype=np.int64).reshape(self.nr, self.nz)
        ra, rb = index[:-1, :].ravel(), index[1:, :].ravel()
        za, zb = index[:, :-1].ravel(), index[:, 1:].ravel()
        boundary = (index[0, :].ravel(), index[-1, :].ravel(),
                    index[:, 0].ravel(), index[:, -1].ravel())
        self._boundary_indices = boundary
        self._rows = np.concatenate((index.ravel(), ra, rb, za, zb, *boundary))
        self._cols = np.concatenate((index.ravel(), rb, ra, zb, za, *boundary))

    def _conductive_operator(self, temperature_K, boundary_conditions,
                             with_jacobian_correction=False):
        t = np.asarray(temperature_K, dtype=float)
        if with_jacobian_correction:
            kr, kz, dkr, dkz = self.conductivity_table.evaluate_with_derivative(t)
        else:
            kr, kz = self.conductivity_table.evaluate(t)
        index = self._boundary_indices
        rhs = np.zeros(t.size, dtype=float)
        flat = t.ravel()
        boundary_power_in = 0.0

        # Conductance at a radial face: annular face area divided by the two
        # half-cell thermal resistances.  Distances are local and nonuniform.
        rf = self.r_faces[1:-1, None]
        r_left = rf - self.r_centers[:-1, None]
        r_right = self.r_centers[1:, None] - rf
        radial_area = 2.0 * np.pi * rf * self.dz_cells[None, :]
        radial_resistance = r_left / kr[:-1, :] + r_right / kr[1:, :]
        gr = radial_area / radial_resistance

        zf = self.z_faces[None, 1:-1]
        z_low = zf - self.z_centers[None, :-1]
        z_high = self.z_centers[None, 1:] - zf
        axial_area = self.annulus_area_m2[:, None]
        axial_resistance = z_low / kz[:, :-1] + z_high / kz[:, 1:]
        gz = axial_area / axial_resistance

        diagonal = np.zeros((self.nr, self.nz), dtype=float)
        diagonal[:-1, :] += gr; diagonal[1:, :] += gr
        diagonal[:, :-1] += gz; diagonal[:, 1:] += gz
        if with_jacobian_correction:
            dgr_a = radial_area * r_left * dkr[:-1, :] / kr[:-1, :]**2 / radial_resistance**2
            dgr_b = radial_area * r_right * dkr[1:, :] / kr[1:, :]**2 / radial_resistance**2
            dr_delta = t[:-1, :] - t[1:, :]
            dr_diag_a, dr_diag_b = dgr_a * dr_delta, -dgr_b * dr_delta
            dr_off_a, dr_off_b = dgr_b * dr_delta, -dgr_a * dr_delta
            dgz_a = axial_area * z_low * dkz[:, :-1] / kz[:, :-1]**2 / axial_resistance**2
            dgz_b = axial_area * z_high * dkz[:, 1:] / kz[:, 1:]**2 / axial_resistance**2
            dz_delta = t[:, :-1] - t[:, 1:]
            dz_diag_a, dz_diag_b = dgz_a * dz_delta, -dgz_b * dz_delta
            dz_off_a, dz_off_b = dgz_b * dz_delta, -dgz_a * dz_delta
            d_diagonal = np.zeros_like(t)
            d_diagonal[:-1, :] += dr_diag_a; d_diagonal[1:, :] += dr_diag_b
            d_diagonal[:, :-1] += dz_diag_a; d_diagonal[:, 1:] += dz_diag_b
        else:
            d_diagonal = np.zeros_like(t)
            dr_off_a = dr_off_b = np.zeros_like(gr)
            dz_off_a = dz_off_b = np.zeros_like(gz)

        allowed = {"r_low", "r_high", "z_low", "z_high"}
        if set(boundary_conditions) - allowed:
            raise ValueError("unknown axisymmetric boundary face")
        bdiag, bd_d = [], []
        boundary_specs = (
            ("r_low", 0, 2.0*np.pi*self.r_faces[0]*self.dz_cells,
             kr[0, :], dkr[0, :] if with_jacobian_correction else None,
             self.r_centers[0]-self.r_faces[0]),
            ("r_high", 1, 2.0*np.pi*self.r_faces[-1]*self.dz_cells,
             kr[-1, :], dkr[-1, :] if with_jacobian_correction else None,
             self.r_faces[-1]-self.r_centers[-1]),
            ("z_low", 2, self.annulus_area_m2, kz[:, 0],
             dkz[:, 0] if with_jacobian_correction else None,
             self.z_centers[0]-self.z_faces[0]),
            ("z_high", 3, self.annulus_area_m2, kz[:, -1],
             dkz[:, -1] if with_jacobian_correction else None,
             self.z_faces[-1]-self.z_centers[-1]),
        )
        for name, face_index, areas, conductivity, dk, distance in boundary_specs:
            spec = boundary_conditions.get(name, {"type": "insulated"})
            kind = spec.get("type", "insulated")
            ar = np.asarray(areas, dtype=float)
            g = np.zeros_like(ar)
            dg = np.zeros_like(ar)
            if kind == "dirichlet":
                temp_bc = float(spec["temperature_K"])
                g = conductivity * ar / distance
                if with_jacobian_correction:
                    dg = dk * ar / distance
                rhs[index[face_index]] += g * temp_bc
                boundary_power_in += float(np.dot(g, temp_bc-flat[index[face_index]]))
            elif kind == "heat_flux":
                q = np.broadcast_to(np.asarray(spec["heat_flux_in_W_m2"], dtype=float), ar.shape)
                if np.any(~np.isfinite(q)):
                    raise ValueError("boundary heat flux must be finite")
                power = q * ar
                rhs[index[face_index]] += power
                boundary_power_in += float(np.sum(power))
            elif kind in {"robin", "contact"}:
                ambient = float(spec["ambient_temperature_K"])
                h = float(spec.get("heat_transfer_W_m2_K", np.inf))
                contact_r = float(spec.get("contact_resistance_m2_K_W", 0.0))
                if h <= 0.0 or contact_r < 0.0 or not np.isfinite(contact_r):
                    raise ValueError("invalid Robin/contact boundary resistance")
                resistance = distance / conductivity + contact_r
                if np.isfinite(h):
                    resistance += 1.0 / h
                g = ar / resistance
                if with_jacobian_correction:
                    dg = ar * distance * dk / conductivity**2 / resistance**2
                rhs[index[face_index]] += g * ambient
                boundary_power_in += float(np.dot(g, ambient-flat[index[face_index]]))
            elif kind != "insulated":
                raise ValueError(f"unsupported boundary type {kind!r}")
            bdiag.append(g)
            if with_jacobian_correction:
                ambient = float(spec.get("temperature_K", spec.get("ambient_temperature_K", 0.0)))
                bd_d.append(dg * (flat[index[face_index]] - ambient))
            else:
                bd_d.append(np.zeros_like(g))

        values = np.concatenate((diagonal.ravel(), -gr.ravel(), -gr.ravel(),
                                 -gz.ravel(), -gz.ravel(), *bdiag))
        shape = (self.nr*self.nz, self.nr*self.nz)
        matrix = coo_matrix((values, (self._rows, self._cols)), shape=shape).tocsr()
        if with_jacobian_correction:
            corr_values = np.concatenate((d_diagonal.ravel(), dr_off_a.ravel(), dr_off_b.ravel(),
                                          dz_off_a.ravel(), dz_off_b.ravel(), *bd_d))
            correction = coo_matrix((corr_values, (self._rows, self._cols)), shape=shape).tocsr()
            return matrix, rhs, boundary_power_in, correction
        return matrix, rhs, boundary_power_in

    def _integrated_boundary_power(self, temperature_K, boundary_conditions):
        _, _, power = self._conductive_operator(temperature_K, boundary_conditions)
        # The assembled boundary power was evaluated at the passed state.
        return power

    def solve_steady(self, boundary_conditions, source_W_m3=0.0,
                     max_iterations=40, tolerance=1e-10):
        source = np.broadcast_to(np.asarray(source_W_m3, float), self.temperature_K.shape)
        t = self.temperature_K.copy()
        for iteration in range(1, max_iterations+1):
            matrix, rhs, _ = self._conductive_operator(t, boundary_conditions)
            rhs += source.ravel()*self.volumes_m3.ravel()
            updated = spsolve(matrix, rhs).reshape(t.shape)
            if np.max(np.abs(updated-t)) <= tolerance*max(1.0,float(np.max(np.abs(updated)))):
                t = updated
                break
            t = 0.5*t+0.5*updated
        else:
            raise RuntimeError("nonuniform steady Picard iteration did not converge")
        self.temperature_K = t
        return {"iterations": iteration, "temperature_K": t.copy(),
                "maximum_temperature_K": float(np.max(t)),
                "minimum_temperature_K": float(np.min(t))}

    @property
    def total_enthalpy_J(self):
        h = self.materials.enthalpy_density_J_m3(self.temperature_K, self.ag_volume_fraction)
        return float(np.sum(h*self.volumes_m3))

    def advance_implicit(self, dt_s, source_W_m3=0.0, boundary_conditions=None,
                         max_iterations=40, tolerance=2e-9, energy_tolerance=1e-8):
        if dt_s <= 0.0 or not np.isfinite(dt_s):
            raise ValueError("dt_s must be finite and positive")
        old = self.temperature_K.copy()
        old_h = self.materials.enthalpy_density_J_m3(old, self.ag_volume_fraction)
        source = np.broadcast_to(np.asarray(source_W_m3, dtype=float), old.shape)
        if np.any(~np.isfinite(source)):
            raise ValueError("source must be finite")
        source_power = float(np.sum(source*self.volumes_m3))
        bc = boundary_conditions or {}
        t = old.copy()
        converged = False
        for iteration in range(1, max_iterations+1):
            kmat, rhs, boundary_power, kcorr = self._conductive_operator(t, bc, True)
            h = self.materials.enthalpy_density_J_m3(t, self.ag_volume_fraction)
            capacity = self.materials.volumetric_capacity_J_m3_K(t, self.ag_volume_fraction)
            hdiag = capacity*self.volumes_m3/dt_s
            residual = ((h-old_h)*self.volumes_m3/dt_s
                        + kmat.dot(t.ravel()).reshape(t.shape) - rhs.reshape(t.shape)
                        - source*self.volumes_m3)
            scale = max(abs(source_power), abs(boundary_power), abs(self.total_enthalpy_J)/dt_s, 1e-16)
            norm = float(np.max(np.abs(residual)))
            storage_iter = float(np.sum((h-old_h)*self.volumes_m3))
            eiter = storage_iter-dt_s*(source_power+boundary_power)
            escale = max(abs(storage_iter), dt_s*abs(source_power), dt_s*abs(boundary_power), 1e-30)
            if norm <= tolerance*scale and abs(eiter)/escale <= energy_tolerance:
                converged = True
                break
            diag = coo_matrix((hdiag.ravel(),
                (np.arange(t.size), np.arange(t.size))), shape=(t.size, t.size)).tocsr()
            delta = spsolve(kmat+kcorr+diag, -residual.ravel()).reshape(t.shape)
            damping, accepted = 1.0, False
            while damping >= 1.0/64.0:
                trial = t+damping*delta
                low = float(self.conductivity_table.temperature_K[0])
                high = float(self.conductivity_table.temperature_K[-1])
                eps = 1e-10*max(1.0, abs(low), abs(high))
                if np.any(trial < low-eps) or np.any(trial > high+eps):
                    damping *= 0.5
                    continue
                trial = np.clip(trial, low, high)
                th = self.materials.enthalpy_density_J_m3(trial, self.ag_volume_fraction)
                tk, trhs, _, _ = self._conductive_operator(trial, bc, True)
                tr = ((th-old_h)*self.volumes_m3/dt_s
                      +tk.dot(trial.ravel()).reshape(trial.shape)-trhs.reshape(trial.shape)
                      -source*self.volumes_m3)
                if float(np.max(np.abs(tr))) < norm:
                    t, accepted = trial, True
                    break
                damping *= 0.5
            if not accepted:
                raise RuntimeError(f"nonlinear damping failed at iteration {iteration}; residual={norm:g}")
        if not converged:
            raise RuntimeError(f"nonuniform macro Newton failed after {max_iterations} iterations")
        new_h = self.materials.enthalpy_density_J_m3(t, self.ag_volume_fraction)
        storage = float(np.sum((new_h-old_h)*self.volumes_m3))
        boundary_power = self._integrated_boundary_power(t, bc)
        residual_j = storage-dt_s*(source_power+boundary_power)
        denominator = max(abs(storage), dt_s*abs(source_power), dt_s*abs(boundary_power), 1e-30)
        normalized = abs(residual_j)/denominator
        if normalized > energy_tolerance:
            raise RuntimeError(f"energy closure failed: {normalized:g}")
        self.temperature_K = t
        self.time_s += dt_s
        return {"time_s": self.time_s, "nonlinear_iterations": iteration,
                "storage_change_J": storage, "source_power_W": source_power,
                "boundary_power_in_W": boundary_power, "energy_residual_J": residual_j,
                "normalized_energy_residual": normalized,
                "maximum_temperature_K": float(np.max(t)),
                "minimum_temperature_K": float(np.min(t))}

    def top_disk_gaussian_flux(self, source_radius_m, total_power_W, gaussian_radius_m):
        """Annulus-integrated truncated Gaussian, normalized to an exact total power."""
        if source_radius_m <= 0.0 or total_power_W < 0.0 or gaussian_radius_m <= 0.0:
            raise ValueError("source dimensions/power are invalid")
        rlo, rhi = self.r_faces[:-1], self.r_faces[1:]
        upper = np.minimum(rhi, source_radius_m)
        active = rlo < source_radius_m
        norm = 1.0-np.exp(-(source_radius_m/gaussian_radius_m)**2)
        power = np.zeros(self.nr)
        power[active] = total_power_W*(np.exp(-(rlo[active]/gaussian_radius_m)**2)
            -np.exp(-(upper[active]/gaussian_radius_m)**2))/norm
        q = power/self.annulus_area_m2
        return q, float(np.sum(q*self.annulus_area_m2))

    def cell_centered_heat_flux(self, temperature_K=None):
        t = self.temperature_K if temperature_K is None else np.asarray(temperature_K, dtype=float)
        kr, kz = self.conductivity_table.evaluate(t)
        qr, qz = np.zeros_like(t), np.zeros_like(t)
        if self.nr > 1:
            rf = self.r_faces[1:-1, None]
            dl = rf-self.r_centers[:-1, None]
            dr = self.r_centers[1:, None]-rf
            resistance = dl/kr[:-1, :]+dr/kr[1:, :]
            face_q = -(t[1:, :]-t[:-1, :])/resistance
            qr[:-1, :] += 0.5*face_q; qr[1:, :] += 0.5*face_q
        if self.nz > 1:
            zf = self.z_faces[None, 1:-1]
            dl = zf-self.z_centers[None, :-1]
            dr = self.z_centers[None, 1:]-zf
            resistance = dl/kz[:, :-1]+dr/kz[:, 1:]
            face_q = -(t[:, 1:]-t[:, :-1])/resistance
            qz[:, :-1] += 0.5*face_q; qz[:, 1:] += 0.5*face_q
        return qr, qz
