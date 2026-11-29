"""Axisymmetric r-z finite-volume preparation for contact-scale conduction.

No physical contact dimensions or arc load are assumed. Boundary values must
be supplied by the user; heat flux is positive into the computational domain.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve


@dataclass(frozen=True)
class Homogenized300K:
    """Candidate bulk properties for a 70/30 volume mixture at 300 K only."""
    ag_volume_fraction: float = 0.70
    ti3sic2_volume_fraction: float = 0.30
    effective_k_W_m_K: float = 254.891
    volumetric_capacity_J_m3_K: float = 2.481e6
    reference_temperature_K: float = 300.0
    valid_temperature_range_K: tuple[float, float] = (300.0, 300.0)
    source_note: str = "10 um QGS effective k mean across three seeds, ideal interface, 300 K candidate"

    def validate(self):
        if not np.isclose(self.ag_volume_fraction + self.ti3sic2_volume_fraction, 1.0):
            raise ValueError("phase fractions are volume fractions and must sum to one")
        if self.ag_volume_fraction <= 0 or self.ti3sic2_volume_fraction <= 0:
            raise ValueError("both phases must have positive volume fractions")
        if self.effective_k_W_m_K <= 0 or self.volumetric_capacity_J_m3_K <= 0:
            raise ValueError("homogenized properties must be positive")


class AxisymmetricFVM:
    """Cell-centered finite-volume conduction on a uniform cylindrical r-z grid."""

    def __init__(self, nr: int, nz: int, radius_m: float | None, height_m: float | None,
                 conductivity_W_m_K: float, volumetric_capacity_J_m3_K: float,
                 initial_temperature_K: float = 300.0):
        if radius_m is None or height_m is None:
            raise ValueError("radius_m and height_m are required; nulls are setup placeholders only")
        if nr < 1 or nz < 1 or radius_m <= 0 or height_m <= 0:
            raise ValueError("grid counts and physical dimensions must be positive")
        if conductivity_W_m_K <= 0 or volumetric_capacity_J_m3_K <= 0:
            raise ValueError("conductivity and capacity must be positive")
        self.nr, self.nz = int(nr), int(nz)
        self.radius_m, self.height_m = float(radius_m), float(height_m)
        self.dr, self.dz = self.radius_m / nr, self.height_m / nz
        self.k = float(conductivity_W_m_K)
        self.capacity = float(volumetric_capacity_J_m3_K)
        self.temperature_K = np.full((nr, nz), float(initial_temperature_K), dtype=float)
        self.r_faces = np.linspace(0.0, self.radius_m, nr + 1)
        self.r_centers = 0.5 * (self.r_faces[:-1] + self.r_faces[1:])
        self.z_faces = np.linspace(0.0, self.height_m, nz + 1)
        self.z_centers = 0.5 * (self.z_faces[:-1] + self.z_faces[1:])
        self.volumes_m3 = np.pi * (self.r_faces[1:] ** 2 - self.r_faces[:-1] ** 2)[:, None] * self.dz
        self.volumes_m3 = np.broadcast_to(self.volumes_m3, (nr, nz)).copy()
        self.time_s = 0.0

    def _idx(self, i, j):
        return i * self.nz + j

    def _assemble(self, boundary_conditions: dict | None = None, dt_s: float | None = None):
        bc = boundary_conditions or {}
        allowed = {"r_low", "r_high", "z_low", "z_high"}
        if set(bc) - allowed:
            raise ValueError(f"unknown boundary faces: {sorted(set(bc) - allowed)}")
        rows, cols, values = [], [], []
        rhs = np.zeros((self.nr, self.nz), dtype=float)

        def add(i, j, coefficient):
            if coefficient == 0:
                return
            a, b = self._idx(*i), self._idx(*j)
            rows.extend((a, a, b, b))
            cols.extend((a, b, b, a))
            values.extend((coefficient, -coefficient, coefficient, -coefficient))

        # Radial internal faces: area = 2 pi r dz.
        for i in range(self.nr - 1):
            area = 2.0 * np.pi * self.r_faces[i + 1] * self.dz
            conductance = self.k * area / self.dr
            for j in range(self.nz):
                add((i, j), (i + 1, j), conductance)
        # Axial internal faces: annular area = pi (r_o^2 - r_i^2).
        for i in range(self.nr):
            area = np.pi * (self.r_faces[i + 1] ** 2 - self.r_faces[i] ** 2)
            conductance = self.k * area / self.dz
            for j in range(self.nz - 1):
                add((i, j), (i, j + 1), conductance)

        def face(i, j, name, area, distance):
            spec = bc.get(name)
            if spec is None or spec.get("type", "insulated") == "insulated":
                return
            kind = spec.get("type")
            if kind == "dirichlet":
                if "heat_flux_in_W_m2" in spec:
                    raise ValueError(f"{name} cannot prescribe both temperature and heat flux")
                temp = float(spec["temperature_K"])
                if not np.isfinite(temp):
                    raise ValueError("boundary temperature must be finite")
                g = self.k * area / distance
                index = self._idx(i, j)
                rows.append(index); cols.append(index); values.append(g)
                rhs[i, j] += g * temp
            elif kind == "heat_flux":
                if "temperature_K" in spec:
                    raise ValueError(f"{name} cannot prescribe both temperature and heat flux")
                q_in = float(spec["heat_flux_in_W_m2"])
                if not np.isfinite(q_in):
                    raise ValueError("heat flux must be finite")
                rhs[i, j] += q_in * area
            else:
                raise ValueError(f"unsupported boundary type {kind!r}; choose insulated, dirichlet, or heat_flux")

        # r=0 is the symmetry axis; its face area is zero by construction.
        for j in range(self.nz):
            face(0, j, "r_low", 0.0, 0.5 * self.dr)
            face(self.nr - 1, j, "r_high", 2.0 * np.pi * self.radius_m * self.dz, 0.5 * self.dr)
        for i in range(self.nr):
            area = np.pi * (self.r_faces[i + 1] ** 2 - self.r_faces[i] ** 2)
            face(i, 0, "z_low", area, 0.5 * self.dz)
            face(i, self.nz - 1, "z_high", area, 0.5 * self.dz)

        n = self.nr * self.nz
        matrix = coo_matrix((values, (rows, cols)), shape=(n, n)).tocsr()
        mass = self.capacity * self.volumes_m3.ravel()
        if dt_s is not None:
            if dt_s <= 0 or not np.isfinite(dt_s):
                raise ValueError("dt_s must be finite and positive")
            matrix = matrix + coo_matrix((mass / dt_s, (np.arange(n), np.arange(n))), shape=(n, n)).tocsr()
            rhs += (mass / dt_s * self.temperature_K.ravel()).reshape(self.nr, self.nz)
        return matrix, rhs.ravel()

    def solve_steady(self, boundary_conditions: dict | None = None,
                     volumetric_source_W_m3: np.ndarray | float = 0.0):
        matrix, rhs = self._assemble(boundary_conditions)
        source = np.broadcast_to(np.asarray(volumetric_source_W_m3, dtype=float), (self.nr, self.nz))
        if np.any(~np.isfinite(source)):
            raise ValueError("volumetric source must be finite")
        rhs += (source * self.volumes_m3).ravel()
        has_dirichlet = any(spec.get("type") == "dirichlet" for spec in (boundary_conditions or {}).values())
        if not has_dirichlet:
            raise ValueError("steady system needs a Dirichlet reference/sink; flux-only input has no steady state")
        self.temperature_K = spsolve(matrix, rhs).reshape((self.nr, self.nz))
        return self.temperature_K.copy()

    def advance_implicit(self, dt_s: float, boundary_conditions: dict | None = None,
                         volumetric_source_W_m3: np.ndarray | float = 0.0):
        matrix, rhs = self._assemble(boundary_conditions, dt_s)
        source = np.broadcast_to(np.asarray(volumetric_source_W_m3, dtype=float), (self.nr, self.nz))
        if np.any(~np.isfinite(source)):
            raise ValueError("volumetric source must be finite")
        rhs += (source * self.volumes_m3).ravel()
        self.temperature_K = spsolve(matrix, rhs).reshape((self.nr, self.nz))
        self.time_s += dt_s
        return self.temperature_K.copy()

    def top_disk_heat_source(self, radius_m: float, heat_flux_W_m2: float):
        """Return per-annulus flux and exact disk power for a uniform top-face flux."""
        if radius_m <= 0 or radius_m > self.radius_m or not np.isfinite(radius_m + heat_flux_W_m2):
            raise ValueError("disk radius must lie inside the macro radius and flux must be finite")
        overlap_r2 = np.maximum(0.0, np.minimum(self.r_faces[1:] ** 2, radius_m ** 2)
                                - self.r_faces[:-1] ** 2)
        overlap_area = np.pi * overlap_r2
        full_area = np.pi * (self.r_faces[1:] ** 2 - self.r_faces[:-1] ** 2)
        flux = heat_flux_W_m2 * overlap_area / full_area
        integrated_power = float(np.dot(flux, full_area))
        expected = heat_flux_W_m2 * np.pi * radius_m**2
        if not np.isclose(integrated_power, expected, rtol=2e-14, atol=1e-30):
            raise RuntimeError("disk-source annular area integration did not conserve power")
        return flux, overlap_area, integrated_power


def axial_linear_manufactured_error(nr=12, nz=40, radius_m=0.003, height_m=0.006,
                                    k=10.0, t_bottom=300.0, t_top=360.0):
    """Insulated sides, prescribed ends: the centered FV solution is linear in z."""
    model = AxisymmetricFVM(nr, nz, radius_m, height_m, k, 1.0e6)
    field = model.solve_steady({"z_low": {"type": "dirichlet", "temperature_K": t_bottom},
                                "z_high": {"type": "dirichlet", "temperature_K": t_top}})
    exact = t_bottom + (t_top - t_bottom) * model.z_centers[None, :] / height_m
    return float(np.max(np.abs(field - exact))), model
