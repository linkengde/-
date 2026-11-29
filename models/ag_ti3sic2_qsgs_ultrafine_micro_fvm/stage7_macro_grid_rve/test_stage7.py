"""Focused verification for Stage 7 mesh and macro-to-RVE mapping helpers."""
from __future__ import annotations

import sys
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent
MACRO = PROJECT / "macroscopic_contact"
sys.path.insert(0, str(MACRO))

from stage7_macro_grid_rve.mesh_metrics import (  # noqa: E402
    build_local_refined_faces,
    temperature_metrics,
    volume_weighted_quantile,
)
from stage7_macro_grid_rve.macro_rve_boundary import map_macro_faces  # noqa: E402
from stage7_macro_grid_rve.nonuniform_axisymmetric import (  # noqa: E402
    NonuniformAxisymmetricEnthalpyFVM,
)


class _ConstantMaterials:
    def enthalpy_density_J_m3(self, temperature_K, ag_fraction):
        return 1.0e6 * np.asarray(temperature_K, dtype=float)

    def volumetric_capacity_J_m3_K(self, temperature_K, ag_fraction):
        return np.full_like(np.asarray(temperature_K, dtype=float), 1.0e6)


class _ConstantConductivity:
    temperature_K = np.array([200.0, 2000.0])

    def evaluate(self, temperature_K):
        shape = np.asarray(temperature_K).shape
        return np.full(shape, 10.0), np.full(shape, 10.0)

    def evaluate_with_derivative(self, temperature_K):
        kr, kz = self.evaluate(temperature_K)
        return kr, kz, np.zeros_like(kr), np.zeros_like(kz)


class Stage7Tests(unittest.TestCase):
    def test_local_refinement_meshes_and_source_anchor(self):
        expected = ((30.0, 12.5, 47, 82), (15.0, 6.25, 79, 124),
                    (7.5, 3.125, 141, 206))
        for dr_um, dz_um, nr, nz in expected:
            r, z = build_local_refined_faces(3e-3, 6e-3, 0.6e-3,
                                              dr_um*1e-6, dz_um*1e-6)
            self.assertEqual((r.size-1, z.size-1), (nr, nz))
            self.assertEqual(r[0], 0.0)
            self.assertAlmostEqual(r[-1], 3e-3)
            self.assertAlmostEqual(z[0], 0.0)
            self.assertAlmostEqual(z[-1], 6e-3)
            self.assertTrue(np.all(np.diff(r) > 0.0))
            self.assertTrue(np.all(np.diff(z) > 0.0))
            self.assertTrue(np.any(np.isclose(r, 0.6e-3, rtol=0, atol=1e-15)))

    def test_manufactured_linear_steady_field_on_nonuniform_grid(self):
        r, z = build_local_refined_faces(3e-3, 6e-3, 0.6e-3, 30e-6, 12.5e-6)
        solver = NonuniformAxisymmetricEnthalpyFVM(
            r, z, _ConstantMaterials(), _ConstantConductivity(), 300.0
        )
        solver.solve_steady({
            "z_low": {"type": "dirichlet", "temperature_K": 300.0},
            "z_high": {"type": "dirichlet", "temperature_K": 310.0},
        })
        exact = 300.0 + 10.0 * solver.z_centers[None, :] / solver.height_m
        self.assertLess(float(np.max(np.abs(solver.temperature_K-exact))), 1e-8)

    def test_surface_source_integrates_to_requested_power(self):
        r, z = build_local_refined_faces(3e-3, 6e-3, 0.6e-3, 30e-6, 12.5e-6)
        solver = NonuniformAxisymmetricEnthalpyFVM(
            r, z, _ConstantMaterials(), _ConstantConductivity(), 300.0
        )
        _, power = solver.top_disk_gaussian_flux(0.6e-3, 10.0, 0.25e-3)
        self.assertAlmostEqual(power, 10.0, places=12)

    def test_transient_energy_closure_and_temperature_metrics(self):
        r = np.linspace(0.0, 1.0e-3, 9)
        z = np.linspace(0.0, 1.0e-3, 13)
        solver = NonuniformAxisymmetricEnthalpyFVM(
            r, z, _ConstantMaterials(), _ConstantConductivity(), 300.0
        )
        top_flux = np.full(solver.nr, 1.0e4)
        record = solver.advance_implicit(1e-4, boundary_conditions={
            "z_low": {"type": "dirichlet", "temperature_K": 300.0},
            "z_high": {"type": "heat_flux", "heat_flux_in_W_m2": top_flux},
        })
        self.assertLess(record["normalized_energy_residual"], 1e-8)
        self.assertTrue(np.all(np.isfinite(solver.temperature_K)))
        metrics = temperature_metrics(solver, source_radius_m=0.6e-3,
                                      hotspot_depth_m=0.2e-3)
        self.assertGreaterEqual(metrics["Tmax_K"], metrics["T99_9_K"])
        self.assertGreaterEqual(metrics["T99_9_K"], metrics["T99_K"])
        self.assertGreater(metrics["fixed_hotspot_volume_m3"], 0.0)
        self.assertAlmostEqual(volume_weighted_quantile([1, 2, 3], [1, 8, 1], 95), 3.0)

    def test_all_face_mapping_signs_and_constant_temperature(self):
        r = np.linspace(0.05e-3, 2.95e-3, 20)
        z = np.linspace(0.1e-3, 5.9e-3, 24)
        temperature = np.full((2, r.size, z.size), 321.5)
        qr = np.full_like(temperature, 100.0)
        qz = np.full_like(temperature, 200.0)
        t_faces, q_faces = map_macro_faces(
            r, z, temperature, qr, qz, 1.5e-3, 3e-3, 200e-6
        )
        for face in t_faces:
            np.testing.assert_allclose(t_faces[face], [321.5, 321.5])
        np.testing.assert_allclose(q_faces["x_low"], [100, 100])
        np.testing.assert_allclose(q_faces["x_high"], [-100, -100])
        np.testing.assert_allclose(q_faces["y_low"], [0, 0])
        np.testing.assert_allclose(q_faces["y_high"], [0, 0])
        np.testing.assert_allclose(q_faces["z_low"], [200, 200])
        np.testing.assert_allclose(q_faces["z_high"], [-200, -200])


if __name__ == "__main__":
    unittest.main()
