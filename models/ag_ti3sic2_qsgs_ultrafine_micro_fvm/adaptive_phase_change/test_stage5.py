from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent
PHASE = PROJECT / "phase_change_validation"
MACRO = PROJECT / "macroscopic_contact"
for path in (str(HERE), str(PHASE), str(MACRO)):
    if path not in sys.path:
        sys.path.insert(0, path)
sys.path.insert(0, str(PROJECT))

from active_set_fvm import IsothermalActiveSetFVM
from adaptive_timestep import ErrorTolerances, StepDoublingController, _comparison
from source_integration import fixed_qsgs_source_across_grids
from axisymmetric_fvm import AxisymmetricFVM, axial_linear_manufactured_error
from axisymmetric_enthalpy import AxisymmetricEnthalpyFVM, RVEConductivityTable
from conservative_face_mapping import make_rve_boundary_history
import material_database_v2.material_model as database_material_model
_phase_material_model = sys.modules.get("material_model")
sys.modules["material_model"] = database_material_model
from run_macro_validation import _read_case_checkpoint, _save_case_checkpoint
if _phase_material_model is not None:
    sys.modules["material_model"] = _phase_material_model
from validate_homogeneous_mapping import run_validation as validate_homogeneous_mapping
from implicit_enthalpy_fvm import BoundarySet, ImplicitEnthalpyFVM
from material_model import CandidateMaterials
from material_database_v2.material_model import PankratzMaterials
from run_3d_phase_change import load_seed_ag
from rve_boundary_mapping import map_macro_history, mapped_energy_J, validate_nonoverlapping_windows


class Stage5Tests(unittest.TestCase):
    def test_macro_checkpoint_roundtrip_keeps_final_metrics_and_rss(self):
        state = {
            "completed_steps": 3, "temperature_K": np.arange(6.0).reshape(2, 3),
            "step_count": 3, "sum_iterations": 9, "max_iterations": 4,
            "max_energy_residual": 2.0e-10, "times": np.asarray([0.0, 1.0, 2.0, 3.0]),
            "mapping": {"mapped": [1.0, 2.0, 3.0, 4.0]},
            "sample_indices": np.asarray([0, 3]),
            "sample_temperatures_K": np.arange(12.0).reshape(2, 2, 3),
            "elapsed_wall_seconds": 12.5, "peak_rss_MiB": 321.0,
            "previous_peak_rss_MiB": 321.0,
            "case_result": {"final_maximum_temperature_K": 5.0},
        }
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "checkpoint.npz"
            _save_case_checkpoint(path, "test-config", state)
            restored = _read_case_checkpoint(path, "test-config")
        self.assertEqual(restored["completed_steps"], 3)
        self.assertEqual(restored["case_result"], state["case_result"])
        self.assertEqual(restored["peak_rss_MiB"], 321.0)
        self.assertEqual(restored["previous_peak_rss_MiB"], 321.0)
        np.testing.assert_array_equal(restored["temperature_K"], state["temperature_K"])
        np.testing.assert_array_equal(restored["sample_temperatures_K"], state["sample_temperatures_K"])

    def test_isothermal_single_cell_latent_plateau_and_energy(self):
        ag = np.ones(1)
        sim = IsothermalActiveSetFVM(ag, (1.0e-6,), initial_temperature_K=300.0)
        hs, hl = sim.materials.phase_enthalpy_limits_J_m3(ag)
        target = float(hs[0] + 0.37 * (hl[0] - hs[0]))
        dt = 1.0e-10
        rate = target / dt
        record = sim.advance(dt, rate)
        self.assertAlmostEqual(float(sim.temperature_K[0]), sim.materials.Tm_K, places=8)
        self.assertAlmostEqual(float(sim.liquid_fraction_field()[0]), 0.37, places=10)
        self.assertLess(abs(record["energy_residual_J"]), 1.0e-10)

    def test_active_set_bilayer_interface_and_energy(self):
        ag = np.r_[np.ones(8), np.zeros(8)]
        sim = IsothermalActiveSetFVM(ag, (1.0e-6,), initial_temperature_K=300.0,
                                     maximum_nonlinear_iterations=30,
                                     maximum_linear_iterations=100)
        bc = BoundarySet(dirichlet_K={"x_low": 380.0, "x_high": 300.0})
        record = sim.advance(1.0e-8, boundary=bc)
        self.assertTrue(np.all(np.isfinite(sim.temperature_K)))
        self.assertGreater(float(sim.temperature_K[0]), 300.0)
        self.assertGreater(float(sim.temperature_K[-1]), 300.0)
        self.assertLess(abs(record["energy_residual_J"]), 2.0e-6)

    def test_adaptive_trial_keeps_two_half_steps_and_event_alignment(self):
        sim = ImplicitEnthalpyFVM(np.ones(4), (1.0e-6,), initial_temperature_K=300.0)
        controller = StepDoublingController(maximum_accepted_steps=20)
        result = controller.trial(sim, 1.0e-12, source=1.0e15)
        self.assertTrue(result["accepted"])
        self.assertEqual(sim.step_count, 2)
        self.assertAlmostEqual(sim.time_s, 1.0e-12)
        sim2 = ImplicitEnthalpyFVM(np.ones(4), (1.0e-6,), initial_temperature_K=300.0)
        records = controller.integrate(sim2, 2.0e-12, 1.0e-12, source=1.0e15,
                                      event_times_s=(1.0e-12,))
        self.assertTrue(any(abs(row["time_s"] - 1.0e-12) < 1.0e-20 for row in records))
        self.assertAlmostEqual(sim2.time_s, 2.0e-12)

    def test_adaptive_step_can_grow_after_resume_sized_initial_step(self):
        sim = ImplicitEnthalpyFVM(np.ones(4), (1.0e-6,), initial_temperature_K=300.0)
        controller = StepDoublingController(maximum_accepted_steps=20)
        records = controller.integrate(sim, 1.0e-10, 1.0e-12, source=0.0)
        self.assertGreater(max(row["dt_s"] for row in records), 1.0e-12)
        self.assertAlmostEqual(sim.time_s, 1.0e-10)

    def test_dynamic_melt_event_is_bracketed_to_requested_time_width(self):
        sim = ImplicitEnthalpyFVM(np.ones(1), (1.0e-6,), initial_temperature_K=300.0)
        materials = sim.materials
        end_s = 1.0e-6
        target_h = float(materials.enthalpy_density_J_m3(
            np.asarray([materials.Tm_K + 2.0]), np.ones(1))[0])
        source = target_h / end_s
        controller = StepDoublingController(maximum_accepted_steps=1000)
        event = lambda state: float(np.max(materials.liquid_fraction(state.temperature_K)) - 0.1)
        records = controller.integrate(
            sim, end_s, end_s / 4.0, source=source,
            event_functions={"first_local_melt": event}, event_time_tolerance_s=1.0e-8)
        hits = [record for record in records if "first_local_melt" in record["events_detected"]]
        self.assertEqual(len(hits), 1)
        self.assertLessEqual(hits[0]["event_bracket_width_s"], 1.0e-8)

    def test_bulk_liquid_fraction_error_has_a_strict_relative_tolerance(self):
        sim = ImplicitEnthalpyFVM(np.ones(4), (1.0e-6,), initial_temperature_K=300.0)
        mats = sim.materials
        t_full = np.full(sim.shape, mats.Tm_K + 0.2)
        t_half = np.full(sim.shape, mats.Tm_K - 0.2)
        full = {"temperature_K": t_full,
                "enthalpy_density_J_m3": mats.enthalpy_density_J_m3(t_full, sim.ag_fraction),
                "time_s": 1.0e-9, "source_energy_J": 0.0, "boundary_energy_out_J": 0.0,
                "initial_stored_enthalpy_J": sim.initial_stored_enthalpy_J, "step_count": 1}
        half = {"temperature_K": t_half,
                "enthalpy_density_J_m3": mats.enthalpy_density_J_m3(t_half, sim.ag_fraction),
                "time_s": 1.0e-9, "source_energy_J": 0.0, "boundary_energy_out_J": 0.0,
                "initial_stored_enthalpy_J": sim.initial_stored_enthalpy_J, "step_count": 2}
        record = {"source_energy_step_J": 0.0, "boundary_energy_out_step_J": 0.0,
                  "storage_change_step_J": 0.0, "nonlinear_iterations": 1,
                  "pcg_iterations_total": 1}
        comparison = _comparison(sim, full, half, [record], [record, record], ErrorTolerances())
        self.assertGreater(comparison["error_components"]["Ag_weighted_liquid_fraction"], 1.0)

    def test_macro_axial_manufactured_solution_and_disk_power(self):
        error, model = axial_linear_manufactured_error()
        self.assertLess(error, 1.0e-8)
        flux, overlap, power = model.top_disk_heat_source(0.0012, 2.0e5)
        self.assertAlmostEqual(power, 2.0e5 * np.pi * 0.0012**2, places=12)
        full_annulus = np.pi * (model.r_faces[1:]**2 - model.r_faces[:-1]**2)
        self.assertAlmostEqual(float(np.dot(flux, full_annulus)), power, places=12)
        self.assertAlmostEqual(float(np.sum(overlap)), np.pi * 0.0012**2, places=12)

    def test_macro_boundary_cannot_double_prescribe(self):
        model = AxisymmetricFVM(2, 2, 1.0e-3, 2.0e-3, 10.0, 2.0e6)
        with self.assertRaises(ValueError):
            model.solve_steady({"z_high": {"type": "dirichlet", "temperature_K": 400.0,
                                            "heat_flux_in_W_m2": 1.0}})

    def test_macro_to_rve_mapping_and_no_double_energy(self):
        times = np.array([0.0, 1.0, 2.0])
        rc, zc = np.array([0.5, 1.5]), np.array([0.5, 1.5])
        temp = np.broadcast_to((300.0 + 2.0 * times)[:, None, None], (3, 2, 2)).copy()
        flux = np.broadcast_to((10.0 * times)[:, None, None], (3, 2, 2)).copy()
        mapped = map_macro_history(times, rc, zc, temp, 1.0, 1.0, "z_high",
                                   "neumann_heat_flux", heat_flux_history_in_W_m2=flux)
        self.assertAlmostEqual(mapped_energy_J(mapped, 1.0e-6), 2.0e-5, places=12)
        with self.assertRaises(ValueError):
            map_macro_history(times, rc, zc, temp, 1.0, 1.0, "z_high",
                              "dirichlet_temperature", heat_flux_history_in_W_m2=flux)
        with self.assertRaises(ValueError):
            validate_nonoverlapping_windows(((0.0, 1.0), (0.5, 1.5)))

    def test_nonlinear_macro_enthalpy_and_gaussian_source_conserve_energy(self):
        table = RVEConductivityTable(np.array([300.0, 1400.0]), np.array([200.0, 200.0]),
                                     np.array([180.0, 180.0]), "test")
        model = AxisymmetricEnthalpyFVM(4, 8, 3.0e-3, 6.0e-3,
                                        PankratzMaterials(), table)
        volume = float(np.sum(model.volumes_m3))
        record = model.advance_implicit(1.0e-4, source_W_m3=1.0e10)
        expected = 1.0e10 * volume * 1.0e-4
        self.assertLess(abs(record["storage_change_J"] - expected) / expected, 1.0e-8)
        self.assertLess(record["normalized_energy_residual"], 1.0e-8)
        _, integrated = model.top_disk_heat_flux(0.5e-3, 3.0, gaussian_radius_m=0.2e-3)
        self.assertAlmostEqual(integrated, 3.0, places=12)
        with self.assertRaises(ValueError):
            table.evaluate(np.asarray([1500.0]))

    def test_macro_enthalpy_crosses_ag_melting_plateau_and_closes_energy(self):
        table = RVEConductivityTable(np.array([300.0, 1400.0]), np.array([200.0, 200.0]),
                                     np.array([180.0, 180.0]), "test")
        materials = PankratzMaterials()
        model = AxisymmetricEnthalpyFVM(4, 8, 3.0e-3, 6.0e-3, materials, table)
        dt = 1.0e-2
        target_temperature = 1235.58
        h0 = float(materials.enthalpy_density_J_m3(np.asarray(300.0), 0.70))
        h1 = float(materials.enthalpy_density_J_m3(np.asarray(target_temperature), 0.70))
        source_W_m3 = (h1 - h0) / dt
        record = model.advance_implicit(dt, source_W_m3=source_W_m3,
                                        max_iterations=100, energy_tolerance=1.0e-8)
        liquid = materials.liquid_fraction(model.temperature_K)
        expected_input_J = source_W_m3 * float(np.sum(model.volumes_m3)) * dt
        stored_change_J = model.total_enthalpy_J - h0 * float(np.sum(model.volumes_m3))
        self.assertLess(float(np.max(np.abs(model.temperature_K - target_temperature))), 1.0e-6)
        self.assertGreater(float(np.min(liquid)), 0.99)
        self.assertLess(abs(stored_change_J - expected_input_J) / expected_input_J, 1.0e-8)
        self.assertLess(record["normalized_energy_residual"], 1.0e-8)

    def test_nonlinear_macro_boundary_only_heat_flux_converges_and_closes_energy(self):
        table = RVEConductivityTable(np.array([300.0, 1400.0]), np.array([200.0, 200.0]),
                                     np.array([180.0, 180.0]), "test")
        model = AxisymmetricEnthalpyFVM(6, 12, 3.0e-3, 6.0e-3,
                                        PankratzMaterials(), table)
        flux, expected_power = model.top_disk_heat_flux(0.6e-3, 10.0,
                                                        gaussian_radius_m=0.25e-3)
        record = model.advance_implicit(1.0e-4, boundary_conditions={
            "z_high": {"type": "heat_flux", "heat_flux_in_W_m2": flux},
            "z_low": {"type": "contact", "ambient_temperature_K": 300.0,
                      "contact_resistance_m2_K_W": 1.0e-5},
        })
        self.assertAlmostEqual(expected_power, 10.0, places=12)
        self.assertGreater(record["maximum_temperature_K"], 300.0)
        self.assertLess(record["normalized_energy_residual"], 1.0e-8)

    def test_macro_newton_accepts_roundoff_at_conductivity_table_floor(self):
        table = RVEConductivityTable(np.array([300.0, 1400.0]), np.array([200.0, 200.0]),
                                     np.array([180.0, 180.0]), "test")
        model = AxisymmetricEnthalpyFVM(64, 128, 3.0e-3, 6.0e-3,
                                        PankratzMaterials(), table)
        flux, expected_power = model.top_disk_heat_flux(0.6e-3, 10.0,
                                                        gaussian_radius_m=0.25e-3)
        record = model.advance_implicit(1.0e-6, boundary_conditions={
            "z_high": {"type": "heat_flux", "heat_flux_in_W_m2": flux},
            "z_low": {"type": "contact", "ambient_temperature_K": 300.0,
                      "contact_resistance_m2_K_W": 1.0e-5},
        }, max_iterations=8)
        self.assertAlmostEqual(expected_power, 10.0, places=12)
        self.assertLessEqual(record["nonlinear_iterations"], 8)
        self.assertGreaterEqual(float(np.min(model.temperature_K)), 300.0)
        self.assertLess(record["normalized_energy_residual"], 1.0e-8)

    def test_nonlinear_macro_axisymmetric_linear_manufactured_solution(self):
        table = RVEConductivityTable(np.array([300.0, 1400.0]), np.array([200.0, 200.0]),
                                     np.array([180.0, 180.0]), "test")
        model = AxisymmetricEnthalpyFVM(6, 12, 3.0e-3, 6.0e-3,
                                        PankratzMaterials(), table)
        result = model.solve_steady({"z_low": {"type": "dirichlet", "temperature_K": 300.0},
                                     "z_high": {"type": "dirichlet", "temperature_K": 360.0}})
        exact = 300.0 + 60.0 * model.z_centers[None, :] / model.height_m
        self.assertLess(float(np.max(np.abs(result["temperature_K"] - exact))), 1.0e-8)

    def test_continuous_source_overlap_is_conservative_across_nested_grids(self):
        seed = load_seed_ag()
        powers = []
        for n in (50, 100, 150):
            _, metrics = fixed_qsgs_source_across_grids(seed, 1.0e-5, n, 4.0e18, 0.8e-6)
            powers.append(metrics["target_integral_W"])
            self.assertLess(metrics["sphere_volume_relative_quadrature_error"], 1.0e-4)
            self.assertLess(metrics["conservative_remap_relative_error"], 1.0e-12)
        self.assertLess(max(powers) - min(powers), 1.0e-12)

    def test_macro_to_rve_face_area_and_time_integral_are_conservative(self):
        times = np.array([0.0, 1.0, 2.0])
        rc, zc = np.array([0.5, 1.5]), np.array([0.5, 1.5])
        temperature = np.full((3, 2, 2), 400.0)
        inward_flux = np.full((3, 2, 2), 12.0)
        history = make_rve_boundary_history(times, rc, zc, temperature, inward_flux,
            1.0, 1.0, "z_high", "neumann_heat_flux", 2.0e-4)
        self.assertTrue(np.allclose(history.values, 12.0))
        face_energy = mapped_energy_J(history, (2.0e-4)**2)
        self.assertAlmostEqual(face_energy, 24.0 * (2.0e-4)**2, places=16)

    def test_macro_boundary_to_homogeneous_local_fvm_consistency(self):
        rows = validate_homogeneous_mapping()
        self.assertEqual(len(rows), 2)
        for row in rows:
            self.assertLess(row["local_homogeneous_relative_rise_error"], 1.0e-9)
            self.assertAlmostEqual(row["mapped_energy_J"], row["expected_energy_J"], delta=1.0e-20)


if __name__ == "__main__":
    unittest.main(verbosity=2)
