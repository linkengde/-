#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Stage 8最小数值审计测试。"""
from __future__ import annotations

import sys
import unittest
from pathlib import Path

import numpy as np

PROJECT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from geometry_remap_audit import remap_conservative, topology  # noqa: E402
from heat_flux_audit import interface_faces  # noqa: E402
from material_database_v2.material_model import PankratzMaterials  # noqa: E402


class Stage8Tests(unittest.TestCase):
    def test_conservative_remap_preserves_volume_fraction(self):
        field = np.zeros((6, 6, 6), dtype=float)
        field[:4, :, :] = 1.0
        remapped = remap_conservative(field, 4)
        self.assertAlmostEqual(float(np.mean(field)), float(np.mean(remapped)), places=14)
        self.assertGreaterEqual(float(remapped.min()), 0.0)
        self.assertLessEqual(float(remapped.max()), 1.0)

    def test_6_neighbor_topology_spans_axes(self):
        slab = np.zeros((7, 7, 7), dtype=bool)
        slab[3, :, :] = True
        result = topology(slab)
        self.assertEqual(result["component_count_6_neighbor"], 1)
        self.assertEqual(result["spans_xyz"], {"x": False, "y": True, "z": True})

    def test_interface_flux_decreases_with_added_series_resistance(self):
        materials = PankratzMaterials(1.0)
        ag = np.zeros((2, 2, 2), dtype=float); ag[0, :, :] = 1.0
        temperature = np.full((2, 2, 2), 300.0); temperature[1, :, :] = 310.0
        kag = np.asarray(materials.ag_conductivity_W_m_K(temperature))
        kti = np.asarray(materials.ti_conductivity_W_m_K(temperature))
        h = 1.0e-6
        means = []
        for resistance in (0.0, 1.0e-10, 1.0e-9, 1.0e-8):
            rows = interface_faces(temperature, ag, kag, kti, h, resistance)
            x = next(row for row in rows if row["axis"] == "x")
            self.assertEqual(x["face_count"], 4)
            means.append(x["mean_q_W_m2"])
            if resistance > 0:
                self.assertGreater(x["mean_implied_temperature_jump_K"], 0.0)
        self.assertTrue(all(a > b for a, b in zip(means, means[1:])))

    def test_saved_full_history_runs_reached_one_millisecond(self):
        root = Path(__file__).resolve().parent / "results" / "transient" / "matched"
        for dt in ("dt_5us_R0e+00", "dt_2.5us_R0e+00"):
            summary = root / dt / "stage8_run_summary.json"
            self.assertTrue(summary.exists(), str(summary))
            import json
            data = json.loads(summary.read_text(encoding="utf-8"))
            self.assertEqual(data["status"], "COMPLETE")
            self.assertAlmostEqual(data["requested_physical_duration_s"], 1e-3, places=12)


if __name__ == "__main__":
    unittest.main()
