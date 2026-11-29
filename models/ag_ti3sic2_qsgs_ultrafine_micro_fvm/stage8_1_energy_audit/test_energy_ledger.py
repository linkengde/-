#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Stage 8.1能量账本算式和原归一化分母回归测试。"""
from __future__ import annotations

import unittest
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_energy_ledger_audit as audit


class FakeSimulation:
    """仅用于测试账本公式的小型模拟对象。"""
    def __init__(self):
        self.enthalpy_density_J_m3 = np.asarray([1.0])
        self.volume_m3 = 1.0
        self.source_energy_J = 2.0
        self.boundary_energy_out_J = 3.0
        self.initial_stored_enthalpy_J = 0.0
        self.step_count = 0


class EnergyLedgerTests(unittest.TestCase):
    def test_original_cumulative_normalization_is_preserved(self):
        simulation = FakeSimulation()
        original = audit._advance_original

        def one_energy_step(sim, t0, t1, start_values, end_values):
            sim.enthalpy_density_J_m3[...] = 4.0
            sim.source_energy_J += 0.5
            sim.boundary_energy_out_J -= 8.0
            sim.step_count += 1
            return {"substeps": 1, "retry_depth": 0}

        audit._advance_original = one_energy_step
        audit.LEDGER.clear()
        audit.CURRENT_DT_US = 1.0
        try:
            audit.audited_advance(simulation, 0.0, 1.0e-6, {}, {})
            initial_row, row = dict(audit.LEDGER[0]), dict(audit.LEDGER[1])
        finally:
            audit._advance_original = original
            audit.LEDGER.clear()
        self.assertEqual(row["storage_change_step_J"], 3.0)
        self.assertEqual(row["source_energy_step_J"], 0.5)
        self.assertEqual(row["boundary_energy_in_step_J"], 8.0)
        self.assertEqual(row["energy_residual_increment_J"], -5.5)
        self.assertEqual(row["energy_residual_cumulative_J"], -3.5)
        self.assertEqual(row["normalization_denominator_J"], 5.0)
        self.assertEqual(row["normalization_denominator_dominant_term"], "boundary_energy_out_J")
        self.assertEqual(row["normalized_cumulative_energy_residual"], 0.7)
        self.assertEqual(initial_row["accepted_step_index"], 0)
        self.assertEqual(initial_row["normalization_denominator_J"], 1.0e-30)

    def test_step_and_cumulative_balance_identities(self):
        # 按Stage 8符号约定：输入热量为负的boundary_energy_out增量。
        storage_step, source_step, boundary_out_step = 3.0, 0.5, -8.0
        residual_step = storage_step - source_step + boundary_out_step
        self.assertEqual(residual_step, -5.5)
        stored, initial, source_total, boundary_out = 4.0, 0.0, 2.5, -5.0
        residual = stored - initial - source_total + boundary_out
        scale = max(abs(stored), abs(initial), abs(source_total), abs(boundary_out), 1e-30)
        self.assertEqual(residual, -3.5)
        self.assertEqual(scale, 5.0)
        self.assertAlmostEqual(abs(residual) / scale, 0.7)


if __name__ == "__main__":
    unittest.main()
