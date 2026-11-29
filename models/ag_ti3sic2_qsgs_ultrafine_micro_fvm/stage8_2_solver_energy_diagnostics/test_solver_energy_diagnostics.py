#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""检查Stage 8.2诊断配置及回退子步记录选择。"""
from __future__ import annotations

import sys
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_solver_energy_diagnostics as diagnostics  # noqa: E402


class Stage82DiagnosticsTests(unittest.TestCase):
    def test_four_diagnostic_configurations_are_isolated(self):
        self.assertEqual(diagnostics.CASES["A"]["nonlinear_rtol"], 1.0e-5)
        self.assertEqual(diagnostics.CASES["A"]["linear_policy"], "ew_safe")
        self.assertEqual(diagnostics.CASES["B"]["nonlinear_rtol"], 1.0e-7)
        self.assertEqual(diagnostics.CASES["C"]["nonlinear_rtol"], 1.0e-8)
        self.assertEqual(diagnostics.CASES["C"]["linear_policy"], "fixed")
        self.assertEqual(diagnostics.CASES["D"]["nonlinear_rtol"], 1.0e-8)
        self.assertEqual(diagnostics.CASES["D"]["ew_safe_initial_rtol_floor"], 1.0e-6)
        self.assertEqual(diagnostics.CASES["A"]["ew_safe_initial_rtol_floor"], 5.0e-3)

    def test_retry_substep_selector_uses_final_successful_path(self):
        rows = [
            {"time_s": 0.5, "dt_s": 0.5, "tag": "failed_attempt_first"},
            {"time_s": 0.25, "dt_s": 0.25, "tag": "retry_1"},
            {"time_s": 0.5, "dt_s": 0.25, "tag": "retry_2"},
            {"time_s": 0.75, "dt_s": 0.25, "tag": "retry_3"},
            {"time_s": 1.0, "dt_s": 0.25, "tag": "retry_4"},
        ]
        chosen = diagnostics._select_final_substeps(rows, 1.0)
        self.assertEqual([row["tag"] for row in chosen],
                         ["retry_1", "retry_2", "retry_3", "retry_4"])


if __name__ == "__main__":
    unittest.main()
