"""Unit tests for src/fem/geometry.py (milestone M3a, sub-step 1.1.3, C1).

Run with: .venv/bin/python -m unittest discover tests
All values are derived from the frozen constants in src/instance.py plus the
documented C1 design choice MU_R_DIFF_MAX; no problem parameter is altered.
"""
import math
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src import instance
from src.fem import geometry


class TestDerivedGeometry(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.geo = geometry.derive_geometry()

    def test_l_max_recomputed(self):
        # C1: L_recomputed must reproduce the frozen L_max to < 1e-9 relative.
        self.assertLess(self.geo["l_rel_err"], 1.0e-9)
        self.assertAlmostEqual(
            self.geo["l_recomputed_h"], instance.L_MAX_H,
            delta=instance.L_MAX_H * 1.0e-9)

    def test_cross_section_and_flux_densities(self):
        # S = L_max*l_m/(w^2*mu0*mu_r); B_m ~ 0.163 T, B_r ~ 0.086 T (C1).
        s_expected = (instance.L_MAX_H * self.geo["l_m_m"]
                      / (instance.W_TURNS ** 2 * geometry.MU0
                         * geometry.MU_R_DIFF_MAX))
        self.assertAlmostEqual(self.geo["s_core_m2"], s_expected,
                               delta=s_expected * 1.0e-12)
        self.assertAlmostEqual(self.geo["b_m_t"], instance.PSI_M_WB
                               / (instance.W_TURNS * s_expected),
                               delta=1.0e-9)
        self.assertAlmostEqual(self.geo["b_r_t"], instance.PSI_R_WB
                               / (instance.W_TURNS * s_expected),
                               delta=1.0e-9)
        self.assertTrue(0.1 < self.geo["b_m_t"] < 0.25)
        self.assertTrue(0.4 < self.geo["b_r_t"] / self.geo["b_m_t"] < 0.7)

    def test_winding_chain(self):
        g = self.geo
        # mean turn radius, wire length, area from R_I, mass, beta.
        r_w_expected = (geometry.R_MEAN_M + g["s_core_side_m"] / 2.0
                        + geometry.T_W_M / 2.0)
        self.assertAlmostEqual(g["r_w_m"], r_w_expected, delta=1e-15)
        l_wire = instance.W_TURNS * 2.0 * math.pi * r_w_expected
        self.assertAlmostEqual(g["l_wire_m"], l_wire, delta=l_wire * 1e-12)
        a_w = geometry.RHO_CU_293 * l_wire / instance.R_I_OHM
        self.assertAlmostEqual(g["a_w_m2"], a_w, delta=a_w * 1e-12)
        m = geometry.RHO_MASS_CU * l_wire * a_w
        self.assertAlmostEqual(g["m_toroid_kg"], m, delta=m * 1e-12)
        beta_expected = (instance.ALPHA_CU_PER_K * instance.R_I_OHM
                         / (instance.C_CU_J_PER_KG_K * m))
        self.assertAlmostEqual(g["beta_toroid_per_a2_s"], beta_expected,
                               delta=beta_expected * 1e-12)

    def test_fill_check(self):
        g = self.geo
        required = instance.W_TURNS * g["a_w_m2"] / geometry.FILL_FACTOR
        available = g["t_w_m"] * g["h_w_m"]
        self.assertLessEqual(required, available)
        # with the C1 window (8 x 20 mm) no widening is expected
        self.assertIsNone(g["window_widened_to_m"])

    def test_json_strict_compatible(self):
        import json
        payload = dict(self.geo)
        raw = json.dumps(payload, allow_nan=False)
        self.assertNotIn("NaN", raw)
        self.assertNotIn("Infinity", raw)


if __name__ == "__main__":
    unittest.main()
