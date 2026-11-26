"""Unit tests for src/fem/bh_curve.py (milestone M3a, sub-step 1.1.3, C1/C5).

Run with: .venv/bin/python -m unittest discover tests
The curve constants come from the derived geometry; frozen flux linkages come
from src/instance.py.
"""
import math
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np

from src import instance
from src.fem import bh_curve, geometry


class TestBhCurve(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.geo = geometry.derive_geometry()
        cls.i_max, cls.i_char, cls.lam_imax = bh_curve.calibrate_i_max(cls.geo)

    def test_differential_inductance_at_zero(self):
        # L_diff(0) must equal the frozen L_max (C1 interpretation).
        h = 1.0e-7
        l_diff = (bh_curve.lambda_anh(h, self.geo)
                  - bh_curve.lambda_anh(-h, self.geo)) / (2.0 * h)
        self.assertLess(abs(l_diff - instance.L_MAX_H) / instance.L_MAX_H,
                        1.0e-6)

    def test_curve_monotone_odd(self):
        xs = np.linspace(-1.5 * self.i_max, 1.5 * self.i_max, 201)
        ys = bh_curve.lambda_true_vec(xs, self.geo, self.i_char)
        self.assertTrue(np.all(np.diff(ys) > 0.0))          # monotone
        self.assertTrue(np.allclose(ys, -bh_curve.lambda_true_vec(-xs,
                                                                  self.geo,
                                                                  self.i_char),
                                    rtol=1e-12, atol=1e-18))  # odd

    def test_i_max_calibration(self):
        # lambda_true(i_max) must hit the frozen PSI_M within 2% (task C1).
        self.assertLess(abs(self.lam_imax - instance.PSI_M_WB)
                        / instance.PSI_M_WB, 0.02)
        # and actually much tighter in practice
        self.assertLess(abs(self.lam_imax - instance.PSI_M_WB)
                        / instance.PSI_M_WB, 1.0e-6)

    def test_remanence_offset_settles(self):
        # offset ~ PSI_R once |i| is a few i_char (settled within ~10% of i_max)
        off = (bh_curve.lambda_true(3.0 * self.i_char, self.geo, self.i_char)
               - bh_curve.lambda_anh(3.0 * self.i_char, self.geo))
        self.assertLess(abs(off - instance.PSI_R_WB) / instance.PSI_R_WB,
                        5.0e-3)

    def test_i_char_transition_width(self):
        # offset transitions over ~10% of i_max (tanh +/-2 = +/-0.964)
        self.assertAlmostEqual(self.i_char,
                               bh_curve.TRANSITION_FRAC * self.i_max / 4.0,
                               delta=1e-15)


if __name__ == "__main__":
    unittest.main()
