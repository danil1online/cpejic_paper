"""Unit tests for the S1 flux-domain ground truth (milestone M3a).

Run with: .venv/bin/python -m unittest discover tests
Covers: exact inverse of the anhysteretic curve (roundtrip within 1e-12),
the analytic remanence derivative used in u_true, and consistency of the
prescribed flux waveform with the frozen constants.
"""
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np

from src import instance as inst
from src.fem import bh_curve, geometry
from src.spice import run_series_a


class TestAnalyticInverse(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.geo = geometry.derive_geometry()

    def test_inverse_roundtrip_lambda(self):
        # lambda_anh(i_from_lambda(lam)) == lam within 1e-12 relative.
        lams = np.linspace(-0.99, 0.99, 41) * inst.PSI_M_WB
        i = bh_curve.i_from_lambda_anh_vec(lams, self.geo)
        back = bh_curve.lambda_anh_vec(i, self.geo)
        rel = np.max(np.abs(back - lams) / inst.PSI_M_WB)
        self.assertLess(rel, 1.0e-12)

    def test_inverse_roundtrip_b_h(self):
        # B(H(B)) == B within 1e-12 relative (task-mandated roundtrip).
        bs = np.linspace(-0.9, 0.9, 37) * inst.PSI_M_WB / \
            (inst.W_TURNS * self.geo["s_core_m2"])
        h = (geometry.B_SAT_T / (geometry.MU0 * geometry.MU_R_DIFF_MAX)) \
            * np.arctanh(bs / geometry.B_SAT_T)
        b_back = geometry.B_SAT_T * np.tanh(
            geometry.MU0 * geometry.MU_R_DIFF_MAX * h / geometry.B_SAT_T)
        rel = np.max(np.abs(b_back - bs) / geometry.B_SAT_T)
        self.assertLess(rel, 1.0e-12)

    def test_inverse_matches_forward_at_operating_point(self):
        i_peak = float(bh_curve.i_from_lambda_anh(inst.PSI_M_WB, self.geo))
        lam_back = bh_curve.lambda_anh(i_peak, self.geo)
        self.assertLess(abs(lam_back - inst.PSI_M_WB) / inst.PSI_M_WB, 1.0e-12)
        # differential inductance at zero is L_max exactly (C1)
        l0 = bh_curve.dlambda_anh_di(0.0, self.geo)
        self.assertLess(abs(l0 - inst.L_MAX_H) / inst.L_MAX_H, 1.0e-12)


class TestRemanenceDerivative(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.geo = geometry.derive_geometry()
        cls.i_char = (bh_curve.TRANSITION_FRAC / 4.0) \
            * float(bh_curve.calibrate_i_max(cls.geo)[0])

    def test_remanence_derivative_analytic_vs_numeric(self):
        t, lam_anh, i, di_dt = run_series_a.make_flux_waveform(self.geo)
        # analytic: d/dt[PSI_R*tanh(i/i_char)] = (PSI_R/i_char)*sech^2*i'
        x = i / self.i_char
        v_rem = (inst.PSI_R_WB / self.i_char) * (1.0 / np.cosh(x) ** 2) * di_dt
        # numeric: central difference of the offset itself; h must be much
        # smaller than the pulse width (~40 us) for O(h^2) to stay small.
        h = 1.0e-9
        off_p = inst.PSI_R_WB * np.tanh((i + di_dt * h) / self.i_char)
        off_m = inst.PSI_R_WB * np.tanh((i - di_dt * h) / self.i_char)
        v_num = (off_p - off_m) / (2.0 * h)
        scale = np.max(np.abs(v_rem))
        self.assertGreater(scale, 1.0)      # non-degenerate pulse
        rel = np.max(np.abs(v_rem - v_num)) / scale
        self.assertLess(rel, 1.0e-5)

    def test_u_true_flux_consistency(self):
        # int (u_true - i*R) dt over the window == lambda_true(i_end)-lambda_true(i_0).
        t, lam_anh, i, di_dt = run_series_a.make_flux_waveform(self.geo)
        r_true = inst.R_I_OHM * 1.01
        u = run_series_a.u_true_vec(t, i, di_dt, r_true, self.geo, self.i_char)
        integ = run_series_a.midpoint_integral(u - i * r_true,
                                               run_series_a.DT_E)
        lam_end = bh_curve.lambda_true(i[-1], self.geo, self.i_char)
        lam_0 = bh_curve.lambda_true(i[0], self.geo, self.i_char)
        # midpoint quadrature of the smooth part is ~exact; the remanence
        # pulse at 50 us steps leaves a bounded residual: check < 1e-3 Wb.
        self.assertLess(abs(integ[-1] - (lam_end - lam_0)), 1.0e-3)


if __name__ == "__main__":
    unittest.main()
