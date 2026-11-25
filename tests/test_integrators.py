"""Unit tests for src/methods/integrators.py (milestone M2, sub-step 1.1.2).

Run with: .venv/bin/python -m unittest discover tests
All currents/step sizes below are TEST INPUTS, not problem parameters; the
frozen physical constants come from src/instance.py.
"""
import math
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src import instance
from src.methods import integrators


class TestExponentialIntegrator(unittest.TestCase):
    def test_positivity_and_finiteness(self):
        i2 = [0.0, 1.0, 4.0, 25.0, 100.0]  # TEST INPUT
        out = integrators.exp_integrator(i2, 1e-3, instance.BETA_PER_A2_S, instance.R2_I_OHM)
        self.assertEqual(len(out), len(i2))
        for r in out:
            self.assertTrue(r > 0.0 and math.isfinite(r))

    def test_constant_current_exactness(self):
        # Piecewise-constant i^2 => the scheme must match the closed form.
        i = 3.0  # TEST INPUT [A]
        dt = 1e-3  # TEST INPUT [s]
        n = 100  # TEST INPUT
        beta = instance.BETA_PER_A2_S
        R0 = instance.R2_I_OHM
        out = integrators.exp_integrator([i * i] * n, dt, beta, R0)
        exact = R0 * math.exp(beta * i * i * n * dt)
        self.assertLess(abs(out[-1] - exact) / exact, 1e-12)

    def test_monotone_nondecreasing(self):
        i2 = [9.0, 0.0, 4.0, 0.0]  # TEST INPUT
        out = integrators.exp_integrator(i2, 1e-3, instance.BETA_PER_A2_S, instance.R2_I_OHM)
        for a, b in zip(out, out[1:]):
            self.assertGreaterEqual(b, a)


class TestRationalIntegrator(unittest.TestCase):
    def test_below_pole_matches_closed_form(self):
        # x = 0.5 realized via i2 with the frozen beta (TEST INPUT).
        x = 0.5
        dt = 1e-3
        beta = instance.BETA_PER_A2_S
        R0 = instance.R2_I_OHM
        i2 = x / (beta * dt)
        out = integrators.rational_integrator([i2], dt, beta, R0)
        self.assertEqual(out[0], R0 / (1.0 - x))

    def test_pole_at_x_just_above_1(self):
        # Margin 1e-9 >> floating-point ulp, so the pole is unambiguous.
        dt = 1e-3
        beta = instance.BETA_PER_A2_S
        R0 = instance.R2_I_OHM
        i2 = (1.0 + 1e-9) / (beta * dt)  # TEST INPUT
        out = integrators.rational_integrator([i2], dt, beta, R0)
        self.assertIsNone(out[0])

    def test_state_lost_after_pole(self):
        dt = 1e-3
        beta = instance.BETA_PER_A2_S
        R0 = instance.R2_I_OHM
        i2 = [(1.0 + 1e-9) / (beta * dt), 0.5 / (beta * dt)]  # TEST INPUT
        out = integrators.rational_integrator(i2, dt, beta, R0)
        self.assertIsNone(out[0])
        self.assertIsNone(out[1])

    def test_just_below_pole_stays_positive(self):
        dt = 1e-3
        beta = instance.BETA_PER_A2_S
        R0 = instance.R2_I_OHM
        i2 = (1.0 - 1e-9) / (beta * dt)  # TEST INPUT
        out = integrators.rational_integrator([i2], dt, beta, R0)
        self.assertIsNotNone(out[0])
        self.assertGreater(out[0], 0.0)
        self.assertTrue(math.isfinite(out[0]))

    def test_zero_current_identity(self):
        out = integrators.rational_integrator([0.0, 0.0], 1e-3, instance.BETA_PER_A2_S, 10.0)
        self.assertEqual(out, [10.0, 10.0])


if __name__ == "__main__":
    unittest.main()
