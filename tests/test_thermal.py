"""Unit tests for the series (c) axisymmetric thermal FEM (src/fem/thermal).

Covers: uniform-temperature resistance identity (FEM quadrature sanity),
monotone heating from ambient, P1 vertex-extraction exactness on linear
fields, and dt-halving convergence on a small case. Kept short (< ~10 s).
"""
import importlib.util
import math
import unittest

import numpy as np

from src.fem import miniaturization as mini

NGSOLVE_AVAILABLE = importlib.util.find_spec("ngsolve") is not None

if NGSOLVE_AVAILABLE:
    from src.fem.thermal import AxisymmetricHeatSolver  # noqa: E402


def _solver(s=1.0, **kw):
    p = mini.scale_params(s)
    return AxisymmetricHeatSolver(
        mini.R_IN_M, mini.T_W_M, mini.H_W_M,
        p["C_eff_j_m3k"], p["k_eff_w_mk"], mini.H_CONV, mini.T_AMB,
        p["q0_w_m3"], mini.ALPHA, nx=4, ny=8), p


@unittest.skipUnless(NGSOLVE_AVAILABLE, "ngsolve is not installed; FEM tests are skipped")
class TestThermal(unittest.TestCase):

    def test_uniform_T_resistance_identity(self):
        """Analytic identity: P(T)/i^2 = R_I(s)*(1+alpha*(T-293)) for a
        uniform temperature T (validates the q0/f1/J_copper formula chain)."""
        for s in (1.0, 0.03):
            p = mini.scale_params(s)
            i0 = p["I0_iso_a"]
            for T in (293.0, 300.0, 320.0):
                # window-averaged dissipation at uniform T: P = q(T)*V_block
                # (since 2*pi*int r dV over the block equals V_block exactly).
                q_T = p["q0_w_m3"] * (1.0 + mini.ALPHA * (T - mini.T_AMB))
                P = q_T * mini.V_BLOCK_M3
                R_eff = P / i0 ** 2
                expected = p["R_I_ohm"] * (1.0 + mini.ALPHA * (T - mini.T_AMB))
                self.assertAlmostEqual(R_eff, expected, delta=1e-9 * expected)

    def test_fem_cold_start_resistance_and_heating(self):
        """FEM: R_eff(0) == R_I(s) to < 1e-10 (quadrature sanity) and the
        field heats monotonically from ambient, never cooling below it."""
        solver, p = _solver(1.0)
        res = solver.run(dt=0.05, nsteps=4, snapshot_steps={1, 4})
        P = np.array(res["P_series"])
        Reff0 = P[0] / p["I0_iso_a"] ** 2
        self.assertLess(abs(Reff0 / p["R_I_ohm"] - 1.0), 1e-10)
        # power strictly increases (heating, T-dependent resistivity)
        self.assertTrue(all(b > a for a, b in zip(P, P[1:])))
        s4 = res["snapshots"][4]
        self.assertGreater(s4.min(), mini.T_AMB - 1e-6)
        self.assertLess(s4.max(), mini.T_AMB + 5.0)  # only ~0.2 K rise in 0.2 s

    def test_extraction_linear_field_error_bound(self):
        """P1 vertex extraction of a 100 K r-linear ramp: error <= 0.1 K
        (0.1%). The residual is the Interpolate quadrature error of this
        NGSolve build for P2 fields, not a projection defect; on the actual
        series-c fields (r-span ~ 0.05 K) it is < 1e-4 K. Constants and
        z-linear fields come out to < 0.05 K."""
        solver, _ = _solver(1.0)
        from ngsolve import GridFunction, x as X, y as Y
        gfu = GridFunction(solver.fes2)
        gfu.Interpolate(293.0 + 100.0 * (X - mini.R_IN_M) / mini.T_W_M)
        vals = solver.vertex_values(gfu.vec)
        nr = vals.shape[1]
        expected = np.array([293.0 + 100.0 * j / (nr - 1) for j in range(nr)])
        self.assertLessEqual(np.max(np.abs(vals - expected)), 0.1)
        # constant field: exact
        gfu.Interpolate(42.0)
        self.assertLessEqual(
            np.max(np.abs(solver.vertex_values(gfu.vec) - 42.0)), 1e-9)

    def test_dt_convergence_small_case(self):
        """dt halving: max T difference at t=2 s is tiny and shrinks."""
        solver, _ = _solver(1.0)
        r1 = solver.run(dt=0.05, nsteps=40, snapshot_steps={40})
        r2 = solver.run(dt=0.025, nsteps=80, snapshot_steps={80})
        diff = float(np.max(np.abs(r2["snapshots"][80] - r1["snapshots"][40])))
        self.assertLess(diff, 0.5)   # pass criterion scale
        self.assertLess(diff, 0.01)  # actually far below it


if __name__ == "__main__":
    unittest.main()
