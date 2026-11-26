"""Unit tests for series (d): lumped-vs-FEM radial gradient (M3b-d)."""
import math
import sys
from pathlib import Path

import unittest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

import importlib.util  # noqa: E402

NGSOLVE_AVAILABLE = importlib.util.find_spec("ngsolve") is not None

import numpy as np  # noqa: E402

from src.fem import miniaturization as mini  # noqa: E402

if NGSOLVE_AVAILABLE:
    from src.fem import radial_gradient as rg  # noqa: E402


def _rk4_trajectory(beta, i0, tau_c, r_i, t_end, n):
    """RK4 of dR/dt = (beta*i0^2 - 1/tau_c)*R + R_I/tau_c, sampled at n+1 pts."""
    k = beta * i0 ** 2 - 1.0 / tau_c
    dt = t_end / n
    r = r_i
    out = [r]
    for _ in range(n):
        a = k * r + r_i / tau_c
        b = k * (r + 0.5 * dt * a) + r_i / tau_c
        c = k * (r + 0.5 * dt * b) + r_i / tau_c
        d = k * (r + dt * c) + r_i / tau_c
        r += dt / 6.0 * (a + 2.0 * b + 2.0 * c + d)
        out.append(r)
    return np.array(out)


@unittest.skipUnless(NGSOLVE_AVAILABLE, "ngsolve is not installed; FEM tests are skipped")
class TestRadialGradient(unittest.TestCase):

    def test_cooling_ode_analytic_vs_numeric(self):
        """Closed-form lump_cool matches RK4 of the ODE to rel < 1e-8."""
        par = rg.setup()
        n = 120_000
        num = _rk4_trajectory(par["beta_per_a2_s"], par["i0_a"], par["tau_c_s"],
                              par["R_I_ohm"], rg.T_END_S, n)
        t = np.linspace(0.0, rg.T_END_S, n + 1)
        ana = rg.lump_cool(t, par["R_I_ohm"], par["beta_per_a2_s"], par["i0_a"],
                           par["tau_c_s"])
        rel = np.max(np.abs(num - ana) / ana)
        self.assertLess(rel, 1e-8)

    def test_reff_zero_identity(self):
        """R_eff(0) = P(Tamb)/I0^2 == R_I exactly (FEM quadrature sanity)."""
        par = rg.setup()
        from src.fem.thermal import AxisymmetricHeatSolver
        solver = AxisymmetricHeatSolver(
            mini.R_IN_M, mini.T_W_M, mini.H_W_M, par["C_eff_j_m3k"],
            par["k_eff_w_mk"], rg.H_CONV, rg.T_AMB, par["q0_w_m3"], mini.ALPHA,
            nx=rg.MESH_COARSE[0], ny=rg.MESH_COARSE[1])
        res = solver.run(rg.DT_THERMAL, 0)
        r_eff0 = res["P_series"][0] / par["i0_a"] ** 2
        self.assertLess(abs(r_eff0 - par["R_I_ohm"]) / par["R_I_ohm"], 1e-10)

    def test_flux_metric_linear_in_resistance_error(self):
        """psi_r error is linear in (R_true - r_est); oracle error ~ 0.

        Closed form after centering at an integer-cycle crossing:
        E(r) = (r - R_true)*(I_PEAK/omega)*(1 - 1/(N+1))/PSI_R_WB * 100,
        N = T_PERIOD/DT_FLUX (midpoint quadrature residual is ~1e-12).
        """
        r_true = 11.558
        errs = rg.flux_metric(r_true, {"naive": 10.0, "cpejic": 12.0,
                                       "oracle": r_true})
        self.assertLess(abs(errs["oracle"]), 1e-9)
        n = int(round(rg.T_PERIOD / rg.DT_FLUX))
        w = 2.0 * math.pi * rg.F_HZ
        slope = (rg.I_PEAK_A / w) * (1.0 - 1.0 / (n + 1)) / rg.PSI_R_WB * 100.0
        num_slope = ((errs["naive"] - errs["cpejic"]) / (10.0 - 12.0))
        self.assertLess(abs(num_slope - slope) / abs(slope), 1e-5)

    def test_setup_consistency(self):
        """D1 scalars: Bi in the expected small range, tau_c/Ad consistent,
        iso-drift target hit at t_end (20% adiabatic drift)."""
        par = rg.setup()
        self.assertTrue(1e-4 < par["Bi"] < 1e-3)
        self.assertAlmostEqual(par["tau_c_s"],
                               mini.C_CU * mini.M_TOROID_KG
                               / (rg.H_CONV * mini.A_SURF_M2), places=12)
        self.assertAlmostEqual(par["Ad"], rg.T_END_S / par["tau_c_s"], places=12)
        drift = float(rg.lump_adiab(np.array([rg.T_END_S]), par["R_I_ohm"],
                                    par["beta_per_a2_s"], par["i0_a"])[0]) \
            / par["R_I_ohm"]
        self.assertLess(abs(drift - 1.20), 1e-9)


if __name__ == "__main__":
    unittest.main()
