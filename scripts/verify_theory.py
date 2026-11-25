#!/usr/bin/env python3
"""Numerical verification of docs/theory.md (milestone M2, sub-step 1.1.2).

All currents, dt, omega, offsets below are TEST INPUTS local to this script;
they are NOT problem parameters. Frozen physical constants (beta, R0) are
imported from src/instance.py, which is READ-ONLY since M1.

Checks (each -> boolean flag + compact metric):
  1. exp_exactness    -> exp_exact            (theory.md Section 4, item 3)
  2. positivity_sweep -> exp_pole_free, rational_pole_detected (Sections 4-5)
  3. rational_bias    -> bias_formula_verified (Section 5, item 3)
  4. crossover_time   -> crossover_verified    (Section 2)
  5. midpoint_order   -> quadrature_order2     (Section 4, quadrature; Section 7)
"""
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src import instance as inst
from src.methods import integrators as integ

# ----------------------------- TEST INPUTS (not problem parameters) --------
DT_BASE = 1.0e-3          # [s] base step for checks 1-3
X_GRID = [0.5, 0.9, 0.999, 1.0, 1.5, 10.0]  # dimensionless x_k = beta*i^2*dt
BIAS_X = 0.01             # per-step x for the rational bias check (small)
BIAS_N = 500              # number of steps for the rational bias check
I_AC = 5.0                # [A] sinusoid amplitude (checks 4, 5)
OMEGA = 2.0 * math.pi * 50.0  # [rad/s] 50 Hz (checks 4, 5)
KAPPA = 0.01              # [Ohm/s] linear drift slope delta_R = kappa*t (check 4)
B_OFFSET = 0.025          # [A] constant current-sensor offset b (check 4); eps_rel = b/I = 0.5%
T_WINDOW_S = 10.0         # [s] search window for the envelope crossing (check 4)
# Midpoint-order check: if the window were exactly one period, all
# Euler-Maclaurin boundary terms vanish and the midpoint rule becomes
# spectrally exact for band-limited periodic integrands (DFT orthogonality,
# theory.md Section 7), making the O(dt^2) rate invisible. The window is
# therefore extended slightly beyond one period so that f'(T) - f'(0) != 0,
# and both grids (h and h/2) close it with an exact integer number of full
# steps (N even), keeping the leading error coefficient refinement-stable.
MID_WINDOW_MULT = 1.1     # window length in periods (TEST INPUT)
MID_N_STEPS = 40          # steps for grid h (even, so h/2 uses 2*N) (TEST INPUT)


def check_exp_exactness():
    """Check 1: exactness of the exponential scheme for piecewise-constant i^2."""
    pattern = [2.0 ** 2, 5.0 ** 2, 0.0 ** 2]  # TEST INPUT: i alternates 2 A / 5 A / 0 A
    n_steps = 300                             # TEST INPUT
    i2 = [pattern[k % 3] for k in range(n_steps)]
    beta, R0 = inst.BETA_PER_A2_S, inst.R2_I_OHM  # frozen constants
    states = integ.exp_integrator(i2, DT_BASE, beta, R0)
    max_rel_dev = 0.0
    j_cum = 0.0
    for k, r in enumerate(states):
        j_cum += i2[k] * DT_BASE
        exact_k = R0 * math.exp(beta * j_cum)
        max_rel_dev = max(max_rel_dev, abs(r - exact_k) / exact_k)
    return {"flag": max_rel_dev < 1e-12, "metric": {"max_rel_dev": max_rel_dev}}


def check_positivity_sweep():
    """Check 2: exp scheme pole-free; rational scheme pole/negative at x >= 1."""
    beta, R0 = inst.BETA_PER_A2_S, inst.R2_I_OHM  # frozen constants
    exp_ok = True
    rational_ok = True
    rational_none_at = []
    for x_target in X_GRID:
        i2 = x_target / (beta * DT_BASE)  # TEST INPUT: realizes x_k = beta*i^2*dt
        x_real = beta * i2 * DT_BASE      # identical arithmetic to the integrator
        r_exp = integ.exp_integrator([i2], DT_BASE, beta, R0)[0]
        exp_ok = exp_ok and (r_exp is not None and r_exp > 0.0 and math.isfinite(r_exp))
        r_rat = integ.rational_integrator([i2], DT_BASE, beta, R0)[0]
        if x_real >= 1.0:
            rational_ok = rational_ok and (r_rat is None)
            if r_rat is None:
                rational_none_at.append(x_target)
        else:
            rational_ok = rational_ok and (
                r_rat is not None and r_rat > 0.0 and math.isfinite(r_rat)
            )
    return {
        "exp_pole_free": exp_ok,
        "rational_pole_detected": rational_ok,
        "metric": {"x_grid": X_GRID, "rational_none_at": rational_none_at},
    }


def check_rational_bias():
    """Check 3: accumulated log-bias of the rational scheme vs theory (Sec. 5.3)."""
    beta, R0 = inst.BETA_PER_A2_S, inst.R2_I_OHM  # frozen constants
    i2 = BIAS_X / (beta * DT_BASE)  # TEST INPUT: constant current realizing x = BIAS_X
    r_rat = integ.rational_integrator([i2] * BIAS_N, DT_BASE, beta, R0)[-1]
    T = BIAS_N * DT_BASE
    r_exact = R0 * math.exp(beta * i2 * T)  # exact closed form (piecewise-constant i^2)
    measured = math.log(r_rat / r_exact)
    predicted = 0.5 * beta ** 2 * DT_BASE * (i2 ** 2) * T  # (beta^2*dt/2)*int_0^T i^4 dt
    rel_err = abs(measured - predicted) / abs(predicted)
    return {
        "flag": rel_err < 0.05,
        "metric": {"bias_measured": measured, "bias_predicted": predicted, "rel_err": rel_err},
    }


def check_crossover():
    """Check 4: envelope crossing time vs t_x = 2I/(omega*b) (theory.md Section 2)."""
    # NOTE: with the stated test inputs the formula gives t_x = 1.2732 s
    # (= 63.66 periods); the task sheet's '0.6366 s' is a factor-of-2 slip,
    # the formula 2I/(omega*b) is authoritative and is what is verified here.
    t_x = 2.0 * I_AC / (OMEGA * B_OFFSET)  # TEST INPUTS: I_AC, OMEGA, B_OFFSET

    def f(t):
        return B_OFFSET * KAPPA * t * t / 2.0 - KAPPA * I_AC * t / OMEGA  # C(t) - M_env(t)

    lo, hi = 1e-9, T_WINDOW_S  # TEST INPUT window; f(lo) < 0 < f(hi)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0.0:
            hi = mid
        else:
            lo = mid
    t_cross = 0.5 * (lo + hi)
    rel_err = abs(t_cross - t_x) / t_x
    periods = t_x / (2.0 * math.pi / OMEGA)  # = 1/(pi*eps_rel) ~ 63.7
    return {
        "flag": rel_err < 1e-6,
        "metric": {"t_x_s": t_x, "t_cross_numeric_s": t_cross, "rel_err": rel_err, "t_x_periods": periods},
    }


def check_midpoint_order():
    """Check 5: midpoint quadrature of i^2 is O(dt^2) for smooth i (ratio ~ 4).

    Window T = MID_WINDOW_MULT * one period (see header note); grid h closes
    the window with MID_N_STEPS full steps, grid h/2 with 2*MID_N_STEPS.
    """
    T0 = 2.0 * math.pi / OMEGA              # one period [s]
    T = MID_WINDOW_MULT * T0                # TEST INPUT window
    h = T / MID_N_STEPS                     # grid step for the coarse run

    def midpoint(step):
        n = int(round(T / step))  # full steps only; closes at T within machine precision
        s = 0.0
        for k in range(n):
            t_mid = (k + 0.5) * step
            s += I_AC ** 2 * math.sin(OMEGA * t_mid) ** 2 * step
        return s

    exact = I_AC ** 2 * (T / 2.0 - math.sin(2.0 * OMEGA * T) / (4.0 * OMEGA))
    e1 = abs(midpoint(h) - exact)
    e2 = abs(midpoint(0.5 * h) - exact)
    ratio = e1 / e2
    return {"flag": 3.5 <= ratio <= 4.5, "metric": {"ratio": ratio}}


def run_checks():
    """Run all theory checks; return the manifest-ready M2_1_1_2 payload."""
    pos = check_positivity_sweep()
    results = {
        "exp_exact": check_exp_exactness(),
        "pos_sweep": pos,
        "rational_bias": check_rational_bias(),
        "crossover": check_crossover(),
        "midpoint_order": check_midpoint_order(),
    }
    checks = {
        "exp_exact": results["exp_exact"]["flag"],
        "exp_pole_free": pos["exp_pole_free"],
        "rational_pole_detected": pos["rational_pole_detected"],
        "bias_formula_verified": results["rational_bias"]["flag"],
        "crossover_verified": results["crossover"]["flag"],
        "quadrature_order2": results["midpoint_order"]["flag"],
    }
    metrics = {
        "exp_max_rel_dev": results["exp_exact"]["metric"]["max_rel_dev"],
        "pos_sweep": pos["metric"],
        "bias_measured": results["rational_bias"]["metric"]["bias_measured"],
        "bias_predicted": results["rational_bias"]["metric"]["bias_predicted"],
        "bias_rel_err": results["rational_bias"]["metric"]["rel_err"],
        "t_x_s": results["crossover"]["metric"]["t_x_s"],
        "t_cross_numeric_s": results["crossover"]["metric"]["t_cross_numeric_s"],
        "crossover_rel_err": results["crossover"]["metric"]["rel_err"],
        "t_x_periods": results["crossover"]["metric"]["t_x_periods"],
        "midpoint_ratio": results["midpoint_order"]["metric"]["ratio"],
    }
    all_pass = all(checks.values())
    return {"milestone": "M2_1.1.2", "checks": checks, "metrics": metrics, "all_pass": all_pass}


def main():
    import json

    payload = run_checks()
    print(json.dumps(payload, ensure_ascii=False))
    with open(ROOT / "STATUS.log", "a", encoding="utf-8") as f:
        f.write(f"M2_1.1.2 theory verification: all_pass={str(payload['all_pass']).lower()}\n")
    return 0 if payload["all_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
