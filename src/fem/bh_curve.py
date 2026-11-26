"""Anhysteretic B-H ground-truth curve and flux-linkage model (C1 + C5/Q3).

Curve (smooth, odd, monotone saturating):

    B(H) = B_sat * tanh(mu0 * MU_R_DIFF_MAX * H / B_sat)

with dB/dH(0) = mu0*MU_R_DIFF_MAX exactly, so the differential inductance at
i = 0 equals L_max of src/instance.py by construction (see geometry.py).

Flux linkage of the winding for current i:

    lambda_anh(i) = w * S * B(w * i / l_m)          (Ampere mean path)
    lambda_true(i) = lambda_anh(i) + PSI_R * tanh(i / i_char)

The second term is a SMOOTH REMANENCE MODEL (flag F2/Q3 of the plan): it
reproduces the frozen residual flux linkage PSI_R_WB as the offset reached
for |i| >> i_char, while keeping lambda_true single-valued and odd. Full
hysteresis (Jiles-Atherton) is deferred to Paper 3. The transition width of
the offset is chosen so that it settles over ~10% of i_max:

    i_char = (TRANSITION_FRAC / 4) * i_max,   tanh(+/-2) = +/-0.964

i_max itself is CALIBRATED (bisection) so that lambda_true(i_max) matches the
frozen PSI_M_WB within 2% (the operating point of the synthetic experiment).
"""
import math

import numpy as np

from src import instance as inst
from src.fem import geometry

TRANSITION_FRAC = 0.10      # [-] remanence offset settles over this fraction of i_max


def lambda_anh(i, geo):
    """Anhysteretic flux linkage [Wb] for current i [A] (scalar)."""
    h = inst.W_TURNS * float(i) / geo["l_m_m"]
    arg = geometry.MU0 * geometry.MU_R_DIFF_MAX * h / geometry.B_SAT_T
    return inst.W_TURNS * geo["s_core_m2"] * geometry.B_SAT_T * math.tanh(arg)


def lambda_anh_vec(i_arr, geo):
    """Vectorized anhysteretic flux linkage [Wb] for current array [A]."""
    i_arr = np.asarray(i_arr, dtype=float)
    h = inst.W_TURNS * i_arr / geo["l_m_m"]
    arg = geometry.MU0 * geometry.MU_R_DIFF_MAX * h / geometry.B_SAT_T
    return (inst.W_TURNS * geo["s_core_m2"] * geometry.B_SAT_T
            * np.tanh(arg))


def _k_i(geo):
    """Anhysteretic slope constant k_i = mu0*mu_r*w/(l_m*B_sat) [1/A]."""
    return (geometry.MU0 * geometry.MU_R_DIFF_MAX * inst.W_TURNS
            / (geo["l_m_m"] * geometry.B_SAT_T))


def dlambda_anh_di(i, geo):
    """Differential anhysteretic inductance L_anh(i) = d lambda_anh / di [H].

    L_anh(i) = w*S*B_sat*k_i*sech^2(k_i*i); L_anh(0) = L_max exactly.
    """
    k = _k_i(geo)
    x = k * float(i)
    sech2 = 1.0 / math.cosh(x) ** 2
    return inst.W_TURNS * geo["s_core_m2"] * geometry.B_SAT_T * k * sech2


def dlambda_anh_di_vec(i_arr, geo):
    """Vectorized differential anhysteretic inductance [H]."""
    i_arr = np.asarray(i_arr, dtype=float)
    k = _k_i(geo)
    x = k * i_arr
    sech2 = 1.0 / np.cosh(x) ** 2
    return (inst.W_TURNS * geo["s_core_m2"] * geometry.B_SAT_T * k * sech2)


def i_from_lambda_anh(lam, geo):
    """Exact inverse of the anhysteretic curve: current [A] for flux [Wb].

    B = lam/(w*S); H = (B_sat/(mu0*mu_r)) * atanh(B/B_sat); i = H*l_m/w.
    Requires |lam| < w*S*B_sat (atanh domain).
    """
    b = float(lam) / (inst.W_TURNS * geo["s_core_m2"])
    h = (geometry.B_SAT_T / (geometry.MU0 * geometry.MU_R_DIFF_MAX)) \
        * math.atanh(b / geometry.B_SAT_T)
    return h * geo["l_m_m"] / inst.W_TURNS


def i_from_lambda_anh_vec(lam_arr, geo):
    """Vectorized exact inverse of the anhysteretic curve [A]."""
    lam_arr = np.asarray(lam_arr, dtype=float)
    b = lam_arr / (inst.W_TURNS * geo["s_core_m2"])
    h = (geometry.B_SAT_T / (geometry.MU0 * geometry.MU_R_DIFF_MAX)) \
        * np.arctanh(b / geometry.B_SAT_T)
    return h * geo["l_m_m"] / inst.W_TURNS


def lambda_true(i, geo, i_char):
    """Full ground-truth flux linkage [Wb] including smooth remanence."""
    return lambda_anh(i, geo) + inst.PSI_R_WB * math.tanh(float(i) / i_char)


def lambda_true_vec(i_arr, geo, i_char):
    """Vectorized full flux linkage [Wb]."""
    i_arr = np.asarray(i_arr, dtype=float)
    return (lambda_anh_vec(i_arr, geo)
            + inst.PSI_R_WB * np.tanh(i_arr / float(i_char)))


def calibrate_i_max(geo, tol=2.0e-2):
    """Calibrate i_max so that lambda_true(i_max) = PSI_M_WB within `tol`.

    Start from the documented test input i0 = 8 * PSI_M / L_max; if
    lambda_true(i0) is outside [0.9, 1.3] * PSI_M (it is), bisect on i_max to
    hit PSI_M within tol (achieved ~1e-14). The remanence scale i_char =
    (TRANSITION_FRAC/4) * i_max is updated at each fixed-point iteration.

    Returns (i_max, i_char, lambda_at_imax).
    """
    psi_m = float(inst.PSI_M_WB)
    i = 8.0 * psi_m / float(inst.L_MAX_H)      # documented starting value
    for _ in range(50):                        # fixed-point on i_char(i_max)
        i_char = (TRANSITION_FRAC / 4.0) * i

        def g(x):
            return lambda_true(x, geo, i_char) - psi_m

        # g is strictly increasing; bracket the root around the current guess
        lo, hi = 1.0e-9, i
        while g(hi) < 0.0:                     # expand upper bound if needed
            hi *= 2.0
        for _ in range(200):                   # bisection to machine precision
            mid = 0.5 * (lo + hi)
            if g(mid) > 0.0:
                hi = mid
            else:
                lo = mid
        i_new = 0.5 * (lo + hi)
        if abs(i_new - i) <= 1.0e-12 * max(1.0, i):
            i = i_new
            break
        i = i_new
    i_char = (TRANSITION_FRAC / 4.0) * i
    lam = lambda_true(i, geo, i_char)
    assert abs(lam - psi_m) / psi_m <= tol, \
        f"i_max calibration failed: rel err {abs(lam - psi_m) / psi_m}"
    return i, i_char, lam
