"""Derived toroid geometry for sub-step 1.1.3 (CPEJIC Paper 1), correction C1.

Interpretation of the frozen constant L_MAX_H (documented in docs/experiment.md):
L_max is the MAXIMUM DIFFERENTIAL inductance of the sample, i.e. the value of
d(lambda)/di at i = 0. The core differential permeability at zero field is a
design choice (nanocrystalline / permalloy-class measurement toroid):

    MU_R_DIFF_MAX = 3.0e4  [-]

From the classical toroid formula L = w^2 * mu0 * mu_r * S / l_m with
l_m = 2*pi*R_mean the core cross-section is DERIVED (never invented):

    S = L_max * l_m / (w^2 * mu0 * MU_R_DIFF_MAX)

All other winding quantities follow from the frozen R_I and the geometry:
mean turn length -> wire length -> wire area (from R_I = rho_e*l/A) -> copper
mass -> derived thermal parameter BETA_TOROID. Nothing in src/instance.py is
modified; the derived values are stored in results/derived_geometry.json and
in the manifest M3a key.

Units: SI throughout unless suffixed otherwise.
"""
import math

from src import instance as inst

# ---------------------------------------------------------------------------
# Design choices / fixed material data (documented, not frozen problem params)
# ---------------------------------------------------------------------------
MU0 = 4.0 * math.pi * 1.0e-7      # [H/m] vacuum permeability
RHO_CU_293 = 1.72e-8              # [Ohm*m] copper resistivity at 293 K
RHO_MASS_CU = 8960.0              # [kg/m^3] copper mass density
FILL_FACTOR = 0.6                 # [-] winding window fill factor (k_fill)

MU_R_DIFF_MAX = 3.0e4             # [-] differential permeability at H=0 (C1)
B_SAT_T = 1.7                     # [T] saturation of the anhysteretic curve
R_MEAN_M = 0.050                  # [m] core mean radius
T_W_M = 0.008                     # [m] winding window radial thickness
H_W_M = 0.020                     # [m] winding window axial height


def derive_geometry():
    """Derive the full toroid geometry from frozen constants + C1 design choice.

    Returns a dict of derived quantities (strict-JSON compatible: floats only).
    Raises AssertionError on any internal inconsistency.
    """
    w = float(inst.W_TURNS)
    l_max = float(inst.L_MAX_H)
    psi_m = float(inst.PSI_M_WB)
    psi_r = float(inst.PSI_R_WB)
    r_i = float(inst.R_I_OHM)

    # --- core -------------------------------------------------------------
    l_m = 2.0 * math.pi * R_MEAN_M
    s_core = l_max * l_m / (w * w * MU0 * MU_R_DIFF_MAX)
    side = math.sqrt(s_core)
    l_recomputed = w * w * MU0 * MU_R_DIFF_MAX * s_core / l_m
    assert abs(l_recomputed - l_max) / l_max < 1.0e-9, \
        "L recomputation inconsistent with L_max"

    b_m = psi_m / (w * s_core)     # operating (maximum) flux density [T]
    b_r = psi_r / (w * s_core)     # residual flux density [T]
    assert 0.1 < b_m < 0.25, f"B_m={b_m} T outside plausible band"
    assert 0.4 < b_r / b_m < 0.7, f"B_r/B_m={b_r / b_m} not physical"

    # --- winding ----------------------------------------------------------
    r_w = R_MEAN_M + side / 2.0 + T_W_M / 2.0     # mean turn radius [m]
    l_wire = w * 2.0 * math.pi * r_w              # total wire length [m]
    a_w = RHO_CU_293 * l_wire / r_i               # wire cross-section [m^2]
    d_wire = math.sqrt(4.0 * a_w / math.pi)       # wire diameter [m]
    m_toroid = RHO_MASS_CU * l_wire * a_w         # copper mass [kg]
    beta_toroid = (inst.ALPHA_CU_PER_K * r_i
                   / (inst.C_CU_J_PER_KG_K * m_toroid))  # [1/(A^2 s)]

    # window fill check: required copper area vs available window area
    t_w, h_w = T_W_M, H_W_M
    widen_log = []
    while w * a_w / FILL_FACTOR > t_w * h_w:
        h_w *= 1.5
        widen_log.append(h_w)
    fill_needed = w * a_w / FILL_FACTOR           # [m^2] required window area
    window_area = t_w * h_w                       # [m^2] available window area
    assert fill_needed <= window_area, "window too small even after widening"

    return {
        # core
        "mu_r_diff_max": MU_R_DIFF_MAX,
        "b_sat_t": B_SAT_T,
        "r_mean_m": R_MEAN_M,
        "l_m_m": l_m,
        "s_core_m2": s_core,
        "s_core_side_m": side,
        "l_recomputed_h": l_recomputed,
        "l_rel_err": abs(l_recomputed - l_max) / l_max,
        "b_m_t": b_m,
        "b_r_t": b_r,
        # winding
        "t_w_m": t_w,
        "h_w_m": h_w,
        "window_widened_to_m": widen_log if widen_log else None,
        "r_w_m": r_w,
        "l_wire_m": l_wire,
        "a_w_m2": a_w,
        "d_wire_m": d_wire,
        "fill_factor": FILL_FACTOR,
        "fill_needed_m2": fill_needed,
        "window_area_m2": window_area,
        # thermal
        "m_toroid_kg": m_toroid,
        "beta_toroid_per_a2_s": beta_toroid,
    }
