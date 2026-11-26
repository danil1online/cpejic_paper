"""Series (c) miniaturization: scale definitions and integrator scenarios.

Interpretation (documented in docs/experiment.md): the core and field
geometry stay FIXED (C1, results/derived_geometry.json); only the winding
copper is scaled down by a mass factor s in {1.0, 0.3, 0.1, 0.03}:

    A_w(s) = A_w*s          (same turn count w, same mean turn length)
    m(s)   = m_toroid*s     [kg]
    R_I(s) = R_I/s          [Ohm]   (thinner wire, higher resistance)
    beta(s)= beta_toroid/s^2 [1/(A^2 s)]

CHECK of the beta scaling (per task): beta = alpha*R_I/(c*m); with
R_I ~ 1/s and m ~ s one gets beta(s) = alpha*(R_I/s)/(c*m*s)
= beta_toroid/s^2 (NOT 1/s). The thermal ODE dR/dt = beta(s)*i^2*R uses
this beta(s); it is also the exact adiabatic limit of the FEM model in
src/fem/thermal.py (unit tested there via R_eff(0) == R_I(s)).

Cooling: convective BC on the winding outer surface, h = 50 W/m^2 K. The
winding is homogenized as an annular block occupying the SAME window at
every scale (fixed outer surface A_surf, copper volume fraction f1*s with
f1 = V_cu/V_block the C1 fill fraction). Thermal capacity c*m(s) shrinks
proportional to s while the cooling conductance h*A_surf stays fixed, so

    tau_c(s) = c*m(s)/(h*A_surf)  proportional to  s.

This is NOT the s^(1/3) law of geometrically similar shrinking: here the
window is fixed, only the copper inside it shrinks. Both scalings lead to
the same qualitative conclusion (Ad grows as s shrinks); tau_c ~ s is the
one consistent with the frozen C1 geometry and is used here.

Excitation per scale (iso-drift): constant DC I0(s) chosen so the
ADIABATIC drift at t = 60 s is exactly 5%:

    I0(s) = sqrt(ln(1.05)/(beta(s)*60))  =  s * I0(1).

Consequences used below: J_copper(s) = I0(s)/A_w(s) = I0(1)/A_w is
scale-independent in the iso-drift scenario, and P0(s) = I0(s)^2*R_I(s)
= s*P0(1) shrinks proportional to s.

Integrator scenarios (pure python, src/methods/integrators.py):
  - "iso_drift":     I0 per scale, dt_num = 1 ms. x = beta(s)*I0(s)^2*dt
                     = ln(1.05)/60*1e-3 ~ 8.13e-7 for ALL s (no pole).
  - "fixed_current": I0_fixed = I0(1) for all scales, so beta(s)*I0^2
                     grows like 1/s^2; the timestep dt_num is chosen so
                     that x(s=0.03) >= 1.5 (documented stress test). With
                     dt_num = DT_FIXED_S = 2.0 s: x = [1.63e-3, 1.81e-2,
                     0.163, 1.807] - the rational pole appears exactly at
                     the smallest scale, while x < 1 (honestly reported)
                     at all larger scales. NOTE: the task's suggested
                     5 ms would give x(s=0.03) = 4.5e-3 << 1; the correct
                     crossing requires dt_num >= ln-free value ~1.66 s,
                     hence 2.0 s is used and documented here.
"""
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent

# --- frozen C1 geometry (results/derived_geometry.json - read, not regenerated)
with open(ROOT / "results" / "derived_geometry.json", "r", encoding="utf-8") as _f:
    GEO = json.load(_f)

A_W_M2 = GEO["a_w_m2"]                 # 1.311e-7 m^2 (s=1 wire cross-section)
L_WIRE_M = GEO["l_wire_m"]             # 76.218 m total copper length
R_MEAN_M = GEO["r_mean_m"]             # 0.05 m
S_CORE_SIDE_M = math.sqrt(GEO["s_core_m2"])
T_W_M = GEO["t_w_m"]                   # 0.008 m radial window thickness
H_W_M = GEO["h_w_m"]                   # 0.02 m axial window height
M_TOROID_KG = GEO["m_toroid_kg"]       # 0.08953 kg copper at s=1
BETA_TOROID = GEO["beta_toroid_per_a2_s"]

# --- frozen instance constants (src/instance.py, read-only)
from src import instance as _inst  # noqa: E402

ALPHA = _inst.ALPHA_CU_PER_K          # 0.00393 1/K
R_I_OHM = _inst.R_I_OHM               # 10 Ohm at s=1
C_CU = _inst.C_CU_J_PER_KG_K          # 385 J/(kg K)

# --- fixed material / protocol constants (series c)
RHO_CU = 8960.0                       # kg/m^3
RHO_E293 = 1.72e-8                    # Ohm m at 293 K
K_CU = 400.0                          # W/(m K)
H_CONV = 50.0                         # W/(m^2 K) convective coefficient
T_AMB = 293.0                         # K ambient
T_END_S = 60.0                        # s simulation horizon
DRIFT_TARGET = math.log(1.05)         # ln(1.05): exact 5% adiabatic drift
DT_THERMAL = 0.05                     # s implicit-Euler step (1200 steps)
DT_NUM_ISO = 1e-3                     # s integrator step, iso_drift scenario
# integrator step for the fixed_current scenario (documented stress test):
# x(s=0.03) = beta_toroid*I0(1)^2*dt/s^2 >= 1.5 requires dt >= 1.66 s;
# the task's suggested 5 ms would give x(s=0.03) = 4.5e-3 << 1 (its estimate
# missed a factor ~250), so dt_num = 2.0 s is used: x(s=0.03) = 1.807 >= 1.5
# while x < 1 at all larger scales (honestly reported in the manifest).
DT_FIXED_S = 2.0
SCALES = (1.0, 0.3, 0.1, 0.03)
MESH_NX = 8                          # block elements in r direction (1 mm)
MESH_NY = 20                         # block elements in z direction (1 mm)

# --- derived block geometry (homogenized annular block in r-z)
R_IN_M = R_MEAN_M + S_CORE_SIDE_M / 2.0          # 0.05789 m core/winding interface
R_OUT_M = R_IN_M + T_W_M                         # 0.06589 m outer radius
V_BLOCK_M3 = math.pi * (R_OUT_M ** 2 - R_IN_M ** 2) * H_W_M
V_CU_M3 = A_W_M2 * L_WIRE_M                      # copper volume at s=1
FILL_F1 = V_CU_M3 / V_BLOCK_M3                   # C1 fill fraction ~0.1606
A_SURF_M2 = 2.0 * math.pi * R_OUT_M * H_W_M + \
    2.0 * math.pi * (R_OUT_M ** 2 - R_IN_M ** 2)  # fixed outer surface


def scale_params(s):
    """All per-scale physical parameters for miniaturization factor s."""
    a_w_s = A_W_M2 * s
    m_s = M_TOROID_KG * s
    r_i_s = R_I_OHM / s
    beta_s = BETA_TOROID / (s * s)
    i0_iso = math.sqrt(DRIFT_TARGET / (beta_s * T_END_S))
    j_copper = i0_iso / a_w_s
    q0 = FILL_F1 * s * RHO_E293 * j_copper ** 2
    c_eff = FILL_F1 * s * RHO_CU * C_CU
    k_eff = FILL_F1 * s * K_CU
    tau_c = C_CU * m_s / (H_CONV * A_SURF_M2)
    return {
        "s": s,
        "m_kg": m_s,
        "a_w_m2": a_w_s,
        "R_I_ohm": r_i_s,
        "beta_per_a2_s": beta_s,
        "I0_iso_a": i0_iso,
        "I0_fixed_a": math.sqrt(DRIFT_TARGET / (BETA_TOROID * T_END_S)),
        "J_copper_a_m2": j_copper,
        "q0_w_m3": q0,
        "C_eff_j_m3k": c_eff,
        "k_eff_w_mk": k_eff,
        "tau_c_s": tau_c,
        "Ad": T_END_S / tau_c,
    }


def x_values_iso(s):
    """x = beta(s)*I0(s)^2*dt for the iso_drift integrator scenario."""
    p = scale_params(s)
    return p["beta_per_a2_s"] * p["I0_iso_a"] ** 2 * DT_NUM_ISO


def x_values_fixed(s):
    """x = beta(s)*I0(1)^2*dt for the fixed_current integrator scenario."""
    p = scale_params(s)
    return p["beta_per_a2_s"] * p["I0_fixed_a"] ** 2 * DT_FIXED_S
