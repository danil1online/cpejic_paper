"""Frozen problem constants for the CPEJIC study (Paper 1).

Sub-step 1.1.1, milestone M1. This file defines ALL problem constants and
analytical ground truth of the experiment. After the M1 commit this file is
STRICTLY READ-ONLY: no parameter may be altered or relaxed in later sub-steps.
No computations are performed here except the single derived parameter BETA,
whose defining formula is part of the frozen specification.
"""

# ---------------------------------------------------------------------------
# Toroid reference sample (dissertation Ch.2, tables 2.1/2.3)
# ---------------------------------------------------------------------------
W_TURNS = 196          # winding turns [-]
R_I_OHM = 10.0         # initial cold winding resistance [Ohm]
L_MAX_H = 1.148        # maximum inductance [H]
PSI_R_WB = 0.00417     # residual flux linkage [Wb]
PSI_M_WB = 0.00794     # magnetizing (maximum) flux linkage [Wb]

# ---------------------------------------------------------------------------
# Second scale: proportional electromagnet
# ---------------------------------------------------------------------------
W2_TURNS = 950         # winding turns [-]
R2_I_OHM = 24.5        # initial cold winding resistance [Ohm]
CORE_AREA_M2 = 127e-6  # magnetic core cross-section area [m^2]
CORE_PATH_M = 0.056    # mean magnetic path length [m]
M_CU_KG = 0.027        # copper mass of the winding [kg]
C_CU_J_PER_KG_K = 385.0  # specific heat of copper [J/(kg*K)]

# ---------------------------------------------------------------------------
# Material properties / reference state
# ---------------------------------------------------------------------------
ALPHA_CU_PER_K = 0.00393  # temperature coefficient of copper resistivity [1/K]
T_REF_K = 293.0           # reference temperature [K]

# ---------------------------------------------------------------------------
# Derived thermal parameter (frozen defining formula)
# ---------------------------------------------------------------------------
# beta = alpha * R_I / (c * m); units [1/(A^2*s)]
BETA_PER_A2_S = ALPHA_CU_PER_K * R2_I_OHM / (C_CU_J_PER_KG_K * M_CU_KG)
# BETA_TOROID: the toroid copper mass is to be identified in sub-step 1.1.3;
# do NOT invent it. Kept as a placeholder -> null in results/manifest.json.
BETA_TOROID = None       # [1/(A^2*s)], placeholder

# ---------------------------------------------------------------------------
# Canonical method names (frozen, see docs/naming.md)
# ---------------------------------------------------------------------------
METHOD_NAME_RU = "Причинный параметрический метод экспоненциальной компенсации температурного дрейфа сопротивления обмотки (метод экспоненциального джоулева интегратора, ЭДжИ)"
METHOD_NAME_EN = "Causal Parametric Exponential Joule-Integral Compensation (CPEJIC)"
METHOD_ABBR_EN = "CPEJIC"
METHOD_ABBR_RU = "ЭДжИ"

# ---------------------------------------------------------------------------
# Baseline validation grid from the dissertation [winding resistance drift, %]
# ---------------------------------------------------------------------------
LEGACY_DRIFT_SWEEP_PCT = [0.03, 0.05, 0.1, 0.3, 1.0, 3.0, 5.0]
