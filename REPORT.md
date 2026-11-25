# REPORT — Milestone M2 (sub-step 1.1.2), includes M1 baseline

Generated solely from `results/manifest.json`.

- Current milestone: `M2_1.1.2`
- Method (EN): Causal Parametric Exponential Joule-Integral Compensation (CPEJIC)
- Method (RU): Причинный параметрический метод экспоненциальной компенсации температурного дрейфа сопротивления обмотки (метод экспоненциального джоулева интегратора, ЭДжИ)
- Abbreviations: EN `CPEJIC`, RU `ЭДжИ`

## M1 checks (sub-step 1.1.1, baseline kept)

| Check | Result |
|---|---|
| names_match | PASS |
| constants_frozen | PASS |
| beta_value | PASS |
| json_strict | PASS |

### Frozen constants (from manifest)

| Constant | Value |
|---|---|
| ALPHA_CU_PER_K | 0.00393 |
| CORE_AREA_M2 | 0.000127 |
| CORE_PATH_M | 0.056 |
| C_CU_J_PER_KG_K | 385.0 |
| LEGACY_DRIFT_SWEEP_PCT | [0.03, 0.05, 0.1, 0.3, 1.0, 3.0, 5.0] |
| L_MAX_H | 1.148 |
| M_CU_KG | 0.027 |
| PSI_M_WB | 0.00794 |
| PSI_R_WB | 0.00417 |
| R2_I_OHM | 24.5 |
| R_I_OHM | 10.0 |
| T_REF_K | 293.0 |
| W2_TURNS | 950 |
| W_TURNS | 196 |
| BETA_PER_A2_S | 0.00926262626263 |
| BETA_TOROID | null (placeholder; identified in sub-step 1.1.3) |

## M2 checks (sub-step 1.1.2, theory formalization + integrator verification)

| Check | Result |
|---|---|
| exp_exact | PASS |
| exp_pole_free | PASS |
| rational_pole_detected | PASS |
| bias_formula_verified | PASS |
| crossover_verified | PASS |
| quadrature_order2 | PASS |
| tests_pass | PASS |

### Key metrics

| Metric | Value |
|---|---|
| exp_max_rel_dev (piecewise-constant i^2) | 1.186e-14 |
| x-grid (positivity sweep) | [0.5, 0.9, 0.999, 1.0, 1.5, 10.0] |
| rational scheme None at x >= 1 | [1.0, 1.5, 10.0] |
| rational bias measured ln(R_rat/R_exact) | 2.516793e-02 |
| rational bias predicted (beta^2*dt/2)*int i^4 dt | 2.500000e-02 |
| bias formula relative error | 6.717e-03 |
| crossover time t_x = 2I/(omega*b) | 1.273240 s (63.66 periods) |
| numeric envelope crossing | 1.273239545 s (rel err 0.00e+00) |
| midpoint O(dt^2) error ratio (expect ~4) | 4.0105 |

## Status

**all_pass: true** (M1 baseline AND M2 checks)

STATUS=PASS
