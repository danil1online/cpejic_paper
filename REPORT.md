# REPORT — Milestone M3a (sub-step 1.1.3), includes M1 + M2 baselines

Generated solely from `results/manifest.json`.

- Current milestone: `M3_1.1.3`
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
| BETA_TOROID | null (placeholder in instance.py; derived value in results/derived_geometry.json) |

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

## M3a checks (sub-step 1.1.3, ngspice flux-domain verification + series a/b + a6)

| Check | Result |
|---|---|
| a4_pass | PASS |
| spice_verification_all_pass | PASS |
| order_check_factor5 | PASS |
| a6_r_track | PASS |
| a6_flux_reduction_ge90pct | PASS |
| series_b_exp_finite | PASS |
| series_b_pole_at_x1 | PASS |

- r_impl (C4 R(t) path): **table**
- Drive adaptation: independent voltage sources are non-functional in this ngspice-39 build; S1 flux-domain verification uses an ideal current source at the exact inverse-curve operating point and checks ngspice's voltage response (see docs/experiment.md)
- S2 rule (verbatim): `chain_floor = max|oracle| at delta=0; if <= 0.01: per point/metric |oracle|<=0.01 and (naive responding => |oracle|<=0.1*|naive|) and |oracle|<=0.25*min(naive over sweep); else |oracle|<=max(0.01, 1.2*chain_floor)`
- a4_prime = True, a4_with_floor = false (fallback pass: null)
- chain_floor_pct (oracle at delta=0): psi_r = 0.000132, psi_m = 0.001995 (budget 0.01%)

### Series (a) drift sweep (normalized point errors, %)

| tag | drift % | naive psi_r | oracle psi_r | blind psi_r | naive psi_m | oracle psi_m | blind psi_m | spice flags |
|---|---|---|---|---|---|---|---|---|
| d3 | 0.03 | -0.00172 | -0.000132 | -0.00172 | -0.00200 | -0.001995 | -0.00200 | ... |
| d5 | 0.05 | -0.00278 | -0.000132 | -0.00278 | -0.00200 | -0.001995 | -0.00200 | ... |
| d10 | 0.10 | -0.00543 | -0.000132 | -0.00543 | -0.00200 | -0.001995 | -0.00200 | ... |
| d30 | 0.30 | -0.01602 | -0.000132 | -0.01602 | -0.00200 | -0.001995 | -0.00200 | ... |
| d100 | 1.00 | -0.05309 | -0.000133 | -0.05309 | -0.00199 | -0.001995 | -0.00199 | ... |
| d300 | 3.00 | -0.15900 | -0.000136 | -0.15900 | -0.00199 | -0.001995 | -0.00199 | ... |
| d500 | 5.00 | -0.26491 | -0.000138 | -0.26491 | -0.00199 | -0.001995 | -0.00199 | ... |

### a6 long-window blind consistency (second scale, pure python)

| Metric | Value |
|---|---|
| i_rms [A] | 0.18923 |
| final drift [%] | 1.0000 |
| max rel R error (blind vs exact) | 2.738e-11 |
| flux err naive / blind [Wb] | 2.092e-04 / 5.503e-06 |
| flux error reduction [%] | 97.37 (budget >= 90) |

### Series (b): C2 pole demonstration (integrator level)

| nr (= x at dt) | dt [ms] | rational first None step | exp max log bias | rat max log bias | rat diverged near pole |
|---|---|---|---|---|---|
| 0.5 | 21.5921 | null | 5.773e-15 | 38.629436111989065 | false |
| 0.9 | 38.8659 | null | 2.065e-14 | 280.51701859880916 | false |
| 0.999 | 43.1411 | null | 2.642e-14 | 602.6930384561779 | true |
| 1.0 | 43.1843 | 1 | 1.066e-14 | null | false |
| 1.5 | 64.7764 | 1 | 1.443e-14 | null | false |

## Status

**all_pass: true** (M1 baseline AND M2 AND M3a)

STATUS=PASS
