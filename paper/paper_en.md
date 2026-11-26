# Causal Parametric Exponential Compensation of Winding Resistance Thermal Drift in Sensorless Flux-Linkage Measurement: Theory and Reproducible Numerical Validation

**Konstantin Shirokov & Danil Shaykhutdinov**
Platov South-Russian State Polytechnic University (NPI), Novocherkassk, Russia

## Abstract

Sensorless determination of the flux linkage (weber-ampere characteristic) of electromagnetic actuators integrates the terminal equation with a resistance model; thermal drift of the winding resistance is therefore the dominant systematic error. We present CPEJIC — Causal Parametric Exponential Joule-Integral Compensation (Russian: ЭДжИ) — a recursive online method with an O(1)-per-sample update, together with its first rigorous metrological audit. Five theorems are proved: self-consistency of the legacy formula only under an inverted sign convention; cross-term dominance (the dropped sensor-offset term exceeds the main drift estimate after t_x = 2I/(ωb), i.e. 63.66 periods at a 0.5% offset); the closed form R(t) = R_I exp(β∫i²dt) without finite-time blowup; pole-free exactness of the exponential update for every step size; and the pathology of the legacy rational (backward-Euler) iteration — pole at x = 1, negative resistance, log-bias (β²Δt/2)∫i⁴dt, nonphysical m→0 limit. Five numerical series on ngspice-39 and NGSolve/Netgen 6.2 validate the theory: a drift sweep (naive ψ_r error −0.00172%…−0.26491% over 0.03–5% drift, closed-form agreement ~1.0×, oracle at the 1.32e-4% chain floor); a pole grid (rational None at N_R ≥ 1, log-bias up to 602.7 below the pole, exponential bias ≤ 2.6e-14); miniaturization (deviation 2.068→4.643% against the 4.762% cap, Ad 1.26→42.07); a radial-gradient series (cooling share 99.996%, γ_pr = 0.283); and a skin-effect boundary (FEM vs Bessel ≤ 5.2e-11, f_0.3 = 1568.5 Hz). In a 30 s blind run the integrator tracks the true resistance to 2.7e-11 relative and reduces the flux error by 97.37%. The pipeline is open source (MIT) with a single-file validation manifest as the source of truth.

**Keywords:** sensorless control; flux linkage; weber-ampere characteristic; thermal drift; exponential integrator; electromagnetic actuator; reproducible research.

## 1. Introduction

Sensorless measurement of the flux linkage ψ(i) — the weber-ampere characteristic — is a classical tool of electromagnetic actuator diagnostics: indirect determination of the weber-ampere characteristic in an automated sensorless diagnostic system was formalized for proportional electromagnets and related mechanisms [12, 13], with dynamic magnetization characteristics studied as the measurement basis [11]. The authors' earlier work implemented an 'energy-based' interpolation of the varying winding resistance together with sensor-offset compensation in an automated sensorless diagnostic system [12]; the present paper supplies the rigorous metrological audit of that resistance-update family. The principle is deceptively simple: with terminal voltage u(t) and current i(t), ψ̂(t) = ψ(0) + ∫[u(τ) − i(τ)R]dτ, where R models the winding resistance. In practice the winding heats under its own Joule dissipation and the cold-resistance assumption becomes a growing systematic error. For copper with α = 0.00393 K⁻¹ a modest 50 K rise changes the resistance by roughly 20% — about 2 Ω per 50 K for the reference toroid (R_I = 10 Ω), large against every metrology budget below.

The sensorless literature addresses thermal drift mainly through estimation rather than compensation: current-ripple-based identification (IDIM) exploits PWM switching ripples to estimate inductance and position [1]; adaptive observers (EKF/MRAS, improved back-EMF observers with adaptive parameter estimation) are the workhorse of PMSM and induction-motor drives [3, 8]; for switched reluctance machines, circuit-based flux-linkage measurement with automated resistance correction at current zero crossings is standard, its known weakness being a hysteresis blind spot near the operating points where the correction is applied [2], surveyed with the wider SRM sensorless toolbox in [6]. Self-sensing position determination with hysteresis compensation via a play-operator Prandtl-Ishlinskii model has been developed for electromagnetic actuators [4]; finite-element thermal coupling of back-EMF waveforms was modelled and verified for line-start PMSMs [5]; motor thermal monitoring state of the art is reviewed in [7]. Magnetic nonlinearity itself — Jiles–Atherton micromagnetics [9], Preisach theory [10] — is deliberately kept outside this paper's scope (Section 3.2).

Despite this body of work, three metrological questions have never been answered rigorously for the exponential/rational resistance-update schemes used in direct flux-linkage integration: (i) **sign conventions** — under which drift definition is the legacy formula from the dissertation literature self-consistent; (ii) **numerical stability** — when does the legacy rational iteration R_k = R_{k−1}/(1 − x_k) develop a pole, and what is its systematic bias below the pole; (iii) **applicability boundaries** — which dimensionless numbers delimit the adiabatic thermal model, the discrete update, and the lumped-wire physics. This paper answers all three.

Our contributions are: (1) a complete theoretical audit of the flux-linkage error equation under the mandatory convention δ_R = R − R_I ≥ 0, with five proved theorems (sign self-consistency, cross-term dominance, closed-form thermal solution, pole-free exactness, rational-scheme pathology; Section 2); (2) the CPEJIC method — a causal, parametric, O(1)-per-sample online compensator built on the exact update R_k = R_{k−1} exp(β i_k² Δt) (Sections 2.4, 3); (3) five reproducible numerical series on ngspice-39 and NGSolve/Netgen 6.2.2608 — drift sweep with circuit-level verification, integrator pole grid, miniaturization, radial-gradient-versus-cooling decomposition, skin-effect frequency boundary (Section 4); (4) an open MIT-licensed repository in which every reported number is traceable to a single strict-JSON validation manifest (`results/manifest.json`) regenerable by `bash reproduce.sh`, with a 48-test unit suite and cross-validation sidecars (Section 6).

## 2. Theory

### 2.1 Sign convention and exact error equation

The terminal equation of a heating winding is u(t) = i(t)R(t) + dψ/dt with R(t) = R_I + δ_R(t); the **mandatory sign convention** (frozen in `docs/naming.md`) is δ_R(t) = R(t) − R_I ≥ 0 during heating. Measurements carry additive errors u_m = u + ε_u, i_m = i + ε_i; the naive estimate assumes the cold resistance, ψ̂(t) = ψ(0) + ∫[u_m(τ) − i_m(τ)R_I]dτ. Subtracting the true dynamics gives dE/dt = ε_u − ε_i R_I + i δ_R (E := ψ̂ − ψ), and integration yields

> **Form A:** E(t) = ∫[ε_u − ε_i R_I + i(τ)δ_R(τ)]dτ.

Substituting i = i_m − ε_i gives the equivalent **form B**, used by CPEJIC:

> **Form B:** E(t) = ∫[ε_u − ε_i R(τ) + i_m(τ)δ_R(τ)]dτ,

in which every term involves only measured quantities (u_m, i_m) and the model resistance R(t).

**Theorem 1 (sign convention).** The legacy dissertation formula, which keeps ∫[ε_u − ε_i R_I + i_m δ_R]dτ and drops the cross term −∫ε_i δ_R dτ, is self-consistent **only** under the inverted convention Δ_R = R_I − R(t) ≤ 0. Under the mandatory convention the drift contribution enters with +i_m δ_R; mixing conventions flips the sign of that term. ∎

### 2.2 Cross-term dominance

For sinusoidal drive i(t) = I sin(ωt), linear drift δ_R = κt and constant sensor offset ε_i = b, the main drift term M(t) = ∫iκτdτ has an envelope dominated by its secular part |M| ≲ κIt/ω, while the dropped cross term C(t) = (bκ/2)t² grows quadratically and non-oscillatorily. Equating envelopes gives

> t_x = 2I/(ωb) = 2/(ω ε_rel),  t_x/T = 1/(π ε_rel),  T = 2π/ω.

**Theorem 2 (cross-term dominance).** After ≈ 1/(π ε_rel) periods the dropped term exceeds the main drift estimate itself, so dropping it is inadmissible for precision metrology on AC with sensor offsets: at a 0.5% offset this is 63.66 periods, and the numerical envelope crossing measured in milestone M2 is t_x = 1.2732 s (relative error of the numeric crossing 0.0). The exact folding −ε_i R(t) of form B costs nothing — it uses already-measured quantities. ∎

### 2.3 Thermal model and closed form

The adiabatic lumped thermal model c m dT/dt = i²R(T), R(T) = R_I(1 + α(T − T_I)), is linear in R because dR/dT = αR_I:

> dR/dt = β i²(t) R,  β := α R_I/(c m).

**Theorem 3 (closed form).** For any locally-integrable i² and finite t, R(t) = R_I exp(β J(t)) with J(t) = ∫i²dτ the Joule integral; R is positive and finite for all finite t — no finite-time blowup in the adiabatic model. ∎

### 2.4 Exponential integrator: pole-free exactness

On a uniform grid the CPEJIC update is R_k = R_{k−1} exp(x_k), x_k := β i_k² Δt ≥ 0.

**Theorem 4 (pole-free exactness).** For all Δt > 0 and all real i_k: (1) R_k > 0 and finite for every k; (2) telescoping gives R_N = R_I exp(β J_disc), monotone in the discrete Joule integral; (3) the scheme is **exact** when i² is piecewise-constant on each step. The only error source is the interpolation of i²: with midpoint sampling the global quadrature error is O(Δt²) (verified numerically: the halving-step error ratio is 4.0105 ≈ 4). ∎

### 2.5 Rational scheme pathology

The legacy update R_k = R_{k−1}/(1 − x_k) is exactly backward Euler applied to dR/dt = βi²R.

**Theorem 5 (pathology).** (1) At x_k = 1 the update is singular; for x_k > 1, R_k < 0 — negative resistance, physically meaningless. (2) Positivity on all steps requires Δt < τ_R := cm/(α R_I i_max²). (3) The per-step log-increment −ln(1−x) = x + x²/2 + O(x³) accumulates into a systematic overestimate: ln(R_N/R_exact) → (β²Δt/2)∫i⁴dt > 0. (4) In the massless limit m→0 at fixed Δt and i, x_k → ∞ and R_k → 0⁻ (nonphysical) while the exact model gives R → +∞; with physical cooling hA(T − T_amb) the steady state is finite but τ_c = cm/(hA) ~ m^{1/3} → 0, so the adiabatic assumption fails before the rational scheme becomes usable. ∎

The bias formula was verified against the M2 measurement: predicted (β²Δt/2)∫i⁴dt = 0.025 versus measured ln(R_rat/R_exact) = 0.025168, relative error 0.67%.

### 2.6 Applicability boundaries

Three dimensionless numbers delimit the model and the schemes:

- **Adiabatic number** Ad := t_exp/τ_c ≲ 0.1 — cooling-neglect error ~ δ_R t/(2τ_c).
- **Numerical (step) number** N_R := β i_max² Δt ≲ 0.1 — per-step log-error of the exponential scheme ≈ x_k²/2 ≤ N_R²/2; for the rational scheme survival requires only N_R < 1, not accuracy.
- **Skin number** a/δ(f) ≲ 0.3, δ(f) = √(2/(ωμσ)) — beyond it, current redistribution invalidates the lumped R(t) model (copper, a = 0.5 mm ⇒ f ≲ 1.6 kHz; a = 0.1 mm ⇒ f ≲ 40 kHz).

Sensitivity: with ln(R/R_I) = βJ only the product β is identifiable from electrical data; α and cm separately are not.

## 3. Methods and experimental platform

### 3.1 Reference toroid (C1 geometry)

The frozen constants of `src/instance.py` define a toroidal reference sample (dissertation Ch. 2): w = 196 turns, R_I = 10 Ω, L_max = 1.148 H, ψ_r = 4.17 mWb, ψ_m = 7.94 mWb. The derived geometry (`results/derived_geometry.json`) fixes the physical realization: mean core radius R_mean = 50 mm, core cross-section S = 2.4903e-4 m², maximum differential permeability μ_r_diff_max = 3e4 with L_max reproduced **exactly** (relative error 0), peak flux density B_m = 0.1627 T, remanent flux density B_r = 0.0854 T, copper mass m = 0.08953 kg, thermal parameter β_toroid = αR_I/(cm) = 1.1402e-3 A⁻²s⁻¹, winding wire Ø0.408 mm (a_t = 204.3 µm — used in Section 4.5).

### 3.2 Magnetic model

The anhysteretic curve uses B(H) = B_sat tanh(μ₀ μ_r H / B_sat) with B_sat = 1.7 T and μ_r calibrated so that L_diff(0) = L_max exactly. The full weber-ampere characteristic includes remanence: λ_true(i) = λ_anh(i) + ψ_r tanh(i/i_char) with i_char = 8.216e-5 A, calibrated so that λ(i_max) = ψ_m. Full hysteresis (Jiles–Atherton [9], Preisach [10]) is deliberately deferred: the tanh remanence surrogate reproduces the frozen constants and keeps the ngspice companion model non-stiff; its impact is bounded in Section 5.

### 3.3 ngspice-39 flux-domain protocol

Circuit-level verification (milestone M3a) uses an inverted, flux-domain excitation: the drive current is the pure fundamental i(t) = i_peak sin(2π·50 t) at the exact inverse-curve operating point i_peak = i_from_λ_anh(ψ_m) = 6.9376 mA (the full inverse waveform differs from this sine only by a third harmonic of relative amplitude ~7.6e-4, below every budget here), 3 periods, 400 samples/period. This ngspice-39 build has documented quirks — dead independent V/B sources, all-zero transients for any nonzero DC content, pwl() extrapolation past the last breakpoint — so S1 drives with an **ideal current source** at the operating point and verifies the anhysteretic chain through its voltage response. Match budgets (0.5% current, 0.5% voltage, 0.05% flux) are met with measured deviations ~2.5e-3%, ~3.9e-2%, ~9.2e-3% at every drift point; the full quirk list is in `docs/experiment.md`.

### 3.4 NGSolve axisymmetric thermal FEM

The winding is modeled as a homogenized annular block in the fixed toroid window (copper volume fraction f₁s, f₁ = 0.1606) with window-averaged dissipation q(T) = f₁ s ρ_e(T) J_cu², J_cu = i/A_w(s), convective boundary k_eff ∂T/∂n = h(T − T_amb) on the outer faces and an adiabatic core interface. The 2D axisymmetric r-z problem is solved with NGSolve/Netgen 6.2.2608 (structured P2 mesh, implicit Euler Δt = 0.05 s); R_eff(t) comes from exact FEM power integrals, and vertex temperature snapshots use an r-weighted P1 projection (error ≤ 0.1 K on a 100 K linear ramp, below 1e-4 K on the actual near-isothermal fields).

### 3.5 Estimators and centering protocol

Three estimators are compared at every operating point: **naive** (R_est = R_I), **oracle** (R_est = R_true) and **blind/CPEJIC** (exponential integrator on measured i² with the a priori β). Flux estimates are midpoint integrals of u − i·R_est on a 0.25 µs grid, centered by subtracting the mean over the last full period (removes the DC integration constant, not shape error); characteristic points are read at the ascending zero crossing of i (ψ_r, normalized by ψ_r) and at the positive peak (ψ_m, normalized by ψ_m).

### 3.6 Series overview

Five series plus the a6 long-window run are executed: (a) drift sweep, naive/oracle/blind error versus injected drift 0.03–5% (ngspice-39 + Python estimators); a6 blind thermal self-consistency over 30 s on the second scale (Python, i_rms = 0.18923 A); (b) integrator pole grid over N_R ∈ {0.5, 0.9, 0.999, 1.0, 1.5} (Python); (c) miniaturization at fixed magnetic geometry for mass scale s ∈ {1, 0.3, 0.1, 0.03} (NGSolve FEM + integrators); (d) radial-gradient-versus-cooling decomposition at full mass (NGSolve FEM, h = 10 W/m²K, 120 s); (e) skin-effect frequency boundary of the lumped model (NGSolve FEM + Bessel reference, a = 0.5 mm wire).

## 4. Results

### 4.1 Series (a): drift sweep and long-window blind consistency

Table 1 reports the normalized point errors at the seven injected drifts. The naive ψ_r error grows linearly from −0.00172% at 0.03% drift to −0.26491% at 5%, matching the closed-form prediction δ_R·i_peak/(ωψ_r) with agreement ~1.0× at every point (budget 0.2–5×; the dissertation tables are not reproducible from the frozen constants alone, so the closed form is the order reference). The oracle sits at the zero-drift chain floor — 1.32e-4% for ψ_r, 2.00e-3% for ψ_m — at every point, satisfying the S2 budget |oracle| ≤ 0.01%.

| drift % | 0.03 | 0.05 | 0.1 | 0.3 | 1.0 | 3.0 | 5.0 |
|---|---|---|---|---|---|---|---|
| naive ψ_r % | −0.00172 | −0.00278 | −0.00543 | −0.01602 | −0.05309 | −0.15900 | −0.26491 |
| oracle ψ_r % | −0.000132 | −0.000132 | −0.000132 | −0.000132 | −0.000133 | −0.000136 | −0.000138 |

A degeneracy is documented honestly rather than worked around: under the pure-fundamental drive the centered R-mismatch integral vanishes at the peak by symmetry, so naive == oracle on ψ_m for every drift — a property of the protocol, not a defect (Section 5).

In the a6 long-window run (second scale, R2_I = 24.5 Ω, β = 0.009263 A⁻²s⁻¹) the drive current i_rms = 0.18923 A produces exactly 1% drift at t = 30 s; the blind exponential integrator tracks R_true to 2.7e-11 relative (budget 1e-4) and reduces the flux error of a 1 H test inductance by **97.37%** versus naive (budget ≥ 90%; naive flux error 2.092e-4 Wb, blind 5.503e-6 Wb).

![psi-i loops at 1% drift: naive vs oracle vs true](../results/figs/fig_psi_i_loop.png)
*Figure 1. Series (a), d100 point: ψ–i loops of the naive and oracle estimates against the analytic true curve.*

![naive psi_r error versus drift with oracle floor](../results/figs/fig_gamma_pr_vs_drift.png)
*Figure 2. Series (a): |naive ψ_r error| versus injected drift (7 points) with the oracle chain-floor line at 1.32e-4%.*

### 4.2 Series (b): integrator pole grid

With fixed current and x = βi²Δt swept over N_R ∈ {0.5, 0.9, 0.999, 1.0, 1.5} (Δt = 21.59/38.87/43.14/43.18/64.78 ms), the rational scheme returns None from step 1 at N_R ≥ 1 and diverges approaching the pole from below — its maximum log-bias reaches 38.6, 280.5 and 602.7 at N_R = 0.5, 0.9, 0.999 respectively. The exponential scheme stays finite and positive everywhere with log-bias ≤ 2.6e-14 (Theorem 4 in action).

| N_R | 0.5 | 0.9 | 0.999 | 1.0 | 1.5 |
|---|---|---|---|---|---|
| rational first None step | — | — | — | 1 | 1 |
| rational max log-bias | 38.6 | 280.5 | 602.7 | None | None |
| exp max log-bias | 5.8e-15 | 2.1e-14 | 2.6e-14 | 1.1e-14 | 1.4e-14 |

![rational log bias versus N_R with pole at N_R = 1](../results/figs/fig_NR_pole.png)
*Figure 3. Series (b): rational log-bias versus N_R (diverging below the pole at N_R = 1) and the exponential bias, flat at ~1e-14.*

### 4.3 Series (c): miniaturization at fixed magnetic geometry

The core and field geometry stay fixed; only the winding copper is scaled by a mass factor s ∈ {1, 0.3, 0.1, 0.03} (R_I(s) = 10/s, β(s) = β_toroid/s²). With iso-drift excitation I0(s) = √(ln 1.05/(β(s)·60)) for 60 s, the FEM-versus-lumped deviation dev(s) = max_t |R_eff − R_lump|/R_lump grows monotonically from 2.068% at s = 1 to **4.643%** at s = 0.03, approaching the hard cap 4.762% = 1 − 1/1.05: since T ≥ T_amb everywhere implies R_eff ≥ R_I(s), a literal deviation above 5% is mathematically unreachable, and the documented sub-threshold replacement is "within 5% of the cap". The adiabatic number grows Ad = 1.26 → 42.07 because τ_c ∝ s at the fixed window (47.54 → 1.43 s), while the exponential integrator stays exact in iso-drift to 6.2e-12 relative at every scale. In the fixed-current scenario (I0 = I0(1) for all s, Δt = 2 s) the step number reaches x = 1.807 at s = 0.03 and the rational scheme poles at step 1 — a numerical failure that coincides with, but is distinct from, the thermal-model failure (Ad ≫ 1).

| s | m [kg] | R_I [Ω] | τ_c [s] | Ad | dev % | x_fixed | rational pole |
|---|---|---|---|---|---|---|---|
| 1.0 | 0.08953 | 10.0 | 47.54 | 1.26 | 2.068 | 1.63e-3 | no |
| 0.3 | 0.02686 | 33.33 | 14.26 | 4.21 | 3.654 | 1.81e-2 | no |
| 0.1 | 0.00895 | 100.0 | 4.75 | 12.62 | 4.384 | 1.63e-1 | no |
| 0.03 | 0.00269 | 333.33 | 1.43 | 42.07 | 4.643 | 1.807 | step 1 |

![deviation and adiabatic number versus mass scale](../results/figs/fig_mini_scaling.png)
*Figure 4. Series (c): lumped-vs-FEM deviation (%) and adiabatic number Ad versus the copper mass scale s (twin axes).*

### 4.4 Series (d): radial gradient versus cooling at full mass

At full mass with natural convection h = 10 W/m²K over 120 s, the documented correction of the plan's 5 A (thermal runaway) is I0 = 1.15435 A — an exact 20% adiabatic drift target at t_end. Then τ_c = 237.68 s, Ad = 0.505, Bi = 6.23e-4: cooling matters but does not quench the drift. The lumped adiabatic model deviates from FEM by up to **3.680%** (inside the [1%, 20%] band; R_FEM(120 s) = 11.5584 Ω against 12.0 Ω adiabatic), and the decomposition is decisive: **99.996% of that deviation is due to neglected cooling, only 0.0006% to the radial temperature gradient** (ΔT_radial = 0.0252 K; mesh convergence 1.46e-12). The analytic lumped-with-cooling ODE reproduces R_FEM to ~5e-6 relative: at this Biot number the lumped CPEJIC error is a cooling error, not a gradient error. One frozen 50 Hz cycle at the terminal thermal state gives ψ_r errors −0.825% (naive), +0.234% (CPEJIC), −1.7e-14% (oracle), i.e. γ_pr = |E_CPEJIC|/|E_naive| = **0.283**: CPEJIC overestimates R (neglecting cooling, its 12 Ω sits closer to the true 11.558 Ω than R_I = 10 Ω), so its flux error is ~72% smaller than the naive one.

![R(t): FEM vs lumped adiabatic vs lumped with cooling](../results/figs/fig_R_t_schemes.png)
*Figure 5. Series (d): R(t) over 0–120 s — FEM, lumped adiabatic (CPEJIC), and lumped with cooling.*

### 4.5 Series (e): skin effect and frequency validity boundary

For the canonical straight copper wire a = 0.5 mm (σ = 5.814e7 S/m, I0 = 1 A), the harmonic FEM on the flat operator (1/μ₀)(A″ + A′/r) + jωσA = 0 matches the Bessel reference R_ac/R_dc = Re[(z/2)J₀(z)/J₁(z)], z = ka, to relative difference ≤ **5.2e-11** at f ∈ {50, 400, 1600, 6400} Hz (skin numbers x_a = a/δ = 0.0536, 0.1515, 0.3030, 0.6060; mesh convergence 6.5e-13 at 6400 Hz). The low-frequency limit R_ac/R_dc = 1 + x_a⁴/48 is verified at 50 Hz (absolute difference 2.0e-14). The validity boundary x_a ≤ 0.3 lies between 400 and 1600 Hz: **f_0.3 = 1568.5 Hz** for the canonical wire, and by 1/a² scaling f_boundary = 9397 Hz for the toroid wire (a_t = 204.3 µm; ratio 5.991 exact). At 6400 Hz the AC/DC excess is R_ac/R_dc − 1 = 0.28%.

| f [Hz] | δ [mm] | x_a | R_ac/R_dc (FEM) | rel diff vs Bessel | within x_a ≤ 0.3 |
|---|---|---|---|---|---|
| 50 | 9.335 | 0.0536 | 1.00000017 | 3.3e-15 | yes |
| 400 | 3.300 | 0.1515 | 1.00001098 | 3.8e-15 | yes |
| 1600 | 1.650 | 0.3030 | 1.00017558 | 2.1e-13 | no |
| 6400 | 0.825 | 0.6060 | 1.00280341 | 5.2e-11 | no |

![R_ac/R_dc - 1 versus frequency with FEM markers, Bessel line and boundary](../results/figs/fig_skin_ratio.png)
*Figure 6. Series (e): R_ac/R_dc − 1 versus f (log-log) — FEM markers, Bessel reference, and the x_a = 0.3 boundary at 1568.5 Hz.*

## 5. Discussion

**Taxonomy.** CPEJIC is a *causal-parametric* compensator: ψ̂(t) uses only data up to t, and the method requires the a priori thermal parameter β = αR_I/(cm) from nameplate data. It contrasts with *retrospective-regularized* schemes (RRLC, Paper 2, in preparation), which close the flux loop over the whole interval and solve a global regularized problem a posteriori, and with the self-calibrating hybrid (SCETO, Paper 3). The legacy label "resource method" is rejected because it describes data provenance rather than mathematical structure and falsely implies computational heaviness: the CPEJIC update is O(1) per sample — one exponential and a few multiplications.

**Boundary map.** The three dimensionless numbers form a practical applicability map: Ad ≲ 0.1 keeps the adiabatic model valid (Section 4.4 shows what happens at Ad = 0.505 — neglected cooling dominates, and the analytic cooling ODE restores accuracy); N_R ≲ 0.1 keeps the exponential quadrature accurate (the rational scheme merely needs N_R < 1 to survive, which is not an accuracy guarantee — Section 4.2); a/δ ≲ 0.3 keeps the lumped-wire physics valid (Section 4.5). The design checklist: check Ad from τ_c = cm/(hA), N_R from the sampling step, a/δ from the excitation spectrum.

**Limitations.** (i) The ψ_m symmetry degeneracy of Section 4.1 is a protocol property: with pure-fundamental drive the centered mismatch integral vanishes at the peak; multi-harmonic drives would lift it. (ii) Remanence is a tanh surrogate, not full hysteresis (Jiles–Atherton [9], Preisach [10]); ψ_r is read at the zero crossing, where remanence enters through i_char only. (iii) The winding is homogenized into an annular block; turn-level skin and proximity effects are outside the model. (iv) The skin-effect study idealizes the wire as straight (toroid curvature a/R_w ≈ 0.008, negligible). (v) Under thread-pinning (OMP_NUM_THREADS = OPENBLAS_NUM_THREADS = 1) the numpy side is bitwise reproducible, while NGSolve sparse-solve scalars fluctuate in trailing digits between runs (~1e-9…1e-7 relative; near-zero differences wobble more relatively) — solver noise far below every pass threshold and below the 1e-6 cross-validation tolerance. (vi) The ngspice-39 build quirks force the flux-domain current-drive protocol of Section 3.3.

**Bridge to online self-calibration.** Two extensions point toward SCETO: extremum probes — at di/dt = 0 the terminal equation gives u/i = R directly, providing sparse in-situ resistance anchors; and χ²-based cooling detection — comparing the adiabatic prediction against measured R over a sliding window detects when Ad approaches its boundary and switches the update to the lumped-with-cooling ODE of Section 4.4, whose analytic solution fixes the dominant error term.

## 6. Conclusion

1. Under δ_R = R − R_I ≥ 0 the legacy formula is self-consistent only with an inverted drift definition; exact forms A/B separate measurement errors from the drift contribution +i_m δ_R (Theorem 1).
2. The dropped cross term dominates after t_x = 2I/(ωb) — 63.66 periods at a 0.5% offset, t_x = 1.2732 s measured (Theorem 2).
3. The thermal ODE has the closed form R_I exp(βJ) without finite-time blowup (Theorem 3); its exponential discretization is positive for every step size and exact for piecewise-constant i² (Theorem 4), while the legacy rational iteration poles at x = 1, gives negative resistance above it, carries log-bias (β²Δt/2)∫i⁴dt (measured 0.025168 vs predicted 0.025, 0.67%) and is nonphysical as m → 0 (Theorem 5).
4. On the ngspice-39 flux-domain chain the naive ψ_r error spans −0.00172%…−0.26491% over 0.03–5% drift (closed-form agreement ~1.0×), the oracle sits at the 1.32e-4% chain floor, and the blind integrator cuts the flux error by 97.37% in 30 s while tracking R to 2.7e-11 relative.
5. Miniaturization (Ad 1.26 → 42.07) drives the lumped-vs-FEM deviation from 2.068% to 4.643% against the 4.762% cap and poles the rational scheme at s = 0.03 fixed current (x = 1.807); the exponential integrator stays exact to 6.2e-12.
6. At full mass with natural convection the lumped CPEJIC error (3.680%) is 99.996% cooling and 0.0006% radial gradient; γ_pr = 0.283 on a frozen 50 Hz cycle.
7. The skin-effect boundary of the lumped model is f_0.3 = 1568.5 Hz (canonical wire) / 9397 Hz (toroid wire), FEM versus Bessel agreement ≤ 5.2e-11.

**Data availability.** All data are in this repository (MIT license): `results/manifest.json` is the single source of truth, regenerable by `bash reproduce.sh`; strict-JSON sidecars (`results/m3c_validation.json`, `results/series_e.json`, `results/m4_paper_repo.json`) carry the detail; trajectories in `results/*.npz`; figures in `results/figs/`.

**Author contributions (CRediT).** Konstantin Shirokov: conceptualization, methodology, software, validation, formal analysis, investigation, writing — original draft, writing — review & editing. Danil Shaykhutdinov: conceptualization, methodology, software, validation, formal analysis, investigation, writing — original draft, writing — review & editing. Both authors read and approved the final manuscript.

## References

[1] N. König, M. Nienhaus, E. Grasso, "Analysis of Current Ripples in Electromagnetic Actuators with Application to Inductance Estimation Techniques for Sensorless Monitoring", *Actuators*, vol. 9, no. 1, art. 17, 2020. DOI: 10.3390/act9010017.

[2] Y. Liang, H. Chen, "Circuit-based flux linkage measurement method with the automated resistance correction for SRM sensorless position control", *IET Electric Power Applications*, vol. 12, no. 9, pp. 1396–1406, 2018. DOI: 10.1049/iet-epa.2018.5083.

[3] A. Zeghlache, A. Djerioui, H. Mekki, S. Zeghlache, M. F. Benkhoris, "Robust Sensorless PMSM Control with Improved Back-EMF Observer and Adaptive Parameter Estimation", *Electronics*, vol. 14, no. 7, art. 1238, 2025. DOI: 10.3390/electronics14071238.

[4] N. König, Y. Carbon, M. Nienhaus, E. Grasso, "A Self-Sensing Method for Electromagnetic Actuators with Hysteresis Compensation", *Energies*, vol. 14, no. 20, art. 6706, 2021. DOI: 10.3390/en14206706.

[5] M. Baranski, W. Szelag, W. Lyskawinski, "Modelling and experimental verification of temperature effects on back electromotive force waveforms in a line start permanent magnet synchronous motor", *COMPEL*, vol. 41, no. 5, pp. 1491–1504, 2022. DOI: 10.1108/COMPEL-07-2021-0228.

[6] X. Tang, X. Sun, M. Yao, "An Overview of Position Sensorless Techniques for Switched Reluctance Machine Systems", *Applied Sciences*, vol. 12, no. 7, art. 3616, 2022. DOI: 10.3390/app12073616.

[7] O. Wallscheid, "Thermal Monitoring of Electric Motors: State-of-the-Art Review and Future Challenges", *IEEE Open Journal of Industry Applications*, vol. 2, pp. 204–223, 2021. DOI: 10.1109/OJIA.2021.3091870.

[8] J. Holtz, "Sensorless control of induction motor drives", *Proceedings of the IEEE*, vol. 90, no. 8, pp. 1359–1394, 2002. DOI: 10.1109/JPROC.2002.800726.

[9] D. C. Jiles, D. L. Atherton, "Theory of ferromagnetic hysteresis", *Journal of Magnetism and Magnetic Materials*, vol. 61, no. 1-2, pp. 48–60, 1986. DOI: 10.1016/0304-8853(86)90066-1.

[10] F. Preisach, "Über die magnetische Nachwirkung", *Zeitschrift für Physik*, vol. 94, no. 5-6, pp. 277–302, 1935. DOI: 10.1007/BF01349418.

[11] A. M. Lankin, N. I. Gorbatenko, "Dynamic Magnetization Characteristics of Proportional Electromagnets", *Russian Engineering Research*, vol. 38, no. 9, pp. 731–732, 2018. DOI: 10.3103/S1068798X18090198.

[12] A. A. Sakhavova, K. M. Shirokov, S. G. Yanvarev, "Применение метода косвенного определения вебер-амперных характеристик в автоматизированной системе бессенсорной диагностики электромагнитных механизмов", *Современные проблемы науки и образования*, no. 5, 2013 (in Russian). https://www.science-education.ru/111-10234

[13] A. M. Lankin, M. V. Lankin, "Метод измерения вебер-амперной характеристики электротехнических устройств", *Современные проблемы науки и образования*, no. 1, 2014 (in Russian). https://www.science-education.ru/115-12186

*Software (cited in-text with URLs, not part of the main bibliography): ngspice-39 (https://ngspice.sourceforge.io), PySpice 1.5 (https://pyspice.readthedocs.io), NGSolve/Netgen 6.2.2608 (https://www.ngsolve.org), numpy/scipy/matplotlib (https://numpy.org, https://scipy.org, https://matplotlib.org).*
