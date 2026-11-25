# Theory — CPEJIC: Exact Error Equation and Thermal-Resistance Integrators (sub-step 1.1.2)

English formalization for the IMRAD paper; Russian theorem names are given in
parentheses where useful. Sign convention per `docs/naming.md` Section 4
(MANDATORY): $\delta_R(t) = R(t) - R_I \ge 0$ during heating. All symbols are
defined at first use. Frozen physical constants: `src/instance.py`.

## Notation

| Symbol | Meaning | Units |
|---|---|---|
| $u, i$ | terminal voltage, winding current | V, A |
| $\psi$ | true flux linkage (weber-ampere characteristic) | Wb |
| $R_I$ | initial (cold) resistance | Ohm |
| $\delta_R(t)$ | resistance drift, $R(t) - R_I \ge 0$ (heating) | Ohm |
| $u_m, i_m$ | measured voltage / current | V, A |
| $\varepsilon_u, \varepsilon_i$ | measurement errors, $u = u_m - \varepsilon_u$, $i = i_m - \varepsilon_i$ | V, A |
| $\hat\psi, E$ | naive flux-linkage estimate; error $E := \hat\psi - \psi$ | Wb |
| $\alpha$ | temperature coefficient of copper resistivity | 1/K |
| $c, m$ | specific heat / mass of the copper winding | J/(kg K), kg |
| $\beta$ | thermal parameter, $\beta = \alpha R_I/(cm)$ | 1/(A$^2$ s) |
| $J(t)$ | Joule integral, $J(t) = \int_0^t i^2\,d\tau$ | A$^2$ s |
| $\kappa$ | drift slope in the AC analysis, $\delta_R = \kappa t$ | Ohm/s |
| $b$ | constant current-sensor offset ($\varepsilon_i = b$) | A |
| $\Delta t$ | uniform discretization step | s |

---

## Section 1 — Exact error equation (Точное уравнение ошибки)

**Model.** Terminal equation of the winding with temperature-dependent
resistance:

$$u(t) = i(t)\,R(t) + \frac{d\psi}{dt}, \qquad R(t) = R_I + \delta_R(t), \qquad \delta_R(t) \ge 0 \ \text{(heating)}.$$

Measurements carry additive errors: $u_m = u + \varepsilon_u$,
$i_m = i + \varepsilon_i$. The naive (retrospective-free) estimate assumes the
cold resistance is constant:

$$\hat\psi(t) = \psi(0) + \int_0^t \big(u_m(\tau) - i_m(\tau)\,R_I\big)\,d\tau .$$

**Derivation.** True dynamics: $\dot\psi = u - iR$. For $E := \hat\psi - \psi$:

$$\frac{dE}{dt} = u_m - i_m R_I - u + iR = \varepsilon_u - (i + \varepsilon_i)R_I + i(R_I + \delta_R) = \varepsilon_u - \varepsilon_i R_I + i\,\delta_R .$$

Integrating gives the **exact form A**:

$$E(t) = \int_0^t \big[\varepsilon_u - \varepsilon_i\,R_I + i(\tau)\,\delta_R(\tau)\big]\,d\tau . \tag{1}$$

Substituting $i = i_m - \varepsilon_i$ and using $R = R_I + \delta_R$:

$$\varepsilon_u - \varepsilon_i R_I + (i_m - \varepsilon_i)(R_I + \delta_R) = \varepsilon_u - \varepsilon_i\,R + i_m\,\delta_R,$$

which yields the **exact recommended form B**:

$$E(t) = \int_0^t \big[\varepsilon_u - \varepsilon_i\,R(\tau) + i_m(\tau)\,\delta_R(\tau)\big]\,d\tau . \tag{2}$$

Form B is the one used by CPEJIC: every term on the right involves only
measured quantities ($u_m, i_m$) and the model resistance $R(t)$ — no hidden
true current.

**Legacy split.** Rewriting (1) with $i = i_m - \varepsilon_i$ differently,

$$E(t) = \underbrace{\int_0^t \big[\varepsilon_u - \varepsilon_i R_I + i_m\,\delta_R\big]\,d\tau}_{\text{kept by the legacy formula}} \;-\; \underbrace{\int_0^t \varepsilon_i(\tau)\,\delta_R(\tau)\,d\tau}_{\text{cross term, dropped in the legacy formula}} . \tag{3}$$

**Theorem (sign convention / Теорема о знаках).** The legacy dissertation
formula is self-consistent **only** with the inverted convention
$\Delta_R = R_I - R(t) \le 0$. Under the mandatory convention
$\delta_R = R_I^{-1}\text{-free } R - R_I \ge 0$ the drift contribution enters
with $+i_m\,\delta_R$; mixing conventions flips the sign of that term. $\blacksquare$

---

## Section 2 — Cross-term dominance theorem (AC + sensor offset)
(Теорема о доминировании перекрёстного члена)

Assume a sinusoidal current, linear drift, and a constant sensor offset:

$$i(t) = I\sin(\omega t), \qquad \delta_R(t) = \kappa\,t \ (\kappa > 0), \qquad \varepsilon_i = b .$$

**Main drift term.** From the $i_m\,\delta_R$ part of (2), with $i_m \approx i$:

$$M(t) = \int_0^t i(\tau)\,\kappa\tau\,d\tau = \kappa I\left[\frac{\sin(\omega t)}{\omega^2} - \frac{t\cos(\omega t)}{\omega}\right],$$

whose envelope is dominated by the secular term: $|M(t)| \lesssim \kappa I\, t/\omega$.

**Dropped cross term.** From (3):

$$C(t) = \int_0^t b\,\kappa\tau\,d\tau = \frac{b\kappa}{2}\,t^2 ,$$

which grows **quadratically** and non-oscillatorily.

**Crossover.** Equating envelopes, $\tfrac{b\kappa}{2}t^2 = \tfrac{\kappa I}{\omega}t$:

$$t_x = \frac{2I}{\omega\, b} = \frac{2}{\omega\,\varepsilon_{rel}}, \qquad \varepsilon_{rel} := \frac{b}{I},$$

and in periods $T = 2\pi/\omega$,

$$\frac{t_x}{T} = \frac{1}{\pi\,\varepsilon_{rel}} \approx 64 \ \text{periods at } \varepsilon_{rel} = 0.5\% .$$

**Conclusion.** Dropping the cross term is inadmissible for precision metrology
on AC with sensor offsets: after $\sim 1/(\pi\varepsilon_{rel})$ periods the
dropped term exceeds the main drift estimate itself. The exact folding
$-\varepsilon_i\,R(t)$ of form B is free — it uses only already-measured
quantities. $\blacksquare$

---

## Section 3 — Thermal model and exact solution (Тепловая модель и замкнутое решение)

**Model.** Adiabatic lumped thermal model (cooling neglected):

$$c\,m\,\frac{dT}{dt} = i^2\,R(T), \qquad R(T) = R_I\big(1 + \alpha\,(T - T_I)\big) .$$

Since $dR/dT = \alpha R_I$,

$$\frac{dR}{dt} = \alpha R_I\,\frac{dT}{dt} = \frac{\alpha R_I}{c\,m}\,i^2 R = \beta\,i^2 R, \qquad \beta := \frac{\alpha R_I}{c\,m} . \tag{4}$$

**Theorem (closed form / Теорема о замкнутом виде).** For any
locally-integrable $i^2$ and finite $t$:

$$R(t) = R_I\,\exp\big(\beta\,J(t)\big), \qquad J(t) := \int_0^t i^2\,d\tau ,$$

$R(t) > 0$ and $R(t) < \infty$ for all finite $t$: **no finite-time blowup**
in the adiabatic model.

*Proof.* Let $S(t) := \ln(R(t)/R_I)$. Since $R(0) = R_I > 0$ and (4) is linear
in $R$, $R$ stays positive and $\dot S = \dot R/R = \beta i^2$. Integrating,
$S = \beta J$. The exponential maps $\mathbb{R}$ onto $(0,\infty)$ and is
finite for all finite arguments. $\blacksquare$

---

## Section 4 — Exponential integrator; pole-free theorem
(Экспоненциальный интегратор; Теорема об отсутствии полюсов)

On a uniform grid $t_k = k\,\Delta t$ the CPEJIC update is

$$R_k = R_{k-1}\,\exp(x_k), \qquad x_k := \beta\,i_k^2\,\Delta t \ge 0 . \tag{5}$$

**Theorem (pole-free exactness / Теорема об отсутствии полюсов).** For all
$\Delta t > 0$ and all real $i_k$:

1. $R_k > 0$ and finite for every $k$;
2. $R_N = R_I\,\exp\!\big(\beta \sum_{k=1}^{N} i_k^2\,\Delta t\big) = R_I\,e^{\beta J_{disc}}$ — monotone nondecreasing in the discrete Joule integral $J_{disc}$;
3. the scheme is **exact** when $i^2$ is piecewise-constant on each step (then $J_{disc} = J(t_N)$).

*Proof.* $\exp:\mathbb{R}\to\mathbb{R}_+$ never vanishes or blows up, giving (1).
Telescoping the product in (5) gives (2); monotonicity follows since
$e^{\beta J_{disc}}$ is increasing. Over a step with constant $i^2$, the ODE
solution is exactly multiplication by $e^{x_k}$, giving (3). $\blacksquare$

**Quadrature error.** The only error source is the interpolation of $i^2$.
With midpoint sampling $i_k = i(t_k + \Delta t/2)$ the local error is
$O(\Delta t^3)$ and the global error $O(\Delta t^2)$ for smooth $i$ (verified
numerically in `scripts/verify_theory.py`, check 5).

---

## Section 5 — Rational scheme pathology theorem
(Теорема о патологии рациональной схемы)

The legacy update is

$$R_k = \frac{R_{k-1}}{1 - x_k}, \qquad x_k := \beta\,i_k^2\,\Delta t . \tag{6}$$

It is exactly **backward Euler** applied to (4):
$R_k = R_{k-1} + \Delta t\,\beta i_k^2 R_k \iff R_k(1 - x_k) = R_{k-1}$.

**Theorem (pathology / Теорема о патологии).**

1. **Pole and sign flip.** At $x_k = 1$ the update is singular; for $x_k > 1$,
   $R_k < 0$ — negative resistance, physically meaningless.
2. **Positivity condition.** Positivity on all steps requires
   $\Delta t < \tau_R := \dfrac{1}{\beta\,i_{max}^2} = \dfrac{c\,m}{\alpha R_I\, i_{max}^2}$.
3. **Systematic overestimate.** Per-step log-increment:
   $-\ln(1 - x) = x + x^2/2 + O(x^3)$ versus the exact increment $x$. The
   accumulated log-bias is

   $$\ln\frac{R_N}{R_{exact}} = \sum_{k=1}^{N}\big[-\ln(1-x_k) - x_k\big] \approx \frac{\Delta t}{2}\sum_{k=1}^{N}(\beta i_k^2)^2 \;\longrightarrow\; \frac{\beta^2\,\Delta t}{2}\int_0^{T} i^4\,dt \;>\; 0,$$

   so the rational scheme always **overestimates** $R$, with bias growing in
   $\Delta t$ and current amplitude (verified numerically, check 3).
4. **Massless limit.** At fixed $\Delta t$ and $i$, $m \to 0$: since
   $\beta \propto 1/(cm)$, $x_k \to \infty$ and $R_k \to 0^{-}$ (nonphysical),
   while the exact model gives $R \to +\infty$. In real physics with cooling
   $hA(T - T_{amb})$ the steady state is finite,
   $i^2 R_{ss} = hA\,(T_{ss} - T_{amb})$; but the cooling time
   $\tau_c = cm/(hA) \sim m^{1/3} \to 0$ (fixed geometry: $A \sim m^{2/3}$), so
   the adiabatic assumption fails **before** the rational scheme becomes usable. $\blacksquare$

---

## Section 6 — Applicability boundaries (Границы применимости)

Dimensionless numbers delimiting the model and the schemes:

- **Adiabatic number** $Ad := t_{exp}/\tau_c \lesssim 0.1$ — cooling-neglect
  error $\sim \delta_R\,t/(2\,\tau_c)$ (relative drift error).
- **Numerical (step) number** $N_R := \beta\,i_{max}^2\,\Delta t \lesssim 0.1$ —
  per-step log-error of the exponential scheme $\approx x_k^2/2 \le N_R^2/2$;
  for the rational scheme survival requires only $N_R < 1$ (not accuracy).
- **Skin number** $a/\delta(f) \lesssim 0.3$, where
  $\delta(f) = \sqrt{2/(\omega\mu\sigma)}$ is the skin depth and $a$ the wire
  radius: copper, $a = 0.5$ mm $\Rightarrow f \lesssim 1.6$ kHz;
  $a = 0.1$ mm $\Rightarrow f \lesssim 40$ kHz (beyond that, current
  redistribution invalidates the lumped $R(t)$ model).

**Sensitivity.** With $\ln(R/R_I) = \beta J$,

$$\delta(\ln R) = \ln(R/R_I)\,\frac{\delta\beta}{\beta}, \qquad
\frac{\delta\beta}{\beta} = \frac{\delta\alpha}{\alpha} + \frac{\delta R_I}{R_I} - \frac{\delta(cm)}{cm};$$

only the **product** $\beta$ is identifiable from electrical data ($\alpha$ and
$cm$ separately are not).

---

## Section 7 — Discretization of the flux integral (Дискретизация потока)

- **Trapezoid / Euler–Maclaurin.** For periodic smooth integrands over an
  integer number of periods all boundary terms $f^{(m)}(T) - f^{(m)}(0)$
  vanish; in particular the one-step trapezoid boundary correction cancels
  exactly, and the error decays spectrally.
- **DFT orthogonality.** Uniform sampling below Nyquist of the **product**
  $i\,\hat R$ (bandwidth $B_i + B_R$) makes periodic sums exact: for integer
  harmonics $n \neq 0$, $\sum_{k=0}^{N-1} e^{i2\pi nk/N} = 0$. Consequence: a
  midpoint/trapezoid grid that **closes** an integer number of periods is
  spectrally exact for band-limited periodic integrands — the $O(\Delta t^2)$
  rate is observable only when the grid does not close (exploited in
  `scripts/verify_theory.py`, check 5).
- **Loop-closure sync error.** For retrospective loop closure over $[0,T]$,
  the mismatch at the closing point is of order
  $|u(T) - i(T)\,R|\,\Delta t$ (one-step truncation).

---

## Summary of theorems

| # | Theorem | RU name | Core statement |
|---|---|---|---|
| 1 | Sign convention | Теорема о знаках | legacy formula self-consistent only with $\Delta_R = R_I - R(t)$ |
| 2 | Cross-term dominance | Теорема о доминировании перекрёстного члена | dropped term $\sim t^2$ exceeds main drift after $t_x = 2I/(\omega b)$ |
| 3 | Closed form | Теорема о замкнутом виде | $R(t) = R_I e^{\beta J(t)}$, positive, finite, no blowup |
| 4 | Pole-free exactness | Теорема об отсутствии полюсов | exp update: $R_k > 0$ for all $\Delta t$, exact for piecewise-constant $i^2$ |
| 5 | Rational pathology | Теорема о патологии рациональной схемы | pole at $x=1$, negative $R$, systematic overestimate, $m\to0$ nonphysical |
