# M3a experiment protocol (sub-step 1.1.3, Paper 1 CPEJIC)

Baseline validation of the flux-reconstruction chain against the dissertation
reference sample (frozen constants in `src/instance.py`), executed with
ngspice-39 (`/usr/bin/ngspice`) for circuit-level verification and pure-Python
estimators for the method-side metrics. All results are recorded in
`results/manifest.json` (key `M3a`) and `REPORT.md`; trajectories in
`results/trajectories_m3a.npz`.

## 1. S1 flux-domain excitation (mandatory strategy)

The old current-domain excitation made the ngspice `L(i)` companion model
stiff. S1 inverts the excitation to the flux domain:

- Operating point from the EXACT analytic inverse of the anhysteretic curve
  (`bh_curve.i_from_lambda_anh`): `i_peak = i_from_lambda_anh(PSI_M_WB)`
  (= 6.9376e-3 A for the frozen geometry).
- Drive current: pure fundamental `i(t) = i_peak*sin(2*pi*50*t)`, 3 periods
  (0.06 s), 400 samples/period (dt = 50 us). The full inverse-curve waveform
  differs from this sine only by a third harmonic of relative amplitude
  x0^2/12 ~ 7.6e-4, far below every metrology budget here; it is consistently
  neglected.
- Ground-truth chain (exact, analytic in Python):
  `u_true(t) = [d(lambda_anh)/di + (PSI_R/i_char)*sech^2(i/i_char)]*di/dt + i*R_true`
  with both derivatives evaluated at the drive current. Ngspice does NOT
  simulate the remanence term; it verifies the anhysteretic circuit model:
  `I_exc` drives series `R_true` + the doubled-knot `pwl-L(i(Vm))` inductor
  built from `lambda_anh` only (the stiff remanence knee is absent by
  construction).

### S1 drive adaptation (this ngspice-39 build)

Independent voltage sources are **non-functional** in this build (verified by
probe circuits: `V` elements with DC/SIN/PWL specs produce zero response even
in `.op`; `B`-sources with `V=` and `I=` forms are dead as well). The S1
voltage drive `u_anh(t) = d(lambda_anh)/dt + i*R_true` is therefore replaced
by an IDEAL CURRENT SOURCE at the S1 operating point; ngspice then verifies
the anhysteretic chain through its VOLTAGE response:

- `spice_current_match`: max |i_ngspice - i(t)| / i_peak <= 0.5%
- `spice_voltage_match`: max |v(n1) - (d(lambda_anh)/dt + i*R_true)| / max|.| <= 0.5%
- `spice_flux_match`: max |int(v(n1) - i_ngspice*R_true)dt - lambda_anh(i(t))|
  / PSI_M_WB <= 0.05% (last-period centered)

Measured: current dev ~2.5e-3 % (solver precision), voltage dev ~3.9e-2 %
(pwl-L with 201 knots), flux dev ~9.2e-3 %. All flags pass at every drift
point and at the zero-drift chain-floor run.

## 2. ngspice-39 build quirks (all verified by probe circuits)

1. Independent voltage sources produce zero response (any spec, `.op` and
   `.tran`). B-sources (`V=`, `I=`) likewise dead.
2. ANY source with nonzero DC content yields an all-zero transient: `DC`
   specs, flat PWL tables, `SIN` with offset. Only zero-DC excitations (pure
   `SIN(0 A F)`, sine-shaped PWL) produce data.
3. `save` must include at least one branch current (e.g. `i(vm)`); saving
   node voltages alone writes zero-filled data.
4. Unit suffixes on element values (`1k`, `5m`, integer+`H`) corrupt the
   value; all generated netlists emit plain decimals (`%.17g`).
5. `pwl()` EXTRAPOLATES linearly past the last breakpoint (it does not hold);
   an explicit hold point is added wherever a flat tail is needed.
6. `.tran tstep tstop sdt` (3-arg form; no `tstart` argument accepted).
7. Exit code 1 even on success; raw files are written to ngspice's CWD
   (`run_ngspice` passes `cwd=`); pwl() arguments comma-separated with
   strictly ascending abscissas; precision floor ~1e-9 relative
   (`EPS_FRAC = 1e-8`).

Working pattern used everywhere: zero-DC `I` source + `Vm` ammeter + `R` +
`L={pwl(i(Vm), ...)}` + `save v(...) i(vm)`.

## Future sub-milestones
Future sub-milestones will use top-level keys "M3b"/"M3c" in the manifest.

## 3. Series (a): drift sweep protocol

For each `delta_R_pct` in `instance.LEGACY_DRIFT_SWEEP_PCT`
([0.03, 0.05, 0.1, 0.3, 1, 3, 5]): `R_true = R_I*(1+delta/100)` (constant
injection). Estimators see ONLY `u_true` and `i_meas` (ngspice readout
resampled to the fine grid):

- naive: `R_est = R_I`; oracle: `R_est = R_true`; blind: `exp_integrator`
  with `beta_toroid` on measured i^2 (for a 0.06 s window the modeled thermal
  drift is ~1e-9 relative, so blind ~= naive here by construction).
- psi_hat = midpoint integral of `(u_true - i_meas*R_est)` on DT_FINE = 0.25 us
  (remanence-pulse width ~40 us at i_peak; quadrature residual ~1e-8 Wb).
- Centering: subtract the mean over the last full period (removes the DC
  integration constant, not the shape error).
- Characteristic points (last period, on the analytic current): psi_r at the
  ascending zero crossing of i (normalized by PSI_R_WB); psi_m at the positive
  peak (normalized by PSI_M_WB).

### S2 budget (relaxed, honest) — rule recorded verbatim in the manifest

`chain_floor_pct` = max over metrics of |oracle| at delta = 0 (measured:
psi_r = 1.32e-4 %, psi_m = 2.00e-3 %). Since chain_floor <= 0.01%, the
standard rule applies (flag `a4_prime`, `a4_with_floor = false`):

- per point and metric: |oracle| <= 0.01%;
- whenever naive responds on a metric (|naive| > 2*chain_floor_metric):
  |oracle| <= 0.1*|naive|;
- per responding metric: |oracle| <= 0.25*min(naive over the sweep).

The relative checks are vacuous on psi_m: with a pure-fundamental drive the
centered R-mismatch integral `M_c(t) = -dR*I_peak/omega*cos(w t)` vanishes at
the peak by symmetry, so naive == oracle == floor there for every drift. This
is a property of the protocol, not a defect; it is documented rather than
worked around. If the chain floor had exceeded 0.01%, the fallback rule would
be `a4_with_floor`: |oracle| <= max(0.01%, 1.2*chain_floor) for all points.

Order check (factor-5, per task): measured naive_psi_r(delta) vs the
closed-form prediction `dR*i_peak/(omega*PSI_R_WB)` for this synthetic chain
(agreement ~1.0x at every point; budget 0.2..5x). The dissertation tables
2.1/2.3 reference values are not reproducible from the frozen constants alone,
so the closed-form prediction is used as the order reference.

## 4. a6: long-window blind consistency (second scale, pure python)

`beta2 = BETA_PER_A2_S`, `R0 = R2_I_OHM = 24.5 Ohm`,
`i_rms = sqrt(ln(1.01)/(beta2*30)) ~ 0.189 A` so the exact Joule integral gives
exactly 1% drift at t = 30 s; blind `exp_integrator` on TRUE-midpoint i^2 must
track R_true to < 1e-4 relative (measured ~3e-11) and reduce the flux error of
a L2 = 1 H test inductance by >= 90% vs naive (measured 97.4%).

Adaptations: (i) the sample-average "midpoint" `0.5*(i[k]+i[k+1])` scales i^2
by cos^2(w*dt/2), a systematic bias giving ~2.4e-4 relative R error at dt = 1 ms;
the analytic true-midpoint values are used instead. (ii) At dt = 1 ms
(20 samples/period) the O(dt^2) quadrature residual of int L2*di/dt
(amplitude ~2.2e-3 Wb) exceeds the 1% drift signal (~2.2e-4 Wb), making the
>=90% reduction unmeasurable; a6 runs at dt = 50 us (400 samples/period,
quadrature residual ~5.5e-6 Wb). The blind integrator is exercised on all
samples; only the grid is refined.

## 5. Series (b): C2 pole demonstration (integrator level)

Second-scale fixed-current steps with `x = beta2*i^2*dt` swept over
{0.5, 0.9, 0.999, 1.0, 1.5}: the exponential integrator stays finite at all x
(small log bias); the rational integrator hits its pole exactly at x >= 1
(first `None` at step 1) and diverges (non-finite values) approaching x = 1
from below — demonstrating why the method uses the exponential form.

## 6. C4: R(t) implementation probe

`r_impl = "table"`: a resistor value expression `{pwl(time, ...)}` tracks a
1 kOhm -> 2 kOhm ramp (with explicit hold point, quirk #5) to machine
precision under a zero-DC SIN drive. The bsource fallback was not needed.
Under the S1 protocol R is constant per drift point, so no R(t) path is
required in the main experiment; the probe records build capability only.
