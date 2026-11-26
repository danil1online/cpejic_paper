"""Series (a) baseline validation vs dissertation tables 2.1/2.3 (M3a, S1).

FLUX-DOMAIN EXCITATION (strategy change S1, docs/experiment.md):
  The old current-domain excitation (i(t) prescribed, mu_r=3e4 core) made the
  ngspice L(i) companion model stiff. S1 inverts the excitation to the flux
  domain: the operating point is set by the EXACT analytic inverse of the
  anhysteretic curve (bh_curve.i_from_lambda_anh),

      i_peak = i_from_lambda_anh(PSI_M_WB),   f = 50 Hz, 3 periods,

  and the drive current is the pure fundamental at that amplitude:

      i(t) = i_peak * sin(2*pi*f*t).

  (The full inverse-curve waveform differs from this sine only by a third
  harmonic of relative amplitude x0^2/12 ~ 7.6e-4, far below every metrology
  budget here; it is consistently neglected.)

ADAPTATION (this ngspice-39 build): independent voltage sources are non-
functional in this build (V elements and B-sources with V= produce zero
response even in .op; verified by probe circuits). The S1 voltage drive
u_anh(t) = d(lambda_anh)/dt + i*R_true is therefore replaced by an IDEAL
CURRENT SOURCE I_exc = i_peak*sin(2*pi*f*t); ngspice then VERIFIES the
anhysteretic chain through its VOLTAGE response:

      u_ngspice(t) = v(n1)  must equal  d(lambda_anh)/dt + i*R_true,
      int (u_ngspice - i*R_true) dt  must equal  lambda_anh(i(t)).

Ground-truth chain (exact by construction, computed analytically in Python):

      u_true(t) = [d(lambda_anh)/di + (PSI_R/i_char)*sech^2(i/i_char)]*di/dt
                  + i(t)*R_true

  Ngspice does NOT simulate the remanence term; it verifies the anhysteretic
  circuit model: I_exc drives series R_true + the doubled-knot pwl-L(i(Vm))
  inductor built from lambda_anh only (the stiff remanence knee is absent by
  construction). Readback checks (last-period centered):
      spice_current_match: max |i_ngspice - i(t)| / i_peak <= 0.5%
      spice_voltage_match: max |u_ngspice - u_anh_expected| / max|u_anh_exp|
                            <= 0.5%
      spice_flux_match:    max |int(u_ngspice - i_ngspice*R_true)dt
                            - lambda_anh(i(t))| / PSI_M_WB <= 0.05%
  The estimators (naive/oracle/blind) see ONLY u_true and i_meas (=i_ngspice,
  resampled to the evaluation grid): no ground-truth leakage.

Estimator protocol per drift point delta_R_pct in instance.LEGACY_DRIFT_SWEEP_PCT:
  R_true = R_I*(1+delta_R_pct/100) (constant injection, dissertation method).
    naive : R_est = R_I
    oracle: R_est = R_true (known drift; validates the chain)
    blind : R_est from exp_integrator with beta_toroid (derived geometry) on
            measured i^2; for a 0.06 s window the modeled thermal drift is
            ~1e-9 relative, so blind ~= naive here by construction (honest).
  psi_hat = int_0^t (u_true - i_meas*R_est) dtau, midpoint rule on the fine
  evaluation grid DT_FINE (the remanence pulse width ~2*i_char/i'(0) ~ 80 us
  is far narrower than the 50 us measurement step; DT_FINE = 0.25 us keeps the
  quadrature error ~1e-8 Wb, below the oracle budget).

Centering (dissertation loop-centering): subtract the mean over the LAST FULL
PERIOD from psi_hat and from psi_true before point metrics (removes the DC
integration constant, not the shape error).

Characteristic points in the last period (located on the analytic current):
  psi_r point: ascending zero crossing of i. The static remanence model gives
      lambda_true(0) = 0; delta_psi_r is normalized by PSI_R_WB (the
      remanence scale). (+/-PSI_R are the branch values of the physical major
      loop, outside the single-valued synthetic chain - see experiment.md.)
  psi_m point: positive peak of i; psi_true = lambda_true(i_peak); normalized
      by PSI_M_WB.

a6 long-window blind consistency (PURE PYTHON, second scale): beta2 =
instance.BETA_PER_A2_S, R0 = instance.R2_I_OHM, i_rms = sqrt(ln(1.01)/(beta2*30))
so that the exact Joule integral gives exactly 1% drift at t = 30 s; blind
exp_integrator on TRUE-midpoint i^2 must track R_true to <1e-4 relative and
reduce the flux error of a L2*i test inductance by >=90% vs naive. Geometry-
free by design (avoids the deep-saturation inconsistency of running the
toroid at ~90x its operating current).

ADAPTATION (documented in docs/experiment.md): at dt = 1 ms (20 samples per
period) the O(dt^2) quadrature residual of int L2*di/dt (amplitude ~2.2e-3 Wb)
EXCEEDS the 1% drift signal (~2.2e-4 Wb), making the >=90% reduction
unmeasurable; a6 therefore runs at dt = 50 us (400 samples per period,
quadrature residual ~5e-6 Wb). The blind integrator is exercised on all
samples; only the grid is refined.
"""
import math

import numpy as np

from src import instance as inst
from src.fem import bh_curve, geometry
from src.methods import integrators
from src.spice import netlist_gen, raw_reader

F_HZ = 50.0
N_PERIODS = 3
T_PERIOD = 1.0 / F_HZ
DT_E = T_PERIOD / 400.0            # ngspice measurement step: T/400 = 50 us
DURATION_A = N_PERIODS * T_PERIOD  # 0.06 s

# Fine evaluation grid for estimator integration (see module docstring).
DT_FINE = 2.5e-7                   # 0.25 us

# a6 long-window blind consistency case (second scale, pure python)
A6_DURATION_S = 30.0
A6_DRIFT_TARGET = 1.0e-2           # 1% drift at t_end (ln(1.01))
A6_DT_S = 5.0e-5                   # 50 us (see module docstring, adaptation)
A6_L2_H = 1.0                      # test inductance for the flux-reduction check


def make_flux_waveform(geo, dt=DT_E, duration=DURATION_A):
    """S1 flux-domain waveform: pure-fundamental drive at the exact inverse-
    curve operating point.

    Returns (t, lam_anh, i, di_dt) on a uniform grid; all quantities are the
    exact analytic S1 ground truth (no solver involved). i_peak is the exact
    inverse of lambda_anh at PSI_M_WB, so max|lam_anh| == PSI_M_WB exactly.
    """
    n = int(round(duration / dt)) + 1
    t = np.arange(n) * dt
    w = 2.0 * math.pi * F_HZ
    i_peak = i_peak_of(geo)
    i = i_peak * np.sin(w * t)
    di_dt = i_peak * w * np.cos(w * t)
    lam_anh = bh_curve.lambda_anh_vec(i, geo)
    return t, lam_anh, i, di_dt


def i_peak_of(geo):
    """Peak operating current of the flux-domain excitation [A]."""
    return float(bh_curve.i_from_lambda_anh(float(inst.PSI_M_WB), geo))


def u_true_vec(t, i, di_dt, r_true, geo, i_char):
    """Ground-truth terminal voltage u_true(t) (S1 analytic chain).

    u_true = d(lambda_anh)/dt + d/dt[PSI_R*tanh(i/i_char)] + i*R_true with
    both derivatives evaluated analytically at the given current waveform.
    """
    i = np.asarray(i, dtype=float)
    di_dt = np.asarray(di_dt, dtype=float)
    dlam_anh_dt = bh_curve.dlambda_anh_di_vec(i, geo) * di_dt
    x = i / float(i_char)
    sech2 = 1.0 / np.cosh(x) ** 2
    v_rem = (float(inst.PSI_R_WB) / float(i_char)) * sech2 * di_dt
    return dlam_anh_dt + v_rem + i * r_true


def u_anh_expected_vec(t, i, di_dt, r_true, geo):
    """Anhysteretic chain voltage the ngspice circuit must reproduce:
    d(lambda_anh)/dt + i*R_true (no remanence term)."""
    i = np.asarray(i, dtype=float)
    di_dt = np.asarray(di_dt, dtype=float)
    return bh_curve.dlambda_anh_di_vec(i, geo) * di_dt + i * r_true


def midpoint_integral(f, dt):
    """psi_hat[k] = sum_{j<k} (f[j]+f[j+1])/2 * dt  (midpoint on samples)."""
    f = np.asarray(f, dtype=float)
    out = np.empty_like(f)
    out[0] = 0.0
    out[1:] = np.cumsum(0.5 * (f[:-1] + f[1:]) * dt)
    return out


def center_last_period(t, x):
    """Subtract the mean over the last full period [T_end - T, T_end]."""
    t_end = t[-1]
    t_start = t_end - T_PERIOD
    m = (t >= t_start) & (t <= t_end + 1e-12)
    return x - np.mean(x[m])


def find_characteristic_points(t, i):
    """(t_psi_r, t_psi_m) in the last full period of the given waveform."""
    t_end = t[-1]
    t_start = t_end - T_PERIOD
    idx = np.where((t >= t_start) & (t <= t_end + 1e-12))[0]
    seg_i = i[idx]
    cross = np.where((seg_i[:-1] <= 0.0) & (seg_i[1:] > 0.0))[0]
    if len(cross) == 0:
        raise RuntimeError("no ascending zero crossing in last period")
    j = idx[cross[0]]
    t_r = t[j] - i[j] * (t[j + 1] - t[j]) / (i[j + 1] - i[j])
    k_peak = idx[int(np.argmax(seg_i))]
    return float(t_r), float(t[k_peak])


def interp_at(t_arr, x_arr, tq):
    return float(np.interp(tq, t_arr, x_arr))


def run_verification(tag, r_true, geo, workdir, dt=DT_E, n_knots=201):
    """Ngspice flux-domain verification of the anhysteretic chain (S1).

    Ideal current-source drive i(t) = i_peak*sin(w t); checks ngspice's
    voltage response and recovered flux against the analytic anhysteretic
    chain. Returns (met, i_meas_on_dt_grid, u_ngspice_on_dt_grid).
    """
    i_peak = i_peak_of(geo)
    lam_fn = lambda x: bh_curve.lambda_anh_vec(np.asarray(x), geo)
    l_points, _, _ = netlist_gen.build_l_pwl_points(lam_fn, i_peak,
                                                    n_knots=n_knots)
    t, lam_anh, i_ana, di_dt = make_flux_waveform(geo, dt=dt)
    cir = workdir / f"flux_verify_{tag}.cir"
    raw = workdir / f"flux_verify_{tag}.raw"
    if raw.exists():
        raw.unlink()
    netlist_gen.build_netlist_fluxdrive(
        cir, r_true, l_points, i_peak, F_HZ, dt=dt, stop=t[-1],
        raw_abs=str(raw))
    ok, tail = netlist_gen.run_ngspice(cir, timeout=600)
    if not ok or not raw.exists():
        raise RuntimeError(f"ngspice failed for {tag}:\n{tail}")
    rd = raw_reader.read_raw(raw)
    t_raw = rd.time
    i_raw = rd.vector("i(vm)")
    u_raw = rd.vector("v(n1)")

    # ngspice may emit extra rows at pwl knot-crossing events even with sdt
    # set; resample onto the prescribed uniform grid (samples are dense, so
    # linear interpolation error is far below metrology thresholds).
    if len(t_raw) != len(t) or np.max(np.abs(t_raw - t)) > 1.0e-9 / dt:
        i_meas = np.interp(t, t_raw, i_raw)
        u_ngspice = np.interp(t, t_raw, u_raw)
    else:
        i_meas = i_raw
        u_ngspice = u_raw

    # sign convention: align measured current with the prescribed waveform
    if np.corrcoef(i_meas[-400:], i_ana[-400:])[0, 1] < 0:
        i_meas = -i_meas
        u_ngspice = -u_ngspice

    n_last = int(round(T_PERIOD / dt))
    cur_dev = float(np.max(np.abs(i_meas[-n_last:] - i_ana[-n_last:])) / i_peak)
    spice_current_match = bool(cur_dev <= 5.0e-3)

    # anhysteretic chain voltage the circuit must reproduce (no remanence)
    u_exp = u_anh_expected_vec(t, i_ana, di_dt, r_true, geo)
    u_exp_c = center_last_period(t, u_exp)
    u_ng_c = center_last_period(t, u_ngspice)
    v_scale = float(np.max(np.abs(u_exp)))
    volt_dev = float(np.max(np.abs(u_ng_c - u_exp_c)) / v_scale)
    spice_voltage_match = bool(volt_dev <= 5.0e-3)

    lam_rec = midpoint_integral(u_ngspice - i_meas * r_true, dt)
    lam_rec_c = center_last_period(t, lam_rec)
    lam_anh_c = center_last_period(t, lam_anh)
    flux_dev = float(np.max(np.abs(lam_rec_c - lam_anh_c)) / inst.PSI_M_WB)
    spice_flux_match = bool(flux_dev <= 5.0e-4)

    met = {
        "spice_current_match": spice_current_match,
        "current_rel_dev_pct": cur_dev * 100.0,
        "spice_voltage_match": spice_voltage_match,
        "voltage_rel_dev_pct": volt_dev * 100.0,
        "spice_flux_match": spice_flux_match,
        "flux_rel_dev_pct": flux_dev * 100.0,
    }
    return met, i_meas, u_ngspice


def run_series_a_point(tag, drift_pct, geo, i_char, workdir,
                       dt=DT_E, n_knots=201):
    """One series-(a) drift point: verification + estimators + point metrics."""
    r_true = inst.R_I_OHM * (1.0 + drift_pct / 100.0)
    ver_met, i_meas_dt, _u_ngspice_dt = run_verification(
        tag, r_true, geo, workdir, dt=dt, n_knots=n_knots)

    t, lam_anh, i_ana, di_dt = make_flux_waveform(geo, dt=DT_E)
    # fine evaluation grid (remanence-pulse quadrature, see module docstring)
    n_f = int(round(DURATION_A / DT_FINE)) + 1
    t_f = np.arange(n_f) * DT_FINE
    i_f = np.interp(t_f, t, i_meas_dt)          # measured current, held linearly
    i_ana_f = np.interp(t_f, t, i_ana)
    di_dt_f = np.interp(t_f, t, di_dt)
    u_true_f = u_true_vec(t_f, i_ana_f, di_dt_f, r_true, geo, i_char)

    beta_t = geo["beta_toroid_per_a2_s"]
    i_mid = 0.5 * (i_f[:-1] + i_f[1:])
    r_blind_states = integrators.exp_integrator(
        list(i_mid ** 2), DT_FINE, beta_t, inst.R_I_OHM)
    r_est_blind = np.empty_like(t_f)
    r_est_blind[0] = inst.R_I_OHM
    r_est_blind[1:] = r_blind_states

    def psi_hat(r_est):
        return midpoint_integral(u_true_f - i_f * np.asarray(r_est, dtype=float),
                                 DT_FINE)

    psi_naive = psi_hat(inst.R_I_OHM)
    psi_oracle = psi_hat(r_true)
    psi_blind = psi_hat(r_est_blind)

    # true flux signal: static curve at the analytic (true) current
    psi_true_f = bh_curve.lambda_true_vec(
        np.interp(t_f, t, i_ana), geo, i_char)

    p_naive_c = center_last_period(t_f, psi_naive)
    p_oracle_c = center_last_period(t_f, psi_oracle)
    p_blind_c = center_last_period(t_f, psi_blind)
    true_c = center_last_period(t_f, psi_true_f)

    t_r, t_m = find_characteristic_points(t, i_ana)

    def point_metrics(psi_c):
        dr = (interp_at(t_f, psi_c, t_r) - interp_at(t_f, true_c, t_r)) \
            / inst.PSI_R_WB * 100.0
        dm = (interp_at(t_f, psi_c, t_m) - interp_at(t_f, true_c, t_m)) \
            / inst.PSI_M_WB * 100.0
        return dr, dm

    met = dict(ver_met)
    met.update({
        "drift_pct": drift_pct,
        "r_true_ohm": r_true,
        "naive_psi_r_pct": point_metrics(p_naive_c)[0],
        "naive_psi_m_pct": point_metrics(p_naive_c)[1],
        "oracle_psi_r_pct": point_metrics(p_oracle_c)[0],
        "oracle_psi_m_pct": point_metrics(p_oracle_c)[1],
        "blind_psi_r_pct": point_metrics(p_blind_c)[0],
        "blind_psi_m_pct": point_metrics(p_blind_c)[1],
    })
    sub = slice(None, None, 40)          # 6000 stored points per array
    arrays = {
        f"{tag}_t": t_f[sub],
        f"{tag}_u_true": u_true_f[sub],
        f"{tag}_i_meas": i_f[sub],
        f"{tag}_psi_naive_c": p_naive_c[sub],
        f"{tag}_psi_oracle_c": p_oracle_c[sub],
        f"{tag}_psi_blind_c": p_blind_c[sub],
        f"{tag}_r_est_blind": r_est_blind[sub],
    }
    return met, arrays


def run_a6():
    """a6: 30 s thermal-drift blind consistency on the SECOND scale (pure python).

    i_rms = sqrt(ln(1.01)/(beta2*30)) makes the exact Joule integral produce
    exactly 1% drift at t_end; geometry is irrelevant (integrator-level test,
    see module docstring for the saturation-consistency rationale).
    """
    beta2 = inst.BETA_PER_A2_S
    r0 = inst.R2_I_OHM
    i_rms = math.sqrt(math.log(1.0 + A6_DRIFT_TARGET) / (beta2 * A6_DURATION_S))
    i0 = i_rms * math.sqrt(2.0)
    n = int(round(A6_DURATION_S / A6_DT_S)) + 1
    t = np.arange(n) * A6_DT_S
    w = 2.0 * math.pi * F_HZ
    i = i0 * np.sin(w * t)

    j_exact = i0 ** 2 * t / 2.0 - i0 ** 2 * np.sin(2.0 * w * t) / (4.0 * w)
    r_true = r0 * np.exp(beta2 * j_exact)

    # TRUE midpoint values of the waveform (analytic here): the sample average
    # 0.5*(i[k]+i[k+1]) scales i^2 by cos^2(w*dt/2), a systematic bias that
    # alone gives ~2.4e-4 relative R error at dt = 1 ms.
    t_mid = t[:-1] + 0.5 * A6_DT_S
    i_mid = i0 * np.sin(w * t_mid)
    r_blind_states = integrators.exp_integrator(
        list(i_mid ** 2), A6_DT_S, beta2, r0)
    r_blind = np.empty_like(t)
    r_blind[0] = r0
    r_blind[1:] = r_blind_states
    max_rel_r_err = float(np.max(np.abs(r_blind - r_true) / r_true))

    # flux-error reduction on a L2*i test inductance (geometry-free)
    di_dt = i0 * w * np.cos(w * t)
    u = A6_L2_H * di_dt + i * r_true
    lam = A6_L2_H * i
    psi_naive = midpoint_integral(u - i * r0, A6_DT_S)
    psi_blind = midpoint_integral(u - i * r_blind, A6_DT_S)
    lam_c = center_last_period(t, lam)
    e_naive = float(np.max(np.abs(center_last_period(t, psi_naive) - lam_c)))
    e_blind = float(np.max(np.abs(center_last_period(t, psi_blind) - lam_c)))
    reduction = 1.0 - e_blind / e_naive if e_naive > 0 else 1.0

    met = {
        "i_rms_a": i_rms,
        "final_drift_pct": float((r_true[-1] / r0 - 1.0) * 100.0),
        "max_rel_r_err": max_rel_r_err,
        "a6_r_track": bool(max_rel_r_err < 1.0e-4),
        "flux_err_naive_wb": e_naive,
        "flux_err_blind_wb": e_blind,
        "a6_flux_reduction_pct": reduction * 100.0,
    }
    sub = slice(None, None, 12)
    arrays = {
        "a6_t": t[sub], "a6_i": i[sub],
        "a6_r_true": r_true[sub], "a6_r_blind": r_blind[sub],
    }
    return met, arrays


def run_series_b():
    """C2: pole demonstration on the second scale (integrator level)."""
    beta2 = inst.BETA_PER_A2_S
    i_max_b = 50.0
    r0 = inst.R2_I_OHM
    n_steps = 200
    out = {"dt_ms": {}, "rational_first_none_step": {},
           "exp_max_log_bias": {}, "rat_max_log_bias": {},
           "rat_diverged_near_pole": {}}
    for nr in (0.5, 0.9, 0.999, 1.0, 1.5):
        dt = nr / (beta2 * i_max_b ** 2)
        x = beta2 * i_max_b ** 2 * dt
        while x < nr:
            dt = math.nextafter(dt, math.inf)
            x = beta2 * i_max_b ** 2 * dt
        i2 = [i_max_b ** 2] * n_steps
        r_exp = integrators.exp_integrator(i2, dt, beta2, r0)
        r_rat = integrators.rational_integrator(i2, dt, beta2, r0)
        exact = [r0 * math.exp(nr * (k + 1)) for k in range(n_steps)]
        first_none = next((k + 1 for k, v in enumerate(r_rat) if v is None),
                          None)
        exp_bias = max(abs(math.log(v / e)) for v, e in zip(r_exp, exact))
        rat_defined = [(v, e) for v, e in zip(r_rat, exact)
                       if v is not None and math.isfinite(v)]
        rat_diverged = any(
            v is not None and not math.isfinite(v) for v in r_rat)
        rat_bias = (max(abs(math.log(v / e)) for v, e in rat_defined)
                    if rat_defined else None)
        key = str(nr)
        out["dt_ms"][key] = dt * 1000.0
        out["rational_first_none_step"][key] = first_none
        out["exp_max_log_bias"][key] = exp_bias
        out["rat_max_log_bias"][key] = rat_bias
        out["rat_diverged_near_pole"][key] = bool(rat_diverged)
    return out
