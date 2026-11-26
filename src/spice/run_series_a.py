"""Series (a) baseline validation vs dissertation tables 2.1/2.3 (M3a).

Protocol (docs/experiment.md):
  * f = 50 Hz, i(t) = i_max*sin(2*pi*f*t), i_max calibrated in C1 so that
    lambda_true(i_max) = PSI_M_WB; duration 3 periods (0.06 s), dt_e = T/400.
  * For each delta_R_pct in instance.LEGACY_DRIFT_SWEEP_PCT the ground-truth
    ngspice circuit injects a CONSTANT drift R_true = R_I*(1+delta_R_pct/100)
    (dissertation methodology); u(t) = V(n1) is the terminal voltage.
  * True flux linkage: lambda_true(i(t)) from the analytic curve (NOT solver
    output). Estimators recover psi_hat = int_0^t (u - i*R_est) dtau with
    midpoint integration:
      naive  : R_est = R_I
      oracle : R_est = R_true            (known drift; validates chain)
      blind  : R_est from exp_integrator with BETA_TOROID_derived and the
               measured i^2 (thermal-model estimate; for a 0.06 s window the
               modeled drift is ~1e-9 relative -> blind ~= naive, reported
               honestly: constant injected drift is NOT thermally consistent
               with 0.06 s of heating).
  * Centering (dissertation loop-centering): subtract the mean over the LAST
    FULL PERIOD from psi_hat and from lambda_true separately before point
    errors (removes the DC integration constant, not the shape error).
  * Characteristic points in the last period:
      psi_r point: ascending zero crossing of i (model value used as
                   psi_true; see docs/experiment.md for the remanence note)
      psi_m point: maximum |i| (positive peak)

The long-window blind consistency case (a6) is analytic (no ngspice): the
drift is THERMAL, R_true(t) = R_I*exp(beta_toroid*J_exact(t)) with J_exact in
closed form for a sinusoid; blind-CPEJIC must track it to <1e-6 relative.
"""
import math

import numpy as np

from src import instance as inst
from src.fem import bh_curve, geometry
from src.methods import integrators
from src.spice import netlist_gen, raw_reader

F_HZ = 50.0
N_PERIODS = 3
DT_E = 1.0 / (F_HZ * 400)          # T/400 = 50 us
DURATION_A = N_PERIODS / F_HZ      # 0.06 s

# a6 long-window blind consistency case
A6_DURATION_S = 30.0
A6_DRIFT_TARGET = 1.0e-2           # 1% drift at the end (ln(1.01))


def make_waveform(i_max, duration=DURATION_A):
    n = int(round(duration / DT_E)) + 1
    t = np.arange(n) * DT_E
    i = i_max * np.sin(2.0 * math.pi * F_HZ * t)
    return t, i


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
    t_start = t_end - 1.0 / F_HZ
    m = (t >= t_start) & (t <= t_end + 1e-12)
    return x - np.mean(x[m])


def find_characteristic_points(t, i):
    """Return (t_psi_r, t_psi_m) in the last full period."""
    t_end = t[-1]
    t_start = t_end - 1.0 / F_HZ
    idx = np.where((t >= t_start) & (t <= t_end + 1e-12))[0]
    seg_i = i[idx]
    # ascending zero crossing: first j with seg_i[j] <= 0 < seg_i[j+1]
    cross = np.where((seg_i[:-1] <= 0.0) & (seg_i[1:] > 0.0))[0]
    if len(cross) == 0:
        raise RuntimeError("no ascending zero crossing in last period")
    j = idx[cross[0]]
    # linear interpolation to the exact crossing time
    t_r = t[j] - i[j] * (t[j + 1] - t[j]) / (i[j + 1] - i[j])
    k_peak = idx[int(np.argmax(np.abs(seg_i)))]
    return t_r, t[k_peak]


def interp_at(t_arr, x_arr, tq):
    return float(np.interp(tq, t_arr, x_arr))


def run_one_drift_case(tag, drift_pct, geo, i_max, i_char, workdir):
    """Run one ngspice ground-truth case; returns dict with arrays+metrics."""
    r_true = inst.R_I_OHM * (1.0 + drift_pct / 100.0)
    t, i_wave = make_waveform(i_max)

    lam_fn = lambda x: bh_curve.lambda_true_vec(np.asarray(x), geo, i_char)
    l_points, _, _ = netlist_gen.build_l_pwl_points(lam_fn, i_max)
    cir = workdir / f"series_a_{tag}.cir"
    raw = workdir / f"series_a_{tag}.raw"
    # Exact sinusoid via SIN source (a 1201-point PWL table is a ~49k-char
    # line that breaks ngspice-39's parser; SIN(0 Imax 50) is i_max*sin(2*pi*50*t)).
    i_src = f"I_exc 0 n1 SIN(0 {netlist_gen.fmt(i_max)} {F_HZ})"
    netlist_gen.build_netlist(cir, t, i_wave, r_true, l_points,
                              dt=DT_E, stop=t[-1], raw_relpath=str(raw),
                              i_source=i_src)
    ok, tail = netlist_gen.run_ngspice(cir, timeout=600)
    if not ok or not raw.exists():
        raise RuntimeError(f"ngspice failed for {tag}:\n{tail}")
    rd = raw_reader.read_raw(raw)
    t_raw = rd.time
    u_raw = rd.vector("v(n1)")
    i_raw = rd.vector("i(vm)")

    # ngspice may emit extra rows at pwl knot-crossing events even with sdt
    # set; resample onto the prescribed uniform grid (samples are dense, so
    # linear interpolation error is far below metrology thresholds).
    if len(t_raw) != len(t) or np.max(np.abs(t_raw - t)) > 1.0e-9 / DT_E:
        u = np.interp(t, t_raw, u_raw)
        i_meas = np.interp(t, t_raw, i_raw)
    else:
        u, i_meas = u_raw, i_raw

    # sign convention: align measured current with the prescribed waveform
    if np.corrcoef(i_meas, i_wave)[0, 1] < 0:
        i_meas = -i_meas
    # check on the last period only (first samples show ngspice IC settling)
    n_last = int(round((1.0 / F_HZ) / DT_E))
    i_ok = bool(np.max(np.abs(i_meas[-n_last:] - i_wave[-n_last:])) / i_max < 1.0e-3)

    lam_true = bh_curve.lambda_true_vec(i_meas, geo, i_char)

    # blind-CPEJIC resistance trajectory (exp integrator on measured i^2)
    beta_t = geo["beta_toroid_per_a2_s"]
    i_mid = 0.5 * (i_meas[:-1] + i_meas[1:])
    i2_samples = list(i_mid ** 2)
    r_blind_states = integrators.exp_integrator(
        i2_samples, DT_E, beta_t, inst.R_I_OHM)
    r_est_blind = np.empty_like(t)
    r_est_blind[0] = inst.R_I_OHM
    r_est_blind[1:] = r_blind_states

    def psi_hat(r_est):
        f = u - i_meas * np.asarray(r_est, dtype=float)
        return midpoint_integral(f, DT_E)

    psi_naive = psi_hat(inst.R_I_OHM)
    psi_oracle = psi_hat(r_true)
    psi_blind = psi_hat(r_est_blind)

    lam_c = center_last_period(t, lam_true)
    p_naive_c = center_last_period(t, psi_naive)
    p_oracle_c = center_last_period(t, psi_oracle)
    p_blind_c = center_last_period(t, psi_blind)

    t_r, t_m = find_characteristic_points(t, i_meas)

    def point_metrics(psi_raw, psi_c):
        dr = (interp_at(t, psi_c, t_r) - interp_at(t, lam_c, t_r)) \
            / inst.PSI_R_WB * 100.0
        dm = (interp_at(t, psi_c, t_m) - interp_at(t, lam_c, t_m)) \
            / inst.PSI_M_WB * 100.0
        return dr, dm

    met = {
        "drift_pct": drift_pct,
        "r_true_ohm": r_true,
        "i_source_ok": i_ok,
        "naive_psi_r_pct": point_metrics(psi_naive, p_naive_c)[0],
        "naive_psi_m_pct": point_metrics(psi_naive, p_naive_c)[1],
        "oracle_psi_r_pct": point_metrics(psi_oracle, p_oracle_c)[0],
        "oracle_psi_m_pct": point_metrics(psi_oracle, p_oracle_c)[1],
        "blind_psi_r_pct": point_metrics(psi_blind, p_blind_c)[0],
        "blind_psi_m_pct": point_metrics(psi_blind, p_blind_c)[1],
    }
    arrays = {
        f"{tag}_t": t, f"{tag}_u": u, f"{tag}_i": i_meas,
        f"{tag}_lambda_true": lam_true,
        f"{tag}_psi_naive_raw": psi_naive, f"{tag}_psi_naive_c": p_naive_c,
        f"{tag}_psi_oracle_raw": psi_oracle, f"{tag}_psi_oracle_c": p_oracle_c,
        f"{tag}_psi_blind_raw": psi_blind, f"{tag}_psi_blind_c": p_blind_c,
        f"{tag}_r_est_blind": r_est_blind,
    }
    return met, arrays


def run_a6_blind_consistency(geo, i_char):
    """a6: 30 s thermal drift (1%), analytic ground truth, blind-CPEJIC.

    Note (docs/experiment.md): the task-specified excitation
    i_rms = sqrt(ln(1.01)/(beta_toroid*30)) ~ 0.54 A rms exceeds the
    calibrated psi_m operating point (i_max ~ 3.3 mA); a6 is a thermal-
    TRACKING test of the blind integrator, not a flux-metrology case, so the
    synthetic u(t)/psi(t) amplitudes are large by construction.
    """
    beta_t = geo["beta_toroid_per_a2_s"]
    i_rms = math.sqrt(math.log(1.0 + A6_DRIFT_TARGET) / (beta_t * A6_DURATION_S))
    i0 = i_rms * math.sqrt(2.0)
    n = int(round(A6_DURATION_S / DT_E)) + 1
    t = np.arange(n) * DT_E
    i = i0 * np.sin(2.0 * math.pi * F_HZ * t)

    # exact Joule integral for a sinusoid: J(t) = I0^2*t/2 - I0^2*sin(2wt)/(4w)
    w = 2.0 * math.pi * F_HZ
    j_exact = i0 ** 2 * t / 2.0 - i0 ** 2 * np.sin(2.0 * w * t) / (4.0 * w)
    r_true = inst.R_I_OHM * np.exp(beta_t * j_exact)

    # u(t) = d(lambda_true)/dt + i*R_true(t); analytic derivative
    dl_di = (bh_curve.lambda_true_vec(i + 1e-9, geo, i_char)
             - bh_curve.lambda_true_vec(i - 1e-9, geo, i_char)) \
        / (2.0e-9)
    di_dt = i0 * w * np.cos(w * t)
    u = dl_di * di_dt + i * r_true

    # blind-CPEJIC on the measured (here: prescribed) current
    i_mid = 0.5 * (i[:-1] + i[1:])
    r_blind_states = integrators.exp_integrator(
        list(i_mid ** 2), DT_E, beta_t, inst.R_I_OHM)
    r_blind = np.empty_like(t)
    r_blind[0] = inst.R_I_OHM
    r_blind[1:] = r_blind_states

    max_rel_r_err = float(np.max(np.abs(r_blind - r_true) / r_true))

    lam_true = bh_curve.lambda_true_vec(i, geo, i_char)
    psi_naive = midpoint_integral(u - i * inst.R_I_OHM, DT_E)
    r_est_blind_arr = r_blind
    psi_blind = midpoint_integral(u - i * r_est_blind_arr, DT_E)

    lam_c = center_last_period(t, lam_true)
    p_naive_c = center_last_period(t, psi_naive)
    p_blind_c = center_last_period(t, psi_blind)
    t_r, t_m = find_characteristic_points(t, i)

    e_naive_r = interp_at(t, p_naive_c, t_r) - interp_at(t, lam_c, t_r)
    e_blind_r = interp_at(t, p_blind_c, t_r) - interp_at(t, lam_c, t_r)
    e_naive_m = interp_at(t, p_naive_c, t_m) - interp_at(t, lam_c, t_m)
    e_blind_m = interp_at(t, p_blind_c, t_m) - interp_at(t, lam_c, t_m)
    reduction_r = 1.0 - abs(e_blind_r) / abs(e_naive_r) if e_naive_r else 1.0
    reduction_m = 1.0 - abs(e_blind_m) / abs(e_naive_m) if e_naive_m else 1.0

    met = {
        "i_rms_a": i_rms,
        "final_drift_pct": float((r_true[-1] / inst.R_I_OHM - 1.0) * 100.0),
        "max_rel_r_err": max_rel_r_err,
        "naive_psi_r_pct": e_naive_r / inst.PSI_R_WB * 100.0,
        "blind_psi_r_pct": e_blind_r / inst.PSI_R_WB * 100.0,
        "naive_psi_m_pct": e_naive_m / inst.PSI_M_WB * 100.0,
        "blind_psi_m_pct": e_blind_m / inst.PSI_M_WB * 100.0,
        "reduction_r_pct": reduction_r * 100.0,
        "reduction_m_pct": reduction_m * 100.0,
    }
    # subsample for storage (every 12th sample -> 50k points)
    sub = slice(None, None, 12)
    arrays = {
        "a6_t": t[sub], "a6_u": u[sub], "a6_i": i[sub],
        "a6_r_true": r_true[sub], "a6_r_blind": r_blind[sub],
        "a6_lambda_true": lam_true[sub],
        "a6_psi_naive_c": p_naive_c[sub], "a6_psi_blind_c": p_blind_c[sub],
    }
    return met, arrays


def run_series_b():
    """C2: pole demonstration on the second scale (integrator level)."""
    beta2 = inst.BETA_PER_A2_S
    i_max_b = 50.0
    r0 = inst.R2_I_OHM
    n_steps = 200
    out = {"dt_ms": {}, "rational_first_none_step": {},
           "exp_max_log_bias": {}, "rat_max_log_bias": {}}
    for nr in (0.5, 0.9, 0.999, 1.0, 1.5):
        dt = nr / (beta2 * i_max_b ** 2)
        x = beta2 * i_max_b ** 2 * dt
        # enforce the intended per-step x exactly in floating point:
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
        rat_defined = [(v, e) for v, e in zip(r_rat, exact) if v is not None]
        rat_bias = (max(abs(math.log(v / e)) for v, e in rat_defined)
                    if rat_defined else None)
        key = str(nr)
        out["dt_ms"][key] = dt * 1000.0
        out["rational_first_none_step"][key] = first_none
        out["exp_max_log_bias"][key] = exp_bias
        out["rat_max_log_bias"][key] = rat_bias
    return out
