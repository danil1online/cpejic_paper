"""Ngspice-39 netlist generation for CPEJIC M3a (sub-step 1.1.3).

Circuit topology (series a ground-truth chain):

    I_exc 0 n1   PWL current source, i(t) prescribed
    Vm    n1 n2  0-V ammeter; circuit current read as i(Vm) from binary raw
    R1    n2 n3  winding resistance (constant per sweep point in series a)
    L1    n3 0   nonlinear inductor L = pwl(i(Vm), ...) built from the SAME
                 lambda(i) ground-truth curve as the FEM plan

Nonlinear inductor construction (ngspice-39 specific):
  * ngspice-39 has NO `Lxxx TABLE{}` support, so the inductance is a pwl()
    expression of the ammeter current: L1 ... L={pwl(i(Vm), x0,y0, x1,y1, ...)}.
  * pwl() requires STRICTLY ascending abscissas (verified by smoke test), so
    the piecewise-constant differential inductance L_diff(i) is built with
    "doubled knots" separated by a precision-safe gap eps = 1e-8 * spacing:
    flat value m_k on [i_k, i_{k+1}-eps], near-vertical ramp to m_{k+1} over
    [i_{k+1}-eps, i_{k+1}+eps]. With m_k the chord (secant) slope of
    lambda(i) on [i_k, i_{k+1}], integrating L_diff from 0 to any knot
    reproduces lambda(knot) to ~1e-12 relative (unit-tested in
    tests/test_netlist.py).
  * B-source ddt()/d() constructs are FORBIDDEN (diverge); only purely
    algebraic expressions are used here.

R(t) implementation paths (C4 smoke test, recorded as manifest r_impl):
  "table"  : R1 n2 n3 {pwl(time, t0,R0, t1,R1, ...)}  (time-table resistor)
  "bsource": B_R n2 n3 V={i(Vm)*v(Rt)} + V_Rt Rt 0 PWL(...)  (1 V = 1 Ohm)
Series (a) itself uses a constant R element; the smoke test documents which
time-varying path is available for later sub-steps.
"""
import subprocess
from pathlib import Path

import numpy as np

NGSPICE_BIN = "/usr/bin/ngspice"

# Relative gap between the doubled knots of each flat segment. ngspice-39's
# pwl() parser compares abscissas with limited precision (floor ~1e-9 relative,
# verified by probe), so the gap must stay above that to survive; 1e-8 keeps
# the knot-integration error below 1e-9 relative (telescoping sum of
# per-segment ramp residuals, worst case at the remanence-knee knots).
EPS_FRAC = 1.0e-8
SPAN_FACTOR = 1.1         # pwl knot span = +/- SPAN_FACTOR * i_max
N_KNOTS = 201             # number of lambda knots (odd, symmetric)


def fmt(x):
    """Full round-trip formatting for netlist numbers.

    %.17g is required: the doubled-knot eps gaps (1e-8 * spacing) must
    survive formatting, otherwise near-equal abscissas break ngspice's
    strictly-ascending pwl check.
    """
    return f"{x:.17g}"


def build_l_pwl_points(lambda_fn, i_max, n_knots=N_KNOTS, span=SPAN_FACTOR):
    """Build the pwl() point list for L_diff(i) from a flux-linkage function.

    Args:
        lambda_fn: callable mapping current [A] (array or scalar) -> lambda [Wb].
        i_max: operating peak current [A]; knots span +/- span*i_max.
        n_knots: number of knots (odd so 0 is a knot).
        span: knot span in units of i_max.

    Returns:
        (points, knots, slopes): points = flat list [x0,y0,x1,y1,...] for the
        pwl() expression; knots/slopes are the underlying arrays.
    """
    knots = np.linspace(-span * i_max, span * i_max, n_knots)
    lam = np.asarray(lambda_fn(knots), dtype=float)
    slopes = np.diff(lam) / np.diff(knots)
    spacing = knots[1] - knots[0]
    eps = EPS_FRAC * spacing

    points = [knots[0], slopes[0]]
    for k in range(n_knots - 2):
        points += [knots[k + 1] - eps, slopes[k],
                   knots[k + 1] + eps, slopes[k + 1]]
    points += [knots[-1], slopes[-1]]
    xs = points[0::2]
    assert np.all(np.diff(xs) > 0.0), "pwl abscissas must be strictly ascending"
    return points, knots, slopes


def integral_error(points, lambda_fn, knots):
    """Max relative error of int_0^{knot} L_diff di vs lambda(knot).

    L_diff is reconstructed exactly as ngspice would evaluate the pwl list.
    """
    xs = np.asarray(points[0::2])
    ys = np.asarray(points[1::2])

    def lam_at(x):
        v = lambda_fn(np.array([x]))
        return float(np.asarray(v).reshape(-1)[0])

    worst = 0.0
    lam0 = lam_at(0.0)
    # relative check is only meaningful where |lambda| is above noise scale;
    # knots near i=0 have |lambda| ~ machine-epsilon * L and are skipped.
    lam_scale = max(abs(lam_at(float(k))) for k in knots)
    for k in range(1, len(knots)):
        target = lam_at(float(knots[k])) - lam0
        if abs(target) < 1.0e-9 * lam_scale:
            continue
        # integrate piecewise-linear L over [0, knots[k]]
        grid = np.concatenate([[0.0], xs[(xs > 0.0) & (xs < knots[k])],
                               [knots[k]]]) if knots[k] > 0 else \
            np.concatenate([[0.0], xs[(xs < 0.0) & (xs > knots[k])], [knots[k]]])
        lv = np.interp(np.sort(grid), xs, ys)
        integral = float(np.trapezoid(lv, np.sort(grid))) if knots[k] > 0 else \
            -float(np.trapezoid(lv, np.sort(grid)))
        err = abs(integral - target) / abs(target)
        worst = max(worst, err)
    return worst


def build_netlist(path, t, i_wave, r_value, l_points, dt, stop, raw_relpath,
                  i_source=None):
    """Write a series-a netlist. Returns the path written.

    i_source: optional full source line (e.g. 'I_exc 0 n1 SIN(0 <Imax> 50)').
    ngspice-39 chokes on lines longer than ~20k characters, so for long
    sinusoidal waveforms a SIN source must be used instead of a PWL table
    (a 1201-point PWL stimulus is ~49k chars and silently breaks parsing).
    """
    # NOTE: ngspice-39 pwl() argument lists MUST be comma-separated (space
    # separators break the internal re-parse); PWL stimulus pairs stay spaced.
    if i_source is None:
        pwl_i = " ".join(f"{fmt(t[k])} {fmt(i_wave[k])}" for k in range(len(t)))
        src_line = f"I_exc 0 n1 PWL({pwl_i})"
    else:
        src_line = i_source
    pwl_l = ",".join(fmt(v) for v in l_points)
    text = f"""* CPEJIC M3a series-a ground-truth circuit (generated, do not edit)
{src_line}
Vm n1 n2 DC 0
R1 n2 n3 {fmt(r_value)}
L1 n3 0 L={{pwl(i(Vm), {pwl_l})}}
.tran {fmt(dt)} {fmt(stop)} {fmt(dt)}
.control
save v(n1) i(vm)
run
write {raw_relpath}
.endc
.end
"""
    Path(path).write_text(text, encoding="ascii")
    return Path(path)


def build_netlist_fluxdrive(path, r_value, l_points, i_peak, f_hz, dt, stop,
                            raw_abs):
    """Write a flux-domain verification netlist (S1 strategy, adapted).

    ADAPTATION (documented in docs/experiment.md): this ngspice-39 build has
    non-functional independent voltage sources (V elements and B-sources with
    V= produce zero response even in .op; verified by probe), so the S1
    voltage drive is replaced by an IDEAL CURRENT SOURCE at the S1 flux-domain
    operating point: i(t) = i_peak*sin(2*pi*f*t) with i_peak =
    i_from_lambda_anh(PSI_M_WB) (exact inverse curve). The verification then
    checks ngspice's VOLTAGE response u_ngspice = v(n1) against the analytic
    anhysteretic chain voltage d(lambda_anh)/dt + i*R_true, and the recovered
    flux int(u_ngspice - i*R_true)dt against lambda_anh(i(t)).

    Build quirks honored here: no unit suffixes anywhere (fmt = %.17g), and
    `save` must include a branch current (i(vm)) or the transient data comes
    out zero-filled.
    """
    pwl_l = ",".join(fmt(v) for v in l_points)
    text = f"""* CPEJIC M3a flux-domain verification circuit (generated, do not edit)
I_exc 0 n1 SIN(0 {fmt(i_peak)} {f_hz})
Vm n1 n2 DC 0
R1 n2 n3 {fmt(r_value)}
L1 n3 0 L={{pwl(i(Vm), {pwl_l})}}
.tran {fmt(dt)} {fmt(stop)} {fmt(dt)}
.control
save v(n1) i(vm)
run
write {raw_abs}
.endc
.end
"""
    Path(path).write_text(text, encoding="ascii")
    return Path(path)


def run_ngspice(cir_path, timeout=600):
    """Run ngspice in batch mode. Returns (ok, output_tail).

    cwd is set to the netlist's directory: ngspice writes relative `write`
    paths against its CWD, so this keeps raw files next to the netlist.
    """
    proc = subprocess.run(
        [NGSPICE_BIN, "-b", str(cir_path)],
        capture_output=True, text=True, timeout=timeout,
        cwd=str(Path(cir_path).parent))
    out = (proc.stdout or "") + "\n" + (proc.stderr or "")
    # ngspice-39 batch mode returns rc=1 even on success; judge by markers.
    bad = ("PTerror" in out or "must be ascending" in out
           or "interrupted due to error" in out.lower()
           or "parameter value out of range" in out)
    ok = (not bad) and proc.returncode in (0, 1, -11) and \
        ("Data Rows" in out or "No. of Data Rows" in out)
    return ok, out[-2000:]


def smoke_r_impl(workdir):
    """C4: determine which R(t) time-table path ngspice-39 accepts.

    Test 1 ("table"): R1 with a {pwl(time, ...)} value expression (resistance
    ramping 1 kOhm -> 2 kOhm over 5 ms, explicit hold point because this
    build's pwl() extrapolates past the last breakpoint).
    Test 2 ("bsource"): algebraic B-source V={i(Vm)*G} with constant gain
    G = 1000 (a time-varying reference v(Rt) would require an independent
    voltage source, which is non-functional in this build; the constant-gain
    form isolates whether the algebraic B mechanism works at all).

    Build quirks honored (verified by probe circuits, documented in
    docs/experiment.md): this build has non-functional independent voltage
    sources, and ANY source with nonzero DC content produces an all-zero
    transient; `save` must include a branch current. The probe therefore
    drives with a zero-DC SIN current source (1 mA pk at 1 kHz) and checks
    R(t) tracking via (v(n2)-v(n3))/i(vm) away from the current zero
    crossings.

    Returns (r_impl, details_dict) with r_impl in {"table", "bsource",
    "none"}; "none" is an honest result (recorded in the manifest) - under
    the S1 protocol R is constant per drift point, so no R(t) path is needed.
    """
    from src.spice import raw_reader

    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    results = {}

    def run_case(name, r_lines, profile):
        cir = workdir / f"smoke_{name}.cir"
        raw = workdir / f"smoke_{name}.raw"
        if raw.exists():
            raw.unlink()
        text = f"""* smoke {name}: R(t) implementation probe (zero-DC drive, this build)
I_exc 0 n1 SIN(0 0.001 1000)
Vm n1 n2 DC 0
{r_lines}
L1 n3 0 1
.tran 5.0000000000000002e-05 0.01 5.0000000000000002e-05
.control
save v(n2) v(n3) i(vm)
run
write {raw}
.endc
.end
"""
        cir.write_text(text, encoding="ascii")
        ok, tail = run_ngspice(cir, timeout=120)
        if not ok or not raw.exists():
            return False, tail
        rd = raw_reader.read_raw(raw)
        t = rd.time
        v_r = rd.vector("v(n2)") - rd.vector("v(n3)")
        i_loop = rd.vector("i(vm)")
        imax = float(np.max(np.abs(i_loop)))
        if imax <= 0.7e-3:          # drive did not register (build quirk)
            return False, "zero current response (nonzero-DC/V-source build quirk)"
        if profile == "ramp":
            r_exp = np.interp(t, [0.0, 5.0e-3, 0.01], [1.0e3, 2.0e3, 2.0e3])
        else:                        # "flat"
            r_exp = np.full_like(t, 1.0e3)
        m = np.abs(i_loop) > 0.7 * imax
        t_m, r_meas, r_e_m = t[m], v_r[m] / i_loop[m], r_exp[m]
        me, ml = t_m <= 2.0e-3, t_m >= 8.0e-3
        err_early = float(np.max(np.abs(r_meas[me] - r_e_m[me]) / r_e_m[me]))
        err_late = float(np.max(np.abs(r_meas[ml] - r_e_m[ml]) / r_e_m[ml]))
        ok2 = bool(err_early < 0.01 and err_late < 0.01)
        return ok2, {"err_early": err_early, "err_late": err_late}

    # NOTE: this build's pwl() EXTRAPOLATES linearly past the last breakpoint
    # (it does not hold), so an explicit hold point at the window end is added.
    ok_table, det_table = run_case(
        "table", "R1 n2 n3 {pwl(time,0,1000,0.005,2000,0.01,2000)}", "ramp")
    results["table"] = {"ok": ok_table, **det_table} if isinstance(det_table, dict) \
        else {"ok": ok_table, "note": det_table[:200]}
    if ok_table:
        return "table", results

    ok_bsrc, det_bsrc = run_case(
        "bsource", "B_R n2 n3 V={i(Vm)*1000}", "flat")
    results["bsource"] = {"ok": ok_bsrc, **det_bsrc} if isinstance(det_bsrc, dict) \
        else {"ok": ok_bsrc, "note": det_bsrc[:200]}
    if ok_bsrc:
        return "bsource", results

    return "none", results
