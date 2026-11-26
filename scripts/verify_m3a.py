#!/usr/bin/env python3
"""M3a verification orchestrator (sub-step 1.1.3, Paper 1 CPEJIC).

Pipeline (deterministic; ngspice-39 build quirks documented in
docs/experiment.md):
  1. C4 smoke test -> r_impl ("table" | "bsource" | "none") + probe details.
  2. Zero-drift chain-floor run (tag d000, delta = 0): the oracle metrics at
     zero drift ARE the chain floor (pure quadrature + pwl-L model residual).
  3. Series (a): one ngspice flux-domain verification + estimator sweep per
     drift point in instance.LEGACY_DRIFT_SWEEP_PCT.
  4. a6: 30 s thermal-drift blind consistency (pure python, second scale).
  5. Series (b): C2 pole demonstration (integrator level).

Writes results/trajectories_m3a.npz and returns the M3a payload dict for
results/manifest.json (written by scripts/make_manifest.py).

S2 budget rule (recorded verbatim in the payload; flag name "a4_prime" or
"a4_with_floor"):
  chain_floor_pct = max over metrics of |oracle| at delta = 0 (measured).
  If chain_floor_pct <= A4_BUDGET_PCT (= 0.01):
      a4_prime passes iff, for every drift point and metric m in {psi_r, psi_m}:
        (a) |oracle_m| <= 0.01, and
        (b) whenever naive responds on m (|naive_m| > 2*chain_floor_m),
            |oracle_m| <= 0.1*|naive_m|,
      plus, per metric with at least one responding point:
        (c) for all points |oracle_m| <= 0.25*min(naive_m over the sweep).
      Relative checks are vacuous on metrics where naive never responds beyond
      the floor (psi_m: the centered R-mismatch integral vanishes at the peak
      by symmetry - see docs/experiment.md).
  Else:
      a4_with_floor passes iff for every point and metric:
        |oracle_m| <= max(0.01, 1.2*chain_floor_pct).

Order check (factor-5, per task): naive_psi_r(delta) must lie within a factor
of 5 of the closed-form prediction for this synthetic chain,
naive_psi_r = delta_R*i_peak/(omega*PSI_R_WB) [percent], which follows from
the loop-centering of the R-mismatch integral (verified exact at delta = 3%).
"""
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src import instance as inst  # noqa: E402
from src.fem import bh_curve, geometry  # noqa: E402
from src.spice import netlist_gen, run_series_a  # noqa: E402

A4_BUDGET_PCT = 0.01
METRICS = ("psi_r", "psi_m")


def tag_of(drift_pct):
    return "d" + str(int(round(drift_pct * 100)))


def run_all(workdir):
    """Execute the full M3a pipeline; returns (payload, npz_arrays)."""
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    geo = geometry.derive_geometry()
    i_char = (bh_curve.TRANSITION_FRAC / 4.0) \
        * float(bh_curve.calibrate_i_max(geo)[0])

    # ---- 1. C4 smoke test -------------------------------------------------
    r_impl, smoke_details = netlist_gen.smoke_r_impl(workdir / "smoke")

    # ---- 2. zero-drift chain floor ----------------------------------------
    floor_met, _floor_arrays = run_series_a.run_series_a_point(
        tag_of(0.0), 0.0, geo, i_char, workdir)
    chain_floor_m = {m: abs(floor_met[f"oracle_{m}_pct"]) for m in METRICS}
    chain_floor_pct = max(chain_floor_m.values())

    # ---- 3. series (a) drift sweep ----------------------------------------
    points = {}
    npz_arrays = {}
    for drift in inst.LEGACY_DRIFT_SWEEP_PCT:
        tag = tag_of(drift)
        met, arrays = run_series_a.run_series_a_point(
            tag, float(drift), geo, i_char, workdir)
        points[tag] = met
        npz_arrays.update(arrays)

    # ---- 4. a6 long-window blind consistency (pure python) ----------------
    a6_met, a6_arrays = run_series_a.run_a6()
    npz_arrays.update(a6_arrays)

    # ---- 5. series (b) pole demonstration ---------------------------------
    series_b = run_series_a.run_series_b()

    # ---- S2 budget evaluation ---------------------------------------------
    oracle_ok_abs = all(
        abs(points[tag][f"oracle_{m}_pct"]) <= A4_BUDGET_PCT
        for tag in points for m in METRICS)
    rel_ok, sweep_ok = True, True
    responding = {m: [] for m in METRICS}
    for m in METRICS:
        naive_vals = [abs(points[tag][f"naive_{m}_pct"]) for tag in points]
        for tag in points:
            n = abs(points[tag][f"naive_{m}_pct"])
            o = abs(points[tag][f"oracle_{m}_pct"])
            if n > 2.0 * chain_floor_m[m]:
                responding[m].append(tag)
                rel_ok &= (o <= 0.1 * n)
        if responding[m]:
            min_naive = min(naive_vals)
            sweep_ok &= all(
                abs(points[tag][f"oracle_{m}_pct"]) <= 0.25 * min_naive
                for tag in points)

    a4_with_floor = chain_floor_pct > A4_BUDGET_PCT
    if a4_with_floor:
        bound = max(A4_BUDGET_PCT, 1.2 * chain_floor_pct)
        a4_ok = all(
            abs(points[tag][f"oracle_{m}_pct"]) <= bound
            for tag in points for m in METRICS)
    else:
        a4_ok = bool(oracle_ok_abs and rel_ok and sweep_ok)

    # ---- S1 verification flags --------------------------------------------
    spice_all = all(
        points[tag][flag] for tag in points for flag in (
            "spice_current_match", "spice_voltage_match", "spice_flux_match"))
    floor_spice = all(floor_met[f] for f in (
        "spice_current_match", "spice_voltage_match", "spice_flux_match"))

    # ---- order check (factor-5) -------------------------------------------
    w = 2.0 * math.pi * run_series_a.F_HZ
    i_peak = run_series_a.i_peak_of(geo)
    pred = {}
    for tag in points:
        drift = points[tag]["drift_pct"]
        dr = inst.R_I_OHM * drift / 100.0
        pred[tag] = dr * i_peak / (w * inst.PSI_R_WB) * 100.0
    order_ok = all(
        0.2 <= abs(points[tag]["naive_psi_r_pct"]) / pred[tag] <= 5.0
        for tag in points)

    # ---- series (b) checks --------------------------------------------------
    sb_exp_finite = all(
        v is not None and math.isfinite(v)
        for v in series_b["exp_max_log_bias"].values())
    sb_pole = all(
        (series_b["rational_first_none_step"][k] == 1) == (float(k) >= 1.0)
        for k in series_b["rational_first_none_step"])

    m3_all = bool(a4_ok and spice_all and floor_spice and order_ok
                  and a6_met["a6_r_track"]
                  and a6_met["a6_flux_reduction_pct"] >= 90.0
                  and sb_exp_finite and sb_pole)

    payload = {
        "r_impl": r_impl,
        "smoke_c4": smoke_details,
        "drive_adaptation": (
            "independent voltage sources are non-functional in this ngspice-39 "
            "build; S1 flux-domain verification uses an ideal current source at "
            "the exact inverse-curve operating point and checks ngspice's "
            "voltage response (see docs/experiment.md)"),
        "i_peak_a": i_peak,
        "chain_floor_pct": chain_floor_m,
        "a4_budget_pct": A4_BUDGET_PCT,
        "a4_with_floor": a4_with_floor,
        "a4_prime": bool(a4_ok) if not a4_with_floor else None,
        "a4_with_floor_pass": bool(a4_ok) if a4_with_floor else None,
        "s2_rule": (
            "chain_floor = max|oracle| at delta=0; if <= 0.01: per point/metric "
            "|oracle|<=0.01 and (naive responding => |oracle|<=0.1*|naive|) and "
            "|oracle|<=0.25*min(naive over sweep); else |oracle|<=max(0.01, "
            "1.2*chain_floor)"),
        "spice_verification_all_pass": bool(spice_all and floor_spice),
        "naive_psi_r_order_check_factor5": bool(order_ok),
        "naive_psi_r_predicted_pct": pred,
        "points": points,
        "a6": a6_met,
        "series_b": series_b,
        "checks": {
            "a4_pass": bool(a4_ok),
            "spice_verification_all_pass": bool(spice_all and floor_spice),
            "order_check_factor5": bool(order_ok),
            "a6_r_track": bool(a6_met["a6_r_track"]),
            "a6_flux_reduction_ge90pct": bool(
                a6_met["a6_flux_reduction_pct"] >= 90.0),
            "series_b_exp_finite": bool(sb_exp_finite),
            "series_b_pole_at_x1": bool(sb_pole),
        },
        "all_pass": m3_all,
    }
    return payload, npz_arrays


def main():
    import json

    workdir = ROOT / "results" / "work" / "m3a"
    payload, npz_arrays = run_all(workdir)
    np.savez_compressed(ROOT / "results" / "trajectories_m3a.npz",
                        **npz_arrays)
    with open(ROOT / "results" / "m3a_payload.json", "w", encoding="utf-8") as f:
        json.dump(payload, f, ensure_ascii=False, indent=2, sort_keys=True,
                  allow_nan=False)
        f.write("\n")
    print(json.dumps({"M3_1_1_3_all_pass": payload["all_pass"],
                      "r_impl": payload["r_impl"],
                      "a4_with_floor": payload["a4_with_floor"]},
                     ensure_ascii=False))
    return 0 if payload["all_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
