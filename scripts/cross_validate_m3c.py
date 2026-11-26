#!/usr/bin/env python3
"""M3c final cross-validation for sub-step 1.1.3 (Paper 1, CPEJIC).

Reads results/manifest.json, results/series_e.json,
results/derived_geometry.json and the four trajectory npz files
(trajectories_m3a.npz, trajectories_m3b_c.npz, trajectories_m3b_d.npz,
trajectories_m3b_e.npz) and performs CONSISTENCY checks (no experiment is
re-run; all values come from stored artifacts):

  x1_manifest_vs_npz : manifest scalars vs values recomputed from the npz
                       arrays (series_c dev_pct at s=0.03 and s=1.0 from
                       R_eff/R_lump; series_d R_FEM_120s last sample;
                       series_e R_ac/R_dc at 6400 Hz recomputed from the
                       stored P1 A(r) profiles via the documented moment
                       formulas). Tolerance: 1e-6 relative, except the
                       series-e profile recompute which inherits the
                       documented P1-projection accuracy (tol 1e-4; the
                       authoritative ratio used the dense P2 mass matrix).
  x2_theory_vs_experiment : docs/theory.md predictions vs measured:
      a) rational log-bias formula (beta^2*dt/2)*int i^4 dt vs M2
         bias_measured (re-verified from manifest, rel err < 1%);
      b) series_c exp_max_rel_dev_iso < 1e-6 (pole-free theorem);
      c) series_d cooling_share > 90% consistent with Bi << 1;
      d) series_e low-f expansion 1 + x_a^4/48 vs FEM ratio at 50 Hz
         within 1e-6.
  x3_cross_series : beta_toroid (derived_geometry.json) == series_c s=1.0
                    beta; R_I(s) = 10/s exact at all scales; f_boundary
                    toroid/wire scaling (a_wire/a_toroid)^2 within 1e-6.
  x4_figure_data_sane : every npz array non-empty; finite everywhere EXCEPT
                    the documented rational-pole arrays (s*.rat_fixed with
                    manifest rational_none_step_fixed != None, whose NaN
                    pattern must match the recorded pole step exactly);
                    psi-i loops close (|psi_c[0]-psi_c[-1]| <= 1e-4 *
                    max|psi_c|, a bound implied by the S1 current-match
                    budget of 0.5%).

Writes results/m3c_validation.json (strict RFC 8259, allow_nan=False) with
all flags and spot values. Exit code 0 iff all checks pass.
"""
import json
import math
import os
import sys
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"       # bitwise reproducibility
os.environ["OPENBLAS_NUM_THREADS"] = "1"

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

import numpy as np  # noqa: E402

RESULTS = ROOT / "results"
NPZ_FILES = ("trajectories_m3a.npz", "trajectories_m3b_c.npz",
             "trajectories_m3b_d.npz", "trajectories_m3b_e.npz")
M3A_TAGS = ("d3", "d5", "d10", "d30", "d100", "d300", "d500")

TOL_X1_REL = 1.0e-6          # manifest vs npz (exact recompute)
TOL_X1_E_PROFILE_REL = 1.0e-4  # P1-profile recompute of the series-e ratio
TOL_CLOSURE_REL = 1.0e-4     # psi loop closure, relative to loop amplitude


def rel_diff(a, b):
    return abs(a - b) / max(abs(b), 1.0e-300)


def x1_manifest_vs_npz(m, e_sidecar, data):
    """Manifest scalars vs values recomputed from the stored npz arrays."""
    out = {"pass": True, "spots": {}}

    # (i) series_c dev_pct at s=0.03 and s=1.0: max_t |R_eff-R_lump|/R_lump
    scales = m["M3b"]["series_c"]["scales"]
    for s_tag, idx in (("s0.03", 3), ("s1", 0)):
        reff = data["c"][f"{s_tag}_Reff"]
        rlump = data["c"][f"{s_tag}_Rlump"]
        dev = float(np.max(np.abs(reff - rlump) / rlump) * 100.0)
        ref = scales[idx]["dev_pct"]
        ok = rel_diff(dev, ref) <= TOL_X1_REL
        out["spots"][f"series_c_dev_pct_{s_tag}"] = {
            "npz": dev, "manifest": ref,
            "rel_diff": float(rel_diff(dev, ref)), "pass": bool(ok)}
        out["pass"] &= ok

    # (ii) series_d R_FEM_120s: last sample of the fine-mesh FEM trajectory
    rfem = float(data["d"]["R_eff_fine"][-1])
    ref = m["M3b"]["series_d"]["R_FEM_120s"]
    ok = rel_diff(rfem, ref) <= TOL_X1_REL
    out["spots"]["series_d_R_FEM_120s"] = {
        "npz": rfem, "manifest": ref,
        "rel_diff": float(rel_diff(rfem, ref)), "pass": bool(ok)}
    out["pass"] &= ok

    # (iii) series_e R_ac/R_dc at 6400 Hz recomputed from the stored P1
    # A(r) profiles: I = 2*pi*(-j*w*sigma)*int A r dr,
    # P = pi*L_z*w^2*sigma*int |A|^2 r dr, ratio = (2P/|I|^2)/R_dc.
    f_hz = data["e"]["f_hz"]
    r_nodes = data["e"]["r_nodes"]
    a_re, a_im = data["e"]["A_re"], data["e"]["A_im"]
    sigma = e_sidecar["sigma_cu_s_per_m"]
    l_z = e_sidecar["l_z_m"]
    r_dc = e_sidecar["r_dc_ohm"]
    prof_ratios = {}
    for k, f in enumerate(f_hz):
        w = 2.0 * math.pi * float(f)
        q_re = float(np.trapezoid(a_re[k] * r_nodes, r_nodes))
        q_im = float(np.trapezoid(a_im[k] * r_nodes, r_nodes))
        beta_w = w * sigma
        i_re = 2.0 * math.pi * beta_w * q_im
        i_im = -2.0 * math.pi * beta_w * q_re
        i2 = i_re * i_re + i_im * i_im
        q_tot = float(np.trapezoid((a_re[k] ** 2 + a_im[k] ** 2) * r_nodes,
                                   r_nodes))
        p_avg = math.pi * l_z * w * w * sigma * q_tot
        prof_ratios[float(f)] = (2.0 * p_avg / i2) / r_dc
    ratio_6400 = prof_ratios[6400.0]
    ref64 = e_sidecar["per_freq"][3]["ratio_fem"]
    ok = rel_diff(ratio_6400, ref64) <= TOL_X1_E_PROFILE_REL
    out["spots"]["series_e_ratio_fem_6400Hz"] = {
        "npz_profile": ratio_6400, "sidecar": ref64,
        "rel_diff": float(rel_diff(ratio_6400, ref64)),
        "tolerance": TOL_X1_E_PROFILE_REL,
        "note": ("stored A(r) profiles are P1 projections; the authoritative "
                 "ratio used the dense P2 mass matrix (experiment.md sec. 9)"),
        "pass": bool(ok)}
    out["spots"]["series_e_profile_ratios_all_freqs"] = prof_ratios
    out["pass"] &= ok
    return out


def x2_theory_vs_experiment(m, e_sidecar):
    """docs/theory.md predictions vs measured values (manifest/sidecar)."""
    out = {"pass": True, "sub": {}}

    # (a) rational log-bias formula (M2): re-verify from the manifest
    met = m["M2_1_1_2"]["metrics"]
    rel_err = abs(met["bias_measured"] - met["bias_predicted"]) \
        / met["bias_predicted"]
    stored = met["bias_rel_err"]
    ok = (rel_diff(rel_err, stored) <= 1.0e-9 and rel_err < 1.0e-2
          and m["M2_1_1_2"]["checks"]["bias_formula_verified"])
    out["sub"]["a_bias_formula"] = {
        "bias_measured": met["bias_measured"],
        "bias_predicted": met["bias_predicted"],
        "rel_err_recomputed": float(rel_err),
        "rel_err_stored": stored, "pass": bool(ok)}
    out["pass"] &= ok

    # (b) series_c: exponential integrator pole-free / exact in iso-drift
    dev_iso = m["M3b"]["series_c"]["exp_max_rel_dev_iso"]
    ok = bool(dev_iso < 1.0e-6)
    out["sub"]["b_exp_pole_free_series_c"] = {
        "exp_max_rel_dev_iso": dev_iso, "threshold": 1.0e-6, "pass": ok}
    out["pass"] &= ok

    # (c) series_d: cooling dominates the lumped error (Bi << 1)
    sd = m["M3b"]["series_d"]
    ok = bool(sd["cooling_share_pct"] > 90.0 and sd["Bi"] < 0.01)
    out["sub"]["c_cooling_share_series_d"] = {
        "cooling_share_pct": sd["cooling_share_pct"], "Bi": sd["Bi"],
        "pass": ok}
    out["pass"] &= ok

    # (d) series_e: low-frequency expansion 1 + x_a^4/48 at 50 Hz
    p50 = e_sidecar["per_freq"][0]
    ref_lowf = 1.0 + p50["x_a"] ** 4 / 48.0
    ok = bool(abs(p50["ratio_fem"] - ref_lowf) <= 1.0e-6)
    out["sub"]["d_lowf_expansion_series_e"] = {
        "x_a_50Hz": p50["x_a"], "lowf_ref": ref_lowf,
        "ratio_fem_50Hz": p50["ratio_fem"],
        "abs_diff": float(abs(p50["ratio_fem"] - ref_lowf)), "pass": ok}
    out["pass"] &= ok
    return out


def x3_cross_series(m, e_sidecar, geo):
    """Consistency of shared quantities across series a-e."""
    out = {"pass": True, "sub": {}}

    # (a) beta_toroid (derived geometry) == series_c s=1.0 beta
    beta_geo = float(geo["beta_toroid_per_a2_s"])
    scales = m["M3b"]["series_c"]["scales"]
    beta_s1 = scales[0]["beta_per_a2_s"]
    ok = rel_diff(beta_geo, beta_s1) <= 1.0e-6
    out["sub"]["a_beta_toroid"] = {
        "derived_geometry": beta_geo, "series_c_s1": beta_s1,
        "rel_diff": float(rel_diff(beta_geo, beta_s1)), "pass": bool(ok)}
    out["pass"] &= ok

    # (b) R_I(s) = 10/s exact at all four scales
    ri_ok = True
    ri_spots = {}
    for sc in scales:
        s = float(sc["s"])
        expected = 10.0 / s
        rd = rel_diff(float(sc["R_I_ohm"]), expected)
        ri_spots[f"s={s:g}"] = {"manifest": float(sc["R_I_ohm"]),
                                "expected_10_over_s": expected,
                                "rel_diff": float(rd)}
        ri_ok &= rd <= 1.0e-9
    out["sub"]["b_RI_scaling_10_over_s"] = {
        "spots": ri_spots, "pass": bool(ri_ok)}
    out["pass"] &= ri_ok

    # (c) f_boundary toroid/wire == (a_wire/a_toroid)^2 within 1e-6
    f_wire = e_sidecar["f_boundary_hz"]
    f_tor = e_sidecar["f_boundary_toroid_hz"]
    a_w = e_sidecar["a_wire_m"]
    a_t = e_sidecar["a_toroid_m"]
    expected_ratio = (a_w / a_t) ** 2
    actual_ratio = f_tor / f_wire
    ok = rel_diff(actual_ratio, expected_ratio) <= 1.0e-6
    out["sub"]["c_f_boundary_scaling"] = {
        "f_boundary_wire_hz": f_wire, "f_boundary_toroid_hz": f_tor,
        "ratio_measured": float(actual_ratio),
        "ratio_expected_a2": float(expected_ratio),
        "rel_diff": float(rel_diff(actual_ratio, expected_ratio)),
        "pass": bool(ok)}
    out["pass"] &= ok
    return out


def x4_figure_data_sane(data, m):
    """Figure data sanity: non-empty arrays, documented-pole-only NaNs,
    closed psi-i loops."""
    out = {"pass": True, "sub": {}}

    # (a) every array non-empty; (b) finite except the documented rational
    # pole arrays, whose NaN pattern must match the manifest exactly.
    scales = m["M3b"]["series_c"]["scales"]
    documented_poles = {}   # npz key -> first None step (1-based)
    for sc in scales:
        if sc["rational_none_step_fixed"] is not None:
            s_tag = f"s{sc['s']:g}"
            documented_poles[f"{s_tag}_rat_fixed"] = \
                int(sc["rational_none_step_fixed"])

    nonempty_ok = True
    finite_ok = True
    shape_report = {}
    pole_report = {}
    for name, d in data.items():
        for k in d.files:
            arr = d[k]
            shape_report[f"{name}:{k}"] = list(arr.shape)
            if arr.size == 0:
                nonempty_ok = False
            mask = ~np.isfinite(arr)
            if bool(mask.any()):
                flat = mask.reshape(-1)
                flat_first = int(np.argmax(flat))
                if k in documented_poles and name == "c":
                    # NaNs must start exactly at the recorded pole step
                    # (1-based) and persist through the end of the record
                    k0 = documented_poles[k] - 1
                    ok = (flat_first == k0
                          and not bool(flat[:k0].any())
                          and bool(flat[k0:].all()))
                    pole_report[k] = {
                        "documented_first_none_step":
                            documented_poles[k],
                        "first_nonfinite_index": flat_first,
                        "n_nonfinite": int(flat.sum()), "pass": bool(ok)}
                    finite_ok &= ok
                else:
                    # any other non-finite value is unexpected corruption
                    pole_report[f"UNEXPECTED:{name}:{k}"] = {
                        "first_nonfinite_index": flat_first,
                        "n_nonfinite": int(mask.sum()), "pass": False}
                    finite_ok = False
    out["sub"]["a_all_arrays_nonempty"] = {
        "n_arrays": len(shape_report), "pass": bool(nonempty_ok)}
    out["pass"] &= nonempty_ok
    out["sub"]["b_finite_except_documented_poles"] = {
        "documented_pole_arrays": documented_poles,
        "pole_pattern_check": pole_report, "pass": bool(finite_ok)}
    out["pass"] &= finite_ok

    # psi-i loop closure: stored series-a trajectories span exactly three
    # periods on a closed grid (t[-1] - t[0] = 3*T, dt = T/2000); the
    # centered loops must therefore close. Tolerance 1e-4 * max|psi_c| is
    # implied by the S1 current-match budget of 0.5% (delta_psi <=
    # 0.5%*i_peak*R*T ~ 7e-6 Wb) and sits far above the documented
    # quadrature residual (~1e-8 Wb).
    closure_ok = True
    closures = {}
    da = data["m3a"]
    worst = 0.0
    for tag in M3A_TAGS:
        t = da[f"{tag}_t"]
        closed_grid = bool(abs((t[-1] - t[0]) - 3.0 * 0.02) <= 1.0e-9)
        if not closed_grid:
            closure_ok = False
        for nm in ("psi_naive_c", "psi_oracle_c", "psi_blind_c"):
            p = da[f"{tag}_{nm}"]
            amp = float(np.max(np.abs(p)))
            clos = abs(float(p[0]) - float(p[-1]))
            rel = clos / amp if amp > 0 else 0.0
            worst = max(worst, rel)
            closures[f"{tag}/{nm}"] = {"closure_Wb": clos, "rel": rel}
            closure_ok &= rel <= TOL_CLOSURE_REL
    out["sub"]["c_psi_loops_closed"] = {
        "closures": closures, "worst_rel": float(worst),
        "tolerance_rel": TOL_CLOSURE_REL, "pass": bool(closure_ok)}
    out["pass"] &= closure_ok
    return out


def run_all():
    """Run all M3c consistency checks; returns the sidecar payload dict."""
    with open(RESULTS / "manifest.json", "r", encoding="utf-8") as f:
        m = json.load(f)
    with open(RESULTS / "series_e.json", "r", encoding="utf-8") as f:
        e_sidecar = json.load(f)
    with open(RESULTS / "derived_geometry.json", "r", encoding="utf-8") as f:
        geo = json.load(f)

    data = {
        "m3a": np.load(RESULTS / "trajectories_m3a.npz"),
        "c": np.load(RESULTS / "trajectories_m3b_c.npz"),
        "d": np.load(RESULTS / "trajectories_m3b_d.npz"),
        "e": np.load(RESULTS / "trajectories_m3b_e.npz"),
    }

    x1 = x1_manifest_vs_npz(m, e_sidecar, data)
    x2 = x2_theory_vs_experiment(m, e_sidecar)
    x3 = x3_cross_series(m, e_sidecar, geo)
    x4 = x4_figure_data_sane(data, m)

    for d in data.values():
        d.close()

    checks = {
        "x1_manifest_vs_npz": bool(x1["pass"]),
        "x2_theory_vs_experiment": bool(x2["pass"]),
        "x3_cross_series": bool(x3["pass"]),
        "x4_figure_data_sane": bool(x4["pass"]),
    }
    payload = {
        "all_pass": bool(all(checks.values()) and m.get("all_pass", False)),
        "checks": checks,
        "tolerances": {
            "x1_rel": TOL_X1_REL,
            "x1_e_profile_rel": TOL_X1_E_PROFILE_REL,
            "closure_rel": TOL_CLOSURE_REL,
        },
        "x1_manifest_vs_npz": x1,
        "x2_theory_vs_experiment": x2,
        "x3_cross_series": x3,
        "x4_figure_data_sane": x4,
    }
    return payload


def write_sidecar(payload):
    """Write results/m3c_validation.json (strict RFC 8259)."""
    out_path = RESULTS / "m3c_validation.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(payload, f, ensure_ascii=False, indent=2, sort_keys=True,
                  allow_nan=False)
        f.write("\n")
    # strict round-trip
    raw = out_path.read_text(encoding="utf-8")
    if "NaN" in raw or "Infinity" in raw:
        raise RuntimeError("m3c_validation.json contains NaN/Inf tokens")
    json.loads(raw)
    return out_path


def main():
    payload = run_all()
    out_path = write_sidecar(payload)

    for name, ok in payload["checks"].items():
        print(f"{name}: {'PASS' if ok else 'FAIL'}")
    print(f"all_pass={str(payload['all_pass']).lower()} "
          f"(sidecar {out_path.stat().st_size} B)")
    return 0 if payload["all_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
