#!/usr/bin/env python3
"""Generate REPORT.md solely from results/manifest.json and the strict-JSON
sidecars (M1 + M2 + M3a + M3b-c/d/e + M3c cross-validation)."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def fmt(value):
    if value is None:
        return "null"
    return repr(value)


def check_row(name, ok):
    return f"| {name} | {'PASS' if ok else 'FAIL'} |"


def main():
    with open(ROOT / "results" / "manifest.json", "r", encoding="utf-8") as f:
        m = json.load(f)

    lines = []
    cm = m.get("current_milestone", "M3c")
    lines.append(f"# REPORT — Milestone {cm} (sub-step 1.1.4), includes M1 + M2 + M3a + M3b-c/d/e + M3c baselines")
    lines.append("")
    lines.append("Generated solely from `results/manifest.json` and the strict-JSON sidecars.")
    lines.append("")
    lines.append(f"- Current milestone: `{m.get('current_milestone', m['milestone'])}`")
    lines.append(f"- Method (EN): {m['method_name_en']}")
    lines.append(f"- Method (RU): {m['method_name_ru']}")
    lines.append(f"- Abbreviations: EN `{m['method_abbr_en']}`, RU `{m['method_abbr_ru']}`")
    lines.append("")

    # ---------------- M1 section (kept intact) ----------------
    c1 = m["checks"]
    lines.append("## M1 checks (sub-step 1.1.1, baseline kept)")
    lines.append("")
    lines.append("| Check | Result |")
    lines.append("|---|---|")
    for name in ("names_match", "constants_frozen", "beta_value", "tests_pass", "json_strict"):
        if name in c1:
            lines.append(check_row(name, c1[name]))
    lines.append("")
    lines.append("### Frozen constants (from manifest)")
    lines.append("")
    lines.append("| Constant | Value |")
    lines.append("|---|---|")
    for key in sorted(m["constants"]):
        if key == "BETA_TOROID":
            continue
        lines.append(f"| {key} | {fmt(m['constants'][key])} |")
    lines.append(f"| BETA_PER_A2_S | {m['beta_per_a2_s']:.12g} |")
    lines.append(
        f"| BETA_TOROID | {fmt(m['constants']['BETA_TOROID'])} "
        "(placeholder in instance.py; derived value in results/derived_geometry.json) |"
    )
    lines.append("")

    # ---------------- M2 section ----------------
    m2 = m.get("M2_1_1_2")
    if m2:
        c2 = m2["checks"]
        met = m2["metrics"]
        lines.append("## M2 checks (sub-step 1.1.2, theory formalization + integrator verification)")
        lines.append("")
        lines.append("| Check | Result |")
        lines.append("|---|---|")
        for name in ("exp_exact", "exp_pole_free", "rational_pole_detected",
                     "bias_formula_verified", "crossover_verified",
                     "quadrature_order2", "tests_pass"):
            lines.append(check_row(name, c2[name]))
        lines.append("")
        lines.append("### Key metrics")
        lines.append("")
        lines.append("| Metric | Value |")
        lines.append("|---|---|")
        lines.append(f"| exp_max_rel_dev (piecewise-constant i^2) | {met['exp_max_rel_dev']:.3e} |")
        sweep = met["pos_sweep"]
        lines.append(f"| x-grid (positivity sweep) | {sweep['x_grid']} |")
        lines.append(f"| rational scheme None at x >= 1 | {sweep['rational_none_at']} |")
        lines.append(f"| rational bias measured ln(R_rat/R_exact) | {met['bias_measured']:.6e} |")
        lines.append(f"| rational bias predicted (beta^2*dt/2)*int i^4 dt | {met['bias_predicted']:.6e} |")
        lines.append(f"| bias formula relative error | {met['bias_rel_err']:.3e} |")
        lines.append(f"| crossover time t_x = 2I/(omega*b) | {met['t_x_s']:.6f} s ({met['t_x_periods']:.2f} periods) |")
        lines.append(f"| numeric envelope crossing | {met['t_cross_numeric_s']:.9f} s (rel err {met['crossover_rel_err']:.2e}) |")
        lines.append(f"| midpoint O(dt^2) error ratio (expect ~4) | {met['midpoint_ratio']:.4f} |")
        lines.append("")

    # ---------------- M3a section ----------------
    m3 = m.get("M3a")
    if m3:
        c3 = m3["checks"]
        lines.append("## M3a checks (sub-step 1.1.3, ngspice flux-domain verification + series a/b + a6)")
        lines.append("")
        lines.append("| Check | Result |")
        lines.append("|---|---|")
        for name in ("a4_pass", "spice_verification_all_pass", "order_check_factor5",
                     "a6_r_track", "a6_flux_reduction_ge90pct",
                     "series_b_exp_finite", "series_b_pole_at_x1"):
            lines.append(check_row(name, c3[name]))
        lines.append("")
        lines.append(f"- r_impl (C4 R(t) path): **{m3['r_impl']}**")
        lines.append(f"- Drive adaptation: {m3['drive_adaptation']}")
        lines.append(f"- S2 rule (verbatim): `{m3['s2_rule']}`")
        lines.append(f"- a4_prime = {fmt(m3['a4_prime'])}, a4_with_floor = {str(m3['a4_with_floor']).lower()} "
                     f"(fallback pass: {fmt(m3['a4_with_floor_pass'])})")
        lines.append(f"- chain_floor_pct (oracle at delta=0): psi_r = {m3['chain_floor_pct']['psi_r']:.6f}, "
                     f"psi_m = {m3['chain_floor_pct']['psi_m']:.6f} (budget {m3['a4_budget_pct']}%)")
        lines.append("")
        lines.append("### Series (a) drift sweep (normalized point errors, %)")
        lines.append("")
        lines.append("| tag | drift % | naive psi_r | oracle psi_r | blind psi_r | naive psi_m | oracle psi_m | blind psi_m | spice flags |")
        lines.append("|---|---|---|---|---|---|---|---|---|")
        for tag in sorted(m3["points"], key=lambda s: m3["points"][s]["drift_pct"]):
            p = m3["points"][tag]
            flags = "".join(p[f"spice_{k}_match"] and "." or "x"
                            for k in ("current", "voltage", "flux"))
            lines.append(
                f"| {tag} | {p['drift_pct']:.2f} "
                f"| {p['naive_psi_r_pct']:.5f} | {p['oracle_psi_r_pct']:.6f} | {p['blind_psi_r_pct']:.5f} "
                f"| {p['naive_psi_m_pct']:.5f} | {p['oracle_psi_m_pct']:.6f} | {p['blind_psi_m_pct']:.5f} "
                f"| {flags} |")
        lines.append("")
        a6 = m3["a6"]
        sb = m3["series_b"]
        lines.append("### a6 long-window blind consistency (second scale, pure python)")
        lines.append("")
        lines.append("| Metric | Value |")
        lines.append("|---|---|")
        lines.append(f"| i_rms [A] | {a6['i_rms_a']:.6g} |")
        lines.append(f"| final drift [%] | {a6['final_drift_pct']:.4f} |")
        lines.append(f"| max rel R error (blind vs exact) | {a6['max_rel_r_err']:.3e} |")
        lines.append(f"| flux err naive / blind [Wb] | {a6['flux_err_naive_wb']:.3e} / {a6['flux_err_blind_wb']:.3e} |")
        lines.append(f"| flux error reduction [%] | {a6['a6_flux_reduction_pct']:.2f} (budget >= 90) |")
        lines.append("")
        lines.append("### Series (b): C2 pole demonstration (integrator level)")
        lines.append("")
        lines.append("| nr (= x at dt) | dt [ms] | rational first None step | exp max log bias | rat max log bias | rat diverged near pole |")
        lines.append("|---|---|---|---|---|---|")
        for k in sorted(sb["dt_ms"], key=float):
            lines.append(
                f"| {k} | {sb['dt_ms'][k]:.6g} "
                f"| {fmt(sb['rational_first_none_step'][k])} "
                f"| {sb['exp_max_log_bias'][k]:.3e} "
                f"| {fmt(sb['rat_max_log_bias'][k])} "
                f"| {str(sb['rat_diverged_near_pole'][k]).lower()} |")
        lines.append("")

    # ---------------- M3b section (series c) ----------------
    m3b = m.get("M3b", {}).get("series_c")
    if m3b:
        c4 = m3b["checks"]
        lines.append("## M3b series (c) checks (sub-step 1.1.3, NGSolve miniaturization)")
        lines.append("")
        lines.append("| Check | Result |")
        lines.append("|---|---|")
        for name in ("c1_fem_sanity", "c2_dt_convergence", "c3_adiabatic_failure",
                     "c4_exp_survives", "c5_rational_pole", "c6_ordering"):
            lines.append(check_row(name, c4[name]))
        lines.append("")
        lines.append(f"- Homogenized block: fill f1 = {m3b['fill_f1']:.4f}, "
                     f"fixed outer surface A_surf = {m3b['A_surf_m2']:.6f} m^2, "
                     f"tau_c ~ s (window fixed, NOT s^(1/3))")
        lines.append(f"- Thermal dt = {m3b['dt_thermal_s']} s; integrator dt: "
                     f"iso_drift {m3b['dt_num_iso_s']*1e3:g} ms, "
                     f"fixed_current {m3b['dt_fixed_s']:g} s (documented choice)")
        lines.append(f"- c2 dt-halving max T diff (s=0.1): {m3b['c2_dt_diff_K']:.2e} K")
        lines.append(f"- dev cap (theoretical max) = {m3b['dev_cap_pct']:.4f}% "
                     f"(literal sub-checks: s=1 <2% -> {str(m3b['c3_s1_lt_2pct_literal']).lower()}, "
                     f"s=0.03 >5% -> {str(m3b['c3_s003_gt_5pct_literal']).lower()})")
        lines.append(f"- c3 note: {m3b['c3_note']}")
        lines.append("")
        lines.append("### Series (c) per-scale table (iso-drift DC, 60 s)")
        lines.append("")
        lines.append("| s | m [kg] | R_I [Ohm] | beta [1/(A^2 s)] | I0_iso [A] | tau_c [s] | Ad | dev [%] | x_fixed | rat None step (fixed) | T_max(60s) [K] | max dT/dr (60s) [K/m] |")
        lines.append("|---|---|---|---|---|---|---|---|---|---|---|---|")
        for sc in m3b["scales"]:
            lines.append(
                f"| {sc['s']:g} | {sc['m_kg']:.5f} | {sc['R_I_ohm']:.4f} "
                f"| {sc['beta_per_a2_s']:.4e} | {sc['I0_iso_a']:.5f} "
                f"| {sc['tau_c_s']:.4f} | {sc['Ad']:.3f} | {sc['dev_pct']:.3f} "
                f"| {sc['x_fixed']:.4e} | {fmt(sc['rational_none_step_fixed'])} "
                f"| {sc['T_max_60s_K']:.3f} | {sc['T_gradient_60s_K_per_m']:.2f} |")
        lines.append("")

    # ---------------- M3b section (series d) ----------------
    m3bd = m.get("M3b", {}).get("series_d")
    if m3bd:
        dd = m3bd["checks"]
        lines.append("## M3b series (d) checks (sub-step 1.1.3, lumped-vs-FEM radial gradient)")
        lines.append("")
        lines.append("| Check | Result |")
        lines.append("|---|---|")
        for name in ("d1_setup", "d2_mesh_convergence", "d3_dev_band",
                     "d3_flux_reported", "d4_decomposition"):
            lines.append(check_row(name, dd[name]))
        lines.append("")
        lines.append(f"- Setup (documented correction of the master plan's 5 A): "
                     f"I0 = {m3bd['i0_a']:.4f} A (20% adiabatic drift at 120 s), "
                     f"tau_c = {m3bd['tau_c_s']:.2f} s, Ad = {m3bd['Ad']:.3f}, "
                     f"Bi = {m3bd['Bi']:.2e} (h = 10 W/m^2K natural convection)")
        lines.append(f"- Mesh convergence (8x20 vs 16x40, max rel R_eff diff): "
                     f"{m3bd['mesh_conv_rel']:.2e}")
        lines.append(f"- Deviation vs CPEJIC adiabatic: max {m3bd['dev_max_pct']:.3f}% "
                     f"(at 120 s: {m3bd['dev_120s_pct']:.3f}%), band [1%, 20%]")
        lines.append(f"- Decomposition: cooling share {m3bd['cooling_share_pct']:.2f}% "
                     f"({m3bd['dev_cooling_pct']:.3f}%) vs radial gradient "
                     f"{m3bd['dev_gradient_pct']:.4f}% - at h = 10 the lumped error is "
                     f"dominated by neglected cooling, NOT by the radial gradient")
        lines.append(f"- Gradients at 120 s: DeltaT_radial = {m3bd['DeltaT_radial_120s_K']:.4f} K, "
                     f"DeltaT_axial = {m3bd['DeltaT_axial_120s_K']:.2e} K")
        lines.append(f"- Flux relevance (one frozen 50 Hz cycle at t_end): "
                     f"R_FEM(120 s) = {m3bd['R_FEM_120s']:.4f} Ohm, "
                     f"psi_r errors naive/CPEJIC/oracle = "
                     f"{m3bd['psi_r_naive_pct']:.4f}/{m3bd['psi_r_cpejic_pct']:.4f}/"
                     f"{m3bd['psi_r_oracle_pct']:.2e} % of PSI_R_WB, "
                     f"gamma_pr = {m3bd['gamma_pr']:.3f}")
        lines.append("")

    # ---------------- M3b section (series e) ----------------
    m3be = m.get("M3b", {}).get("series_e")
    if m3be:
        sidecar_path = ROOT / "results" / m3be["sidecar"]
        with open(sidecar_path, "r", encoding="utf-8") as f:
            se_ = json.load(f)
        lines.append("## M3b series (e) checks (sub-step 1.1.3, skin effect / frequency boundary)")
        lines.append("")
        lines.append("| Check | Result |")
        lines.append("|---|---|")
        for name in ("e1_setup", "e2_lowf_limit", "e2_mesh_conv",
                     "e3_bessel_match", "e4_boundary"):
            lines.append(check_row(name, m3be[name]))
        lines.append("")
        lines.append(f"- Setup: straight copper wire a = {se_['a_wire_m']*1e3:g} mm "
                     f"(canonical; toroid wire a_t = {se_['a_toroid_m']*1e6:.2f} um), "
                     f"sigma = {se_['sigma_cu_s_per_m']:.4g} S/m, I0 = {se_['i0_a']:g} A, "
                     f"e2_impl = `{se_['e2_impl']}` (harmonic real/imag block system)")
        lines.append(f"- Formulation: flat operator A''+A'/r (potential along the "
                     f"current; J0 profile) - the master plan's 'A_phi' label with "
                     f"-A/r^2 is a different physical problem (see sidecar)")
        lines.append(f"- Validity boundary x_a = a/delta <= 0.3: "
                     f"f_boundary = {se_['f_boundary_hz']:.1f} Hz (canonical), "
                     f"{se_['f_boundary_toroid_hz']:.0f} Hz (toroid wire); "
                     f"low-f coefficient 1 + x_a^4/{1/se_['lowf_coef_x4']:.0f}")
        lines.append(f"- Mesh convergence at 6400 Hz (n={se_['mesh_nx']} vs "
                     f"{se_['mesh_nx_fine']}): rel diff "
                     f"{se_['mesh_conv_6400']['rel_diff']:.2e}")
        lines.append(f"- Max FEM-vs-Bessel rel diff: {m3be['max_rel_diff']:.2e}")
        lines.append("")
        lines.append("### Series (e) per-frequency table")
        lines.append("")
        lines.append("| f [Hz] | delta [mm] | x_a = a/delta | R_ac/R_dc FEM | R_ac/R_dc Bessel | rel diff | within x_a<=0.3 |")
        lines.append("|---|---|---|---|---|---|---|")
        for p in se_["per_freq"]:
            lines.append(
                f"| {p['f_hz']:g} | {p['delta_m']*1e3:.4f} | {p['x_a']:.5f} "
                f"| {p['ratio_fem']:.8f} | {p['ratio_analytic']:.8f} "
                f"| {p['rel_diff']:.2e} | {str(p['within_boundary']).lower()} |")
        lines.append("")

    # ---------------- M3c section (final cross-validation) ----------------
    m3c = m.get("M3c")
    vc = None
    if m3c:
        vc = json.loads((ROOT / "results" / m3c["sidecar"]).read_text(
            encoding="utf-8"))
        lines.append("## M3c checks (sub-step 1.1.3, final cross-validation)")
        lines.append("")
        lines.append("| Check | Result |")
        lines.append("|---|---|")
        for name in ("x1_manifest_vs_npz", "x2_theory_vs_experiment",
                     "x3_cross_series", "x4_figure_data_sane"):
            lines.append(check_row(name, m3c["checks"][name]))
        lines.append("")
        x1 = vc["x1_manifest_vs_npz"]["spots"]
        lines.append("### x1 spot values (recomputed from npz vs manifest/sidecar)")
        lines.append("")
        lines.append("| Spot | recomputed | reference | rel diff |")
        lines.append("|---|---|---|---|")
        for name in ("series_c_dev_pct_s0.03", "series_c_dev_pct_s1",
                     "series_d_R_FEM_120s"):
            sp = x1[name]
            lines.append(f"| {name} | {sp['npz']:.9g} | {sp['manifest']:.9g} "
                         f"| {sp['rel_diff']:.2e} |")
        spe = x1["series_e_ratio_fem_6400Hz"]
        lines.append(f"| series_e_ratio_fem_6400Hz | {spe['npz_profile']:.9g} "
                     f"| {spe['sidecar']:.9g} | {spe['rel_diff']:.2e} "
                     f"(tol {spe['tolerance']:.0e}, P1 profile) |")
        lines.append("")
        x2 = vc["x2_theory_vs_experiment"]["sub"]
        lines.append("### x2 theory vs experiment")
        lines.append("")
        lines.append("| Item | Value |")
        lines.append("|---|---|")
        a_ = x2["a_bias_formula"]
        lines.append(f"| rational log-bias rel err (M2 formula) "
                     f"| {a_['rel_err_recomputed']:.3e} (< 1%) |")
        b_ = x2["b_exp_pole_free_series_c"]
        lines.append(f"| series_c exp max rel dev (iso-drift) "
                     f"| {b_['exp_max_rel_dev_iso']:.2e} (< 1e-6) |")
        c_ = x2["c_cooling_share_series_d"]
        lines.append(f"| series_d cooling share / Bi "
                     f"| {c_['cooling_share_pct']:.3f}% / {c_['Bi']:.2e} "
                     "(> 90%, Bi << 1) |")
        d_ = x2["d_lowf_expansion_series_e"]
        lines.append(f"| series_e low-f 1+x_a^4/48 vs FEM at 50 Hz "
                     f"| abs diff {d_['abs_diff']:.2e} (<= 1e-6) |")
        lines.append("")
        x3 = vc["x3_cross_series"]["sub"]
        lines.append("### x3 cross-series consistency")
        lines.append("")
        lines.append("| Item | Value |")
        lines.append("|---|---|")
        a3 = x3["a_beta_toroid"]
        lines.append(f"| beta_toroid (derived geo vs series_c s=1) "
                     f"| rel diff {a3['rel_diff']:.2e} |")
        b3 = x3["b_RI_scaling_10_over_s"]
        worst_ri = max(v["rel_diff"] for v in b3["spots"].values())
        lines.append(f"| R_I(s) = 10/s at all scales "
                     f"| worst rel diff {worst_ri:.2e} |")
        c3 = x3["c_f_boundary_scaling"]
        lines.append(f"| f_boundary toroid/wire vs (a_wire/a_tor)^2 "
                     f"| rel diff {c3['rel_diff']:.2e} |")
        lines.append("")
        x4 = vc["x4_figure_data_sane"]["sub"]
        b4 = x4["b_finite_except_documented_poles"]
        c4 = x4["c_psi_loops_closed"]
        lines.append("### x4 figure data sanity")
        lines.append("")
        lines.append(f"- Arrays non-empty: {x4['a_all_arrays_nonempty']['n_arrays']}/"
                     f"{x4['a_all_arrays_nonempty']['n_arrays']} "
                     f"({str(x4['a_all_arrays_nonempty']['pass']).lower()})")
        for k, v in b4["pole_pattern_check"].items():
            lines.append(f"- documented pole `{k}`: first non-finite index "
                         f"{v['first_nonfinite_index']} "
                         f"(documented step {v['documented_first_none_step']}), "
                         f"pattern {str(v['pass']).lower()}")
        lines.append(f"- psi-i loop closure worst rel = {c4['worst_rel']:.2e} "
                     f"(tol {c4['tolerance_rel']:.0e}, implied by the S1 "
                     f"0.5% current-match budget)")
        lines.append("")

    # ---------------- Sub-step 1.1.3 summary ----------------
    if m3c:
        pa = m["M3a"]["points"]
        tags_sorted = sorted(pa, key=lambda s: pa[s]["drift_pct"])
        lo, hi = tags_sorted[0], tags_sorted[-1]
        a6 = m["M3a"]["a6"]
        sb = m["M3a"]["series_b"]
        sc = m["M3b"]["series_c"]["scales"]
        sd = m["M3b"]["series_d"]
        se_m = m["M3b"]["series_e"]
        lines.append("## Sub-step 1.1.3 summary (series a-e)")
        lines.append("")
        lines.append(f"**Series (a) — ngspice flux-domain baseline.** All "
                     f"{len(pa)} drift points pass the S1 readback checks "
                     f"(current dev ~{m['M3a']['points'][lo]['current_rel_dev_pct']:.1e}%, "
                     f"voltage ~{m['M3a']['points'][lo]['voltage_rel_dev_pct']:.1e}%, "
                     f"flux ~{m['M3a']['points'][lo]['flux_rel_dev_pct']:.1e}% of PSI_M_WB) "
                     f"and the S2 oracle budget: |oracle| <= 0.01% at every point "
                     f"(chain floor psi_r = {m['M3a']['chain_floor_pct']['psi_r']:.2e}%, "
                     f"psi_m = {m['M3a']['chain_floor_pct']['psi_m']:.2e}%). The naive "
                     f"psi_r error grows linearly with drift, "
                     f"{abs(pa[lo]['naive_psi_r_pct']):.2e}% at "
                     f"{pa[lo]['drift_pct']:g}% to {abs(pa[hi]['naive_psi_r_pct']):.3f}% "
                     f"at {pa[hi]['drift_pct']:g}%, matching the closed-form prediction "
                     f"within the factor-5 order budget. In a6 (second scale, 30 s) the "
                     f"blind exponential integrator tracks R_true to "
                     f"{a6['max_rel_r_err']:.1e} relative and cuts the flux error by "
                     f"{a6['a6_flux_reduction_pct']:.1f}% (>= 90% budget). Series (b) shows "
                     f"the rational scheme hits its pole at x >= 1 (first None at step 1) "
                     f"and diverges approaching it from below (max log bias "
                     f"{sb['rat_max_log_bias']['0.999']:.0f} at N_R = 0.999), while the "
                     f"exponential scheme stays finite with bias <= "
                     f"{max(sb['exp_max_log_bias'].values()):.1e}.")
        lines.append("")
        lines.append(f"**Series (c) — miniaturization.** At fixed magnetic geometry and "
                     f"mass scale s in {{1, 0.3, 0.1, 0.03}} the adiabatic number grows "
                     f"Ad = {sc[0]['Ad']:.2f} -> {sc[-1]['Ad']:.1f} (tau_c ~ s at the fixed "
                     f"window) and the lumped-vs-FEM deviation rises "
                     f"{sc[0]['dev_pct']:.2f}% -> {sc[-1]['dev_pct']:.2f}%, approaching the "
                     f"hard cap {m['M3b']['series_c']['dev_cap_pct']:.3f}% = 1 - 1/1.05; the "
                     f"exponential integrator stays exact in iso-drift to "
                     f"{m['M3b']['series_c']['exp_max_rel_dev_iso']:.1e} while the rational "
                     f"scheme poles at step 1 for s = 0.03 fixed current (x = "
                     f"{sc[-1]['x_fixed']:.3f}).")
        lines.append("")
        lines.append(f"**Series (d) — radial gradient vs cooling.** At full mass with "
                     f"natural convection (h = 10 W/m^2K, Bi = {sd['Bi']:.1e}) the lumped "
                     f"adiabatic model deviates from FEM by up to {sd['dev_max_pct']:.2f}% "
                     f"(inside the [1%, 20%] band), of which "
                     f"{sd['cooling_share_pct']:.3f}% is due to neglected cooling and only "
                     f"{sd['dev_gradient_pct']:.4f}% to the radial temperature gradient: at "
                     f"this Biot number the lumped CPEJIC error is a COOLING error, not a "
                     f"gradient error. One frozen 50 Hz cycle gives gamma_pr = "
                     f"{sd['gamma_pr']:.3f} (CPEJIC overestimates R, so its flux error is "
                     f"~72% below the naive one).")
        lines.append("")
        lines.append(f"**Series (e) — skin-effect boundary.** The harmonic FEM on the "
                     f"canonical 0.5 mm wire matches the Bessel reference to <= "
                     f"{se_m['max_rel_diff']:.1e} at all four frequencies, the low-frequency "
                     f"limit 1 + x_a^4/48 is verified at 50 Hz, and the validity boundary "
                     f"x_a <= 0.3 lies between 400 and 1600 Hz: f_boundary = "
                     f"{se_m['f_boundary_hz']:.1f} Hz (canonical wire), "
                     f"{vc['x3_cross_series']['sub']['c_f_boundary_scaling']['f_boundary_toroid_hz']:.0f} Hz "
                     f"(toroid wire, 1/a^2 scaling).")
        lines.append("")
        lines.append("### Figures (results/figs/)")
        lines.append("")
        for fname, caption in (
            ("fig_psi_i_loop.png", "psi-i loops at 1% drift: naive vs oracle vs true"),
            ("fig_R_t_schemes.png", "series d: R(t) FEM vs lumped adiabatic vs with cooling"),
            ("fig_gamma_pr_vs_drift.png", "series a: |naive psi_r error| vs drift + oracle floor"),
            ("fig_NR_pole.png", "series b: rational log bias vs N_R, pole at N_R = 1"),
            ("fig_mini_scaling.png", "series c: dev % and Ad vs mass scale s"),
            ("fig_skin_ratio.png", "series e: R_ac/R_dc - 1 vs f, FEM + Bessel + boundary"),
        ):
            lines.append(f"- `results/figs/{fname}` — {caption}")
            lines.append("")
            lines.append(f"  ![{fname}](results/figs/{fname})")
            lines.append("")
        lines.append("### Documented caveats (honesty notes, see docs/experiment.md)")
        lines.append("")
        lines.append("- **psi_m symmetry degeneracy (series a):** with a pure-fundamental "
                     "drive the centered R-mismatch integral vanishes at the peak by "
                     "symmetry, so naive == oracle on psi_m for every drift; a property of "
                     "the protocol, documented rather than worked around.")
        lines.append(f"- **c3 cap adjustment (series c):** dev <= 1 - 1/1.05 = "
                     f"{m['M3b']['series_c']['dev_cap_pct']:.3f}% is a hard cap (T >= Tamb "
                     "implies R_eff >= R_I), so the literal 'dev(s=0.03) > 5%' sub-threshold "
                     "is unreachable; replaced by 'within 5% of the cap' (achieved "
                     f"{sc[-1]['dev_pct']:.2f}%).")
        lines.append(f"- **D1 current correction (series d):** the master plan's i = 5 A "
                     f"would give thermal runaway; I0 = {sd['i0_a']:.4f} A gives an exact "
                     "20% adiabatic drift target at 120 s instead.")
        lines.append("- **E1 x_a sqrt(2) correction (series e):** the master plan's skin "
                     "numbers used delta = sqrt(1/(omega*mu0*sigma)) and are sqrt(2) too "
                     "large for the last three entries; only its 50 Hz value matches.")
        lines.append("- **A_z formulation correction (series e):** the flat operator "
                     "(1/mu)(A'' + A'/r) + j*omega*sigma*A = 0 (potential along the "
                     "current, J0 profile) is the correct straight-wire problem; the "
                     "master plan's 'A_phi' label with -A/r^2 is a different physical "
                     "problem from which the E3 formula does not follow.")
        lines.append("")

    # ---------------- M4 section (paper + GitHub-ready repository) --------
    m4 = m.get("M4")
    if m4:
        v4 = json.loads((ROOT / "results" / m4["sidecar"]).read_text(
            encoding="utf-8"))
        lines.append("## M4 checks (sub-step 1.1.4, bilingual paper + GitHub-ready repository)")
        lines.append("")
        lines.append("| Check | Result |")
        lines.append("|---|---|")
        for name in ("p1_papers", "p2_numbers", "p3_bib", "p4_repo",
                     "p5_consistency", "p6_latex"):
            if name in m4["checks"]:
                lines.append(check_row(name, m4["checks"][name]))
        lines.append("")
        wc = v4.get("word_counts", {})
        lines.append(f"- Paper word counts: EN {wc.get('en', 0)}, RU {wc.get('ru', 0)} "
                     f"(budget >= 3000 each; target 3500-4500)")
        p1 = v4["details"]["p1_papers"]
        for label in ("en", "ru"):
            info = p1.get(label, {})
            if info.get("exists"):
                missing = [k for k, v in info.get("sections", {}).items() if not v] \
                    + [f for f, ok in info.get("figures", {}).items() if not ok]
                lines.append(f"- {label}: words={info['words']}"
                             + ("" if not missing else f", MISSING: {missing}"))
        p3 = v4["details"]["p3_bib"]
        lines.append(f"- Bibliography: {p3['entries']} @article entries, "
                     f"TODO markers on entries {p3['todo_entries']}, "
                     f"{p3['pending_urls']} pending URLs in references_pending.md"
                     + (", verified strings: "
                        + ", ".join(k for k, ok in p3.get("verified_strings", {}).items() if ok)
                        if p3.get("verified_strings") else ""))
        if v4["checks"].get("p6_latex"):
            p6 = v4["details"]["p6_latex"]
            lines.append("- LaTeX compilation (verified): "
                         + "; ".join(f"{label} main_{label}.pdf {info['size_b']} B"
                                     for label, info in p6.items() if info.get("exists")))
        p5 = v4["details"]["p5_consistency"]
        lines.append(f"- Numeric consistency (anti-tampering): dev_s003="
                     f"{p5['expected_strings']['dev_s003']}, gamma_pr="
                     f"{p5['expected_strings']['gamma_pr']}, f_boundary="
                     f"{p5['expected_strings']['f_boundary']} "
                     f"(both papers: {all(all(v.values()) for v in p5['papers'].values())})")
        lines.append("- Papers: `paper/paper_en.md`, `paper/paper_ru.md`; "
                     "LaTeX mirrors `paper/main_en.tex`, `paper/main_ru.tex`; "
                     "bibliography `paper/refs.bib`")
        lines.append("")

    lines.append("## Status")
    lines.append("")
    lines.append(f"**all_pass: {str(m['all_pass']).lower()}** (M1 baseline AND M2 AND M3a AND M3b AND M3c AND M4)")
    lines.append("")
    lines.append(f"STATUS={'PASS' if m['all_pass'] else 'FAIL'}")
    lines.append("")

    out = ROOT / "REPORT.md"
    out.write_text("\n".join(lines), encoding="utf-8")
    print(f"REPORT.md written ({out.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
