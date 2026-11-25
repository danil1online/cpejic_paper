#!/usr/bin/env python3
"""Generate REPORT.md solely from results/manifest.json (M1 + M2)."""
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
    lines.append("# REPORT — Milestone M2 (sub-step 1.1.2), includes M1 baseline")
    lines.append("")
    lines.append("Generated solely from `results/manifest.json`.")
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
        "(placeholder; identified in sub-step 1.1.3) |"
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

    lines.append("## Status")
    lines.append("")
    lines.append(f"**all_pass: {str(m['all_pass']).lower()}** (M1 baseline AND M2 checks)")
    lines.append("")
    lines.append(f"STATUS={'PASS' if m['all_pass'] else 'FAIL'}")
    lines.append("")

    out = ROOT / "REPORT.md"
    out.write_text("\n".join(lines), encoding="utf-8")
    print(f"REPORT.md written ({out.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
