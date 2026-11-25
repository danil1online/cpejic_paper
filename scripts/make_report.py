#!/usr/bin/env python3
"""Generate REPORT.md solely from results/manifest.json (milestone M1)."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def fmt(value):
    if value is None:
        return "null"
    return repr(value)


def main():
    with open(ROOT / "results" / "manifest.json", "r", encoding="utf-8") as f:
        m = json.load(f)

    checks = m["checks"]
    lines = []
    lines.append("# REPORT — Milestone M1 (sub-step 1.1.1)")
    lines.append("")
    lines.append("Generated solely from `results/manifest.json`.")
    lines.append("")
    lines.append(f"- Milestone: `{m['milestone']}`")
    lines.append(f"- Method (EN): {m['method_name_en']}")
    lines.append(f"- Method (RU): {m['method_name_ru']}")
    lines.append(f"- Abbreviations: EN `{m['method_abbr_en']}`, RU `{m['method_abbr_ru']}`")
    lines.append("")
    lines.append("## Validation checks")
    lines.append("")
    lines.append("| Check | Result |")
    lines.append("|---|---|")
    for name in ("names_match", "constants_frozen", "beta_value", "tests_pass", "json_strict"):
        lines.append(f"| {name} | {'PASS' if checks[name] else 'FAIL'} |")
    lines.append("")
    lines.append(f"**all_pass: {str(m['all_pass']).lower()}**")
    lines.append("")
    lines.append("## Frozen constants (from manifest)")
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
    lines.append("## Status")
    lines.append("")
    lines.append(f"STATUS={'PASS' if m['all_pass'] else 'FAIL'}")
    lines.append("")

    out = ROOT / "REPORT.md"
    out.write_text("\n".join(lines), encoding="utf-8")
    print(f"REPORT.md written ({out.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
