#!/usr/bin/env python3
"""Milestone M1 (sub-step 1.1.1) manifest builder.

Reads src/instance.py, validates the canonical method names and the frozen
problem constants, re-checks the derived thermal parameter beta against an
independent recomputation, runs the unit test suite, and writes
results/manifest.json as strict RFC 8259 JSON (allow_nan=False). Appends the
milestone state to STATUS.log.

Exit code: 0 iff all checks pass.
"""
import json
import math
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src import instance as inst  # noqa: E402

CANONICAL_NAMES = {
    "METHOD_NAME_RU": "Причинный параметрический метод экспоненциальной компенсации температурного дрейфа сопротивления обмотки (метод экспоненциального джоулева интегратора, ЭДжИ)",
    "METHOD_NAME_EN": "Causal Parametric Exponential Joule-Integral Compensation (CPEJIC)",
    "METHOD_ABBR_EN": "CPEJIC",
    "METHOD_ABBR_RU": "ЭДжИ",
}

EXPECTED_CONSTANTS = {
    "W_TURNS": 196,
    "R_I_OHM": 10.0,
    "L_MAX_H": 1.148,
    "PSI_R_WB": 0.00417,
    "PSI_M_WB": 0.00794,
    "W2_TURNS": 950,
    "R2_I_OHM": 24.5,
    "CORE_AREA_M2": 127e-6,
    "CORE_PATH_M": 0.056,
    "M_CU_KG": 0.027,
    "C_CU_J_PER_KG_K": 385.0,
    "ALPHA_CU_PER_K": 0.00393,
    "T_REF_K": 293.0,
    "LEGACY_DRIFT_SWEEP_PCT": [0.03, 0.05, 0.1, 0.3, 1.0, 3.0, 5.0],
    "BETA_TOROID": None,
}


def payload_is_finite(obj):
    """True iff no NaN/Inf value occurs anywhere in the JSON payload."""
    if obj is None or isinstance(obj, (bool, str)):
        return True
    if isinstance(obj, (int, float)):
        return math.isfinite(obj)
    if isinstance(obj, dict):
        return all(payload_is_finite(v) for v in obj.values())
    if isinstance(obj, (list, tuple)):
        return all(payload_is_finite(v) for v in obj)
    return False


def main():
    # Check 1: exact string equality of canonical names.
    names_match = all(
        getattr(inst, key, None) == value for key, value in CANONICAL_NAMES.items()
    )

    # Check 2: all numeric constants equal the expected literal values.
    constants_frozen = True
    for key, expected in EXPECTED_CONSTANTS.items():
        if getattr(inst, key, "<missing>") != expected:
            constants_frozen = False

    # Check 3: beta within 1e-12 relative of an independent recomputation.
    beta_expected = 0.00393 * 24.5 / (385.0 * 0.027)
    beta_actual = inst.BETA_PER_A2_S
    beta_value = (
        isinstance(beta_actual, float)
        and math.isfinite(beta_actual)
        and abs(beta_actual - beta_expected) <= 1e-12 * abs(beta_expected)
    )

    # Check 4: unit test suite.
    proc = subprocess.run(
        [sys.executable, "-m", "unittest", "discover", "tests"],
        cwd=ROOT,
        capture_output=True,
        text=True,
    )
    tests_pass = proc.returncode == 0
    if not tests_pass:
        sys.stderr.write(proc.stdout[-4000:] + "\n" + proc.stderr[-4000:] + "\n")

    manifest = {
        "milestone": "M1_1.1.1",
        "method_name_ru": inst.METHOD_NAME_RU,
        "method_name_en": inst.METHOD_NAME_EN,
        "method_abbr_en": inst.METHOD_ABBR_EN,
        "method_abbr_ru": inst.METHOD_ABBR_RU,
        "constants": {key: getattr(inst, key) for key in EXPECTED_CONSTANTS},
        "beta_per_a2_s": beta_actual,
        "checks": {
            "names_match": names_match,
            "constants_frozen": constants_frozen,
            "beta_value": beta_value,
            "tests_pass": tests_pass,
            "json_strict": False,
        },
    }

    # Check 5: strict JSON — no NaN/Inf in the payload, written with allow_nan=False.
    json_strict = payload_is_finite(manifest)
    manifest["checks"]["json_strict"] = json_strict
    all_pass = bool(
        names_match and constants_frozen and beta_value and tests_pass and json_strict
    )
    manifest["all_pass"] = all_pass

    out_path = ROOT / "results" / "manifest.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(manifest, f, ensure_ascii=False, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")

    # Strict round-trip verification (RFC 8259).
    with open(out_path, "r", encoding="utf-8") as f:
        raw = f.read()
    if "NaN" in raw or "Infinity" in raw:
        raise RuntimeError("manifest contains NaN/Inf tokens")
    json.loads(raw)

    with open(ROOT / "STATUS.log", "a", encoding="utf-8") as f:
        f.write(f"M1_1.1.1 naming validation: all_pass={str(all_pass).lower()}\n")
        f.write("M1 done\n")
        f.write(f"STATUS={'PASS' if all_pass else 'FAIL'}\n")

    print(json.dumps({"milestone": "M1_1.1.1", "all_pass": all_pass,
                      "checks": manifest["checks"]}, ensure_ascii=False))
    return 0 if all_pass else 1


if __name__ == "__main__":
    sys.exit(main())
