#!/usr/bin/env python3
"""Milestone manifest builder (M1 1.1.1, M2 1.1.2, M3a 1.1.3).

Reads src/instance.py, validates the canonical method names and frozen
problem constants (M1 checks), runs the numerical verification of
docs/theory.md (M2 checks) and the full unit test suite, runs the M3a
verification pipeline (ngspice flux-domain verification + series a/b + a6,
see scripts/verify_m3a.py), and writes results/manifest.json as strict RFC
8259 JSON (allow_nan=False). M1 keys are kept intact; M2 results live under
"M2_1_1_2", M3a under "M3_1_1_3". Overall all_pass = M1 AND M2 AND M3a.
Appends milestone state to STATUS.log.

Exit code: 0 iff all checks pass.
"""
import json
import math
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np  # noqa: E402

from src import instance as inst  # noqa: E402
import verify_theory  # noqa: E402
import verify_m3a  # noqa: E402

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


def m1_checks():
    """M1 validation: canonical names, frozen constants, beta recomputation."""
    names_match = all(
        getattr(inst, key, None) == value for key, value in CANONICAL_NAMES.items()
    )
    constants_frozen = True
    for key, expected in EXPECTED_CONSTANTS.items():
        if getattr(inst, key, "<missing>") != expected:
            constants_frozen = False
    beta_expected = 0.00393 * 24.5 / (385.0 * 0.027)
    beta_actual = inst.BETA_PER_A2_S
    beta_value = (
        isinstance(beta_actual, float)
        and math.isfinite(beta_actual)
        and abs(beta_actual - beta_expected) <= 1e-12 * abs(beta_expected)
    )
    return {
        "names_match": names_match,
        "constants_frozen": constants_frozen,
        "beta_value": beta_value,
    }


def main():
    m1 = m1_checks()

    # M2: theory verification (docs/theory.md) + full unit test suite.
    m2_payload = verify_theory.run_checks()
    proc = subprocess.run(
        [sys.executable, "-m", "unittest", "discover", "tests"],
        cwd=ROOT,
        capture_output=True,
        text=True,
    )
    tests_pass = proc.returncode == 0
    if not tests_pass:
        sys.stderr.write(proc.stdout[-4000:] + "\n" + proc.stderr[-4000:] + "\n")
    m2_payload["checks"]["tests_pass"] = tests_pass
    m2_all = bool(all(m2_payload["checks"].values()))
    m2_payload["all_pass"] = m2_all

    # M3a: ngspice flux-domain verification + series (a), a6, series (b).
    m3_payload, npz_arrays = verify_m3a.run_all(ROOT / "results" / "work" / "m3a")
    np.savez_compressed(ROOT / "results" / "trajectories_m3a.npz", **npz_arrays)
    m3_all = bool(m3_payload["all_pass"])

    manifest = {
        "milestone": "M1_1.1.1",
        "current_milestone": "M3_1.1.3",
        "method_name_ru": inst.METHOD_NAME_RU,
        "method_name_en": inst.METHOD_NAME_EN,
        "method_abbr_en": inst.METHOD_ABBR_EN,
        "method_abbr_ru": inst.METHOD_ABBR_RU,
        "constants": {key: getattr(inst, key) for key in EXPECTED_CONSTANTS},
        "beta_per_a2_s": inst.BETA_PER_A2_S,
        "checks": dict(m1),
        "M2_1_1_2": m2_payload,
        "M3_1_1_3": m3_payload,
    }

    # Strict JSON: no NaN/Inf anywhere in the payload (written with allow_nan=False).
    json_strict = payload_is_finite(manifest)
    manifest["checks"]["json_strict"] = json_strict
    m1_all = bool(all(m1.values()) and json_strict)
    all_pass = bool(m1_all and m2_all and m3_all)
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
        f.write(f"M2_1.1.2 theory verification (via manifest): all_pass={str(m2_all).lower()}\n")
        f.write("M3_1.1.3 ngspice flux-domain verification + series a,b + a6: "
                f"all_pass={str(m3_all).lower()} r_impl={m3_payload['r_impl']} "
                f"chain_floor_pct={m3_payload['chain_floor_pct']}\n")
        f.write("M3a done\n")
        f.write(f"STATUS={'PASS' if all_pass else 'FAIL'}\n")

    print(json.dumps(
        {"milestone": "M3_1.1.3", "m1_all": m1_all, "m2_all": m2_all,
         "m3_all": m3_all, "all_pass": all_pass},
        ensure_ascii=False))
    return 0 if all_pass else 1


if __name__ == "__main__":
    sys.exit(main())
