#!/usr/bin/env python3
"""Milestone manifest builder (M1 1.1.1, M2 1.1.2, M3a/M3b/M3c 1.1.3, M4 1.1.4).

Reads src/instance.py, validates the canonical method names and frozen
problem constants (M1 checks), runs the numerical verification of
docs/theory.md (M2 checks) and the full unit test suite, runs the M3a
verification pipeline (ngspice flux-domain verification + series a/b + a6,
see scripts/verify_m3a.py) and the M3b NGSolve pipelines: series-(c)
miniaturization (scripts/verify_m3b_c.py), series-(d) radial gradient
(scripts/verify_m3b_d.py) and series-(e) skin effect / frequency boundary
(scripts/verify_m3b_e.py, with the results/series_e.json sidecar), runs the
M3c final cross-validation (scripts/cross_validate_m3c.py: manifest-vs-npz
spot values, theory-vs-experiment, cross-series consistency, figure-data
sanity; full detail in the results/m3c_validation.json sidecar) and runs the
M4 paper + repository verification (scripts/verify_m4.py, sub-step 1.1.4;
full detail in the results/m4_paper_repo.json sidecar) before writing
results/manifest.json as strict RFC
8259 JSON (allow_nan=False). M1 keys are kept intact; M2 results live under
"M2_1_1_2", M3a under "M3a", M3b series c/d/e under "M3b.series_c"/
"M3b.series_d"/"M3b.series_e", M3c under "M3c", M4 under "M4". Overall
all_pass = M1 AND M2 AND M3a AND M3b AND M3c AND M4.

Manifest budget: the file must stay under 15 KB (15360 B). The small M3c
and M4 keys are therefore serialized on a single line with compact check
names; all numeric cross-validation detail lives in
results/m3c_validation.json and results/m4_paper_repo.json.

Appends milestone state to STATUS.log.

Exit code: 0 iff all checks pass.
"""
import json
import math
import os
import subprocess
import sys
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"       # bitwise reproducibility
os.environ["OPENBLAS_NUM_THREADS"] = "1"

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np  # noqa: E402

from src import instance as inst  # noqa: E402
import cross_validate_m3c  # noqa: E402
import verify_theory  # noqa: E402
import verify_m3a  # noqa: E402
import verify_m3b_c  # noqa: E402
import verify_m3b_d  # noqa: E402
import verify_m3b_e  # noqa: E402
import verify_m4  # noqa: E402

MANIFEST_HARD_LIMIT_B = 15 * 1024   # 15 KB manifest budget


def compact_m3c_block(text, m3c):
    """Fold the multi-line M3c block onto a single line (manifest budget).

    The M3c key is tiny by design (booleans + figure count + sidecar name);
    writing it on one line saves ~70 B so the manifest stays under the
    15 KB hard limit. All numeric detail lives in m3c_validation.json.
    """
    lines = text.split("\n")
    i0 = next(i for i, l in enumerate(lines) if l.startswith('  "M3c":'))
    depth = 0
    i1 = None
    for i in range(i0, len(lines)):
        depth += lines[i].count("{") - lines[i].count("}")
        if depth == 0:
            i1 = i
            break
    tail = "," if lines[i1].rstrip().endswith(",") else ""
    one = ("  \"M3c\": "
           + json.dumps(m3c, ensure_ascii=False, sort_keys=True,
                        separators=(", ", ": "))
           + tail)
    lines[i0:i1 + 1] = [one]
    return "\n".join(lines)


def compact_key_block(text, key, payload):
    """Fold a top-level manifest key's block onto a single line (budget).

    Generic version of compact_m3c_block, used for the tiny M4 key
    (booleans + sidecar name); all detail lives in the sidecar file.
    """
    lines = text.split("\n")
    i0 = next(i for i, l in enumerate(lines) if l.startswith(f'  "{key}":'))
    depth = 0
    i1 = None
    for i in range(i0, len(lines)):
        depth += lines[i].count("{") - lines[i].count("}")
        if depth == 0:
            i1 = i
            break
    tail = "," if lines[i1].rstrip().endswith(",") else ""
    one = (f'  "{key}": '
           + json.dumps(payload, ensure_ascii=False, sort_keys=True,
                        separators=(", ", ": "))
           + tail)
    lines[i0:i1 + 1] = [one]
    return "\n".join(lines)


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

    # M3b: series (c) NGSolve miniaturization (future d/e extend this key).
    m3b_payload, npz_b = verify_m3b_c.run_all()
    np.savez_compressed(ROOT / "results" / "trajectories_m3b_c.npz", **npz_b)
    m3b_all = bool(m3b_payload["all_pass"])

    # M3b series (d): lumped-vs-FEM radial gradient at full mass.
    m3bd_payload, npz_bd = verify_m3b_d.run_all()
    np.savez_compressed(ROOT / "results" / "trajectories_m3b_d.npz", **npz_bd)
    m3bd_all = bool(m3bd_payload["all_pass"])

    # M3b series (e): skin effect / frequency validity boundary.
    m3be_payload, sidecar_e, npz_be = verify_m3b_e.run_all()
    verify_m3b_e.write_outputs(m3be_payload, sidecar_e, npz_be)
    m3be_flags = ("e1_setup", "e2_lowf_limit", "e2_mesh_conv",
                  "e3_bessel_match", "e4_boundary")
    m3be_all = bool(all(m3be_payload[k] for k in m3be_flags))

    manifest = {
        "milestone": "M1_1.1.1",
        "current_milestone": "M3c",
        "method_name_ru": inst.METHOD_NAME_RU,
        "method_name_en": inst.METHOD_NAME_EN,
        "method_abbr_en": inst.METHOD_ABBR_EN,
        "method_abbr_ru": inst.METHOD_ABBR_RU,
        "constants": {key: getattr(inst, key) for key in EXPECTED_CONSTANTS},
        "beta_per_a2_s": inst.BETA_PER_A2_S,
        "checks": dict(m1),
        "M2_1_1_2": m2_payload,
        "M3a": m3_payload,
        "M3b": {"series_c": m3b_payload, "series_d": m3bd_payload,
                "series_e": m3be_payload},
    }

    # M3c (additive): final cross-validation; full numeric detail goes to
    # the results/m3c_validation.json sidecar, only a tiny key to here.
    m3c_payload = cross_validate_m3c.run_all()
    m3c_own_all = bool(all(m3c_payload["checks"].values()))
    manifest["M3c"] = {
        "all_pass": m3c_own_all,
        "checks": dict(m3c_payload["checks"]),
        "figures": 6,
        "sidecar": "m3c_validation.json",
    }

    # M4 (additive): bilingual paper + GitHub-ready repository verification;
    # full detail in the results/m4_paper_repo.json sidecar. No experiments
    # are re-run here: verify_m4 reads papers/repo files and the existing
    # manifest/sidecars only.
    m4_payload = verify_m4.run_all()
    m4_own_all = bool(m4_payload["all_pass"])
    manifest["M4"] = {
        "all_pass": m4_own_all,
        "checks": dict(m4_payload["checks"]),
        "sidecar": "m4_paper_repo.json",
    }
    manifest["current_milestone"] = "M4"

    # Strict JSON: no NaN/Inf anywhere in the payload (written with allow_nan=False).
    json_strict = payload_is_finite(manifest)
    manifest["checks"]["json_strict"] = json_strict
    m1_all = bool(all(m1.values()) and json_strict)
    all_pass = bool(m1_all and m2_all and m3_all and m3b_all and m3bd_all
                    and m3be_all and m3c_own_all and m4_own_all)
    manifest["all_pass"] = all_pass
    manifest["M3c"]["all_pass"] = all_pass
    cross_validate_m3c.write_sidecar(dict(m3c_payload, all_pass=all_pass))

    out_path = ROOT / "results" / "manifest.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(manifest, ensure_ascii=False, indent=2, sort_keys=True,
                      allow_nan=False) + "\n"
    # Manifest budget: single-line M3c/M4 keys keep the file under 15 KB.
    text = compact_m3c_block(text, manifest["M3c"])
    text = compact_key_block(text, "M4", manifest["M4"])
    size_b = len(text.encode("utf-8"))
    assert size_b <= MANIFEST_HARD_LIMIT_B, \
        f"manifest {size_b} B exceeds the 15 KB budget"
    with open(out_path, "w", encoding="utf-8") as f:
        f.write(text)

    # Strict round-trip verification (RFC 8259).
    with open(out_path, "r", encoding="utf-8") as f:
        raw = f.read()
    if "NaN" in raw or "Infinity" in raw:
        raise RuntimeError("manifest contains NaN/Inf tokens")
    json.loads(raw)

    with open(ROOT / "STATUS.log", "a", encoding="utf-8") as f:
        f.write(f"M2_1.1.2 theory verification (via manifest): all_pass={str(m2_all).lower()}\n")
        f.write("M3a ngspice flux-domain verification + series a,b + a6: "
                f"all_pass={str(m3_all).lower()} r_impl={m3_payload['r_impl']} "
                f"chain_floor_pct={m3_payload['chain_floor_pct']}\n")
        f.write("M3a done\n")
        sc = m3b_payload
        f.write("M3b-c NGSolve miniaturization series: "
                f"all_pass={str(m3b_all).lower()} "
                f"dev_s003={sc['scales'][-1]['dev_pct']:.3f}% "
                f"Ad_s003={sc['scales'][-1]['Ad']:.2f} "
                f"c2_dt_diff_K={sc['c2_dt_diff_K']:.2e}\n")
        f.write("M3b-c done\n")
        sd = m3bd_payload
        f.write("M3b-d NGSolve radial-gradient series: "
                f"all_pass={str(m3bd_all).lower()} "
                f"dev_max={sd['dev_max_pct']:.3f}% "
                f"cooling_share={sd['cooling_share_pct']:.2f}% "
                f"gamma_pr={sd['gamma_pr']:.3f}\n")
        f.write("M3b-d done\n")
        se_ = m3be_payload
        f.write("M3b-e NGSolve skin-effect series: "
                f"all_pass={str(m3be_all).lower()} "
                f"f_boundary={se_['f_boundary_hz']:.1f} Hz "
                f"max_rel_diff={se_['max_rel_diff']:.2e}\n")
        f.write("M3b-e done\n")
        f.write(f"M3c cross-validation: all_pass={str(all_pass).lower()} figures=6\n")
        f.write("M3c done\n")
        f.write(f"M4_1.1.4 paper + GitHub-ready repository (via manifest): "
                f"all_pass={str(m4_own_all).lower()} "
                f"en_words={m4_payload['word_counts']['en']} "
                f"ru_words={m4_payload['word_counts']['ru']}\n")
        f.write("M4b done\n")
        f.write(f"STATUS={'PASS' if all_pass else 'FAIL'}\n")

    print(json.dumps(
        {"milestone": "M4", "m1_all": m1_all, "m2_all": m2_all,
         "m3_all": m3_all, "m3b_all": m3b_all, "m3bd_all": m3bd_all,
         "m3be_all": m3be_all, "m3c_all": bool(m3c_own_all),
         "m4_all": m4_own_all,
         "manifest_size_b": size_b,
         "all_pass": all_pass},
        ensure_ascii=False))
    return 0 if all_pass else 1


if __name__ == "__main__":
    sys.exit(main())
