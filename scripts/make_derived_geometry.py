#!/usr/bin/env python3
"""Write results/derived_geometry.json (M3a, sub-step 1.1.3, correction C1).

Derives the toroid geometry from frozen constants + the documented design
choice MU_R_DIFF_MAX (src/fem/geometry.py), calibrates i_max against the
frozen PSI_M_WB (src/fem/bh_curve.py) and stores everything as strict RFC
8259 JSON (allow_nan=False). src/instance.py is NOT modified.
"""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src import instance as inst  # noqa: E402
from src.fem import bh_curve, geometry  # noqa: E402


def main():
    geo = geometry.derive_geometry()
    i_max, i_char, lam_imax = bh_curve.calibrate_i_max(geo)
    payload = dict(geo)
    payload["i_max_a"] = i_max
    payload["i_char_a"] = i_char
    payload["lambda_at_imax_wb"] = lam_imax
    payload["im_calibration_rel_err"] = (abs(lam_imax - inst.PSI_M_WB)
                                         / inst.PSI_M_WB)

    out = ROOT / "results" / "derived_geometry.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", encoding="utf-8") as f:
        json.dump(payload, f, ensure_ascii=False, indent=2, sort_keys=True,
                  allow_nan=False)
        f.write("\n")
    # strict round-trip check
    raw = out.read_text(encoding="utf-8")
    assert "NaN" not in raw and "Infinity" not in raw
    json.loads(raw)
    print(json.dumps({
        "s_core_m2": payload["s_core_m2"],
        "b_m_t": payload["b_m_t"],
        "m_toroid_kg": payload["m_toroid_kg"],
        "beta_toroid_per_a2_s": payload["beta_toroid_per_a2_s"],
        "i_max_a": i_max,
    }, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
