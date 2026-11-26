#!/usr/bin/env python3
"""M3b-e series (e) verification: skin effect / frequency validity boundary.

Runs the harmonic FEM skin solve on the canonical straight copper wire
(a = 0.5 mm) at f in {50, 400, 1600, 6400} Hz, compares R_ac/R_dc against
the analytic Bessel reference, evaluates all E1..E4 flags, and returns
(payload, sidecar, npz_arrays). The payload is COMPACT by design (manifest
budget < 15 KB): flags + f_boundary_hz + max_rel_diff + sidecar filename
only; the full per-frequency table goes to results/series_e.json (strict
JSON sidecar) and the A(r) profiles to results/trajectories_m3b_e.npz.

See src/fem/skin_effect.py for the model definitions and
docs/experiment.md section 9 for the protocol rationale.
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

from src.fem import skin_effect as se  # noqa: E402


def run_all():
    """Run the whole series-e pipeline; returns (payload, sidecar, npz)."""
    geo = json.loads((ROOT / "results" / "derived_geometry.json").read_text())
    a_toroid = float(geo["d_wire_m"]) / 2.0

    # --- E1: setup self-consistency -------------------------------------
    x_a = {f: se.x_a_of_f(f) for f in se.FREQS_HZ}
    e1_setup = bool(
        se.A_WIRE_M == 5.0e-4
        and abs(se.RHO_E293 - 1.72e-8) < 1e-15
        and x_a[400.0] <= se.X_A_LIMIT < x_a[1600.0]
    )

    # --- per-frequency FEM solves (E2/E3 data, profiles for the npz) -----
    nodes = se.node_positions(se.MESH_NX, se.A_WIRE_M)
    r_dc = se.L_Z_M / (se.SIGMA_CU * math.pi * se.A_WIRE_M ** 2)
    per_freq = []
    prof_re, prof_im = [], []
    for f in se.FREQS_HZ:
        res = se.solve_normalized(f)
        ra = se.ratio_analytic(f)
        rf = float(res["ratio"])
        rel = abs(rf - ra) / ra
        per_freq.append({
            "f_hz": f,
            "delta_m": se.skin_depth_m(f),
            "x_a": x_a[f],
            "ratio_fem": rf,
            "ratio_analytic": ra,
            "rel_diff": rel,
            "R_ac_ohm": rf * r_dc,
            "within_boundary": bool(x_a[f] <= se.X_A_LIMIT),
        })
        prof_re.append(res["solver"].p1_values(res["a_vec"]))
        prof_im.append(res["solver"].p1_values(res["b_vec"]))

    # --- E2: FEM low-frequency limit + mesh convergence ------------------
    lowf_ref = 1.0 + x_a[50.0] ** 4 / 48.0
    e2_lowf_limit = bool(abs(per_freq[0]["ratio_fem"] - lowf_ref) < 1e-4)
    r64_coarse = per_freq[3]["ratio_fem"]
    r64_fine = float(se.ratio_fem(6400.0, n=se.MESH_NX_FINE))
    mesh_conv_rel = abs(r64_fine - r64_coarse) / r64_fine
    e2_mesh_conv = bool(mesh_conv_rel < 1e-4)

    # --- E3: Bessel match (<1% at 50/400 Hz, <5% at 1600/6400 Hz) --------
    max_rel_diff = float(max(p["rel_diff"] for p in per_freq))
    e3_bessel_match = bool(
        all(p["rel_diff"] < 0.01 for p in per_freq[:2])
        and all(p["rel_diff"] < 0.05 for p in per_freq[2:])
    )

    # --- E4: boundary marking ---------------------------------------------
    f_boundary = 400.0 * (se.X_A_LIMIT / x_a[400.0]) ** 2
    f_boundary_toroid = f_boundary * (se.A_WIRE_M / a_toroid) ** 2
    e4_boundary = bool(
        per_freq[1]["within_boundary"] and not per_freq[2]["within_boundary"]
    )

    payload = {
        "e1_setup": e1_setup,
        "e2_lowf_limit": e2_lowf_limit,
        "e2_mesh_conv": e2_mesh_conv,
        "e3_bessel_match": e3_bessel_match,
        "e4_boundary": e4_boundary,
        "f_boundary_hz": f_boundary,
        "max_rel_diff": max_rel_diff,
        "sidecar": "series_e.json",
    }

    sidecar = {
        "e2_impl": "complex",
        "formulation": ("A_z flat operator (1/mu)*(A''+A'/r)+j*w*sigma*A=0 on "
                        "the straight wire (potential along the current; A_phi "
                        "on the toroid). The master plan's 'A_phi' label with "
                        "the -A/r^2 term is the cylindrical phi-component of "
                        "curl-curl, a different physical problem (J1-like "
                        "profile); see docs/experiment.md section 9."),
        "a_wire_m": se.A_WIRE_M,
        "a_toroid_m": a_toroid,
        "sigma_cu_s_per_m": se.SIGMA_CU,
        "i0_a": se.I0_A,
        "l_z_m": se.L_Z_M,
        "mesh_nx": se.MESH_NX,
        "mesh_nx_fine": se.MESH_NX_FINE,
        "grading": se.GRADING,
        "r_dc_ohm": r_dc,
        "lowf_coef_x4": 1.0 / 48.0,
        "f_boundary_hz": f_boundary,
        "f_boundary_toroid_hz": f_boundary_toroid,
        "mesh_conv_6400": {
            "n40_ratio": r64_coarse,
            "n80_ratio": r64_fine,
            "rel_diff": mesh_conv_rel,
        },
        "per_freq": per_freq,
    }

    npz = {
        "f_hz": np.array(se.FREQS_HZ),
        "r_nodes": nodes,
        "A_re": np.vstack(prof_re),
        "A_im": np.vstack(prof_im),
    }
    return payload, sidecar, npz


def write_outputs(payload, sidecar, npz):
    """Write the strict-JSON sidecar and the profile npz to results/."""
    out = ROOT / "results"
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "series_e.json", "w", encoding="utf-8") as f:
        json.dump(sidecar, f, ensure_ascii=False, indent=2, sort_keys=True,
                  allow_nan=False)
        f.write("\n")
    np.savez_compressed(out / "trajectories_m3b_e.npz", **npz)


def main():
    payload, sidecar, npz = run_all()
    write_outputs(payload, sidecar, npz)
    print(json.dumps(payload, ensure_ascii=False, indent=2))
    flags = ("e1_setup", "e2_lowf_limit", "e2_mesh_conv",
             "e3_bessel_match", "e4_boundary")
    return 0 if all(payload[k] for k in flags) else 1


if __name__ == "__main__":
    sys.exit(main())
