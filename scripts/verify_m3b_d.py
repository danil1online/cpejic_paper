#!/usr/bin/env python3
"""M3b-d series (d) verification: lumped-vs-FEM radial gradient, full mass.

Runs the two thermal FEM resolutions (coarse 8x20, fine 16x40) of the
full-mass toroid under natural convection h = 10 W/m^2 K with the D1 DC
excitation, evaluates all D1..D4 flags, and returns (payload, npz_arrays).
The payload is COMPACT by design (manifest budget < 15 KB): flags + scalars
only; all time series and T snapshots go to results/trajectories_m3b_d.npz.

See src/fem/radial_gradient.py for the model definitions and
docs/experiment.md section 8 for the protocol rationale.
"""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

import numpy as np  # noqa: E402

from src.fem import radial_gradient as rg  # noqa: E402


def run_all():
    """Run the whole series-d pipeline; returns (payload, npz_arrays)."""
    par = rg.setup()
    i0, r_i, beta = par["i0_a"], par["R_I_ohm"], par["beta_per_a2_s"]

    # --- D1: setup self-consistency -------------------------------------
    drift_end = float(rg.lump_adiab(np.array([rg.T_END_S]), r_i, beta, i0)[0]) / r_i
    runaway_ratio = beta * i0 ** 2 * par["tau_c_s"]          # < 1: no runaway
    d1_setup = bool(abs(drift_end - 1.20) <= 1e-9 and runaway_ratio < 1.0)

    # --- D2: two FEM resolutions ----------------------------------------
    fine = rg.run_fem(*rg.MESH_FINE, par)
    coarse = rg.run_fem(*rg.MESH_COARSE, par)
    mesh_conv_rel = float(np.max(np.abs(coarse["R_eff"] - fine["R_eff"]))
                          / np.max(fine["R_eff"]))
    d2_mesh_convergence = bool(mesh_conv_rel < 1e-3)

    r_fem = fine["R_eff"]
    t = fine["t_s"]
    r_ad = rg.lump_adiab(t, r_i, beta, i0)
    r_cool = rg.lump_cool(t, r_i, beta, i0, par["tau_c_s"])

    # --- D3: lumped deviation + flux metric ------------------------------
    dev = np.abs(r_fem - r_ad) / r_ad * 100.0
    dev_max_pct = float(np.max(dev))
    dev_120s_pct = float(dev[-1])
    d3_dev_band = bool(1.0 <= dev_max_pct <= 20.0)

    r_fem_end = float(r_fem[-1])
    psi_err = rg.flux_metric(r_fem_end, {
        "naive": r_i,
        "cpejic": float(r_ad[-1]),
        "oracle": r_fem_end,
    })
    d3_flux_reported = True
    gamma_pr = abs(psi_err["cpejic"]) / abs(psi_err["naive"])

    # --- D4: cooling vs gradient decomposition ---------------------------
    dev_cooling_pct = float(np.max(np.abs(r_cool - r_ad) / r_ad * 100.0))
    dev_gradient_pct = float(np.max(np.abs(r_fem - r_cool) / r_cool * 100.0))
    cooling_share_pct = dev_cooling_pct / dev_max_pct * 100.0
    d4_decomposition = bool(dev_gradient_pct < 0.5 and cooling_share_pct >= 90.0)

    checks = {
        "d1_setup": d1_setup,
        "d2_mesh_convergence": d2_mesh_convergence,
        "d3_dev_band": d3_dev_band,
        "d3_flux_reported": d3_flux_reported,
        "d4_decomposition": d4_decomposition,
    }
    payload = {
        "checks": checks,
        "all_pass": bool(all(checks.values())),
        "i0_a": i0,
        "tau_c_s": par["tau_c_s"],
        "Ad": par["Ad"],
        "Bi": par["Bi"],
        "dev_max_pct": dev_max_pct,
        "dev_120s_pct": dev_120s_pct,
        "dev_gradient_pct": dev_gradient_pct,
        "dev_cooling_pct": dev_cooling_pct,
        "cooling_share_pct": cooling_share_pct,
        "DeltaT_radial_120s_K": float(fine["dT_radial"][-1]),
        "DeltaT_axial_120s_K": float(fine["dT_axial"][-1]),
        "mesh_conv_rel": mesh_conv_rel,
        "gamma_pr": gamma_pr,
        "psi_r_naive_pct": psi_err["naive"],
        "psi_r_cpejic_pct": psi_err["cpejic"],
        "psi_r_oracle_pct": psi_err["oracle"],
        "R_FEM_120s": r_fem_end,
        "R_lump_adiab_120s": float(r_ad[-1]),
        "R_lump_cool_120s": float(r_cool[-1]),
    }

    npz = {
        "t_s": t,
        "R_eff_fine": r_fem,
        "R_eff_coarse": coarse["R_eff"],
        "R_lump_adiab": r_ad,
        "R_lump_cool": r_cool,
        "dT_radial_fine": fine["dT_radial"],
        "dT_axial_fine": fine["dT_axial"],
    }
    for t_snap, snap in fine["snaps"].items():
        npz[f"T_snap_{int(t_snap)}s"] = snap
    return payload, npz


def main():
    payload, npz = run_all()
    out = ROOT / "results" / "trajectories_m3b_d.npz"
    np.savez_compressed(out, **npz)
    print(json.dumps(payload, ensure_ascii=False, indent=2))
    return 0 if payload["all_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
