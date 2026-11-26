#!/usr/bin/env python3
"""M3c figure export: exactly 6 PNG figures into results/figs/.

Data sources: results/trajectories_m3a.npz, results/trajectories_m3b_c.npz,
results/trajectories_m3b_d.npz, results/trajectories_m3b_e.npz,
results/series_e.json, results/manifest.json,
results/derived_geometry.json. No experiment is re-run: the only
recomputed quantity is the analytic ground-truth flux curve
bh_curve.lambda_true_vec (a closed-form evaluation on the stored grid)
for the "true" psi-i loop.

Deterministic Plotting Contract (mandatory):
  * MPLCONFIGDIR = <repo>/.mplconfig set BEFORE importing matplotlib;
  * Agg backend; dpi = 120; figsize = (8.4, 5.8); constrained_layout=True;
  * titles <= 40 chars, legend labels <= 20 chars (asserted here);
  * axis labels carry units; no manual bbox/xy tweaking.

Figures:
  fig_psi_i_loop.png      series a d100 (drift 1%): psi-i loops,
                          naive vs oracle vs true
  fig_R_t_schemes.png     series d: R(t) FEM vs lumped adiabatic vs
                          lumped with cooling (0..120 s)
  fig_gamma_pr_vs_drift.png  series a: |naive psi_r error| vs drift %
                          + oracle floor line
  fig_NR_pole.png         series b: rational log bias vs N_R + pole at
                          N_R = 1 + exponential bias
  fig_mini_scaling.png    series c: dev % and Ad vs mass scale s
  fig_skin_ratio.png      series e: R_ac/R_dc - 1 vs f, FEM markers +
                          Bessel line + x_a = 0.3 boundary

Prints per-figure file size and pixel dimensions for verification.
"""
import json
import math
import os
import struct
import sys
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"       # bitwise reproducibility
os.environ["OPENBLAS_NUM_THREADS"] = "1"
ROOT = Path(__file__).resolve().parent.parent
os.environ["MPLCONFIGDIR"] = str(ROOT / ".mplconfig")   # plotting contract

sys.path.insert(0, str(ROOT))

import numpy as np  # noqa: E402
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from src import instance as inst  # noqa: E402
from src.fem import bh_curve, skin_effect as se  # noqa: E402

RESULTS = ROOT / "results"
FIGS = RESULTS / "figs"
DPI = 120
FIGSIZE = (8.4, 5.8)
TITLE_MAX = 40
LABEL_MAX = 20


def check_contract(title, labels):
    assert len(title) <= TITLE_MAX, f"title too long ({len(title)}): {title}"
    for lab in labels:
        assert len(lab) <= LABEL_MAX, \
            f"legend label too long ({len(lab)}): {lab}"


def png_size(path):
    """(bytes, width_px, height_px) of a PNG file."""
    size = path.stat().st_size
    with open(path, "rb") as f:
        head = f.read(26)
    w, h = struct.unpack(">II", head[16:24])
    return size, int(w), int(h)


def save(fig, name):
    FIGS.mkdir(parents=True, exist_ok=True)
    path = FIGS / name
    fig.savefig(path, dpi=DPI)
    plt.close(fig)
    size, w, h = png_size(path)
    print(f"{name}: {size} B  {w}x{h} px")
    return path


def fig_psi_i_loop(m, geo):
    """Series a d100 (drift 1%): psi-i loops naive/oracle/true."""
    d = np.load(RESULTS / "trajectories_m3a.npz")
    t = d["d100_t"]
    i_meas = d["d100_i_meas"]
    psi_naive = d["d100_psi_naive_c"]
    psi_oracle = d["d100_psi_oracle_c"]

    # analytic ground-truth flux on the full fine grid, then decimated by
    # 40 exactly as in run_series_a (stored arrays are every 40th sample)
    dt_fine = 2.5e-7
    n_f = int(round(0.06 / dt_fine)) + 1
    t_f = np.arange(n_f) * dt_fine
    i_peak = m["M3a"]["i_peak_a"]
    i_ana_f = i_peak * np.sin(2.0 * math.pi * 50.0 * t_f)
    psi_true_f = bh_curve.lambda_true_vec(i_ana_f, geo, geo["i_char_a"])
    t_end = t_f[-1]
    msk = (t_f >= t_end - 0.02) & (t_f <= t_end + 1e-12)
    psi_true_c = psi_true_f - np.mean(psi_true_f[msk])
    psi_true = psi_true_c[::40]

    title = "Flux-current loops, 1% drift"
    labels = ["naive", "oracle", "true"]
    check_contract(title, labels)
    fig, ax = plt.subplots(figsize=FIGSIZE, constrained_layout=True)
    ax.plot(i_meas, psi_naive, lw=1.0, label="naive")
    ax.plot(i_meas, psi_oracle, lw=1.0, label="oracle")
    ax.plot(i_meas, psi_true, lw=1.6, label="true")
    ax.set_title(title)
    ax.set_xlabel("i [A]")
    ax.set_ylabel("psi [Wb]")
    ax.legend()
    return save(fig, "fig_psi_i_loop.png")


def fig_R_t_schemes():
    """Series d: R(t) FEM vs lumped adiabatic vs lumped with cooling."""
    dd = np.load(RESULTS / "trajectories_m3b_d.npz")
    t = dd["t_s"]
    title = "Resistance: FEM vs lumped"
    labels = ["FEM", "adiabatic", "with cooling"]
    check_contract(title, labels)
    fig, ax = plt.subplots(figsize=FIGSIZE, constrained_layout=True)
    ax.plot(t, dd["R_eff_fine"], lw=1.6, label="FEM")
    ax.plot(t, dd["R_lump_adiab"], lw=1.0, ls="--", label="adiabatic")
    ax.plot(t, dd["R_lump_cool"], lw=1.0, ls=":", label="with cooling")
    ax.set_title(title)
    ax.set_xlabel("t [s]")
    ax.set_ylabel("R [Ohm]")
    ax.legend()
    return save(fig, "fig_R_t_schemes.png")


def fig_gamma_pr_vs_drift(m):
    """Series a: |naive psi_r error| vs drift % + oracle floor line."""
    pts = m["M3a"]["points"]
    order = sorted(pts, key=lambda s: pts[s]["drift_pct"])
    drift = [pts[s]["drift_pct"] for s in order]
    err = [abs(pts[s]["naive_psi_r_pct"]) for s in order]
    floor = m["M3a"]["chain_floor_pct"]["psi_r"]

    title = "Psi-r error vs drift"
    labels = ["naive", "oracle"]
    check_contract(title, labels)
    fig, ax = plt.subplots(figsize=FIGSIZE, constrained_layout=True)
    ax.loglog(drift, err, "o-", lw=1.2, label="naive")
    ax.axhline(floor, color="gray", lw=1.0, ls="--", label="oracle")
    ax.set_title(title)
    ax.set_xlabel("drift [%]")
    ax.set_ylabel("|psi_r error| [%]")
    ax.legend()
    return save(fig, "fig_gamma_pr_vs_drift.png")


def fig_NR_pole(m):
    """Series b: rational log bias vs N_R + pole at N_R=1 + exp bias."""
    sb = m["M3a"]["series_b"]
    finite = [k for k in ("0.5", "0.9", "0.999") if sb["rat_max_log_bias"][k]]
    nr_rat = [float(k) for k in finite]
    bias_rat = [sb["rat_max_log_bias"][k] for k in finite]
    nr_exp = [float(k) for k in finite]
    bias_exp = [sb["exp_max_log_bias"][k] for k in finite]

    title = "Rational scheme pole at N_R=1"
    labels = ["rational", "exponential"]
    check_contract(title, labels)
    fig, ax = plt.subplots(figsize=FIGSIZE, constrained_layout=True)
    ax.loglog(nr_rat, bias_rat, "o-", lw=1.2, label="rational")
    ax.loglog(nr_exp, bias_exp, "s--", lw=1.0, label="exponential")
    ax.axvline(1.0, color="red", lw=1.0)
    ax.set_title(title)
    ax.set_xlabel("N_R = beta*i^2*dt [-]")
    ax.set_ylabel("max log bias ln(R/R_exact) [-]")
    ax.legend()
    return save(fig, "fig_NR_pole.png")


def fig_mini_scaling(m):
    """Series c: dev % and Ad vs mass scale s (twin y-axes)."""
    scales = m["M3b"]["series_c"]["scales"]
    s_vals = [sc["s"] for sc in scales]
    dev = [sc["dev_pct"] for sc in scales]
    ad = [sc["Ad"] for sc in scales]

    title = "Miniaturization: model error"
    labels = ["dev %", "Ad"]
    check_contract(title, labels)
    fig, ax1 = plt.subplots(figsize=FIGSIZE, constrained_layout=True)
    ax2 = ax1.twinx()
    l1 = ax1.plot(s_vals, dev, "o-", lw=1.2, label="dev %")
    l2 = ax2.plot(s_vals, ad, "s--", lw=1.0, label="Ad")
    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax2.set_yscale("log")
    ax1.set_title(title)
    ax1.set_xlabel("s (mass scale) [-]")
    ax1.set_ylabel("dev [%] (lumped vs FEM)")
    ax2.set_ylabel("Ad = t_exp/tau_c [-]")
    ax1.legend(l1 + l2, labels, loc="center left")
    return save(fig, "fig_mini_scaling.png")


def fig_skin_ratio(e_sidecar):
    """Series e: R_ac/R_dc - 1 vs f (log-log), FEM + Bessel + boundary."""
    per = e_sidecar["per_freq"]
    f_fem = [p["f_hz"] for p in per]
    dev_fem = [p["ratio_fem"] - 1.0 for p in per]
    f_grid = np.logspace(math.log10(50.0), math.log10(6400.0), 200)
    dev_bessel = [se.ratio_analytic(float(f)) - 1.0 for f in f_grid]
    f_boundary = e_sidecar["f_boundary_hz"]

    title = "Skin effect: FEM vs Bessel"
    labels = ["FEM", "Bessel", "boundary"]
    check_contract(title, labels)
    fig, ax = plt.subplots(figsize=FIGSIZE, constrained_layout=True)
    ax.loglog(f_grid, dev_bessel, lw=1.0, label="Bessel")
    ax.loglog(f_fem, dev_fem, "o", ms=6, label="FEM")
    ax.axvline(f_boundary, color="red", lw=1.0, label="boundary")
    ax.set_title(title)
    ax.set_xlabel("f [Hz]")
    ax.set_ylabel("R_ac/R_dc - 1 [-]")
    ax.legend()
    return save(fig, "fig_skin_ratio.png")


def main():
    with open(RESULTS / "manifest.json", "r", encoding="utf-8") as f:
        m = json.load(f)
    with open(RESULTS / "series_e.json", "r", encoding="utf-8") as f:
        e_sidecar = json.load(f)
    with open(RESULTS / "derived_geometry.json", "r", encoding="utf-8") as f:
        geo = json.load(f)

    fig_psi_i_loop(m, geo)
    fig_R_t_schemes()
    fig_gamma_pr_vs_drift(m)
    fig_NR_pole(m)
    fig_mini_scaling(m)
    fig_skin_ratio(e_sidecar)
    n = len(list(FIGS.glob("*.png")))
    print(f"total figures: {n}")
    return 0 if n == 6 else 1


if __name__ == "__main__":
    sys.exit(main())
