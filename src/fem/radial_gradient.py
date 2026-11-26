"""Series (d): lumped-vs-FEM radial gradient at full mass (M3b-d).

Protocol (documented in docs/experiment.md, section 8):

D1 - physical setup. Full-mass toroid (s = 1) of the frozen C1 geometry,
homogenized block as in series c (src/fem/miniaturization.py), but with
NATURAL convection h = 10 W/m^2 K (series c used h = 50 for the Ad sweep).
DC current I0 = sqrt(ln(1.20)/(beta*120)) ~ 1.154 A: iso-drift target of a
20% ADIABATIC drift at t_end = 120 s. DOCUMENTED CORRECTION of the master
plan's i = 5 A: beta*i^2 = 0.0285 1/s would give exp(beta*i^2*120) ~ 30x
resistance growth (thermal runaway), unphysical for this sample; I0 is the
largest DC consistent with a bounded 20% drift horizon. tau_c uses the SAME
definition as series c, tau_c = c*m/(h*A_surf) (real copper capacity and
real surface, so the f1 fill factor cancels): ~237.7 s at h = 10, giving
Ad = 120/tau_c ~ 0.505.

D2 - FEM resolution. The same axisymmetric P2 solver as series c
(src/fem/thermal.py) is run on the coarse 8x20 mesh AND the refined 16x40
mesh; d2_mesh_convergence compares R_eff(t) of both. Reported results use
the fine mesh. Vertex snapshots at t = 30/60/120 s give the radial
gradient DeltaT_radial = <T>_inner_r - <T>_outer_r (r-weighted column
means; within a fixed-r column the weight is uniform) and the axial
gradient between the two convected faces. Biot number Bi = h*(t_w/2)/k_eff
~ 6e-4: the gradient is EXPECTED SMALL and is reported honestly.

D3 - lumped deviation + flux metric. dev(t) vs the CPEJIC adiabatic model
R_lump_adiab(t) = R_I*exp(beta*I0^2*t); pass band [1%, 20%]. Flux relevance
(one frozen 50 Hz cycle at t_end, thermal state frozen because tau_c >> T):
i_ac = i_peak_a*sin(2*pi*50*t) with the M3a operating current; true flux
lambda_anh(i); u = d(lambda_anh)/dt + i_ac*R_FEM(120 s). Estimators
naive (R_I), CPEJIC (R_lump_adiab(120 s)), oracle (R_FEM(120 s)) form
psi_hat = int (u - i*r_est) dt, centered over the last full period and
evaluated at the ascending zero crossing, normalized by PSI_R_WB - the
M3a protocol mechanics. gamma_pr = |E_CPEJIC|/|E_naive|.

D4 - error decomposition. The lumped-with-cooling ODE
    dR/dt = beta*I0^2*R - (R - R_I)/tau_c,  R(0) = R_I
is LINEAR and solved analytically (see lump_cool docstring). dev_gradient
measures FEM vs this cooling model (isolates radial gradient + local
rho_e(T) nonlinearity); the remainder of the total deviation is the
neglected-cooling share. Expected: Bi << 1 makes dev_gradient tiny and
cooling dominates - an honest, publishable finding (copper k = 400 W/mK
homogenizes T inside the window).
"""
import math

import numpy as np

from src.fem import bh_curve
from src.fem import miniaturization as mini
from src.fem.thermal import AxisymmetricHeatSolver

H_CONV = 10.0                          # W/(m^2 K) natural convection (D1)
T_AMB = 293.0                          # K
T_END_S = 120.0                        # s simulation horizon
DT_THERMAL = 0.05                      # s implicit-Euler step (2400 steps)
DRIFT_TARGET = math.log(1.20)          # ln(1.2): 20% adiabatic drift target
MESH_COARSE = (8, 20)                  # series-c resolution (D2)
MESH_FINE = (16, 40)                   # refined resolution (D2, reported)
SNAPSHOT_T_S = (30.0, 60.0, 120.0)     # s T(r,z) snapshots for the npz

F_HZ = 50.0                            # flux-metric cycle frequency
T_PERIOD = 1.0 / F_HZ
DT_FLUX = 2.5e-7                       # s fine grid for the flux cycle (M3a DT_FINE)
I_PEAK_A = 6.937603201861628e-3        # A, frozen M3a operating current
PSI_R_WB = 4.17e-3                     # Wb, frozen normalization (M3a protocol)


def setup():
    """All series-d parameters for the full-mass toroid (s = 1)."""
    p1 = mini.scale_params(1.0)        # s=1 geometry and material params
    i0 = math.sqrt(DRIFT_TARGET / (p1["beta_per_a2_s"] * T_END_S))
    j_cu = i0 / p1["a_w_m2"]           # actual copper current density
    q0 = mini.FILL_F1 * mini.RHO_E293 * j_cu ** 2   # window-averaged, at 293 K
    tau_c = mini.C_CU * p1["m_kg"] / (H_CONV * mini.A_SURF_M2)
    return {
        "i0_a": i0,
        "q0_w_m3": q0,
        "C_eff_j_m3k": p1["C_eff_j_m3k"],
        "k_eff_w_mk": p1["k_eff_w_mk"],
        "R_I_ohm": p1["R_I_ohm"],
        "beta_per_a2_s": p1["beta_per_a2_s"],
        "tau_c_s": tau_c,
        "Ad": T_END_S / tau_c,
        "Bi": H_CONV * (mini.T_W_M / 2.0) / p1["k_eff_w_mk"],
    }


def lump_adiab(t, R_I, beta, i0):
    """CPEJIC adiabatic model R(t) = R_I*exp(beta*i0^2*t)."""
    t = np.asarray(t, dtype=float)
    return R_I * np.exp(beta * i0 ** 2 * t)


def lump_cool(t, R_I, beta, i0, tau_c):
    """Lumped WITH cooling: dR/dt = beta*i0^2*R - (R-R_I)/tau_c, R(0)=R_I.

    Derivation (linear ODE, exact solution): with k = beta*i0^2 - 1/tau_c
    the equation is dR/dt = k*R + R_I/tau_c; the constant particular
    solution is R_ss = -(R_I/tau_c)/k = R_I/(1 - beta*i0^2*tau_c) (using
    tau_c*k = beta*i0^2*tau_c - 1). Hence

        R(t) = R_ss + (R_I - R_ss)*exp(k*t),
        R_ss = R_I/(1 - beta*i0^2*tau_c).

    For the series-d numbers beta*i0^2*tau_c = ln(1.2)*tau_c/120 ~ 0.361
    < 1, so k < 0 and there is NO runaway: R relaxes to R_ss ~ 15.7 Ohm
    from below... (R_I < R_ss) while the adiabatic model keeps growing;
    at t_end = 120 s the cooling model reads ~11.6 Ohm vs 12 Ohm adiabatic.
    """
    t = np.asarray(t, dtype=float)
    k = beta * i0 ** 2 - 1.0 / tau_c
    r_ss = R_I / (1.0 - beta * i0 ** 2 * tau_c)
    return r_ss + (R_I - r_ss) * np.exp(k * t)


def vertex_coords(nx, ny):
    """Vertex grid coordinates: r per column, z per row."""
    r = mini.R_IN_M + mini.T_W_M * np.arange(nx + 1) / nx
    z = -mini.H_W_M / 2.0 + mini.H_W_M * np.arange(ny + 1) / ny
    return r, z


def radial_gradient(T):
    """DeltaT_radial = <T>_inner_r - <T>_outer_r (r-weighted column means).

    T has shape (ny+1, nx+1), rows = z, columns = r. A fixed-r column has a
    single weight value, so the r-weighted mean equals the plain mean there.
    """
    inner = float(np.mean(T[:, 0]))
    outer = float(np.mean(T[:, -1]))
    return inner - outer


def axial_gradient(T):
    """DeltaT_axial = <T>_top - <T>_bottom (r-weighted row means)."""
    r, _ = vertex_coords(T.shape[1] - 1, T.shape[0] - 1)
    top = float(np.average(T[-1, :], weights=r))
    bottom = float(np.average(T[0, :], weights=r))
    return top - bottom


def run_fem(nx, ny, par):
    """One thermal FEM run; returns R_eff(t) series and per-step snapshots."""
    solver = AxisymmetricHeatSolver(
        mini.R_IN_M, mini.T_W_M, mini.H_W_M, par["C_eff_j_m3k"],
        par["k_eff_w_mk"], H_CONV, T_AMB, par["q0_w_m3"], mini.ALPHA,
        nx=nx, ny=ny)
    nsteps = int(round(T_END_S / DT_THERMAL))
    res = solver.run(DT_THERMAL, nsteps, snapshot_steps=set(range(1, nsteps + 1)))
    i0 = par["i0_a"]
    r_eff = np.array(res["P_series"]) / i0 ** 2
    t = np.arange(len(r_eff)) * DT_THERMAL
    snaps = {}
    for t_snap in SNAPSHOT_T_S:
        step = int(round(t_snap / DT_THERMAL))
        snaps[t_snap] = res["snapshots"][step]
    dtr = np.array([0.0] + [radial_gradient(res["snapshots"][k])
                            for k in range(1, nsteps + 1)])
    dta = np.array([0.0] + [axial_gradient(res["snapshots"][k])
                            for k in range(1, nsteps + 1)])
    return {"t_s": t, "R_eff": r_eff, "snaps": snaps,
            "dT_radial": dtr, "dT_axial": dta}


def _center_last_period(t, x):
    """M3a protocol: subtract the mean over the last full period."""
    t_end = t[-1]
    m = (t >= t_end - T_PERIOD) & (t <= t_end + 1e-12)
    return x - np.mean(x[m])


def _midpoint_integral(f, dt):
    """psi[k] = sum_{j<k} (f[j]+f[j+1])/2*dt (M3a midpoint convention)."""
    out = np.empty_like(f)
    out[0] = 0.0
    out[1:] = np.cumsum(0.5 * (f[:-1] + f[1:]) * dt)
    return out


def _ascending_crossing(t, i):
    """M3a protocol: ascending zero crossing in the last full period."""
    t_end = t[-1]
    idx = np.where((t >= t_end - T_PERIOD) & (t <= t_end + 1e-12))[0]
    seg = i[idx]
    cross = np.where((seg[:-1] <= 0.0) & (seg[1:] > 0.0))[0]
    if len(cross) == 0:
        raise RuntimeError("no ascending zero crossing in last period")
    j = idx[cross[0]]
    return float(t[j] - i[j] * (t[j + 1] - t[j]) / (i[j + 1] - i[j]))


def flux_metric(R_true_cycle, r_est):
    """Centered psi_r errors at the ascending zero crossing (D3).

    One 50 Hz cycle on a fine grid; u = d(lambda_anh)/dt + i*R_true_cycle
    with R_true_cycle frozen over the cycle (tau_c >> T justifies freezing
    the thermal state during the 20 ms). For each resistance estimate r_est
    the estimator psi_hat = int(u - i*r_est) dt is centered over the last
    full period and compared to the true anhysteretic flux at the ascending
    crossing; errors are returned in % of PSI_R_WB.

    Analytic structure (used by the unit test): with Q(t) = int_0^t i dtau,
    psi_hat(t) = lambda_anh(t) + (R_true_cycle - r_est)*Q(t); after centering
    and at a crossing of an integer number of cycles (where lambda_anh = 0
    and the centered true signal is ~0), E(r_est) ~ -(R_true_cycle -
    r_est)*mean(Q)/PSI_R_WB, i.e. linear in the resistance error.
    """
    geo = mini.GEO
    n = int(round(T_PERIOD / DT_FLUX)) + 1
    t = np.arange(n) * DT_FLUX
    w = 2.0 * math.pi * F_HZ
    i = I_PEAK_A * np.sin(w * t)
    di_dt = I_PEAK_A * w * np.cos(w * t)
    lam = bh_curve.lambda_anh_vec(i, geo)
    u = bh_curve.dlambda_anh_di_vec(i, geo) * di_dt + i * R_true_cycle
    true_c = _center_last_period(t, lam)
    t_r = _ascending_crossing(t, i)
    out = {}
    for name, r in r_est.items():
        psi_c = _center_last_period(t, _midpoint_integral(u - i * r, DT_FLUX))
        err = (float(np.interp(t_r, t, psi_c)) - float(np.interp(t_r, t, true_c))) \
            / PSI_R_WB * 100.0
        out[name] = err
    return out
