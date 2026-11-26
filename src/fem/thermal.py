"""Axisymmetric winding thermal FEM solver (NGSolve, series c).

Domain: r-z cross-section of the homogenized winding annular block
(r in [r_in, r_in + t_w], z in [-h_w/2, h_w/2]) of the C1 toroid. The
magnetic solve is NOT part of series c (current prescribed; flux metrics
come from the analytic C1 curve) - this module solves the THERMAL field
only, which keeps the runtime small.

Homogenized block model (documented in docs/experiment.md, series (c)):
the winding occupies the SAME window at every miniaturization scale s;
the copper volume fraction is f1*s where f1 = V_cu/V_block is the C1 fill
fraction. Effective (volume-weighted) properties:

    C_eff = f1*s*rho_cu*c   [J/(m^3 K)]  (total capacity c*m(s), m(s)=m_toroid*s)
    k_eff = f1*s*k_cu       [W/(m K)]    (simple volume weighting, documented)
    q(T)  = f1*s*rho_e(T)*J_copper^2     [W/m^3 window-averaged]

with J_copper = i/A_w(s) the actual copper current density. The common
factor f1*s in C_eff, k_eff and q makes the FEM adiabatic limit reproduce
the frozen beta(s) = alpha*R_I(s)/(c*m(s)) exactly and gives
R_eff(uniform T=293 K) = R_I(s) exactly (unit tested).

Axisymmetric weak form: every volume integral carries the weight r
(equivalent to 2*pi*r; the constant cancels in the equation and is
restored when computing physical powers P = 2*pi*int r*q dV), and every
boundary integral on a face of the cross-section carries the same r weight
(the face length element ds times r gives the true 3D surface measure).

BC: convection k_eff*dT/dn = h*(T-Tamb) on the outer faces (r = r_out,
z = +/-h_w/2); adiabatic core interface at r = r_in (documented choice).

Time stepping: implicit Euler on P2 triangles of a structured 8x20 mesh
(320 elements, ~1 mm in the block), direct sparse Cholesky solve. The
source q(T) is linear in T, so the per-step source vector is assembled
once (matrix Q and vector W below) and updated by matrix-vector products
only - no re-assembly inside the time loop.

Value extraction: this NGSolve build uses a modal (hierarchical) H1 basis
and point evaluation crashes, so vertex values are recovered by an
r-weighted L2 projection onto the P1 space of the same mesh (189 = 9x21
vertex values). The projection itself is exact for P1 fields; the measured
error on a 100 K r-linear ramp is <= 0.1 K (0.1%, unit tested) and comes
from the Interpolate quadrature of this build, not from the projection.
The series-c heat fields have an r-span of ~0.05 K (Biot ~ 0.003), so the
extraction error on them is < 1e-4 K - negligible for T_max reporting and
for the 0.5 K dt-convergence tolerance. The R_eff(t) series does NOT use
this extraction (it comes from exact FEM power integrals).
"""
import math

import numpy as np

from ngsolve import (BilinearForm, GridFunction, H1, LinearForm, ProductSpace,
                     dx, ds, grad, x)
from ngsolve.meshes import MakeStructured2DMesh

CONV_BNDS = ("right", "top", "bottom")  # outer faces; "left" = core, adiabatic


def make_block_mesh(r_in, t_w, h_w, nx=8, ny=20):
    """Structured P2 triangular mesh of the block rectangle in r-z.

    Maps the unit square onto [r_in, r_in+t_w] x [-h_w/2, h_w/2]; with
    nx=8, ny=20 the element size is 1 mm (t_w/8) x 1 mm (h_w/20), i.e.
    320 triangles. Boundary names: left (core, r=r_in), right (r=r_out),
    bottom/top (z=+/-h_w/2).
    """
    mapping = lambda xx, yy: (r_in + t_w * xx, -h_w / 2.0 + h_w * yy)
    return MakeStructured2DMesh(quads=False, nx=nx, ny=ny, secondorder=True,
                                mapping=mapping)


def _as_numpy(vec, n):
    return np.array([vec[i] for i in range(n)])


class AxisymmetricHeatSolver:
    """Implicit-Euler axisymmetric heat solver on the block mesh.

    Solves  C_eff dT/dt = div(k_eff grad T) + q(T),
    q(T) = q0*(1 + alpha_e*(T - Tamb)), with convection BC
    k_eff dT/dn = h_conv*(T-Tamb) on CONV_BNDS and adiabatic BC on the
    core face. Initial condition T(0) = Tamb everywhere.
    """

    def __init__(self, r_in, t_w, h_w, C_eff, k_eff, h_conv, Tamb, q0, alpha_e,
                 nx=8, ny=20):
        self.Tamb = float(Tamb)
        self.q0 = float(q0)
        self.alpha_e = float(alpha_e)
        self._C_eff = C_eff
        self._k_eff = k_eff
        self._h_conv = h_conv
        self._nx = nx
        self._ny = ny
        self.mesh = make_block_mesh(r_in, t_w, h_w, nx=nx, ny=ny)
        fes2 = H1(self.mesh, order=2)
        fes1 = H1(self.mesh, order=1)
        self.fes2 = fes2
        u2 = fes2.TrialFunction()
        v2 = fes2.TestFunction()

        # mass matrix (assembled once; used in every time step)
        mform = BilinearForm(fes2)
        mform += x * C_eff * u2 * v2 * dx
        self._M = mform.Assemble().mat

        # source operator: S(xv) = Wvec + alpha_e*(Qmat*xv - Tamb*Wvec),
        # i.e. S_i = int r*q0*(1+alpha_e*(T-Tamb))*v_i dV with T ~ xv.
        wform = LinearForm(fes2)
        wform += x * self.q0 * v2 * dx
        self._Wvec = wform.Assemble().vec
        qform = BilinearForm(fes2, symmetric=True)
        qform += x * self.q0 * u2 * v2 * dx
        self._Qmat = qform.Assemble().mat

        # vertex extraction: r-weighted L2 projection P2 -> P1
        prod = ProductSpace(fes1, fes2)
        up = prod.TrialFunction()
        vp = prod.TestFunction()
        coup = BilinearForm(prod)
        coup += up[1] * vp[0] * x * dx
        self._coup_mat = coup.Assemble().mat
        m11f = BilinearForm(fes1)
        u1 = fes1.TrialFunction()
        v1 = fes1.TestFunction()
        m11f += x * u1 * v1 * dx
        self._m11_mat = m11f.Assemble().mat
        self._m11_inv = self._m11_mat.Inverse(inverse="sparsecholesky")
        self._n1 = self._m11_mat.height
        self._n2 = self._coup_mat.height - self._n1

        # ambient convection vector Vamb_i = int_BNDS r*h_conv*Tamb*v_i ds
        vamb = LinearForm(fes2)
        for bnd in CONV_BNDS:
            vamb += x * h_conv * float(Tamb) * v2 * ds(bnd)
        self._Vamb = vamb.Assemble().vec

        # Q0 = int r*q0 dV (scalar).
        g1 = GridFunction(fes2)
        g1.Interpolate(1.0)
        self._Q0 = float(self._Wvec.InnerProduct(g1.vec))

    def _build_op(self, dt):
        """Assemble OP = M + dt*A (stiffness + convection) and its inverse."""
        fes2 = self.fes2
        u = fes2.TrialFunction()
        v = fes2.TestFunction()
        opform = BilinearForm(fes2, symmetric=True)
        opform += x * self._C_eff * u * v * dx
        opform += dt * x * self._k_eff * grad(u) * grad(v) * dx
        for bnd in CONV_BNDS:
            opform += dt * x * self._h_conv * u * v * ds(bnd)
        OP = opform.Assemble().mat
        return OP, OP.Inverse(inverse="sparsecholesky")

    def run(self, dt, nsteps, snapshot_steps=()):
        """Integrate; returns dict with P_series and T snapshots.

        P_series[k] = total dissipated power [W] at t = k*dt (k=0..nsteps);
        R_eff(t) = P_series[k]/i^2 is computed by the caller.
        snapshots[step] = vertex T array of shape (ny+1, nx+1).
        """
        OP, inv = self._build_op(dt)
        g0 = GridFunction(self.fes2)
        g0.Interpolate(self.Tamb)
        xv = OP.CreateVector()
        xv.data = g0.vec
        P_series = [self._power(xv)]
        snapshots = {}
        Qxv = OP.CreateVector()
        Sv = OP.CreateVector()
        Mxv = OP.CreateVector()
        rhs = OP.CreateVector()
        a1 = self.alpha_e
        wscale = 1.0 - a1 * self.Tamb
        for step in range(1, nsteps + 1):
            # source S(T_n) and mass term M*T_n at the current state
            Qxv.data = self._Qmat * xv
            Sv.data = a1 * Qxv + wscale * self._Wvec + self._Vamb
            self._M.Mult(xv, Mxv)
            rhs.data = Mxv + dt * Sv
            # implicit Euler update: T_{n+1} = OP^{-1} rhs
            xv.data = inv * rhs
            P_series.append(self._power(xv))
            if step in snapshot_steps:
                snapshots[step] = self.vertex_values(xv)
        return {"P_series": P_series, "snapshots": snapshots}

    def _power(self, xv):
        """Total dissipated power P(t) = 2*pi*int r*q(T) dV [W]."""
        w_dot = float(self._Wvec.InnerProduct(xv))
        q_int = self._Q0 + self.alpha_e * (w_dot - self.Tamb * self._Q0)
        return 2.0 * math.pi * q_int

    def vertex_values(self, xv):
        """Vertex values of T ~ xv, shape (ny+1, nx+1), row-major [z, r]."""
        c2 = _as_numpy(xv, self._n2)
        e = np.zeros(self._coup_mat.height)
        e[self._n1:] = c2
        yv = self._coup_mat.CreateVector()
        yv.data = self._coup_mat * e
        b = _as_numpy(yv, self._n1)
        x1 = self._m11_mat.CreateVector()
        x1.data = self._m11_inv * b
        return _as_numpy(x1, self._n1).reshape(self._ny + 1, self._nx + 1)
