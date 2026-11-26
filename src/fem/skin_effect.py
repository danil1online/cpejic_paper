"""Series (e): skin effect / frequency validity boundary (M3b-e).

Physical setup (E1, documented in docs/experiment.md section 9): isolated
straight round copper wire of radius a = 0.5 mm (CANONICAL per theory.md
section 6; the derived toroid wire diameter is reported as a secondary
note), sigma = 1/rho_e293, mu = mu0 (nonmagnetic). Frequencies
f in {50, 400, 1600, 6400} Hz. Skin depth delta(f) = sqrt(2/(omega*mu0*sigma)),
skin number x_a = a/delta; validity boundary of the lumped R(t) model per
theory section 6: x_a <= 0.3 (lies between 400 and 1600 Hz).

Straight-wire idealization: toroid curvature a/R_w ~ 0.008 is negligible,
so the potential A(r) is independent of z (translational invariance) and
the problem is exactly 1D in r on [0, a]. No surrounding air is needed:
the total current is imposed by normalizing the solution to I0 = 1 A (the
ratio R_ac/R_dc is amplitude-independent by linearity).

E2 - FEM model. Harmonic eddy equation for the wire potential A(r) (A_z in
local straight-wire coordinates; this is the component along the current,
which on the toroid is A_phi):

    (1/mu0)*(A'' + A'/r) + j*omega*sigma*A = 0,   A finite at r=0, A(a)=A_s.

FORMULATION NOTE (documented deviation from the master plan's wording):
the plan labels this "A_phi" with operator A''+A'/r - A/r^2; that operator
is the cylindrical phi-component of curl-curl and describes a DIFFERENT
physical problem (azimuthal currents, J1-like profile). For a straight wire
carrying axial current the potential along the wire satisfies the flat
operator above with solution A ~ J0(kr), k^2 = +j*omega*mu0*sigma — this is
the formulation from which the standard E3 reference formula follows.

Weak form (integration by parts in r; boundary fluxes vanish for test
functions with v(a)=0 and A regular at r=0):

    a(A,v) = int [ (1/mu0)*dA/dr*dv/dr - j*omega*sigma*A*v ] * r dr.

This NGSolve build has no complex form language, no coefficient-function
derivatives and no Dirichlet API, so the implementation (e2_impl =
"complex", harmonic; NOT time-domain):
  * real/imag split A = a + j*b on two copies of H1^2 (ProductSpace), giving
    the real block system [[M_a, M_b], [-M_b, M_a]] with
    M_a = int (1/mu0)*(phi_i' phi_j') r dr,
    M_b = int omega*sigma*phi_i phi_j r dr;
  * the graded mesh is a 1D Make1DMesh with geometric mapping (element width
    shrinks by factor GRADING toward r=a); vertex dofs 0..n are the nodal
    values at the graded nodes r_j, dofs n+1..2n are element bubbles
    (verified by projecting single-dof fields onto P1);
  * the Dirichlet value A(a)=1 (i.e. a_dof(n)=1, b_dof(N+n)=0; the axis is
    natural/regular, no constraint) is imposed MANUALLY on the dense numpy
    block matrix, because this build exposes no essential-BC mechanism.
Per frequency: solve with A(a) = 1, compute I_complex = 2*pi*(-j*omega*sigma)
* int A r dr (first moment), scale A by I0/I_complex, time-averaged loss
P = pi*L_z*omega^2*sigma * int |A|^2 r dr (SECOND moment via the dense
mass-with-r matrix; p_avg = (1/2)*rho_e*|J|^2 with J = -j*omega*sigma*A and
rho_e = 1/sigma), R_ac = 2*P/I0^2, R_dc = L_z/(sigma*pi*a^2) (same segment;
the ratio is length-independent).

E3 - analytic reference: R_ac/R_dc = Re[(z/2)*J0(z)/J1(z)] with
k = sqrt(+j*omega*mu0*sigma) = (1+j)/delta = sqrt(omega*mu0*sigma/2)*(1+j),
z = k*a, scipy.special.jv (the ratio is invariant under the conjugate
branch). Small-x expansion in x_a = a/delta (VERIFIED against the Bessel
formula: (ratio-1)/x_a^4 -> 1/48 to ~1e-7 for x_a <= 0.11):
R_ac/R_dc = 1 + x_a^4/48 + O(x_a^6). NOTE: expanding in |z| = |k*a| =
sqrt(2)*x_a instead gives the equivalent coefficient 1/192 of |z|^4; the
master plan's "1 + x_a^4/48" is correct as stated.

E4 - boundary marking: per-f within_boundary = (x_a <= 0.3); f_03 from
x_a ~ sqrt(f): f_03 = 400*(0.3/x_a(400))^2; for the toroid wire a_t it
scales as 1/a^2: f_03_toroid = f_03*(a/a_t)^2.
"""
import math

import numpy as np
from scipy.special import jv

MU0 = 4.0 * math.pi * 1e-7            # H/m
RHO_E293 = 1.72e-8                    # Ohm m (frozen instance constant)
SIGMA_CU = 1.0 / RHO_E293             # S/m
A_WIRE_M = 5.0e-4                     # canonical radius (theory.md section 6)
L_Z_M = 2.0e-3                        # m segment length (ratio is L-independent)
FREQS_HZ = (50.0, 400.0, 1600.0, 6400.0)
I0_A = 1.0                            # A total current amplitude (arbitrary)
X_A_LIMIT = 0.3                       # theory section 6 validity boundary
MESH_NX = 40                          # radial P2 elements (reported)
MESH_NX_FINE = 80                     # mesh-convergence refinement at 6400 Hz
GRADING = 0.85                        # element-width ratio toward r=a


def skin_depth_m(f_hz):
    """delta(f) = sqrt(2/(omega*mu0*sigma))."""
    omega = 2.0 * math.pi * f_hz
    return math.sqrt(2.0 / (omega * MU0 * SIGMA_CU))


def x_a_of_f(f_hz, a=A_WIRE_M):
    """Skin number x_a = a/delta(f), proportional to sqrt(f)."""
    return a / skin_depth_m(f_hz)


def ratio_analytic(f_hz, a=A_WIRE_M):
    """Exact isolated-round-wire R_ac/R_dc = Re[(z/2)*J0(z)/J1(z)].

    k = sqrt(+j*omega*mu0*sigma) = sqrt(omega*mu0*sigma/2)*(1+j), z = k*a.
    The ratio is invariant under the conjugate branch (Re symmetry).
    """
    omega = 2.0 * math.pi * f_hz
    k = math.sqrt(omega * MU0 * SIGMA_CU / 2.0) * (1.0 + 1.0j)
    z = k * a
    return float(np.real((z / 2.0) * jv(0, z) / jv(1, z)))


def make_mesh(n, a, g=GRADING):
    """Graded 1D mesh on [0, a]: element width shrinks by factor g toward a.

    Element j (from r=0) has physical width a*g^j*(1-g)/(1-g^n), so the
    surface layer at r=a is resolved first.
    """
    from ngsolve.meshes import Make1DMesh

    def mapping(xx):
        return a * (g ** (n * xx) - 1.0) / (g ** n - 1.0)

    return Make1DMesh(n=n, mapping=mapping)


def node_positions(n, a, g=GRADING):
    """Graded node positions r_j (j = 0..n), matching make_mesh."""
    out = np.empty(n + 1)
    for j in range(n + 1):
        out[j] = a * (g ** j - 1.0) / (g ** n - 1.0)
    return out


def _to_ngvector(mat, values):
    """Copy a numpy array into an NGSolve vector of `mat`'s space."""
    v = mat.CreateVector()
    for i in range(len(values)):
        v[i] = float(values[i])
    return v


class SkinSolver:
    """Harmonic skin-effect solve on the graded wire segment (E2).

    Solves A(a)=1 (real Dirichlet data; axis natural), returns the complex
    solution coefficients and derived quantities. See module docstring for
    the formulation; all matrices are assembled in NGSolve (real forms only)
    and the Dirichlet-constrained block system is solved in dense numpy.
    """

    def __init__(self, f_hz, n=MESH_NX, a=A_WIRE_M, lz=L_Z_M):
        from ngsolve import H1, BilinearForm, ProductSpace, GridFunction, x, dx, grad
        self.f = float(f_hz)
        self.n = int(n)
        self.a = float(a)
        self.lz = float(lz)
        self.omega = 2.0 * math.pi * f_hz
        self.alpha_c = 1.0 / MU0
        self.beta_w = self.omega * SIGMA_CU

        mesh = make_mesh(n, a)
        F = H1(mesh, order=2)
        self.N = F.ndof                    # 2n+1 hierarchical P2 dofs
        u = F.TrialFunction()
        v = F.TestFunction()
        # M_a := int (1/mu0)*(phi_i' phi_j') r dr   (flat-operator stiffness)
        bf_a = BilinearForm(F)
        bf_a += self.alpha_c * x * grad(u) * grad(v) * dx
        self.Ma_np = np.asarray(bf_a.Assemble().mat.ToDense())
        # M_b := int omega*sigma*phi_i phi_j r dr   (r-weighted mass)
        bf_b = BilinearForm(F)
        bf_b += self.beta_w * x * u * v * dx
        self.Mb_np = np.asarray(bf_b.Assemble().mat.ToDense())

        # mass-with-r matrix: first moments (current) AND second moments (loss)
        bf_r = BilinearForm(F)
        bf_r += x * u * v * dx
        mat_r = bf_r.Assemble().mat
        self.Mr = mat_r
        self.Mx_np = np.asarray(mat_r.ToDense())
        g1 = GridFunction(F)
        g1.Interpolate(1.0)
        self.g1_vec = g1.vec

        # P1 projection for nodal A values (this build: no point eval)
        F1 = H1(mesh, order=1)
        prod = ProductSpace(F1, F)
        up = prod.TrialFunction()
        vp = prod.TestFunction()
        bf_c = BilinearForm(prod)
        bf_c += up[1] * vp[0] * dx
        self.coup = bf_c.Assemble().mat
        u1 = F1.TrialFunction()
        v1 = F1.TestFunction()
        bf_11 = BilinearForm(F1)
        bf_11 += u1 * v1 * dx
        self.m11 = bf_11.Assemble().mat
        self.m11_inv = self.m11.Inverse(inverse="sparsecholesky")
        self.n1 = self.m11.height

    def solve(self):
        """Imposes A(a)=1 (axis natural); returns (a_vec, b_vec) arrays.

        Hierarchical P2 layout: dofs 0..n hold the vertex values at the
        graded nodes r_j; dofs n+1..2n are element bubbles. Block system
        [[M_a, M_b], [-M_b, M_a]] from a(A,v) = int [(1/mu)A'v' - jw s A v] r dr.
        """
        N = self.N
        S = np.block([
            [self.Ma_np, self.Mb_np],
            [-self.Mb_np, self.Ma_np],
        ])
        rhs = np.zeros(2 * N)
        for k, c in ((self.n, 1.0), (N + self.n, 0.0)):
            if c != 0.0:
                rhs -= S[:, k] * c
            S[:, k] = 0.0
            S[k, :] = 0.0
            S[k, k] = 1.0
            rhs[k] = c
        x = np.linalg.solve(S, rhs)
        return x[:N].copy(), x[N:].copy()

    def p1_values(self, vec_np):
        """P1 nodal values (n+1 graded nodes) of the P2 field via L2 proj."""
        n1, N = self.n1, self.N
        e = np.zeros(n1 + N)
        e[n1:] = vec_np
        ev = self.coup.CreateVector()
        ev.data = self.coup * e
        b = np.array([ev[i] for i in range(n1)])
        x1v = self.m11.CreateVector()
        x1v.data = self.m11_inv * b
        return np.array([x1v[i] for i in range(n1)])

    def _r_integral(self, vec_np):
        """FIRST moment int field * r dr (mass-with-r, thermal idiom)."""
        v = _to_ngvector(self.Mr, vec_np)
        q = self.Mr.CreateVector()
        self.Mr.Mult(v, q)
        return float(q.InnerProduct(self.g1_vec))

    def current(self, a_vec, b_vec):
        """I_complex = 2*pi*(-j*omega*sigma)*int A r dr (no length factor)."""
        q_re = self._r_integral(a_vec)
        q_im = self._r_integral(b_vec)
        i_re = 2.0 * math.pi * self.beta_w * q_im
        i_im = -2.0 * math.pi * self.beta_w * q_re
        return i_re, i_im

    def losses(self, a_vec, b_vec):
        """Time-averaged loss P [W] for the given (amplitude) field.

        P = pi*L_z*omega^2*sigma * int |A|^2 r dr  (SECOND moment:
        p_avg = (1/2)*rho_e*|J|^2, J = -j*omega*sigma*A, rho_e = 1/sigma).
        """
        q_tot = float(a_vec @ self.Mx_np @ a_vec) + float(b_vec @ self.Mx_np @ b_vec)
        return math.pi * self.lz * self.omega ** 2 * SIGMA_CU * q_tot


def solve_normalized(f_hz, n=MESH_NX):
    """Full E2 pipeline at one frequency.

    Solves with A(a)=1, scales to total current amplitude I0_A (complex
    scaling factor I0/I), and returns the solver, the normalized real/imag
    coefficient arrays, the complex current and R_ac/R_dc.
    """
    sol = SkinSolver(f_hz, n=n)
    a_vec, b_vec = sol.solve()
    i_re, i_im = sol.current(a_vec, b_vec)
    i2 = i_re * i_re + i_im * i_im
    s_re = (I0_A * i_re) / i2            # Re(I0/I)
    s_im = (-I0_A * i_im) / i2           # Im(I0/I)
    a_fin = s_re * a_vec - s_im * b_vec  # A_fin = (s_re + j*s_im)*(a + j*b)
    b_fin = s_re * b_vec + s_im * a_vec
    p = sol.losses(a_fin, b_fin)
    r_ac = 2.0 * p / I0_A ** 2
    r_dc = sol.lz / (SIGMA_CU * math.pi * sol.a ** 2)
    return {"solver": sol, "a_vec": a_fin, "b_vec": b_fin,
            "I_re": i_re, "I_im": i_im, "ratio": r_ac / r_dc}


def ratio_fem(f_hz, n=MESH_NX):
    """R_ac/R_dc from the FEM solve at frequency f (mesh of n elements)."""
    return solve_normalized(f_hz, n=n)["ratio"]
