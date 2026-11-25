"""Reference integrators for the winding-resistance thermal ODE.

Solves  dR/dt = beta * i(t)^2 * R,  R(0) = R0,
whose exact solution is R(t) = R0 * exp(beta * J(t)), J(t) = int_0^t i^2 dtau
(docs/theory.md, Section 3). Two schemes are implemented and analyzed:

- exp_integrator:      docs/theory.md Section 4 (CPEJIC exponential Joule
                       integrator; pole-free, exact for piecewise-constant i^2).
- rational_integrator: docs/theory.md Section 5 (legacy backward-Euler
                       rational scheme; pole at x_k = 1, negative R beyond it).

Contract: both functions accept per-step mean-square values
i2_samples[k] = i_k^2 [A^2] (the value of i^2 used over step k), a uniform
step dt [s], the frozen thermal parameter beta [1/(A^2*s)] (import it from
src/instance.py), and the initial resistance R0 [Ohm]. For smooth currents,
passing midpoint samples i(t_k + dt/2)^2 makes the exponential scheme's only
error source the O(dt^2) quadrature of i^2 (theory.md Section 4).
"""
import math


def exp_integrator(i2_samples, dt, beta, R0):
    """Exponential Joule-integrator update R_k = R_{k-1} * exp(beta*i_k^2*dt).

    Theory: docs/theory.md Section 4 (pole-free theorem). For all dt > 0 and
    all real i_k the state stays strictly positive and finite; the scheme is
    exact for piecewise-constant i^2 and monotone nondecreasing in the
    discrete Joule integral J_disc = sum(i_k^2 * dt).

    Args:
        i2_samples: sequence of per-step mean-square current values [A^2].
        dt: uniform time step [s], must be > 0.
        beta: frozen thermal parameter [1/(A^2*s)] (src/instance.BETA_PER_A2_S).
        R0: initial (cold) resistance [Ohm], must be > 0.

    Returns:
        List of length len(i2_samples) with the states R_1 .. R_N [Ohm].
    """
    out = []
    r = float(R0)
    for i2 in i2_samples:
        x = beta * float(i2) * dt
        r = r * math.exp(x)
        out.append(r)
    return out


def rational_integrator(i2_samples, dt, beta, R0):
    """Legacy backward-Euler update R_k = R_{k-1} / (1 - x_k), x_k = beta*i_k^2*dt.

    Theory: docs/theory.md Section 5 (rational scheme pathology). The scheme
    has a pole at x_k = 1 and yields negative resistance for x_k > 1. Such
    steps are recorded as None (pole/negative event) instead of raising, and
    the state is considered lost: all subsequent entries are None as well.

    Args:
        i2_samples: sequence of per-step mean-square current values [A^2].
        dt: uniform time step [s], must be > 0.
        beta: frozen thermal parameter [1/(A^2*s)] (src/instance.BETA_PER_A2_S).
        R0: initial (cold) resistance [Ohm], must be > 0.

    Returns:
        List of length len(i2_samples) with states R_1 .. R_N [Ohm]; entries
        are None from the first pole/negative event onward.
    """
    out = []
    r = float(R0)
    lost = False
    for i2 in i2_samples:
        if lost:
            out.append(None)
            continue
        x = beta * float(i2) * dt
        denom = 1.0 - x
        if denom <= 0.0:
            out.append(None)
            lost = True
        else:
            r = r / denom
            out.append(r)
    return out
