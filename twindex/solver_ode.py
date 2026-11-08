"""Untrusted ODE numerics: high-accuracy integration and exact piecewise candidates.

Integrates u' = F(t, u; theta) with SciPy's DOP853 at tight tolerances, then
interpolates each state on each segment at Chebyshev points, rounds the Chebyshev
coefficients to dyadic rationals and converts them to exact monomials in the local
variable tau in [0, 1]. Nothing here is trusted; ``twindex.ode`` decides.
"""

from fractions import Fraction

import numpy as np
from numpy.polynomial import chebyshev as cheb

from .ode import ODECandidate, ODEModel, ODEProblem, check_witness_ode
from .poly import Poly
from .rational import parse_rational
from .solver2 import _exact_shifted_cheb_to_monomial

__all__ = ["simulate", "candidate_ode", "fit_witness_ode"]


def _numeric_rhs(model, theta):
    f, u0 = model.specialise([parse_rational(v) for v in theta])
    compiled = []
    for fi in f:
        terms = [(np.array(e), float(c)) for e, c in fi.terms.items()]
        compiled.append(terms)

    def rhs(t, u):
        z = np.concatenate([[t], u])
        return [sum(c * np.prod(z**e) for e, c in terms) for terms in compiled]

    return rhs, [float(v) for v in u0]


def simulate(model: ODEModel, theta, horizon, rtol=1e-13, atol=1e-15):
    """Dense numerical solution (SciPy OdeSolution) on [0, horizon]."""
    from scipy.integrate import solve_ivp

    rhs, u0 = _numeric_rhs(model, theta)
    sol = solve_ivp(rhs, (0.0, float(horizon)), u0, method="DOP853", rtol=rtol, atol=atol,
                    dense_output=True)
    if not sol.success:
        raise RuntimeError(f"integration failed: {sol.message}")
    return sol.sol


def candidate_ode(model: ODEModel, theta, horizon, segments=8, degree=14,
                  delta=Fraction(1, 10**5), bits=52) -> ODECandidate:
    """Exact piecewise polynomial candidate with equal segments on [0, horizon]."""
    horizon = parse_rational(horizon)
    dense = simulate(model, theta, horizon)
    breaks = [horizon * k / segments for k in range(segments + 1)]
    x = np.cos(np.pi * np.arange(degree + 1) / degree)
    scale = 1 << bits
    pieces = []
    for k in range(segments):
        a, b = float(breaks[k]), float(breaks[k + 1])
        vals = np.atleast_2d(dense(a + (b - a) * (x + 1) / 2))
        row = []
        for i in range(len(model.states)):
            c = cheb.chebfit(x, vals[i], degree)
            row.append(Poly(_exact_shifted_cheb_to_monomial(
                [Fraction(round(float(v) * scale), scale) for v in c])))
        pieces.append(tuple(row))
    return ODECandidate(tuple(breaks), tuple(pieces), parse_rational(delta))


def fit_witness_ode(problem: ODEProblem, theta, segments=8, degree=14, deltas=None):
    """Try tube radii from small to large; return (candidate, report) of the best try."""
    deltas = deltas or [Fraction(1, 10**k) for k in (8, 6, 5, 4, 3, 2)]
    best = None
    for d in deltas:
        cand = candidate_ode(problem.model, theta, problem.horizon, segments, degree, d)
        rep = check_witness_ode(problem, theta, cand)
        if best is None or rep.verdict.value in ("VALID", "INVALID"):
            best = (cand, rep)
        if rep.verdict.value in ("VALID", "INVALID"):
            break
    return best
