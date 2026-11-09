"""Untrusted ODE integration, adaptive exact candidates, and twin search.

Requires ``twindex[general]``. Numerical success is only a proposal; every
returned certified witness or pair passes the exact ODE checker.
"""

from fractions import Fraction

import numpy as np
from numpy.polynomial import chebyshev as cheb

from .checker import Verdict
from .general import audit_model
from .ode import ODECandidate, ODEModel, ODEProblem, check_pair_ode, check_witness_ode
from .poly import Poly
from .rational import parse_rational
from .solver2 import _exact_shifted_cheb_to_monomial

__all__ = ["simulate", "candidate_ode", "fit_witness_ode", "find_pair_ode", "ode_forward"]


def _integer(value, name, lo, hi):
    if isinstance(value, bool) or not isinstance(value, int) or not lo <= value <= hi:
        raise ValueError(f"{name} must be an integer in {lo}..{hi}")
    return value


def _numeric_rhs(model, theta):
    f, u0 = model.specialise(tuple(parse_rational(v) for v in theta))
    compiled = [[(np.array(e), float(c)) for e, c in fi.terms.items()] for fi in f]

    def rhs(t, u):
        z = np.concatenate([[t], u])
        return [sum(c * np.prod(z**e) for e, c in terms) for terms in compiled]

    return rhs, np.array(u0, dtype=float)


def simulate(model: ODEModel, theta, horizon, rtol=1e-12, atol=1e-14):
    """Dense DOP853 solution on [0, horizon]; integration failure raises."""
    from scipy.integrate import solve_ivp

    horizon = parse_rational(horizon)
    if horizon <= 0:
        raise ValueError("horizon must be positive")
    rhs, u0 = _numeric_rhs(model, theta)
    sol = solve_ivp(rhs, (0., float(horizon)), u0, method="DOP853", rtol=rtol,
                    atol=atol, dense_output=True)
    if not sol.success or not np.all(np.isfinite(sol.y)):
        raise RuntimeError(f"integration failed: {sol.message}")
    return sol.sol


def _pieces(model, dense, horizon, segments, degree, bits):
    breaks = tuple(horizon * k / segments for k in range(segments + 1))
    x = np.cos(np.pi * np.arange(degree + 1) / degree)
    scale = 1 << bits
    pieces = []
    for a, b in zip(breaks[:-1], breaks[1:], strict=True):
        vals = np.atleast_2d(dense(float(a) + float(b - a) * (x + 1) / 2))
        if not np.all(np.isfinite(vals)):
            raise RuntimeError("nonfinite dense solution")
        row = []
        for i in range(len(model.states)):
            c = cheb.chebfit(x, vals[i], degree)
            row.append(Poly(_exact_shifted_cheb_to_monomial(
                [Fraction(round(float(v) * scale), scale) for v in c])))
        pieces.append(tuple(row))
    return breaks, tuple(pieces)


def candidate_ode(model: ODEModel, theta, horizon, segments=8, degree=14,
                  delta=Fraction(1, 10**5), bits=52, scales=None) -> ODECandidate:
    """Fit dyadic Chebyshev coefficients, then convert exactly to local monomials."""
    _integer(segments, "segments", 1, 2000)
    _integer(degree, "degree", 1, 120)
    _integer(bits, "bits", 8, 100)
    horizon = parse_rational(horizon)
    dense = simulate(model, theta, horizon)
    breaks, pieces = _pieces(model, dense, horizon, segments, degree, bits)
    kwargs = {} if scales is None else {"scales": tuple(parse_rational(v) for v in scales)}
    return ODECandidate(breaks, pieces, parse_rational(delta), **kwargs)


def _auto_scales(dense, horizon, n):
    # Normalize state magnitudes, with a floor to avoid huge weights for dormant states.
    magnitude = np.max(np.abs(dense(np.linspace(0, float(horizon), 33))), axis=1)
    floor = max(1e-6, float(np.max(magnitude)) * 1e-3)
    return tuple(Fraction(f'{max(floor, float(v)):.8g}') for v in magnitude[:n])


def fit_witness_ode(problem: ODEProblem, theta, segments=8, degree=14, deltas=None,
                    *, max_segments=128, max_degree=26, bits=52, depth=6, scales=None):
    """Checker-guided tube, segment and degree refinement; return (candidate, report).

    ``scales='auto'`` tries state-magnitude diagonal weights after unit weights.
    INVALID from exact measurement exclusion stops search for this theta. Exhausted
    sufficient bounds return INCONCLUSIVE, with no inference of identifiability.
    A zero-only measurement problem uses a small positive candidate horizon.
    """
    _integer(segments, "segments", 1, 2000)
    _integer(max_segments, "max_segments", segments, 2000)
    _integer(degree, "degree", 1, 120)
    _integer(max_degree, "max_degree", degree, 120)
    _integer(bits, "bits", 8, 100)
    radii = tuple(parse_rational(d) for d in (
        [Fraction(1, 10**k) for k in (8, 6, 5, 4, 3, 2)] if deltas is None else deltas))
    if not radii or any(d <= 0 for d in radii):
        raise ValueError("deltas must be a nonempty sequence of positive radii")
    horizon = max(problem.horizon, Fraction(1, 10**6))
    dense = simulate(problem.model, theta, horizon)
    if scales is None and getattr(problem.model, "lifted", None) is not None:
        scales = 'auto'      # auxiliary states (1/D, exp, sin) live on very different scales
    if isinstance(scales, str):
        if scales != 'auto':
            raise ValueError("scales must be None, 'auto', or positive exact values")
        weights = [None, _auto_scales(dense, horizon, len(problem.model.states))]
    else:
        weights = [scales]
    best = None
    while True:
        breaks, pieces = _pieces(problem.model, dense, horizon, segments, degree, bits)
        for w in weights:
            kwargs = {} if w is None else {"scales": tuple(parse_rational(v) for v in w)}
            for d in radii:
                cand = ODECandidate(breaks, pieces, d, **kwargs)
                rep = check_witness_ode(problem, theta, cand, depth)
                best = (cand, rep)
                if rep.verdict in (Verdict.VALID, Verdict.INVALID):
                    return best
        if segments == max_segments and degree == max_degree:
            return best
        segments = min(max_segments, 2 * segments)
        degree = min(max_degree, degree + 4)


def ode_forward(problem):
    """Float measurement adapter for audit_model; never produces proof."""
    def forward(theta):
        exact = tuple(Fraction(str(float(v))) for v in theta)
        dense = simulate(problem.model, exact, max(problem.horizon, Fraction(1, 10**6)))
        values = []
        for t, name, _ in problem.measurements:
            u = dense(float(t))
            obs = problem.model.observable(name)
            user = u[:len(obs.names)]          # observables use the user's states only
            values.append(sum(float(c) * np.prod(user**np.array(e))
                              for e, c in obs.terms.items()))
        return np.array(values)
    return forward


def find_pair_ode(problem, *, estimate=None, starts=2, max_iter=60, seed=0,
                  fit_options=None, _audit=None):
    """Audit flat directions/endpoints, then independently certify rounded proposals.

    Return ((theta1, candidate1), (theta2, candidate2), report, numerical_audit).
    Raise RuntimeError when no positive exact gap is certified; failure proves no U.
    """
    forward = ode_forward(problem)
    audit = _audit if _audit is not None else audit_model(
        forward, [y for _, _, y in problem.measurements], problem.box,
                        [problem.bound(i) for i in range(len(problem.measurements))],
                        estimate=estimate, starts=starts,
                        max_iter=max_iter, seed=seed)
    proposals = [audit.local['reference']]
    # Include both endpoints of the target search and exploratory near-null directions.
    row = audit.parameters[problem.target]
    for key in ('low', 'high'):
        if row.get(key):
            proposals.append(row[key]['theta'])
            proposals.append(.99 * np.array(row[key]['theta'])
                             + .01 * np.array(audit.local['reference']))
    lo, hi = np.array(problem.box, dtype=float).T
    ref = np.array(audit.local['reference'])
    for direction in audit.local['null_directions_scaled']:
        for step in (-.25, .25):
            proposals.append(np.clip(ref + step * (hi - lo) * direction, lo, hi))
    certified = []
    options = {} if fit_options is None else fit_options
    for values in proposals:
        theta = tuple(Fraction(f'{float(v):.12f}') for v in values)
        if any(not a <= t <= b for t, (a, b) in zip(theta, problem.box, strict=True)):
            continue
        if any(theta == t for t, _ in certified):
            continue
        try:
            cand, rep = fit_witness_ode(problem, theta, **options)
        except (RuntimeError, ArithmeticError):
            continue
        if rep.verdict is Verdict.VALID:
            certified.append((theta, cand))
    if len(certified) < 2:
        raise RuntimeError('No positive pair gap certified; no upper bound is claimed')
    certified.sort(key=lambda w: w[0][problem.target])
    w1, w2 = certified[0], certified[-1]
    gap = w2[0][problem.target] - w1[0][problem.target]
    rep = check_pair_ode(problem, w1, w2, gap, options.get('depth', 6))
    if gap <= 0 or rep.verdict is not Verdict.VALID:
        raise RuntimeError('No positive pair gap certified; no upper bound is claimed')
    return w1, w2, rep, audit
