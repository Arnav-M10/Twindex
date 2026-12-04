"""Untrusted ODE integration, adaptive exact candidates, and twin search.

Requires ``twindex[general]``. Numerical success is only a proposal; every
returned certified witness or pair passes the exact ODE checker.
"""

from fractions import Fraction

import numpy as np
from numpy.polynomial import chebyshev as cheb

from .checker import Verdict
from .general import audit_model
from .model import ProblemError
from .ode import (
    ODECandidate,
    ODEModel,
    ODEProblem,
    _propagate,
    _segment_bounds,
    _up,
    check_pair_ode,
    check_witness_ode,
)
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


def _fit_segment(model, dense, a, b, degree, bits):
    """Dyadic Chebyshev fit of every state on [a, b], as exact local monomials in tau."""
    x = np.cos(np.pi * np.arange(degree + 1) / degree)
    scale = 1 << bits
    vals = np.atleast_2d(dense(float(a) + float(b - a) * (x + 1) / 2))
    if not np.all(np.isfinite(vals)):
        raise RuntimeError("nonfinite dense solution")
    row = []
    for i in range(len(model.states)):
        c = cheb.chebfit(x, vals[i], degree)
        row.append(Poly(_exact_shifted_cheb_to_monomial(
            [Fraction(round(float(v) * scale), scale) for v in c])))
    return tuple(row)


def _pieces(model, dense, horizon, segments, degree, bits):
    breaks = tuple(horizon * k / segments for k in range(segments + 1))
    pieces = [_fit_segment(model, dense, a, b, degree, bits)
              for a, b in zip(breaks[:-1], breaks[1:], strict=True)]
    return breaks, tuple(pieces)


def _adaptive_candidate(problem, theta, dense, horizon, start, degree, delta, scales,
                        bits, depth, budget):
    """Checker-guided graded mesh for stiff or fast transients (untrusted).

    Walks the segments in order with the checker's own per-segment bounds
    (THEORY Theorem 11) and bisects any segment whose tube test fails, so short
    segments concentrate where the log-norm or the residual is large (boundary
    layers, relaxation jumps). Returns a candidate, or None when ``budget``
    segments do not suffice. The caller replays the result with the full checker.
    """
    model = problem.model
    n = len(model.states)
    try:
        f, _ = model.specialise(theta)
        enc = model.initial_enclosure(theta)
    except ProblemError:
        return None
    jac = [[f[i].diff(s) for s in model.states] for i in range(n)]
    w = tuple(scales) if scales is not None else (Fraction(1),) * n
    segs = [(horizon * k / start, horizon * (k + 1) / start) for k in range(start)]
    pieces: list[tuple[Poly, ...]] = []
    floor = horizon / start / (1 << 12)   # at most 12 bisections of any starting segment
    e_end = None                          # propagated error at the end of the last good segment
    stalled = None                        # (start, h-dependent tube part) of the last bisection
    k = 0
    while k < len(segs):
        a, b = segs[k]
        h = b - a
        ps = _fit_segment(model, dense, a, b, degree, bits)
        if k == 0:
            e = _up(max(max(abs(ps[i](0) - lo), abs(ps[i](0) - hi)) / w[i]
                        for i, (lo, hi) in enumerate(enc)))
        else:
            e = _up(e_end + max(abs(ps[i](0) - pieces[-1][i](1)) / w[i] for i in range(n)))
        if e >= delta:
            return None      # the tube condition tends to e < delta as h -> 0: hopeless
        rho, mu = (_up(v) for v in _segment_bounds(f, jac, a, h, ps, delta, w, depth))
        mup = max(mu, Fraction(0))
        need = (e + rho * h) / (1 - mup * h) if mup * h < 1 else None
        if need is not None and need < delta:
            pieces.append(ps)
            e_end = _up(_propagate(e, rho, mu, h))
            stalled = None
            k += 1
            continue
        if len(segs) >= budget or h <= floor:
            return None
        # Bisection can only shrink the h-dependent part of the tube quantity; the
        # entry error e is fixed. If halving no longer shrinks that part, the
        # residual has hit the candidate's rounding floor.
        excess = None if need is None else need - e
        if excess is not None and stalled is not None and stalled[0] == a \
                and excess > stalled[1] * 9 / 10:
            return None
        if excess is not None:
            stalled = (a, excess)
        mid = a + h / 2
        segs[k:k + 1] = [(a, mid), (mid, b)]
    breaks = (segs[0][0], *(b for _, b in segs))
    kwargs = {} if scales is None else {"scales": tuple(scales)}
    return ODECandidate(breaks, tuple(pieces), delta, **kwargs)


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
                    *, max_segments=128, max_degree=26, bits=52, depth=6, scales=None,
                    adaptive_segments=None):
    """Checker-guided tube, segment and degree refinement; return (candidate, report).

    Uniform meshes are tried first. If they end INCONCLUSIVE because a tube
    test failed (not at the measurements) and ``adaptive_segments`` > 0
    (default ``4 * max_segments``, at most 2000), a graded mesh of at most
    that many segments is built by bisecting the
    segments whose tube test fails (stiff transients),
    at the largest degree tried, with state-magnitude weights and then unit
    weights (only the given weights if ``scales`` is set); 0 disables this
    fallback.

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
    if adaptive_segments is None:
        adaptive_segments = min(2000, 4 * max_segments)
    _integer(adaptive_segments, "adaptive_segments", 0, 2000)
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
    tubes_held = False      # some uniform mesh passed every tube test (Theorem 11)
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
                tubes_held = tubes_held or "measurements" in rep.details
        if segments == max_segments and degree == max_degree:
            break
        segments = min(max_segments, 2 * segments)
        degree = min(max_degree, degree + 4)
    # The graded mesh only bisects segments whose tube test fails. When a
    # uniform mesh already passed every tube, the remaining question is at the
    # measurements, which grading cannot settle.
    if not adaptive_segments or best is None or tubes_held:
        return best
    start = min(segments, adaptive_segments)
    if scales is None:
        # Stiff couplings between states of very different size make the
        # unweighted log-norm huge, so magnitude weights are tried first.
        weights = [_auto_scales(dense, horizon, len(problem.model.states)), None]
    # Tubes below 1e-7 sit at the rounding floor of 52-bit candidates and
    # essentially never validate after bisection, so the fallback skips them.
    graded_radii = [d for d in radii if d >= Fraction(1, 10**7)] or [max(radii)]
    for w in weights:
        ws = None if w is None else tuple(parse_rational(v) for v in w)
        for d in graded_radii:
            cand = _adaptive_candidate(problem, tuple(parse_rational(v) for v in theta),
                                       dense, horizon, start, degree, d, ws, bits, depth,
                                       adaptive_segments)
            if cand is None:
                continue
            rep = check_witness_ode(problem, theta, cand, depth)
            if rep.verdict in (Verdict.VALID, Verdict.INVALID):
                return cand, rep
            # Every tube held; the measurements themselves are undecided at this
            # error level, which other radii or weights would not change.
            return cand, rep
    return best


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
