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


def _compile(polys):
    """Float evaluator z -> [p(z) for p in polys], z = (t, states...), vectorised."""
    exps, rows, cols, coefs = [], [], [], []
    for i, fi in enumerate(polys):
        for e, c in fi.terms.items():
            rows.append(i)
            cols.append(len(exps))
            exps.append(e)
            coefs.append(float(c))
    width = len(polys[0].names) if polys else 0
    E = np.array(exps, dtype=float).reshape(-1, width)
    C = np.zeros((len(polys), len(exps)))
    C[rows, cols] = coefs
    used = [j for j in range(width) if E.size and np.any(E[:, j])]
    E = E[:, used]

    def evaluate(z):
        return C @ np.prod(np.asarray(z)[used] ** E, axis=1) if E.size else C.sum(axis=1)
    return evaluate


def _numeric_rhs(model, theta):
    f, u0 = model.specialise(tuple(parse_rational(v) for v in theta))
    # One exponent matrix for every monomial of every component: f = C @ prod(z**E).
    exps, rows, cols, coefs = [], [], [], []
    for i, fi in enumerate(f):
        for e, c in fi.terms.items():
            rows.append(i)
            cols.append(len(exps))
            exps.append(e)
            coefs.append(float(c))
    width = 1 + len(f)
    E = np.array(exps, dtype=float).reshape(-1, width)
    C = np.zeros((len(f), len(exps)))
    C[rows, cols] = coefs
    used = [j for j in range(width) if E.size and np.any(E[:, j])]
    E = E[:, used]

    def rhs(t, u):
        z = np.concatenate([[t], u])[used]
        return C @ np.prod(z ** E, axis=1) if E.size else C.sum(axis=1)

    return rhs, np.array(u0, dtype=float)


def _simulate_rational(model, theta, horizon, rtol, atol, method="DOP853"):
    """Integrate the original rational system, then fill auxiliary states as 1/arg.

    Lifting 1/D adds directions that are stiff off the invariant manifold, so
    the original equations take far fewer steps. Returns None to fall back.
    """

    th = tuple(parse_rational(v) for v in theta)
    nu = len(model.user_states)
    u0 = np.array([float(lo) for lo, _ in model.initial_enclosure(th)[:nu]])
    compiled = _cached_float(model)
    if compiled is not None:
        pf = [float(v) for v in th]

        def rhs(t, u, f=compiled[0]):
            return f(t, u.tolist(), pf)
    else:
        fr = model.specialise_rational(th)
        num, den = _compile([n for n, _ in fr]), _compile([d for _, d in fr])

        def rhs(t, u):
            z = np.concatenate([[t], u])
            return num(z) / den(z)

    sol = _integrate(rhs, float(horizon), u0, rtol, atol, method)
    if not sol.success or not np.all(np.isfinite(sol.y)):
        return None
    vals = {k: v for k, v in zip(model.params, th, strict=True)}
    if model.lifted.derived:
        from .elementary import derived_values
        vals.update(derived_values(model.lifted, vals))
    keep = ("t", *model.states)
    args = [_compile([arg.substitute(vals, keep)]) for _, _, arg in model.lifted.atoms]
    n = len(model.states)

    def full(t):
        scalar = np.ndim(t) == 0
        ts = np.atleast_1d(np.asarray(t, dtype=float))
        user = np.atleast_2d(sol.sol(ts).reshape(nu, -1))
        out = np.zeros((n, ts.size))
        out[:nu] = user
        for col, tc in enumerate(ts):
            z = np.concatenate([[tc], out[:, col]])
            for k, arg in enumerate(args):
                z[1 + nu + k] = out[nu + k, col] = 1.0 / arg(z)[0]
        return out[:, 0] if scalar else out
    return full


_FLOAT_CACHE: dict = {}
_DOP_MAX_CALLS = 100_000


def _cached_float(model):
    """_compile_float(model), compiled once per model object."""
    hit = _FLOAT_CACHE.get(id(model))
    if hit is not None and hit[0] is model:
        return hit[1]
    if len(_FLOAT_CACHE) > 64:
        _FLOAT_CACHE.clear()
    compiled = _compile_float(model)
    _FLOAT_CACHE[id(model)] = (model, compiled)
    return compiled


def _integrate(rhs, horizon, u0, rtol, atol, method):
    """Dense solution; DOP853 falls back to LSODA when the problem is stiff.

    An explicit method on a stiff system takes a huge number of tiny steps.
    Past ``_DOP_MAX_CALLS`` evaluations the same tolerances are handed to
    LSODA (stiff switching). Candidates are untrusted: the checker decides.
    """
    from scipy.integrate import solve_ivp

    if method != "DOP853":
        return solve_ivp(rhs, (0., horizon), u0, method=method, rtol=rtol, atol=atol,
                         dense_output=True)
    calls = [0]

    def capped(t, u):
        calls[0] += 1
        if calls[0] > _DOP_MAX_CALLS:
            raise _ScreenAbort
        return rhs(t, u)
    try:
        return solve_ivp(capped, (0., horizon), u0, method="DOP853", rtol=rtol, atol=atol,
                         dense_output=True)
    except _ScreenAbort:
        return solve_ivp(rhs, (0., horizon), u0, method="LSODA", rtol=rtol, atol=atol,
                         dense_output=True)


def simulate(model: ODEModel, theta, horizon, rtol=1e-12, atol=1e-14, method="DOP853"):
    """Dense solution on [0, horizon] (DOP853 by default); integration failure raises."""

    horizon = parse_rational(horizon)
    if horizon <= 0:
        raise ValueError("horizon must be positive")
    if getattr(model, "rational", None) is not None and all(
            kind == "inv" for _, kind, _ in model.lifted.atoms):
        try:
            dense = _simulate_rational(model, theta, horizon, rtol, atol, method)
        except (ProblemError, ValueError, ZeroDivisionError, FloatingPointError):
            dense = None
        if dense is not None:
            return dense
    compiled = _cached_float(model) if model.lifted is None else None
    if compiled is not None:
        pf = [float(parse_rational(v)) for v in theta]
        u0 = np.array([float(lo) for lo, _ in model.initial_enclosure(
            tuple(parse_rational(v) for v in theta))], dtype=float)

        def rhs(t, u, f=compiled[0]):
            return f(t, u.tolist(), pf)
    else:
        rhs, u0 = _numeric_rhs(model, theta)
    sol = _integrate(rhs, float(horizon), u0, rtol, atol, method)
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


def _magnitude_scales(dense, horizon, n):
    """Each state's own peak magnitude, floored only far below the largest.

    Unlike _auto_scales this keeps small compartments (hundreds of people in a
    population of millions) on their own scale, which is what makes the
    weighted log-norm small for epidemic and immunology models.
    """
    magnitude = np.max(np.abs(dense(np.linspace(0, float(horizon), 65))), axis=1)[:n]
    floor = max(1e-12, float(np.max(magnitude)) * 1e-9)
    return tuple(Fraction(f'{max(floor, float(v)):.8g}') for v in magnitude)


def _lognorm_scales(problem, theta, dense, horizon, samples=65):
    """Diagonal weights that (heuristically) minimise the worst weighted log-norm.

    In the weighted max norm the log-norm row bound is
    ``A_ii + sum_j |A_ij| w_j / w_i``; its maximum over rows and sample times is
    convex in ``log w``, so a smoothed minimisation finds good weights. Only the
    exact checker's verdict on the resulting candidate matters; these weights
    are untrusted. Returns a list of one or two weight vectors (see the end),
    or None if the Jacobian cannot be sampled.
    """
    from scipy.optimize import minimize
    try:
        f, _ = problem.model.specialise(tuple(parse_rational(v) for v in theta))
    except (ProblemError, ValueError):
        return None
    states = problem.model.states
    n = len(states)
    ts = np.linspace(0, float(horizon), samples)
    x = dense(ts)                                   # (n, samples)
    if not np.all(np.isfinite(x)):
        return None
    jac = np.zeros((samples, n, n))
    for i in range(n):
        for j, s in enumerate(states):
            d = f[i].diff(s)
            names = d.names
            for e, c in d.terms.items():
                term = np.full(samples, float(c))
                for name, k in zip(names, e, strict=True):
                    if k:
                        term = term * (ts if name == 't' else x[states.index(name)]) ** k
                jac[:, i, j] += term
    diag = np.einsum('sii->si', jac)
    off = np.abs(jac)
    off[:, range(n), range(n)] = 0
    if not np.all(np.isfinite(off)):
        return None
    scale = max(1.0, float(np.max(np.abs(jac))))

    def worst(y, beta):
        ratio = np.exp(y[None, :] - y[:, None])        # w_j / w_i
        rows = (diag + np.einsum('sij,ij->si', off, ratio)) / scale
        m = rows.max()
        # A mild pull toward magnitude weights: shrinking a state's weight
        # without bound also shrinks its tube and inflates its residual term.
        return (m + np.log(np.exp(beta * (rows - m)).sum()) / beta
                + 1e-4 * float(np.sum((y - y_mag) ** 2)))

    y0 = np.log(np.maximum(np.max(np.abs(x), axis=1), 1e-9))
    y = y0 - y0[0]
    y_mag = y.copy()
    for beta in (10.0, 100.0, 1000.0):
        res = minimize(lambda z, b=beta: worst(np.concatenate([[0.0], z]), b), y[1:],
                       method='L-BFGS-B', bounds=[(-40, 40)] * (n - 1))
        y = np.concatenate([[0.0], res.x])
    # The optimum fixes the weights only up to a common factor. Two choices:
    # largest weight 1 (states of order one), and every state's tube at least
    # proportional to its own magnitude (states in the thousands or millions,
    # where a unit-scale tube is far below the candidate's own rounding).
    unit = np.maximum(np.exp(y - y.max()), 1e-12)
    magnitude = np.max(np.abs(x), axis=1)
    magnitude = np.maximum(magnitude, max(1e-6, float(np.max(magnitude)) * 1e-3))
    sized = np.exp(y) * float(np.max(magnitude / np.exp(y)))
    out = [tuple(Fraction(f'{v:.6g}') for v in unit)]
    if np.max(np.abs(np.log(sized / unit))) > np.log(10):
        out.append(tuple(Fraction(f'{v:.6g}') for v in sized))
    return out


def _rational_candidates(problem, theta, dense, horizon, segments, degree, max_segments,
                         radii, bits, depth, scales):
    """Direct rational tubes (THEORY Theorem 13): candidates for the user's states only.

    Rational models avoid the expanding directions that lifting 1/D adds. Meshes
    double up to ``max_segments``; returns the last (candidate, report) or None.
    """
    nu = len(problem.model.user_states)
    if isinstance(scales, str) or scales is None:
        # Magnitude weights last: models that already succeed run exactly as before.
        weights = [None, _auto_scales(dense, horizon, nu), _magnitude_scales(dense, horizon, nu)]
    elif len(scales) == nu:
        weights = [tuple(scales)]
    else:
        return None
    best = None
    segs, deg = segments, degree
    while True:
        breaks, pieces = _pieces(problem.model, dense, horizon, segs, deg, bits)
        pieces = tuple(ps[:nu] for ps in pieces)
        for w in weights:
            kwargs = {} if w is None else {"scales": tuple(parse_rational(v) for v in w)}
            for d in radii:
                cand = ODECandidate(breaks, pieces, d, **kwargs)
                rep = check_witness_ode(problem, theta, cand, depth)
                best = (cand, rep)
                if rep.verdict in (Verdict.VALID, Verdict.INVALID):
                    return best
        if segs >= max_segments:
            return best
        segs = min(max_segments, 2 * segs)
        deg = max(6, min(deg, 10))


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
        n = len(problem.model.states)
        weights = [None, _auto_scales(dense, horizon, n), _magnitude_scales(dense, horizon, n)]
        if n > 1:
            optimal = _lognorm_scales(problem, theta, dense, horizon)
            if optimal is not None:
                weights[1:1] = optimal
    else:
        weights = [scales]
    best = None
    if getattr(problem.model, "rational", None) is not None:
        best = _rational_candidates(problem, theta, dense, horizon, segments, degree,
                                    max(max_segments, 512), radii, bits, depth, scales)
        if best is not None and best[1].verdict in (Verdict.VALID, Verdict.INVALID):
            return best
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
        n = len(problem.model.states)
        weights = [_auto_scales(dense, horizon, n), _magnitude_scales(dense, horizon, n), None]
        if n > 1:
            optimal = _lognorm_scales(problem, theta, dense, horizon)
            if optimal is not None:
                weights[0:0] = optimal
    elif isinstance(scales, str):
        # Graded meshes are for stiff transients: weighted norms first.
        weights = [w for w in weights if w is not None] + [None]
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


_SCREEN_METHOD = "LSODA"
_SCREEN_MAX_CALLS = 200_000


class _ScreenAbort(Exception):
    """A screening simulation stopped early (never raised past _fast_forward)."""


def _float_ops():
    import math

    def pw(x, k):
        try:
            return x ** k
        except OverflowError:
            return math.inf if x > 0 or k % 2 == 0 else -math.inf
        except ZeroDivisionError:
            return math.nan

    def dv(a, b):
        return a / b if b else math.nan

    def ex(x):
        try:
            return math.exp(x)
        except OverflowError:
            return math.inf

    return {"_pw": pw, "_dv": dv, "_ex": ex, "_sin": math.sin, "_cos": math.cos}


def _node_source(node, local):
    kind = node[0]
    if kind == "num":
        return repr(float(node[1]))
    if kind == "var":
        return local[node[1]]
    if kind == "neg":
        return f"(-{_node_source(node[1], local)})"
    if kind in ("add", "sub", "mul"):
        op = {"add": "+", "sub": "-", "mul": "*"}[kind]
        return f"({_node_source(node[1], local)} {op} {_node_source(node[2], local)})"
    if kind == "div":
        return f"_dv({_node_source(node[1], local)}, {_node_source(node[2], local)})"
    if kind == "pow":
        return f"_pw({_node_source(node[1], local)}, {int(node[2])})"
    if kind in ("exp", "sin", "cos"):
        return f"_{kind[:3] if kind != 'exp' else 'ex'}({_node_source(node[1], local)})"
    raise LookupError(kind)


def _compile_float(model):
    """Plain-float right-hand side f(t, u, p) and initial values u0(p) of the user's states.

    Generated once per model from the parsed expressions (the user's own
    equations, never the lifted system), so screening simulations skip all
    exact arithmetic. Untrusted: used only to search, never to prove.
    Returns None when an expression cannot be compiled.
    """
    from .elementary import _parse

    users, params = model.user_states, model.params
    names = ("t", *users, *params)
    local = {"t": "t", **{s: f"s{i}" for i, s in enumerate(users)},
             **{q: f"p{j}" for j, q in enumerate(params)}}
    texts = (model.source_rhs if model.lifted is not None
             else tuple(r.to_string() for r in model.rhs))
    try:
        rhs = [_node_source(_parse(text, names), local) for text in texts]
        init = [_node_source(_parse(v.to_string(), params), local) for v in model.initial]
    except (LookupError, ValueError, ArithmeticError):
        return None
    unpack_s = "".join(f"s{i}, " for i in range(len(users)))
    unpack_p = "".join(f"p{j}, " for j in range(len(params)))
    source = (f"def rhs(t, u, p):\n    {unpack_s or '_'} = u\n"
              f"    {unpack_p or '_'} = p\n    return [{', '.join(rhs)}]\n"
              f"def init(p):\n    {unpack_p or '_'} = p\n    return [{', '.join(init)}]\n")
    scope = _float_ops()
    exec(compile(source, "<twindex float model>", "exec"), scope)  # noqa: S102
    return scope["rhs"], scope["init"]


def _fast_forward(problem, method):
    """Measurement predictions from plain-float simulations, or None if unavailable."""
    from scipy.integrate import solve_ivp

    compiled = _compile_float(problem.model)
    if compiled is None:
        return None
    rhs, init = compiled
    model = problem.model
    nu = len(model.user_states)
    times = sorted({float(t) for t, _, _ in problem.measurements})
    where = {t: k for k, t in enumerate(times)}
    horizon = max(float(problem.horizon), 1e-6)
    rows = []
    for t, name, _ in problem.measurements:
        obs = model.observable(name)
        rows.append((where[float(t)], [(float(c), np.array(e[:nu], dtype=float))
                                       for e, c in obs.terms.items()]))

    def forward(theta):
        p = [float(v) for v in theta]
        u0 = np.array(init(p), dtype=float)
        if not np.all(np.isfinite(u0)):
            raise RuntimeError("nonfinite initial value")
        calls = [0]

        def guarded(t, u):
            # LSODA can creep towards a finite-time blow-up for minutes; a
            # screening evaluation gives up instead (a failed evaluation).
            calls[0] += 1
            values = u.tolist()
            if calls[0] > _SCREEN_MAX_CALLS or not all(abs(v) < 1e100 for v in values):
                raise _ScreenAbort
            return rhs(t, values, p)

        try:
            sol = solve_ivp(guarded, (0., horizon), u0, method=method, rtol=1e-10,
                            atol=1e-13, t_eval=times)
        except _ScreenAbort:
            raise RuntimeError("integration failed: blow-up or too many steps") from None
        if not sol.success or sol.y.shape[1] != len(times) or not np.all(np.isfinite(sol.y)):
            raise RuntimeError(f"integration failed: {sol.message}")
        y = sol.y.T
        return np.array([sum(c * np.prod(y[k] ** e) for c, e in terms)
                         for k, terms in rows])
    return forward


def ode_forward(problem):
    """Float measurement adapter for audit_model; never produces proof."""
    fast = _fast_forward(problem, _SCREEN_METHOD)
    if fast is not None:
        return fast

    def forward(theta):
        exact = tuple(Fraction(str(float(v))) for v in theta)
        # Screening only (never proof): 1e-10 is far below any noise bound and
        # several times cheaper than the 1e-12 used to fit exact candidates.
        dense = simulate(problem.model, exact, max(problem.horizon, Fraction(1, 10**6)),
                         rtol=1e-10, atol=1e-13, method=_SCREEN_METHOD)
        values = []
        for t, name, _ in problem.measurements:
            u = dense(float(t))
            obs = problem.model.observable(name)
            user = u[:len(obs.names)]          # observables use the user's states only
            values.append(sum(float(c) * np.prod(user**np.array(e))
                              for e, c in obs.terms.items()))
        return np.array(values)
    return forward


def _inward_proposals(problem, forward, end, ref, lo, hi):
    """Points with the target moved toward ``ref`` and the rest re-fitted (untrusted)."""
    from scipy.optimize import minimize
    k = problem.target
    data = np.array([float(y) for _, _, y in problem.measurements])
    eps = np.array([float(problem.bound(i)) for i in range(len(data))])
    free = [j for j in range(len(end)) if j != k and hi[j] > lo[j]]
    out = []
    for frac in (1e-3, 1e-2, 5e-2):
        theta = end.copy()
        theta[k] = end[k] + frac * (ref[k] - end[k])

        def worst(z, theta=theta):
            trial = theta.copy()
            trial[free] = np.clip(z, lo[free], hi[free])
            try:
                return float(np.max(np.abs(forward(trial) - data) / eps))
            except (RuntimeError, ValueError, FloatingPointError):
                return np.inf
        if free:
            res = minimize(worst, theta[free], method='Nelder-Mead',
                           options={'xatol': 1e-10, 'fatol': 1e-12, 'maxiter': 400})
            theta[free] = np.clip(res.x, lo[free], hi[free])
        if worst(theta[free]) < 1:
            out.append(theta)
    return out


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
                        estimate=estimate, starts=starts, targets=[problem.target],
                        failed=(RuntimeError, ArithmeticError),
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
    # Endpoints found numerically sit exactly on the noise boundary, where exact
    # rounding tips them outside. Step the target inward and re-fit the others
    # (minimax misfit) so the proposal keeps a margin but stays on the ridge.
    for key in ('low', 'high'):
        if row.get(key):
            proposals += _inward_proposals(problem, forward, np.array(row[key]['theta']),
                                           ref, lo, hi)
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
