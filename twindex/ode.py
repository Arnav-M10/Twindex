"""Certified checks for polynomial ODE systems (trusted core). THEORY Theorem 11.

    u'(t) = F(t, u; theta),   u(0) = u0(theta),   t in [0, T],

with F and u0 polynomial (any signs, any number of states), and linear observables
y = c . u + c0 measured at times t_i with a noise bound epsilon. This covers mass-action
chemical kinetics, compartment (SIR/SEIR) and pharmacokinetic models, Lotka-Volterra,
FitzHugh-Nagumo, Lorenz and every other polynomial vector field.

A witness is a piecewise polynomial candidate p (one polynomial per state on each
segment [b_k, b_k+1], in the local variable tau = (t - b_k)/h_k in [0, 1]) and a tube
radius delta. On segment k the checker certifies, in exact arithmetic,

    rho_k >= max_i sup |p_i'(t) - F_i(t, p(t))|                       (residual)
    mu_k  >= sup over the delta-tube of max_i (J_ii + sum_{j!=i} |J_ij|)  (log-norm)

with J = dF/du. If |u - p| <= delta, then e = u - p satisfies
D+|e|_inf <= mu_k |e|_inf + rho_k, so with E at the segment start and s = t - b_k

    |e(t)|_inf <= E e^{mu s} + rho (e^{mu s} - 1)/mu
               <= E / (1 - mu s) + rho s / (1 - mu+ s)        (needs mu+ h < 1),

using e^x <= 1/(1-x) for x < 1. If this bound stays strictly below delta on every
segment, the solution never leaves the tube, so it exists on [0, T] and the bound holds.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from fractions import Fraction
from math import comb
from typing import Any

from .checker import Report, Verdict
from .elementary import (
    Lifted,
    UndecidedInitial,
    derived_values,
    initial_enclosure,
    lift_system,
    rational_form,
)
from .envelope import ExpansionLimit, point_envelope
from .frame import frame_bound
from .model import ProblemError
from .mpoly import (
    ExpressionError,
    MPoly,
    evaluate_rational,
    is_plain_identifier,
    parse_expression,
)
from .poly import Poly, _bernstein_numerators, _split_half, sup_abs_bound
from .rational import format_rational, parse_rational

__all__ = ["ODEModel", "ODEProblem", "ODECandidate", "check_witness_ode", "check_pair_ode",
           "sup_upper_bound", "parse_certificate_ode", "make_certificate_ode",
           "check_certificate_ode", "CertificateODEError"]

Exps = tuple[int, ...]
_RESERVED = {"t"}


def _ident(n: object, what: str) -> str:
    if (not is_plain_identifier(n) or n in _RESERVED
            or n.startswith("__") or n in ("exp", "sin", "cos")):
        raise ProblemError(f"{what} {n!r} must be an ASCII identifier other than 't', "
                           "'exp', 'sin', 'cos' and not starting with '__'")
    return n


@dataclass(frozen=True, init=False)
class ODEModel:
    """States, parameters, right-hand sides, initial values and observables.

    ``rhs[i]`` is an elementary expression in ``t``, the states and the parameters:
    polynomials, ``/``, integer powers (negative too), ``exp``, ``sin``, ``cos``.
    Non-polynomial right-hand sides are polynomialized exactly (THEORY Theorem 12):
    ``states`` then lists the user's states followed by auxiliary states (named
    ``__inv1``, ``__exp2``, ...). ``initial[i]`` is a polynomial in the parameters;
    each observable is affine in the user's states. Strings are parsed exactly;
    ``MPoly`` is accepted for polynomial models.
    """

    states: tuple[str, ...]
    params: tuple[str, ...]
    rhs: tuple[MPoly, ...]
    initial: tuple[MPoly, ...]
    observables: tuple[tuple[str, MPoly], ...]
    user_states: tuple[str, ...]
    lifted: Lifted | None
    source_rhs: tuple[str, ...] | None
    rational: tuple[tuple[MPoly, MPoly], ...] | None

    def __init__(self, states: Sequence[str], params: Sequence[str],
                 rhs: Sequence[str | MPoly], initial: Sequence[str | MPoly | int],
                 observables: Mapping[str, str | MPoly] | Sequence[tuple[str, str | MPoly]]
                 | None = None):
        st = tuple(_ident(s, "state") for s in states)
        pa = tuple(_ident(p, "parameter") for p in params)
        if not st or len(set(st + pa)) != len(st) + len(pa):
            raise ProblemError("need at least one state and distinct names")
        full = ("t", *st, *pa)

        def parse(e: str | MPoly | int, names: tuple[str, ...], what: str) -> MPoly:
            if isinstance(e, MPoly):
                if e.names != names:
                    raise ProblemError(f"{what}: MPoly variables must be {names}")
                return e
            if isinstance(e, int) and not isinstance(e, bool):
                return MPoly.const(names, e)
            try:
                return parse_expression(e, names)  # type: ignore[arg-type]
            except ExpressionError as err:
                raise ProblemError(f"{what}: {err}") from None

        if len(rhs) != len(st) or len(initial) != len(st):
            raise ProblemError("need one right-hand side and one initial value per state")
        lifted: Lifted | None = None
        try:
            f = tuple(parse(r, full, f"rhs[{s}]") for r, s in zip(rhs, st, strict=True))
        except ProblemError as poly_err:
            if not all(isinstance(r, (str, MPoly)) for r in rhs):
                raise
            text = [r.to_string() if isinstance(r, MPoly) else r for r in rhs]
            try:
                lifted = lift_system(st, pa, text)
            except (ExpressionError, ValueError) as err:
                raise ProblemError(f"rhs: {err} (and not a polynomial: {poly_err})") from None
            f = lifted.rhs
        # Rational right-hand sides also get an exact N/D form, so that a candidate
        # for the user's states alone can be checked directly (THEORY Theorem 13).
        rational = (rational_form(st, pa, [r.to_string() if isinstance(r, MPoly) else r
                                           for r in rhs])
                    if lifted is not None else None)
        u0 = tuple(parse(v, pa, f"initial[{s}]") for v, s in zip(initial, st, strict=True))
        if observables is None:
            obs_items: list[tuple[str, str | MPoly]] = [(s, s) for s in st]
        elif isinstance(observables, Mapping):
            obs_items = list(observables.items())
        else:
            obs_items = list(observables)
        obs = []
        for name, e in obs_items:
            if not isinstance(name, str) or not name:
                raise ProblemError("observable names must be nonempty strings")
            mp = parse(e, st, f"observable {name}")
            if mp.degree() > 1:
                raise ProblemError(f"observable {name} must be affine in the states")
            obs.append((name, mp))
        if not obs or len({n for n, _ in obs}) != len(obs):
            raise ProblemError("need distinct observable names")
        object.__setattr__(self, "states", st + (lifted.aux if lifted else ()))
        object.__setattr__(self, "user_states", st)
        object.__setattr__(self, "lifted", lifted)
        object.__setattr__(self, "rational", rational)
        object.__setattr__(self, "source_rhs",
                           tuple(r.to_string() if isinstance(r, MPoly) else str(r) for r in rhs)
                           if lifted else None)
        object.__setattr__(self, "params", pa)
        object.__setattr__(self, "rhs", f)
        object.__setattr__(self, "initial", u0)
        object.__setattr__(self, "observables", tuple(obs))

    @property
    def num_params(self) -> int:
        return len(self.params)

    def observable(self, name: str) -> MPoly:
        for n, e in self.observables:
            if n == name:
                return e
        raise ProblemError(f"unknown observable {name!r}; the model defines: "
                           + ", ".join(n for n, _ in self.observables))

    def specialise(
        self, theta: Sequence[Fraction]
    ) -> tuple[tuple[MPoly, ...], tuple[Fraction, ...]]:
        """Right-hand sides over (t, states) and exact initial values for fixed theta."""
        vals = {k: parse_rational(v) for k, v in zip(self.params, theta, strict=True)}
        if self.lifted is not None and self.lifted.derived:
            try:
                vals.update(derived_values(self.lifted, vals))
            except ExpressionError as err:
                raise ProblemError(str(err)) from None
        keep = ("t", *self.states)
        f = tuple(r.substitute(vals, keep) for r in self.rhs)
        enc = self.initial_enclosure(theta)
        u0 = tuple((lo + hi) / 2 for lo, hi in enc)   # exact for polynomial models
        return f, u0

    def specialise_rational(self, theta: Sequence[Fraction]
                            ) -> tuple[tuple[MPoly, MPoly], ...]:
        """Exact (N, D) right-hand sides over (t, user states) for fixed theta."""
        if self.rational is None:
            raise ProblemError("the model has no rational form")
        vals = {k: parse_rational(v) for k, v in zip(self.params, theta, strict=True)}
        keep = ("t", *self.user_states)
        return tuple((num.substitute(vals, keep), den.substitute(vals, keep))
                     for num, den in self.rational)

    def initial_enclosure(self, theta: Sequence[Fraction]
                          ) -> tuple[tuple[Fraction, Fraction], ...]:
        """Exact intervals containing the initial value of every (lifted) state."""
        vals = {k: parse_rational(v) for k, v in zip(self.params, theta, strict=True)}
        u0 = {s: v(vals) for s, v in zip(self.user_states, self.initial, strict=True)}
        out = [(u0[s], u0[s]) for s in self.user_states]
        if self.lifted is not None:
            try:
                aux = initial_enclosure(self.lifted, self.states, u0, vals)
            except UndecidedInitial as err:
                raise InitialUndecided(str(err)) from None
            except ExpressionError as err:
                raise ProblemError(str(err)) from None
            out += [aux[a] for a in self.lifted.aux]
        return tuple(out)

    def to_dict(self) -> dict[str, Any]:
        return {"states": list(self.user_states), "params": list(self.params),
                "rhs": (list(self.source_rhs) if self.source_rhs is not None
                        else [r.to_string() for r in self.rhs]),
                "initial": [v.to_string() for v in self.initial],
                "observables": {n: e.to_string() for n, e in self.observables}}


@dataclass(frozen=True)
class ODEProblem:
    """Measurements (t_i, observable_i, y_i) with |y_i - obs_i(u(t_i))| <= epsilon_i.

    ``noise`` optionally gives one positive bound per measurement (heteroscedastic
    data such as counts); otherwise every measurement uses ``epsilon``.
    """

    model: ODEModel
    measurements: tuple[tuple[Fraction, str, Fraction], ...]
    epsilon: Fraction
    box: tuple[tuple[Fraction, Fraction], ...]
    target: int = 0
    noise: tuple[Fraction, ...] | None = None

    def __post_init__(self) -> None:
        if not isinstance(self.model, ODEModel):
            raise ProblemError("model must be an ODEModel")
        try:
            ms = tuple((parse_rational(t), str(o), parse_rational(y))
                       for t, o, y in self.measurements)
            eps = parse_rational(self.epsilon)
            box = tuple((parse_rational(a), parse_rational(b)) for a, b in self.box)
            noise = (None if self.noise is None
                     else tuple(parse_rational(v) for v in self.noise))
        except (TypeError, ValueError) as e:
            raise ProblemError(f"invalid problem field: {e}") from None
        if noise is not None and (len(noise) != len(ms) or any(not v > 0 for v in noise)):
            raise ProblemError("noise needs one positive bound per measurement")
        if not ms:
            raise ProblemError("need at least one measurement")
        for t, o, _ in ms:
            self.model.observable(o)
            if t < 0:
                raise ProblemError("measurement times must be nonnegative")
        if not eps > 0:
            raise ProblemError("epsilon must be positive")
        if len(box) != self.model.num_params or any(lo > hi for lo, hi in box):
            raise ProblemError("box needs one interval [lo, hi] per parameter")
        if isinstance(self.target, bool) or not isinstance(self.target, int) or not (
            0 <= self.target < self.model.num_params
        ):
            raise ProblemError("invalid target index")
        object.__setattr__(self, "measurements", ms)
        object.__setattr__(self, "epsilon", eps)
        object.__setattr__(self, "box", box)
        object.__setattr__(self, "noise", noise)

    def bound(self, i: int) -> Fraction:
        """The noise bound of measurement i."""
        return self.epsilon if self.noise is None else self.noise[i]

    @property
    def horizon(self) -> Fraction:
        return max(t for t, _, _ in self.measurements)


@dataclass(frozen=True)
class ODECandidate:
    """Piecewise polynomial: pieces[k][i] is state i on [breaks[k], breaks[k+1]] in tau."""

    breaks: tuple[Fraction, ...]
    pieces: tuple[tuple[Poly, ...], ...]
    delta: Fraction = Fraction(1)
    scales: tuple[Fraction, ...] | None = None
    # Optional error bound, shaped like pieces; delta and scales are then unused (Theorem 14).
    envelope: tuple[tuple[Poly, ...], ...] | None = None
    # Optional frame W with frame[k][j][m] on segment k, constant radii and decay rates; delta,
    # scales and envelope are then unused (Theorem 16).
    frame: tuple[tuple[tuple[Poly, ...], ...], ...] | None = None
    radius: tuple[Fraction, ...] | None = None
    decay: tuple[Fraction, ...] | None = None

    def __post_init__(self) -> None:
        try:
            b = tuple(parse_rational(v) for v in self.breaks)
            d = parse_rational(self.delta)
            w = None if self.scales is None else tuple(parse_rational(v) for v in self.scales)
        except (TypeError, ValueError) as e:
            raise ProblemError(f"candidate: {e}") from None
        pieces = tuple(tuple(self.pieces[k]) for k in range(len(self.pieces)))
        if len(b) < 2 or b[0] != 0 or any(b[i + 1] <= b[i] for i in range(len(b) - 1)):
            raise ProblemError("breaks must start at 0 and increase strictly")
        if len(pieces) != len(b) - 1 or len({len(p) for p in pieces}) != 1:
            raise ProblemError("need one tuple of state polynomials per segment")
        if any(not isinstance(q, Poly) for p in pieces for q in p):
            raise ProblemError("pieces must be Poly instances")
        if not d > 0:
            raise ProblemError("delta must be positive")
        n = len(pieces[0])
        if w is None:
            w = (Fraction(1),) * n
        if len(w) != n or any(not v > 0 for v in w):
            raise ProblemError("scales need one positive entry per state")
        if self.envelope is not None:
            bars = tuple(tuple(e) for e in self.envelope)
            if ([len(e) for e in bars] != [n] * len(pieces)
                    or any(not isinstance(q, Poly) for e in bars for q in e)):
                raise ProblemError("the envelope needs one Poly per segment and state")
            object.__setattr__(self, "envelope", bars)
        if self.frame is None:
            if self.radius is not None or self.decay is not None:
                raise ProblemError("radius and decay belong to a frame")
        else:
            if self.envelope is not None or self.radius is None:
                raise ProblemError("a frame needs radii and excludes an envelope")
            rows = tuple(tuple(tuple(row) for row in seg) for seg in self.frame)
            if (len(rows) != len(pieces) or any(len(seg) != n for seg in rows)
                    or any(len(row) != n for seg in rows for row in seg)
                    or any(not isinstance(q, Poly) for seg in rows for row in seg for q in row)):
                raise ProblemError("the frame needs an n by n matrix of Poly per segment")
            try:
                rad = tuple(parse_rational(v) for v in self.radius)
                dec = ((Fraction(0),) * n if self.decay is None
                       else tuple(parse_rational(v) for v in self.decay))
            except (TypeError, ValueError) as e:
                raise ProblemError(f"candidate: {e}") from None
            if len(rad) != n or any(not v > 0 for v in rad):
                raise ProblemError("radius needs one positive entry per state")
            if len(dec) != n or any(v < 0 for v in dec):
                raise ProblemError("decay needs one nonnegative entry per state")
            object.__setattr__(self, "frame", rows)
            object.__setattr__(self, "radius", rad)
            object.__setattr__(self, "decay", dec)
        object.__setattr__(self, "scales", w)
        object.__setattr__(self, "breaks", b)
        object.__setattr__(self, "pieces", pieces)
        object.__setattr__(self, "delta", d)

    def __call__(self, t: Fraction) -> tuple[Fraction, ...]:
        k = _segment(self.breaks, parse_rational(t))
        tau = (t - self.breaks[k]) / (self.breaks[k + 1] - self.breaks[k])
        return tuple(q(tau) for q in self.pieces[k])


def _segment(breaks: Sequence[Fraction], t: Fraction) -> int:
    for k in range(len(breaks) - 1):
        if breaks[k] <= t <= breaks[k + 1]:
            return k
    raise ProblemError(f"time {t} lies outside the candidate's breaks")


def sup_upper_bound(p: Poly, depth: int = 6) -> Fraction:
    """Certified upper bound on max_{[0,1]} p (signed): Bernstein enclosure + de Casteljau."""
    if not p.coeffs:
        return Fraction(0)
    best = max(p(0), p(1))

    # Integer numerators over a common denominator: the same values as exact
    # Fraction de Casteljau, without a gcd per addition.
    def go(c: list[int], den: int, d: int) -> Fraction:
        nonlocal best
        best = max(best, Fraction(c[0], den), Fraction(c[-1], den))
        top = Fraction(max(c), den)
        if top <= best or d == 0:
            return top
        left, right = _split_half(c)
        scale = den << (len(c) - 1)
        return max(go(left, scale, d - 1), go(right, scale, d - 1))

    return max(best, go(*_bernstein_numerators(p), depth))


def _tube_expand(f: MPoly, tpoly: Poly, ps: Sequence[Poly], deltas: Sequence[Fraction]
                 ) -> dict[Exps, Poly]:
    """f(t(tau), p(tau) + deltas * s) as {s-exponent: polynomial in tau}, |s_j| <= 1."""
    n = len(ps)
    out: dict[Exps, Poly] = {}
    tpow = [Poly.const(1)]
    ppow: list[list[Poly]] = [[Poly.const(1)] for _ in range(n)]

    def pw(cache: list[Poly], base: Poly, k: int) -> Poly:
        while len(cache) <= k:
            cache.append(cache[-1] * base)
        return cache[k]

    for e, c in f.terms.items():
        partial: dict[Exps, Poly] = {(0,) * n: pw(tpow, tpoly, e[0]).scale(c)}
        for j in range(n):
            k = e[1 + j]
            if not k:
                continue
            nxt: dict[Exps, Poly] = {}
            for m in range(k + 1):
                factor = pw(ppow[j], ps[j], k - m).scale(comb(k, m) * deltas[j] ** m)
                for se, poly in partial.items():
                    ne = list(se)
                    ne[j] += m
                    key = tuple(ne)
                    nxt[key] = nxt.get(key, Poly()) + poly * factor
            partial = nxt
        for se, poly in partial.items():
            out[se] = out.get(se, Poly()) + poly
    return out


def _fmt(q: Fraction) -> str:
    return format_rational(q)


def _segment_bounds(f: tuple[MPoly, ...], jac: list[list[MPoly]], b0: Fraction, h: Fraction,
                    ps: tuple[Poly, ...], delta: Fraction, w: tuple[Fraction, ...],
                    depth: int) -> tuple[Fraction, Fraction]:
    """Residual and log-norm bounds in the weighted max norm |e|_w = max_i |e_i| / w_i."""
    n = len(ps)
    deltas = [delta * wj for wj in w]
    tpoly = Poly([b0, h])
    rho = Fraction(0)
    for i in range(n):
        r = ps[i].deriv().scale(1 / h) - f[i].compose([tpoly, *ps])
        rho = max(rho, sup_abs_bound(r, depth) / w[i])
    mu: Fraction | None = None
    for i in range(n):
        row = Fraction(0)
        for j in range(n):
            ex = _tube_expand(jac[i][j], tpoly, ps, deltas)
            zero = (0,) * n
            ratio = w[j] / w[i]
            for se, poly in ex.items():
                if i == j and se == zero:
                    row += sup_upper_bound(poly, depth)
                else:
                    row += ratio * sup_abs_bound(poly, depth)
        mu = row if mu is None else max(mu, row)
    assert mu is not None
    return rho, mu


def _tube_range(f: MPoly, tpoly: Poly, ps: tuple[Poly, ...], deltas: list[Fraction],
                depth: int) -> tuple[Fraction, Fraction]:
    """Exact lower and upper bounds of f over the segment's tube."""
    lo = hi = Fraction(0)
    for se, poly in _tube_expand(f, tpoly, ps, deltas).items():
        if any(se):
            r = sup_abs_bound(poly, depth)
            lo, hi = lo - r, hi + r
        else:
            lo, hi = lo - sup_upper_bound(-poly, depth), hi + sup_upper_bound(poly, depth)
    return lo, hi


def _segment_bounds_rational(fr: tuple[tuple[MPoly, MPoly], ...], b0: Fraction, h: Fraction,
                             ps: tuple[Poly, ...], delta: Fraction, w: tuple[Fraction, ...],
                             depth: int) -> tuple[Fraction, Fraction] | str:
    """Theorem 13: residual and log-norm bounds for f_i = N_i / D_i on one segment.

    Every denominator must keep one strict sign on the whole tube (else a reason
    string is returned). With L_i <= |D_i| <= U_i there, |p' - N/D| <= sup|p' D - N| / L_i
    at the candidate, and each Jacobian entry P/D^2 (P = N_x D - N D_x) is bounded by
    sup|P| / L_i^2, or for the diagonal by sup P / L_i^2 if sup P > 0 and sup P / U_i^2
    otherwise.
    """
    n = len(ps)
    deltas = [delta * wj for wj in w]
    tpoly = Poly([b0, h])
    rho = Fraction(0)
    mu: Fraction | None = None
    for i, (num, den) in enumerate(fr):
        lo, hi = _tube_range(den, tpoly, ps, deltas, depth)
        if hi < 0:
            num, den, lo, hi = -num, -den, -hi, -lo
        if not lo > 0:
            return f"denominator of rhs[{i}] may vanish on the tube"
        dcentre = den.compose([tpoly, *ps])
        r = ps[i].deriv().scale(1 / h) * dcentre - num.compose([tpoly, *ps])
        rho = max(rho, sup_abs_bound(r, depth) / lo / w[i])
        low2, high2 = lo * lo, hi * hi
        state_names = den.names[1:]
        row = Fraction(0)
        for j in range(n):
            pij = num.diff(state_names[j]) * den - num * den.diff(state_names[j])
            if not pij.terms:
                continue
            p_lo, p_hi = _tube_range(pij, tpoly, ps, deltas, depth)
            if i == j:
                row += p_hi / low2 if p_hi > 0 else p_hi / high2
            else:
                row += max(-p_lo, p_hi) / low2 * (w[j] / w[i])
        mu = row if mu is None else max(mu, row)
    assert mu is not None
    return rho, mu


_ROUND_BITS = 96


def _up(q: Fraction) -> Fraction:
    """Round an upper bound UP to a multiple of 2**-96 (sound: bounds only get weaker).

    Keeps exact bounds short across many segments, so certificates stay fast to check.
    """
    scale = 1 << _ROUND_BITS
    return Fraction(-((-q.numerator * scale) // q.denominator), scale)


def _propagate(e0: Fraction, rho: Fraction, mu: Fraction, s: Fraction) -> Fraction:
    """Rational upper bound on E e^{mu s} + rho (e^{mu s}-1)/mu; needs max(mu,0) s < 1."""
    mup = max(mu, Fraction(0))
    return e0 / (1 - mu * s) + rho * s / (1 - mup * s)


def check_witness_ode(problem: ODEProblem, theta: Sequence[Fraction | int | str],
                      cand: ODECandidate, depth: int = 6) -> Report:
    """Claim: theta is data-compatible for the ODE problem."""
    if not isinstance(problem, ODEProblem) or not isinstance(cand, ODECandidate):
        return Report(Verdict.INVALID, ("problem must be an ODEProblem and cand an ODECandidate",))
    try:
        th = tuple(parse_rational(v) for v in theta)
    except (TypeError, ValueError) as err:
        return Report(Verdict.INVALID, (f"theta: {err}",))
    m = problem.model
    if len(th) != m.num_params or any(
        not (lo <= v <= hi) for v, (lo, hi) in zip(th, problem.box, strict=True)
    ):
        return Report(Verdict.INVALID, ("theta has the wrong length or lies outside the box",))
    n = len(m.states)
    # Direct rational mode (Theorem 13): a lifted rational model with a candidate
    # for the user's states only. A lifted candidate has more pieces, so the two
    # modes cannot be confused.
    rational = (m.rational is not None and len(m.user_states) < n
                and len(cand.pieces[0]) == len(m.user_states))
    if rational:
        n = len(m.user_states)
    elif len(cand.pieces[0]) != n:
        return Report(Verdict.INVALID, ("candidate has the wrong number of states",))
    if cand.breaks[-1] < problem.horizon:
        return Report(Verdict.INVALID, ("candidate does not reach the last measurement time",))
    try:
        f, u0 = m.specialise(th)
    except InitialUndecided as err:
        return Report(Verdict.INCONCLUSIVE, (f"initial state: {err}",),
                      code="INCONCLUSIVE_UNDECIDABLE_INITIAL")
    except ProblemError as err:
        return Report(Verdict.INVALID, (f"initial state: {err}",))
    if rational:
        fr = m.specialise_rational(th)
    else:
        jac = [[f[i].diff(s) for s in m.states] for i in range(n)]
    delta = cand.delta
    w = cand.scales
    assert w is not None
    seg_rows: list[dict[str, str]] = []
    starts: list[Fraction] = []
    params: list[tuple[Fraction, Fraction]] = []
    try:
        enc = m.initial_enclosure(th)
    except InitialUndecided as err:
        return Report(Verdict.INCONCLUSIVE, (f"initial state: {err}",),
                      code="INCONCLUSIVE_UNDECIDABLE_INITIAL")
    except ProblemError as err:
        return Report(Verdict.INVALID, (f"initial state: {err}",))
    enc = enc[:n]
    if cand.frame is not None:
        if rational:
            return Report(Verdict.INCONCLUSIVE,
                          ("a frame needs a candidate for every state of the polynomial form",))
        radius, decay = cand.radius, cand.decay
        assert radius is not None and decay is not None
        try:
            failed, share = frame_bound(f, m.states, cand.breaks, cand.pieces, cand.frame,
                                        radius, decay, enc, min(depth, 3))
        except ExpansionLimit as err:
            return Report(Verdict.INCONCLUSIVE, (str(err),), code="INCONCLUSIVE_RESOURCE_LIMIT")
        details: dict[str, Any] = {"segments": seg_rows, "frame_share": _fmt(_up(share))}
        if failed is not None:
            return Report(Verdict.INCONCLUSIVE, (failed,), details)
        return _judge(problem, cand, lambda k, tau, obs: sum(
            (abs(c) * radius[ex.index(1)] for ex, c in obs.terms.items() if any(ex)),
            Fraction(0)), details)
    if cand.envelope is not None:
        rates = fr if rational else tuple((g, None) for g in f)
        try:
            failed = point_envelope(rates, m.states[:n], cand.breaks, cand.pieces,
                                    cand.envelope, enc, min(depth, 3))
        except ExpansionLimit as err:
            return Report(Verdict.INCONCLUSIVE, (str(err),), code="INCONCLUSIVE_RESOURCE_LIMIT")
        if failed is not None:
            return Report(Verdict.INCONCLUSIVE, (failed,), {"segments": seg_rows})
        return _judge(problem, cand, lambda k, tau, obs: sum(
            (abs(c) * cand.envelope[k][ex.index(1)](tau)  # type: ignore[index]
             for ex, c in obs.terms.items() if any(ex)), Fraction(0)), {"segments": seg_rows})
    e = _up(max(max(abs(cand.pieces[0][i](0) - lo), abs(cand.pieces[0][i](0) - hi)) / w[i]
                for i, (lo, hi) in enumerate(enc)))
    for k, ps in enumerate(cand.pieces):
        if k:
            e = _up(e + max(abs(ps[i](0) - cand.pieces[k - 1][i](1)) / w[i]
                            for i in range(n)))
        b0, h = cand.breaks[k], cand.breaks[k + 1] - cand.breaks[k]
        if rational:
            bounds = _segment_bounds_rational(fr, b0, h, ps, delta, w, depth)
            if isinstance(bounds, str):
                return Report(Verdict.INCONCLUSIVE, (f"segment {k}: {bounds}",),
                              {"segments": seg_rows})
            rho, mu = bounds
        else:
            rho, mu = _segment_bounds(f, jac, b0, h, ps, delta, w, depth)
        rho, mu = _up(rho), _up(mu)
        row = {"start": _fmt(b0), "end": _fmt(b0 + h), "rho": _fmt(rho), "mu": _fmt(mu),
               "entry_error": _fmt(e)}
        seg_rows.append(row)
        if max(mu, Fraction(0)) * h >= 1:
            return Report(Verdict.INCONCLUSIVE,
                          (f"segment {k} too long for its log-norm bound (mu*h >= 1)",),
                          {"segments": seg_rows})
        worst = (e + rho * h) / (1 - max(mu, Fraction(0)) * h)
        row["tube_bound"] = _fmt(worst)
        if not worst < delta:
            return Report(Verdict.INCONCLUSIVE,
                          (f"segment {k}: error bound does not stay inside the tube",),
                          {"segments": seg_rows, "delta": _fmt(delta)})
        starts.append(e)
        params.append((rho, mu))
        e = _up(_propagate(e, rho, mu, h))

    def error(k: int, tau: Fraction, obs: MPoly) -> Fraction:
        weight = sum((abs(c) * w[ex.index(1)] for ex, c in obs.terms.items() if any(ex)),
                     Fraction(0))
        return weight * _propagate(starts[k], *params[k],
                                   tau * (cand.breaks[k+1] - cand.breaks[k]))
    return _judge(problem, cand, error, {"delta": _fmt(delta), "segments": seg_rows})


def _judge(problem: ODEProblem, cand: ODECandidate,
           error: Callable[[int, Fraction, MPoly], Fraction], details: dict[str, Any]) -> Report:
    """Compare every datum with the candidate, given a proved bound on each observable."""
    all_inside, outside, rows = True, [], []
    for idx, (t, name, y) in enumerate(problem.measurements):
        k = _segment(cand.breaks, t)
        obs = problem.model.observable(name)
        val = obs.compose([Poly.const(v) for v in cand(t)[:len(obs.names)]])(0)
        dev = abs(val - y)
        ebound = error(k, (t - cand.breaks[k]) / (cand.breaks[k+1] - cand.breaks[k]), obs)
        eps_i = problem.bound(idx)
        if dev + ebound > eps_i:
            all_inside = False
        if dev - ebound > eps_i:
            outside.append(idx)
        rows.append({"t": _fmt(t), "observable": name, "deviation": _fmt(dev),
                     "error_bound": _fmt(ebound)})
    details["measurements"] = rows
    if outside:
        return Report(Verdict.INVALID, ("proved incompatible with some measurement",), details,
                      code="INVALID_FALSE_CLAIM")
    if all_inside:
        return Report(Verdict.VALID, ("theta is data-compatible",), details)
    return Report(Verdict.INCONCLUSIVE, ("error bound too large to decide",), details)


def check_pair_ode(problem: ODEProblem, w1: tuple[Sequence[Fraction], ODECandidate],
                   w2: tuple[Sequence[Fraction], ODECandidate],
                   claimed_gap: Fraction | int | str, depth: int = 6,
                   target_expr: str | None = None) -> Report:
    """Claim: two data-compatible parameters whose target differs by >= gap.

    The target is the coordinate ``problem.target``, or, if ``target_expr`` is
    given, the exact rational expression Q(theta) (for example "beta/gamma").
    Both witnesses compatible implies diam Q(C) >= |Q(theta1) - Q(theta2)|.
    """
    if not isinstance(problem, ODEProblem):
        return Report(Verdict.INVALID, ("problem must be an ODEProblem",))
    if any(not isinstance(w, (tuple, list)) or len(w) != 2 for w in (w1, w2)):
        return Report(Verdict.INVALID, ("each witness must contain theta and a candidate",))
    try:
        gap = parse_rational(claimed_gap)
        t1 = tuple(parse_rational(v) for v in w1[0])
        t2 = tuple(parse_rational(v) for v in w2[0])
    except (TypeError, ValueError, IndexError) as e:
        return Report(Verdict.INVALID, (f"pair: {e}",))
    k = problem.target
    names = problem.model.params
    if target_expr is not None:
        if len(t1) != len(names) or len(t2) != len(names):
            return Report(Verdict.INVALID, ("theta has the wrong length",),
                          code="INVALID_MALFORMED")
        try:
            q1 = evaluate_rational(target_expr, dict(zip(names, t1, strict=True)))
            q2 = evaluate_rational(target_expr, dict(zip(names, t2, strict=True)))
        except ExpressionError as err:
            return Report(Verdict.INVALID, (f"target expression: {err}",),
                          code="INVALID_MALFORMED")
        actual, label = abs(q1 - q2), target_expr
    else:
        if len(t1) <= k or len(t2) <= k:
            return Report(Verdict.INVALID, ("claimed gap exceeds the exact gap or is negative",),
                          code="INVALID_MALFORMED")
        actual, label = abs(t1[k] - t2[k]), names[k]
    if gap < 0 or actual < gap:
        return Report(Verdict.INVALID, ("claimed gap exceeds the exact gap or is negative",),
                      code="INVALID_FALSE_CLAIM")
    r1 = check_witness_ode(problem, t1, w1[1], depth)
    r2 = check_witness_ode(problem, t2, w2[1], depth)
    details: dict[str, Any] = {"witnesses": [r1.to_dict(), r2.to_dict()],
                               "actual_gap": _fmt(actual), "target": label}
    for worst in (Verdict.INVALID, Verdict.INCONCLUSIVE):
        if worst in (r1.verdict, r2.verdict):
            return Report(worst, tuple(msg for r in (r1, r2) if r.verdict is worst
                                       for msg in r.reasons), details)
    return Report(Verdict.VALID,
                  (f"twins certified; {label} differs by "
                   f"{_fmt(actual)} across data-compatible parameters",), details)


# -- JSON certificates (DESIGN section 6.3) ------------------------------------------------
FORMAT_ODE = "twindex-certificate"
KINDS_ODE = ("witness_ode", "pair_ode")
LIMITS_ODE = {"states": 50, "params": 200, "segments": 2000, "degree": 120,
              "measurements": 100000}
_PROBLEM_ODE_KEYS = {"model", "measurements", "epsilon", "box", "target", "noise"}
_MODEL_ODE_KEYS = {"states", "params", "rhs", "initial", "observables"}
_WITNESS_ODE_KEYS = {"theta", "breaks", "pieces", "delta", "scales"}
_FRAME_ODE_KEYS = {"theta", "breaks", "pieces", "frame", "radius"}


class InitialUndecided(ProblemError):
    """An initial value could not be enclosed (not a disproof): INCONCLUSIVE."""


class CertificateODEError(ValueError):
    """Malformed ODE certificate."""


def _okeys(m: Any, allowed: set[str], required: set[str], where: str) -> dict[str, Any]:
    if not isinstance(m, dict):
        raise CertificateODEError(f"{where} must be an object")
    if set(m) - allowed:
        raise CertificateODEError(f"unknown key(s) in {where}: {sorted(set(m) - allowed)}")
    if required - set(m):
        raise CertificateODEError(f"missing key(s) in {where}: {sorted(required - set(m))}")
    return m


def _orat(v: Any, where: str) -> Fraction:
    if not isinstance(v, str):
        raise CertificateODEError(f"{where} must be a string rational")
    try:
        return parse_rational(v)
    except (TypeError, ValueError) as e:
        raise CertificateODEError(f"{where}: {e}") from None


def _olist(v: Any, where: str, limit: int, nonempty: bool = True) -> list[Any]:
    if not isinstance(v, list) or (nonempty and not v) or len(v) > limit:
        raise CertificateODEError(f"{where} must be an array of 1..{limit} entries")
    return v


def _ostrs(v: Any, where: str, limit: int) -> list[str]:
    items = _olist(v, where, limit)
    if not all(isinstance(s, str) for s in items):
        raise CertificateODEError(f"{where} entries must be strings")
    return items


def parse_certificate_ode(obj: Any) -> tuple[str, ODEProblem,
                                              list[tuple[tuple[Fraction, ...], ODECandidate]],
                                              Fraction | None]:
    """Validate an ODE certificate dict; return (kind, problem, witnesses, gap)."""
    m = _okeys(obj, {"format", "version", "kind", "problem", "witnesses", "claim", "provenance"},
               {"format", "version", "kind", "problem", "witnesses"}, "certificate")
    if m["format"] != FORMAT_ODE or type(m["version"]) is not int or m["version"] != 2:
        raise CertificateODEError("format/version must be twindex-certificate / 2")
    kind = m["kind"]
    if kind not in KINDS_ODE:
        raise CertificateODEError(f"kind must be one of {KINDS_ODE}")
    pr = _okeys(m["problem"], _PROBLEM_ODE_KEYS, _PROBLEM_ODE_KEYS - {"target", "noise"}, "problem")
    md = _okeys(pr["model"], _MODEL_ODE_KEYS, _MODEL_ODE_KEYS, "problem.model")
    lim = LIMITS_ODE
    states = _ostrs(md["states"], "states", lim["states"])
    params = _olist(md["params"], "params", lim["params"], nonempty=False)
    if not all(isinstance(s, str) for s in params):
        raise CertificateODEError("params entries must be strings")
    rhs = _ostrs(md["rhs"], "rhs", lim["states"])
    initial = _ostrs(md["initial"], "initial", lim["states"])
    obs = md["observables"]
    if not isinstance(obs, dict) or not obs or len(obs) > 1000 or not all(
        isinstance(v, str) for v in obs.values()
    ):
        raise CertificateODEError("observables must be a nonempty object of strings")
    meas = _olist(pr["measurements"], "measurements", lim["measurements"])
    if any(not isinstance(r, list) or len(r) != 3 or not isinstance(r[1], str) for r in meas):
        raise CertificateODEError("each measurement must be [t, observable, y]")
    box = _olist(pr["box"], "box", lim["params"], nonempty=False)
    if any(not isinstance(b, list) or len(b) != 2 for b in box):
        raise CertificateODEError("box must be arrays of exactly two endpoints")
    target = pr.get("target", 0)
    noise = None
    if "noise" in pr:
        noise = tuple(_orat(v, "noise") for v in _olist(pr["noise"], "noise", len(meas)))
    try:
        model = ODEModel(states, params, rhs, initial, dict(obs))
        problem = ODEProblem(model,
                             tuple((_orat(t, "measurement t"), o, _orat(y, "measurement y"))
                                   for t, o, y in meas),
                             _orat(pr["epsilon"], "epsilon"),
                             tuple((_orat(a, "box"), _orat(b, "box")) for a, b in box),
                             target, noise)
    except ProblemError as e:
        raise CertificateODEError(f"problem: {e}") from None
    if "provenance" in m and not isinstance(m["provenance"], dict):
        raise CertificateODEError("provenance must be an object")
    need = 1 if kind == "witness_ode" else 2
    ws = m["witnesses"]
    if not isinstance(ws, list) or len(ws) != need:
        raise CertificateODEError(f"kind {kind} needs exactly {need} witness(es)")
    witnesses = []
    n_all = len(model.states)    # includes auxiliary states of a lifted model
    # Direct rational mode (Theorem 13) lists only the user's states.
    allowed = {n_all} | ({len(model.user_states)} if model.rational is not None else set())
    for i, w in enumerate(ws):
        keys = _WITNESS_ODE_KEYS - {"scales"}
        if isinstance(w, dict) and "frame" in w:          # instead of delta and scales
            wm = _okeys(w, _FRAME_ODE_KEYS | {"decay"}, _FRAME_ODE_KEYS, f"witnesses[{i}]")
        elif isinstance(w, dict) and "envelope" in w:     # instead of delta and scales
            keys = keys - {"delta"} | {"envelope"}
            wm = _okeys(w, keys, keys, f"witnesses[{i}]")
        else:
            wm = _okeys(w, _WITNESS_ODE_KEYS, keys, f"witnesses[{i}]")
        theta = _olist(wm["theta"], "theta", lim["params"], nonempty=False)
        if len(theta) != model.num_params:
            raise CertificateODEError("theta must have one entry per parameter")
        breaks = _olist(wm["breaks"], "breaks", lim["segments"] + 1)
        pieces = _olist(wm["pieces"], "pieces", lim["segments"])
        first = pieces[0] if pieces and isinstance(pieces[0], list) else None
        n = len(first) if first is not None and len(first) in allowed else n_all

        def polynomials(segments: list[Any], where: str, n: int = n
                        ) -> tuple[tuple[Poly, ...], ...]:
            rows = []
            for k, seg in enumerate(segments):
                if not isinstance(seg, list) or len(seg) != n:
                    raise CertificateODEError(f"{where}[{k}] must list one polynomial per state")
                rows.append(tuple(
                    Poly([_orat(c, f"{where}[{k}][{j}]")
                          for c in _olist(q, f"{where}[{k}][{j}]", lim["degree"] + 1)])
                    for j, q in enumerate(seg)))
            return tuple(rows)
        rows = polynomials(pieces, "pieces")
        bars = None
        if "envelope" in wm:
            bars = polynomials(_olist(wm["envelope"], "envelope", lim["segments"]), "envelope")
        scales = None
        if "scales" in wm:
            scales = tuple(_orat(v, "scales") for v in _olist(wm["scales"], "scales", n))
        frame = radius = decay = None
        if "frame" in wm:
            frame = tuple(
                polynomials(_olist(seg, f"frame[{k}]", n), f"frame[{k}]")
                for k, seg in enumerate(_olist(wm["frame"], "frame", lim["segments"])))
            radius = tuple(_orat(v, "radius") for v in _olist(wm["radius"], "radius", n))
            if "decay" in wm:
                decay = tuple(_orat(v, "decay") for v in _olist(wm["decay"], "decay", n))
        try:
            cand = ODECandidate(tuple(_orat(b, "breaks") for b in breaks), rows,
                                _orat(wm.get("delta", "1"), "delta"), scales, bars,
                                frame, radius, decay)
        except ProblemError as e:
            raise CertificateODEError(f"witnesses[{i}]: {e}") from None
        witnesses.append((tuple(_orat(v, "theta") for v in theta), cand))
    gap = None
    if kind == "pair_ode":
        cl = _okeys(m.get("claim"), {"gap", "target_expr"}, {"gap"}, "claim")
        if "target_expr" in cl and not isinstance(cl["target_expr"], str):
            raise CertificateODEError("claim.target_expr must be a string")
        gap = _orat(cl["gap"], "claim.gap")
        if gap < 0:
            raise CertificateODEError("claim.gap must be nonnegative")
    elif "claim" in m:
        raise CertificateODEError("witness_ode takes no claim")
    return kind, problem, witnesses, gap


def check_certificate_ode(obj: Any, depth: int = 6) -> Report:
    try:
        kind, problem, ws, gap = parse_certificate_ode(obj)
    except CertificateODEError as e:
        return Report(Verdict.INVALID, (f"malformed certificate: {e}",))
    if kind == "witness_ode":
        return check_witness_ode(problem, *ws[0], depth=depth)
    assert gap is not None
    claim = obj.get("claim") if isinstance(obj, dict) else None
    expr = claim.get("target_expr") if isinstance(claim, dict) else None
    return check_pair_ode(problem, ws[0], ws[1], gap, depth=depth, target_expr=expr)


def make_certificate_ode(problem: ODEProblem,
                         witnesses: Sequence[tuple[Sequence[Fraction | int | str], ODECandidate]],
                         gap: Fraction | int | str | None = None,
                         provenance: dict[str, Any] | None = None,
                         target_expr: str | None = None) -> dict[str, Any]:
    """Build (and re-validate) an ODE certificate dict with exact string rationals."""
    kind = "pair_ode" if gap is not None else "witness_ode"
    d: dict[str, Any] = {
        "format": FORMAT_ODE, "version": 2, "kind": kind,
        "problem": {
            "model": problem.model.to_dict(),
            "measurements": [[_fmt(t), o, _fmt(y)] for t, o, y in problem.measurements],
            "epsilon": _fmt(problem.epsilon),
            "box": [[_fmt(a), _fmt(b)] for a, b in problem.box],
            "target": problem.target,
        },
        "witnesses": [{
            "theta": [_fmt(parse_rational(v)) for v in th],
            "breaks": [_fmt(b) for b in c.breaks],
            "pieces": [[[_fmt(v) for v in q.coeffs] or ["0"] for q in seg] for seg in c.pieces],
            **({"frame": [[[[_fmt(v) for v in q.coeffs] or ["0"] for q in row] for row in seg]
                          for seg in c.frame],
                "radius": [_fmt(v) for v in (c.radius or ())],
                **({"decay": [_fmt(v) for v in c.decay]} if c.decay and any(c.decay) else {})}
               if c.frame is not None else
               {"delta": _fmt(c.delta), "scales": [_fmt(v) for v in (c.scales or ())]}
               if c.envelope is None else
               {"envelope": [[[_fmt(v) for v in q.coeffs] or ["0"] for q in seg]
                             for seg in c.envelope]}),
        } for th, c in witnesses],
    }
    if problem.noise is not None:
        d["problem"]["noise"] = [_fmt(v) for v in problem.noise]
    if gap is not None:
        d["claim"] = {"gap": _fmt(parse_rational(gap))}
        if target_expr is not None:
            d["claim"]["target_expr"] = target_expr
    if provenance:
        d["provenance"] = dict(provenance)
    parse_certificate_ode(d)
    return d
