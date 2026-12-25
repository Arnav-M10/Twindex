"""Uniform polynomial and lifted ODE exclusion and paving replay (trusted, exact, stdlib only).

Apply the weighted tube continuation theorem uniformly in theta. Expansion in
normalized deviations bounds all parameter values, including their dependence
in the initial data. A VALID box is an exclusion proof, not a compatible witness.
"""
from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass
from fractions import Fraction
from typing import Any

from .checker import Report, Verdict
from .elementary import (
    UndecidedInitial,
    UndefinedInitial,
    _ieval,
    derived_enclosure_box,
    initial_enclosure_box,
)
from .envelope import ExpansionLimit, Form, compose, upper_solution
from .mpoly import MPoly
from .ode import (
    LIMITS_ODE,
    CertificateODEError,
    ODECandidate,
    ODEModel,
    ODEProblem,
    _fmt,
    _okeys,
    _olist,
    _orat,
    _ostrs,
    _propagate,
    _segment,
    _tube_expand,
    _up,
    make_certificate_ode,
    parse_certificate_ode,
    sup_upper_bound,
)
from .poly import Poly, sup_abs_bound
from .quadratic import affine_exclusion
from .rational import parse_rational


def _expand(f: MPoly, t: Poly, ps: Sequence[Poly], radii: Sequence[Fraction]
            ) -> dict[tuple[int, ...], Poly]:
    # Bound normalized-deviation expansion BEFORE allocating its Cartesian products.
    cost = 0
    for ex in f.terms:
        terms = 1
        for power in ex[1:]:
            terms *= power + 1
            if terms > 20000:
                raise ExpansionLimit('uniform expansion exceeds 20000 terms')
        cost += terms
        if cost > 20000:
            raise ExpansionLimit('uniform expansion exceeds 20000 terms')
    return _tube_expand(f, t, ps, radii)


@dataclass(frozen=True)
class AffineCandidate:
    """A box candidate affine in the parameters: p(t) + sum_j (theta_j - c_j) q_j(t).

    ``c`` is the centre of the box it is checked on, and ``sensitivities[j][k][i]`` is q_j
    for state i on segment k, on the same breaks as ``base``. Any polynomials are sound:
    the checker bounds the defect of the whole family.
    """

    base: ODECandidate
    sensitivities: tuple[tuple[tuple[Poly, ...], ...], ...]

    def __post_init__(self) -> None:
        shape = [len(ps) for ps in self.base.pieces]
        if not self.sensitivities or any([len(ps) for ps in q] != shape
                                         for q in self.sensitivities):
            raise ValueError("sensitivities need the segments and states of the candidate")


_Pieces = tuple[tuple[Poly, ...], ...]
MAX_ORDER, MAX_TERMS = 8, 200
_GRADED = ("remainder", "slopes", "relax")


@dataclass(frozen=True)
class PolynomialCandidate:
    """A box candidate polynomial in the parameters, of any total order up to ``MAX_ORDER``.

    p(t) + sum_a (theta - c)^a q_a(t), with c the centre of the box it is checked on.
    ``terms`` lists the pairs (a, q_a): a multi-index with one power per parameter, not all
    zero, and pieces of the shape of ``base``. Any polynomials are sound.
    """

    base: ODECandidate
    terms: tuple[tuple[tuple[int, ...], _Pieces], ...]

    def __post_init__(self) -> None:
        shape = [len(ps) for ps in self.base.pieces]
        powers = [a for a, _ in self.terms]
        if (not powers or len(powers) > MAX_TERMS or len(set(powers)) != len(powers)
                or any(type(x) is not int or x < 0 for a in powers for x in a)
                or any(not 1 <= sum(a) <= MAX_ORDER for a in powers)):
            raise ValueError("expansion terms need distinct powers of total order 1 to 8")
        if any([len(ps) for ps in q] != shape for _, q in self.terms):
            raise ValueError("expansion terms need the segments and states of the candidate")


@dataclass(frozen=True)
class EnvelopeCandidate:
    """A box candidate that carries its own error bound, one function of time per state.

    ``envelope[k][m]`` is a polynomial e_m on segment k. The checker proves that it is a strict
    upper solution of the comparison system of the error, so that |u_m - p_m| <= e_m(t) for
    every parameter of the box. ``base.delta`` and ``base.scales`` are not used. ``terms`` are
    those of a PolynomialCandidate and may be empty. For a rational model that the lifting would
    enlarge, the candidate may list the model's own states only: its right-hand sides N/D are
    then used directly, and each D must keep one strict sign on the tube.
    Optional weights are unique zero-based measurement indices paired with nonzero
    signed fractions. When supplied, only their strict combined margin decides.
    With ``remainder`` the error bound is graded (THEORY Theorem 17): e_m + g_m max_j |x_j|^(Q+1)
    at the normalized parameter x, with g the remainder and Q the order of the terms.
    ``slopes`` makes the weights affine in x, and ``relax`` gives the multipliers of 1 - x_j^2 in
    the positivity test; both have one entry per parameter.
    ``domain`` is a box that contains the box to exclude. The family, its centre, its normalized
    parameters and its error bound then belong to the domain, and the positivity test uses only
    the part of it to exclude (THEORY Theorem 19). It may leave the prior box.
    """

    base: ODECandidate
    terms: tuple[tuple[tuple[int, ...], _Pieces], ...]
    envelope: _Pieces
    weights: tuple[tuple[int, Fraction], ...] | None = None
    remainder: _Pieces | None = None
    slopes: tuple[tuple[Fraction, ...], ...] | None = None
    relax: tuple[Fraction, ...] | None = None
    domain: tuple[tuple[Fraction, Fraction], ...] | None = None

    def __post_init__(self) -> None:
        if self.terms:
            PolynomialCandidate(self.base, self.terms)
        if [len(e) for e in self.envelope] != [len(ps) for ps in self.base.pieces]:
            raise ValueError("the envelope needs the segments and states of the candidate")
        graded = (self.remainder, self.slopes, self.relax)
        if any(v is not None for v in graded):
            if (self.remainder is None or self.slopes is None or self.relax is None
                    or self.weights is None or not self.terms):
                raise ValueError("a graded envelope needs terms, weights, slopes and relax")
            size = len(self.terms[0][0])
            if ([len(e) for e in self.remainder] != [len(e) for e in self.envelope]
                    or len(self.slopes) != len(self.weights) or len(self.relax) != size
                    or any(len(v) != size for v in self.slopes)):
                raise ValueError("wrong shape of the remainder, slopes or relax")
            if any(type(v) is not Fraction for row in (*self.slopes, self.relax) for v in row):
                raise ValueError("slopes and relax must be Fractions")
            if self.domain is not None and (len(self.domain) != size or any(
                    len(ab) != 2 or any(type(v) is not Fraction for v in ab) or ab[0] > ab[1]
                    for ab in self.domain)):
                raise ValueError("the domain needs two ordered Fractions per parameter")
        elif self.domain is not None:
            raise ValueError("a domain needs a graded envelope")


_BoxCandidate = ODECandidate | AffineCandidate | PolynomialCandidate | EnvelopeCandidate
def _absolute(expansion: dict[tuple[int, ...], Poly], depth: int) -> Fraction:
    return sum((sup_abs_bound(p, depth) for p in expansion.values()), Fraction(0))


def check_box_ode(problem: ODEProblem, box: Any, candidate: _BoxCandidate,
                  depth: int = 6) -> Report:
    """Prove exclusion of every theta in box; failed sufficient tests are inconclusive."""
    try:
        return _check_box_ode(problem, box, candidate, depth)
    except (ExpansionLimit, UndecidedInitial, UndefinedInitial) as err:
        return Report(Verdict.INCONCLUSIVE, (str(err),),
                      code=("INCONCLUSIVE_RESOURCE_LIMIT" if isinstance(err, ExpansionLimit)
                            else "INCONCLUSIVE_UNDECIDABLE_INITIAL"))


def _check_box_ode(problem: ODEProblem, box: Any, candidate: _BoxCandidate,
                   depth: int) -> Report:
    terms: tuple[tuple[tuple[int, ...], _Pieces], ...] = ()
    if isinstance(candidate, AffineCandidate):
        size = len(candidate.sensitivities)
        terms = tuple((tuple(int(a == j) for a in range(size)), q)
                      for j, q in enumerate(candidate.sensitivities))
        candidate = candidate.base
    elif isinstance(candidate, PolynomialCandidate):
        terms, candidate = candidate.terms, candidate.base
    selected: dict[int, Fraction] = {}
    envelope: _Pieces = ()
    remainder: _Pieces | None = None
    tilt: dict[int, tuple[Fraction, ...]] = {}
    relax: tuple[Fraction, ...] = ()
    domain: tuple[tuple[Fraction, Fraction], ...] | None = None
    part: list[tuple[Fraction, Fraction]] | None = None
    if isinstance(candidate, EnvelopeCandidate):
        if candidate.weights is not None:
            if not isinstance(problem, ODEProblem) or not isinstance(candidate.weights, tuple):
                return Report(Verdict.INVALID, ("invalid weighted envelope",))
            for item in candidate.weights:
                if not isinstance(item, tuple) or len(item) != 2:
                    return Report(Verdict.INVALID, ("invalid measurement weight pair",))
                index, weight = item
                if (type(index) is not int or not 0 <= index < len(problem.measurements)
                        or type(weight) is not Fraction or not weight or index in selected):
                    return Report(Verdict.INVALID, ("invalid measurement weights",))
                selected[index] = weight
            if not selected:
                return Report(Verdict.INVALID, ("empty measurement weights",))
        if candidate.remainder is not None:
            assert candidate.slopes is not None and candidate.relax is not None
            remainder, relax = candidate.remainder, candidate.relax
            domain = candidate.domain
            tilt = dict(zip(selected, candidate.slopes, strict=True))
        terms, envelope, candidate = candidate.terms, candidate.envelope, candidate.base
    if not isinstance(problem, ODEProblem) or not isinstance(candidate, ODECandidate):
        return Report(Verdict.INVALID, ("expected ODEProblem and ODECandidate",))
    try:
        box = tuple(tuple(parse_rational(v) for v in ab) for ab in box)
        if len(box) != len(problem.box) or any(len(ab) != 2 for ab in box):
            raise ValueError("box needs two endpoints per parameter")
        if any(not a <= lo <= hi <= b for (lo, hi), (a, b) in
               zip(box, problem.box, strict=True)):
            raise ValueError("box must be contained in the prior")
        if domain is not None:
            if len(domain) != len(box) or any(not a <= lo <= hi <= b for (lo, hi), (a, b) in
                                              zip(box, domain, strict=True)):
                raise ValueError("the domain must contain the box")
            # From here on everything is proved on the domain; ``part`` is the box in its
            # normalized parameters.
            part = [((2 * lo - a - b) / (b - a), (2 * hi - a - b) / (b - a)) if a < b
                    else (Fraction(-1), Fraction(1))
                    for (lo, hi), (a, b) in zip(box, domain, strict=True)]
            box = domain
    except (TypeError, ValueError) as err:
        return Report(Verdict.INVALID, (str(err),))
    m, c = problem.model, candidate
    n, lifted = len(m.states), m.lifted
    rates: tuple[tuple[MPoly, MPoly | None], ...] = tuple((f, None) for f in m.rhs)
    if envelope and m.rational is not None and len(c.pieces[0]) == len(m.user_states) < n:
        n, lifted, rates = len(m.user_states), None, m.rational
    if any(len(ps) != n for ps in c.pieces) or c.breaks[-1] < problem.horizon:
        return Report(Verdict.INVALID, ("candidate state count or horizon is wrong",))
    if any(len(a) != len(box) for a, _ in terms):
        return Report(Verdict.INVALID, ("need one sensitivity or power per parameter",))
    if remainder is not None and (lifted is not None or len(relax) != len(box)):
        return Report(Verdict.INVALID, ("a graded envelope needs a polynomial or rational model",))
    center = tuple((a + b) / 2 for a, b in box)
    half = tuple((b - a) / 2 for a, b in box)
    param_env = dict(zip(m.params, box, strict=True))
    if lifted is not None:
        derived = derived_enclosure_box(lifted, param_env)
        # Independent pseudo-parameters over-approximate all correlated constants.
        center += tuple((a+b)/2 for a, b in derived.values())
        half += tuple((b-a)/2 for a, b in derived.values())
    cp = tuple(Poly.const(v) for v in center)
    # The family at the normalized parameters s: p_i + sum_a slope[a][k][i] s^a, |s_j| <= 1.
    # power[a] holds the exponents a, padded with zeros for the pseudo-parameters.
    slope, power = [], []
    for a, qs in terms:
        reach = Fraction(1)
        for r, x in zip(half, a, strict=False):
            reach *= r ** x
        slope.append([[q.scale(reach) for q in ps] for ps in qs])
        power.append((*a, *(0,) * (len(half) - len(a))))

    def spread(k: int, i: int, x: int) -> Fraction:
        """Largest parameter-dependent part of state i at the end x (0 or 1) of segment k."""
        return sum((abs(q[k][i](x)) for q in slope), Fraction(0))

    w = c.scales
    assert w is not None
    # Initial polynomials have only parameter variables. Give them a dummy time axis.
    order = max((sum(a) for a, _ in terms), default=0)

    def low(a: tuple[int, ...]) -> bool:
        return sum(a[-len(half):]) <= order

    def high(a: tuple[int, ...]) -> bool:
        return not low(a)

    initial_errors, initial_remainder = [], []
    for i, initial in enumerate(m.initial):
        initial = MPoly(("t", *m.params), {(0, *e): v for e, v in initial.terms.items()})
        ex = _expand(initial, Poly(), cp[:len(m.params)], half[:len(m.params)])
        zero = (0,) * len(m.params)
        ex[zero] = ex.get(zero, Poly()) - Poly.const(c.pieces[0][i](0))
        for a, q in zip(power, slope, strict=True):
            unit = a[:len(m.params)]
            ex[unit] = ex.get(unit, Poly()) - Poly.const(q[0][i](0))
        if remainder is not None:
            initial_remainder.append(_absolute({a: p for a, p in ex.items() if high(a)}, depth))
            ex = {a: p for a, p in ex.items() if low(a)}
        initial_errors.append(_absolute(ex, depth) / (1 if envelope else w[i]))
    if lifted is not None:
        u0 = {s: _ieval(p, param_env) for s, p in
              zip(m.user_states, m.initial, strict=True)}
        aux = initial_enclosure_box(lifted, u0, param_env)
        initial_errors = [(max(abs(c.pieces[0][i](0)-a), abs(c.pieces[0][i](0)-b))
                           + spread(0, i, 0)) / (1 if envelope else w[i])
                          for i, (a, b) in enumerate([*u0.values(), *aux.values()])]
    e = _up(max(initial_errors))
    segments: list[dict[str, str]] = []
    measurements: list[dict[str, str]] = []

    margin = Fraction(0)
    variation = [Fraction(0) for _ in slope]
    pending = selected.copy()

    sides: list[tuple[Fraction, tuple[Fraction, ...], Fraction,
                      dict[tuple[int, ...], Fraction], Fraction]] = []

    def excluded(i: int, bound: Fraction, errors: Sequence[Fraction] | None = None,
                 grade: Sequence[Fraction] | None = None) -> Report | None:
        """Report if measurement i excludes the box, given |u - p|_w <= bound at its time,
        or |u_m - p_m| <= errors[m] (+ grade[m] max_j |x_j|^(Q+1)) for every state m."""
        nonlocal margin
        if selected and i not in pending:
            return None
        t, name, y = problem.measurements[i]
        obs = m.observable(name)
        val = obs.compose([Poly.const(v) for v in c(t)[:len(m.user_states)]])(0)
        weight = sum((abs(v)*w[ex.index(1)] for ex, v in obs.terms.items() if any(ex)),
                     Fraction(0))
        error = weight * bound
        if errors is not None:
            error = sum((abs(v) * errors[ex.index(1)] for ex, v in obs.terms.items()
                         if any(ex)), Fraction(0))
        if grade is not None:
            wt = pending.pop(i)
            k = _segment(c.breaks, t)
            x = (t - c.breaks[k]) / (c.breaks[k+1] - c.breaks[k])
            linear = {ex.index(1): v for ex, v in obs.terms.items() if any(ex)}
            sides.append((
                wt, tilt[i], val - y - (problem.bound(i) + error) * (1 if wt > 0 else -1),
                {a: sum((v * q[k][s](x) for s, v in linear.items()), Fraction(0))
                 for a, q in zip(power, slope, strict=True)},
                sum((abs(v) * grade[s] for s, v in linear.items()), Fraction(0))))
            if pending:
                return None
            if affine_exclusion(sides, relax, part):
                return Report(Verdict.VALID, ("exclusion by affine weights",),
                              {"excluded_by": list(selected), "segments": segments,
                               "measurements": measurements})
            return Report(Verdict.INCONCLUSIVE, ("the affine weights do not exclude the box",))
        if selected:
            wt = pending.pop(i)
            margin += wt * (val - y) - abs(wt) * (problem.bound(i) + error)
            k = _segment(c.breaks, t)
            x = (t - c.breaks[k]) / (c.breaks[k+1] - c.breaks[k])
            for j, q in enumerate(slope):
                variation[j] += wt * sum((v * q[k][ex.index(1)](x)
                                         for ex, v in obs.terms.items() if any(ex)), Fraction(0))
            if not pending:
                lower = margin - sum(map(abs, variation))
                if lower > 0:
                    return Report(Verdict.VALID, ("weighted exclusion",),
                                  {"excluded_by": list(selected), "margin": str(lower),
                                   "segments": segments, "measurements": measurements})
                return Report(Verdict.INCONCLUSIVE, ("nonpositive weighted margin",))
            return None
        if slope:
            # The observable is affine in the state: bound each power of s by one.
            k = _segment(c.breaks, t)
            tau = (t - c.breaks[k]) / (c.breaks[k+1] - c.breaks[k])
            for q in slope:
                error += abs(sum((v * q[k][ex.index(1)](tau) for ex, v in obs.terms.items()
                                  if any(ex)), Fraction(0)))
        measurements.append({"measurement": str(i), "deviation": _fmt(abs(val-y)),
                             "error_bound": _fmt(error)})
        if abs(val-y) - error > problem.bound(i):
            return Report(Verdict.VALID, ("entire parameter box proved incompatible",),
                          {"excluded_by": i, "segments": segments,
                           "measurements": measurements})
        return None

    # A measurement needs the tube only up to its own time: the theorem applies to every
    # prefix of the breaks, and at t = 0 to the initial error alone. A parameter whose
    # solution ends before the horizon is not in the feasible set either way.
    due: dict[int, list[int]] = {}
    for i, (t, _, _) in enumerate(problem.measurements):
        due.setdefault(-1 if t == 0 else _segment(c.breaks, t), []).append(i)
    for i in due.get(-1, []):
        if (found := excluded(i, e, initial_errors if envelope else None,
                              initial_remainder if remainder else None)) is not None:
            return found
    for k, ps in enumerate(c.pieces):
        if envelope:
            # Entry: the envelope covers the initial error, or the previous one plus the jump.
            for i in range(n):
                entry = initial_errors[i] if not k else (
                    envelope[k-1][i](1) + abs(ps[i](0) - c.pieces[k-1][i](1))
                    + sum((abs(q[k][i](0) - q[k-1][i](1)) for q in slope), Fraction(0)))
                if envelope[k][i](0) < entry:
                    return Report(Verdict.INCONCLUSIVE,
                                  (f"segment {k}: the envelope misses the entry error",),
                                  {"segments": segments, "measurements": measurements})
                if remainder and remainder[k][i](0) < (remainder[k-1][i](1) if k
                                                       else initial_remainder[i]):
                    return Report(Verdict.INCONCLUSIVE,
                                  (f"segment {k}: the remainder misses the entry error",),
                                  {"segments": segments, "measurements": measurements})
        elif k:
            e = _up(e + max((abs(ps[i](0) - c.pieces[k-1][i](1))
                             + sum((abs(q[k][i](0) - q[k-1][i](1)) for q in slope),
                                   Fraction(0))) / w[i] for i in range(n)))
        h = c.breaks[k+1] - c.breaks[k]
        tp = Poly([c.breaks[k], h])
        allps = (*ps, *cp)
        def expand(f: MPoly, tube: bool, tp: Poly = tp, ps: tuple[Poly, ...] = ps,
                   k: int = k, allps: tuple[Poly, ...] = allps) -> Form:
            """f over the leaf, on the candidate family or on the tube around it."""
            if not slope and not envelope:
                return _expand(f, tp, allps, (*(c.delta * v if tube else Fraction(0)
                                                for v in w), *half))
            size = len(allps)

            def mono(a: int) -> tuple[int, ...]:
                return tuple(int(b == a) for b in range(size))
            forms: list[Form] = [{(0,) * size: tp}]
            for i, p in enumerate(ps):
                form = {(0,) * size: p}
                if tube:
                    form[mono(i)] = (envelope[k][i] + remainder[k][i] if remainder else
                                     envelope[k][i] if envelope else
                                     Poly.const(c.delta * w[i]))
                for a, q in zip(power, slope, strict=True):
                    if q[k][i].coeffs:
                        form[(0,) * n + a] = q[k][i]
                forms.append(form)
            forms += [{(0,) * size: v, mono(n + j): Poly.const(r)} if r else {(0,) * size: v}
                      for j, (v, r) in enumerate(zip(cp, half, strict=True))]
            return compose(f, forms, size)

        # Residuals have parameter uncertainty but no state perturbations.
        zero = (0,) * len(allps)
        if envelope:
            for i, (num, den) in enumerate(rates):
                # speed: derivative in t of state i of the candidate family.
                speed = {zero: ps[i].deriv().scale(1/h)}
                for a, q in zip(power, slope, strict=True):
                    speed[(0,) * n + a] = q[k][i].deriv().scale(1/h)
                # A graded bound e + g max|x|^(Q+1) splits the test by the order in x.
                if not all(upper_solution(num, den, i, m.states[:n], speed, bars[k],
                                          bars[k][i].deriv().scale(1/h), expand, zero,
                                          min(depth, 3), part)
                           for bars, part in ([(envelope, low), (remainder, high)] if remainder
                                              else [(envelope, None)])):
                    return Report(Verdict.INCONCLUSIVE,
                                  (f"segment {k}: the envelope is not an upper solution",),
                                  {"segments": segments, "measurements": measurements})
            segments.append({"envelope_exit": _fmt(max(p(1) for p in envelope[k]))})
            for i in due.get(k, []):
                at = (problem.measurements[i][0] - c.breaks[k]) / h
                if (found := excluded(i, Fraction(0), [p(at) for p in envelope[k]],
                                      [p(at) for p in remainder[k]] if remainder else None)
                        ) is not None:
                    return found
            continue
        rho = Fraction(0)
        for i, f in enumerate(m.rhs):
            ex = expand(f, False)
            ex[zero] = ex.get(zero, Poly()) - ps[i].deriv().scale(1/h)
            for a, q in zip(power, slope, strict=True):
                unit = (0,) * n + a
                ex[unit] = ex.get(unit, Poly()) - q[k][i].deriv().scale(1/h)
            rho = max(rho, _absolute(ex, depth) / w[i])
        rows = []
        for i, f in enumerate(m.rhs):
            row = Fraction(0)
            for j, state in enumerate(m.states):
                ex = expand(f.diff(state), True)
                if i == j:
                    row += sup_upper_bound(ex.pop(zero, Poly()), depth)
                row += w[j] / w[i] * _absolute(ex, depth)
            rows.append(row)
        rho, mu = _up(rho), _up(max(rows))
        worst_den = 1 - max(mu, Fraction(0)) * h
        if worst_den <= 0 or (e + rho*h) >= c.delta * worst_den:
            return Report(Verdict.INCONCLUSIVE, (f"segment {k}: uniform tube did not close",),
                          {"segments": segments, "measurements": measurements})
        segments.append({"rho": _fmt(rho), "mu": _fmt(mu), "entry_error": _fmt(e)})
        for i in due.get(k, []):
            s = problem.measurements[i][0] - c.breaks[k]
            if (found := excluded(i, _propagate(e, rho, mu, s))) is not None:
                return found
        e = _up(_propagate(e, rho, mu, h))
    return Report(Verdict.INCONCLUSIVE, ("uniform measurement bounds do not exclude box",),
                  {"segments": segments, "measurements": measurements})


def _pieces_list(pieces: Sequence[Sequence[Poly]]) -> list[list[list[str]]]:
    return [[[_fmt(v) for v in p.coeffs] or ["0"] for p in ps] for ps in pieces]


def _candidate_dict(c: _BoxCandidate) -> dict[str, Any]:
    if isinstance(c, AffineCandidate):
        return {**_candidate_dict(c.base),
                "sensitivities": [_pieces_list(q) for q in c.sensitivities]}
    if isinstance(c, PolynomialCandidate):
        return {**_candidate_dict(c.base),
                "expansion": [{"powers": list(a), "pieces": _pieces_list(q)}
                              for a, q in c.terms]}
    if isinstance(c, EnvelopeCandidate):
        out = _candidate_dict(PolynomialCandidate(c.base, c.terms) if c.terms else c.base)
        del out["delta"], out["scales"]
        if c.weights is not None:
            out["weights"] = [[i, _fmt(a)] for i, a in c.weights]
        if c.remainder is not None and c.slopes is not None and c.relax is not None:
            out["remainder"] = _pieces_list(c.remainder)
            out["slopes"] = [[_fmt(v) for v in row] for row in c.slopes]
            out["relax"] = [_fmt(v) for v in c.relax]
            if c.domain is not None:
                out["domain"] = [[_fmt(v) for v in ab] for ab in c.domain]
        return {**out, "envelope": _pieces_list(c.envelope)}
    return {"breaks": [_fmt(b) for b in c.breaks], "pieces": _pieces_list(c.pieces),
            "delta": _fmt(c.delta), "scales": [_fmt(v) for v in (c.scales or ())]}


def make_certificate_bounds_ode(
    problem: ODEProblem, candidates: Sequence[_BoxCandidate],
    paving: dict[str, Any],
    upper: Fraction | int | str,
) -> dict[str, Any]:
    """Construct an upper-bound certificate; its claims still need exact replay."""
    first = candidates[0] if candidates else None
    if isinstance(first, (AffineCandidate, PolynomialCandidate, EnvelopeCandidate)):
        first = first.base
    seed = first or ODECandidate(
        (Fraction(0), max(problem.horizon, Fraction(1))),
        (tuple(Poly() for _ in problem.model.states),), Fraction(1))
    base = make_certificate_ode(problem, [([a for a, _ in problem.box], seed)])
    return {"format": base["format"], "version": 2, "kind": "paving_ode",
            "problem": base["problem"], "candidates": [_candidate_dict(c) for c in candidates],
            "paving": paving, "claim": {"upper": _fmt(parse_rational(upper))}}


def check_leaf(job: tuple[ODEProblem, Any, _BoxCandidate, int]) -> Report:
    """Check one excluded leaf of a paving; leaves do not depend on each other."""
    return check_box_ode(*job)


def check_certificate_bounds_ode(obj: Any, depth: int = 6,
                                 run: Callable[..., Iterable[Report]] = map) -> Report:
    """Strict JSON replay with explicit full-prior coverage and outer hull reporting.

    ``run`` applies ``check_leaf`` to the excluded leaves, in order, like ``map``. A caller may
    pass the ``map`` of a process pool; it is then trusted to run that function.
    """
    try:
        return _check_certificate(obj, depth, run)
    except (CertificateODEError, ValueError, TypeError, KeyError, IndexError) as err:
        return Report(Verdict.INVALID, (f"malformed ODE bounds certificate: {err}",))


def _check_certificate(obj: Any, depth: int, run: Callable[..., Iterable[Report]]) -> Report:
    kind = obj.get("kind") if isinstance(obj, dict) else None
    if kind not in ("box_ode", "paving_ode"):
        raise CertificateODEError("expected box_ode or paving_ode")
    fields = {"box", "candidate"} if kind == "box_ode" else {"candidates", "paving"}
    common = {"format", "version", "kind", "problem", "claim"}
    m = _okeys(obj, common | fields | {"provenance"}, common | fields, "certificate")
    raw = [m["candidate"]] if kind == "box_ode" else _olist(
        m["candidates"], "candidates", 10000, nonempty=False)
    # Reuse the established problem and candidate parser, including all size limits.
    # A dummy witness is schema validation only; it does not classify a box.
    pr = m["problem"]
    theta = [ab[0] for ab in pr["box"]]
    candidates: list[_BoxCandidate] = []
    problem = None
    dummy = {"breaks": ["0", "1"], "pieces": [[["0"]] for _ in range(1)], "delta": "1"}
    if not raw:
        # Enforce the parser's model allocation limits before computing lifted
        # arity for the synthetic witness. Full schema validation follows below.
        md = pr["model"]
        st = _ostrs(md["states"], "states", LIMITS_ODE["states"])
        pa = _olist(md["params"], "params", LIMITS_ODE["params"], nonempty=False)
        rhs = _ostrs(md["rhs"], "rhs", LIMITS_ODE["states"])
        initial = _ostrs(md["initial"], "initial", LIMITS_ODE["states"])
        obs = md["observables"]
        if not isinstance(obs, dict) or not obs or len(obs) > 1000:
            raise CertificateODEError("observables must be a nonempty object, at most 1000")
        model = ODEModel(st, pa, rhs, initial, obs)
        dummy["pieces"] = [[["0"] for _ in model.states]]
    for candidate in raw or [dummy]:
        if isinstance(candidate, dict) and "envelope" in candidate:
            _okeys(candidate, {"breaks", "pieces", "expansion", "envelope", "weights",
                               *_GRADED, "domain"}, {"breaks", "pieces", "envelope"}, "candidate")
        else:
            _okeys(candidate, {"breaks", "pieces", "delta", "scales", "sensitivities",
                               "expansion"}, {"breaks", "pieces", "delta"}, "candidate")
        if "sensitivities" in candidate and "expansion" in candidate:
            raise CertificateODEError("give sensitivities or an expansion, not both")
        plain = {k: v for k, v in candidate.items()
                 if k not in ("sensitivities", "expansion", "envelope", "weights", *_GRADED,
                              "domain")}
        witness = {"delta": "1", **plain, "theta": theta}
        base = {"format": m["format"], "version": m["version"], "kind": "witness_ode",
                "problem": pr, "witnesses": [witness]}
        if "provenance" in m:
            base["provenance"] = m["provenance"]
        _, problem, ws, _ = parse_certificate_ode(base)
        parsed = ws[0][1]

        # Every coefficient has the shape of "pieces", so the same parser and limits apply.
        def pieces(q: Any, base: dict[str, Any] = base,
                   witness: dict[str, Any] = witness) -> _Pieces:
            _, _, qs, _ = parse_certificate_ode(
                {**base, "witnesses": [{**witness, "pieces": q}]})
            return tuple(qs[0][1].pieces)
        terms = []
        if "expansion" in candidate:
            for term in _olist(candidate["expansion"], "expansion", MAX_TERMS):
                _okeys(term, {"powers", "pieces"}, {"powers", "pieces"}, "expansion term")
                a = _olist(term["powers"], "powers", LIMITS_ODE["params"])
                if len(a) != len(theta):
                    raise CertificateODEError("need one power per parameter")
                terms.append((tuple(a), pieces(term["pieces"])))
        if "envelope" in candidate:
            weights = None
            if "weights" in candidate:
                pairs = _olist(candidate["weights"], "weights", len(problem.measurements))
                seen: dict[int, Fraction] = {}
                for pair in pairs:
                    i, a = _olist(pair, "weight pair", 2)
                    if type(i) is not int or not 0 <= i < len(problem.measurements) or i in seen:
                        raise CertificateODEError("invalid or repeated weight index")
                    seen[i] = _orat(a, "weight")
                    if not seen[i]:
                        raise CertificateODEError("zero weight")
                if not seen:
                    raise CertificateODEError("empty weights")
                weights = tuple(seen.items())
            graded: tuple[Any, ...] = ()
            if any(k in candidate for k in _GRADED):
                if not all(k in candidate for k in (*_GRADED, "weights")):
                    raise CertificateODEError("a graded envelope needs weights, remainder, "
                                              "slopes and relax")

                def row(v: Any, name: str) -> tuple[Fraction, ...]:
                    return tuple(_orat(x, name) for x in _olist(v, name, LIMITS_ODE["params"]))
                graded = (pieces(candidate["remainder"]),
                          tuple(row(v, "slopes") for v in _olist(
                              candidate["slopes"], "slopes", len(problem.measurements))),
                          row(candidate["relax"], "relax"))
                if "domain" in candidate:
                    ends = [row(v, "domain") for v in _olist(candidate["domain"], "domain",
                                                             LIMITS_ODE["params"])]
                    if any(len(v) != 2 for v in ends):
                        raise CertificateODEError("domain intervals need two endpoints")
                    graded += (tuple((v[0], v[1]) for v in ends),)
            elif "domain" in candidate:
                raise CertificateODEError("a domain needs a graded envelope")
            candidates.append(EnvelopeCandidate(parsed, tuple(terms), pieces(
                candidate["envelope"]), weights, *graded))
            continue
        if terms:
            candidates.append(PolynomialCandidate(parsed, tuple(terms)))
            continue
        if "sensitivities" not in candidate:
            candidates.append(parsed)
            continue
        family = [pieces(q) for q in _olist(candidate["sensitivities"], "sensitivities",
                                            LIMITS_ODE["params"])]
        if len(family) != len(theta):
            raise CertificateODEError("need one sensitivity per parameter")
        candidates.append(AffineCandidate(parsed, tuple(family)))
    assert problem is not None
    if not raw:
        candidates = []
    if kind == "box_ode":
        _okeys(m["claim"], {"status"}, {"status"}, "claim")
        if m["claim"]["status"] != "outside":
            raise CertificateODEError("only outside box claims are supported")
        bs = _olist(m["box"], "box", len(problem.box))
        if any(not isinstance(ab, list) or len(ab) != 2 for ab in bs):
            raise CertificateODEError("box intervals need exactly two endpoints")
        box = tuple(tuple(_orat(v, "box endpoint") for v in ab) for ab in bs)
        return check_box_ode(problem, box, candidates[0], depth)
    _okeys(m["claim"], {"upper"}, {"upper"}, "claim")
    upper = _orat(m["claim"]["upper"], "upper")
    if upper < 0:
        raise CertificateODEError("upper must be nonnegative")
    stack = [(m["paving"], problem.box, 0)]
    outer, jobs, count = [], [], 0
    while stack:
        node, box, level = stack.pop()
        count += 1
        if count > 200000 or level > 200:
            raise CertificateODEError("paving size/depth limit exceeded")
        if not isinstance(node, dict):
            raise CertificateODEError("paving node must be an object")
        if "split" in node:
            _okeys(node, {"split", "at", "children"}, {"split", "at", "children"}, "split")
            axis = node["split"]
            if type(axis) is not int or not 0 <= axis < len(box):
                raise CertificateODEError("invalid split axis")
            at = _orat(node["at"], "split point")
            if not box[axis][0] < at < box[axis][1]:
                raise CertificateODEError("split must lie strictly inside its parent")
            children = node["children"]
            if not isinstance(children, list) or len(children) != 2:
                raise CertificateODEError("split needs exactly two children")
            left, right = list(box), list(box)
            left[axis] = (box[axis][0], at)
            right[axis] = (at, box[axis][1])
            stack.extend([(children[0], tuple(left), level+1),
                          (children[1], tuple(right), level+1)])
        elif node.get("status") == "unresolved":
            _okeys(node, {"status"}, {"status"}, "unresolved leaf")
            outer.append(box[problem.target])
        else:
            _okeys(node, {"status", "candidate"}, {"status", "candidate"}, "outside leaf")
            idx = node["candidate"]
            if (node["status"] != "outside" or type(idx) is not int
                    or not 0 <= idx < len(candidates)):
                raise CertificateODEError("invalid outside leaf or candidate index")
            jobs.append((problem, box, candidates[idx], depth))
    reports = list(run(check_leaf, jobs))
    if len(reports) != len(jobs):
        raise CertificateODEError("some outside leaves were not checked")
    hull = (min(a for a, _ in outer), max(b for _, b in outer)) if outer else None
    width = hull[1]-hull[0] if hull else Fraction(0)
    details = {"upper": _fmt(width), "hull": [_fmt(v) for v in hull] if hull else None,
               "empty": not outer, "outside_leaves": len(jobs), "unresolved_leaves": len(outer)}
    # An unverified exclusion cannot justify an upper claim, even if other leaves close.
    for verdict in (Verdict.INVALID, Verdict.INCONCLUSIVE):
        if any(r.verdict is verdict for r in reports):
            return Report(verdict, ("some outside leaves failed verification",),
                          {"leaf_reports": [r.to_dict() for r in reports]})
    if upper < width:
        return Report(Verdict.INVALID, ("claimed upper is smaller than retained hull width",),
                      details, code="INVALID_FALSE_CLAIM")
    return Report(Verdict.VALID, ("full prior covered; ODE diameter upper bound verified",),
                  details)
