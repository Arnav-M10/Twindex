"""Uniform polynomial and lifted ODE exclusion and paving replay (trusted, exact, stdlib only).

Apply the weighted tube continuation theorem uniformly in theta. Expansion in
normalized deviations bounds all parameter values, including their dependence
in the initial data. A VALID box is an exclusion proof, not a compatible witness.
"""
from collections.abc import Sequence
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
from .rational import parse_rational


class _ExpansionLimit(ValueError):
    pass


def _expand(f: MPoly, t: Poly, ps: Sequence[Poly], radii: Sequence[Fraction]
            ) -> dict[tuple[int, ...], Poly]:
    # Bound normalized-deviation expansion BEFORE allocating its Cartesian products.
    cost = 0
    for ex in f.terms:
        terms = 1
        for power in ex[1:]:
            terms *= power + 1
            if terms > 20000:
                raise _ExpansionLimit('uniform expansion exceeds 20000 terms')
        cost += terms
        if cost > 20000:
            raise _ExpansionLimit('uniform expansion exceeds 20000 terms')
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


_Form = dict[tuple[int, ...], Poly]


def _form_mul(a: _Form, b: _Form) -> _Form:
    if len(a) * len(b) > 20000:
        raise _ExpansionLimit('uniform expansion exceeds 20000 terms')
    out: _Form = {}
    for ea, pa in a.items():
        for eb, pb in b.items():
            e = tuple(x + y for x, y in zip(ea, eb, strict=True))
            out[e] = out.get(e, Poly()) + pa * pb
    return out


def _compose(f: MPoly, forms: Sequence[_Form], size: int) -> _Form:
    """f with variable v replaced by forms[v], a polynomial in ``size`` deviations."""
    out: _Form = {}
    powers: list[list[_Form]] = [[{(0,) * size: Poly.const(1)}] for _ in forms]
    for ex, c in f.terms.items():
        term: _Form = {(0,) * size: Poly.const(c)}
        for cache, form, k in zip(powers, forms, ex, strict=True):
            while len(cache) <= k:
                cache.append(_form_mul(cache[-1], form))
            if k:
                term = _form_mul(term, cache[k])
        for e, q in term.items():
            out[e] = out.get(e, Poly()) + q
        if len(out) > 20000:
            raise _ExpansionLimit('uniform expansion exceeds 20000 terms')
    return out


def _absolute(expansion: dict[tuple[int, ...], Poly], depth: int) -> Fraction:
    return sum((sup_abs_bound(p, depth) for p in expansion.values()), Fraction(0))


def check_box_ode(problem: ODEProblem, box: Any, candidate: ODECandidate | AffineCandidate,
                  depth: int = 6) -> Report:
    """Prove exclusion of every theta in box; failed sufficient tests are inconclusive."""
    try:
        return _check_box_ode(problem, box, candidate, depth)
    except (_ExpansionLimit, UndecidedInitial, UndefinedInitial) as err:
        return Report(Verdict.INCONCLUSIVE, (str(err),),
                      code=("INCONCLUSIVE_RESOURCE_LIMIT" if isinstance(err, _ExpansionLimit)
                            else "INCONCLUSIVE_UNDECIDABLE_INITIAL"))


def _check_box_ode(problem: ODEProblem, box: Any, candidate: ODECandidate | AffineCandidate,
                   depth: int) -> Report:
    slopes: tuple[tuple[tuple[Poly, ...], ...], ...] = ()
    if isinstance(candidate, AffineCandidate):
        slopes, candidate = candidate.sensitivities, candidate.base
    if not isinstance(problem, ODEProblem) or not isinstance(candidate, ODECandidate):
        return Report(Verdict.INVALID, ("expected ODEProblem and ODECandidate",))
    try:
        box = tuple(tuple(parse_rational(v) for v in ab) for ab in box)
        if len(box) != len(problem.box) or any(len(ab) != 2 for ab in box):
            raise ValueError("box needs two endpoints per parameter")
        if any(not a <= lo <= hi <= b for (lo, hi), (a, b) in
               zip(box, problem.box, strict=True)):
            raise ValueError("box must be contained in the prior")
    except (TypeError, ValueError) as err:
        return Report(Verdict.INVALID, (str(err),))
    m, c = problem.model, candidate
    n = len(m.states)
    if any(len(ps) != n for ps in c.pieces) or c.breaks[-1] < problem.horizon:
        return Report(Verdict.INVALID, ("candidate state count or horizon is wrong",))
    if slopes and len(slopes) != len(box):
        return Report(Verdict.INVALID, ("need one sensitivity per parameter",))
    center = tuple((a + b) / 2 for a, b in box)
    half = tuple((b - a) / 2 for a, b in box)
    param_env = dict(zip(m.params, box, strict=True))
    if m.lifted is not None:
        derived = derived_enclosure_box(m.lifted, param_env)
        # Independent pseudo-parameters over-approximate all correlated constants.
        center += tuple((a+b)/2 for a, b in derived.values())
        half += tuple((b-a)/2 for a, b in derived.values())
    cp = tuple(Poly.const(v) for v in center)
    # The family at the normalized parameters s: p_i + sum_j slope[j][k][i] s_j, |s_j| <= 1.
    slope = [[[q.scale(half[j]) for q in ps] for ps in qs] for j, qs in enumerate(slopes)]

    def spread(k: int, i: int, x: int) -> Fraction:
        """Largest parameter-dependent part of state i at the end x (0 or 1) of segment k."""
        return sum((abs(q[k][i](x)) for q in slope), Fraction(0))

    w = c.scales
    assert w is not None
    # Initial polynomials have only parameter variables. Give them a dummy time axis.
    initial_errors = []
    for i, initial in enumerate(m.initial):
        initial = MPoly(("t", *m.params), {(0, *e): v for e, v in initial.terms.items()})
        ex = _expand(initial, Poly(), cp[:len(m.params)], half[:len(m.params)])
        zero = (0,) * len(m.params)
        ex[zero] = ex.get(zero, Poly()) - Poly.const(c.pieces[0][i](0))
        for j, q in enumerate(slope):
            unit = tuple(int(a == j) for a in range(len(m.params)))
            ex[unit] = ex.get(unit, Poly()) - Poly.const(q[0][i](0))
        initial_errors.append(_absolute(ex, depth) / w[i])
    if m.lifted is not None:
        u0 = {s: _ieval(p, param_env) for s, p in
              zip(m.user_states, m.initial, strict=True)}
        aux = initial_enclosure_box(m.lifted, u0, param_env)
        initial_errors = [max(abs(c.pieces[0][i](0)-a), abs(c.pieces[0][i](0)-b))/w[i]
                          + spread(0, i, 0)/w[i]
                          for i, (a, b) in enumerate([*u0.values(), *aux.values()])]
    e = _up(max(initial_errors))
    segments: list[dict[str, str]] = []
    measurements: list[dict[str, str]] = []

    def excluded(i: int, bound: Fraction) -> Report | None:
        """Report if measurement i excludes the box, given |u - p|_w <= bound at its time."""
        t, name, y = problem.measurements[i]
        obs = m.observable(name)
        val = obs.compose([Poly.const(v) for v in c(t)[:len(m.user_states)]])(0)
        weight = sum((abs(v)*w[ex.index(1)] for ex, v in obs.terms.items() if any(ex)),
                     Fraction(0))
        error = weight * bound
        if slope:
            # The observable is affine in the state, so the family's value is affine in s.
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
        if (found := excluded(i, e)) is not None:
            return found
    for k, ps in enumerate(c.pieces):
        if k:
            e = _up(e + max((abs(ps[i](0) - c.pieces[k-1][i](1))
                             + sum((abs(q[k][i](0) - q[k-1][i](1)) for q in slope),
                                   Fraction(0))) / w[i] for i in range(n)))
        h = c.breaks[k+1] - c.breaks[k]
        tp = Poly([c.breaks[k], h])
        allps = (*ps, *cp)
        def expand(f: MPoly, tube: bool, tp: Poly = tp, ps: tuple[Poly, ...] = ps,
                   k: int = k, allps: tuple[Poly, ...] = allps) -> _Form:
            """f over the leaf, on the candidate family or on the tube around it."""
            if not slope:
                return _expand(f, tp, allps, (*(c.delta * v if tube else Fraction(0)
                                                for v in w), *half))
            size = len(allps)

            def mono(a: int) -> tuple[int, ...]:
                return tuple(int(b == a) for b in range(size))
            forms: list[_Form] = [{(0,) * size: tp}]
            for i, p in enumerate(ps):
                form = {(0,) * size: p}
                if tube:
                    form[mono(i)] = Poly.const(c.delta * w[i])
                for j, q in enumerate(slope):
                    if q[k][i].coeffs:
                        form[mono(n + j)] = q[k][i]
                forms.append(form)
            forms += [{(0,) * size: v, mono(n + j): Poly.const(r)} if r else {(0,) * size: v}
                      for j, (v, r) in enumerate(zip(cp, half, strict=True))]
            return _compose(f, forms, size)

        # Residuals have parameter uncertainty but no state perturbations.
        zero = (0,) * len(allps)
        rho = Fraction(0)
        for i, f in enumerate(m.rhs):
            ex = expand(f, False)
            ex[zero] = ex.get(zero, Poly()) - ps[i].deriv().scale(1/h)
            for j, q in enumerate(slope):
                unit = tuple(int(b == n + j) for b in range(len(allps)))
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


def _candidate_dict(c: ODECandidate | AffineCandidate) -> dict[str, Any]:
    if isinstance(c, AffineCandidate):
        return {**_candidate_dict(c.base), "sensitivities": [
            [[[_fmt(v) for v in p.coeffs] or ["0"] for p in ps] for ps in q]
            for q in c.sensitivities]}
    return {"breaks": [_fmt(b) for b in c.breaks],
            "pieces": [[[_fmt(v) for v in p.coeffs] or ["0"] for p in ps] for ps in c.pieces],
            "delta": _fmt(c.delta), "scales": [_fmt(v) for v in (c.scales or ())]}


def make_certificate_bounds_ode(
    problem: ODEProblem, candidates: Sequence[ODECandidate | AffineCandidate],
    paving: dict[str, Any],
    upper: Fraction | int | str,
) -> dict[str, Any]:
    """Construct an upper-bound certificate; its claims still need exact replay."""
    first = candidates[0] if candidates else None
    seed = first.base if isinstance(first, AffineCandidate) else first or ODECandidate(
        (Fraction(0), max(problem.horizon, Fraction(1))),
        (tuple(Poly() for _ in problem.model.states),), Fraction(1))
    base = make_certificate_ode(problem, [([a for a, _ in problem.box], seed)])
    return {"format": base["format"], "version": 2, "kind": "paving_ode",
            "problem": base["problem"], "candidates": [_candidate_dict(c) for c in candidates],
            "paving": paving, "claim": {"upper": _fmt(parse_rational(upper))}}


def check_certificate_bounds_ode(obj: Any, depth: int = 6) -> Report:
    """Strict JSON replay with explicit full-prior coverage and outer hull reporting."""
    try:
        return _check_certificate(obj, depth)
    except (CertificateODEError, ValueError, TypeError, KeyError, IndexError) as err:
        return Report(Verdict.INVALID, (f"malformed ODE bounds certificate: {err}",))


def _check_certificate(obj: Any, depth: int) -> Report:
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
    candidates: list[ODECandidate | AffineCandidate] = []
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
        _okeys(candidate, {"breaks", "pieces", "delta", "scales", "sensitivities"},
               {"breaks", "pieces", "delta"}, "candidate")
        slopes = candidate.get("sensitivities", ())      # an explicit null is malformed
        plain = {k: v for k, v in candidate.items() if k != "sensitivities"}
        witness = {**plain, "theta": theta}
        base = {"format": m["format"], "version": m["version"], "kind": "witness_ode",
                "problem": pr, "witnesses": [witness]}
        if "provenance" in m:
            base["provenance"] = m["provenance"]
        _, problem, ws, _ = parse_certificate_ode(base)
        parsed = ws[0][1]
        if "sensitivities" not in candidate:
            candidates.append(parsed)
            continue
        # Each sensitivity has the shape of "pieces", so the same parser and limits apply.
        family = []
        for q in _olist(slopes, "sensitivities", LIMITS_ODE["params"]):
            _, _, qs, _ = parse_certificate_ode(
                {**base, "witnesses": [{**witness, "pieces": q}]})
            family.append(qs[0][1].pieces)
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
    outer, reports, count, outside = [], [], 0, 0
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
            report = check_box_ode(problem, box, candidates[idx], depth)
            reports.append(report)
            outside += 1
    hull = (min(a for a, _ in outer), max(b for _, b in outer)) if outer else None
    width = hull[1]-hull[0] if hull else Fraction(0)
    details = {"upper": _fmt(width), "hull": [_fmt(v) for v in hull] if hull else None,
               "empty": not outer, "outside_leaves": outside, "unresolved_leaves": len(outer)}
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
