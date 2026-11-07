"""The certificate checker (trusted core). Exact rational arithmetic only.

Mathematical basis (proved in docs/THEORY.md):

(T1) For theta >= 0 the problem has a unique classical solution u_theta.
(T2) If p(0) = p(1) = 0 and |-p'' + q p^3 - 1| <= rho on [0, 1], then
     |u_theta(x) - p(x)| <= rho * x (1 - x) / 2 on [0, 1].
(T3) For fixed p the residual is affine in theta, so for theta in c +- h,
     sup |r(.; theta)| <= sup |r(.; c)| + sum_j h_j sup |B_j p^3|.

Consequences at a sensor x_i with s_i = rho * x_i (1 - x_i) / 2:
     |p(x_i) - y_i| + s_i <= eps   proves |u(x_i) - y_i| <= eps,
     |p(x_i) - y_i| - s_i >  eps   proves |u(x_i) - y_i| >  eps.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field
from enum import Enum
from fractions import Fraction
from typing import Any

from .affine import ExpansionTooLarge, affine_residual_bound, sensor_range
from .certificate import (
    Certificate,
    CertificateError,
    Paving,
    PavingLeaf,
    PavingSplit,
    parse_certificate,
)
from .model import V1_MODEL, Model, Problem, barrier
from .poly import Poly, sup_abs_bound
from .rational import format_rational, parse_rational

__all__ = [
    "Verdict",
    "Report",
    "DEFAULT_DEPTH",
    "check_witness",
    "check_pair",
    "check_box",
    "check_paving",
    "check_certificate",
    "box_residual_bound",
]

DEFAULT_DEPTH = 6


class Verdict(Enum):
    VALID = "VALID"
    INVALID = "INVALID"
    INCONCLUSIVE = "INCONCLUSIVE"


@dataclass(frozen=True)
class Report:
    verdict: Verdict
    reasons: tuple[str, ...] = ()
    details: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "verdict": self.verdict.value,
            "reasons": list(self.reasons),
            "details": self.details,
        }


def _invalid(*reasons: str, **details: Any) -> Report:
    return Report(Verdict.INVALID, tuple(reasons), dict(details))


def _fmt(q: Fraction) -> str:
    return format_rational(q)


def _bad_inputs(problem: object, p: object) -> str | None:
    if not isinstance(problem, Problem):
        return "problem must be a twindex.model.Problem"
    if not isinstance(p, Poly):
        return "candidate must be a twindex.poly.Poly"
    return None


_ZERO_BC = (Fraction(0), Fraction(0))


def _boundary_ok(p: Poly, bc: tuple[Fraction, Fraction] = _ZERO_BC) -> str | None:
    """Candidates must match the model's boundary values exactly (sensitivities: zero)."""
    if p(0) != bc[0]:
        return f"p(0) = {_fmt(p(0))} must be exactly {_fmt(bc[0])}"
    if p(1) != bc[1]:
        return f"p(1) = {_fmt(p(1))} must be exactly {_fmt(bc[1])}"
    return None


def _sensor_analysis(
    problem: Problem,
    p: Poly,
    rho: Fraction,
    sens: Sequence[Poly] = (),
    half_width: Sequence[Fraction] = (),
) -> tuple[bool, list[int], list[dict[str, Any]]]:
    """Return (all_inside, proved_outside_indices, per-sensor details).

    With an affine family the candidate value at x ranges over [lo, hi] (exactly);
    without one, lo = hi = p(x).
    """
    eps = problem.epsilon
    all_inside = True
    outside: list[int] = []
    rows = []
    for i, (x, y) in enumerate(zip(problem.sensors, problem.data, strict=True)):
        lo, hi = sensor_range(p, sens, half_width, x) if sens else (p(x), p(x))
        dev = max(abs(lo - y), abs(hi - y))  # worst case over the family
        s = rho * barrier(x)
        if dev + s > eps:
            all_inside = False
        if lo - y > eps + s or y - hi > eps + s:  # every member is too far on one side
            outside.append(i)
        rows.append(
            {
                "x": _fmt(x),
                "deviation": _fmt(dev),
                "error_bound": _fmt(s),
                "slack": _fmt(eps - dev - s),
            }
        )
    return all_inside, outside, rows


def check_witness(
    problem: Problem, theta: Sequence[Fraction | int | str], p: Poly, depth: int = DEFAULT_DEPTH
) -> Report:
    """Claim: theta is in C_y. VALID proves it; INVALID means malformed or disproved."""
    bad = _bad_inputs(problem, p)
    if bad:
        return _invalid(bad)
    try:
        t = tuple(parse_rational(v) for v in theta)
    except (TypeError, ValueError) as e:
        return _invalid(f"theta: {e}")
    if len(t) != problem.num_params:
        return _invalid(f"theta must have {problem.num_params} entries")
    if not problem.contains(t):
        return _invalid("theta lies outside the prior box", theta=[_fmt(v) for v in t])
    bc = _boundary_ok(p, problem.model.boundary)
    if bc:
        return _invalid(bc)
    rho = sup_abs_bound(problem.model.residual(p, t), depth)
    all_inside, outside, rows = _sensor_analysis(problem, p, rho)
    details = {"theta": [_fmt(v) for v in t], "rho": _fmt(rho), "sensors": rows}
    if outside:
        return Report(
            Verdict.INVALID,
            tuple(f"proved incompatible at sensor x = {rows[i]['x']}" for i in outside),
            details,
        )
    if all_inside:
        return Report(Verdict.VALID, ("theta is data-compatible",), details)
    return Report(
        Verdict.INCONCLUSIVE,
        ("residual bound too large to decide every sensor; refine p or raise depth",),
        details,
    )


def check_pair(
    problem: Problem,
    w1: tuple[Sequence[Fraction | int | str], Poly],
    w2: tuple[Sequence[Fraction | int | str], Poly],
    claimed_gap: Fraction | int | str,
    depth: int = DEFAULT_DEPTH,
) -> Report:
    """Claim: both thetas are in C_y and |theta_k - theta'_k| >= claimed_gap."""
    try:
        gap_claim = parse_rational(claimed_gap)
        t1 = tuple(parse_rational(v) for v in w1[0])
        t2 = tuple(parse_rational(v) for v in w2[0])
    except (TypeError, ValueError) as e:
        return _invalid(f"pair: {e}")
    if gap_claim < 0:
        return _invalid("claimed gap must be nonnegative")
    r1 = check_witness(problem, *w1, depth=depth)
    r2 = check_witness(problem, *w2, depth=depth)
    if not isinstance(problem, Problem):
        return r1
    k = problem.target
    details: dict[str, Any] = {"witnesses": [r1.to_dict(), r2.to_dict()]}
    if len(t1) == problem.num_params and len(t2) == problem.num_params:
        actual = abs(t1[k] - t2[k])
        details["target_index"] = k
        details["actual_gap"] = _fmt(actual)
        details["claimed_gap"] = _fmt(gap_claim)
        if actual < gap_claim:
            return Report(
                Verdict.INVALID,
                (f"claimed gap {_fmt(gap_claim)} exceeds the exact gap {_fmt(actual)}",),
                details,
            )
    verdicts = {r1.verdict, r2.verdict}
    for worst in (Verdict.INVALID, Verdict.INCONCLUSIVE):
        if worst in verdicts:
            reasons = tuple(
                f"witness {i + 1}: {msg}"
                for i, r in enumerate((r1, r2))
                if r.verdict is worst
                for msg in r.reasons
            )
            return Report(worst, reasons, details)
    diameter = abs(t1[k] - t2[k])
    details["diameter_lower_bound"] = _fmt(diameter)
    details["recovery_error_lower_bound"] = _fmt(diameter / 2)
    return Report(
        Verdict.VALID,
        (
            f"both witnesses are data-compatible; D_Q(y) >= {_fmt(diameter)}, so every "
            f"estimator of theta_{k} has worst-case error >= {_fmt(diameter / 2)} "
            "on these data",
        ),
        details,
    )


class _CandidateCache:
    """Per-candidate quantities that do not depend on the box: p'', f(p), sup |B_j f(p)|."""

    def __init__(self, p: Poly, depth: int, model: Model):
        self.p = p
        self.depth = depth
        self.model = model
        self.p2 = p.deriv(2)
        self.fp = model.f_of(p)
        self._sup_bj_fp: list[Fraction | None] = [None] * model.num_params

    def sup_bj_fp(self, j: int) -> Fraction:
        v = self._sup_bj_fp[j]
        if v is None:
            v = sup_abs_bound(self.model.basis[j] * self.fp, self.depth)
            self._sup_bj_fp[j] = v
        return v

    def residual(self, theta: Sequence[Fraction]) -> Poly:
        return -self.p2 + self.model.q(theta) * self.fp - self.model.source


def box_residual_bound(
    center: Sequence[Fraction],
    half_width: Sequence[Fraction],
    p: Poly,
    depth: int = DEFAULT_DEPTH,
    cache: _CandidateCache | None = None,
    model: Model = V1_MODEL,
) -> Fraction:
    """Upper bound of sup_{x in [0,1], theta in center +- half_width} |r(x; theta)| (T3)."""
    cc = cache if cache is not None else _CandidateCache(p, depth, model)
    rho = sup_abs_bound(cc.residual(center), depth)
    for j, h in enumerate(half_width):
        if h:
            rho += h * cc.sup_bj_fp(j)
    return rho


def _check_sensitivities(sens: Sequence[object], n: int) -> str | None:
    if not sens:
        return None
    if len(sens) != n:
        return f"sensitivities must have {n} entries"
    for j, s in enumerate(sens):
        if not isinstance(s, Poly):
            return f"sensitivities[{j}] must be a Poly"
        bc = _boundary_ok(s)
        if bc:
            return f"sensitivities[{j}]: {bc}"
    return None


def _family_bound(
    model: Model,
    c: Sequence[Fraction],
    h: Sequence[Fraction],
    p: Poly,
    sens: Sequence[Poly],
    depth: int,
    cache: _CandidateCache | None,
) -> Fraction:
    if sens:
        return affine_residual_bound(model, c, h, p, sens, depth)
    return box_residual_bound(c, h, p, depth, cache, model)


def check_box(
    problem: Problem,
    center: Sequence[Fraction | int | str],
    half_width: Sequence[Fraction | int | str],
    p: Poly,
    status: str,
    depth: int = DEFAULT_DEPTH,
    sensitivities: Sequence[Poly] = (),
) -> Report:
    """Claim: B = center +- half_width lies inside C_y ('inside') or misses it ('outside').

    With ``sensitivities`` the candidate is the affine family p + sum_j D_j s_j.
    """
    bad = _bad_inputs(problem, p)
    if bad:
        return _invalid(bad)
    try:
        c = tuple(parse_rational(v) for v in center)
        h = tuple(parse_rational(v) for v in half_width)
    except (TypeError, ValueError) as e:
        return _invalid(f"box: {e}")
    n = problem.num_params
    if len(c) != n or len(h) != n:
        return _invalid(f"center and half_width must have {n} entries")
    if any(v < 0 for v in h):
        return _invalid("half_width entries must be nonnegative")
    if status not in ("inside", "outside"):
        return _invalid("status must be 'inside' or 'outside'")
    for j, ((lo, hi), cj, hj) in enumerate(zip(problem.box, c, h, strict=True)):
        if cj - hj < lo or cj + hj > hi:
            return _invalid(f"box exceeds the prior box in coordinate {j}")
    bc = _boundary_ok(p, problem.model.boundary)
    if bc:
        return _invalid(bc)
    sens = tuple(sensitivities)
    bad_sens = _check_sensitivities(sens, n)
    if bad_sens:
        return _invalid(bad_sens)
    try:
        rho = _family_bound(problem.model, c, h, p, sens, depth, None)
    except ExpansionTooLarge as e:
        return _invalid(str(e))
    all_inside, outside, rows = _sensor_analysis(problem, p, rho, sens, h)
    details = {
        "center": [_fmt(v) for v in c],
        "half_width": [_fmt(v) for v in h],
        "rho": _fmt(rho),
        "sensors": rows,
    }
    all_msg = "every theta in the box is data-compatible"
    none_msg = "no theta in the box is data-compatible"
    undecided = Report(
        Verdict.INCONCLUSIVE, ("could not decide the box; split it or refine p",), details
    )
    if status == "inside":
        if all_inside:
            return Report(Verdict.VALID, (all_msg,), details)
        if outside:
            return Report(Verdict.INVALID, (f"proved: {none_msg}",), details)
        return undecided
    if outside:
        return Report(Verdict.VALID, (none_msg,), details)
    if all_inside:
        return Report(Verdict.INVALID, (f"proved: {all_msg}",), details)
    return undecided


def check_paving(problem: Problem, paving: Paving, depth: int = DEFAULT_DEPTH) -> Report:
    """Verify a SIVIA paving and its claim lower <= D_Q(y) <= upper (DESIGN.md section 6)."""
    if not isinstance(problem, Problem):
        return _invalid("problem must be a twindex.model.Problem")
    if not isinstance(paving, Paving):
        return _invalid("paving must be a twindex.certificate.Paving")
    k = problem.target
    caches: dict[int, _CandidateCache] = {}
    counts = {"inside": 0, "outside": 0, "unresolved": 0}
    inside_lo: Fraction | None = None
    inside_hi: Fraction | None = None
    outer_lo: Fraction | None = None
    outer_hi: Fraction | None = None
    undecided: list[str] = []
    stack: list[tuple[PavingLeaf | PavingSplit, tuple[tuple[Fraction, Fraction], ...], str]] = [
        (paving.root, problem.box, "paving")
    ]
    while stack:
        node, box, where = stack.pop()
        if isinstance(node, PavingSplit):
            if node.axis >= problem.num_params:
                return _invalid(f"{where}: split axis {node.axis} exceeds the model's parameters")
            lo, hi = box[node.axis]
            if not (lo < node.at < hi):
                return _invalid(f"{where}: split point {_fmt(node.at)} not strictly inside "
                                f"[{_fmt(lo)}, {_fmt(hi)}] on axis {node.axis}")
            left = tuple((lo_, node.at) if j == node.axis else (lo_, hi_)
                         for j, (lo_, hi_) in enumerate(box))
            right = tuple((node.at, hi_) if j == node.axis else (lo_, hi_)
                          for j, (lo_, hi_) in enumerate(box))
            stack.append((node.right, right, f"{where}.children[1]"))
            stack.append((node.left, left, f"{where}.children[0]"))
            continue
        counts[node.status] += 1
        lo_k, hi_k = box[k]
        if node.status in ("inside", "unresolved"):
            outer_lo = lo_k if outer_lo is None else min(outer_lo, lo_k)
            outer_hi = hi_k if outer_hi is None else max(outer_hi, hi_k)
        if node.status == "inside":
            inside_lo = lo_k if inside_lo is None else min(inside_lo, lo_k)
            inside_hi = hi_k if inside_hi is None else max(inside_hi, hi_k)
        if node.status == "unresolved":
            continue
        assert node.p is not None
        bc = _boundary_ok(paving.candidates[node.p], problem.model.boundary)
        if bc:
            return _invalid(f"{where}: candidates[{node.p}]: {bc}")
        cache = caches.get(node.p)
        if cache is None:
            cache = caches[node.p] = _CandidateCache(
                paving.candidates[node.p], depth, problem.model
            )
        center = tuple((lo + hi) / 2 for lo, hi in box)
        half = tuple((hi - lo) / 2 for lo, hi in box)
        sens = tuple(paving.candidates[j] for j in (node.s or ()))
        bad_sens = _check_sensitivities(sens, problem.num_params)
        if bad_sens:
            return _invalid(f"{where}: {bad_sens}")
        try:
            rho = _family_bound(problem.model, center, half, cache.p, sens, depth, cache)
        except ExpansionTooLarge as e:
            return _invalid(f"{where}: {e}")
        all_inside, outside, _ = _sensor_analysis(problem, cache.p, rho, sens, half)
        if node.status == "inside":
            if outside:
                return _invalid(f"{where}: labelled inside but proved disjoint from C_y")
            if not all_inside:
                undecided.append(where)
        else:
            if all_inside:
                return _invalid(f"{where}: labelled outside but proved inside C_y")
            if not outside:
                undecided.append(where)

    lower_cert = None
    if inside_lo is not None and inside_hi is not None:
        lower_cert = inside_hi - inside_lo
    upper_cert = Fraction(0)
    if outer_lo is not None and outer_hi is not None:
        upper_cert = outer_hi - outer_lo
    details: dict[str, Any] = {
        "leaves": counts,
        "target_index": k,
        "certified_lower": None if lower_cert is None else _fmt(lower_cert),
        "certified_upper": _fmt(upper_cert),
        "claimed_lower": None if paving.lower is None else _fmt(paving.lower),
        "claimed_upper": _fmt(paving.upper),
        "compatible_set_empty": outer_lo is None,
    }
    if paving.lower is not None:
        if lower_cert is None:
            return Report(Verdict.INVALID, ("claim.lower needs at least one inside leaf",), details)
        if paving.lower > lower_cert:
            return Report(
                Verdict.INVALID,
                (f"claim.lower {_fmt(paving.lower)} exceeds the certified {_fmt(lower_cert)}",),
                details,
            )
    if paving.upper < upper_cert:
        return Report(
            Verdict.INVALID,
            (f"claim.upper {_fmt(paving.upper)} is below the certified {_fmt(upper_cert)}",),
            details,
        )
    if undecided:
        details["undecided_leaves"] = undecided[:20]
        return Report(
            Verdict.INCONCLUSIVE,
            (f"{len(undecided)} labelled leaf/leaves could not be verified",),
            details,
        )
    if outer_lo is None:
        msg = "every leaf is outside: C_y is empty"
    else:
        lo_txt = "-" if lower_cert is None else _fmt(lower_cert)
        msg = f"certified {lo_txt} <= D_Q(y) <= {_fmt(upper_cert)} for theta_{k}"
    return Report(Verdict.VALID, (msg,), details)


def check_certificate(cert: Certificate | dict[str, Any], depth: int = DEFAULT_DEPTH) -> Report:
    """Check a parsed Certificate or a raw decoded-JSON dict."""
    if not isinstance(cert, Certificate):
        try:
            cert = parse_certificate(cert)
        except CertificateError as e:
            return _invalid(f"malformed certificate: {e}")
    if cert.kind == "witness":
        w = cert.witnesses[0]
        return check_witness(cert.problem, w.theta, w.p, depth)
    if cert.kind == "pair":
        a, b = cert.witnesses
        assert cert.gap is not None
        return check_pair(cert.problem, (a.theta, a.p), (b.theta, b.p), cert.gap, depth)
    if cert.kind == "paving":
        assert cert.paving is not None
        return check_paving(cert.problem, cert.paving, depth)
    assert cert.box is not None
    bx = cert.box
    return check_box(
        cert.problem, bx.center, bx.half_width, bx.p, bx.status, depth, bx.sensitivities
    )
