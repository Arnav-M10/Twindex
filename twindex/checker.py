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

from collections.abc import Callable, Iterable, Sequence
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
from .linalg import interval_image
from .model import V1_MODEL, Model, Problem, barrier
from .poly import Poly, nonneg_status, sup_abs_bound
from .rational import format_rational, parse_rational

__all__ = [
    "Verdict",
    "Report",
    "REASON_CODES",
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


# Reporting metadata only: these codes never participate in a proof decision.
REASON_CODES = frozenset({
    "VALID_PROVED", "INVALID_MALFORMED", "INVALID_FALSE_CLAIM",
    "INCONCLUSIVE_INSUFFICIENT_BOUND", "INCONCLUSIVE_RESOURCE_LIMIT",
    "INCONCLUSIVE_UNDECIDABLE_INITIAL", "UNSUPPORTED_MODEL",
})


@dataclass(frozen=True)
class Report:
    verdict: Verdict
    reasons: tuple[str, ...] = ()
    details: dict[str, Any] = field(default_factory=dict)
    code: str = ""

    def __post_init__(self) -> None:
        if self.code:
            return
        default = {
            Verdict.VALID: "VALID_PROVED",
            Verdict.INVALID: "INVALID_MALFORMED",
            Verdict.INCONCLUSIVE: "INCONCLUSIVE_INSUFFICIENT_BOUND",
        }[self.verdict]
        # Composite reports preserve the first failing child's category, without
        # trying to infer machine codes from human-readable reason strings.
        children = self.details.get("witnesses", self.details.get("leaf_reports", []))
        code = next((r["code"] for r in children
                     if r.get("verdict") == self.verdict.value and r.get("code")), default)
        object.__setattr__(self, "code", code)

    def to_dict(self) -> dict[str, Any]:
        return {
            "verdict": self.verdict.value,
            "code": self.code,
            "reasons": list(self.reasons),
            "details": self.details,
        }


def _invalid(*reasons: str, code: str = "INVALID_MALFORMED", **details: Any) -> Report:
    return Report(Verdict.INVALID, tuple(reasons), dict(details), code=code)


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
            code="INVALID_FALSE_CLAIM",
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
                code="INVALID_FALSE_CLAIM",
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


def monotone_hypotheses(problem: Problem, depth: int = 12) -> tuple[Verdict, str]:
    """Check the hypotheses of THEORY Theorem 6: alpha, beta >= 0 and g >= 0 on [0, 1].

    VALID: proved. INVALID: disproved. INCONCLUSIVE: g >= 0 not decided at ``depth``.
    """
    alpha, beta = problem.model.boundary
    if alpha < 0 or beta < 0:
        return Verdict.INVALID, "monotone boxes need boundary values >= 0"
    status = nonneg_status(problem.model.source, depth)
    if status is False:
        return Verdict.INVALID, "monotone boxes need a source g >= 0; g is negative somewhere"
    if status is None:
        return Verdict.INCONCLUSIVE, "could not certify g >= 0 for monotone boxes"
    return Verdict.VALID, "monotone hypotheses hold"


def _monotone_decision(
    problem: Problem,
    lo: Sequence[Fraction],
    hi: Sequence[Fraction],
    p_lo: Poly,
    p_hi: Poly,
    depth: int,
) -> tuple[bool, list[int], list[dict[str, Any]], Fraction, Fraction]:
    """Theorem 6: for theta in [lo, hi], u_hi <= u_theta <= u_lo, so each sensor value
    lies in [p_hi(x) - rho_hi b(x), p_lo(x) + rho_lo b(x)]."""
    rho_lo = sup_abs_bound(problem.model.residual(p_lo, lo), depth)
    rho_hi = sup_abs_bound(problem.model.residual(p_hi, hi), depth)
    eps = problem.epsilon
    all_inside = True
    outside: list[int] = []
    rows = []
    for i, (x, y) in enumerate(zip(problem.sensors, problem.data, strict=True)):
        low = p_hi(x) - rho_hi * barrier(x)
        high = p_lo(x) + rho_lo * barrier(x)
        if low < y - eps or high > y + eps:
            all_inside = False
        if low > y + eps or high < y - eps:
            outside.append(i)
        rows.append({"x": _fmt(x), "range": [_fmt(low), _fmt(high)], "data": _fmt(y)})
    return all_inside, outside, rows, rho_lo, rho_hi


def check_box(
    problem: Problem,
    center: Sequence[Fraction | int | str],
    half_width: Sequence[Fraction | int | str],
    p: Poly | None,
    status: str,
    depth: int = DEFAULT_DEPTH,
    sensitivities: Sequence[Poly] = (),
    corners: tuple[Poly, Poly] | None = None,
) -> Report:
    """Claim: B = center +- half_width lies inside C_y ('inside') or misses it ('outside').

    With ``sensitivities`` the candidate is the affine family p + sum_j D_j s_j.
    With ``corners = (p_lo, p_hi)`` (and ``p=None``) the box is decided by the
    monotone two-corner bound of THEORY Theorem 6.
    """
    if corners is not None:
        return _check_monotone_box(problem, center, half_width, p, status, depth,
                                   sensitivities, corners)
    bad = _bad_inputs(problem, p)
    if bad:
        return _invalid(bad)
    assert p is not None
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
            return Report(Verdict.INVALID, (f"proved: {none_msg}",), details,
                          code="INVALID_FALSE_CLAIM")
        return undecided
    if outside:
        return Report(Verdict.VALID, (none_msg,), details)
    if all_inside:
        return Report(Verdict.INVALID, (f"proved: {all_msg}",), details, code="INVALID_FALSE_CLAIM")
    return undecided


def _box_bounds(
    problem: Problem, center: Sequence[object], half_width: Sequence[object]
) -> tuple[tuple[Fraction, ...], tuple[Fraction, ...]] | str:
    try:
        c = tuple(parse_rational(v) for v in center)  # type: ignore[arg-type]
        h = tuple(parse_rational(v) for v in half_width)  # type: ignore[arg-type]
    except (TypeError, ValueError) as e:
        return f"box: {e}"
    n = problem.num_params
    if len(c) != n or len(h) != n:
        return f"center and half_width must have {n} entries"
    if any(v < 0 for v in h):
        return "half_width entries must be nonnegative"
    for j, ((lo, hi), cj, hj) in enumerate(zip(problem.box, c, h, strict=True)):
        if cj - hj < lo or cj + hj > hi:
            return f"box exceeds the prior box in coordinate {j}"
    return c, h


def _verdict_for(status: str, all_inside: bool, outside: list[int],
                 details: dict[str, Any]) -> Report:
    all_msg = "every theta in the box is data-compatible"
    none_msg = "no theta in the box is data-compatible"
    if status == "inside":
        if all_inside:
            return Report(Verdict.VALID, (all_msg,), details)
        if outside:
            return Report(Verdict.INVALID, (f"proved: {none_msg}",), details,
                          code="INVALID_FALSE_CLAIM")
    else:
        if outside:
            return Report(Verdict.VALID, (none_msg,), details)
        if all_inside:
            return Report(Verdict.INVALID, (f"proved: {all_msg}",), details,
                          code="INVALID_FALSE_CLAIM")
    return Report(
        Verdict.INCONCLUSIVE, ("could not decide the box; split it or refine p",), details
    )


def _check_monotone_box(
    problem: Problem,
    center: Sequence[Fraction | int | str],
    half_width: Sequence[Fraction | int | str],
    p: Poly | None,
    status: str,
    depth: int,
    sensitivities: Sequence[Poly],
    corners: tuple[Poly, Poly],
) -> Report:
    if not isinstance(problem, Problem):
        return _invalid("problem must be a twindex.model.Problem")
    if p is not None or tuple(sensitivities):
        return _invalid("a monotone box takes corners only (no p, no sensitivities)")
    if status not in ("inside", "outside"):
        return _invalid("status must be 'inside' or 'outside'")
    try:
        p_lo, p_hi = corners
    except (TypeError, ValueError):
        return _invalid("corners must be a pair (p_lo, p_hi)")
    for name, cand in (("corners[0]", p_lo), ("corners[1]", p_hi)):
        if not isinstance(cand, Poly):
            return _invalid(f"{name} must be a twindex.poly.Poly")
        bc = _boundary_ok(cand, problem.model.boundary)
        if bc:
            return _invalid(f"{name}: {bc}")
    bounds = _box_bounds(problem, center, half_width)
    if isinstance(bounds, str):
        return _invalid(bounds)
    c, h = bounds
    hyp, msg = monotone_hypotheses(problem)
    if hyp is not Verdict.VALID:
        return Report(hyp, (msg,), {})
    lo = tuple(cj - hj for cj, hj in zip(c, h, strict=True))
    hi = tuple(cj + hj for cj, hj in zip(c, h, strict=True))
    all_inside, outside, rows, rho_lo, rho_hi = _monotone_decision(
        problem, lo, hi, p_lo, p_hi, depth
    )
    details = {
        "center": [_fmt(v) for v in c],
        "half_width": [_fmt(v) for v in h],
        "rho_lower_corner": _fmt(rho_lo),
        "rho_upper_corner": _fmt(rho_hi),
        "sensors": rows,
    }
    return _verdict_for(status, all_inside, outside, details)


def check_paving(problem: Problem, paving: Paving, depth: int = DEFAULT_DEPTH) -> Report:
    """Verify a SIVIA paving and its claim lower <= D_Q(y) <= upper (DESIGN.md section 6)."""
    if not isinstance(problem, Problem):
        return _invalid("problem must be a twindex.model.Problem")
    if not isinstance(paving, Paving):
        return _invalid("paving must be a twindex.certificate.Paving")
    if paving.transform is not None:
        return _check_oriented_paving(problem, paving, depth)
    k = problem.target
    caches: dict[int, _CandidateCache] = {}
    monotone_ok: tuple[Verdict, str] | None = None
    corner_rho: dict[tuple[int, tuple[Fraction, ...]], Fraction] = {}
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
        if node.p is None and node.corners is None:
            return _invalid(f"{where}: a candidate-free leaf is only valid in an oriented "
                            "paving whose leaf misses the prior")
        if node.corners is not None:
            if monotone_ok is None:
                monotone_ok = monotone_hypotheses(problem)
            if monotone_ok[0] is not Verdict.VALID:
                if monotone_ok[0] is Verdict.INVALID:
                    return _invalid(f"{where}: {monotone_ok[1]}")
                undecided.append(where)
                continue
            lo_c = tuple(a for a, _ in box)
            hi_c = tuple(b for _, b in box)
            ends: list[tuple[Fraction, Fraction]] = []
            for idx, theta, sign in ((node.corners[0], lo_c, 1), (node.corners[1], hi_c, -1)):
                cand = paving.candidates[idx]
                bc = _boundary_ok(cand, problem.model.boundary)
                if bc:
                    return _invalid(f"{where}: candidates[{idx}]: {bc}")
                key = (idx, theta)
                rho = corner_rho.get(key)
                if rho is None:
                    rho = corner_rho[key] = sup_abs_bound(
                        problem.model.residual(cand, theta), depth
                    )
                ends.append((rho, Fraction(sign)))
            (rho_lo, _), (rho_hi, _) = ends
            p_lo = paving.candidates[node.corners[0]]
            p_hi = paving.candidates[node.corners[1]]
            m_inside, m_outside = True, False
            for x, y in zip(problem.sensors, problem.data, strict=True):
                low = p_hi(x) - rho_hi * barrier(x)
                high = p_lo(x) + rho_lo * barrier(x)
                if low < y - problem.epsilon or high > y + problem.epsilon:
                    m_inside = False
                if low > y + problem.epsilon or high < y - problem.epsilon:
                    m_outside = True
            if node.status == "inside":
                if m_outside:
                    return _invalid(f"{where}: labelled inside but proved disjoint from C_y",
                                    code="INVALID_FALSE_CLAIM")
                if not m_inside:
                    undecided.append(where)
            else:
                if m_inside:
                    return _invalid(f"{where}: labelled outside but proved inside C_y",
                                    code="INVALID_FALSE_CLAIM")
                if not m_outside:
                    undecided.append(where)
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
                return _invalid(f"{where}: labelled inside but proved disjoint from C_y",
                                code="INVALID_FALSE_CLAIM")
            if not all_inside:
                undecided.append(where)
        else:
            if all_inside:
                return _invalid(f"{where}: labelled outside but proved inside C_y",
                                code="INVALID_FALSE_CLAIM")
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
                code="INVALID_FALSE_CLAIM",
            )
    if paving.upper < upper_cert:
        return Report(
            Verdict.INVALID,
            (f"claim.upper {_fmt(paving.upper)} is below the certified {_fmt(upper_cert)}",),
            details,
            code="INVALID_FALSE_CLAIM",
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


def _check_oriented_paving(problem: Problem, paving: Paving, depth: int) -> Report:
    """Oriented paving (THEORY Theorem 8): leaves are phi-boxes, theta = origin + A phi."""
    tr = paving.transform
    assert tr is not None
    n, k = problem.num_params, problem.target
    if len(tr.origin) != n:
        return _invalid(f"transform must have dimension {n}")
    # Coverage: the exact interval hull of A^{-1}(Theta - origin) lies in the root box.
    shifted = tuple((lo - o, hi - o) for (lo, hi), o in zip(problem.box, tr.origin, strict=True))
    hull = interval_image((Fraction(0),) * n, tr.inverse, shifted)
    for i, ((a, b), (lo, hi)) in enumerate(zip(hull, tr.root, strict=True)):
        if a < lo or b > hi:
            return _invalid(f"transform.root does not cover the prior in phi coordinate {i}")
    directions = tuple(
        sum((problem.model.basis[j].scale(tr.matrix[j][col]) for j in range(n)), Poly())
        for col in range(n)
    )
    counts = {"inside": 0, "outside": 0, "unresolved": 0}
    inside_lo = inside_hi = outer_lo = outer_hi = None
    undecided: list[str] = []
    stack: list[tuple[PavingLeaf | PavingSplit, tuple[tuple[Fraction, Fraction], ...], str]] = [
        (paving.root, tr.root, "paving")
    ]
    while stack:
        node, box, where = stack.pop()
        if isinstance(node, PavingSplit):
            if node.axis >= n:
                return _invalid(f"{where}: split axis {node.axis} exceeds the dimension")
            lo, hi = box[node.axis]
            if not (lo < node.at < hi):
                return _invalid(f"{where}: split point not strictly inside the phi box")
            left = tuple((a, node.at) if j == node.axis else (a, b)
                         for j, (a, b) in enumerate(box))
            right = tuple((node.at, b) if j == node.axis else (a, b)
                          for j, (a, b) in enumerate(box))
            stack.append((node.right, right, f"{where}.children[1]"))
            stack.append((node.left, left, f"{where}.children[0]"))
            continue
        counts[node.status] += 1
        theta_hull = interval_image(tr.origin, tr.matrix, box)
        misses = any(th < plo or tl > phi
                     for (tl, th), (plo, phi) in zip(theta_hull, problem.box, strict=True))
        if node.corners is not None:
            return _invalid(f"{where}: monotone corners are not allowed in oriented pavings")
        if misses:
            continue  # contains no prior point: contributes nothing, whatever its label
        tl_k, th_k = theta_hull[k]
        plo_k, phi_k = problem.box[k]
        if node.status in ("inside", "unresolved"):
            a_k, b_k = max(tl_k, plo_k), min(th_k, phi_k)
            outer_lo = a_k if outer_lo is None else min(outer_lo, a_k)
            outer_hi = b_k if outer_hi is None else max(outer_hi, b_k)
        if node.status == "unresolved":
            continue
        if node.p is None:
            return _invalid(f"{where}: candidate-free outside leaf does not miss the prior",
                            code="INVALID_FALSE_CLAIM")
        p0 = paving.candidates[node.p]
        bc = _boundary_ok(p0, problem.model.boundary)
        if bc:
            return _invalid(f"{where}: candidates[{node.p}]: {bc}")
        sens = tuple(paving.candidates[j] for j in (node.s or ())) or (Poly(),) * n
        bad_sens = _check_sensitivities(sens, n)
        if bad_sens:
            return _invalid(f"{where}: {bad_sens}")
        c_phi = tuple((a + b) / 2 for a, b in box)
        h_phi = tuple((b - a) / 2 for a, b in box)
        center = tuple(o + sum((tr.matrix[j][col] * c_phi[col] for col in range(n)), Fraction(0))
                       for j, o in enumerate(tr.origin))
        try:
            rho = affine_residual_bound(problem.model, center, h_phi, p0, sens, depth,
                                        directions=directions)
        except ExpansionTooLarge as e:
            return _invalid(f"{where}: {e}")
        all_inside, outside, _ = _sensor_analysis(problem, p0, rho, sens, h_phi)
        if node.status == "inside":
            if any(tl < plo or th > phi
                   for (tl, th), (plo, phi) in zip(theta_hull, problem.box, strict=True)):
                return _invalid(f"{where}: an inside leaf must lie in the prior")
            if outside:
                return _invalid(f"{where}: labelled inside but proved disjoint from C_y",
                                code="INVALID_FALSE_CLAIM")
            if not all_inside:
                undecided.append(where)
                continue
            inside_lo = tl_k if inside_lo is None else min(inside_lo, tl_k)
            inside_hi = th_k if inside_hi is None else max(inside_hi, th_k)
        else:
            if all_inside:
                return _invalid(f"{where}: labelled outside but proved inside C_y",
                                code="INVALID_FALSE_CLAIM")
            if not outside:
                undecided.append(where)

    lower_cert = None
    if inside_lo is not None and inside_hi is not None:
        lower_cert = inside_hi - inside_lo
    upper_cert = Fraction(0)
    if outer_lo is not None and outer_hi is not None:
        upper_cert = outer_hi - outer_lo
    details: dict[str, Any] = {
        "leaves": counts, "target_index": k, "oriented": True,
        "certified_lower": None if lower_cert is None else _fmt(lower_cert),
        "certified_upper": _fmt(upper_cert),
        "claimed_lower": None if paving.lower is None else _fmt(paving.lower),
        "claimed_upper": _fmt(paving.upper),
        "compatible_set_empty": outer_lo is None,
    }
    if paving.lower is not None and (lower_cert is None or paving.lower > lower_cert):
        return Report(Verdict.INVALID, ("claim.lower exceeds the certified lower bound",), details,
                      code="INVALID_FALSE_CLAIM")
    if paving.upper < upper_cert:
        return Report(Verdict.INVALID, ("claim.upper is below the certified upper bound",), details,
                      code="INVALID_FALSE_CLAIM")
    if undecided:
        details["undecided_leaves"] = undecided[:20]
        return Report(Verdict.INCONCLUSIVE,
                      (f"{len(undecided)} labelled leaf/leaves could not be verified",), details)
    lo_txt = "-" if lower_cert is None else _fmt(lower_cert)
    return Report(Verdict.VALID,
                  (f"certified {lo_txt} <= D_Q(y) <= {_fmt(upper_cert)} for theta_{k} "
                   "(oriented paving)",), details)


def check_certificate(cert: Certificate | dict[str, Any], depth: int = DEFAULT_DEPTH,
                      run: Callable[..., Iterable[Report]] = map) -> Report:
    """Check a parsed Certificate or a raw decoded-JSON dict.

    ``run`` applies the leaf check to the leaves of an ODE paving, like ``map``.
    """
    if isinstance(cert, dict) and cert.get("kind") in ("box_ode", "paving_ode"):
        from .ode_bounds import check_certificate_bounds_ode

        return check_certificate_bounds_ode(cert, depth, run)
    if isinstance(cert, dict) and cert.get("kind") in ("witness_ode", "pair_ode"):
        from .ode import check_certificate_ode  # polynomial ODE systems (THEORY 7.3)

        return check_certificate_ode(cert, depth)
    if isinstance(cert, dict) and cert.get("kind") in ("witness_heat", "pair_heat"):
        from .parabolic import check_certificate_heat

        return check_certificate_heat(cert, min(depth, 4))
    if isinstance(cert, dict) and cert.get("kind") in ("witness2", "pair2"):
        from .elliptic2d import check_certificate2  # 2-D certificates (THEORY 7.1)

        return check_certificate2(cert, min(depth, 4))
    if not isinstance(cert, Certificate):
        try:
            cert = parse_certificate(cert)
        except CertificateError as e:
            unsupported = (isinstance(cert, dict) and isinstance(cert.get("kind"), str)
                           and cert["kind"] not in {"witness", "pair", "box", "paving"})
            return _invalid(f"malformed certificate: {e}",
                            code="UNSUPPORTED_MODEL" if unsupported else "INVALID_MALFORMED")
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
        cert.problem, bx.center, bx.half_width, bx.p, bx.status, depth, bx.sensitivities,
        bx.corners,
    )
