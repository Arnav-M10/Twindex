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

from .certificate import Certificate, CertificateError, parse_certificate
from .model import BERNSTEIN_Q, NUM_PARAMS, Problem, barrier, residual
from .poly import Poly, sup_abs_bound
from .rational import format_rational, parse_rational

__all__ = [
    "Verdict",
    "Report",
    "DEFAULT_DEPTH",
    "check_witness",
    "check_pair",
    "check_box",
    "check_certificate",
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


def _boundary_ok(p: Poly) -> str | None:
    if p(0) != 0:
        return f"p(0) = {_fmt(p(0))} must be exactly 0"
    if p(1) != 0:
        return f"p(1) = {_fmt(p(1))} must be exactly 0"
    return None


def _sensor_analysis(
    problem: Problem, p: Poly, rho: Fraction
) -> tuple[bool, list[int], list[dict]]:
    """Return (all_inside, proved_outside_indices, per-sensor details)."""
    eps = problem.epsilon
    all_inside = True
    outside: list[int] = []
    rows = []
    for i, (x, y) in enumerate(zip(problem.sensors, problem.data, strict=True)):
        dev = abs(p(x) - y)
        s = rho * barrier(x)
        if dev + s > eps:
            all_inside = False
        if dev - s > eps:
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
    t = tuple(parse_rational(v) for v in theta)
    if len(t) != NUM_PARAMS:
        return _invalid(f"theta must have {NUM_PARAMS} entries")
    if not problem.contains(t):
        return _invalid("theta lies outside the prior box", theta=[_fmt(v) for v in t])
    bc = _boundary_ok(p)
    if bc:
        return _invalid(bc)
    rho = sup_abs_bound(residual(p, t), depth)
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
    gap_claim = parse_rational(claimed_gap)
    if gap_claim < 0:
        return _invalid("claimed gap must be nonnegative")
    r1 = check_witness(problem, *w1, depth=depth)
    r2 = check_witness(problem, *w2, depth=depth)
    k = problem.target
    t1 = tuple(parse_rational(v) for v in w1[0])
    t2 = tuple(parse_rational(v) for v in w2[0])
    details: dict[str, Any] = {"witnesses": [r1.to_dict(), r2.to_dict()]}
    if len(t1) == NUM_PARAMS and len(t2) == NUM_PARAMS:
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
    reasons = tuple(f"witness {i + 1}: {msg}" for i, r in enumerate((r1, r2)) for msg in r.reasons)
    verdicts = {r1.verdict, r2.verdict}
    if Verdict.INVALID in verdicts:
        return Report(Verdict.INVALID, reasons, details)
    if Verdict.INCONCLUSIVE in verdicts:
        return Report(Verdict.INCONCLUSIVE, reasons, details)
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


def box_residual_bound(
    center: Sequence[Fraction], half_width: Sequence[Fraction], p: Poly, depth: int = DEFAULT_DEPTH
) -> Fraction:
    """Upper bound of sup_{x in [0,1], theta in center +- half_width} |r(x; theta)| (T3)."""
    rho = sup_abs_bound(residual(p, center), depth)
    p3 = p**3
    for h, bj in zip(half_width, BERNSTEIN_Q, strict=True):
        if h:
            rho += h * sup_abs_bound(bj * p3, depth)
    return rho


def check_box(
    problem: Problem,
    center: Sequence[Fraction | int | str],
    half_width: Sequence[Fraction | int | str],
    p: Poly,
    status: str,
    depth: int = DEFAULT_DEPTH,
) -> Report:
    """Claim: B = center +- half_width lies inside C_y ('inside') or misses it ('outside')."""
    c = tuple(parse_rational(v) for v in center)
    h = tuple(parse_rational(v) for v in half_width)
    if len(c) != NUM_PARAMS or len(h) != NUM_PARAMS:
        return _invalid(f"center and half_width must have {NUM_PARAMS} entries")
    if any(v < 0 for v in h):
        return _invalid("half_width entries must be nonnegative")
    if status not in ("inside", "outside"):
        return _invalid("status must be 'inside' or 'outside'")
    for j, ((lo, hi), cj, hj) in enumerate(zip(problem.box, c, h, strict=True)):
        if cj - hj < lo or cj + hj > hi:
            return _invalid(f"box exceeds the prior box in coordinate {j}")
    bc = _boundary_ok(p)
    if bc:
        return _invalid(bc)
    rho = box_residual_bound(c, h, p, depth)
    all_inside, outside, rows = _sensor_analysis(problem, p, rho)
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


def check_certificate(cert: Certificate | dict, depth: int = DEFAULT_DEPTH) -> Report:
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
    assert cert.box is not None
    bx = cert.box
    return check_box(cert.problem, bx.center, bx.half_width, bx.p, bx.status, depth)
