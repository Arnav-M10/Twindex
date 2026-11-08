"""Certified checks for the 1-D time-dependent problem (trusted core).

    u_t - u_xx + q(x; theta) f(u) = g(x, t)   on (0, 1) x (0, 1],
    u(0, t) = u(1, t) = 0,     u(x, 0) = u0(x),
    q(x; theta) = sum_j theta_j B_j(x)  (theta >= 0),   f(u) = sum_m a_m u^m (odd m, a_m >= 0).

Time is scaled to [0, 1]. Barrier bound (THEORY Theorem 10): if a polynomial
p(x, t) satisfies the boundary and initial data EXACTLY and
|p_t - p_xx + q f(p) - g| <= rho on [0,1]^2, then |u - p| <= rho * min(t, x(1-x)/2).

Corner compatibility: p(0, t) = 0 forces p_t(0, 0) = 0, so the residual at (0, 0)
is -u0''(0) + q f(0) - g(0, 0) = -(u0''(0) + g(0, 0)); likewise at (1, 0). Data
with u0''(c) + g(c, 0) != 0 at c = 0 or 1 force rho >= that value.
Higher-order conditions (for g = 0, the fourth derivative of u0 must vanish at the
ends, since u_xxt = 0 there) control how fast polynomial candidates converge; the
default initial data satisfy both orders.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field
from fractions import Fraction
from typing import Any

from .checker import Report, Verdict
from .model import ProblemError, _nonlinearity, bernstein_basis
from .poly import Poly
from .poly2 import Poly2, sup_abs_bound2
from .rational import format_rational, parse_rational

__all__ = ["HeatModel", "HeatProblem", "barrier_heat", "check_witness_heat",
           "check_pair_heat"]


@dataclass(frozen=True)
class HeatModel:
    """Coefficient degree d (d + 1 parameters), source g(x, t), initial data u0(x)."""

    degree: int = 3
    source: Poly2 = field(default_factory=lambda: Poly2())
    # x - 5/3 x^3 + x^5 - 1/3 x^6: zero at both ends, second and fourth derivatives
    # zero there, so two corner compatibility orders hold for g = 0 (see docstring).
    initial: Poly = field(default_factory=lambda: Poly(["0", "1", "0", "-5/3", "0", "1", "-1/3"]))
    nonlinearity: tuple[tuple[int, Fraction], ...] = ((3, Fraction(1)),)

    def __post_init__(self) -> None:
        if isinstance(self.degree, bool) or not isinstance(self.degree, int) or not (
            0 <= self.degree <= 20
        ):
            raise ProblemError("degree must be an int in 0..20")
        if not isinstance(self.source, Poly2) or not isinstance(self.initial, Poly):
            raise ProblemError("source must be a Poly2 and initial a Poly")
        if self.initial(0) != 0 or self.initial(1) != 0:
            raise ProblemError("initial data must vanish at x = 0 and x = 1")
        object.__setattr__(self, "nonlinearity", _nonlinearity(self.nonlinearity))

    @property
    def num_params(self) -> int:
        return self.degree + 1

    def q(self, theta: Sequence[Fraction]) -> Poly2:
        t = [parse_rational(v) for v in theta]
        if len(t) != self.num_params:
            raise ProblemError(f"theta must have {self.num_params} entries")
        out = Poly()
        for tj, bj in zip(t, bernstein_basis(self.degree), strict=True):
            out = out + bj.scale(tj)
        return Poly2.from_x(out)

    def residual(self, p: Poly2, theta: Sequence[Fraction]) -> Poly2:
        fp = Poly2()
        for m, a in self.nonlinearity:
            fp = fp + (p**m).scale(a)
        return p.dy() - p.dx().dx() + self.q(theta) * fp - self.source


@dataclass(frozen=True)
class HeatProblem:
    """Space-time sensors (x_i, t_i) with x in (0,1), t in (0,1]."""

    sensors: tuple[tuple[Fraction, Fraction], ...]
    data: tuple[Fraction, ...]
    epsilon: Fraction
    box: tuple[tuple[Fraction, Fraction], ...]
    target: int = 0
    model: HeatModel = field(default_factory=HeatModel)

    def __post_init__(self) -> None:
        if not isinstance(self.model, HeatModel):
            raise ProblemError("model must be a HeatModel")
        try:
            sensors = tuple((parse_rational(a), parse_rational(b)) for a, b in self.sensors)
            data = tuple(parse_rational(v) for v in self.data)
            eps = parse_rational(self.epsilon)
            box = tuple((parse_rational(a), parse_rational(b)) for a, b in self.box)
        except (TypeError, ValueError) as e:
            raise ProblemError(f"invalid problem field: {e}") from None
        object.__setattr__(self, "sensors", sensors)
        object.__setattr__(self, "data", data)
        object.__setattr__(self, "epsilon", eps)
        object.__setattr__(self, "box", box)
        if not sensors or len(data) != len(sensors) or len(set(sensors)) != len(sensors):
            raise ProblemError("need distinct sensors and one datum per sensor")
        if any(not (0 < x < 1 and 0 < t <= 1) for x, t in sensors):
            raise ProblemError("sensors need 0 < x < 1 and 0 < t <= 1")
        if not eps > 0:
            raise ProblemError("epsilon must be positive")
        if len(box) != self.model.num_params or any(lo < 0 or lo > hi for lo, hi in box):
            raise ProblemError("box needs one interval per parameter with 0 <= lo <= hi")
        if isinstance(self.target, bool) or not isinstance(self.target, int) or not (
            0 <= self.target < self.model.num_params
        ):
            raise ProblemError("invalid target index")


def barrier_heat(x: Fraction, t: Fraction) -> Fraction:
    """min(t, x(1-x)/2): each satisfies w_t - w_xx = 1 with w >= 0 on the parabolic boundary."""
    return min(t, x * (1 - x) / 2)


def _data_ok(p: Poly2, initial: Poly) -> str | None:
    c = p.coeffs
    if not c:
        return None if not initial.coeffs else "p(x, 0) must equal the initial data"
    cols = len(c[0])
    if any(v != 0 for v in c[0]):                                          # p(0, t) = 0
        return "p(0, t) must vanish identically"
    if any(sum(c[i][j] for i in range(len(c))) != 0 for j in range(cols)):  # p(1, t) = 0
        return "p(1, t) must vanish identically"
    if Poly([row[0] for row in c]) != initial:                              # p(x, 0) = u0
        return "p(x, 0) must equal the initial data exactly"
    return None


def _fmt(q: Fraction) -> str:
    return format_rational(q)


def check_witness_heat(problem: HeatProblem, theta: Sequence[Fraction | int | str], p: Poly2,
                       depth: int = 3) -> Report:
    """Claim: theta is in C_y for the time-dependent problem."""
    if not isinstance(problem, HeatProblem) or not isinstance(p, Poly2):
        return Report(Verdict.INVALID, ("problem must be a HeatProblem and p a Poly2",))
    try:
        t = tuple(parse_rational(v) for v in theta)
    except (TypeError, ValueError) as e:
        return Report(Verdict.INVALID, (f"theta: {e}",))
    if len(t) != problem.model.num_params or any(
        not (lo <= v <= hi) for v, (lo, hi) in zip(t, problem.box, strict=True)
    ):
        return Report(Verdict.INVALID, ("theta has the wrong length or lies outside the box",))
    bad = _data_ok(p, problem.model.initial)
    if bad:
        return Report(Verdict.INVALID, (bad,))
    rho = sup_abs_bound2(problem.model.residual(p, t), depth)
    all_inside, outside, rows = True, [], []
    for i, ((x, tt), d) in enumerate(zip(problem.sensors, problem.data, strict=True)):
        dev = abs(p(x, tt) - d)
        s = rho * barrier_heat(x, tt)
        if dev + s > problem.epsilon:
            all_inside = False
        if dev - s > problem.epsilon:
            outside.append(i)
        rows.append({"x": _fmt(x), "t": _fmt(tt), "deviation": _fmt(dev), "error_bound": _fmt(s)})
    details: dict[str, Any] = {"rho": _fmt(rho), "sensors": rows}
    if outside:
        return Report(Verdict.INVALID, ("proved incompatible at some sensor",), details)
    if all_inside:
        return Report(Verdict.VALID, ("theta is data-compatible",), details)
    return Report(Verdict.INCONCLUSIVE, ("residual bound too large to decide",), details)


def check_pair_heat(problem: HeatProblem, w1: tuple[Sequence[Fraction], Poly2],
                    w2: tuple[Sequence[Fraction], Poly2], claimed_gap: Fraction | int | str,
                    depth: int = 3) -> Report:
    try:
        gap = parse_rational(claimed_gap)
        t1 = tuple(parse_rational(v) for v in w1[0])
        t2 = tuple(parse_rational(v) for v in w2[0])
    except (TypeError, ValueError) as e:
        return Report(Verdict.INVALID, (f"pair: {e}",))
    k = problem.target
    if gap < 0 or len(t1) <= k or len(t2) <= k or abs(t1[k] - t2[k]) < gap:
        return Report(Verdict.INVALID, ("claimed gap exceeds the exact gap or is negative",))
    r1 = check_witness_heat(problem, *w1, depth=depth)
    r2 = check_witness_heat(problem, *w2, depth=depth)
    details = {"witnesses": [r1.to_dict(), r2.to_dict()], "actual_gap": _fmt(abs(t1[k] - t2[k]))}
    for worst in (Verdict.INVALID, Verdict.INCONCLUSIVE):
        if worst in (r1.verdict, r2.verdict):
            return Report(worst, tuple(m for r in (r1, r2) if r.verdict is worst
                                       for m in r.reasons), details)
    return Report(Verdict.VALID, (f"twins certified; D_Q(y) >= {_fmt(abs(t1[k] - t2[k]))}",),
                  details)
