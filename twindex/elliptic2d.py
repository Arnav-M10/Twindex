"""Certified checks for the 2-D problem on the unit square (trusted core).

    -Laplace(u) + q(x, y; theta) f(u) = g   in (0, 1)^2,     u = 0 on the boundary,
    q(x, y; theta) = sum_{j,k} theta_jk B_j(x) B_k(y)   (tensor Bernstein, theta >= 0),
    f(u) = sum_m a_m u^m   (odd m, a_m >= 0),   g a polynomial in (x, y).

Barrier bound (THEORY Theorem 9): if p vanishes on the boundary and
|-Laplace(p) + q f(p) - g| <= rho on the square, then for every barrier w with
-Laplace(w) >= 1 and w >= 0 on the boundary, |u - p| <= rho w. We use the minimum
of three such barriers, x(1-x)/2, y(1-y)/2 and (x(1-x) + y(1-y))/4, pointwise.

Corner compatibility: any polynomial vanishing on the boundary has Laplace(p) = 0 at
the four corners, so the residual there equals -g(corner). Sources with g != 0 at a
corner therefore force rho >= |g(corner)| (the true solution is not smooth there),
which makes certificates inconclusive. Use sources that vanish at the corners; the
default g = 16 x(1-x) y(1-y) vanishes on the whole boundary.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field
from fractions import Fraction
from math import comb
from typing import Any

from .checker import Report, Verdict
from .model import ProblemError, _nonlinearity
from .poly import Poly
from .poly2 import Poly2, sup_abs_bound2
from .rational import format_rational, parse_rational

__all__ = ["Model2", "Problem2", "barrier2", "check_witness2", "check_pair2"]

_X = Poly.x()
_ONE_MINUS_X = Poly([1, -1])


def _basis(d: int) -> tuple[Poly, ...]:
    return tuple((_X**j * _ONE_MINUS_X ** (d - j)).scale(comb(d, j)) for j in range(d + 1))


@dataclass(frozen=True)
class Model2:
    """Coefficient degrees (dx, dy), source g and nonlinearity; zero Dirichlet data."""

    degree_x: int = 1
    degree_y: int = 1
    # Default source vanishes on the boundary: corner compatibility (see module docstring)
    source: Poly2 = field(default_factory=lambda: (
        (Poly2.x() - Poly2.x() ** 2) * (Poly2.y() - Poly2.y() ** 2)).scale(16))
    nonlinearity: tuple[tuple[int, Fraction], ...] = ((3, Fraction(1)),)

    def __post_init__(self) -> None:
        for name in ("degree_x", "degree_y"):
            v = getattr(self, name)
            if isinstance(v, bool) or not isinstance(v, int) or not 0 <= v <= 10:
                raise ProblemError(f"{name} must be an int in 0..10")
        if not isinstance(self.source, Poly2):
            raise ProblemError("source must be a Poly2")
        object.__setattr__(self, "nonlinearity", _nonlinearity(self.nonlinearity))

    @property
    def num_params(self) -> int:
        return (self.degree_x + 1) * (self.degree_y + 1)

    def q(self, theta: Sequence[Fraction]) -> Poly2:
        """q = sum theta_{j*(dy+1)+k} B_j(x) B_k(y)  (row-major over j, k)."""
        t = [parse_rational(v) for v in theta]
        if len(t) != self.num_params:
            raise ProblemError(f"theta must have {self.num_params} entries")
        bx, by = _basis(self.degree_x), _basis(self.degree_y)
        out = Poly2()
        idx = 0
        for j in range(self.degree_x + 1):
            for k in range(self.degree_y + 1):
                if t[idx]:
                    out = out + (Poly2.from_x(bx[j]) * Poly2.from_y(by[k])).scale(t[idx])
                idx += 1
        return out

    def f_of(self, p: Poly2) -> Poly2:
        out = Poly2()
        for m, a in self.nonlinearity:
            out = out + (p**m).scale(a)
        return out

    def residual(self, p: Poly2, theta: Sequence[Fraction]) -> Poly2:
        return -p.laplacian() + self.q(theta) * self.f_of(p) - self.source


@dataclass(frozen=True)
class Problem2:
    sensors: tuple[tuple[Fraction, Fraction], ...]
    data: tuple[Fraction, ...]
    epsilon: Fraction
    box: tuple[tuple[Fraction, Fraction], ...]
    target: int = 0
    model: Model2 = field(default_factory=Model2)

    def __post_init__(self) -> None:
        if not isinstance(self.model, Model2):
            raise ProblemError("model must be a Model2")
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
        if not sensors or len(data) != len(sensors):
            raise ProblemError("need one datum per sensor and at least one sensor")
        if len(set(sensors)) != len(sensors):
            raise ProblemError("sensors must be distinct")
        if any(not (0 < a < 1 and 0 < b < 1) for a, b in sensors):
            raise ProblemError("sensors must lie in the open square")
        if not eps > 0:
            raise ProblemError("epsilon must be positive")
        if len(box) != self.model.num_params:
            raise ProblemError(f"box must have {self.model.num_params} intervals")
        if any(lo < 0 or lo > hi for lo, hi in box):
            raise ProblemError("box intervals must satisfy 0 <= lo <= hi")
        if isinstance(self.target, bool) or not isinstance(self.target, int) or not (
            0 <= self.target < self.model.num_params
        ):
            raise ProblemError("invalid target index")


def barrier2(x: Fraction, y: Fraction) -> Fraction:
    """min of three barriers with -Laplace(w) = 1, w >= 0 on the boundary."""
    ax, ay = x * (1 - x), y * (1 - y)
    return min(ax / 2, ay / 2, (ax + ay) / 4)


def _vanishes_on_boundary(p: Poly2) -> bool:
    c = p.coeffs
    if not c:
        return True
    rows, cols = len(c), len(c[0])
    at_x0 = all(v == 0 for v in c[0])                                   # p(0, y) = 0
    at_x1 = all(sum(c[i][j] for i in range(rows)) == 0 for j in range(cols))  # p(1, y) = 0
    at_y0 = all(c[i][0] == 0 for i in range(rows))                      # p(x, 0) = 0
    at_y1 = all(sum(row) == 0 for row in c)                             # p(x, 1) = 0
    return at_x0 and at_x1 and at_y0 and at_y1


def _fmt(q: Fraction) -> str:
    return format_rational(q)


def check_witness2(problem: Problem2, theta: Sequence[Fraction | int | str], p: Poly2,
                   depth: int = 3) -> Report:
    """Claim: theta is in C_y for the 2-D problem."""
    if not isinstance(problem, Problem2) or not isinstance(p, Poly2):
        return Report(Verdict.INVALID, ("problem must be a Problem2 and p a Poly2",))
    try:
        t = tuple(parse_rational(v) for v in theta)
    except (TypeError, ValueError) as e:
        return Report(Verdict.INVALID, (f"theta: {e}",))
    if len(t) != problem.model.num_params:
        return Report(Verdict.INVALID, ("theta has the wrong length",))
    if any(not (lo <= v <= hi) for v, (lo, hi) in zip(t, problem.box, strict=True)):
        return Report(Verdict.INVALID, ("theta lies outside the prior box",))
    if not _vanishes_on_boundary(p):
        return Report(Verdict.INVALID, ("p must vanish exactly on the boundary of the square",))
    rho = sup_abs_bound2(problem.model.residual(p, t), depth)
    all_inside, outside, rows = True, [], []
    for i, ((x, y), d) in enumerate(zip(problem.sensors, problem.data, strict=True)):
        dev = abs(p(x, y) - d)
        s = rho * barrier2(x, y)
        if dev + s > problem.epsilon:
            all_inside = False
        if dev - s > problem.epsilon:
            outside.append(i)
        rows.append({"x": _fmt(x), "y": _fmt(y), "deviation": _fmt(dev), "error_bound": _fmt(s)})
    details: dict[str, Any] = {"rho": _fmt(rho), "sensors": rows}
    if outside:
        return Report(Verdict.INVALID, ("proved incompatible at some sensor",), details)
    if all_inside:
        return Report(Verdict.VALID, ("theta is data-compatible",), details)
    return Report(Verdict.INCONCLUSIVE, ("residual bound too large to decide",), details)


def check_pair2(problem: Problem2, w1: tuple[Sequence[Fraction], Poly2],
                w2: tuple[Sequence[Fraction], Poly2], claimed_gap: Fraction | int | str,
                depth: int = 3) -> Report:
    """Claim: both thetas are in C_y and |theta_k - theta'_k| >= claimed_gap."""
    try:
        gap = parse_rational(claimed_gap)
        t1 = tuple(parse_rational(v) for v in w1[0])
        t2 = tuple(parse_rational(v) for v in w2[0])
    except (TypeError, ValueError) as e:
        return Report(Verdict.INVALID, (f"pair: {e}",))
    k = problem.target
    if gap < 0 or len(t1) <= k or len(t2) <= k or abs(t1[k] - t2[k]) < gap:
        return Report(Verdict.INVALID, ("claimed gap exceeds the exact gap or is negative",))
    r1, r2 = check_witness2(problem, *w1, depth=depth), check_witness2(problem, *w2, depth=depth)
    verdicts = {r1.verdict, r2.verdict}
    details = {"witnesses": [r1.to_dict(), r2.to_dict()], "actual_gap": _fmt(abs(t1[k] - t2[k]))}
    for worst in (Verdict.INVALID, Verdict.INCONCLUSIVE):
        if worst in verdicts:
            return Report(worst, tuple(m for r in (r1, r2) if r.verdict is worst
                                       for m in r.reasons), details)
    return Report(Verdict.VALID, (f"twins certified; D_Q(y) >= {_fmt(abs(t1[k] - t2[k]))}",),
                  details)
