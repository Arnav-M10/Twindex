"""The boundary value problem and its exact building blocks (trusted core).

    -u''(x) + q(x; theta) u(x)^3 = 1 on (0, 1),   u(0) = u(1) = 0,
    q(x; theta) = sum_j theta_j B_j(x),   B_j(x) = C(3, j) x^j (1 - x)^(3 - j).
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from fractions import Fraction
from math import comb

from .poly import Poly
from .rational import parse_rational

__all__ = [
    "NUM_PARAMS",
    "BERNSTEIN_Q",
    "q_poly",
    "residual",
    "barrier",
    "Problem",
    "ProblemError",
]

NUM_PARAMS = 4

_X = Poly.x()
_ONE_MINUS_X = Poly([1, -1])

#: Cubic Bernstein basis B_0..B_3 on [0, 1]; nonnegative there and summing to 1.
BERNSTEIN_Q: tuple[Poly, ...] = tuple(
    (_X**j * _ONE_MINUS_X ** (3 - j)).scale(comb(3, j)) for j in range(NUM_PARAMS)
)


class ProblemError(ValueError):
    """A problem instance or parameter vector violates a hypothesis."""


def _theta(theta: Sequence[Fraction | int | str]) -> tuple[Fraction, ...]:
    t = tuple(parse_rational(v) for v in theta)
    if len(t) != NUM_PARAMS:
        raise ProblemError(f"theta must have {NUM_PARAMS} entries, got {len(t)}")
    return t


def q_poly(theta: Sequence[Fraction | int | str]) -> Poly:
    """q(x; theta) = sum_j theta_j B_j(x)."""
    t = _theta(theta)
    q = Poly()
    for tj, bj in zip(t, BERNSTEIN_Q, strict=True):
        q = q + bj.scale(tj)
    return q


def residual(p: Poly, theta: Sequence[Fraction | int | str]) -> Poly:
    """r = -p'' + q(.; theta) p^3 - 1, exactly."""
    return -p.deriv(2) + q_poly(theta) * p**3 - Poly.const(1)


def barrier(x: Fraction | int | str) -> Fraction:
    """x (1 - x) / 2: the barrier factor in |u - p| <= rho * x (1 - x) / 2."""
    xv = parse_rational(x)
    return xv * (1 - xv) / 2


@dataclass(frozen=True)
class Problem:
    """A problem instance. All values are exact rationals.

    Invariants (checked in ``__post_init__``):
    sensors lie in the open interval (0, 1) and are distinct; one datum per sensor;
    epsilon > 0; the box has NUM_PARAMS intervals with 0 <= lo <= hi; 0 <= target < NUM_PARAMS.
    """

    sensors: tuple[Fraction, ...]
    data: tuple[Fraction, ...]
    epsilon: Fraction
    box: tuple[tuple[Fraction, Fraction], ...]
    target: int = 0

    def __post_init__(self) -> None:
        # Normalise every numeric field to an exact Fraction. parse_rational rejects
        # float, bool and anything non-rational, so no float can reach the checker
        # even when a Problem is constructed directly from Python.
        try:
            sensors = tuple(parse_rational(v) for v in self.sensors)
            data = tuple(parse_rational(v) for v in self.data)
            epsilon = parse_rational(self.epsilon)
            box = []
            for interval in self.box:
                lo, hi = interval
                box.append((parse_rational(lo), parse_rational(hi)))
        except (TypeError, ValueError) as e:
            raise ProblemError(f"invalid problem field: {e}") from None
        object.__setattr__(self, "sensors", sensors)
        object.__setattr__(self, "data", data)
        object.__setattr__(self, "epsilon", epsilon)
        object.__setattr__(self, "box", tuple(box))
        if not self.sensors:
            raise ProblemError("at least one sensor is required")
        if len(self.data) != len(self.sensors):
            raise ProblemError("data and sensors must have the same length")
        if len(set(self.sensors)) != len(self.sensors):
            raise ProblemError("sensors must be distinct")
        for x in self.sensors:
            if not (0 < x < 1):
                raise ProblemError(f"sensor {x} is not in the open interval (0, 1)")
        if not self.epsilon > 0:
            raise ProblemError("epsilon must be positive")
        if len(self.box) != NUM_PARAMS:
            raise ProblemError(f"box must have {NUM_PARAMS} intervals")
        for lo, hi in self.box:
            if lo < 0:
                raise ProblemError("box lower bounds must be >= 0 (q >= 0 is required)")
            if lo > hi:
                raise ProblemError("box intervals must satisfy lo <= hi")
        if isinstance(self.target, bool) or not isinstance(self.target, int):
            raise ProblemError("target must be an int")
        if not (0 <= self.target < NUM_PARAMS):
            raise ProblemError(f"target must be in 0..{NUM_PARAMS - 1}")

    @staticmethod
    def build(
        sensors: Sequence[Fraction | int | str],
        data: Sequence[Fraction | int | str],
        epsilon: Fraction | int | str,
        box: Sequence[Sequence[Fraction | int | str]],
        target: int = 0,
    ) -> Problem:
        """Construct from loosely typed values, parsing every number exactly."""
        parsed_box = []
        for interval in box:
            if len(interval) != 2:
                raise ProblemError("each box interval must be [lo, hi]")
            parsed_box.append((parse_rational(interval[0]), parse_rational(interval[1])))
        return Problem(
            sensors=tuple(parse_rational(s) for s in sensors),
            data=tuple(parse_rational(d) for d in data),
            epsilon=parse_rational(epsilon),
            box=tuple(parsed_box),
            target=target,
        )

    def contains(self, theta: Sequence[Fraction]) -> bool:
        t = _theta(theta)
        return all(lo <= v <= hi for v, (lo, hi) in zip(t, self.box, strict=True))
