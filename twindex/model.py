"""The boundary value problem and its exact building blocks (trusted core).

    -u''(x) + q(x; theta) f(u(x)) = g(x) on (0, 1),   u(0) = alpha, u(1) = beta,
    q(x; theta) = sum_{j=0..d} theta_j B_j(x),   B_j(x) = C(d, j) x^j (1 - x)^(d - j),
    f(u) = sum_m a_m u^m   with odd m and a_m >= 0,   g a polynomial.

The default ``Model()`` is the original v1 problem: d = 3, f(u) = u^3, g = 1.
Every hypothesis the checker relies on (theta >= 0 so that q >= 0, odd powers
with nonnegative coefficients so that f is nondecreasing) is enforced here.
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from fractions import Fraction
from functools import cached_property
from math import comb

from .poly import Poly
from .rational import parse_rational

__all__ = [
    "MAX_COEFFICIENT_DEGREE",
    "MAX_POWER",
    "MAX_SOURCE_DEGREE",
    "NUM_PARAMS",
    "BERNSTEIN_Q",
    "Model",
    "V1_MODEL",
    "bernstein_basis",
    "q_poly",
    "residual",
    "barrier",
    "Problem",
    "ProblemError",
]

MAX_COEFFICIENT_DEGREE = 20
MAX_POWER = 15
MAX_SOURCE_DEGREE = 50

_X = Poly.x()
_ONE_MINUS_X = Poly([1, -1])


class ProblemError(ValueError):
    """A problem instance or parameter vector violates a hypothesis."""


def bernstein_basis(d: int) -> tuple[Poly, ...]:
    """Bernstein basis B_0..B_d of degree d on [0, 1]: nonnegative there, summing to 1."""
    return tuple((_X**j * _ONE_MINUS_X ** (d - j)).scale(comb(d, j)) for j in range(d + 1))


def _nonlinearity(
    terms: Iterable[tuple[int, Fraction | int | str]],
) -> tuple[tuple[int, Fraction], ...]:
    out: dict[int, Fraction] = {}
    for item in terms:
        try:
            m, a = item
        except (TypeError, ValueError):
            raise ProblemError("nonlinearity terms must be (power, coefficient) pairs") from None
        if isinstance(m, bool) or not isinstance(m, int):
            raise ProblemError("nonlinearity powers must be ints")
        if m < 1 or m % 2 == 0 or m > MAX_POWER:
            raise ProblemError(f"nonlinearity powers must be odd and in 1..{MAX_POWER}, got {m}")
        if m in out:
            raise ProblemError(f"nonlinearity power {m} listed twice")
        try:
            av = parse_rational(a)
        except (TypeError, ValueError) as e:
            raise ProblemError(f"nonlinearity coefficient: {e}") from None
        if av < 0:
            raise ProblemError("nonlinearity coefficients must be >= 0 (f must be nondecreasing)")
        if av != 0:
            out[m] = av
    return tuple(sorted(out.items()))


@dataclass(frozen=True)
class Model:
    """The equation: coefficient degree, source term and nonlinearity.

    ``nonlinearity`` lists ``(m, a_m)`` pairs; zero coefficients are dropped and
    the pairs are stored sorted by power.
    """

    degree: int = 3
    source: Poly = field(default_factory=lambda: Poly([1]))
    nonlinearity: tuple[tuple[int, Fraction], ...] = ((3, Fraction(1)),)
    boundary: tuple[Fraction, Fraction] = (Fraction(0), Fraction(0))  # (u(0), u(1))

    def __post_init__(self) -> None:
        if isinstance(self.degree, bool) or not isinstance(self.degree, int):
            raise ProblemError("coefficient degree must be an int")
        if not 0 <= self.degree <= MAX_COEFFICIENT_DEGREE:
            raise ProblemError(f"coefficient degree must be in 0..{MAX_COEFFICIENT_DEGREE}")
        if not isinstance(self.source, Poly):
            raise ProblemError("source must be a Poly")
        if self.source.degree() > MAX_SOURCE_DEGREE:
            raise ProblemError(f"source degree must be at most {MAX_SOURCE_DEGREE}")
        object.__setattr__(self, "nonlinearity", _nonlinearity(self.nonlinearity))
        try:
            left, right = self.boundary
            bc = (parse_rational(left), parse_rational(right))
        except (TypeError, ValueError) as e:
            raise ProblemError(f"boundary must be two exact rationals: {e}") from None
        object.__setattr__(self, "boundary", bc)

    @property
    def num_params(self) -> int:
        return self.degree + 1

    @cached_property
    def basis(self) -> tuple[Poly, ...]:
        return bernstein_basis(self.degree)

    def theta(self, theta: Sequence[Fraction | int | str]) -> tuple[Fraction, ...]:
        """Parse a parameter vector exactly and check its length."""
        try:
            t = tuple(parse_rational(v) for v in theta)
        except (TypeError, ValueError) as e:
            raise ProblemError(f"theta: {e}") from None
        if len(t) != self.num_params:
            raise ProblemError(f"theta must have {self.num_params} entries, got {len(t)}")
        return t

    def q(self, theta: Sequence[Fraction | int | str]) -> Poly:
        """q(x; theta) = sum_j theta_j B_j(x)."""
        q = Poly()
        for tj, bj in zip(self.theta(theta), self.basis, strict=True):
            q = q + bj.scale(tj)
        return q

    def f_of(self, p: Poly) -> Poly:
        """f(p) = sum_m a_m p^m, exactly."""
        out = Poly()
        for m, a in self.nonlinearity:
            out = out + (p**m).scale(a)
        return out

    def residual(self, p: Poly, theta: Sequence[Fraction | int | str]) -> Poly:
        """r = -p'' + q(.; theta) f(p) - g, exactly."""
        return -p.deriv(2) + self.q(theta) * self.f_of(p) - self.source

    @property
    def is_v1(self) -> bool:
        return self == V1_MODEL


V1_MODEL = Model()

# ---- v1 compatibility: the original cubic model -------------------------------------

NUM_PARAMS = V1_MODEL.num_params  # 4

#: Cubic Bernstein basis B_0..B_3 (the v1 coefficient basis).
BERNSTEIN_Q: tuple[Poly, ...] = V1_MODEL.basis


def q_poly(theta: Sequence[Fraction | int | str]) -> Poly:
    """q(x; theta) for the v1 model (cubic Bernstein coefficient)."""
    return V1_MODEL.q(theta)


def residual(p: Poly, theta: Sequence[Fraction | int | str]) -> Poly:
    """r = -p'' + q p^3 - 1 for the v1 model."""
    return V1_MODEL.residual(p, theta)


def barrier(x: Fraction | int | str) -> Fraction:
    """x (1 - x) / 2: the barrier factor in |u - p| <= rho * x (1 - x) / 2."""
    xv = parse_rational(x)
    return xv * (1 - xv) / 2


@dataclass(frozen=True)
class Problem:
    """A problem instance. All values are exact rationals.

    Invariants (checked in ``__post_init__``): sensors lie in the open interval
    (0, 1) and are distinct; one datum per sensor; epsilon > 0; the box has one
    interval per model parameter with 0 <= lo <= hi; 0 <= target < num_params.
    """

    sensors: tuple[Fraction, ...]
    data: tuple[Fraction, ...]
    epsilon: Fraction
    box: tuple[tuple[Fraction, Fraction], ...]
    target: int = 0
    model: Model = V1_MODEL

    def __post_init__(self) -> None:
        # Normalise every numeric field to an exact Fraction. parse_rational rejects
        # float, bool and anything non-rational, so no float can reach the checker
        # even when a Problem is constructed directly from Python.
        if not isinstance(self.model, Model):
            raise ProblemError("model must be a twindex.model.Model")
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
        n = self.model.num_params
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
        if len(self.box) != n:
            raise ProblemError(f"box must have {n} intervals (one per model parameter)")
        for lo, hi in self.box:
            if lo < 0:
                raise ProblemError("box lower bounds must be >= 0 (q >= 0 is required)")
            if lo > hi:
                raise ProblemError("box intervals must satisfy lo <= hi")
        if isinstance(self.target, bool) or not isinstance(self.target, int):
            raise ProblemError("target must be an int")
        if not (0 <= self.target < n):
            raise ProblemError(f"target must be in 0..{n - 1}")

    @property
    def num_params(self) -> int:
        return self.model.num_params

    @staticmethod
    def build(
        sensors: Sequence[Fraction | int | str],
        data: Sequence[Fraction | int | str],
        epsilon: Fraction | int | str,
        box: Sequence[Sequence[Fraction | int | str]],
        target: int = 0,
        model: Model = V1_MODEL,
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
            model=model,
        )

    def contains(self, theta: Sequence[Fraction | int | str]) -> bool:
        t = self.model.theta(theta)
        return all(lo <= v <= hi for v, (lo, hi) in zip(t, self.box, strict=True))
