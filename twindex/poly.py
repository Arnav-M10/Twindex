"""Exact rational polynomials and certified sup-norm bounds on [0, 1].

Part of the trusted core: standard library only, no floating point.

The sup bound rests on two classical facts about the Bernstein form
``p(x) = sum_i b_i C(n, i) x^i (1 - x)^(n - i)`` on [0, 1]:

1. the basis polynomials are nonnegative and sum to 1, so ``|p(x)| <= max_i |b_i|``;
2. ``b_0 = p(0)`` and ``b_n = p(1)``, so endpoint coefficients are attained values.

De Casteljau subdivision at x = 1/2 gives the Bernstein coefficients of the two
halves exactly, which tightens the bound (fact 1 applied piecewise) while fact 2
supplies a lower bound used for pruning. All arithmetic is on Python integers.
"""

from __future__ import annotations

import heapq
from collections.abc import Iterable
from fractions import Fraction
from math import comb, gcd
from typing import Any

from .rational import parse_rational

__all__ = ["Poly", "bernstein_coeffs", "sup_abs_bound", "nonneg_status"]


def _to_fraction(c: Fraction | int | str) -> Fraction:
    return parse_rational(c)


def _integer_form(coeffs: tuple[Fraction, ...]) -> tuple[list[int], int]:
    """Integer numerators over the least common denominator, and that denominator."""
    den = 1
    for c in coeffs:
        d = c.denominator
        if den % d:
            den = den // gcd(den, d) * d
    return [c.numerator * (den // c.denominator) for c in coeffs], den


class Poly:
    """Immutable polynomial with exact rational coefficients in the monomial basis.

    ``coeffs[k]`` multiplies ``x**k``. Trailing zero coefficients are stripped, so
    the zero polynomial has ``coeffs == ()`` and degree ``-1``.
    """

    __slots__ = ("_coeffs",)
    _coeffs: tuple[Fraction, ...]

    def __init__(self, coeffs: Iterable[Fraction | int | str] = ()):
        cs = [c if type(c) is Fraction else _to_fraction(c) for c in coeffs]
        while cs and cs[-1] == 0:
            cs.pop()
        object.__setattr__(self, "_coeffs", tuple(cs))

    def __setattr__(self, name: str, value: object) -> None:
        raise AttributeError("Poly is immutable")

    def __delattr__(self, name: str) -> None:
        raise AttributeError("Poly is immutable")

    def __reduce__(self) -> tuple[type[Poly], tuple[Any, ...]]:
        """Copies sent to another process go through the validating constructor."""
        return Poly, (self._coeffs,)

    # construction helpers -------------------------------------------------
    @staticmethod
    def x() -> Poly:
        return Poly([0, 1])

    @staticmethod
    def const(c: Fraction | int | str) -> Poly:
        return Poly([c])

    # basic properties -----------------------------------------------------
    @property
    def coeffs(self) -> tuple[Fraction, ...]:
        return self._coeffs

    def degree(self) -> int:
        return len(self._coeffs) - 1

    def __call__(self, x: Fraction | int | str) -> Fraction:
        xv = _to_fraction(x)
        acc = Fraction(0)
        for c in reversed(self._coeffs):
            acc = acc * xv + c
        return acc

    # arithmetic -----------------------------------------------------------
    @staticmethod
    def _coerce(other: object) -> Poly | None:
        if isinstance(other, Poly):
            return other
        if isinstance(other, (int, Fraction, str)) and not isinstance(other, bool):
            return Poly([other])
        return None

    def __add__(self, other: object) -> Poly:
        o = self._coerce(other)
        if o is None:
            return NotImplemented
        n = max(len(self._coeffs), len(o._coeffs))
        a = self._coeffs + (Fraction(0),) * (n - len(self._coeffs))
        b = o._coeffs + (Fraction(0),) * (n - len(o._coeffs))
        return Poly(x + y for x, y in zip(a, b, strict=True))

    __radd__ = __add__

    def __neg__(self) -> Poly:
        return Poly(-c for c in self._coeffs)

    def __sub__(self, other: object) -> Poly:
        o = self._coerce(other)
        if o is None:
            return NotImplemented
        return self + (-o)

    def __rsub__(self, other: object) -> Poly:
        o = self._coerce(other)
        if o is None:
            return NotImplemented
        return o - self

    def __mul__(self, other: object) -> Poly:
        o = self._coerce(other)
        if o is None:
            return NotImplemented
        if not self._coeffs or not o._coeffs:
            return Poly()
        # Integer convolution over common denominators: one reduction per output
        # coefficient instead of one per term. Fractions are canonical, so the
        # result is identical to term-by-term Fraction arithmetic.
        na, da = _integer_form(self._coeffs)
        nb, db = _integer_form(o._coeffs)
        out = [0] * (len(na) + len(nb) - 1)
        for i, a in enumerate(na):
            if a:
                for j, b in enumerate(nb):
                    out[i + j] += a * b
        den = da * db
        return Poly(Fraction(v, den) for v in out)

    __rmul__ = __mul__

    def __pow__(self, n: int) -> Poly:
        if not isinstance(n, int) or isinstance(n, bool) or n < 0:
            raise ValueError("Poly exponent must be a nonnegative int")
        result = Poly([1])
        base = self
        while n:
            if n & 1:
                result = result * base
            base = base * base
            n >>= 1
        return result

    def scale(self, c: Fraction | int | str) -> Poly:
        cv = _to_fraction(c)
        return Poly(cv * a for a in self._coeffs)

    def deriv(self, k: int = 1) -> Poly:
        if k < 0:
            raise ValueError("derivative order must be nonnegative")
        p = self
        for _ in range(k):
            p = Poly(i * c for i, c in enumerate(p._coeffs) if i > 0)
        return p

    # comparison / display -------------------------------------------------
    def __eq__(self, other: object) -> bool:
        if isinstance(other, Poly):
            return self._coeffs == other._coeffs
        if isinstance(other, (int, Fraction)) and not isinstance(other, bool):
            return self._coeffs == Poly([other])._coeffs
        return NotImplemented

    def __hash__(self) -> int:
        return hash(self._coeffs)

    def __repr__(self) -> str:
        return f"Poly({[str(c) for c in self._coeffs]})"


def bernstein_coeffs(p: Poly, n: int | None = None) -> list[Fraction]:
    """Exact Bernstein coefficients of ``p`` of degree ``n`` (default ``max(deg p, 0)``) on [0, 1].

    Uses ``b_i = sum_{k <= i} C(i, k) / C(n, k) * a_k``.
    """
    d = p.degree()
    if n is None:
        n = max(d, 0)
    if n < d:
        raise ValueError(f"Bernstein degree {n} is below polynomial degree {d}")
    nums, den = _bernstein_numerators(p, n)
    return [Fraction(v, den) for v in nums]


def _bernstein_numerators(p: Poly, n: int | None = None) -> tuple[list[int], int]:
    """Integers ``B_i`` and ``D > 0`` with ``B_i / D`` the Bernstein coefficients.

    Same formula as :func:`bernstein_coeffs`, evaluated in integers: with ``D``
    the common denominator of ``a_k / C(n, k)`` and ``N_k = D a_k / C(n, k)``,
    ``B_i = sum_{k <= i} C(i, k) N_k`` exactly.
    """
    d = p.degree()
    if n is None:
        n = max(d, 0)
    if n < d:
        raise ValueError(f"Bernstein degree {n} is below polynomial degree {d}")
    a = list(p.coeffs) + [Fraction(0)] * (n + 1 - len(p.coeffs))
    scaled, den = _common_denominator([a[k] / comb(n, k) for k in range(n + 1)])
    out = []
    row = [1]                                    # C(i, k), k = 0..i
    for i in range(n + 1):
        out.append(sum(c * v for c, v in zip(row, scaled[:i + 1], strict=True)))
        row = [1, *(row[k] + row[k + 1] for k in range(i)), 1]
    return out, den


def _common_denominator(fs: list[Fraction]) -> tuple[list[int], int]:
    den = 1
    for f in fs:
        den = den * f.denominator // _gcd(den, f.denominator)
    return [f.numerator * (den // f.denominator) for f in fs], den


def _gcd(a: int, b: int) -> int:
    while b:
        a, b = b, a % b
    return a


def _split_half(c: list[int]) -> tuple[list[int], list[int]]:
    """Exact de Casteljau split at 1/2 on integer numerators.

    If ``c / D`` are the Bernstein coefficients on an interval, the returned lists
    ``L, R`` satisfy: ``L / (D * 2**n)`` and ``R / (D * 2**n)`` are the Bernstein
    coefficients on the left and right halves.
    """
    n = len(c) - 1
    row = list(c)
    left = [row[0] << n]
    right_rev = [row[n] << n]
    # after level j, row[i] = sum of 2**j original-scale terms  (no halving)
    for j in range(1, n + 1):
        row = [row[i] + row[i + 1] for i in range(len(row) - 1)]
        left.append(row[0] << (n - j))
        right_rev.append(row[-1] << (n - j))
    return left, right_rev[::-1]


def sup_abs_bound(p: Poly, depth: int = 6) -> Fraction:
    """Certified upper bound on ``max_{x in [0, 1]} |p(x)|``.

    Exact: never smaller than the true maximum. ``depth`` bounds the number of
    bisection levels (at most ``2**depth`` leaves). Pieces whose Bernstein bound
    cannot exceed an attained endpoint value are pruned.
    """
    if depth < 0:
        raise ValueError("depth must be nonnegative")
    if p.degree() <= 0:
        return abs(p.coeffs[0]) if p.coeffs else Fraction(0)
    nums, den = _bernstein_numerators(p)
    # lower bound: attained values at 0 and 1
    best_lower = max(Fraction(abs(nums[0]), den), Fraction(abs(nums[-1]), den))
    # max-heap on piece upper bound: entries (-upper, tiebreak, level, nums, den)
    counter = 0
    heap: list[tuple[Fraction, int, int, list[int], int]] = []

    def push(c: list[int], d: int, level: int) -> None:
        nonlocal counter, best_lower
        upper = Fraction(max(abs(v) for v in c), d)
        best_lower = max(best_lower, Fraction(abs(c[0]), d), Fraction(abs(c[-1]), d))
        counter += 1
        heapq.heappush(heap, (-upper, counter, level, c, d))

    push(nums, den, 0)
    final_uppers: list[Fraction] = []
    while heap:
        neg_upper, _, level, c, d = heapq.heappop(heap)
        upper = -neg_upper
        if upper <= best_lower:
            # this and every remaining piece is dominated by an attained value
            break
        if level >= depth:
            final_uppers.append(upper)
            continue
        left, right = _split_half(c)
        scale = d << (len(c) - 1)
        push(left, scale, level + 1)
        push(right, scale, level + 1)
    return max([best_lower, *final_uppers])


def nonneg_status(p: Poly, depth: int = 8) -> bool | None:
    """Decide ``p >= 0`` on [0, 1] exactly, where possible.

    Returns True when proved (every Bernstein coefficient of every leaf piece is
    >= 0, so each piece is a convex combination of nonnegative numbers), False
    when disproved (some attained value b_0 or b_n of a piece is negative), and
    None when ``depth`` bisection levels decide neither.
    """
    if depth < 0:
        raise ValueError("depth must be nonnegative")
    if p.degree() <= 0:
        const = p.coeffs[0] if p.coeffs else Fraction(0)
        return const >= 0
    nums, _den = _bernstein_numerators(p)
    stack: list[tuple[list[int], int]] = [(nums, 0)]
    undecided = False
    while stack:
        c, level = stack.pop()
        if c[0] < 0 or c[-1] < 0:  # attained values p(left end), p(right end) of the piece
            return False
        if min(c) >= 0:
            continue
        if level >= depth:
            undecided = True
            continue
        left, right = _split_half(c)
        stack.append((left, level + 1))
        stack.append((right, level + 1))
    return None if undecided else True
