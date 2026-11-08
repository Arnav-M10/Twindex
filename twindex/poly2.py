"""Exact bivariate polynomials and certified sup-norm bounds on [0, 1]^2 (trusted core).

A polynomial is stored as a dense coefficient grid ``c[i][j]`` multiplying
``x**i * y**j`` with exact Fractions. Sup bounds use the tensor-product Bernstein
form on [0, 1]^2:

    p(x, y) = sum_{i,j} b_ij C(n,i) x^i (1-x)^(n-i) C(m,j) y^j (1-y)^(m-j).

The tensor basis is nonnegative and sums to 1, so |p| <= max |b_ij| (Fact A);
the four corner coefficients are attained values (Fact B); and de Casteljau
subdivision at 1/2 along either axis gives exact coefficients of the halves
(Fact C). See docs/THEORY.md section 6, which these facts extend coordinatewise.
"""

from __future__ import annotations

import heapq
from collections.abc import Iterable, Sequence
from fractions import Fraction
from math import comb

from .poly import Poly
from .rational import parse_rational

__all__ = ["Poly2", "bernstein2", "sup_abs_bound2"]

Grid = tuple[tuple[Fraction, ...], ...]


def _trim(rows: list[list[Fraction]]) -> Grid:
    rows = [list(r) for r in rows]
    width = max((len(r) for r in rows), default=0)
    rows = [r + [Fraction(0)] * (width - len(r)) for r in rows]
    while rows and all(v == 0 for v in rows[-1]):
        rows.pop()
    while rows and all(r[-1] == 0 for r in rows):
        rows = [r[:-1] for r in rows]
        if not rows[0]:
            return ()
    return tuple(tuple(r) for r in rows)


class Poly2:
    """Immutable bivariate polynomial with exact rational coefficients."""

    __slots__ = ("_c",)
    _c: Grid

    def __init__(self, coeffs: Iterable[Iterable[Fraction | int | str]] = ()):
        rows = [[parse_rational(v) for v in row] for row in coeffs]
        object.__setattr__(self, "_c", _trim(rows))

    def __setattr__(self, name: str, value: object) -> None:
        raise AttributeError("Poly2 is immutable")

    # -- constructors ----------------------------------------------------------
    @staticmethod
    def const(c: Fraction | int | str) -> Poly2:
        return Poly2([[c]])

    @staticmethod
    def x() -> Poly2:
        return Poly2([[0], [1]])

    @staticmethod
    def y() -> Poly2:
        return Poly2([[0, 1]])

    @staticmethod
    def from_x(p: Poly) -> Poly2:
        return Poly2([[c] for c in p.coeffs])

    @staticmethod
    def from_y(p: Poly) -> Poly2:
        return Poly2([list(p.coeffs)]) if p.coeffs else Poly2()

    # -- properties --------------------------------------------------------------
    @property
    def coeffs(self) -> Grid:
        return self._c

    def degrees(self) -> tuple[int, int]:
        if not self._c:
            return (-1, -1)
        return (len(self._c) - 1, len(self._c[0]) - 1)

    def __call__(self, x: Fraction | int | str, y: Fraction | int | str) -> Fraction:
        xv, yv = parse_rational(x), parse_rational(y)
        acc = Fraction(0)
        for row in reversed(self._c):
            inner = Fraction(0)
            for c in reversed(row):
                inner = inner * yv + c
            acc = acc * xv + inner
        return acc

    # -- arithmetic --------------------------------------------------------------
    @staticmethod
    def _coerce(o: object) -> Poly2 | None:
        if isinstance(o, Poly2):
            return o
        if isinstance(o, (int, Fraction, str)) and not isinstance(o, bool):
            return Poly2.const(o)
        return None

    def __add__(self, other: object) -> Poly2:
        o = self._coerce(other)
        if o is None:
            return NotImplemented
        n = max(len(self._c), len(o._c))
        m = max(len(self._c[0]) if self._c else 0, len(o._c[0]) if o._c else 0)
        out = [[Fraction(0)] * m for _ in range(n)]
        for src in (self._c, o._c):
            for i, row in enumerate(src):
                for j, v in enumerate(row):
                    out[i][j] += v
        return Poly2(out)

    __radd__ = __add__

    def __neg__(self) -> Poly2:
        return Poly2([[-v for v in row] for row in self._c])

    def __sub__(self, other: object) -> Poly2:
        o = self._coerce(other)
        if o is None:
            return NotImplemented
        return self + (-o)

    def __mul__(self, other: object) -> Poly2:
        o = self._coerce(other)
        if o is None:
            return NotImplemented
        if not self._c or not o._c:
            return Poly2()
        n = len(self._c) + len(o._c) - 1
        m = len(self._c[0]) + len(o._c[0]) - 1
        out = [[Fraction(0)] * m for _ in range(n)]
        for i, ra in enumerate(self._c):
            for j, a in enumerate(ra):
                if a == 0:
                    continue
                for k, rb in enumerate(o._c):
                    row = out[i + k]
                    for t, b in enumerate(rb):
                        if b:
                            row[j + t] += a * b
        return Poly2(out)

    __rmul__ = __mul__

    def __pow__(self, e: int) -> Poly2:
        if not isinstance(e, int) or isinstance(e, bool) or e < 0:
            raise ValueError("exponent must be a nonnegative int")
        result, base = Poly2.const(1), self
        while e:
            if e & 1:
                result = result * base
            e >>= 1
            if e:
                base = base * base
        return result

    def scale(self, c: Fraction | int | str) -> Poly2:
        cv = parse_rational(c)
        return Poly2([[cv * v for v in row] for row in self._c])

    def dx(self) -> Poly2:
        return Poly2([[i * v for v in row] for i, row in enumerate(self._c) if i > 0])

    def dy(self) -> Poly2:
        return Poly2([[j * v for j, v in enumerate(row) if j > 0] for row in self._c])

    def laplacian(self) -> Poly2:
        return self.dx().dx() + self.dy().dy()

    def __eq__(self, other: object) -> bool:
        if isinstance(other, Poly2):
            return self._c == other._c
        return NotImplemented

    def __hash__(self) -> int:
        return hash(self._c)

    def __repr__(self) -> str:
        return f"Poly2(degrees={self.degrees()})"


def _bernstein_1d(a: Sequence[Fraction], n: int) -> list[Fraction]:
    """Degree-n Bernstein coefficients of the univariate monomial coefficients ``a``."""
    a = list(a) + [Fraction(0)] * (n + 1 - len(a))
    scaled = [a[k] / comb(n, k) for k in range(n + 1)]
    return [sum((comb(i, k) * scaled[k] for k in range(i + 1)), Fraction(0))
            for i in range(n + 1)]


def bernstein2(p: Poly2, n: int | None = None, m: int | None = None) -> list[list[Fraction]]:
    """Exact tensor-product Bernstein coefficients of ``p`` of degree (n, m) on [0, 1]^2."""
    dx, dy = p.degrees()
    n = max(dx, 0) if n is None else n
    m = max(dy, 0) if m is None else m
    if n < dx or m < dy:
        raise ValueError("Bernstein degree below polynomial degree")
    rows = [list(r) for r in p.coeffs] or [[Fraction(0)]]
    rows = rows + [[Fraction(0)] * len(rows[0])] * (n + 1 - len(rows))
    along_y = [_bernstein_1d(r, m) for r in rows]            # (n+1) x (m+1), x still monomial
    cols = [[along_y[i][j] for i in range(n + 1)] for j in range(m + 1)]
    along_x = [_bernstein_1d(c, n) for c in cols]             # (m+1) x (n+1)
    return [[along_x[j][i] for j in range(m + 1)] for i in range(n + 1)]


def _split_rows(c: list[list[int]]) -> tuple[list[list[int]], list[list[int]]]:
    """de Casteljau at x = 1/2 on an integer grid; both halves are scaled by 2**n."""
    n = len(c) - 1
    m = len(c[0])
    left = [[0] * m for _ in range(n + 1)]
    right = [[0] * m for _ in range(n + 1)]
    for j in range(m):
        row = [c[i][j] for i in range(n + 1)]
        left[0][j] = row[0] << n
        right[n][j] = row[n] << n
        for lvl in range(1, n + 1):
            row = [row[i] + row[i + 1] for i in range(len(row) - 1)]
            left[lvl][j] = row[0] << (n - lvl)
            right[n - lvl][j] = row[-1] << (n - lvl)
    return left, right


def _transpose(c: list[list[int]]) -> list[list[int]]:
    return [list(col) for col in zip(*c, strict=True)]


def sup_abs_bound2(p: Poly2, depth: int = 4) -> Fraction:
    """Certified upper bound on max over [0,1]^2 of |p| (never below the true maximum).

    Best-first branch and bound on tensor Bernstein pieces: a piece is split along
    its x or y axis alternately (``depth`` total levels per axis pair), pieces whose
    enclosure cannot exceed an attained corner value are pruned.
    """
    if depth < 0:
        raise ValueError("depth must be nonnegative")
    dx, dy = p.degrees()
    if dx < 0:
        return Fraction(0)
    b = bernstein2(p)
    den = 1
    for row in b:
        for f in row:
            den = den * f.denominator // _gcd(den, f.denominator)
    grid = [[f.numerator * (den // f.denominator) for f in row] for row in b]

    def corners(c: list[list[int]]) -> int:
        return max(abs(c[0][0]), abs(c[0][-1]), abs(c[-1][0]), abs(c[-1][-1]))

    best_lower = Fraction(corners(grid), den)
    counter = 0
    heap: list[tuple[Fraction, int, int, list[list[int]], int]] = []

    def push(c: list[list[int]], d: int, level: int) -> None:
        nonlocal counter, best_lower
        upper = Fraction(max(abs(v) for row in c for v in row), d)
        best_lower = max(best_lower, Fraction(corners(c), d))
        counter += 1
        heapq.heappush(heap, (-upper, counter, level, c, d))

    push(grid, den, 0)
    final: list[Fraction] = []
    while heap:
        neg, _, level, c, d = heapq.heappop(heap)
        upper = -neg
        if upper <= best_lower:
            break
        if level >= 2 * depth:
            final.append(upper)
            continue
        if level % 2 == 0 and len(c) > 1:      # split along x
            left, right = _split_rows(c)
            scale = d << (len(c) - 1)
        elif len(c[0]) > 1:                    # split along y
            lt, rt = _split_rows(_transpose(c))
            left, right = _transpose(lt), _transpose(rt)
            scale = d << (len(c[0]) - 1)
        elif len(c) > 1:
            left, right = _split_rows(c)
            scale = d << (len(c) - 1)
        else:
            final.append(upper)
            continue
        push(left, scale, level + 1)
        push(right, scale, level + 1)
    return max([best_lower, *final])


def _gcd(a: int, b: int) -> int:
    while b:
        a, b = b, a % b
    return a
