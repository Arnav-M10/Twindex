"""Positivity of a polynomial on the cube [-1, 1]^P by one positive definite matrix.

The exact test behind affine weights (THEORY Theorem 17). Standard library only.
"""
from __future__ import annotations

from collections.abc import Mapping, Sequence
from fractions import Fraction

__all__ = ["affine_exclusion", "positive_definite", "positive_on_cube"]


def positive_definite(matrix: Sequence[Sequence[Fraction]]) -> bool:
    """Exact symmetric elimination: positive definite iff every pivot is positive."""
    a = [list(row) for row in matrix]
    for k in range(len(a)):
        if a[k][k] <= 0:
            return False
        for i in range(k + 1, len(a)):
            f = a[i][k] / a[k][k]
            for j in range(k, len(a)):
                a[i][j] -= f * a[k][j]
    return True


def positive_on_cube(poly: Mapping[tuple[int, ...], Fraction], relax: Sequence[Fraction],
                     loss: Fraction = Fraction(0)) -> bool:
    """Prove poly(x) - loss * sum_l x_l^2 > 0 for all x in [-1, 1]^P; False means not proved.

    With relax >= 0 the terms relax_l (1 - x_l^2) are nonnegative on the cube. A monomial of
    order three or more is at most |x_i x_j| <= (x_i^2 + x_j^2) / 2 in size for two of its
    factors x_i, x_j. What is left is a quadratic form in (1, x), tested exactly.
    """
    size = len(relax)
    if any(type(v) is not Fraction for v in (*relax, loss, *poly.values())):
        return False                    # a NaN would pass every comparison below
    if any(v < 0 for v in relax) or loss < 0:
        return False
    m = [[Fraction(0)] * (size + 1) for _ in range(size + 1)]
    m[0][0] = -sum(relax, Fraction(0))
    for i, v in enumerate(relax):
        m[i + 1][i + 1] = v - loss
    for powers, c in poly.items():
        factors = [i + 1 for i, k in enumerate(powers) for _ in range(k)]
        if len(factors) <= 2:
            i, j = ([0, 0] + factors)[-2:]
            m[i][j] += c / 2
            m[j][i] += c / 2
        elif c < 0 or any(k % 2 for k in powers):
            for i in factors[:2]:
                m[i][i] -= abs(c) / 2
    return positive_definite(m)


def affine_exclusion(data: Sequence[tuple[Fraction, Sequence[Fraction], Fraction,
                                          Mapping[tuple[int, ...], Fraction], Fraction]],
                     relax: Sequence[Fraction]) -> bool:
    """Prove that no x in the cube meets all the data; False means not proved.

    An item (w, m, r, terms, g) stands for one side of a datum: if x meets it, then
    sign(w) (r + sum_a terms_a x^a) <= g max_j |x_j|^(Q+1), where Q >= 1. The multiplier
    w + m.x keeps the sign of w on the cube, so the sum of the products (w + m.x) (...) minus
    the largest remainders is at most zero at such an x. It is shown to be positive.
    """
    size = len(relax)
    zero = (0,) * size
    total: dict[tuple[int, ...], Fraction] = {}
    loss = Fraction(0)
    for w, m, r, terms, g in data:
        reach = sum(map(abs, m), Fraction(0))
        if abs(w) < reach or len(m) != size or g < 0:
            return False
        loss += (abs(w) + reach) * g
        for a, c in [(zero, r), *terms.items()]:
            total[a] = total.get(a, Fraction(0)) + w * c
            for j, slope in enumerate(m):
                b = tuple(k + int(i == j) for i, k in enumerate(a))
                total[b] = total.get(b, Fraction(0)) + slope * c
    return positive_on_cube(total, relax, loss)
