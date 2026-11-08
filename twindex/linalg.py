"""Exact rational linear algebra for oriented pavings (trusted core; no floats)."""

from __future__ import annotations

from collections.abc import Sequence
from fractions import Fraction

from .rational import parse_rational

__all__ = ["SingularMatrixError", "exact_inverse", "interval_image"]


class SingularMatrixError(ValueError):
    """The matrix has no inverse."""


def exact_inverse(matrix: Sequence[Sequence[Fraction]]) -> tuple[tuple[Fraction, ...], ...]:
    """Inverse of a square rational matrix by Gauss-Jordan elimination in exact arithmetic."""
    n = len(matrix)
    if any(len(row) != n for row in matrix):
        raise SingularMatrixError("matrix must be square")
    aug = [[parse_rational(v) for v in row] + [Fraction(int(i == j)) for j in range(n)]
           for i, row in enumerate(matrix)]
    for col in range(n):
        pivot = next((r for r in range(col, n) if aug[r][col] != 0), None)
        if pivot is None:
            raise SingularMatrixError("matrix is singular")
        aug[col], aug[pivot] = aug[pivot], aug[col]
        inv_p = 1 / aug[col][col]
        aug[col] = [v * inv_p for v in aug[col]]
        for r in range(n):
            if r != col and aug[r][col] != 0:
                factor = aug[r][col]
                aug[r] = [a - factor * b for a, b in zip(aug[r], aug[col], strict=True)]
    return tuple(tuple(row[n:]) for row in aug)


def interval_image(
    origin: Sequence[Fraction],
    matrix: Sequence[Sequence[Fraction]],
    box: Sequence[tuple[Fraction, Fraction]],
) -> tuple[tuple[Fraction, Fraction], ...]:
    """Exact interval hull of {origin + M z : z in box}.

    For an affine map of a box, row i ranges exactly over
    origin_i + sum_k [min(M_ik a_k, M_ik b_k), max(M_ik a_k, M_ik b_k)].
    """
    origin = tuple(parse_rational(v) for v in origin)
    matrix = tuple(tuple(parse_rational(v) for v in row) for row in matrix)
    parsed_box = []
    for interval in box:
        if len(interval) != 2:
            raise ValueError("box intervals must have two endpoints")
        a, b = (parse_rational(v) for v in interval)
        if a > b:
            raise ValueError("box intervals must satisfy lo <= hi")
        parsed_box.append((a, b))
    box = tuple(parsed_box)
    out = []
    for o, row in zip(origin, matrix, strict=True):
        lo = hi = Fraction(o)
        for m, (a, b) in zip(row, box, strict=True):
            u, v = m * a, m * b
            lo += min(u, v)
            hi += max(u, v)
        out.append((lo, hi))
    return tuple(out)
