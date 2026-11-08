"""Untrusted conversion to exact monomial candidates with exact prescribed BCs."""

import operator
from fractions import Fraction

import numpy as np
from numpy.polynomial import chebyshev as cheb

from .rational import parse_rational


def _add(a, b):
    out = [Fraction(0)] * max(len(a), len(b))
    for i, c in enumerate(a):
        out[i] += c
    for i, c in enumerate(b):
        out[i] += c
    return out


def _shifted_t_times(a):
    """Multiply by t=2x-1 in exact monomial arithmetic."""
    out = [Fraction(0)] * (len(a) + 1)
    for i, c in enumerate(a):
        out[i] -= c
        out[i + 1] += 2 * c
    return out


def to_candidate(coeffs, bits=60, degree=None, *, boundary=(0, 0)):
    """Return exact monomial coefficients, constant first.

    Subtract the linear lift for the exact rational ``boundary=(alpha, beta)``.
    Divide the remaining floating Chebyshev polynomial by x(1-x), discard its boundary
    remainder, and round the quotient's Chebyshev coefficients to dyadics.
    Convert the quotient EXACTLY using T_(k+1)=2(2x-1)T_k-T_(k-1), then
    multiply by x(1-x). No floating monomial conversion is performed.
    ``degree`` optionally truncates the quotient before exact conversion.
    Add the lift back exactly, so endpoint values never depend on rounding.
    """
    bits = operator.index(bits)
    if bits < 0 or bits > 1024:
        raise ValueError("bits must lie between 0 and 1024")
    c = np.asarray(coeffs, dtype=float)
    if c.ndim != 1 or c.size == 0 or not np.all(np.isfinite(c)):
        raise ValueError("coeffs must be a nonempty finite one-dimensional array")
    alpha, beta = (parse_rational(v) for v in boundary)
    c = cheb.chebsub(c, [float((alpha + beta) / 2), float((beta - alpha) / 2)])
    quotient, _ = cheb.chebdiv(c, [1 / 8, 0, -1 / 8])
    if degree is not None:
        degree = operator.index(degree)
        if degree < 0:
            raise ValueError("degree must be nonnegative")
        quotient = quotient[:degree + 1]
    scale = 1 << bits
    # Fraction(float) is intentional here, outside the trusted core. Integer
    # rounding avoids overflow even when bits is larger than the float range.
    rounded = [Fraction(round(Fraction(float(a)) * scale), scale) for a in quotient]
    previous, current = [Fraction(1)], [Fraction(-1), Fraction(2)]
    s = [rounded[0]]
    for k in range(1, len(rounded)):
        s = _add(s, [rounded[k] * a for a in current])
        previous, current = current, _add(
            [2 * a for a in _shifted_t_times(current)], [-a for a in previous]
        )
    out = [Fraction(0)] * (len(s) + 2)
    for i, a in enumerate(s):
        out[i + 1] += a
        out[i + 2] -= a
    out[0] += alpha
    out[1] += beta - alpha
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out
