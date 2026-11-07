"""Exact rational parsing and formatting for the trusted core.

Every number that enters a certificate is an exact rational written as a string:
an integer (``"-3"``), a fraction (``"22/7"``), or a finite decimal (``"0.125"``,
``"1e-3"``). Python floats are rejected outright, because a float has usually
been rounded already and silently accepting one would hide that.
"""

from __future__ import annotations

import re
from fractions import Fraction

__all__ = ["RationalError", "parse_rational", "format_rational"]

_INT = r"[+-]?\d+"
_FRACTION_RE = re.compile(rf"^({_INT})/(\d+)$")
_DECIMAL_RE = re.compile(r"^[+-]?(\d+(\.\d*)?|\.\d+)([eE][+-]?\d+)?$")


class RationalError(ValueError):
    """Raised when a value is not an acceptable exact rational."""


def parse_rational(value: str | int | Fraction) -> Fraction:
    """Parse an exact rational.

    Accepts ``int``, ``Fraction``, or a string holding an integer, ``a/b`` with
    ``b > 0``, or a finite decimal with optional exponent. Rejects ``bool``,
    ``float``, ``nan``/``inf`` and anything else.
    """
    if isinstance(value, bool):
        raise RationalError("booleans are not rationals")
    if isinstance(value, Fraction):
        return value
    if isinstance(value, int):
        return Fraction(value)
    if isinstance(value, float):
        raise RationalError(
            f"float {value!r} rejected: write exact rationals as strings such as '1/3'"
        )
    if not isinstance(value, str):
        raise RationalError(f"expected a string rational, got {type(value).__name__}")
    s = value.strip()
    m = _FRACTION_RE.match(s)
    if m:
        den = int(m.group(2))
        if den == 0:
            raise RationalError(f"zero denominator in {value!r}")
        return Fraction(int(m.group(1)), den)
    if _DECIMAL_RE.match(s):
        exp_match = re.search(r"[eE]([+-]?\d+)$", s)
        if exp_match and abs(int(exp_match.group(1))) > 10_000:
            raise RationalError(f"exponent too large in {value!r}")
        return Fraction(s)  # Fraction parses finite decimals exactly
    raise RationalError(f"not an exact rational: {value!r}")


def format_rational(q: Fraction | int) -> str:
    """Canonical string form: ``"a"`` for integers, ``"a/b"`` otherwise (lowest terms)."""
    q = Fraction(q)
    if q.denominator == 1:
        return str(q.numerator)
    return f"{q.numerator}/{q.denominator}"
