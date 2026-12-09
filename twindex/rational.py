"""Exact rational parsing and formatting for the trusted core.

Every number that enters a certificate is an exact rational written as a string:
an integer (``"-3"``), a fraction (``"22/7"``), or a finite decimal (``"0.125"``,
``"1e-3"``). Python floats are rejected outright, because a float has usually
been rounded already and silently accepting one would hide that.
"""

from __future__ import annotations

import re
from fractions import Fraction

__all__ = [
    "RationalError",
    "parse_rational",
    "format_rational",
    "MAX_RATIONAL_CHARS",
    "MAX_EXPONENT",
]

#: Longest accepted string form of one number. Larger inputs are rejected
#: predictably, before any big-integer conversion, so a certificate can never
#: trigger interpreter conversion limits or quadratic-time parsing.
MAX_RATIONAL_CHARS = 4000
#: Largest accepted decimal exponent magnitude (as in "1e-300").
MAX_EXPONENT = 1000

_INT = r"[+-]?[0-9]+"
_FRACTION_RE = re.compile(rf"^({_INT})/([0-9]+)$")
_DECIMAL_RE = re.compile(r"^[+-]?([0-9]+(\.[0-9]*)?|\.[0-9]+)([eE][+-]?[0-9]+)?$")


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
    if len(s) > MAX_RATIONAL_CHARS:
        raise RationalError(f"rational string longer than {MAX_RATIONAL_CHARS} characters")
    try:
        m = _FRACTION_RE.match(s)
        if m:
            den = int(m.group(2))
            if den == 0:
                raise RationalError(f"zero denominator in {value!r}")
            return Fraction(int(m.group(1)), den)
        if _DECIMAL_RE.match(s):
            exp_match = re.search(r"[eE]([+-]?[0-9]+)$", s)
            if exp_match and abs(int(exp_match.group(1))) > MAX_EXPONENT:
                raise RationalError(f"exponent too large in {value!r}")
            return Fraction(s)  # Fraction parses finite decimals exactly
    except RationalError:
        raise
    except (ValueError, OverflowError, ZeroDivisionError) as e:
        raise RationalError(f"cannot convert {s[:40]!r}...: {e}") from None
    raise RationalError(f"not an exact rational: {value[:80]!r}")


def format_rational(q: Fraction | int) -> str:
    """Canonical string form: ``"a"`` for integers, ``"a/b"`` otherwise (lowest terms)."""
    q = Fraction(q)
    return _exact_str(q.numerator) if q.denominator == 1 else (
        f"{_exact_str(q.numerator)}/{_exact_str(q.denominator)}"
    )


def _exact_str(n: int) -> str:
    """Decimal string of any int, exact even past Python's int-to-str digit limit.

    Uses divide and conquer on powers of ten instead of changing the
    process-wide ``sys.set_int_max_str_digits`` setting, so it is safe to call
    from concurrent threads and leaves interpreter state untouched.
    """
    if n < 0:
        return "-" + _exact_str(-n)
    try:
        return str(n)
    except ValueError:  # Python >= 3.11 limits int -> str conversion length
        pass
    half = max(1, (n.bit_length() * 30103 // 100000) // 2)   # ~ half the decimal digits
    hi, lo = divmod(n, 10**half)
    return _exact_str(hi) + _exact_str(lo).rjust(half, "0")
