from fractions import Fraction

import pytest

from twindex.rational import RationalError, format_rational, parse_rational


@pytest.mark.parametrize(
    "s, expected",
    [
        ("3", Fraction(3)),
        ("-3", Fraction(-3)),
        ("22/7", Fraction(22, 7)),
        ("-4/6", Fraction(-2, 3)),
        ("0.125", Fraction(1, 8)),
        ("1e-3", Fraction(1, 1000)),
        ("2.5E2", Fraction(250)),
        (" 7/2 ", Fraction(7, 2)),
        (5, Fraction(5)),
        (Fraction(1, 3), Fraction(1, 3)),
    ],
)
def test_parse_ok(s, expected):
    assert parse_rational(s) == expected


@pytest.mark.parametrize(
    "bad", [0.1, 1.0, True, None, "nan", "inf", "1/0", "1/-2", "a/b", "", "1//2", "1e99999", [1]]
)
def test_parse_rejects(bad):
    with pytest.raises(RationalError):
        parse_rational(bad)


def test_format_roundtrip():
    for q in [Fraction(0), Fraction(5), Fraction(-7, 3), Fraction(1, 1000)]:
        assert parse_rational(format_rational(q)) == q
    assert format_rational(Fraction(6, 3)) == "2"
    assert format_rational(Fraction(-1, 2)) == "-1/2"


def test_oversized_and_unconvertible_inputs_are_rational_errors():
    from twindex.rational import MAX_EXPONENT, MAX_RATIONAL_CHARS

    for bad in [
        "1" * (MAX_RATIONAL_CHARS + 1),
        "1/" + "7" * (MAX_RATIONAL_CHARS + 1),
        f"1e{MAX_EXPONENT + 1}",
        f"1e-{MAX_EXPONENT + 1}",
    ]:
        with pytest.raises(RationalError):
            parse_rational(bad)
    # the largest accepted forms parse exactly
    assert parse_rational("9" * MAX_RATIONAL_CHARS) == int("9" * MAX_RATIONAL_CHARS)
    assert parse_rational(f"1e-{MAX_EXPONENT}") == Fraction(1, 10**MAX_EXPONENT)


def test_format_is_exact_beyond_int_str_limit():
    big = Fraction(10**5000 + 1, 3)
    s = format_rational(big)
    num, den = s.split("/")
    # 10**5000 + 1 is "1", then 4999 zeros, then "1" (compared as text: int() of it is limited too)
    assert den == "3" and num == "1" + "0" * 4999 + "1"


def test_conversion_errors_respect_custom_interpreter_limit():
    """Legal-length strings still fail predictably under a stricter Python limit."""
    import sys

    if not hasattr(sys, "set_int_max_str_digits"):
        pytest.skip("interpreter has no integer conversion limit")
    old = sys.get_int_max_str_digits()
    try:
        sys.set_int_max_str_digits(640)
        for value in ["9" * 641, "9" * 641 + "/7", "1/" + "9" * 641,
                      "1e" + "9" * 641]:
            with pytest.raises(RationalError):
                parse_rational(value)
    finally:
        sys.set_int_max_str_digits(old)


def test_large_format_restores_interpreter_limit():
    import sys

    if not hasattr(sys, "set_int_max_str_digits"):
        pytest.skip("interpreter has no integer conversion limit")
    old = sys.get_int_max_str_digits()
    try:
        sys.set_int_max_str_digits(640)
        assert format_rational(Fraction(10**700, 3)) == "1" + "0" * 700 + "/3"
        assert sys.get_int_max_str_digits() == 640
    finally:
        sys.set_int_max_str_digits(old)
