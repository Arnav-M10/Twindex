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
