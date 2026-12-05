from fractions import Fraction
from math import comb

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from twindex.poly import Poly, _split_half, bernstein_coeffs, sup_abs_bound

rationals = st.fractions(min_value=-10, max_value=10, max_denominator=50)
unit = st.fractions(min_value=0, max_value=1, max_denominator=200)
polys = st.lists(rationals, min_size=0, max_size=9).map(Poly)


def test_basics():
    x = Poly.x()
    p = (x - 1) * (x + 1)
    assert p == Poly([-1, 0, 1])
    assert p.degree() == 2
    assert Poly().degree() == -1
    assert Poly([0, 0]) == Poly()
    assert p(Fraction(1, 2)) == Fraction(-3, 4)
    assert p.deriv() == Poly([0, 2])
    assert p.deriv(3) == Poly()
    assert (x**3)(2) == 8
    assert 2 - x == Poly([2, -1])
    assert x * Fraction(1, 2) == Poly([0, Fraction(1, 2)])


def test_rejects_float_coefficients():
    with pytest.raises(ValueError):
        Poly([0.5])


@given(polys, polys, unit)
def test_ring_homomorphism(p, q, x):
    assert (p + q)(x) == p(x) + q(x)
    assert (p - q)(x) == p(x) - q(x)
    assert (p * q)(x) == p(x) * q(x)


@given(polys, unit, st.integers(min_value=0, max_value=4))
def test_bernstein_reconstructs(p, x, extra):
    n = max(p.degree(), 0) + extra
    b = bernstein_coeffs(p, n)
    val = sum(b[i] * comb(n, i) * x**i * (1 - x) ** (n - i) for i in range(n + 1))
    assert val == p(x)


@given(polys)
def test_bernstein_endpoints(p):
    b = bernstein_coeffs(p)
    assert b[0] == p(0)
    assert b[-1] == p(1)


@given(polys)
def test_split_half_matches_reparametrisation(p):
    n = max(p.degree(), 1)
    b = bernstein_coeffs(p, n)
    den = 1
    for f in b:
        den = den * f.denominator
    nums = [int(f * den) for f in b]
    left, right = _split_half(nums)
    scale = den * 2**n
    half = Fraction(1, 2)
    x = Poly.x()
    # p(x/2) and p(1/2 + x/2) as polynomials
    p_left = sum((Poly([c]) * (x.scale(half)) ** k for k, c in enumerate(p.coeffs)), Poly())
    p_right = sum(
        (Poly([c]) * (x.scale(half) + Poly([half])) ** k for k, c in enumerate(p.coeffs)), Poly()
    )
    assert [Fraction(v, scale) for v in left] == bernstein_coeffs(p_left, n)
    assert [Fraction(v, scale) for v in right] == bernstein_coeffs(p_right, n)


@settings(max_examples=150)
@given(polys, st.lists(unit, min_size=1, max_size=20), st.integers(min_value=0, max_value=7))
def test_sup_bound_is_sound(p, xs, depth):
    bound = sup_abs_bound(p, depth)
    for x in xs + [Fraction(0), Fraction(1), Fraction(1, 2)]:
        assert abs(p(x)) <= bound


def test_sup_bound_is_tight_on_known_cases():
    x = Poly.x()
    w = (x - x**2).scale(Fraction(1, 2))  # max 1/8 at 1/2
    b = sup_abs_bound(w, depth=10)
    assert Fraction(1, 8) <= b <= Fraction(1, 8) * Fraction(1001, 1000)
    assert sup_abs_bound(Poly([3]), 0) == 3
    assert sup_abs_bound(Poly(), 3) == 0
    # sign-changing polynomial: (x - 1/3)(x - 2/3) has max |.| = 2/9, attained at both endpoints
    s = (x - Poly([Fraction(1, 3)])) * (x - Poly([Fraction(2, 3)]))
    assert sup_abs_bound(s, 8) == Fraction(2, 9)


def test_sup_bound_depth_validation():
    with pytest.raises(ValueError):
        sup_abs_bound(Poly([1, 1]), -1)


def _fraction_sup_upper(p, depth):
    """The pre-0.9.3 Fraction de Casteljau implementation, kept as an oracle."""
    from fractions import Fraction
    if not p.coeffs:
        return Fraction(0)
    best = max(p(0), p(1))
    n = max(p.degree(), 0)
    a = list(p.coeffs) + [Fraction(0)] * (n + 1 - len(p.coeffs))
    scaled = [a[k] / comb(n, k) for k in range(n + 1)]
    b0 = [sum((comb(i, k) * scaled[k] for k in range(i + 1)), Fraction(0)) for i in range(n + 1)]

    def split(b):
        left, right, row = [b[0]], [b[-1]], list(b)
        while len(row) > 1:
            row = [(row[i] + row[i + 1]) / 2 for i in range(len(row) - 1)]
            left.append(row[0])
            right.append(row[-1])
        return left, right[::-1]

    def go(b, d):
        nonlocal best
        best = max(best, b[0], b[-1])
        top = max(b)
        if top <= best or d == 0:
            return top
        left, right = split(b)
        return max(go(left, d - 1), go(right, d - 1))

    return max(best, go(b0, depth))


@given(polys, st.integers(min_value=0, max_value=6))
def test_integer_sup_upper_bound_equals_fraction_version(p, depth):
    from twindex.ode import sup_upper_bound
    assert sup_upper_bound(p, depth) == _fraction_sup_upper(p, depth)
