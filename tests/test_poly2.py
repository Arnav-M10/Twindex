"""Exact bivariate polynomials and certified 2-D sup bounds."""

from fractions import Fraction as F
from math import comb

from hypothesis import given, settings
from hypothesis import strategies as st

from twindex.poly import Poly
from twindex.poly2 import Poly2, bernstein2, sup_abs_bound2

rat = st.fractions(min_value=-4, max_value=4, max_denominator=9)
grids = st.lists(st.lists(rat, min_size=1, max_size=4), min_size=1, max_size=4).map(
    lambda rows: [r + [F(0)] * (max(map(len, rows)) - len(r)) for r in rows])
unit = st.fractions(min_value=0, max_value=1, max_denominator=40)
X, Y = Poly2.x(), Poly2.y()


def test_basic_algebra():
    p = (X - Y) * (X + Y)
    assert p == X**2 - Y**2
    assert p(F(1, 2), F(1, 3)) == F(1, 4) - F(1, 9)
    assert (X**2 * Y).dx() == (X * Y).scale(2)
    assert (X**2 * Y**3).laplacian() == (Y**3).scale(2) + (X**2 * Y).scale(6)
    assert Poly2.from_x(Poly([1, 2])) == Poly2.const(1) + X.scale(2)
    assert Poly2.from_y(Poly([0, 1])) == Y


@settings(max_examples=60)
@given(grids, grids, unit, unit)
def test_ring_homomorphism(a, b, x, y):
    p, q = Poly2(a), Poly2(b)
    assert (p + q)(x, y) == p(x, y) + q(x, y)
    assert (p * q)(x, y) == p(x, y) * q(x, y)


@settings(max_examples=60)
@given(grids, unit, unit)
def test_bernstein_reconstructs(a, x, y):
    p = Poly2(a)
    n, m = 4, 5
    b = bernstein2(p, n, m)
    val = sum(b[i][j] * comb(n, i) * x**i * (1 - x) ** (n - i) * comb(m, j) * y**j
              * (1 - y) ** (m - j) for i in range(n + 1) for j in range(m + 1))
    assert val == p(x, y)


@settings(max_examples=80, deadline=None)
@given(grids, st.lists(st.tuples(unit, unit), min_size=1, max_size=15),
       st.integers(min_value=0, max_value=4))
def test_sup_bound_is_sound(a, pts, depth):
    p = Poly2(a)
    bound = sup_abs_bound2(p, depth)
    for x, y in pts + [(F(0), F(0)), (F(1), F(1)), (F(1, 2), F(1, 2))]:
        assert abs(p(x, y)) <= bound


def test_sup_bound_is_tight_on_known_case():
    bump = (X - X**2) * (Y - Y**2)  # max 1/16 at (1/2, 1/2)
    b = sup_abs_bound2(bump, depth=6)
    assert F(1, 16) <= b <= F(1, 16) * F(105, 100)
    assert sup_abs_bound2(Poly2(), 3) == 0
