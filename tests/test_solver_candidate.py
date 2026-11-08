"""Numerical regressions and exact checks on the untrusted producer."""

from fractions import Fraction

import numpy as np
import pytest
from numpy.polynomial import chebyshev as cheb

from twindex.candidate import to_candidate
from twindex.solver import residual, solve_bvp


def exact_eval(coeffs, x):
    value = Fraction(0)
    for a in reversed(coeffs):
        value = value * x + a
    return value


def test_zero_parameter_is_exact_quadratic():
    c = solve_bvp([0] * 4)
    expected = np.zeros(49)
    expected[0], expected[2] = 1 / 16, -1 / 16
    np.testing.assert_array_equal(c, expected)
    assert to_candidate(c) == [Fraction(0), Fraction(1, 2), Fraction(-1, 2)]


@pytest.mark.parametrize("theta", [[4] * 4, [500] * 4, [0, 250, 750, 1000]])
def test_solver_continuous_residual_and_barrier(theta):
    c = solve_bvp(theta)
    x = np.linspace(0, 1, 1001)
    u = cheb.chebval(2 * x - 1, c)
    assert np.max(np.abs(residual(c, theta, x))) < 2e-11
    assert np.min(u) >= -1e-14
    assert np.max(u - x * (1 - x) / 2) <= 1e-14
    assert abs(u[0]) < 1e-14 and abs(u[-1]) < 1e-14


def test_parameter_monotonicity():
    x = np.linspace(-1, 1, 301)
    small = cheb.chebval(x, solve_bvp([100, 200, 300, 400]))
    large = cheb.chebval(x, solve_bvp([200, 250, 500, 800]))
    assert np.max(large - small) <= 1e-14


@pytest.mark.parametrize("theta", [[0] * 4, [500] * 4, [0, 250, 750, 1000]])
def test_exact_candidate_boundary_and_accuracy(theta):
    c = solve_bvp(theta)
    p = to_candidate(c)
    assert all(isinstance(a, Fraction) for a in p)
    assert exact_eval(p, Fraction(0)) == exact_eval(p, Fraction(1)) == 0
    for j in range(101):
        x = Fraction(j, 100)
        assert abs(float(exact_eval(p, x)) - cheb.chebval(2 * float(x) - 1, c)) < 1e-12


def test_exact_high_degree_conversion():
    # x(1-x)*T_30(2x-1) has large monomial cancellations. Conversion
    # and evaluation must still agree exactly at rational points.
    quotient = np.zeros(31)
    quotient[-1] = 1
    c = cheb.chebmul([1 / 8, 0, -1 / 8], quotient)
    p = to_candidate(c)
    for x in [Fraction(1, 7), Fraction(1, 2), Fraction(9, 10)]:
        t = 2 * x - 1
        a, b = Fraction(1), t
        for _ in range(1, 30):
            a, b = b, 2 * t * b - a
        assert exact_eval(p, x) == x * (1 - x) * b


def test_boundary_remainder_is_removed():
    p = to_candidate([1, 2, 3])
    assert exact_eval(p, Fraction(0)) == exact_eval(p, Fraction(1)) == 0


def test_nonconvergence_is_explicit():
    with pytest.raises(RuntimeError, match="did not converge"):
        solve_bvp([500] * 4, max_iter=1)


@pytest.mark.parametrize("theta", [[-1, 0, 0, 0], [1, 2], [float('nan')] * 4])
def test_invalid_theta(theta):
    with pytest.raises(ValueError, match="theta"):
        solve_bvp(theta)


@pytest.mark.parametrize("kwargs", [{"n": 1}, {"tol": 0}, {"max_iter": 0}])
def test_invalid_solver_options(kwargs):
    with pytest.raises(ValueError):
        solve_bvp([0] * 4, **kwargs)


@pytest.mark.parametrize("coeffs,kwargs", [
    ([], {}), ([float('inf')], {}), ([[1]], {}), ([1], {"bits": -1}),
    ([1], {"degree": -1}),
])
def test_invalid_conversion(coeffs, kwargs):
    with pytest.raises(ValueError):
        to_candidate(coeffs, **kwargs)


@pytest.mark.parametrize('boundary', [('1/3', '-2/7'), ('-5/2', '7/3'), (1, 2)])
@pytest.mark.parametrize('bits,degree', [(0, 0), (60, None)])
def test_candidate_preserves_exact_boundary_lift(boundary, bits, degree):
    alpha, beta = map(Fraction, boundary)
    # Deliberately inconsistent endpoint samples must not override the BCs.
    p = to_candidate([3.2, -1.7, 0.125, 0.01], bits=bits, degree=degree,
                     boundary=boundary)
    assert exact_eval(p, Fraction(0)) == alpha
    assert exact_eval(p, Fraction(1)) == beta


@pytest.mark.parametrize('boundary', [('1/3', '-2/7'), (1, 2)])
def test_solver_nonzero_poisson_boundary_orientation(boundary):
    from twindex.model import Model
    from twindex.poly import Poly

    alpha, beta = map(Fraction, boundary)
    model = Model(0, Poly(), (), boundary=(alpha, beta))
    coeffs = solve_bvp([7], n=8, model=model)
    xs = np.linspace(0, 1, 51)
    np.testing.assert_allclose(cheb.chebval(2 * xs - 1, coeffs),
                               float(alpha) * (1 - xs) + float(beta) * xs, atol=1e-14)
    p = to_candidate(coeffs, boundary=model.boundary)
    assert p == [alpha, beta - alpha]
