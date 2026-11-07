from fractions import Fraction as F

import numpy as np
import pytest

from twindex.certificate import load_certificate
from twindex.checker import Verdict
from twindex.fit import candidate_from_callable, certify_callable
from twindex.model import Model, Problem
from twindex.poly import Poly
from twindex.solver import solve_bvp

ROOT = __import__("pathlib").Path(__file__).resolve().parents[1]


def test_exact_boundary_values_even_if_func_disagrees():
    model = Model(boundary=(F(1, 3), F(-1, 7)))
    p = candidate_from_callable(lambda x: np.sin(3 * x) + 5.0, model, n=32)
    assert p(0) == F(1, 3) and p(1) == F(-1, 7)


def test_reproduces_a_polynomial():
    p = candidate_from_callable(lambda x: x * (1 - x) / 2, n=16)
    xs = [F(k, 10) for k in range(11)]
    assert max(abs(float(p(x) - x * (1 - x) / 2)) for x in xs) < 1e-15


def test_certify_a_numerical_solver_as_a_black_box():
    """A float solver used purely as a callable certifies exactly (the PINN workflow)."""
    prob = load_certificate(ROOT / "examples" / "theta500_pair.json").problem
    coeffs = solve_bvp([500] * 4, n=48)

    def black_box(x):
        return np.polynomial.chebyshev.chebval(2 * x - 1, coeffs)

    rep = certify_callable(black_box, prob, [500] * 4)
    assert rep.verdict is Verdict.VALID
    # a sloppy surrogate (a parabola with the right peak) cannot certify
    sloppy = certify_callable(lambda x: 0.37 * x * (1 - x), prob, [500] * 4)
    assert sloppy.verdict is not Verdict.VALID


def test_inhomogeneous_model_roundtrip():
    alpha, beta = F(1, 2), F(1, 4)
    lift = Poly([alpha, beta - alpha])
    exact = lift + (Poly.x() - Poly.x() ** 2).scale(F(1, 2))
    base = Model(degree=0, nonlinearity=((1, 1),), boundary=(alpha, beta))
    g = -exact.deriv(2) + base.q([3]) * base.f_of(exact)
    model = Model(degree=0, nonlinearity=((1, 1),), boundary=(alpha, beta), source=g)
    prob = Problem.build([F(1, 3)], [exact(F(1, 3))], F(1, 10**6), [[0, 5]], 0, model)

    def func(x):
        return 0.5 * (1 - x) + 0.25 * x + 0.5 * x * (1 - x)

    assert certify_callable(func, prob, [3], n=8).verdict is Verdict.VALID


def test_bad_inputs():
    with pytest.raises(ValueError):
        candidate_from_callable(lambda x: x, n=1)
    with pytest.raises(ValueError):
        candidate_from_callable(lambda x: np.full_like(x, np.nan))
    with pytest.raises(ValueError):
        candidate_from_callable(lambda x: x[:3])
