"""Time-dependent certified checks (THEORY Theorem 10)."""

from fractions import Fraction as F

from twindex.checker import Verdict
from twindex.parabolic import (
    HeatModel,
    HeatProblem,
    barrier_heat,
    check_pair_heat,
    check_witness_heat,
)
from twindex.poly import Poly
from twindex.poly2 import Poly2
from twindex.solver_heat import candidate_heat

X, T = Poly2.x(), Poly2.y()
SENS = ((F(1, 4), F(1, 2)), (F(1, 2), F(1, 2)), (F(3, 4), F(1, 2)), (F(1, 2), F(1)))


def test_barriers():
    for w in (T, (X - X**2).scale(F(1, 2))):
        assert w.dy() - w.dx().dx() == Poly2.const(1)   # w_t - w_xx = 1
    assert barrier_heat(F(1, 2), F(1, 100)) == F(1, 100)


def test_manufactured_exact_solution():
    # u*(x, t) = u0(x) + x(1-x) t is exact for the source g = u*_t - u*_xx + q f(u*)
    base = HeatModel()
    ustar = Poly2.from_x(base.initial) + (X - X**2) * T
    g = ustar.dy() - ustar.dx().dx() + base.q([1, 2, 3, 4]) * ustar**3
    model = HeatModel(source=g)
    prob = HeatProblem(SENS, tuple(ustar(x, t) for x, t in SENS), F(1, 10**6),
                       ((0, 10),) * 4, 0, model)
    rep = check_witness_heat(prob, [1, 2, 3, 4], ustar)
    assert rep.verdict is Verdict.VALID and rep.details["rho"] == "0"


def test_data_must_match_exactly():
    base = HeatModel()
    good = Poly2.from_x(base.initial) + (X - X**2) * T
    prob = HeatProblem(SENS, tuple(good(x, t) for x, t in SENS), F(1, 1000), ((0, 10),) * 4)
    assert check_witness_heat(prob, [1] * 4, good + T.scale(F(1, 10**9))).verdict \
        is Verdict.INVALID            # p(0, t) != 0
    assert check_witness_heat(prob, [1] * 4, good + (X - X**2).scale(F(1, 10**9))).verdict \
        is Verdict.INVALID            # p(x, 0) != u0
    assert check_witness_heat(prob, [1.0, 1, 1, 1], good).verdict is Verdict.INVALID


def test_solver_candidates_and_twins_at_realistic_noise():
    m = HeatModel()
    p = candidate_heat([5, 5, 5, 5], m, n=16)
    for s in (F(0), F(1, 3), F(1)):
        assert p(0, s) == 0 and p(1, s) == 0
    assert Poly([row[0] for row in p.coeffs]) == m.initial
    prob = HeatProblem(SENS, tuple(p(x, t) for x, t in SENS), F(1, 1000), ((0, 100),) * 4, 0, m)
    assert check_witness_heat(prob, [5] * 4, p).verdict is Verdict.VALID
    q = candidate_heat([10, 5, 5, 5], m, n=16)
    rep = check_pair_heat(prob, ([5] * 4, p), ([10, 5, 5, 5], q), 5)
    assert rep.verdict is Verdict.VALID, rep.reasons
