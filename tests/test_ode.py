from fractions import Fraction as F

import pytest

from twindex.checker import Verdict
from twindex.model import ProblemError
from twindex.mpoly import ExpressionError, MPoly, parse_expression
from twindex.ode import (
    ODECandidate,
    ODEModel,
    ODEProblem,
    check_pair_ode,
    check_witness_ode,
    sup_upper_bound,
)
from twindex.poly import Poly

pytest.importorskip("scipy")
from twindex.solver_ode import candidate_ode, fit_witness_ode  # noqa: E402

SIR = ODEModel(["S", "I"], ["beta", "gamma"], ["-beta*S*I", "beta*S*I - gamma*I"],
               ["0.99", "0.01"], {"I": "I"})


# -- parser -------------------------------------------------------------------------
def test_parser_is_exact_and_closed():
    p = parse_expression("0.1*x**2 - x/4 + 3", ["x"])
    assert p.terms == {(2,): F(1, 10), (1,): F(-1, 4), (0,): F(3)}
    for bad in ["x**y", "x/y", "x/0", "abs(x)", "x**-1", "z", "x**1.5", "__import__('os')",
                "x if x else x", "[x]", "x @ x", "True"]:
        with pytest.raises(ExpressionError):
            parse_expression(bad, ["x", "y"])
    assert parse_expression("1e-3*x", ["x"]).terms == {(1,): F(1, 1000)}


def test_mpoly_rejects_out_of_class_input():
    # Codex's reproducer: a negative exponent once produced a false VALID.
    with pytest.raises(ValueError):
        MPoly(("u",), {(-1,): F(1)})
    for bad in [{(True,): F(1)}, {(1.0,): F(1)}, {(65,): F(1)}, {(1,): 0.5}, {(1,): True}]:
        with pytest.raises(ValueError):
            MPoly(("u",), bad)
    with pytest.raises(ValueError):
        MPoly.const(("u",), 0.1)
    with pytest.raises(ValueError):
        MPoly(("u", "u"), {})
    with pytest.raises(ValueError):
        MPoly.var(("u",), "u").scale(0.5)
    with pytest.raises(ValueError):
        MPoly.var(("u",), "u")({"u": 0.5})
    for bad in ["x**64*x**64", "(x+1)**65", "(a+b+c+d+e+f+g+h)**60"]:
        with pytest.raises(ExpressionError):
            parse_expression(bad, ["x", "a", "b", "c", "d", "e", "f", "g", "h"])


def test_mpoly_algebra():
    n = ("a", "b")
    a, b = MPoly.var(n, "a"), MPoly.var(n, "b")
    p = (a + b) ** 2
    assert p.diff("a") == (a + b).scale(F(2))
    assert p({"a": F(1), "b": F(2)}) == 9
    assert p.substitute({"b": F(1)}, ("a",)) == parse_expression("a**2 + 2*a + 1", ["a"])
    assert p.compose([Poly.x(), Poly.const(1)]) == Poly([1, 2, 1])


def test_sup_upper_bound_signed():
    p = Poly([0, 1, -1])  # x(1-x), max 1/4
    u = sup_upper_bound(p, 8)
    assert F(1, 4) <= u <= F(1, 4) + F(1, 100)
    assert sup_upper_bound(Poly([-1, 0, -1])) <= -1   # negative everywhere


# -- model validation -----------------------------------------------------------------
def test_model_validation():
    with pytest.raises(ProblemError):
        ODEModel(["t"], [], ["1"], ["0"])
    with pytest.raises(ProblemError):
        ODEModel(["x"], ["x"], ["1"], ["0"])
    with pytest.raises(ProblemError):
        ODEModel(["x"], [], ["1"], ["0"], {"y": "x**2"})       # nonlinear observable
    with pytest.raises(ProblemError):
        ODEModel(["x"], [], ["k*x"], ["0"])                     # unknown name
    with pytest.raises(ProblemError):
        ODEProblem(SIR, ((1, "R", 0),), F(1, 10), ((0, 1), (0, 1)))


# -- exact manufactured cases ------------------------------------------------------------
def test_exact_polynomial_solution_is_valid_with_zero_error():
    # u' = 2t, u(0) = 1 has the exact solution 1 + t^2.
    m = ODEModel(["u"], ["k"], ["2*t"], ["1"])
    cand = ODECandidate((F(0), F(2)), ((Poly([1, 0, 4]),),), F(1, 100))  # tau = t/2
    prob = ODEProblem(m, ((F(1), "u", F(2)), (F(2), "u", F(5))), F(1, 10**9), ((0, 1),))
    rep = check_witness_ode(prob, [0], cand)
    assert rep.verdict is Verdict.VALID
    assert all(F(r["error_bound"]) == 0 for r in rep.details["measurements"])
    # data far from the exact solution: proved incompatible
    bad = ODEProblem(m, ((F(1), "u", F(3)),), F(1, 10), ((0, 1),))
    assert check_witness_ode(bad, [0], cand).verdict is Verdict.INVALID


def test_initial_mismatch_and_jumps_are_charged():
    m = ODEModel(["u"], ["k"], ["0"], ["0"])
    shifted = ODECandidate((F(0), F(1)), ((Poly([F(1, 1000)]),),), F(1, 100))
    prob = ODEProblem(m, ((F(1), "u", F(0)),), F(1, 10**6), ((0, 1),))
    rep = check_witness_ode(prob, [0], shifted)
    assert rep.verdict is not Verdict.VALID   # error 1e-3 >> eps
    jump = ODECandidate((F(0), F(1), F(2)), ((Poly([0]),), (Poly([F(1, 1000)]),)), F(1, 100))
    prob2 = ODEProblem(m, ((F(2), "u", F(1, 1000)),), F(1, 10**6), ((0, 1),))
    assert check_witness_ode(prob2, [0], jump).verdict is not Verdict.VALID


def test_tube_too_small_or_blowup_is_inconclusive():
    # u' = u^2, u(0) = 1 blows up at t = 1: no certificate may claim a solution on [0, 2].
    m = ODEModel(["u"], ["k"], ["u**2"], ["1"])
    cand = ODECandidate((F(0), F(2)), ((Poly([1, 2, 4]),),), F(1, 10))
    prob = ODEProblem(m, ((F(2), "u", F(9)),), F(100), ((0, 1),))
    assert check_witness_ode(prob, [0], cand).verdict is Verdict.INCONCLUSIVE


def test_wrong_inputs_are_invalid():
    cand = ODECandidate((F(0), F(1)), ((Poly([1]), Poly([0])),), F(1, 10))
    prob = ODEProblem(SIR, ((F(1), "I", F(0)),), F(1, 10), ((0, 1), (0, 1)))
    assert check_witness_ode(prob, [2, 0], cand).verdict is Verdict.INVALID     # outside box
    assert check_witness_ode(prob, [0], cand).verdict is Verdict.INVALID        # arity
    short = ODECandidate((F(0), F(1, 2)), ((Poly([1]), Poly([0])),), F(1, 10))
    assert check_witness_ode(prob, [0, 0], short).verdict is Verdict.INVALID    # horizon
    assert check_pair_ode(prob, ([0, 0], cand), ([1, 0], cand), 2).verdict is Verdict.INVALID


# -- solver-driven: certified SIR twins -------------------------------------------------
def test_sir_witness_and_early_phase_twins():
    th = [F(1, 2), F(1, 5)]
    cand = candidate_ode(SIR, th, 4, segments=4)
    times = [F(k, 2) for k in range(1, 9)]
    prob = ODEProblem(SIR, tuple((t, "I", cand(t)[1]) for t in times), F(1, 1000),
                      ((0, 2), (0, 1)), 0)
    rep = check_witness_ode(prob, th, cand)
    assert rep.verdict is Verdict.VALID
    assert max(F(r["error_bound"]) for r in rep.details["measurements"]) < F(1, 10**6)
    # same early growth rate beta*S0 - gamma, R0 = 2.5 vs about 1.72
    th2 = [F(18, 25), F(18, 25) * F(99, 100) - (F(1, 2) * F(99, 100) - F(1, 5))]
    twin, rep2 = fit_witness_ode(prob, th2, segments=4)
    assert rep2.verdict is Verdict.VALID
    pair = check_pair_ode(prob, (th, cand), (th2, twin), F(11, 50))
    assert pair.verdict is Verdict.VALID, pair.reasons
    # a parameter off the growth-rate ridge is proved incompatible
    _, far = fit_witness_ode(prob, [F(1, 2), F(3, 10)], segments=4)
    assert far.verdict is Verdict.INVALID
