"""Certified polynomialization (THEORY Theorem 12): soundness and adversarial cases."""

import math
from fractions import Fraction as F

import pytest

from twindex.checker import Verdict, check_certificate
from twindex.elementary import cos_interval, exp_interval, sin_interval
from twindex.model import ProblemError
from twindex.mpoly import ExpressionError
from twindex.ode import (
    ODECandidate,
    ODEModel,
    ODEProblem,
    check_witness_ode,
    make_certificate_ode,
    parse_certificate_ode,
)
from twindex.poly import Poly

pytest.importorskip("scipy")
from twindex.solver_ode import candidate_ode, fit_witness_ode  # noqa: E402


@pytest.mark.parametrize("x", [F(0), F(1, 3), F(-5), F(10), F(-64), F(64), F(7, 1000)])
def test_enclosures_contain_the_true_values(x):
    for fn, ref in ((exp_interval, math.exp), (sin_interval, math.sin), (cos_interval, math.cos)):
        lo, hi = fn(x)
        assert lo <= hi
        assert hi - lo < F(1, 10**30) * max(1, abs(F(ref(float(x)))))
        # float reference within its own rounding of the exact enclosure
        r = ref(float(x))
        assert float(lo) <= r + 1e-15 * abs(r) + 1e-300
        assert float(hi) >= r - 1e-15 * abs(r) - 1e-300
    assert exp_interval(F(0)) [0] <= 1 <= exp_interval(F(0))[1]
    with pytest.raises(ExpressionError):
        exp_interval(F(65))


def test_lifting_structure_and_round_trip():
    m = ODEModel(["S"], ["Vmax", "Km"], ["-Vmax*S/(Km + S)"], ["10"])
    assert m.states == ("S", "__inv1") and m.user_states == ("S",)
    assert m.to_dict()["rhs"] == ["-Vmax*S/(Km + S)"] and m.to_dict()["states"] == ["S"]
    enc = m.initial_enclosure([F(2), F(3)])
    assert enc[0] == (F(10), F(10))
    assert enc[1][0] <= F(1, 13) <= enc[1][1] and enc[1][1] - enc[1][0] < F(1, 2**150)
    p = ODEModel(["p"], ["b", "K"], ["b/(1 + (p/K)**2) - p"], ["0"])
    assert p.states == ("p", "__inv1")          # 1/K is an exact derived constant, not a state
    with pytest.raises(ProblemError):
        ODEModel(["__x"], [], ["1"], ["0"])
    with pytest.raises(ProblemError):
        ODEModel(["exp"], [], ["1"], ["0"])
    with pytest.raises(ProblemError):
        ODEModel(["x"], [], ["log(x)"], ["1"])
    with pytest.raises(ProblemError):
        ODEModel(["x"], [], ["x**0.5"], ["1"])


def _fit(model, theta, horizon, obs, times, eps=F(1, 1000)):
    c = candidate_ode(model, theta, horizon, segments=8, degree=14)
    data = tuple((t, obs, model.observable(obs)(dict(zip(model.states, c(t), strict=True))))
                 for t in times)
    prob = ODEProblem(model, data, eps, tuple((0, 10) for _ in model.params), 0)
    return prob, fit_witness_ode(prob, theta, segments=8)


@pytest.mark.parametrize("rhs,init,theta,obs", [
    (["-Vmax*S/(Km + S)"], ["10"], [F(2), F(3)], "S"),                       # Michaelis-Menten
    (["-k*exp(-E/T)*(T - 1)"], ["2"], [F(3), F(1, 2)], "T"),                # Arrhenius
    (["b/(1 + (p/K)**2) - p"], ["0"], [F(4), F(1)], "p"),                   # Hill
])
def test_textbook_models_certify(rhs, init, theta, obs):
    names = {"S": (["S"], ["Vmax", "Km"]), "T": (["T"], ["k", "E"]), "p": (["p"], ["b", "K"])}
    states, params = names[obs]
    m = ODEModel(states, params, rhs, init)
    _, (cand, rep) = _fit(m, theta, 2, obs, [F(k, 4) for k in range(1, 9)])
    assert rep.verdict is Verdict.VALID, rep.reasons


def test_forcing_pins_the_phase():
    # x' = cos(t), x(0) = 0 has x = sin(t); a phase-shifted claim must not certify.
    m = ODEModel(["x"], ["a"], ["a*cos(t)"], ["0"])
    prob, (cand, rep) = _fit(m, [F(1)], 2, "x", [F(1, 2), F(1), F(3, 2), F(2)])
    assert rep.verdict is Verdict.VALID
    assert abs(float(prob.measurements[-1][2]) - math.sin(2)) < 1e-9
    shifted = ODEProblem(m, tuple((t, "x", F(math.sin(float(t) + 0.1))) for t, _, _ in
                                  prob.measurements), F(1, 1000), ((0, 10),))
    assert check_witness_ode(shifted, [F(1)], cand).verdict is Verdict.INVALID


def test_codex_counterexample_irrational_initial_value_is_charged():
    # x' = exp(1), x(0) = 0. A candidate that pretends exp(1) = 5/2 must not certify
    # x(1) = 5/2: the checker charges |5/2 - e| to the initial error of the aux state.
    m = ODEModel(["x"], ["a"], ["a*exp(1)"], ["0"])
    assert m.states == ("x", "__exp1")
    fake = ODECandidate((F(0), F(1)), ((Poly([0, F(5, 2)]), Poly([F(5, 2)])),), F(1))
    prob = ODEProblem(m, ((F(1), "x", F(5, 2)),), F(1, 100), ((0, 2),))
    assert check_witness_ode(prob, [1], fake).verdict is not Verdict.VALID
    true_e = F("2.718281828459045235360287471352662497757")
    honest = ODECandidate((F(0), F(1)), ((Poly([0, true_e]), Poly([true_e])),), F(1, 10),
                          (F(1), F(1, 10)))           # scales keep mu*h below 1
    good = ODEProblem(m, ((F(1), "x", true_e),), F(1, 10**12), ((0, 2),))
    assert check_witness_ode(good, [1], honest).verdict is Verdict.VALID
    assert check_witness_ode(prob, [1], honest).verdict is Verdict.INVALID   # e != 5/2 +- 1/100


def test_singular_models_never_certify_past_the_singularity():
    # u' = 1/(1-u), u(0) = 0: u = 1 - sqrt(1 - 2t) reaches the pole at t = 1/2.
    m = ODEModel(["u"], ["a"], ["a/(1 - u)"], ["0"])
    t = Poly([0, 1])
    taylor = t + t * t * F(1, 2) + t * t * t * F(1, 2)            # first terms of u on [0, 1]
    inv = Poly([1]) + t + t * t * F(3, 2)                         # 1/(1-u) roughly
    for delta in (F(1, 100), F(1, 10), F(1, 2)):
        cand = ODECandidate((F(0), F(1)), ((taylor, inv),), delta)
        prob = ODEProblem(m, ((F(1), "u", F(2)),), F(100), ((0, 2),))
        assert check_witness_ode(prob, [1], cand).verdict is not Verdict.VALID
    # vanishing denominators at the start: INVALID (the model is undefined there)
    bad = ODEModel(["u"], ["a"], ["a/u"], ["0"])
    cand = ODECandidate((F(0), F(1)), ((Poly([0]), Poly([0])),), F(1, 10))
    rep = check_witness_ode(ODEProblem(bad, ((F(1), "u", F(0)),), F(1), ((0, 2),)), [1], cand)
    assert rep.verdict is Verdict.INVALID and "initial state" in rep.reasons[0]
    zero_k = ODEModel(["u"], ["K"], ["-u/K"], ["1"])
    cand1 = ODECandidate((F(0), F(1)), ((Poly([1]),),), F(1, 10))
    rep = check_witness_ode(ODEProblem(zero_k, ((F(1), "u", F(1)),), F(1), ((0, 2),)), [0], cand1)
    assert rep.verdict is Verdict.INVALID


def test_lifted_certificates_replay_and_resist_tampering():
    m = ODEModel(["S"], ["Vmax", "Km"], ["-Vmax*S/(Km + S)"], ["10"])
    prob, (cand, rep) = _fit(m, [F(2), F(3)], 2, "S", [F(k, 4) for k in range(1, 9)])
    assert rep.verdict is Verdict.VALID
    cert = make_certificate_ode(prob, [([F(2), F(3)], cand)])
    assert cert["problem"]["model"]["rhs"] == ["-Vmax*S/(Km + S)"]
    assert parse_certificate_ode(cert)[1].model.states == ("S", "__inv1")
    assert check_certificate(cert).verdict is Verdict.VALID
    cert["problem"]["model"]["rhs"] = ["-Vmax*S/(Km + 2*S)"]
    assert check_certificate(cert).verdict is not Verdict.VALID
    cert["problem"]["model"]["rhs"] = ["-Vmax*S/(Km + S) + __inv1"]
    assert check_certificate(cert).verdict is Verdict.INVALID


def test_undecidable_initialization_is_inconclusive_not_invalid():
    # Codex review: both IVPs are defined at t = 0, so the checker may not say INVALID.
    big = ODEModel(["x"], ["a"], ["a*exp(65)"], ["0"])
    cand = ODECandidate((F(0), F(1)), ((Poly([0]), Poly([1])),), F(1, 10))
    rep = check_witness_ode(ODEProblem(big, ((F(1), "x", F(0)),), F(1), ((0, 2),)), [1], cand)
    assert rep.verdict is Verdict.INCONCLUSIVE
    tiny = ODEModel(["x"], ["a"], ["a/x"], [f"1/{10**60}"])
    assert tiny.initial_enclosure([1])[1] == (F(10**60), F(10**60))   # exact, not rounded to 0
    zero = ODEModel(["x"], ["a"], ["a/x"], ["0"])
    cand2 = ODECandidate((F(0), F(1)), ((Poly([0]), Poly([0])),), F(1, 10))
    rep = check_witness_ode(ODEProblem(zero, ((F(1), "x", F(0)),), F(1), ((0, 2),)), [1], cand2)
    assert rep.verdict is Verdict.INVALID                              # exactly zero: undefined


def test_parser_and_lifting_limits():
    with pytest.raises(ProblemError):
        ODEModel(["x"], [], ["-" * 1200 + "exp(x)"], ["0"])           # no RecursionError
    with pytest.raises(ProblemError):
        ODEModel(["x"], [], [" + ".join(f"exp(x + {k})" for k in range(60))], ["0"])
    ok = ODEModel(["x"], [], [" + ".join(f"exp(x + {k})" for k in range(10))], ["0"])
    assert len(ok.states) == 11
