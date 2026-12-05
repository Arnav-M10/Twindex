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


# -- adversarial cases requested in Codex's review ---------------------------------------
def _up_to_rounding(value, exact):
    """Checker bounds are rounded UP to dyadics (2**-96 steps): never below exact."""
    return exact <= value <= exact + F(1, 2**80)


def _const(*vals):
    return tuple(Poly([v]) for v in vals)


def test_dissipative_mu_is_negative_and_decays_error():
    m = ODEModel(["u"], ["k"], ["-k*u"], ["0"])
    # u = 0 exactly; candidate off by 1/1000 at the start; error must decay like 1/(1+ks)
    cand = ODECandidate((F(0), F(1)), (_const(F(1, 1000)),), F(1, 100))
    prob = ODEProblem(m, ((F(1), "u", F(1, 1000)),), F(1, 10**6), ((0, 10),))
    rep = check_witness_ode(prob, [4], cand)
    seg = rep.details["segments"][0]
    assert F(seg["mu"]) == -4
    # E/(1 - mu s) + rho s with rho = 4/1000 (the constant candidate's residual)
    bound = F(rep.details["measurements"][0]["error_bound"])
    assert _up_to_rounding(bound, F(1, 1000) / 5 + F(4, 1000))


def test_nonunit_segments_scale_derivative():
    # u' = 2t, u = t^2 on breaks 0, 1/3, 1: local tau with h = 1/3 and 2/3
    m = ODEModel(["u"], ["k"], ["2*t"], ["0"])
    p0 = Poly([0, 0, F(1, 9)])                       # (tau/3)^2
    p1 = Poly([F(1, 9), F(4, 9), F(4, 9)])           # (1/3 + 2tau/3)^2
    cand = ODECandidate((F(0), F(1, 3), F(1)), ((p0,), (p1,)), F(1, 100))
    prob = ODEProblem(m, ((F(1, 3), "u", F(1, 9)), (F(1), "u", F(1))), F(1, 10**12), ((0, 1),))
    rep = check_witness_ode(prob, [0], cand)
    assert rep.verdict is Verdict.VALID
    assert all(F(sg["rho"]) == 0 for sg in rep.details["segments"])
    # the wrong scaling (treating tau as t) must not certify
    bad = ODECandidate((F(0), F(1, 3), F(1)), ((Poly([0, 0, 1]),), (p1,)), F(1, 100))
    assert check_witness_ode(prob, [0], bad).verdict is not Verdict.VALID


def test_mu_h_equal_one_and_tube_equality_are_inconclusive():
    grow = ODEModel(["u"], ["k"], ["u"], ["0"])
    cand = ODECandidate((F(0), F(1)), (_const(0),), F(1, 10))
    prob = ODEProblem(grow, ((F(1), "u", F(0)),), F(1), ((0, 1),))
    rep = check_witness_ode(prob, [0], cand)
    assert rep.verdict is Verdict.INCONCLUSIVE and "mu*h" in rep.reasons[0]
    still = ODEModel(["u"], ["k"], ["0"], ["0"])
    eta = F(1, 1000)
    on_edge = ODECandidate((F(0), F(1)), (_const(eta),), eta)       # worst == delta
    prob2 = ODEProblem(still, ((F(1), "u", eta),), F(1), ((0, 1),))
    assert check_witness_ode(prob2, [0], on_edge).verdict is Verdict.INCONCLUSIVE
    inside = ODECandidate((F(0), F(1)), (_const(eta),), 2 * eta)
    assert check_witness_ode(prob2, [0], inside).verdict is Verdict.VALID


def test_jumps_in_one_component_and_measurements_at_breaks_and_zero():
    m = ODEModel(["x", "y"], ["k"], ["0", "0"], ["0", "0"])
    eta = F(1, 1000)
    cand = ODECandidate((F(0), F(1), F(2)), (_const(0, 0), _const(0, eta)), F(1, 10))
    prob = ODEProblem(m, ((F(0), "y", F(0)), (F(1), "y", F(0)), (F(2), "y", eta)),
                      F(1, 10**6), ((0, 1),))
    rep = check_witness_ode(prob, [0], cand)
    rows = rep.details["measurements"]
    assert F(rows[0]["error_bound"]) == 0          # t = 0, exact initial value
    assert F(rows[1]["error_bound"]) == 0          # break uses the left segment
    assert _up_to_rounding(F(rows[2]["error_bound"]), eta)   # jump charged to segment 2
    assert rep.verdict is Verdict.INCONCLUSIVE     # true y(2) = 0 vs data eta: undecided


def test_affine_observable_weights_and_state_scales():
    m = ODEModel(["x", "y"], ["k"], ["0", "0"], ["0", "0"], {"o": "2*x - 3*y + 1"})
    eta = F(1, 1000)
    cand = ODECandidate((F(0), F(1)), (_const(eta, 0),), F(1, 10))
    prob = ODEProblem(m, ((F(1), "o", 1 + 2 * eta),), F(1), ((0, 1),))
    rep = check_witness_ode(prob, [0], cand)
    assert _up_to_rounding(F(rep.details["measurements"][0]["error_bound"]), 5 * eta)  # (2+3)E
    scaled = ODECandidate((F(0), F(1)), (_const(eta, 0),), F(1, 10), (F(1), F(10)))
    rep2 = check_witness_ode(prob, [0], scaled)
    assert _up_to_rounding(F(rep2.details["measurements"][0]["error_bound"]), 32 * eta)


def test_state_scales_rescue_badly_scaled_units():
    # x' = -x, y' = 10^4 x - y: unweighted row sum is 10^4 - 1, weights (1, 10^4) give 0.
    m = ODEModel(["x", "y"], ["k"], ["-x", "10000*x - y"], ["0", "0"])
    cand = ODECandidate((F(0), F(1)), (_const(0, 0),), F(1, 10))
    prob = ODEProblem(m, ((F(1), "y", F(0)),), F(1, 1000), ((0, 1),))
    assert check_witness_ode(prob, [0], cand).verdict is Verdict.INCONCLUSIVE
    weighted = ODECandidate((F(0), F(1)), (_const(0, 0),), F(1, 10), (F(1), F(10000)))
    rep = check_witness_ode(prob, [0], weighted)
    assert rep.verdict is Verdict.VALID
    assert F(rep.details["segments"][0]["mu"]) <= 0
    with pytest.raises(ProblemError):
        ODECandidate((F(0), F(1)), (_const(0, 0),), F(1, 10), (F(1), F(0)))


def test_malformed_pairs_are_invalid():
    cand = ODECandidate((F(0), F(1)), (_const(1, 0),), F(1, 10))
    prob = ODEProblem(SIR, ((F(1), "I", F(0)),), F(1, 10), ((0, 1), (0, 1)))
    good = ([0, 0], cand)
    cases = [(good, ([1, 0], cand), -1), ((), ([1, 0], cand), 0),
             (good, ([0.5, 0], cand), 0), (good, ([1, 0], cand), "x")]
    for w1, w2, gap in cases:
        assert check_pair_ode(prob, w1, w2, gap).verdict is Verdict.INVALID
    assert check_pair_ode(None, ([0, 0], cand), ([1, 0], cand), 0).verdict is Verdict.INVALID


# -- JSON certificates --------------------------------------------------------------------
def _load_sir():
    import copy
    import json
    from pathlib import Path

    path = Path(__file__).resolve().parents[1] / "examples/study/ode/sir_pair.json"
    return path, copy.deepcopy(json.loads(path.read_text(encoding="utf-8")))


def test_checked_in_sir_certificate_replays_and_round_trips():
    from twindex.certificate import read_certificate_json
    from twindex.checker import check_certificate
    from twindex.ode import make_certificate_ode, parse_certificate_ode

    path, _ = _load_sir()
    cert = read_certificate_json(path)
    rep = check_certificate(cert)
    assert rep.verdict is Verdict.VALID and "beta differs by 11/50" in rep.reasons[0]
    kind, prob, ws, gap = parse_certificate_ode(cert)
    again = make_certificate_ode(prob, ws, gap, cert.get("provenance"))
    assert again == cert


def test_tampered_certificates_never_validate():
    from twindex.checker import check_certificate

    mutations = [
        lambda c: c["problem"]["model"]["rhs"].__setitem__(1, "beta*S*I - 2*gamma*I"),
        lambda c: c["problem"]["model"]["initial"].__setitem__(1, "0.02"),
        lambda c: c["problem"]["measurements"][3].__setitem__(2, "1/2"),
        lambda c: c["problem"].__setitem__("epsilon", "1/1000000000"),
        lambda c: c["witnesses"][1]["theta"].__setitem__(1, "1/5"),
        lambda c: c["claim"].__setitem__("gap", "1/2"),
        lambda c: c["witnesses"][0].__setitem__("delta", "1/10000000000000000000000"),
    ]
    for mutate in mutations:
        _, cert = _load_sir()
        mutate(cert)
        assert check_certificate(cert).verdict is not Verdict.VALID


@pytest.mark.parametrize("mutate", [
    lambda c: c.__setitem__("version", 2.0),
    lambda c: c.__setitem__("version", True),
    lambda c: c.__setitem__("kind", "pair_heat2"),
    lambda c: c["problem"].__setitem__("extra", 1),
    lambda c: c["problem"]["model"]["rhs"].__setitem__(0, "-beta*S*exp(I)"),
    lambda c: c["problem"]["model"]["rhs"].__setitem__(0, "__import__('os')"),
    lambda c: c["problem"]["model"]["observables"].__setitem__("I", "I**2"),
    lambda c: c["problem"]["measurements"][0].__setitem__(0, 0.5),
    lambda c: c["problem"]["measurements"].__setitem__(0, ["1", "I"]),
    lambda c: c["problem"]["box"].__setitem__(0, ["0", "1", "2"]),
    lambda c: c["witnesses"][0]["pieces"][0].pop(),
    lambda c: c["witnesses"][0]["breaks"].__setitem__(0, "1/100"),
    lambda c: c["witnesses"][0].__setitem__("scales", ["1", "0"]),
    lambda c: c["witnesses"].pop(),
    lambda c: c.pop("claim"),
    lambda c: c.__setitem__("provenance", "x"),
])
def test_malformed_certificates_are_invalid(mutate):
    from twindex.checker import check_certificate

    _, cert = _load_sir()
    mutate(cert)
    rep = check_certificate(cert)
    assert rep.verdict is Verdict.INVALID and "malformed" in rep.reasons[0]


def test_rational_rhs_rewrite_is_checked_not_trusted():
    """A polynomial SIR certificate whose rhs is edited to a rational one has the
    right piece count for Theorem 13, so it is checked (not malformed), and the
    edited dynamics must not come out VALID."""
    from twindex.checker import check_certificate

    _, cert = _load_sir()
    cert["problem"]["model"]["rhs"][0] = "-beta*S*I**-1"
    assert check_certificate(cert).verdict is not Verdict.VALID


def test_json_floats_rejected(tmp_path):
    from twindex.certificate import CertificateError, read_certificate_json

    path, _ = _load_sir()
    text = path.read_text(encoding="utf-8").replace('"1/1000"', "0.001", 1)
    bad = tmp_path / "bad.json"
    bad.write_text(text, encoding="utf-8")
    with pytest.raises(CertificateError, match="float"):
        read_certificate_json(bad)


def test_docs_example_runs():
    import re
    from pathlib import Path

    doc = (Path(__file__).resolve().parents[1] / "docs/ode.md").read_text(encoding="utf-8")
    code = next(block for block in re.findall(r"```python\n(.*?)```", doc, re.S)
                if "report = check_pair_ode" in block)
    ns: dict = {}
    exec(compile(code, "docs/ode.md", "exec"), ns)
    assert ns["report"].verdict is Verdict.VALID


# -- per-measurement noise bounds -------------------------------------------------------
def test_per_measurement_noise_decides_each_measurement():
    m = ODEModel(["u"], ["k"], ["0"], ["0"])
    cand = ODECandidate((F(0), F(2)), (_const(0),), F(1, 10))       # exact: u = 0
    ms = ((F(1), "u", F(5, 100)), (F(2), "u", F(1, 1000)))
    loose = ODEProblem(m, ms, F(1, 100), ((0, 1),), noise=(F(1, 10), F(1, 100)))
    assert check_witness_ode(loose, [0], cand).verdict is Verdict.VALID
    uniform = ODEProblem(m, ms, F(1, 100), ((0, 1),))
    assert check_witness_ode(uniform, [0], cand).verdict is Verdict.INVALID   # 0.05 > 0.01
    tight = ODEProblem(m, ms, F(1, 10), ((0, 1),), noise=(F(1, 10), F(1, 10**6)))
    assert check_witness_ode(tight, [0], cand).verdict is Verdict.INVALID     # 1e-3 > 1e-6
    assert tight.bound(0) == F(1, 10) and uniform.bound(1) == F(1, 100)
    for bad in [(F(1, 10),), (F(1, 10), F(0)), (F(1, 10), F(-1, 10))]:
        with pytest.raises(ProblemError):
            ODEProblem(m, ms, F(1, 100), ((0, 1),), noise=bad)


def test_noise_round_trips_through_json_and_is_validated():
    from twindex.checker import check_certificate
    from twindex.ode import make_certificate_ode, parse_certificate_ode

    m = ODEModel(["u"], ["k"], ["0"], ["0"])
    cand = ODECandidate((F(0), F(2)), (_const(0),), F(1, 10))
    prob = ODEProblem(m, ((F(1), "u", F(5, 100)), (F(2), "u", F(0))), F(1, 100), ((0, 1),),
                      noise=(F(1, 10), F(1, 100)))
    cert = make_certificate_ode(prob, [([0], cand)])
    assert cert["problem"]["noise"] == ["1/10", "1/100"]
    assert parse_certificate_ode(cert)[1].noise == (F(1, 10), F(1, 100))
    assert check_certificate(cert).verdict is Verdict.VALID
    cert["problem"]["noise"] = ["1/10000", "1/100"]          # tightened: now provably false
    assert check_certificate(cert).verdict is Verdict.INVALID
    for bad in [["1/10"], ["1/10", 0.01], ["1/10", "0"], "1/10"]:
        cert["problem"]["noise"] = bad
        rep = check_certificate(cert)
        assert rep.verdict is Verdict.INVALID and "malformed" in rep.reasons[0]


def test_outward_rounding_signed_and_subgrid_bounds():
    from twindex.ode import _up

    step = F(1, 2**96)
    for q in (F(0), step, -step, F(1, 3), -F(1, 3), step / 3, -step / 3,
              F(10**100, 7), -F(10**100, 7)):
        rounded = _up(q)
        assert q <= rounded < q + step
        assert (rounded / step).denominator == 1
        assert _up(rounded) == rounded


def test_rounded_propagation_is_monotone_even_for_negative_mu():
    from twindex.ode import _propagate, _up

    for mu in (F(-7, 3), F(-1, 10**40), F(0), F(1, 3)):
        e, rho = F(1, 1001), F(1, 3001)
        for s in (F(0), F(1, 3), F(1)):
            exact = _propagate(e, rho, mu, s)
            rounded = _propagate(_up(e), _up(rho), _up(mu), s)
            assert rounded >= exact >= 0


def test_tube_is_checked_beyond_last_measurement():
    # A prefix-compatible witness must still validate every supplied segment.
    m = ODEModel(['u'], ['a'], ['a'], [0])
    prob = ODEProblem(m, ((F(0), 'u', F(0)),), F(1, 10), ((0, 1),))
    cand = ODECandidate((F(0), F(1), F(2)), ((Poly([0]),), (Poly([100]),)), F(1))
    assert check_witness_ode(prob, [0], cand).verdict is Verdict.INCONCLUSIVE
