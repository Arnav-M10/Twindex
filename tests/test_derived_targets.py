"""Certified derived targets Q(theta), e.g. R0 = beta/gamma (TDX-035)."""
import copy
from fractions import Fraction as F

import pytest

from twindex.certificate import read_certificate_json
from twindex.checker import Verdict, check_certificate
from twindex.mpoly import ExpressionError, evaluate_rational
from twindex.ode import check_pair_ode, parse_certificate_ode

CERT = read_certificate_json("examples/study/ode/sir_r0_pair.json")


def test_r0_certificate_replays_with_the_exact_gap():
    rep = check_certificate(CERT)
    assert rep.verdict is Verdict.VALID and "beta/gamma differs by 3245/4178" in rep.reasons[0]
    assert rep.details["target"] == "beta/gamma"


@pytest.mark.parametrize("mutate,verdict", [
    (lambda c: c["claim"].__setitem__("gap", "3246/4178"), Verdict.INVALID),    # overclaim
    (lambda c: c["claim"].__setitem__("gap", "-1"), Verdict.INVALID),
    (lambda c: c["claim"].__setitem__("target_expr", "beta/(gamma - gamma)"), Verdict.INVALID),
    (lambda c: c["claim"].__setitem__("target_expr", "exp(beta)"), Verdict.INVALID),
    (lambda c: c["claim"].__setitem__("target_expr", "R0"), Verdict.INVALID),    # unknown name
    (lambda c: c["claim"].__setitem__("target_expr", 3), Verdict.INVALID),
    (lambda c: c["claim"].__setitem__("target_expr", "beta**0.5"), Verdict.INVALID),
    (lambda c: c["claim"].__setitem__("gap", "1/10"), Verdict.VALID),           # weaker is fine
    (lambda c: c["claim"].__setitem__("target_expr", "gamma/beta"), Verdict.INVALID),
])
def test_tampered_derived_claims(mutate, verdict):
    c = copy.deepcopy(CERT)
    mutate(c)
    assert check_certificate(c).verdict is verdict


def test_python_api_and_coordinate_fallback():
    kind, prob, ws, gap = parse_certificate_ode(CERT)
    assert check_pair_ode(prob, ws[0], ws[1], gap, target_expr="beta/gamma").verdict \
        is Verdict.VALID
    # without the expression the claim is about beta itself (gap 11/50 < 3245/4178)
    assert check_pair_ode(prob, ws[0], ws[1], gap).verdict is Verdict.INVALID
    assert check_pair_ode(prob, ws[0], ws[1], F(11, 50)).verdict is Verdict.VALID


def test_evaluator_is_exact_and_closed():
    v = {"a": F(1, 3), "b": F(2)}
    assert evaluate_rational("a/b + 0.1", v) == F(1, 6) + F(1, 10)
    assert evaluate_rational("(a*b)**-2", v) == F(9, 4)
    for bad in ["a/(b-2)", "a**b", "c", "__import__('os')", "a if b else a", "0**-1"]:
        with pytest.raises(ExpressionError):
            evaluate_rational(bad, v)


def test_evaluator_resource_limits():
    import time
    v = {"a": F(2)}
    t = time.time()
    for bad in ["1e1001", "((2**64)**64)**64", "(((a**64)**64)**64)**64",
                "(2**60)**60*(2**60)**60*(2**60)**60*(2**60)**60*(2**60)**60"]:
        with pytest.raises(ExpressionError):
            evaluate_rational(bad, v)
    assert time.time() - t < 1
    assert evaluate_rational("(2**64)**64", v) == F(2) ** 4096
