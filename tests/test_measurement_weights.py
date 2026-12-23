"""Adversarial replay of weighted envelope leaves, including two time segments."""

from fractions import Fraction as F

import pytest

from twindex.checker import check_certificate
from twindex.ode import ODECandidate, ODEModel, ODEProblem
from twindex.ode_bounds import EnvelopeCandidate, make_certificate_bounds_ode
from twindex.poly import Poly
from twindex_ref import check_certificate as reference


def example(tol=F(1, 2)):
    m = ODEModel(["u"], ["x"], ["x"], ["0"], {"a": "u+1", "b": "2*u-1"})
    # Residuals 4x-1 at t=2 and x+1 at t=1. Both can vanish separately.
    pr = ODEProblem(m, [(F(2), "b", F(0)), (F(1), "a", F(0))], tol, ((F(-1), F(1)),), 0)

    def ramp(a):
        return ((Poly([0, a]),), (Poly([a, a]),))

    base = ODECandidate([F(0), F(1), F(2)], ramp(F(0)), F(1))
    cand = EnvelopeCandidate(base, (((1,), ramp(F(1))),), ramp(F(1, 100)), ((0, F(-1)), (1, F(4))))
    return make_certificate_bounds_ode(pr, [cand], dict(status="outside", candidate=0), 0)


def results(cert):
    return check_certificate(cert).verdict.value, reference(cert)["verdict"]


def test_cancellation_and_legacy():
    obj = example()
    assert results(obj) == ("VALID", "VALID")
    del obj["candidates"][0]["weights"]
    assert "VALID" not in results(obj)


@pytest.mark.parametrize(
    "bad",
    [
        [],
        [[0, "0"]],
        [[0, "-1"], [0, "-1"], [1, "4"]],
        [[2, "1"]],
        [[-1, "1"]],
        [[True, "1"]],
        [[1, 1.0]],
        [[1, "1/0"]],
        [[0]],
        None,
        [[0, "1"], [1, "-4"]],
        [[0, "-1"], [1, "1"]],
        [[0, "-1"], [1, "2"]],
    ],
)
def test_bad_weights(bad):
    obj = example()
    obj["candidates"][0]["weights"] = bad
    assert "VALID" not in results(obj)


def test_support_and_boundary():
    obj = example()
    obj["candidates"][0]["breaks"][-1] = "3/2"
    assert "VALID" not in results(obj)
    assert "VALID" not in results(example(F(1)))  # x=0 feasible at equality
    assert "VALID" not in results(example(F(123, 125)))  # exact zero margin


def test_late_error_cannot_be_skipped():
    obj = example()
    obj["candidates"][0]["envelope"][1][0] = ["0"]
    assert "VALID" not in results(obj)


def test_zero_time_and_later_measurement():
    m = ODEModel(["u"], ["x"], ["0"], ["x"], {"a": "u"})
    pr = ODEProblem(m, [(F(0), "a", F(-1)), (F(2), "a", F(1))], F(1, 2), ((F(-2), F(2)),), 0)
    base = ODECandidate([F(0), F(2)], ((Poly(),),), F(1))
    cand = EnvelopeCandidate(
        base, (((1,), ((Poly([1]),),)),), ((Poly([0, F(1, 10)]),),), ((0, F(1)), (1, F(-1)))
    )
    obj = make_certificate_bounds_ode(pr, [cand], dict(status="outside", candidate=0), 0)
    assert results(obj) == ("VALID", "VALID")
    obj["candidates"][0]["weights"] = [[0, "1"]]
    assert "VALID" not in results(obj)
