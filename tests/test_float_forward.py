"""The compiled plain-float screening path agrees with the exact-specialised path."""
from fractions import Fraction

import numpy as np
import pytest

pytest.importorskip("scipy")

import twindex.solver_ode as so  # noqa: E402
from twindex.ode import ODEModel, ODEProblem  # noqa: E402

MODELS = {
    "polynomial": (["x", "y"], ["a", "b"], ["-a*x + b*x*y", "a*x - y"], ["1", "b/2"],
                   {"x": "x", "s": "x + 2*y"}),
    "rational": (["x"], ["k", "K"], ["-k*x/(K + x)"], ["2"], {"x": "x"}),
    "elementary": (["x", "y"], ["r", "w"], ["-r*x + exp(-t)", "sin(w*t) - y**2"],
                   ["1", "r"], {"x": "x", "y": "y"}),
}


def problem(name):
    states, params, rhs, initial, obs = MODELS[name]
    model = ODEModel(states, params, rhs, initial, observables=obs)
    times = [Fraction(k, 4) for k in range(9)]
    meas = tuple((t, o, Fraction(0)) for t in times for o in obs)
    box = tuple((Fraction(1, 2), Fraction(2)) for _ in params)
    return ODEProblem(model, meas, Fraction(1), box, 0)


@pytest.mark.parametrize("name", sorted(MODELS))
def test_compiled_forward_matches_exact_path(name, monkeypatch):
    prob = problem(name)
    fast = so._fast_forward(prob, "LSODA")
    assert fast is not None
    monkeypatch.setattr(so, "_fast_forward", lambda *a: None)
    slow = so.ode_forward(prob)
    for theta in ([0.7, 1.3], [1.9, 0.6]):
        a, b = slow(np.array(theta)), fast(np.array(theta))
        assert np.allclose(a, b, rtol=1e-7, atol=1e-9)


def test_float_ops_never_raise():
    ops = so._float_ops()
    assert ops["_pw"](1e200, 3) == np.inf and ops["_pw"](-1e200, 3) == -np.inf
    assert np.isnan(ops["_pw"](0.0, -1)) and np.isnan(ops["_dv"](1.0, 0.0))
    assert ops["_ex"](1e5) == np.inf


def test_blowup_is_a_failed_evaluation_not_a_crash():
    model = ODEModel(["x"], ["a"], ["a*x**2"], ["1"])
    times = (Fraction(1, 2), Fraction(3))
    prob = ODEProblem(model, tuple((t, "x", Fraction(1)) for t in times), Fraction(1),
                      ((Fraction(1), Fraction(2)),), 0)
    with pytest.raises(RuntimeError, match="integration failed|nonfinite"):
        so._fast_forward(prob, "LSODA")(np.array([1.5]))   # blows up at t = 2/3
