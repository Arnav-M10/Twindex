"""Adversarial tests of the numerical audit's evidence and its limits."""

import json
from types import SimpleNamespace

import numpy as np
import pytest

from twindex.general import audit_model


def assert_endpoints(report, forward):
    for item in report.parameters:
        for key in ("low", "high"):
            point = item[key]
            if point is None:
                continue
            theta = np.array(point["theta"])
            box = np.array(report.problem["prior"])
            assert np.all(theta >= box[:, 0]) and np.all(theta <= box[:, 1])
            pred = np.asarray(forward(theta))
            assert point["prediction"] == pytest.approx(pred)
            misfit = max(abs(pred - report.problem["data"]) / report.problem["epsilon"])
            assert misfit <= 1
            assert point["max_scaled_misfit"] == pytest.approx(misfit)


def test_ridge_has_global_numerical_twins_and_scaled_nullspace():
    def forward(t):
        return np.array([t[0] + t[1]])
    report = audit_model(forward, [1], [[0, 1], [0, 1]], 0.01, starts=2)
    assert report.local["rank"] == 1
    direction, = report.local["null_directions_scaled"]
    assert sum(direction) == pytest.approx(0, abs=1e-8)
    assert all(p["observed_gap"] > 0.99 for p in report.parameters)
    assert report.evidence == "numerical_only" and not report.certified
    assert report.typed().evidence == "numerical_only"
    encoded = json.dumps(report.to_dict(), allow_nan=False)
    assert '"verdict"' not in encoded
    assert '"twindex-numerical-audit"' in encoded
    assert_endpoints(report, forward)


def test_small_noise_lp_scaling_and_unequal_parameter_units():
    def forward(t):
        return np.array([t[0] * 1e-6, t[1] * 1e6])
    def jacobian(t):
        return np.diag([1e-6, 1e6])
    report = audit_model(forward, [0.5, 0.5], [[0, 1e6], [0, 1e-6]],
                         [1e-8, 1e-6], jacobian=jacobian, starts=1)
    for k, expected in enumerate((0.02, 2e-12)):
        row = report.local["linearised_ranges"][k]
        assert row["status"] == "solved"
        assert row["range"][1] - row["range"][0] == pytest.approx(expected, rel=1e-6)
    assert report.local["rank"] == 2
    assert_endpoints(report, forward)


def test_full_local_rank_does_not_conceal_disconnected_twins():
    def forward(t):
        return np.array([t[0] ** 2])
    report = audit_model(forward, [1], [[-2, 2]], 0.02, estimate=[1], starts=6, seed=4)
    assert report.local["rank"] == 1
    # the compatible set is two disjoint arcs near -1 and +1, so the gap is about 2
    assert report.parameters[0]["observed_gap"] >= 1.9
    assert "identifiable" not in report.parameters[0]["status"]
    assert_endpoints(report, forward)


def test_failed_search_cannot_prove_empty_set():
    report = audit_model(lambda t: [0], [1], [[0, 1]], 0.01, starts=1, max_iter=5)
    assert report.parameters[0]["status"] == "no_feasible_sample_found"
    assert report.parameters[0]["observed_gap"] is None
    assert report.local["linearised_ranges"][0]["range"] is None
    assert report.local["rank"] == 0
    assert "does not prove" in report.limitations[-1]


def test_optimizer_success_is_not_accepted_as_feasibility(monkeypatch):
    import scipy.optimize

    # A bogus successful optimizer proposes a point violating the measurement.
    def bogus(*a, **kw):
        return SimpleNamespace(x=np.array([1.]), success=True, message="success")

    monkeypatch.setattr(scipy.optimize, "minimize", bogus)
    report = audit_model(lambda t: t, [0.5], [[0, 1]], 0.01, starts=1)
    assert report.parameters[0]["high"]["theta"][0] <= 0.51
    assert_endpoints(report, lambda t: t)


def test_fixed_coordinates_and_boundary_differences():
    report = audit_model(lambda t: [t[0]], [0], [[0, 1], [2, 2]], 0.1,
                         estimate=[0, 2], starts=1)
    assert report.local["active_parameters"] == [0]
    assert report.local["scaled_jacobian"][0] == pytest.approx([10])
    assert report.parameters[1]["observed_gap"] == 0
    assert report.parameters[1]["prior_fraction"] is None
    assert report.local["linearised_ranges"][1]["status"] == "fixed_by_prior"
    fixed = audit_model(lambda t: [2], [2], [[3, 3]], 0.1, starts=1)
    assert fixed.local["rank"] == 0
    assert fixed.parameters[0]["observed_gap"] == 0
    assert fixed.search["runs"] == []


@pytest.mark.parametrize("kwargs", [
    {"data": []}, {"data": [[1]]}, {"data": [float("nan")]},
    {"prior": []}, {"prior": [[2, 1]]}, {"prior": [[0, float("inf")]]},
    {"epsilon": 0}, {"epsilon": -1}, {"epsilon": [0.1, 0.2]},
    {"estimate": [2]}, {"estimate": [0, 1]}, {"starts": 0}, {"starts": True},
    {"max_iter": 0}, {"diff_step": 0}, {"diff_step": float("nan")},
    {"seed": -1}, {"seed": True},
    {"forward": None}, {"jacobian": 1}, {"data": [1j]},
])
def test_invalid_inputs(kwargs):
    args = dict(forward=lambda t: [t[0]], data=[0.5], prior=[[0, 1]], epsilon=0.1,
                starts=1)
    args.update(kwargs)
    with pytest.raises(ValueError):
        audit_model(**args)


@pytest.mark.parametrize("forward", [lambda t: [float("nan")], lambda t: [[1]],
                                      lambda t: [1, 2], lambda t: [1j]])
def test_bad_forward_fails_closed(forward):
    with pytest.raises(ValueError, match="forward output"):
        audit_model(forward, [1], [[0, 1]], 0.1, starts=1)


def test_bad_jacobian_fails_closed():
    with pytest.raises(ValueError, match="jacobian"):
        audit_model(lambda t: t, [0.5], [[0, 1]], 0.1, starts=1,
                    jacobian=lambda t: [1])


def test_reused_solver_buffer_does_not_change_reference_prediction():
    buffer = np.zeros(1)

    def forward(theta):
        buffer[0] = theta[0]
        return buffer

    report = audit_model(forward, [0.5], [[0, 1]], 0.01, starts=1)
    assert report.local["prediction"] == pytest.approx(report.local["reference"])
    assert_endpoints(report, forward)


def test_examples_ode_and_2d_finite_difference():
    from examples.general_models import decay, poisson_2d

    times = np.linspace(0, 2, 5)
    assert decay([2, 0.5]) == pytest.approx(2 * np.exp(-0.5 * times), abs=1e-8)
    data = poisson_2d([1, 1])
    assert poisson_2d([2, 2]) == pytest.approx(data, abs=1e-14)
    report = audit_model(poisson_2d, data, [[0.5, 2], [0.5, 2]], 1e-4,
                         estimate=[1, 1], starts=2, max_iter=50)
    assert report.local["rank"] <= 2  # Numerical FD rank is sensitive to solver error.
    assert all(p["observed_gap"] > 1 for p in report.parameters)
    assert_endpoints(report, poisson_2d)
    ode = audit_model(decay, decay([2, 0.5]), [[1, 3], [0.1, 1]], 0.01,
                      estimate=[2, 0.5], starts=1, max_iter=50)
    assert ode.search["feasible_samples"] > 0
    assert_endpoints(ode, decay)
    with pytest.raises(ValueError, match="diffusivity"):
        poisson_2d([0, 1])


def test_cli_numerical_report_and_no_feasible_sample(tmp_path, capsys):
    from twindex.cli import main

    data = tmp_path / "data.json"
    output = tmp_path / "audit.json"
    data.write_text("[1]", encoding="utf-8")
    args = ["audit-model", "examples.general_models:ridge", "--data", str(data),
            "--prior", "0,1", "--prior", "0,1", "--eps", "0.01", "--starts", "1",
            "--estimate", "0.5,0.5", "--output", str(output)]
    assert main(args) == 0
    assert "not a proof" in capsys.readouterr().out
    report = json.loads(output.read_text(encoding="utf-8"))
    assert report["certified"] is False
    assert report["parameters"][0]["observed_gap"] > 0.99
    # A report can never pass the certificate checker by sharing a schema.
    assert main(["check", str(output)]) == 1
    data.write_text("[10]", encoding="utf-8")
    assert main(args) == 2
    assert json.loads(output.read_text())["parameters"][0]["observed_gap"] is None


@pytest.mark.parametrize("forward", ["no-colon", "examples.general_models:missing"])
def test_cli_bad_callable(tmp_path, forward):
    from twindex.cli import main

    with pytest.raises(SystemExit) as error:
        main(["audit-model", forward, "--data", str(tmp_path / "absent"),
              "--prior", "0,1", "--epsilon", "0.1", "--output", str(tmp_path / "out")])
    assert error.value.code == 2


def test_poisson_fd_rank_uses_derivative_accuracy():
    from examples.general_models import poisson_2d

    report = audit_model(poisson_2d, poisson_2d([1, 2]), [[0.1, 10]] * 2,
                         1e-3, estimate=[1, 2], starts=1, max_iter=50)
    local = report.local
    assert local["rank"] == 1
    direction, = local["null_directions_scaled"]
    reference = np.array(local["reference"])
    # The invariant ray has direction (a, s), hence (1, 2) at this reference.
    assert abs(np.dot(direction, reference / np.linalg.norm(reference))) > 0.999999
    assert local["singular_value_ratios"][1] < local["rank_rtol"]
    assert local["derivative_source"] == "finite_difference"
    analytic = audit_model(lambda t: t, [0.5, 0.5], [[0, 1]] * 2, 0.1,
                           jacobian=lambda t: np.diag([1, 1e-8]), starts=1)
    assert analytic.local["rank"] == 2
    loose = audit_model(lambda t: t, [0.5, 0.5], [[0, 1]] * 2, 0.1,
                        jacobian=lambda t: np.diag([1, 1e-8]), rank_rtol=1e-6, starts=1)
    assert loose.local["rank"] == 1
    for bad in (0, -1, 1, float("nan")):
        with pytest.raises(ValueError, match="rank_rtol"):
            audit_model(lambda t: t, [0], [[0, 1]], 1, rank_rtol=bad)


def test_certified_bridge_replays_without_mutating_report():
    from dataclasses import replace
    from fractions import Fraction as F

    from numpy.polynomial.chebyshev import chebval

    from twindex.checker import Verdict, check_certificate
    from twindex.general import certify_audit
    from twindex.model import Model, Problem
    from twindex.solver import solve_bvp

    model = Model(degree=0, nonlinearity=((1, F(1)),), boundary=(F(1, 10), F(1, 5)))
    sensors = (F(1, 4), F(1, 2), F(3, 4))

    def forward(t):
        return chebval(2 * np.array(sensors, dtype=float) - 1,
                       solve_bvp(t, model=model, n=12))

    data = forward([1])
    problem = Problem(sensors, tuple(F(str(v)) for v in data), F(1, 100),
                      ((F(0), F(2)),), model=model)
    report = audit_model(forward, data, [[0, 2]], 0.01, estimate=[1], starts=1)
    before = report.to_dict()
    result = certify_audit(report, problem, n=12)
    assert report.to_dict() == before
    assert not report.certified
    assert result.certified[0]["status"] == "certified_pair"
    attempts = result.certified[0]["attempts"]
    cert = attempts[-1]["certificate"]
    assert check_certificate(cert).verdict is Verdict.VALID
    assert result.typed()[0].lower == F(cert["claim"]["gap"])
    assert F(cert["claim"]["gap"]) > 0
    assert cert["problem"]["model"]["boundary"] == ["1/10", "1/5"]
    json.dumps(result.to_dict(), allow_nan=False)
    from copy import deepcopy

    outside = deepcopy(report)
    outside.parameters[0]["high"]["theta"] = [3]
    retried = certify_audit(outside, problem, n=12, shrink_factors=("1", "1/100"))
    assert len(retried.certified[0]["attempts"]) == 2
    assert retried.certified[0]["status"] == "certified_pair"
    bad = certify_audit(report, replace(problem, data=(F(10),) * 3), n=12)
    assert all(a.get("replay", {}).get("verdict") != "VALID"
               for a in bad.certified[0]["attempts"])
    assert bad.certified[0]["status"] == "not_certified"
    assert bad.typed()[0].verdict is not Verdict.VALID
    with pytest.raises(ValueError, match="target_map"):
        certify_audit(report, problem, theta_map=lambda t: t)
    mapped = certify_audit(report, problem, theta_map=lambda t: t, target_map=[0], n=12)
    assert mapped.certified[0]["status"] == "certified_pair"
    empty = audit_model(lambda t: [0], [1], [[0, 2]], 0.01, starts=1)
    assert certify_audit(empty, problem).certified[0]["status"] == "no_endpoints"


def test_targets_limit_endpoint_searches_to_named_parameters():
    def forward(t):
        return np.array([t[0] + t[1] + t[2]])
    full = audit_model(forward, [1], [[0, 1]] * 3, 0.01, starts=2)
    only = audit_model(forward, [1], [[0, 1]] * 3, 0.01, starts=2, targets=[1])
    searched = {r["parameter"] for r in only.search["runs"] if r["stage"] == "extreme"}
    assert searched == {1} and only.search["targets"] == [1]
    assert only.search["forward_calls"] < full.search["forward_calls"]
    assert only.parameters[1]["observed_gap"] > 0.99        # the target is still found
    assert_endpoints(only, forward)
    assert len(only.local["linearised_ranges"]) == 3         # cheap diagnostics stay
    for bad in ([], [3], [True], ["0"]):
        with pytest.raises(ValueError, match="targets"):
            audit_model(forward, [1], [[0, 1]] * 3, 0.01, targets=bad)


def test_thin_curved_feasible_set_reaches_both_extremes():
    """BOD at +-3.2: least squares lands outside, the set is a curved sliver.

    The minimax reference, local pull-back and continuation must still reach
    both ends of theta2 (brute force: about 0.4834 and 0.6799).
    """
    t = np.array([1, 2, 3, 4, 5, 7.])
    y = [8.3, 10.3, 19, 16, 15.6, 19.8]

    def forward(th):
        return th[0] * (1 - np.exp(-th[1] * t))
    for targets in (None, [1]):
        report = audit_model(forward, y, [[1, 60], [0.01, 10]], 3.2, starts=2,
                             max_iter=60, targets=targets)
        assert report.local["max_scaled_misfit"] < 0.93       # minimax, not least squares
        row = report.parameters[1]
        assert row["low"]["theta"][1] == pytest.approx(0.4834, abs=2e-3)
        assert row["high"]["theta"][1] == pytest.approx(0.6799, abs=2e-3)
        assert_endpoints(report, forward)


def test_failed_evaluations_can_be_tolerated_but_never_accepted():
    def forward(th):
        if th[0] > 0.8:
            raise RuntimeError("blow-up")
        return np.array([th[0] + th[1]])
    with pytest.raises(RuntimeError, match="blow-up"):
        audit_model(forward, [1], [[0, 1], [0, 1]], 0.05, starts=3, seed=1)
    report = audit_model(forward, [1], [[0, 1], [0, 1]], 0.05, starts=3, seed=1,
                         failed=(RuntimeError,))
    assert report.search["failed_evaluations"] > 0
    assert report.parameters[0]["high"]["theta"][0] <= 0.8      # failures never accepted
    assert report.parameters[0]["observed_gap"] > 0.5
    assert_endpoints(report, forward)
