"""Integration checks across numerical generation and exact replay."""
import json
from fractions import Fraction
from pathlib import Path

import pytest

from twindex.certificate import load_certificate
from twindex.checker import Verdict, check_certificate
from twindex.cli import main
from twindex.model import Problem
from twindex.poly import Poly, sup_abs_bound
from twindex.search import find_pair, make_problem

ROOT = Path(__file__).resolve().parents[1]
EXPECTED = {
    "paving_regression": "VALID", "paving_theta500": "VALID",
    "regression_pair": "VALID", "theta500_pair": "VALID",
    "invalid_gap": "INVALID", "invalid_bc": "INVALID",
    "inconclusive": "INCONCLUSIVE", "box_inside": "VALID", "box_outside": "VALID",
    "witness_theta500": "VALID",
}


@pytest.mark.parametrize("name,verdict", EXPECTED.items())
def test_examples(name, verdict):
    path = ROOT / "examples" / f"{name}.json"
    assert check_certificate(load_certificate(path)).verdict.value == verdict
    assert path.read_bytes() == (ROOT / "twindex" / "data" / path.name).read_bytes()


def test_main_pair_residual_budget_and_gap():
    cert = load_certificate(ROOT / "examples/theta500_pair.json")
    report = check_certificate(cert)
    assert Fraction(report.details["actual_gap"]) > 0
    for witness in report.details["witnesses"]:
        assert Fraction(witness["details"]["rho"]) / 8 <= cert.problem.epsilon / 10


def test_search_certifies_and_honors_target():
    problem = make_problem([2] * 4, ["1/4", "1/2", "3/4"], "1/1000",
                           [[0, 4]] * 4, target=2, n=24)
    cert = find_pair(problem, n=24, rounds=1)
    assert check_certificate(cert).verdict is Verdict.VALID
    assert cert["problem"]["target"] == 2
    assert Fraction(cert["claim"]["gap"]) > 0


def test_infeasible_seed_and_data_rounding_fail_loudly():
    problem = Problem.build(["1/2"], [1], "1/1000", [[0, 4]] * 4)
    with pytest.raises(RuntimeError, match="seed"):
        find_pair(problem)
    with pytest.raises(RuntimeError, match="seed"):
        make_problem([0] * 4, ["1/2"], "1/1000000", [[0, 4]] * 4, digits=1)


def test_cli_exit_precedence_and_json(capsys):
    def path(name):
        return str(ROOT / "examples" / f"{name}.json")
    assert main(["check", path("regression_pair"), "--json"]) == 0
    assert json.loads(capsys.readouterr().out)[0]["verdict"] == "VALID"
    assert main(["check", path("inconclusive")]) == 2
    assert main(["check", path("inconclusive"), path("invalid_gap")]) == 1
    assert main(["check", str(ROOT / "missing.json")]) == 1
    with pytest.raises(SystemExit):
        main(["check", path("regression_pair"), "--depth", "-1"])


def test_example_print_and_path_rejection(capsys):
    assert main(["example", "theta500_pair"]) == 0
    assert check_certificate(json.loads(capsys.readouterr().out)).verdict is Verdict.VALID
    with pytest.raises(SystemExit):
        main(["example", "../pyproject.toml"])


def test_exact_bernstein_adversarial_grid():
    import random

    rng = random.Random(20261107)
    for _ in range(80):
        p = Poly(Fraction(rng.randrange(-50, 51), rng.randrange(1, 20))
                 for _ in range(rng.randrange(1, 15)))
        bounds = [sup_abs_bound(p, depth) for depth in range(4)]
        assert all(a >= b for a, b in zip(bounds, bounds[1:], strict=False))
        assert all(abs(p(Fraction(i, 64))) <= bounds[-1] for i in range(65))
