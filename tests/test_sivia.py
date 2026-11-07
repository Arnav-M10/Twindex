"""Adaptive generation must preserve coverage even when numerical work fails."""
from fractions import Fraction

import pytest

from twindex.certificate import dump_certificate
from twindex.checker import Verdict, check_certificate
from twindex.cli import main
from twindex.model import Problem
from twindex.poly import Poly
from twindex.search import sivia

P = Poly([0, "1/2", "-1/2"])


def problem(data="1/8", box=None, target=0):
    return Problem.build(["1/2"], [data], "1/1000", box or [[0, 2]] * 4, target)


def test_inside_and_empty_pavings():
    cert = sivia(problem(), candidate_factory=lambda c: P)
    assert cert["claim"] == {"lower": "2", "upper": "2"}
    assert len(cert["candidates"]) == 1
    cert = sivia(problem(data="1"), candidate_factory=lambda c: P)
    assert cert["claim"] == {"upper": "0"}
    assert check_certificate(cert).details["compatible_set_empty"]


def test_failure_budget_and_target_axis():
    def fail(center):
        raise RuntimeError("no numerical convergence")
    cert = sivia(problem(box=[[0, 4]] * 4, target=2), max_leaves=3,
                 candidate_factory=fail)
    assert cert["paving"]["split"] == 2
    assert cert["claim"] == {"upper": "4"}
    assert cert["candidates"] == []
    report = check_certificate(cert)
    assert report.verdict is Verdict.VALID
    assert report.details["leaves"] == {"inside": 0, "outside": 0, "unresolved": 3}


def test_min_width_and_degenerate_box_terminate():
    for box in ([[0, 1]] * 4, [[1, 1]] * 4):
        cert = sivia(problem(box=box), min_width=1, candidate_factory=lambda c: Poly([0]))
        assert cert["paving"] == {"status": "unresolved"}
        assert check_certificate(cert).verdict is Verdict.VALID


@pytest.mark.parametrize("kwargs", [{"max_leaves": 0}, {"max_leaves": True},
                                    {"max_leaves": 100001}, {"min_width": 0},
                                    {"depth": -1}])
def test_invalid_budget(kwargs):
    with pytest.raises(ValueError):
        sivia(problem(), **kwargs)


def test_numerical_generation_and_cli(tmp_path, capsys):
    cert = sivia(problem(), max_leaves=1, n=16)
    assert cert["claim"] == {"lower": "2", "upper": "2"}
    source, output = tmp_path / "source.json", tmp_path / "paving.json"
    dump_certificate(cert, source)
    assert main(["sivia", str(source), "--output", str(output),
                 "--max-leaves", "1", "--n", "16"]) == 0
    assert main(["check", str(output)]) == 0
    assert "VALID" in capsys.readouterr().out


def test_local_theta500_box():
    from twindex.search import make_problem
    p = make_problem([500] * 4, ["1/2"], "1/1000", [[499, 501]] * 4, n=24)
    cert = sivia(p, max_leaves=1, n=24)
    assert Fraction(cert["claim"]["lower"]) == 2
    assert check_certificate(cert).verdict is Verdict.VALID


def test_adaptive_mixed_cover_tightens_upper_bound():
    p = problem(box=[[0, 1000], [0, 0], [0, 0], [0, 0]])
    cert = sivia(p, max_leaves=16, n=16)
    report = check_certificate(cert)
    assert report.verdict is Verdict.VALID
    assert all(report.details["leaves"][status] > 0
               for status in ("inside", "outside", "unresolved"))
    assert 0 < Fraction(cert["claim"]["lower"]) <= Fraction(cert["claim"]["upper"]) < 1000
