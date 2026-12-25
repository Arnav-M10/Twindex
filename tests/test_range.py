"""Ranges of a parameter, proved from both sides."""
import json
import math
from fractions import Fraction as F

import pytest

pytest.importorskip("scipy")

import twindex as tw  # noqa: E402
from twindex_ref import check_certificate as ref_check  # noqa: E402

# y = exp(-k t) with |y(1) - 1/2| <= 1/10 and |y(2) - 1/4| <= 1/10:
# k >= -ln(0.35) / 2 = 0.5249 and k <= -ln(0.15) / 2 = 0.9486, k <= -ln(0.4) = 0.9163
LOW, HIGH = -math.log(0.35) / 2, -math.log(0.4)


def model(low=0.1, high=3):
    return tw.Model("y' = -k*y", start={"y": 1}, ranges={"k": (low, high)})


@pytest.mark.parametrize("digits", [2, 5, 7])
def test_both_sides_enclose_the_known_range(digits, tmp_path):
    out = model().range([1, 2], [0.5, 0.25], noise=0.1, parameter="k", digits=digits)
    gap = 5 * (HIGH - LOW) * 10 ** -digits
    assert LOW - gap < out.lower < LOW < out.first["k"] < LOW + gap
    assert HIGH - gap < out.second["k"] < HIGH < out.upper < HIGH + gap
    assert out.boxes <= 12 and str(out).count("PROVED") == 2
    assert all(tw.check(p).verdict.value == "VALID" for p in out.save(tmp_path))
    seen = ref_check(json.loads(json.dumps(out.outer)), 64)
    assert seen["verdict"] == "VALID" and seen["hull"] == (out.lower, out.upper)
    assert ref_check(json.loads(json.dumps(out.inner)), 64)["verdict"] == "VALID"


def test_an_end_the_data_do_not_limit():
    out = model(low=0.7).range([1, 2], [0.5, 0.25], noise=0.1, parameter="k")
    assert out.cut == (False, True) and out.reaches == (True, False)
    assert out.lower == F(7, 10) == out.first["k"] and "no lower limit" in str(out)


def test_nothing_fits():
    out = model().range([1, 2], [0.5, 0.4], noise=0.05, parameter="k")
    assert out.empty and "no parameters" in str(out)
    assert ref_check(json.loads(json.dumps(out.outer)), 64)["verdict"] == "VALID"


def test_command(tmp_path, capsys):
    from twindex.cli import main
    (tmp_path / "m.json").write_text(json.dumps({
        "states": ["y"], "params": ["k"], "rhs": ["-k*y"], "initial": ["1"],
        "observables": {"y": "y"}, "prior": {"k": ["1/10", "3"]}}))
    (tmp_path / "d.csv").write_text("t,observable,y\n1,y,0.5\n2,y,0.25\n")
    files = [str(tmp_path / "m.json"), str(tmp_path / "d.csv")]
    tail = ["--target", "k", "--workers", "1", "--quiet", "--output", str(tmp_path / "out")]
    assert main(["range", *files, "--eps", "0.1", *tail]) == 0
    assert "k is at least 0.52" in capsys.readouterr().out
    assert main(["check", str(tmp_path / "out" / "nothing-outside.json.gz")]) == 0
    assert main(["range", *files, *tail]) == 2
    assert "--eps" in capsys.readouterr().out
