"""The short Python interface."""
import math
import os
import subprocess
import sys
from fractions import Fraction as F
from pathlib import Path

import pytest

pytest.importorskip("scipy")

import numpy as np  # noqa: E402

import twindex as tw  # noqa: E402
from twindex.simple import exact  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
DECAY = "y' = -k*y"


def test_numbers_are_read_as_written():
    assert exact(0.1) == exact(np.float64(0.1)) == exact("0.1") == F(1, 10)
    assert exact(np.int64(3)) == 3 and exact("1/3") == F(1, 3) and exact(1e-7) == F(1, 10**7)
    for bad in (math.nan, math.inf):
        with pytest.raises(ValueError, match="finite"):
            exact(bad)


def test_ways_to_write_equations():
    texts = ["S' = -b*S*I\nI' = b*S*I - g*I", "dS/dt = -b*S*I  # new cases\n\n dI/dt = b*S*I - g*I",
             "S_dot = -b*S*I; I_dot = b*S*I - g*I", {"S": "-b*S*I", "I": "b*S*I - g*I"}]
    models = [tw.Model(t, start={"S": 0.99, "I": 0.01}, ranges={"b": (0, 2), "g": (0.1, 1)})
              for t in texts]
    assert all(m.ode == models[0].ode for m in models)
    assert "b in [0, 2]" in repr(models[0])


@pytest.mark.parametrize("change, message", [
    ({"equations": "y = 3"}, "cannot read the equation"),
    ({"equations": "y' = 1\ny' = 2"}, "two equations"),
    ({"start": {}}, "no value for 'y'"),
    ({"start": {"y": 1, "z": 2}}, "no equation"),
    ({"ranges": {"k": (2, 1)}}, "empty"),
    ({"ranges": {}}, "k"),
])
def test_helpful_errors(change, message):
    with pytest.raises(ValueError, match=message):
        tw.Model(**{"equations": DECAY, "start": {"y": 1}, "ranges": {"k": (0.1, 2)}, **change})


def test_data_errors_and_missing_values():
    model = tw.Model("a' = -k*a\nb' = k*a", {"a": 1, "b": 0}, {"k": (0.1, 2)})
    with pytest.raises(ValueError, match="say what was measured"):
        model.problem([1], [2])
    with pytest.raises(ValueError, match="not measured"):
        model.problem([1], {"c": [2]})
    with pytest.raises(ValueError, match="2 values for 1 times"):
        model.problem([1], {"a": [2, 3]})
    problem = model.problem(np.array([1, 2]), {"a": np.array([0.5, np.nan]), "b": [None, 0.75]},
                            noise={"a": 0.1, "b": [0.2, 0.3]})
    assert problem.measurements == ((1, "a", F(1, 2)), (2, "b", F(3, 4)))
    assert problem.noise == (F(1, 10), F(3, 10))


def test_best_fit_and_can_fit(tmp_path):
    model = tw.Model(DECAY, start={"y": 1}, ranges={"k": (0.1, 2)})
    out = model.best_fit([1, 2], [0.5, 0.4])
    assert float(out.lower) < 0.0723805 < float(out.upper) < 0.0725
    assert out.can_fit is None and str(out).startswith("PROVED: no parameters")
    assert all(tw.check(p).verdict.value == "VALID" for p in out.save(tmp_path))
    assert model.best_fit([1, 2], [0.5, 0.4], noise=0.1).can_fit is True
    no = model.best_fit([1, 2], [0.5, 0.4], noise=0.05)
    assert no.can_fit is False and "CANNOT" in str(no)


def test_twins():
    model = tw.Model("S' = -Vmax*S/(Km + S)", {"S": 1}, {"Vmax": (0.5, 2), "Km": (2, 12)})
    out = model.twins([0, 1, 2], [1, 0.8446, 0.7103], noise=0.01, parameter="Vmax", starts=1)
    assert out and out.gap > F(1, 10) and "cannot pin down Vmax" in str(out)
    with pytest.raises(ValueError, match="not a parameter"):
        model.twins([1], [0.8], 0.1, "K")


def test_a_plain_script_needs_no_main_guard(tmp_path):
    script = tmp_path / "script.py"
    script.write_text("import twindex as tw\n"
                      "m = tw.Model(\"y' = -k*y\", {'y': 1}, {'k': (0.1, 2)})\n"
                      "print(m.best_fit([1, 2], [0.5, 0.4]))\n")
    done = subprocess.run([sys.executable, str(script)], capture_output=True, text=True,
                          timeout=300, env={**os.environ, "PYTHONPATH": str(ROOT)})
    assert done.returncode == 0 and done.stdout.count("PROVED") == 2, done.stderr


def test_load_reads_a_model_file(tmp_path):
    from twindex.cli import main
    assert main(["template", "flu", "--output", str(tmp_path)]) == 0
    model = tw.Model.load(tmp_path / "model.json")
    assert model.ranges["beta"] == (1, 4)
