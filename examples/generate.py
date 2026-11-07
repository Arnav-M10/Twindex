"""Regenerate checked-in certificates: PYTHONPATH=. python examples/generate.py."""
from copy import deepcopy
from fractions import Fraction
from pathlib import Path

from twindex.candidate import to_candidate
from twindex.certificate import (
    dump_certificate,
    make_box_certificate,
    make_pair_certificate,
    make_witness_certificate,
)
from twindex.model import Problem
from twindex.poly import Poly
from twindex.search import find_pair, make_problem, sivia
from twindex.solver import solve_bvp


def generate():
    p = Poly([0, "1/2", "-1/2"])
    sensors = tuple(Fraction(i, 6) for i in range(1, 6))
    regression = Problem.build(sensors, [p(x) for x in sensors], "1/1000", [[0, 4]] * 4)
    pair = make_pair_certificate(regression, ([0] * 4, p), ([4] * 4, p), Fraction(4))
    main = make_problem([500] * 4, sensors, "1/1000", [[0, 1000]] * 4)
    invalid_gap = deepcopy(pair)
    invalid_gap["claim"]["gap"] = "5"
    invalid_bc = deepcopy(pair)
    invalid_bc["witnesses"][0]["p"][0] = "1"
    local = make_problem([500] * 4, sensors, "1/1000", [[499, 501]] * 4, n=24)
    return {
        "paving_regression": sivia(regression, max_leaves=16, n=16),
        "paving_theta500": sivia(local, max_leaves=1, n=24),
        "regression_pair": pair,
        "theta500_pair": find_pair(main),
        "invalid_gap": invalid_gap,
        "invalid_bc": invalid_bc,
        "inconclusive": make_witness_certificate(main, [1000] * 4, p),
        "witness_theta500": make_witness_certificate(
            main, [500] * 4, Poly(to_candidate(solve_bvp([500] * 4, n=48)))
        ),
        "box_inside": make_box_certificate(regression, [1] * 4, [1] * 4, p, "inside"),
        "box_outside": make_box_certificate(main, [2] * 4, [2] * 4, p, "outside"),
    }


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    for name, cert in generate().items():
        for directory in (root / "examples", root / "twindex" / "data"):
            dump_certificate(cert, directory / f"{name}.json")
